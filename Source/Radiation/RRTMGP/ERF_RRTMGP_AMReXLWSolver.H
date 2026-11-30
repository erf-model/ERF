#ifndef ERF_RRTMGP_AMREX_LW_SOLVER_H
#define ERF_RRTMGP_AMREX_LW_SOLVER_H

/**
 * AMReX port of the RRTMGP longwave no-scattering solver, from the
 * RRTMGP_ENABLE_KOKKOS path of Submodules/RRTMGP/cpp/rte/kernels/mo_rte_solver_kernels.h
 * and rte/expand_and_transpose.h.
 *
 * The kernel bodies are copied from the Kokkos versions with the arithmetic, its
 * order and its literals left unchanged, so that the two versions can be compared
 * bit for bit. The loop launch, the scratch allocation and the array types differ,
 * and lw_solver_noscat does in one kernel what RRTMGP does in three. The one
 * intentional difference in the arithmetic is marked in lw_solver_noscat_GaussQuad.
 */

#include "ERF_RRTMGP_AMReXArray.H"

#include <cmath>
#include <limits>

namespace rrtmgp::amrex_port {

template <typename RealT> using real1d  = Array<RealT const, 1>;
template <typename RealT> using real2d  = Array<RealT const, 2>;
template <typename RealT> using real3d  = Array<RealT const, 3>;
template <typename RealT> using wreal2d = Array<RealT, 2>;
template <typename RealT> using wreal3d = Array<RealT, 3>;

// Expand from band to g-point dimension, transpose dimensions (nband, ncol) -> (ncol,ngpt)
template <typename RealT>
void
expand_and_transpose (int ncol, int nband,
                      Array<int const, 2> const& limits,
                      real2d<RealT> const& arr_in, wreal2d<RealT> const& arr_out)
{
    flat_for(ncol, nband, [=] AMREX_GPU_DEVICE (int icol, int iband) noexcept
    {
        for (int igpt=limits(0,iband); igpt <= limits(1,iband); igpt++) {
            arr_out(icol, igpt) = arr_in(iband,icol);
        }
    });
}

// Upper boundary condition: zero incident flux
template <typename RealT>
void
apply_BC (int ncol, int nlay, int ngpt, bool top_at_1, wreal3d<RealT> const& flux_dn)
{
    const int top_level = top_at_1 ? 0 : nlay;
    flat_for(ncol, ngpt, [=] AMREX_GPU_DEVICE (int icol, int igpt) noexcept
    {
        flux_dn(icol, top_level, igpt) = 0;
    });
}

// Upper boundary condition: given incident flux
template <typename RealT>
void
apply_BC (int ncol, int nlay, int ngpt, bool top_at_1,
          real2d<RealT> const& inc_flux, wreal3d<RealT> const& flux_dn)
{
    const int top_level = top_at_1 ? 0 : nlay;
    flat_for(ncol, ngpt, [=] AMREX_GPU_DEVICE (int icol, int igpt) noexcept
    {
        flux_dn(icol, top_level, igpt) = inc_flux(icol,igpt);
    });
}

// Compute LW source function for upward and downward emission at levels using linear-in-tau assumption
// See Clough et al., 1992, doi: 10.1029/92JD01419, Eq 13. This is lw_source_noscat_stencil
// on the values of one layer and g-point, the optical path tau_loc and transmission trans.
template <typename RealT>
AMREX_GPU_DEVICE AMREX_FORCE_INLINE
void
lw_source_noscat (RealT tau_loc, RealT trans, RealT lay_source, RealT lev_source_up, RealT lev_source_dn,
                  RealT tau_thresh, RealT& source_dn, RealT& source_up) noexcept
{
    // Weighting factor. Use 2nd order series expansion when rounding error (~tau^2)
    //   is of order epsilon (smallest difference from 1. in working precision)
    //   Thanks to Peter Blossey
    const auto term1 = trans;
    const auto term2 = tau_loc;
    RealT fact;
    if (term2 > tau_thresh) {
        fact = (1. - term1) / term2 - term1;
    } else {
        fact = term2 * ( 0.5 - 1./3.*term2 );
    }
    // Equation below is developed in Clough et al., 1992, doi:10.1029/92JD01419, Eq 13
    source_dn = (1. - term1) * lev_source_dn +
                2. * fact * (lay_source - lev_source_dn);
    source_up = (1. - term1) * lev_source_up +
                2. * fact * (lay_source - lev_source_up);
}

// Transport of diffuse radiation through a vertically layered atmosphere.
//   Equations are after Shonk and Hogan 2008, doi:10.1175/2007JCLI1940.1 (SH08)
//
// RRTMGP computes the optical path, transmission and sources of every layer in one
// kernel, sweeps the columns in lw_transport_noscat, and scales the result in a
// third. Here one kernel per column and g-point does all three: the transmission and
// sources of each layer are computed in the downward sweep, which keeps only the
// transmission and upward source for the upward sweep, and the column is scaled at
// the end. When tau_add.p is not null, tau_add is added to tau as it is read, which
// is the increment of the gas optics by the clouds. Each value is computed with the
// same arithmetic as in RRTMGP.
template <typename RealT>
void
lw_solver_noscat (int ncol, int nlay, int ngpt, bool top_at_1,
                  wreal2d<RealT> const& D, real1d<RealT> const& weights, int weight_ind,
                  real3d<RealT> const& tau, real3d<RealT> const& tau_add, real3d<RealT> const& lay_source,
                  real3d<RealT> const& lev_source_inc, real3d<RealT> const& lev_source_dec,
                  wreal2d<RealT> const& sfc_emis, real2d<RealT> const& sfc_src,
                  wreal3d<RealT> const& radn_up, wreal3d<RealT> const& radn_dn)
{
    ScratchArray<RealT,3> trans_s    (ncol,nlay,ngpt);
    ScratchArray<RealT,3> source_up_s(ncol,nlay,ngpt);
    auto const& trans     = trans_s.array();
    auto const& source_up = source_up_s.array();

    RealT tau_thresh = std::sqrt( std::numeric_limits<RealT>::epsilon() );

    RealT constexpr pi = M_PI;

    // Which way is up?
    // Level Planck sources for upward and downward radiation
    // When top_at_1, lev_source_up => lev_source_dec
    //                lev_source_dn => lev_source_inc, and vice-versa
    const int top_level = top_at_1 ? 0 : nlay;
    real3d<RealT> const lev_source_up = top_at_1 ? lev_source_dec : lev_source_inc;
    real3d<RealT> const lev_source_dn = top_at_1 ? lev_source_inc : lev_source_dec;
    const bool add_tau = (tau_add.p != nullptr);

    flat_for(ncol, ngpt, [=] AMREX_GPU_DEVICE (int icol, int igpt) noexcept
    {
        // Transport is for intensity
        //   convert flux at top of domain to intensity assuming azimuthal isotropy
        radn_dn(icol,top_level,igpt) = radn_dn(icol,top_level,igpt)/(2. * pi * weights(weight_ind));

        // Surface albedo, surface source function
        const RealT sfc_albedo = 1. - sfc_emis(icol,igpt);
        const RealT source_sfc = sfc_emis(icol,igpt) * sfc_src(icol,igpt);

        // Optical path and transmission of layer ilay, used in source function and
        // transport calculations; returns the downward source and keeps the
        // transmission and upward source for the upward sweep
        auto layer = [&] (int ilay) noexcept -> RealT
        {
            const RealT tau_lay = add_tau ? tau(icol,ilay,igpt) + tau_add(icol,ilay,igpt)
                                          : tau(icol,ilay,igpt);
            const RealT tau_loc = tau_lay*D(icol,igpt);
            const RealT tr      = std::exp(-tau_loc);
            RealT src_dn, src_up;
            lw_source_noscat(tau_loc, tr, lay_source(icol,ilay,igpt), lev_source_up(icol,ilay,igpt),
                             lev_source_dn(icol,ilay,igpt), tau_thresh, src_dn, src_up);
            trans    (icol,ilay,igpt) = tr;
            source_up(icol,ilay,igpt) = src_up;
            return src_dn;
        };

        if (top_at_1) {
            // Top of domain is index 1
            // Downward propagation
            for (int ilev=1; ilev<nlay+1; ilev++) {
                const RealT src_dn = layer(ilev-1);
                radn_dn(icol,ilev,igpt) = trans(icol,ilev-1,igpt)*radn_dn(icol,ilev-1,igpt) + src_dn;
            }

            // Surface reflection and emission
            radn_up(icol,nlay,igpt) = radn_dn(icol,nlay,igpt)*sfc_albedo + source_sfc;

            // Upward propagation
            for (int ilev=nlay-1; ilev>=0; ilev--) {
                radn_up(icol,ilev,igpt) = trans(icol,ilev  ,igpt)*radn_up(icol,ilev+1,igpt) + source_up(icol,ilev,igpt);
            }
        } else {
            // Top of domain is index nlay+1
            // Downward propagation
            for (int ilev=nlay-1; ilev>=0; ilev--) {
                const RealT src_dn = layer(ilev);
                radn_dn(icol,ilev,igpt) = trans(icol,ilev  ,igpt)*radn_dn(icol,ilev+1,igpt) + src_dn;
            }

            // Surface reflection and emission
            radn_up(icol,0,igpt) = radn_dn(icol,0,igpt)*sfc_albedo + source_sfc;

            // Upward propagation
            for (int ilev=1; ilev<nlay+1; ilev++) {
                radn_up(icol,ilev,igpt) = trans(icol,ilev-1,igpt) * radn_up(icol,ilev-1,igpt) +  source_up(icol,ilev-1,igpt);
            }
        }

        // Convert intensity to flux assuming azimuthal isotropy and quadrature weight
        for (int ilev=0; ilev<nlay+1; ilev++) {
            radn_dn(icol,ilev,igpt) = 2. * pi * weights(weight_ind) * radn_dn(icol,ilev,igpt);
            radn_up(icol,ilev,igpt) = 2. * pi * weights(weight_ind) * radn_up(icol,ilev,igpt);
        }
    });
}

// LW transport, no scattering, multi-angle quadrature
//   Users provide a set of weights and quadrature angles
//   Routine sums over single-angle solutions for each sets of angles/weights
template <typename RealT>
void
lw_solver_noscat_GaussQuad (int ncol, int nlay, int ngpt, bool top_at_1, int nmus,
                            real1d<RealT> const& Ds, real1d<RealT> const& weights,
                            real3d<RealT> const& tau, real3d<RealT> const& tau_add, real3d<RealT> const& lay_source,
                            real3d<RealT> const& lev_source_inc, real3d<RealT> const& lev_source_dec,
                            wreal2d<RealT> const& sfc_emis, real2d<RealT> const& sfc_src,
                            wreal3d<RealT> const& flux_up, wreal3d<RealT> const& flux_dn)
{
    ScratchArray<RealT,2> Ds_ncol_s (ncol,       ngpt);
    auto const& Ds_ncol  = Ds_ncol_s.array();

    flat_for(ncol, ngpt, [=] AMREX_GPU_DEVICE (int icol, int igpt) noexcept
    {
        Ds_ncol(icol, igpt) = Ds(0);
    });

    lw_solver_noscat(ncol, nlay, ngpt,
                     top_at_1, Ds_ncol, weights, 0, tau, tau_add,
                     lay_source, lev_source_inc, lev_source_dec, sfc_emis, sfc_src,
                     flux_up, flux_dn);

    // For more than one angle use local arrays, which ERF, with one angle, does not need
    if (nmus == 1) { return; }

    ScratchArray<RealT,3> radn_dn_s (ncol,nlay+1,ngpt);
    ScratchArray<RealT,3> radn_up_s (ncol,nlay+1,ngpt);
    ScratchArray<RealT,2> flux_top_s(ncol,       ngpt);
    auto const& radn_dn  = radn_dn_s.array();
    auto const& radn_up  = radn_up_s.array();
    auto const& flux_top = flux_top_s.array();

    const int top_level = top_at_1 ? 0 : nlay;

    flat_for(ncol, ngpt, [=] AMREX_GPU_DEVICE (int icol, int igpt) noexcept
    {
        flux_top(icol,igpt) = flux_dn(icol,top_level,igpt);
    });

    apply_BC(ncol, nlay, ngpt, top_at_1, real2d<RealT>(flux_top.p, ncol, ngpt), radn_dn);

    for (int imu=1; imu<nmus; imu++) {
        flat_for(ncol, ngpt, [=] AMREX_GPU_DEVICE (int icol, int igpt) noexcept
        {
            Ds_ncol(icol, igpt) = Ds(imu);
        });

        lw_solver_noscat(ncol, nlay, ngpt,
                         top_at_1, Ds_ncol, weights, imu, tau, tau_add,
                         lay_source, lev_source_inc, lev_source_dec, sfc_emis, sfc_src,
                         radn_up, radn_dn);

        // The Kokkos version indexes the g-point here with ngpt instead of igpt,
        // which writes out of bounds; this version uses igpt. ERF never asks for
        // more than one angle, so the loop does not run and the two agree.
        flat_for(ncol, nlay+1, ngpt, [=] AMREX_GPU_DEVICE (int icol, int ilev, int igpt) noexcept
        {
            flux_up(icol,ilev,igpt) += radn_up(icol,ilev,igpt);
            flux_dn(icol,ilev,igpt) += radn_dn(icol,ilev,igpt);
        });
    }
}

} // namespace rrtmgp::amrex_port
#endif
