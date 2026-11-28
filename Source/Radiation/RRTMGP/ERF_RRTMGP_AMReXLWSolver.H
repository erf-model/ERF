#ifndef ERF_RRTMGP_AMREX_LW_SOLVER_H
#define ERF_RRTMGP_AMREX_LW_SOLVER_H

/**
 * AMReX port of the RRTMGP longwave no-scattering solver, from the
 * RRTMGP_ENABLE_KOKKOS path of Submodules/RRTMGP/cpp/rte/kernels/mo_rte_solver_kernels.h
 * and rte/expand_and_transpose.h.
 *
 * The kernel bodies are copied from the Kokkos versions with the arithmetic, its
 * order and its literals left unchanged, so that the two versions can be compared
 * bit for bit. Only the loop launch, the scratch allocation and the array types
 * differ. The one intentional difference is marked in lw_solver_noscat_GaussQuad.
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
// See Clough et al., 1992, doi: 10.1029/92JD01419, Eq 13
template <typename RealT>
AMREX_GPU_DEVICE AMREX_FORCE_INLINE
void
lw_source_noscat_stencil (int icol, int ilay, int igpt,
                          real3d<RealT> const& lay_source,
                          real3d<RealT> const& lev_source_up, real3d<RealT> const& lev_source_dn,
                          wreal3d<RealT> const& tau, wreal3d<RealT> const& trans,
                          wreal3d<RealT> const& source_dn, wreal3d<RealT> const& source_up,
                          RealT tau_thresh) noexcept
{
    // Weighting factor. Use 2nd order series expansion when rounding error (~tau^2)
    //   is of order epsilon (smallest difference from 1. in working precision)
    //   Thanks to Peter Blossey
    const auto term1 = trans(icol,ilay,igpt);
    const auto term2 = tau(icol,ilay,igpt);
    RealT fact;
    if (term2 > tau_thresh) {
        fact = (1. - term1) / term2 - term1;
    } else {
        fact = term2 * ( 0.5 - 1./3.*term2 );
    }
    // Equation below is developed in Clough et al., 1992, doi:10.1029/92JD01419, Eq 13
    source_dn(icol,ilay,igpt) = (1. - term1) * lev_source_dn(icol,ilay,igpt) +
                                2. * fact * (lay_source(icol,ilay,igpt) - lev_source_dn(icol,ilay,igpt));
    source_up(icol,ilay,igpt) = (1. - term1) * lev_source_up(icol,ilay,igpt) +
                                2. * fact * (lay_source(icol,ilay,igpt) - lev_source_up(icol,ilay,igpt));
}

// Longwave no-scattering transport
template <typename RealT>
void
lw_transport_noscat (int ncol, int nlay, int ngpt, bool top_at_1,
                     wreal3d<RealT> const& trans, wreal2d<RealT> const& sfc_albedo,
                     wreal3d<RealT> const& source_dn, wreal3d<RealT> const& source_up,
                     wreal2d<RealT> const& source_sfc,
                     wreal3d<RealT> const& radn_up, wreal3d<RealT> const& radn_dn)
{
    if (top_at_1) {
        // Top of domain is index 1
        flat_for(ncol, ngpt, [=] AMREX_GPU_DEVICE (int icol, int igpt) noexcept
        {
            // Downward propagation
            for (int ilev=1; ilev<nlay+1; ilev++) {
                radn_dn(icol,ilev,igpt) = trans(icol,ilev-1,igpt)*radn_dn(icol,ilev-1,igpt) + source_dn(icol,ilev-1,igpt);
            }

            // Surface reflection and emission
            radn_up(icol,nlay,igpt) = radn_dn(icol,nlay,igpt)*sfc_albedo(icol,igpt) + source_sfc(icol,igpt);

            // Upward propagation
            for (int ilev=nlay-1; ilev>=0; ilev--) {
                radn_up(icol,ilev,igpt) = trans(icol,ilev  ,igpt)*radn_up(icol,ilev+1,igpt) + source_up(icol,ilev,igpt);
            }
        });
    } else {
        // Top of domain is index nlay+1
        flat_for(ncol, ngpt, [=] AMREX_GPU_DEVICE (int icol, int igpt) noexcept
        {
            // Downward propagation
            for (int ilev=nlay-1; ilev>=0; ilev--) {
                radn_dn(icol,ilev,igpt) = trans(icol,ilev  ,igpt)*radn_dn(icol,ilev+1,igpt) + source_dn(icol,ilev,igpt);
            }

            // Surface reflection and emission
            radn_up(icol,0,igpt) = radn_dn(icol,0,igpt)*sfc_albedo(icol,igpt) + source_sfc(icol,igpt);

            // Upward propagation
            for (int ilev=1; ilev<nlay+1; ilev++) {
                radn_up(icol,ilev,igpt) = trans(icol,ilev-1,igpt) * radn_up(icol,ilev-1,igpt) +  source_up(icol,ilev-1,igpt);
            }
        });
    }
}

// Transport of diffuse radiation through a vertically layered atmosphere.
//   Equations are after Shonk and Hogan 2008, doi:10.1175/2007JCLI1940.1 (SH08)
template <typename RealT>
void
lw_solver_noscat (int ncol, int nlay, int ngpt, bool top_at_1,
                  wreal2d<RealT> const& D, real1d<RealT> const& weights, int weight_ind,
                  real3d<RealT> const& tau, real3d<RealT> const& lay_source,
                  real3d<RealT> const& lev_source_inc, real3d<RealT> const& lev_source_dec,
                  wreal2d<RealT> const& sfc_emis, real2d<RealT> const& sfc_src,
                  wreal3d<RealT> const& radn_up, wreal3d<RealT> const& radn_dn)
{
    ScratchArray<RealT,3> tau_loc_s   (ncol,nlay,ngpt);
    ScratchArray<RealT,3> trans_s     (ncol,nlay,ngpt);
    ScratchArray<RealT,3> source_dn_s (ncol,nlay,ngpt);
    ScratchArray<RealT,3> source_up_s (ncol,nlay,ngpt);
    ScratchArray<RealT,2> source_sfc_s(ncol,     ngpt);
    ScratchArray<RealT,2> sfc_albedo_s(ncol,     ngpt);
    auto const& tau_loc    = tau_loc_s.array();
    auto const& trans      = trans_s.array();
    auto const& source_dn  = source_dn_s.array();
    auto const& source_up  = source_up_s.array();
    auto const& source_sfc = source_sfc_s.array();
    auto const& sfc_albedo = sfc_albedo_s.array();

    RealT tau_thresh = std::sqrt( std::numeric_limits<RealT>::epsilon() );

    RealT constexpr pi = M_PI;

    // Which way is up?
    // Level Planck sources for upward and downward radiation
    // When top_at_1, lev_source_up => lev_source_dec
    //                lev_source_dn => lev_source_inc, and vice-versa
    const int top_level = top_at_1 ? 0 : nlay;
    real3d<RealT> const lev_source_up = top_at_1 ? lev_source_dec : lev_source_inc;
    real3d<RealT> const lev_source_dn = top_at_1 ? lev_source_inc : lev_source_dec;

    flat_for(ncol, ngpt, [=] AMREX_GPU_DEVICE (int icol, int igpt) noexcept
    {
        // Transport is for intensity
        //   convert flux at top of domain to intensity assuming azimuthal isotropy
        radn_dn(icol,top_level,igpt) = radn_dn(icol,top_level,igpt)/(2. * pi * weights(weight_ind));

        // Surface albedo, surface source function
        sfc_albedo(icol,igpt) = 1. - sfc_emis(icol,igpt);
        source_sfc(icol,igpt) = sfc_emis(icol,igpt) * sfc_src(icol,igpt);
    });

    flat_for(ncol, nlay, ngpt, [=] AMREX_GPU_DEVICE (int icol, int ilay, int igpt) noexcept
    {
        // Optical path and transmission, used in source function and transport calculations
        tau_loc(icol,ilay,igpt) = tau(icol,ilay,igpt)*D(icol,igpt);
        trans  (icol,ilay,igpt) = std::exp(-tau_loc(icol,ilay,igpt));

        lw_source_noscat_stencil(icol, ilay, igpt,
                                 lay_source, lev_source_up, lev_source_dn,
                                 tau_loc, trans,
                                 source_dn, source_up, tau_thresh);
    });

    // Transport
    lw_transport_noscat(ncol, nlay, ngpt, top_at_1,
                        trans, sfc_albedo, source_dn, source_up, source_sfc,
                        radn_up, radn_dn);

    // Convert intensity to flux assuming azimuthal isotropy and quadrature weight
    flat_for(ncol, nlay+1, ngpt, [=] AMREX_GPU_DEVICE (int icol, int ilev, int igpt) noexcept
    {
        radn_dn(icol,ilev,igpt) = 2. * pi * weights(weight_ind) * radn_dn(icol,ilev,igpt);
        radn_up(icol,ilev,igpt) = 2. * pi * weights(weight_ind) * radn_up(icol,ilev,igpt);
    });
}

// LW transport, no scattering, multi-angle quadrature
//   Users provide a set of weights and quadrature angles
//   Routine sums over single-angle solutions for each sets of angles/weights
template <typename RealT>
void
lw_solver_noscat_GaussQuad (int ncol, int nlay, int ngpt, bool top_at_1, int nmus,
                            real1d<RealT> const& Ds, real1d<RealT> const& weights,
                            real3d<RealT> const& tau, real3d<RealT> const& lay_source,
                            real3d<RealT> const& lev_source_inc, real3d<RealT> const& lev_source_dec,
                            wreal2d<RealT> const& sfc_emis, real2d<RealT> const& sfc_src,
                            wreal3d<RealT> const& flux_up, wreal3d<RealT> const& flux_dn)
{
    ScratchArray<RealT,3> radn_dn_s (ncol,nlay+1,ngpt);
    ScratchArray<RealT,3> radn_up_s (ncol,nlay+1,ngpt);
    ScratchArray<RealT,2> Ds_ncol_s (ncol,       ngpt);
    ScratchArray<RealT,2> flux_top_s(ncol,       ngpt);
    auto const& radn_dn  = radn_dn_s.array();
    auto const& radn_up  = radn_up_s.array();
    auto const& Ds_ncol  = Ds_ncol_s.array();
    auto const& flux_top = flux_top_s.array();

    flat_for(ncol, ngpt, [=] AMREX_GPU_DEVICE (int icol, int igpt) noexcept
    {
        Ds_ncol(icol, igpt) = Ds(0);
    });

    lw_solver_noscat(ncol, nlay, ngpt,
                     top_at_1, Ds_ncol, weights, 0, tau,
                     lay_source, lev_source_inc, lev_source_dec, sfc_emis, sfc_src,
                     flux_up, flux_dn);

    // For more than one angle use local arrays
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
                         top_at_1, Ds_ncol, weights, imu, tau,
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
