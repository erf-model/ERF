#ifndef ERF_RRTMGP_AMREX_CLOUD_OPTICS_H
#define ERF_RRTMGP_AMREX_CLOUD_OPTICS_H

/**
 * AMReX port of RRTMGP's LW cloud optics from lookup tables, from the
 * RRTMGP_ENABLE_KOKKOS path of
 * Submodules/RRTMGP/cpp/extensions/cloud_optics/mo_cloud_optics.h
 * (CloudOpticsK::cloud_optics, compute_all_from_table and the 1-stream combine).
 *
 * As in the other ports, the kernel bodies are copied with the arithmetic and its
 * order unchanged, so that the two versions can be compared bit for bit. The Pade
 * form of the coefficients is not ported; ERF loads the lookup tables.
 */

#include "ERF_RRTMGP_AMReXArray.H"

#include <cmath>

namespace rrtmgp::amrex_port {

/**
 * The 2D table (nsize, nbnd) at a fixed last index of a 3D table, which is what
 * the Kokkos version gets from Kokkos::subview(lut_ice, ALL, ALL, icergh-1).
 */
template <typename T>
struct LastIndexSlice
{
    Array<T, 3> a;
    int k;

    [[nodiscard]] AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
    T& operator() (int i, int j) const noexcept { return a(i, j, k); }
};

/**
 * Linearly interpolate values from a lookup table with "nsteps" evenly-spaced
 * elements starting at "offset." The table's second dimension is band.
 * Returns 0 where the mask is false.
 */
template <typename RealT, typename TableT>
void
compute_all_from_table (int ncol, int nlay, int nbnd,
                        Array<RealT const, 2> const& mask,
                        Array<RealT const, 2> const& lwp,
                        Array<RealT const, 2> const& re,
                        int nsteps, RealT step_size, RealT offset,
                        TableT const& tau_table, TableT const& ssa_table, TableT const& asy_table,
                        Array<RealT, 3> const& tau, Array<RealT, 3> const& taussa,
                        Array<RealT, 3> const& taussag)
{
    flat_for(ncol, nlay, nbnd, [=] AMREX_GPU_DEVICE (int icol, int ilay, int ibnd) noexcept
    {
        if (mask(icol,ilay)) {
            int index = std::fmin( std::floor( (re(icol,ilay) - offset) / step_size)+1, nsteps-1.) - 1;
            RealT fint = (re(icol,ilay) - offset)/step_size - index;
            RealT t   = lwp(icol,ilay)    * (tau_table(index,  ibnd) + fint * (tau_table(index+1,ibnd) - tau_table(index,ibnd)));
            RealT ts  = t                 * (ssa_table(index,  ibnd) + fint * (ssa_table(index+1,ibnd) - ssa_table(index,ibnd)));
            taussag(icol,ilay,ibnd) = ts * (asy_table(index,  ibnd) + fint * (asy_table(index+1,ibnd) - asy_table(index,ibnd)));
            taussa (icol,ilay,ibnd) = ts;
            tau    (icol,ilay,ibnd) = t;
        } else {
            tau    (icol,ilay,ibnd) = 0;
            taussa (icol,ilay,ibnd) = 0;
            taussag(icol,ilay,ibnd) = 0;
        }
    });
}

/**
 * LW (1-stream) cloud optical depth by band, tau(ncol,nlay,nbnd), from liquid and
 * ice water paths and effective radii. The liquid tables are (nsize_liq, nbnd); the
 * ice tables are (nsize_ice, nbnd, nrghice), used at roughness index icergh-1.
 */
template <typename RealT>
void
cloud_optics_lw (int ncol, int nlay, int nbnd,
                 Array<RealT const, 2> const& clwp, Array<RealT const, 2> const& ciwp,
                 Array<RealT const, 2> const& reliq, Array<RealT const, 2> const& reice,
                 int liq_nsteps, RealT liq_step_size, RealT radliq_lwr,
                 Array<RealT const, 2> const& lut_extliq, Array<RealT const, 2> const& lut_ssaliq,
                 Array<RealT const, 2> const& lut_asyliq,
                 int ice_nsteps, RealT ice_step_size, RealT radice_lwr,
                 Array<RealT const, 3> const& lut_extice, Array<RealT const, 3> const& lut_ssaice,
                 Array<RealT const, 3> const& lut_asyice, int icergh,
                 Array<RealT, 3> const& optical_props_tau)
{
    ScratchArray<RealT,2> liqmsk_s  (ncol, nlay);
    ScratchArray<RealT,2> icemsk_s  (ncol, nlay);
    ScratchArray<RealT,3> ltau_s    (ncol, nlay, nbnd);
    ScratchArray<RealT,3> ltaussa_s (ncol, nlay, nbnd);
    ScratchArray<RealT,3> ltaussag_s(ncol, nlay, nbnd);
    ScratchArray<RealT,3> itau_s    (ncol, nlay, nbnd);
    ScratchArray<RealT,3> itaussa_s (ncol, nlay, nbnd);
    ScratchArray<RealT,3> itaussag_s(ncol, nlay, nbnd);
    auto const& liqmsk   = liqmsk_s.array();
    auto const& icemsk   = icemsk_s.array();
    auto const& ltau     = ltau_s.array();
    auto const& ltaussa  = ltaussa_s.array();
    auto const& ltaussag = ltaussag_s.array();
    auto const& itau     = itau_s.array();
    auto const& itaussa  = itaussa_s.array();
    auto const& itaussag = itaussag_s.array();

    // Cloud masks; don't need value re values if there's no cloud
    flat_for(ncol, nlay, [=] AMREX_GPU_DEVICE (int icol, int ilay) noexcept
    {
        liqmsk(icol,ilay) = clwp(icol,ilay) > 0.;
        icemsk(icol,ilay) = ciwp(icol,ilay) > 0.;
    });

    using CArr2 = Array<RealT const, 2>;
    // Liquid
    compute_all_from_table<RealT>(ncol, nlay, nbnd, CArr2(liqmsk.p, ncol, nlay), clwp, reliq,
                                  liq_nsteps, liq_step_size, radliq_lwr,
                                  lut_extliq, lut_ssaliq, lut_asyliq, ltau, ltaussa, ltaussag);
    // Ice
    using Slice = LastIndexSlice<RealT const>;
    compute_all_from_table<RealT>(ncol, nlay, nbnd, CArr2(icemsk.p, ncol, nlay), ciwp, reice,
                                  ice_nsteps, ice_step_size, radice_lwr,
                                  Slice{lut_extice, icergh-1}, Slice{lut_ssaice, icergh-1},
                                  Slice{lut_asyice, icergh-1}, itau, itaussa, itaussag);

    // Combine liquid and ice contributions into total cloud optical properties
    flat_for(ncol, nlay, nbnd, [=] AMREX_GPU_DEVICE (int icol, int ilay, int ibnd) noexcept
    {
        // Absorption optical depth  = (1-ssa) * tau = tau - taussa
        optical_props_tau(icol,ilay,ibnd) = (ltau(icol,ilay,ibnd) - ltaussa(icol,ilay,ibnd)) +
                                            (itau(icol,ilay,ibnd) - itaussa(icol,ilay,ibnd));
    });
}

} // namespace rrtmgp::amrex_port
#endif
