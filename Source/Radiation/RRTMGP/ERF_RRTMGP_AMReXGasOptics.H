#ifndef ERF_RRTMGP_AMREX_GAS_OPTICS_H
#define ERF_RRTMGP_AMREX_GAS_OPTICS_H

/**
 * AMReX port of RRTMGP gas-optics kernels, from the RRTMGP_ENABLE_KOKKOS path of
 * Submodules/RRTMGP/cpp/rrtmgp/kernels/mo_gas_optics_kernels.h.
 *
 * As in ERF_RRTMGP_AMReXLWSolver.H, the kernel bodies are copied with the
 * arithmetic and its order unchanged, so that the two versions can be compared
 * bit for bit.
 */

#include "ERF_RRTMGP_AMReXArray.H"

namespace rrtmgp::amrex_port {

/**
 * Optical depth of the major species, added into tau(ngpt,nlay,ncol), from the
 * interpolation coefficients computed by interpolation(). The table kmajor is
 * (ngpt, neta, npres+1, ntemp); fmajor is (2,2,2,nflav,ncol,nlay).
 */
template <typename RealT>
void
gas_optical_depths_major (int ncol, int nlay, int ngpt,
                          Array<int const, 2>   const& gpoint_flavor,
                          Array<RealT const, 4> const& kmajor,
                          Array<RealT const, 4> const& col_mix,
                          Array<RealT const, 6> const& fmajor,
                          Array<int const, 4>   const& jeta,
                          Array<bool const, 2>  const& tropo,
                          Array<int const, 2>   const& jtemp,
                          Array<int const, 2>   const& jpress,
                          Array<RealT, 3>       const& tau)
{
    flat_for(ngpt, ncol, nlay, [=] AMREX_GPU_DEVICE (int igpt, int icol, int ilay) noexcept
    {
        int itropo = tropo(icol,ilay) ? 0 : 1;

        // binary species parameter (eta) and col_mix depend on band flavor
        int iflav = gpoint_flavor(itropo, igpt);
        // interpolation in temperature, pressure, and eta
        int jpress_loc = jpress(icol,ilay)+itropo;
        int jtemp_loc  = jtemp (icol,ilay);

        // inlined interpolate3D
        RealT tau_major = col_mix(0,iflav,icol,ilay) * (
          fmajor(0,0,0,iflav,icol,ilay) * kmajor(igpt, jeta(0,iflav,icol,ilay)  , jpress_loc-1, jtemp_loc  ) +
          fmajor(1,0,0,iflav,icol,ilay) * kmajor(igpt, jeta(0,iflav,icol,ilay)+1, jpress_loc-1, jtemp_loc  ) +
          fmajor(0,1,0,iflav,icol,ilay) * kmajor(igpt, jeta(0,iflav,icol,ilay)  , jpress_loc  , jtemp_loc  ) +
          fmajor(1,1,0,iflav,icol,ilay) * kmajor(igpt, jeta(0,iflav,icol,ilay)+1, jpress_loc  , jtemp_loc  ) ) +
          col_mix(1,iflav,icol,ilay) * (
            fmajor(0,0,1,iflav,icol,ilay) * kmajor(igpt, jeta(1,iflav,icol,ilay)  , jpress_loc-1, jtemp_loc+1) +
            fmajor(1,0,1,iflav,icol,ilay) * kmajor(igpt, jeta(1,iflav,icol,ilay)+1, jpress_loc-1, jtemp_loc+1) +
            fmajor(0,1,1,iflav,icol,ilay) * kmajor(igpt, jeta(1,iflav,icol,ilay)  , jpress_loc  , jtemp_loc+1) +
            fmajor(1,1,1,iflav,icol,ilay) * kmajor(igpt, jeta(1,iflav,icol,ilay)+1, jpress_loc  , jtemp_loc+1) );

        tau(igpt,ilay,icol) += tau_major;
    });
}

} // namespace rrtmgp::amrex_port
#endif
