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

/**
 * Optical depth of the minor species in the lower (idx_tropo = 0) or upper
 * (idx_tropo = 1) atmosphere, added into tau(ngpt,nlay,ncol). The Kokkos version
 * is a 2D MDRangePolicy over (icol, ilay) with ilay fastest for LayoutRight,
 * which flat_for(ncol, nlay) reproduces. Each (icol, ilay) owns its tau entries,
 * and the loops over minor gases and g-points stay serial inside it, so the sums
 * happen in the same order.
 */
template <typename RealT>
void
gas_optical_depths_minor (int ncol, int nlay, int idx_h2o, int idx_tropo,
                          Array<int const, 2>   const& gpt_flv,
                          Array<RealT const, 3> const& kminor,
                          Array<int const, 2>   const& minor_limits_gpt,
                          Array<bool const, 1>  const& minor_scales_with_density,
                          Array<bool const, 1>  const& scale_by_complement,
                          Array<int const, 1>   const& idx_minor,
                          Array<int const, 1>   const& idx_minor_scaling,
                          Array<int const, 1>   const& kminor_start,
                          Array<RealT const, 2> const& play,
                          Array<RealT const, 2> const& tlay,
                          Array<RealT const, 3> const& col_gas,
                          Array<RealT const, 5> const& fminor,
                          Array<int const, 4>   const& jeta,
                          Array<int const, 2>   const& layer_limits,
                          Array<int const, 2>   const& jtemp,
                          Array<RealT, 3>       const& tau)
{
    RealT constexpr PaTohPa = 0.01;

    int extent = scale_by_complement.extent(0);

    flat_for(ncol, nlay, [=] AMREX_GPU_DEVICE (int icol, int ilay) noexcept
    {
        // This check skips individual columns with no pressures in range
        if ( layer_limits(icol,0) <= -1 || ilay < layer_limits(icol,0) || ilay > layer_limits(icol,1) ) {
        } else {
            RealT myplay  = play (icol,ilay);
            RealT mytlay  = tlay (icol,ilay);
            int  myjtemp = jtemp(icol,ilay);
            RealT mycol_gas_h2o = col_gas(icol,ilay,idx_h2o+1);
            RealT mycol_gas_0   = col_gas(icol,ilay,0);

            for (int imnr=0; imnr<extent; imnr++) {
                RealT scaling = col_gas(icol,ilay,idx_minor(imnr)+1);
                if (minor_scales_with_density(imnr)) {
                    // NOTE: P needed in hPa to properly handle density scaling.
                    scaling = scaling * (PaTohPa * myplay/mytlay);

                    if (idx_minor_scaling(imnr) > -1) {  // there is a second gas that affects this gas's absorption
                        RealT mycol_gas_imnr = col_gas(icol,ilay,idx_minor_scaling(imnr)+1);
                        RealT vmr_fact = 1. / mycol_gas_0;
                        RealT dry_fact = 1. / (1. + mycol_gas_h2o * vmr_fact);
                        // scale by density of special gas
                        if (scale_by_complement(imnr)) { // scale by densities of all gases but the special one
                            scaling = scaling * (1. - mycol_gas_imnr * vmr_fact * dry_fact);
                        } else {
                            scaling = scaling *       mycol_gas_imnr * vmr_fact * dry_fact;
                        }
                    }
                } // minor_scales_with_density(imnr)

                // What is the starting point in the stored array of minor absorption coefficients?
                int minor_start = kminor_start(imnr);
                // Which gpoint range does this minor gas affect?
                int gptS = minor_limits_gpt(0,imnr);
                int gptE = minor_limits_gpt(1,imnr);
                for (int igpt=gptS; igpt<=gptE; igpt++) {
                    // Interpolation of absorption coefficient and calculation of optical depth
                    int iflav = gpt_flv(idx_tropo,igpt); // eta interpolation depends on flavor
                    int minor_loc = minor_start + (igpt - gptS); // add offset to starting point
                    // Inlined interpolate2D
                    RealT kminor_loc =
                      fminor(0,0,iflav,icol,ilay) * kminor(minor_loc, jeta(0,iflav,icol,ilay)  , myjtemp  ) +
                      fminor(1,0,iflav,icol,ilay) * kminor(minor_loc, jeta(0,iflav,icol,ilay)+1, myjtemp  ) +
                      fminor(0,1,iflav,icol,ilay) * kminor(minor_loc, jeta(1,iflav,icol,ilay)  , myjtemp+1) +
                      fminor(1,1,iflav,icol,ilay) * kminor(minor_loc, jeta(1,iflav,icol,ilay)+1, myjtemp+1);
                    RealT tau_minor = kminor_loc * scaling;
                    tau(igpt,ilay,icol) += tau_minor;
                }
            }
        }
    });
}

} // namespace rrtmgp::amrex_port
#endif
