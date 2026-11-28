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

#include <AMReX_Algorithm.H>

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

/**
 * One dimensional interpolation in the table, returning all values along its second
 * dimension. The Kokkos version writes through a subview res(:) of
 * planck_function(:, ilev, icol); here the indices are passed instead.
 */
template <typename RealT>
AMREX_GPU_DEVICE AMREX_FORCE_INLINE
void
interpolate1D (RealT val, RealT offset, RealT delta, Array<RealT const, 2> const& table,
               Array<RealT, 3> const& res, int ilev, int icol, int tab_d1, int tab_d2) noexcept
{
    RealT val0 = (val - offset) / delta;
    RealT frac = val0 - int(val0); // get fractional part
    int index = amrex::min(tab_d1-1, amrex::max(1, (int)(val0)+1)) - 1; // limit the index range
    for (int i=0; i<tab_d2; i++) {
        res(i,ilev,icol) = table(index,i) + frac * (table(index+1,i) - table(index,i));
    }
}

/**
 * Planck source functions at the surface, layers and levels, all (ngpt, ..., ncol):
 * the fraction of each band's Planck irradiance in each g-point, interpolated from
 * pfracin, times the band's Planck irradiance at the local temperature,
 * interpolated from totplnk.
 */
template <typename RealT>
void
compute_Planck_source (int ncol, int nlay, int nbnd, int ngpt, int nPlanckTemp,
                       Array<RealT const, 2> const& tlay,
                       Array<RealT const, 2> const& tlev,
                       Array<RealT const, 1> const& tsfc,
                       int sfc_lay,
                       Array<RealT const, 6> const& fmajor,
                       Array<int const, 4>   const& jeta,
                       Array<bool const, 2>  const& tropo,
                       Array<int const, 2>   const& jtemp,
                       Array<int const, 2>   const& jpress,
                       Array<int const, 1>   const& gpoint_bands,
                       Array<RealT const, 4> const& pfracin,
                       RealT temp_ref_min, RealT totplnk_delta,
                       Array<RealT const, 2> const& totplnk,
                       Array<int const, 2>   const& gpoint_flavor,
                       Array<RealT, 2>       const& sfc_src,
                       Array<RealT, 3>       const& lay_src,
                       Array<RealT, 3>       const& lev_src_inc,
                       Array<RealT, 3>       const& lev_src_dec)
{
    ScratchArray<RealT,3> pfrac_s          (ngpt, nlay  , ncol);
    ScratchArray<RealT,3> planck_function_s(nbnd, nlay+1, ncol);
    auto const& pfrac           = pfrac_s.array();
    auto const& planck_function = planck_function_s.array();

    // Calculation of fraction of band's Planck irradiance associated with each g-point
    flat_for(ngpt, ncol, nlay, [=] AMREX_GPU_DEVICE (int igpt, int icol, int ilay) noexcept
    {
        // itropo = 0 lower atmosphere; itropo = 1 upper atmosphere
        int itropo = tropo(icol,ilay) ? 0 : 1;
        int iflav = gpoint_flavor(itropo, igpt); //eta interpolation depends on band's flavor
        // interpolation in temperature, pressure, and eta
        int jpress_loc = jpress(icol,ilay)+itropo;
        int jtemp_loc  = jtemp(icol,ilay);

        // inlining interpolate3D
        pfrac(igpt,ilay,icol) = (
           fmajor(0,0,0,iflav,icol,ilay) * pfracin(igpt, jeta(0,iflav,icol,ilay)  , jpress_loc-1, jtemp_loc  ) +
           fmajor(1,0,0,iflav,icol,ilay) * pfracin(igpt, jeta(0,iflav,icol,ilay)+1, jpress_loc-1, jtemp_loc  ) +
           fmajor(0,1,0,iflav,icol,ilay) * pfracin(igpt, jeta(0,iflav,icol,ilay)  , jpress_loc  , jtemp_loc  ) +
           fmajor(1,1,0,iflav,icol,ilay) * pfracin(igpt, jeta(0,iflav,icol,ilay)+1, jpress_loc  , jtemp_loc  ) ) +
         ( fmajor(0,0,1,iflav,icol,ilay) * pfracin(igpt, jeta(1,iflav,icol,ilay)  , jpress_loc-1, jtemp_loc+1) +
           fmajor(1,0,1,iflav,icol,ilay) * pfracin(igpt, jeta(1,iflav,icol,ilay)+1, jpress_loc-1, jtemp_loc+1) +
           fmajor(0,1,1,iflav,icol,ilay) * pfracin(igpt, jeta(1,iflav,icol,ilay)  , jpress_loc  , jtemp_loc+1) +
           fmajor(1,1,1,iflav,icol,ilay) * pfracin(igpt, jeta(1,iflav,icol,ilay)+1, jpress_loc  , jtemp_loc+1) );
    });

    // Planck function by band for the surface
    amrex::ParallelFor(ncol, [=] AMREX_GPU_DEVICE (int icol) noexcept
    {
        interpolate1D(tsfc(icol), temp_ref_min, totplnk_delta, totplnk, planck_function, 0, icol, nPlanckTemp, nbnd);
    });
    // Map to g-points
    flat_for(ngpt, ncol, [=] AMREX_GPU_DEVICE (int igpt, int icol) noexcept
    {
        sfc_src(igpt,icol) = pfrac(igpt,sfc_lay,icol) * planck_function(gpoint_bands(igpt), 0, icol);
    });

    // Layer source irradiance for g-point, equals band irradiance x fraction for g-point
    flat_for(ncol, nlay, [=] AMREX_GPU_DEVICE (int icol, int ilay) noexcept
    {
        interpolate1D(tlay(icol,ilay), temp_ref_min, totplnk_delta, totplnk, planck_function, ilay, icol, nPlanckTemp, nbnd);
    });
    // Map to g-points
    flat_for(ngpt, nlay, ncol, [=] AMREX_GPU_DEVICE (int igpt, int ilay, int icol) noexcept
    {
        lay_src(igpt,ilay,icol  ) = pfrac(igpt,ilay,icol  ) * planck_function(gpoint_bands(igpt),ilay,icol);
    });

    // Level source irradiances for each g-point, one each for upward and downward paths
    amrex::ParallelFor(ncol, [=] AMREX_GPU_DEVICE (int icol) noexcept
    {
        interpolate1D(tlev(icol,0), temp_ref_min, totplnk_delta, totplnk, planck_function, 0, icol, nPlanckTemp, nbnd);
    });
    flat_for(ncol, nlay, [=] AMREX_GPU_DEVICE (int icol, int ilay) noexcept
    {
        interpolate1D(tlev(icol,ilay+1), temp_ref_min, totplnk_delta, totplnk, planck_function, ilay+1, icol, nPlanckTemp, nbnd);
    });
    // Map to g-points. As in the Kokkos version, every icol also writes icol+1, so
    // entries are written twice, with the same value both times.
    flat_for(ngpt, nlay, ncol, [=] AMREX_GPU_DEVICE (int igpt, int ilay, int icol) noexcept
    {
        lev_src_dec(igpt,ilay,icol  ) = pfrac(igpt,ilay,icol  ) * planck_function(gpoint_bands(igpt),ilay,  icol  );
        lev_src_inc(igpt,ilay,icol  ) = pfrac(igpt,ilay,icol  ) * planck_function(gpoint_bands(igpt),ilay+1,icol  );
        if (icol < ncol-1) {
            lev_src_dec(igpt,ilay,icol+1) = pfrac(igpt,ilay,icol+1) * planck_function(gpoint_bands(igpt),ilay,  icol+1);
            lev_src_inc(igpt,ilay,icol+1) = pfrac(igpt,ilay,icol+1) * planck_function(gpoint_bands(igpt),ilay+1,icol+1);
        }
    });
}

} // namespace rrtmgp::amrex_port
#endif
