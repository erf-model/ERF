#ifndef ERF_RRTMGP_AMREX_GAS_OPTICS_H
#define ERF_RRTMGP_AMREX_GAS_OPTICS_H

/**
 * AMReX port of RRTMGP gas-optics kernels, from the RRTMGP_ENABLE_KOKKOS path of
 * Submodules/RRTMGP/cpp/rrtmgp/kernels/mo_gas_optics_kernels.h.
 *
 * As in ERF_RRTMGP_AMReXLWSolver.H, the kernel bodies are copied with the
 * arithmetic and its order unchanged, so that the two versions can be compared
 * bit for bit. Unlike RRTMGP, which computes the optical depths and the Planck
 * sources by g-point first, (ngpt,nlay,ncol), and then transposes them, these
 * write them in the (ncol,nlay,ngpt) layout of the solvers, so no transposes are
 * needed; that changes only where each value is stored.
 *
 * The optical depths of the major and minor species, and the Planck sources (LW) or
 * the Rayleigh scattering and the 2-stream properties (SW), are computed in one
 * kernel by (column, layer, g-point), gas_optics_kernel_lw or _sw, which makes the
 * sums of the separate RRTMGP kernels in the same order.
 */

#include "ERF_RRTMGP_AMReXArray.H"

#include <AMReX_Algorithm.H>
#include <AMReX_GpuLaunch.H>

#include <cmath>
#include <limits>

namespace rrtmgp::amrex_port {

/**
 * Interpolation indices and weights in temperature, pressure and eta for every
 * column and layer: jtemp, jpress and tropo (ncol,nlay), jeta (2,nflav,ncol,nlay),
 * col_mix (2,nflav,ncol,nlay), fminor (2,2,nflav,ncol,nlay) and fmajor
 * (2,2,2,nflav,ncol,nlay). The Kokkos version calls log and fmod unqualified on
 * RealT values; std::log and std::fmod are the same functions for double.
 */
template <typename RealT>
void
interpolation (int ncol, int nlay, int nflav, int neta, int npres, int ntemp,
               Array<int const, 2>   const& flavor,
               Array<RealT const, 1> const& press_ref_log,
               Array<RealT const, 1> const& temp_ref,
               RealT press_ref_log_delta, RealT temp_ref_min,
               RealT temp_ref_delta, RealT press_ref_trop_log,
               Array<RealT const, 3> const& vmr_ref,
               Array<RealT const, 2> const& play,
               Array<RealT const, 2> const& tlay,
               Array<RealT const, 3> const& col_gas,
               Array<int, 2>         const& jtemp,
               Array<RealT, 6>       const& fmajor,
               Array<RealT, 5>       const& fminor,
               Array<RealT, 4>       const& col_mix,
               Array<bool, 2>        const& tropo,
               Array<int, 4>         const& jeta,
               Array<int, 2>         const& jpress)
{
    ScratchArray<RealT,2> ftemp_s (ncol, nlay);
    ScratchArray<RealT,2> fpress_s(ncol, nlay);
    auto const& ftemp  = ftemp_s.array();
    auto const& fpress = fpress_s.array();

    RealT tiny = std::numeric_limits<RealT>::min();

    flat_for(ncol, nlay, [=] AMREX_GPU_DEVICE (int icol, int ilay) noexcept
    {
        // index and factor for temperature interpolation
        jtemp(icol,ilay) = (int) ((tlay(icol,ilay) - (temp_ref_min - temp_ref_delta)) / temp_ref_delta);
        jtemp(icol,ilay) = amrex::min(ntemp - 1, amrex::max(1, jtemp(icol,ilay))) - 1; // limit the index range
        ftemp(icol,ilay) = (tlay(icol,ilay) - temp_ref(jtemp(icol,ilay))) / temp_ref_delta;

        // index and factor for pressure interpolation
        RealT locpress = 1. + (std::log(play(icol,ilay)) - press_ref_log(0)) / press_ref_log_delta;
        jpress(icol,ilay) = amrex::min(npres-1, amrex::max(1, (int)(locpress)));
        fpress(icol,ilay) = locpress - (RealT)(jpress(icol,ilay));

        // determine if in lower or upper part of atmosphere
        tropo(icol,ilay) = std::log(play(icol,ilay)) > press_ref_trop_log;
    });

    flat_for(2, nflav, ncol, nlay, [=] AMREX_GPU_DEVICE (int itemp, int iflav, int icol, int ilay) noexcept
    {
        // itropo = 0 lower atmosphere; itropo = 1 upper atmosphere
        int itropo = tropo(icol,ilay) ? 0 : 1;
        auto igases1 = flavor(0,iflav);
        auto igases2 = flavor(1,iflav);

        // compute interpolation fractions needed for lower, then upper reference temperature level
        // compute binary species parameter (eta) for flavor and temperature and
        //  associated interpolation index and factors
        RealT ratio_eta_half = vmr_ref(itropo,igases1+1,(jtemp(icol,ilay)+itemp)) /
                               vmr_ref(itropo,igases2+1,(jtemp(icol,ilay)+itemp));
        col_mix(itemp,iflav,icol,ilay) = col_gas(icol,ilay,igases1+1) + ratio_eta_half * col_gas(icol,ilay,igases2+1);
        RealT eta = (col_mix(itemp,iflav,icol,ilay) > 2. * tiny)
            ? col_gas(icol,ilay,igases1+1) / col_mix(itemp,iflav,icol,ilay) : 0.5;
        RealT loceta = eta * (neta-1.0);
        jeta(itemp,iflav,icol,ilay) = amrex::min((int)(loceta)+1, neta-1) - 1;
        RealT feta = std::fmod(loceta, 1.0);
        // compute interpolation fractions needed for minor species
        RealT ftemp_term = ((2.0 - (itemp+1)) + (2.0 * (itemp+1) - 3.0 ) * ftemp(icol,ilay));
        fminor(0,itemp,iflav,icol,ilay) = (1. - feta) * ftemp_term;
        fminor(1,itemp,iflav,icol,ilay) =       feta  * ftemp_term;
        // compute interpolation fractions needed for major species
        fmajor(0,0,itemp,iflav,icol,ilay) = (1. - fpress(icol,ilay)) * fminor(0,itemp,iflav,icol,ilay);
        fmajor(1,0,itemp,iflav,icol,ilay) = (1. - fpress(icol,ilay)) * fminor(1,itemp,iflav,icol,ilay);
        fmajor(0,1,itemp,iflav,icol,ilay) =       fpress(icol,ilay)  * fminor(0,itemp,iflav,icol,ilay);
        fmajor(1,1,itemp,iflav,icol,ilay) =       fpress(icol,ilay)  * fminor(1,itemp,iflav,icol,ilay);
    });
}

/**
 * One dimensional interpolation in the table, returning all values along its second
 * dimension. The Kokkos version writes through a subview res(:) of
 * planck_function(:, ilev, icol); here the indices are passed instead, and res is
 * (ncol,nlev,nbnd).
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
        res(icol,ilev,i) = table(index,i) + frac * (table(index+1,i) - table(index,i));
    }
}

/**
 * The minor-species tables of the lower (0) or upper (1) atmosphere, as in RadTables,
 * with the layer limits (ncol,2) of that part of the atmosphere in each column
 */
template <typename RealT>
struct MinorSpecies
{
    Array<RealT const, 3> kminor;            // (ntemp,neta,the g-points of the minor gases)
    Array<int const, 2>   minor_limits_gpt;  // (2,nminor)
    Array<bool const, 1>  minor_scales_with_density;
    Array<bool const, 1>  scale_by_complement;
    Array<int const, 1>   idx_minor;
    Array<int const, 1>   idx_minor_scaling;
    Array<int const, 1>   kminor_start;
    Array<int const, 1>   gpt_minor_offset;  // (ngpt+1), see index_minors_by_gpoint
    Array<int const, 1>   gpt_minors;
    Array<int const, 2>   layer_limits;      // (ncol,2)
};

/**
 * The two halves, at jtemp and jtemp+1, of the inlined interpolate3D of the
 * Kokkos version in the table (ntemp,npres+1,neta,ngpt), the reverse of RRTMGP's
 * order (see order_by_gpoint), with the weights fmajor (2,2,2,nflav,ncol,nlay)
 */
template <typename RealT>
AMREX_GPU_DEVICE AMREX_FORCE_INLINE
void
interpolate3D_halves (Array<RealT const, 4> const& table, Array<RealT const, 6> const& fmajor,
                      Array<int const, 4> const& jeta, int iflav, int icol, int ilay,
                      int jtemp_loc, int jpress_loc, int igpt, RealT& h0, RealT& h1) noexcept
{
    h0 = fmajor(0,0,0,iflav,icol,ilay) * table(jtemp_loc, jpress_loc-1, jeta(0,iflav,icol,ilay), igpt) +
         fmajor(1,0,0,iflav,icol,ilay) * table(jtemp_loc, jpress_loc-1, jeta(0,iflav,icol,ilay)+1, igpt) +
         fmajor(0,1,0,iflav,icol,ilay) * table(jtemp_loc, jpress_loc, jeta(0,iflav,icol,ilay), igpt) +
         fmajor(1,1,0,iflav,icol,ilay) * table(jtemp_loc, jpress_loc, jeta(0,iflav,icol,ilay)+1, igpt);
    h1 = fmajor(0,0,1,iflav,icol,ilay) * table(jtemp_loc+1, jpress_loc-1, jeta(1,iflav,icol,ilay), igpt) +
         fmajor(1,0,1,iflav,icol,ilay) * table(jtemp_loc+1, jpress_loc-1, jeta(1,iflav,icol,ilay)+1, igpt) +
         fmajor(0,1,1,iflav,icol,ilay) * table(jtemp_loc+1, jpress_loc, jeta(1,iflav,icol,ilay), igpt) +
         fmajor(1,1,1,iflav,icol,ilay) * table(jtemp_loc+1, jpress_loc, jeta(1,iflav,icol,ilay)+1, igpt);
}

/**
 * Add into tau the optical depth of the minor species of the lower (idx_tropo = 0)
 * or upper (idx_tropo = 1) atmosphere at (icol, ilay, igpt), as
 * gas_optical_depths_minor of the Kokkos version does: it loops over the minor
 * gases and their g-points, and so adds those of each g-point in the order of the
 * gases, which is the order of m.gpt_minors.
 */
template <typename RealT>
AMREX_GPU_DEVICE AMREX_FORCE_INLINE
void
add_tau_minor (RealT& tau, MinorSpecies<RealT> const& m, int idx_tropo, int idx_h2o,
               Array<int const, 2> const& gpt_flv, Array<RealT const, 2> const& play,
               Array<RealT const, 2> const& tlay, Array<RealT const, 3> const& col_gas,
               Array<RealT const, 5> const& fminor, Array<int const, 4> const& jeta,
               Array<int const, 2> const& jtemp, int icol, int ilay, int igpt) noexcept
{
    RealT constexpr PaTohPa = 0.01;

    // This check skips individual columns with no pressures in range
    if ( m.layer_limits(icol,0) <= -1 || ilay < m.layer_limits(icol,0) || ilay > m.layer_limits(icol,1) ) {
        return;
    }
    RealT myplay  = play (icol,ilay);
    RealT mytlay  = tlay (icol,ilay);
    int  myjtemp = jtemp(icol,ilay);
    RealT mycol_gas_h2o = col_gas(icol,ilay,idx_h2o+1);
    RealT mycol_gas_0   = col_gas(icol,ilay,0);

    for (int j = m.gpt_minor_offset(igpt); j < m.gpt_minor_offset(igpt+1); j++) {
        const int imnr = m.gpt_minors(j);
        RealT scaling = col_gas(icol,ilay,m.idx_minor(imnr)+1);
        if (m.minor_scales_with_density(imnr)) {
            // NOTE: P needed in hPa to properly handle density scaling.
            scaling = scaling * (PaTohPa * myplay/mytlay);

            if (m.idx_minor_scaling(imnr) > -1) {  // there is a second gas that affects this gas's absorption
                RealT mycol_gas_imnr = col_gas(icol,ilay,m.idx_minor_scaling(imnr)+1);
                RealT vmr_fact = 1. / mycol_gas_0;
                RealT dry_fact = 1. / (1. + mycol_gas_h2o * vmr_fact);
                // scale by density of special gas
                if (m.scale_by_complement(imnr)) { // scale by densities of all gases but the special one
                    scaling = scaling * (1. - mycol_gas_imnr * vmr_fact * dry_fact);
                } else {
#ifdef AMREX_USE_FLOAT
                    // Group the dimensionless ratio first: scaling and mycol_gas_imnr are
                    // both column amounts, and their product overflows single precision
                    // (#5470). Double precision keeps the library's order, so that it
                    // matches the Kokkos backend bit for bit.
                    scaling = scaling *      (mycol_gas_imnr * vmr_fact * dry_fact);
#else
                    scaling = scaling *       mycol_gas_imnr * vmr_fact * dry_fact;
#endif
                }
            }
        } // minor_scales_with_density(imnr)

        // What is the starting point in the stored array of minor absorption coefficients?
        int minor_start = m.kminor_start(imnr);
        // Which gpoint range does this minor gas affect?
        int gptS = m.minor_limits_gpt(0,imnr);
        // Interpolation of absorption coefficient and calculation of optical depth
        int iflav = gpt_flv(idx_tropo,igpt); // eta interpolation depends on flavor
        int minor_loc = minor_start + (igpt - gptS); // add offset to starting point
        // Inlined interpolate2D
        RealT kminor_loc =
          fminor(0,0,iflav,icol,ilay) * m.kminor(myjtemp, jeta(0,iflav,icol,ilay), minor_loc) +
          fminor(1,0,iflav,icol,ilay) * m.kminor(myjtemp, jeta(0,iflav,icol,ilay)+1, minor_loc) +
          fminor(0,1,iflav,icol,ilay) * m.kminor(myjtemp+1, jeta(1,iflav,icol,ilay), minor_loc) +
          fminor(1,1,iflav,icol,ilay) * m.kminor(myjtemp+1, jeta(1,iflav,icol,ilay)+1, minor_loc);
        RealT tau_minor = kminor_loc * scaling;
        tau += tau_minor;
    }
}

/**
 * The absorption optical depth at (icol, ilay, igpt): that of the major species,
 * from kmajor (ntemp,npres+1,neta,ngpt) and the interpolation coefficients of
 * interpolation(), plus those of the minor species of the lower and then the upper
 * atmosphere. These are the sums of gas_optical_depths_major and
 * gas_optical_depths_minor of the Kokkos version, in the same order.
 */
template <typename RealT>
AMREX_GPU_DEVICE AMREX_FORCE_INLINE
RealT
tau_absorption (Array<RealT const, 4> const& kmajor, Array<RealT const, 4> const& col_mix,
                Array<RealT const, 6> const& fmajor, Array<int const, 4> const& jeta,
                MinorSpecies<RealT> const& lower, MinorSpecies<RealT> const& upper, int idx_h2o,
                Array<int const, 2> const& gpoint_flavor, Array<RealT const, 2> const& play,
                Array<RealT const, 2> const& tlay, Array<RealT const, 3> const& col_gas,
                Array<RealT const, 5> const& fminor, Array<int const, 2> const& jtemp,
                int icol, int ilay, int igpt, int iflav, int jtemp_loc, int jpress_loc) noexcept
{
    // inlined interpolate3D
    RealT h0, h1;
    interpolate3D_halves(kmajor, fmajor, jeta, iflav, icol, ilay, jtemp_loc, jpress_loc, igpt, h0, h1);
    RealT tau_major = col_mix(0,iflav,icol,ilay) * h0 + col_mix(1,iflav,icol,ilay) * h1;

    RealT tau = 0;
    tau += tau_major;
    add_tau_minor(tau, lower, 0, idx_h2o, gpoint_flavor, play, tlay, col_gas, fminor, jeta, jtemp, icol, ilay, igpt);
    add_tau_minor(tau, upper, 1, idx_h2o, gpoint_flavor, play, tlay, col_gas, fminor, jeta, jtemp, icol, ilay, igpt);
    return tau;
}

/**
 * The LW gas optics by (column, layer, g-point) in one kernel: the absorption
 * optical depth tau (ncol,nlay,ngpt), see tau_absorption, and the Planck sources,
 * the surface one (ncol,ngpt) and those of the layers and levels (ncol,nlay,ngpt).
 * The sources are the fraction of each band's Planck irradiance in each g-point,
 * interpolated from pfracin (ntemp,npres+1,neta,ngpt), times the band's Planck
 * irradiance at the local temperature, interpolated from totplnk, as in
 * compute_Planck_source of the Kokkos version.
 */
template <typename RealT>
void
gas_optics_kernel_lw (int ncol, int nlay, int nbnd, int ngpt, int nPlanckTemp, int idx_h2o,
                      Array<RealT const, 2> const& play, Array<RealT const, 2> const& tlay,
                      Array<RealT const, 2> const& tlev, Array<RealT const, 1> const& tsfc, int sfc_lay,
                      Array<RealT const, 3> const& col_gas,
                      Array<RealT const, 6> const& fmajor, Array<RealT const, 5> const& fminor,
                      Array<RealT const, 4> const& col_mix, Array<int const, 4> const& jeta,
                      Array<bool const, 2> const& tropo, Array<int const, 2> const& jtemp,
                      Array<int const, 2> const& jpress,
                      Array<int const, 2> const& gpoint_flavor, Array<int const, 1> const& gpoint_bands,
                      Array<RealT const, 4> const& kmajor,
                      MinorSpecies<RealT> const& lower, MinorSpecies<RealT> const& upper,
                      Array<RealT const, 4> const& pfracin,
                      RealT temp_ref_min, RealT totplnk_delta, Array<RealT const, 2> const& totplnk,
                      Array<RealT, 3> const& tau,
                      Array<RealT, 2> const& sfc_src, Array<RealT, 3> const& lay_src,
                      Array<RealT, 3> const& lev_src_inc, Array<RealT, 3> const& lev_src_dec)
{
    // Planck function by band for the surface, the layers and the levels
    ScratchArray<RealT,3> planck_sfc_s(ncol, 1     , nbnd);
    ScratchArray<RealT,3> planck_lay_s(ncol, nlay  , nbnd);
    ScratchArray<RealT,3> planck_lev_s(ncol, nlay+1, nbnd);
    auto const& planck_sfc = planck_sfc_s.array();
    auto const& planck_lay = planck_lay_s.array();
    auto const& planck_lev = planck_lev_s.array();
    amrex::ParallelFor(ncol, [=] AMREX_GPU_DEVICE (int icol) noexcept
    {
        interpolate1D(tsfc(icol), temp_ref_min, totplnk_delta, totplnk, planck_sfc, 0, icol, nPlanckTemp, nbnd);
        interpolate1D(tlev(icol,0), temp_ref_min, totplnk_delta, totplnk, planck_lev, 0, icol, nPlanckTemp, nbnd);
    });
    flat_for(ncol, nlay, [=] AMREX_GPU_DEVICE (int icol, int ilay) noexcept
    {
        interpolate1D(tlay(icol,ilay), temp_ref_min, totplnk_delta, totplnk, planck_lay, ilay, icol, nPlanckTemp, nbnd);
        interpolate1D(tlev(icol,ilay+1), temp_ref_min, totplnk_delta, totplnk, planck_lev, ilay+1, icol, nPlanckTemp, nbnd);
    });

    flat_for(ncol, nlay, ngpt, [=] AMREX_GPU_DEVICE (int icol, int ilay, int igpt) noexcept
    {
        // itropo = 0 lower atmosphere; itropo = 1 upper atmosphere
        int itropo = tropo(icol,ilay) ? 0 : 1;
        // binary species parameter (eta) and col_mix depend on band flavor
        int iflav = gpoint_flavor(itropo, igpt);
        // interpolation in temperature, pressure, and eta
        int jpress_loc = jpress(icol,ilay)+itropo;
        int jtemp_loc  = jtemp (icol,ilay);

        tau(icol,ilay,igpt) = tau_absorption(kmajor, col_mix, fmajor, jeta, lower, upper, idx_h2o,
                                             gpoint_flavor, play, tlay, col_gas, fminor, jtemp,
                                             icol, ilay, igpt, iflav, jtemp_loc, jpress_loc);

        // Fraction of band's Planck irradiance associated with each g-point
        RealT h0, h1;
        interpolate3D_halves(pfracin, fmajor, jeta, iflav, icol, ilay, jtemp_loc, jpress_loc, igpt, h0, h1);
        const RealT pfrac = h0 + h1;

        // Source irradiances for the g-point: the band's irradiance times the fraction
        const int ibnd = gpoint_bands(igpt);
        lay_src    (icol,ilay,igpt) = pfrac * planck_lay(icol,ilay  ,ibnd);
        lev_src_dec(icol,ilay,igpt) = pfrac * planck_lev(icol,ilay  ,ibnd);
        lev_src_inc(icol,ilay,igpt) = pfrac * planck_lev(icol,ilay+1,ibnd);
        if (ilay == sfc_lay) {
            sfc_src(icol,igpt) = pfrac * planck_sfc(icol,0,ibnd);
        }
    });
}

/**
 * The SW gas optics by (column, layer, g-point) in one kernel: the absorption
 * optical depth, see tau_absorption, and, when krayl is not empty, the Rayleigh
 * scattering optical depth from krayl (2,ntemp,neta,ngpt), the reverse of RRTMGP's
 * order (see order_by_gpoint), combined into the 2-stream tau, ssa and g
 * (ncol,nlay,ngpt), as compute_tau_rayleigh and combine_and_reorder_2str of the
 * Kokkos version
 */
template <typename RealT>
void
gas_optics_kernel_sw (int ncol, int nlay, int ngpt, int idx_h2o,
                      Array<RealT const, 2> const& play, Array<RealT const, 2> const& tlay,
                      Array<RealT const, 2> const& col_dry, Array<RealT const, 3> const& col_gas,
                      Array<RealT const, 6> const& fmajor, Array<RealT const, 5> const& fminor,
                      Array<RealT const, 4> const& col_mix, Array<int const, 4> const& jeta,
                      Array<bool const, 2> const& tropo, Array<int const, 2> const& jtemp,
                      Array<int const, 2> const& jpress, Array<int const, 2> const& gpoint_flavor,
                      Array<RealT const, 4> const& kmajor,
                      MinorSpecies<RealT> const& lower, MinorSpecies<RealT> const& upper,
                      Array<RealT const, 4> const& krayl,
                      Array<RealT, 3> const& tau, Array<RealT, 3> const& ssa, Array<RealT, 3> const& g)
{
    const bool has_rayleigh = (krayl.extent(0) > 0);
    RealT tiny = std::numeric_limits<RealT>::min();
    flat_for(ncol, nlay, ngpt, [=] AMREX_GPU_DEVICE (int icol, int ilay, int igpt) noexcept
    {
        // itropo = 0 lower atmosphere; itropo = 1 upper atmosphere
        int itropo = tropo(icol,ilay) ? 0 : 1;
        // binary species parameter (eta) and col_mix depend on band flavor
        int iflav = gpoint_flavor(itropo, igpt);
        // interpolation in temperature, pressure, and eta
        int jpress_loc = jpress(icol,ilay)+itropo;
        int jtemp_loc  = jtemp (icol,ilay);

        const RealT tau_abs = tau_absorption(kmajor, col_mix, fmajor, jeta, lower, upper, idx_h2o,
                                             gpoint_flavor, play, tlay, col_gas, fminor, jtemp,
                                             icol, ilay, igpt, iflav, jtemp_loc, jpress_loc);
        if (has_rayleigh) {
            // Inlining interpolate2D
            RealT k = fminor(0,0,iflav,icol,ilay) * krayl(itropo, jtemp(icol,ilay), jeta(0,iflav,icol,ilay), igpt) +
                      fminor(1,0,iflav,icol,ilay) * krayl(itropo, jtemp(icol,ilay), jeta(0,iflav,icol,ilay)+1, igpt) +
                      fminor(0,1,iflav,icol,ilay) * krayl(itropo, jtemp(icol,ilay)+1, jeta(1,iflav,icol,ilay), igpt) +
                      fminor(1,1,iflav,icol,ilay) * krayl(itropo, jtemp(icol,ilay)+1, jeta(1,iflav,icol,ilay)+1, igpt);
            const RealT tau_rayleigh = k * (col_gas(icol,ilay,idx_h2o+1)+col_dry(icol,ilay));

            // Add the Rayleigh optical depth to the absorption one, and set ssa and g
            RealT t = tau_abs + tau_rayleigh;
            tau(icol,ilay,igpt) = t;
            g  (icol,ilay,igpt) = 0.;
            if(t > 2. * tiny) {
                ssa(icol,ilay,igpt) = tau_rayleigh / t;
            } else {
                ssa(icol,ilay,igpt) = 0.;
            }
        } else {
            tau(icol,ilay,igpt) = tau_abs;
            ssa(icol,ilay,igpt) = 0.;
            g  (icol,ilay,igpt) = 0.;
        }
    });
}

} // namespace rrtmgp::amrex_port
#endif
