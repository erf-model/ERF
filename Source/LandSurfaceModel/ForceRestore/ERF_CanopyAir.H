#ifndef ERF_CANOPY_AIR_H_
#define ERF_CANOPY_AIR_H_

/**
 * @file ERF_CanopyAir.H
 * @brief Evaporation from the soil under the canopy of the force-restore balance, joined to
 * the leaves through the air inside the canopy (erf.radiation.seb_soil_under_canopy).
 *
 * Without it the vegetated fraction of a column transpires and has no soil
 * (erf_surface_moisture::two_source_surface_mixing_ratio). With it the leaves and the soil
 * under them both give vapor to the canopy air, which gives it to the air above, as in
 * Noah-MP (SurfaceEnergyFluxVegetatedMod.F90, ResistanceLeafToGroundMod.F90; He et al. 2023,
 * NCAR/TN-575+STR). The mixing ratio q_c of the canopy air is where the three fluxes balance:
 *
 *   (q_c - q_air) / r_a = (q_sat - q_c) / r_c + (RH_g q_sat - q_c) / (r_u + r_soil),
 *
 * with r_u the aerodynamic resistance between the soil and the canopy air. The leaves see
 * the canopy air's humidity, so r_c depends on q_c and the two are solved together.
 *
 * Two things differ from Noah-MP here. Noah-MP forms q_c with the saturated value at the soil
 * and applies RH_g to the soil's flux alone, so its three fluxes balance only for RH_g = 1; and
 * it forms the stomata's resistance once, at the canopy air it already holds, where the two
 * are solved together here.
 *
 * Noah-MP has a leaf, an under-canopy ground and a bare-ground temperature. The balance has
 * one skin temperature, which stands for all three.
 */

#include <AMReX_Algorithm.H>
#include <AMReX_Extension.H>
#include <AMReX_GpuQualifiers.H>
#include <AMReX_Math.H>
#include <AMReX_REAL.H>

#include <cmath>
#include <limits>

#include "ERF_BallBerry.H"
#include "ERF_SurfaceMoisture.H"

namespace erf_canopy_air {

/**
 * The resistance between the soil and the canopy air times the friction velocity [1], which
 * holds all of it that belongs to the column's vegetation:
 *
 *   r_u u* = h e^a / (a kappa (h - d)) [e^(-a z0g / h) - e^(-a (z0c + d) / h)],
 *   a = sqrt(c_w min(6, VAI) h),  d = 0.65 h,
 *
 * Noah-MP's (ResistanceLeafToGroundMod.F90, GroundRoughnessPropertyMod.F90) without its
 * stability correction under the canopy: that one takes the heat the soil gives the canopy
 * air, and with one temperature for the soil and the leaves there is none.
 *
 * @param[in] height          height of the canopy top h (HVT) [m], > 0
 * @param[in] wind_absorption canopy wind absorption parameter c_w (CWPVT) [1/m]
 * @param[in] vegetation_area leaf plus stem area index VAI [m^2/m^2]
 * @param[in] z0_canopy       roughness length of the vegetation z0c (Z0MVT) [m]
 * @param[in] z0_ground       roughness length of the soil z0g (Z0SOIL) [m]
 * @param[in] kappa           von Karman constant [1]
 */
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
amrex::Real
under_canopy_resistance_times_ustar (const amrex::Real height,
                                     const amrex::Real wind_absorption,
                                     const amrex::Real vegetation_area,
                                     const amrex::Real z0_canopy,
                                     const amrex::Real z0_ground,
                                     const amrex::Real kappa)
{
    using amrex::Real;
    const Real displacement = Real(0.65) * height;
    const Real area = amrex::max(Real(0.0), amrex::min(Real(6.0), vegetation_area));
    const Real a = std::sqrt(wind_absorption * area * height);
    // (1 - e^(-a s)) / a, which is s where no leaf or stem slows the wind.
    const Real s = (z0_canopy + displacement - z0_ground) / height;
    const Real integral = (a > Real(1.0e-4)) ? -std::expm1(-a * s) / a : s;
    return height * std::exp(a * (Real(1.0) - z0_ground / height)) * integral /
           (kappa * (height - displacement));
}

/** The Jarvis canopy resistance as a function of the mixing ratio of the air at the leaf. */
struct JarvisCanopy
{
    amrex::Real r_c_without_vpd; ///< resistance without the vapor-deficit factor [s/m]
    amrex::Real hs;              ///< vapor-deficit parameter HS [1/(kg/kg)]
    amrex::Real q_sat;           ///< saturation mixing ratio at the leaf [kg/kg]

    AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
    amrex::Real operator() (const amrex::Real q) const
    {
        return erf_surface_moisture::canopy_resistance(r_c_without_vpd, hs, q_sat, q);
    }
};

/** The Ball-Berry canopy resistance as a function of the same (the leaf's rel_hum is not used). */
struct BallBerryCanopy
{
    erf_ball_berry::Leaf leaf;
    amrex::Real lai;             ///< leaf area index [m^2/m^2]
    amrex::Real q_sat;           ///< saturation mixing ratio at the leaf [kg/kg]
    amrex::Real rd_on_rv;        ///< ratio of the gas constants of dry air and vapor [1]

    AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
    amrex::Real operator() (const amrex::Real q) const
    {
        erf_ball_berry::Leaf l = leaf;
        l.rel_hum = erf_ball_berry::leaf_relative_humidity(q, q_sat, rd_on_rv);
        const amrex::Real r_max = erf_surface_moisture::no_flux_resistance;
        return erf_ball_berry::canopy_resistance(l, lai, r_max);
    }
};

/** The canopy air and the canopy resistance formed with it. */
struct CanopyAir
{
    amrex::Real q;    ///< mixing ratio of the canopy air [kg/kg]
    amrex::Real r_c;  ///< canopy resistance at that mixing ratio [s/m]
};

/**
 * Solve the balance of the canopy air (see the file comment) for its mixing ratio.
 *
 * For a given r_c the balance gives F(q) = the mean of q_air, q_ground and q_sat weighted by
 * the three conductances, so q_c = F(q_c) lies between the least and the largest of them. With
 * Jarvis stomata the solution is unique (the leaves' flux never falls as the deficit grows).
 * Ball-Berry stomata open in moister air, so rarely (a few columns in 10^4 of random sweeps)
 * more than one q_c balances. The search therefore starts at q_start, the canopy air of the
 * step before, and goes the way the balance pulls it, in steps that double, until the balance
 * changes sign; a secant kept inside the last step finds q_c. A column so usually keeps its
 * solution from step to step. It can go to another when its own ceases to exist or comes close
 * to the unstable one, or when q_start is far from it: after a large change in one step, more
 * easily where few plants grow (the caller divides by the vegetated fraction).
 *
 * @param[in] r_a      aerodynamic resistance between the canopy air and the air above [s/m]
 * @param[in] r_ground resistance between the soil's pore air and the canopy air [s/m]
 * @param[in] q_ground mixing ratio of the soil's pore air [kg/kg]
 * @param[in] q_sat    saturation mixing ratio at the leaves [kg/kg]
 * @param[in] q_air    mixing ratio of the air above [kg/kg]
 * @param[in] q_start  where the search starts [kg/kg]; q_air if it is not finite
 * @param[in] canopy   the canopy resistance [s/m] as a function of the mixing ratio at the leaf
 */
template <typename Canopy>
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
CanopyAir
solve_canopy_air (const amrex::Real r_a,
                  const amrex::Real r_ground,
                  const amrex::Real q_ground,
                  const amrex::Real q_sat,
                  const amrex::Real q_air,
                  const amrex::Real q_start,
                  const Canopy& canopy)
{
    using amrex::Real;
    const Real g_a = Real(1.0) / r_a;
    const Real g_g = Real(1.0) / r_ground;
    CanopyAir air{q_air, Real(0.0)};
    // One evaluation of F: the canopy air that balances the resistance formed at q.
    auto balance = [&] (const Real q) {
        air.r_c = canopy(q);
        const Real g_c = Real(1.0) / air.r_c;
        air.q = (g_a * q_air + g_g * q_ground + g_c * q_sat) / (g_a + g_g + g_c);
        return air.q - q;
    };
    const Real least = amrex::min(q_air, amrex::min(q_ground, q_sat));
    const Real largest = amrex::max(q_air, amrex::max(q_ground, q_sat));
    const Real tol = Real(16.0) * std::numeric_limits<Real>::epsilon() *
                     amrex::max(std::abs(least), std::abs(largest));
    // From q_start towards the end that the balance pulls to, until it changes sign.
    Real q_near = amrex::Math::isfinite(q_start)
                ? amrex::max(least, amrex::min(largest, q_start)) : q_air;
    Real f_near = balance(q_near);
    if (!(std::abs(f_near) > tol)) { return air; }
    const bool up = f_near > Real(0.0);
    const Real end = up ? largest : least;
    Real step = Real(2.0) * std::abs(f_near);
    Real q_far = end, f_far = f_near;
    while (true) {
        const bool last = !(step < std::abs(end - q_near));
        q_far = last ? end : (up ? q_near + step : q_near - step);
        f_far = balance(q_far);
        if (!(std::abs(f_far) > tol)) { return air; }
        if ((f_far > Real(0.0)) != up) { break; }
        if (last) { return air; }
        q_near = q_far;
        f_near = f_far;
        step *= Real(2.0);
    }
    Real lo = up ? q_near : q_far, f_lo = up ? f_near : f_far;
    Real hi = up ? q_far : q_near, f_hi = up ? f_far : f_near;
    // Regula falsi with the Illinois step: halve the value of an end that stays twice.
    int kept = 0;
    for (int iter = 0; iter < 60; ++iter) {
        Real q = (lo * f_hi - hi * f_lo) / (f_hi - f_lo);
        if (!(q > lo && q < hi)) { q = Real(0.5) * (lo + hi); }
        const Real f = balance(q);
        if (!(std::abs(f) > tol) || !(hi - lo > tol)) { break; }
        if (f > Real(0.0)) {
            lo = q; f_lo = f;
            if (kept == 1) { f_hi *= Real(0.5); }
            kept = 1;
        } else {
            hi = q; f_hi = f;
            if (kept == -1) { f_lo *= Real(0.5); }
            kept = -1;
        }
    }
    return air;
}

/** What the surface layer takes from a column: its surface mixing ratio and the parts of its flux. */
struct Surface
{
    amrex::Real q_surf;       ///< surface mixing ratio [kg/kg]
    amrex::Real ground_share; ///< the soil's share of the flux, bare and under the canopy [1]
    amrex::Real r_c;          ///< canopy resistance at the canopy air's humidity [s/m]
    /// With water on the leaves (erf_surface_moisture::WetLeafFluxes): the leaves' share of
    /// the flux, and the part of their flux the share does not carry [kg/kg m/s]; 0 without
    amrex::Real wet_share = amrex::Real(0.0);
    amrex::Real wet_remainder = amrex::Real(0.0);
    /// With a flux of the snow's own (erf_surface_moisture::snow_flux): the snow's share of
    /// the flux, and the part of its flux the share does not carry [kg/kg m/s]; 0 without
    amrex::Real snow_share = amrex::Real(0.0);
    amrex::Real snow_remainder = amrex::Real(0.0);
};

/**
 * Surface mixing ratio of a column whose vegetated fraction f_veg has leaves and soil under
 * them, and whose bare fraction evaporates as in two_source_surface_mixing_ratio:
 *
 *   q_surf = q_air + f_veg (q_c - q_air)
 *          + (1 - f_veg) r_a (RH_g q_sat - q_air) / (r_a + r_soil),
 *
 * so that (q_surf - q_air) / r_a is the sum of the three fluxes. The resistance r_soil of the
 * soil's dry layer and the relative humidity RH_g of its pores are the same under the canopy
 * and beside it. Where r_u is large the soil under the leaves gives nothing and the form is
 * that of two_source_surface_mixing_ratio, but with r_c at the canopy air's humidity, not the
 * reference height's. The canopy air is the moister, so the leaves are more open here, most
 * so over dense canopies in dry air.
 *
 * @param[in] r_u           aerodynamic resistance between the soil and the canopy air [s/m]
 * @param[in] q_surf_before surface mixing ratio of the step before [kg/kg], from which the
 *                          search for the canopy air starts: solved for q_c with the present
 *                          values. It selects the solution only where there are several
 */
template <typename Canopy>
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
Surface
surface_with_soil_under_canopy (const amrex::Real r_a,
                                const amrex::Real r_u,
                                const amrex::Real r_soil,
                                const amrex::Real f_veg,
                                const amrex::Real q_sat,
                                const amrex::Real rh_ground,
                                const amrex::Real q_air,
                                const amrex::Real q_surf_before,
                                const Canopy& canopy)
{
    using amrex::Real;
    const Real f = amrex::max(Real(0.0), amrex::min(Real(1.0), f_veg));
    const Real rh = amrex::max(Real(0.0), amrex::min(Real(1.0), rh_ground));
    const Real q_ground = rh * q_sat;
    const Real bare = (Real(1.0) - f) * (q_ground - q_air) / (r_a + r_soil);
    const Real q_start = (f > Real(0.0)) ? q_air + (q_surf_before - q_air - r_a * bare) / f : q_air;
    const CanopyAir air = solve_canopy_air(r_a, r_u + r_soil, q_ground, q_sat, q_air, q_start, canopy);
    const Real under = f * (q_ground - air.q) / (r_u + r_soil);
    const Real leaves = f * (q_sat - air.q) / air.r_c;
    return {q_air + f * (air.q - q_air) + r_a * bare,
            erf_surface_moisture::ground_share_of_fluxes(bare + under, leaves), air.r_c};
}

} // namespace erf_canopy_air

#endif
