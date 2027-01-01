#ifndef ERF_SKIN_MOISTURE_FLUX_H_
#define ERF_SKIN_MOISTURE_FLUX_H_

#include <AMReX_Algorithm.H>
#include <AMReX_Extension.H>
#include <AMReX_GpuQualifiers.H>
#include <AMReX_Math.H>
#include <AMReX_REAL.H>

#include <cmath>

#include "ERF_BallBerry.H"
#include "ERF_CanopyAir.H"
#include "ERF_Constants.H"
#include "ERF_MOSTStress.H"
#include "ERF_MOSTUtils.H"
#include "ERF_SurfaceMoisture.H"

/**
 * The surface mixing ratio of a land column whose vapor comes through resistances, at the
 * stability of the flux it drives.
 *
 * The sources (soil, canopy) give a surface mixing ratio q_surf that depends on the
 * aerodynamic resistance r_a and on u*. These depend on z/L, and z/L on q_surf through the
 * virtual potential temperature. The surface_temp kernel (ERF_MOSTStress.H) solves for z/L
 * with q_surf held. Here the two are solved together, with the kernel's own equation, so that
 * the kernel started at the z/L found keeps it, and its flux (q_surf - q_air) / r_a is the sum
 * of the sources. With the r_a of the step before, that flux is E r_a(n-1) / r_a(n), which can
 * alternate from step to step over moist ground cooler than dry air in light wind.
 *
 * Two cases differ. Beyond a z/L of most_zeta_lim, where the flux nearly vanishes, the kernel
 * can go on past the bound. Where the canopy air of Ball-Berry leaves and soil has several
 * solutions, no z/L may balance; the flux, the soil's share and the canopy resistance are then
 * those of a mixture of two of them (surface_at).
 */
namespace erf_skin_moisture {

/** The sources of vapor of one column (erf_surface_moisture::Component). */
struct Sources
{
    amrex::Real q_sat;            ///< saturation mixing ratio at the skin [kg/kg]
    amrex::Real q_air;            ///< mixing ratio at the reference height [kg/kg]
    amrex::Real q_surf_before;    ///< surface mixing ratio of the step before [kg/kg]
    amrex::Real f_veg;            ///< vegetated fraction [1]
    amrex::Real r_soil;           ///< soil resistance [s/m]
    amrex::Real rh_ground;        ///< relative humidity of the soil's pore air [1]
    amrex::Real r_u_ustar;        ///< soil to canopy air resistance times u* [1], 0 without
    amrex::Real r_c_without_vpd;  ///< Jarvis canopy resistance [s/m]
    amrex::Real hs;               ///< its vapor-deficit parameter [1/(kg/kg)]
    bool        use_ball_berry;   ///< whether the canopy resistance is Ball-Berry's
    amrex::Real leaf_area_index;  ///< leaf area index of the Ball-Berry canopy [1]
    erf_ball_berry::Leaf leaf;    ///< its leaf at the humidity of the reference height

    /**
     * Surface mixing ratio, the soil's share of the flux and the canopy resistance.
     *
     * With snow_fraction > 0 (erf.radiation.seb_snow_direct_sublimation) the snow-covered
     * part p_n of the column gives its own flux (erf_surface_moisture::snow_flux) and the
     * rest of the column, 1 - p_n, the flux of the sources without snow:
     *
     *   q_surf = q_air + (1 - p_n) (q_sf - q_air) + r_a E_n / rho,
     *
     * with q_sf the surface mixing ratio of snow_free_surface. The soil's share is then its
     * share of the sum, the snow's included.
     *
     * @param[in] r_a    aerodynamic resistance [s/m]
     * @param[in] u_star friction velocity [m/s]
     */
    AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
    erf_canopy_air::Surface
    surface (const amrex::Real r_a, const amrex::Real u_star) const
    {
        using namespace erf_surface_moisture;
        using amrex::Real;
        if (!(snow_fraction > Real(0.0))) { return snow_free_surface(r_a, u_star, q_surf_before); }
        const Real p_n = amrex::min(Real(1.0), snow_fraction);
        const Real open = Real(1.0) - p_n;
        const Real snow = snow_flux(r_a, p_n, q_sat, q_air, snow_limit);
        // The step before left the mixing ratio of the whole column; the search of the
        // canopy air starts from that of its snow-free part.
        const Real q_before = (open > Real(0.0))
                            ? q_air + (q_surf_before - q_air - r_a * snow) / open : q_air;
        erf_canopy_air::Surface s = snow_free_surface(r_a, u_star, q_before);
        // The fluxes of the snow-free part, each over the air's density, on the whole column
        const Real rest = open * (s.q_surf - q_air) / r_a;
        const Real ground = s.ground_share * rest;
        s.q_surf = q_air + r_a * (rest + snow);
        s.ground_share = ground_share_of_fluxes(ground, (rest - ground) + snow);
        // RadChoice stops the snow layer with the water on the leaves: wet_share stays 0
        s.snow_share = ground_share_of_fluxes(snow, rest);
        s.snow_remainder = remainder_of_fluxes(snow, rest);
        return s;
    }

    /**
     * The snow's share of the flux of a surface mixing ratio that was not formed by
     * surface() (a mixture of two of its results): set from the snow's flux at @p r_a.
     */
    AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
    void
    set_snow_share (erf_canopy_air::Surface& s, const amrex::Real r_a) const
    {
        using namespace erf_surface_moisture;
        if (!(snow_fraction > amrex::Real(0.0))) { return; }
        const amrex::Real p_n = amrex::min(amrex::Real(1.0), snow_fraction);
        const amrex::Real snow = snow_flux(r_a, p_n, q_sat, q_air, snow_limit);
        const amrex::Real rest = (s.q_surf - q_air) / r_a - snow;
        s.snow_share = ground_share_of_fluxes(snow, rest);
        s.snow_remainder = remainder_of_fluxes(snow, rest);
    }

    /**
     * The sources of a column without snow, or of the snow-free part of one.
     *
     * @param[in] r_a      aerodynamic resistance [s/m]
     * @param[in] u_star   friction velocity [m/s]
     * @param[in] q_before surface mixing ratio of the step before [kg/kg]
     */
    AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
    erf_canopy_air::Surface
    snow_free_surface (const amrex::Real r_a, const amrex::Real u_star,
                       const amrex::Real q_before) const
    {
        using namespace erf_surface_moisture;
        if (f_veg > amrex::Real(0.0) && r_u_ustar > amrex::Real(0.0)) {
            // The canopy air joins the leaves and the soil under them
            // (erf.radiation.seb_soil_under_canopy). Where several humidities of the canopy
            // air balance, the search starts from the last step's.
            const amrex::Real r_u = r_u_ustar / u_star;
            return use_ball_berry
                ? erf_canopy_air::surface_with_soil_under_canopy(
                      r_a, r_u, r_soil, f_veg, q_sat, rh_ground, q_air, q_before,
                      erf_canopy_air::BallBerryCanopy{leaf, leaf_area_index, q_sat, RdoRv})
                : erf_canopy_air::surface_with_soil_under_canopy(
                      r_a, r_u, r_soil, f_veg, q_sat, rh_ground, q_air, q_before,
                      erf_canopy_air::JarvisCanopy{r_c_without_vpd, hs, q_sat});
        }
        // Without soil under the leaves the canopy resistance does not depend on r_a
        const amrex::Real r_c = r_c_alone;
        if (wet_leaves >= amrex::Real(0.0)) {
            // Water on the leaves (erf.radiation.seb_canopy_interception): the wet part
            // evaporates at the potential rate, held to wet_limit, and dew forms at it
            const WetLeafFluxes fluxes = two_source_fluxes_with_wet_leaves(
                r_a, r_c, r_soil, f_veg, q_sat, rh_ground, q_air, wet_leaves, wet_limit);
            return {fluxes.surface_mixing_ratio(r_a, q_air), fluxes.ground_share(), r_c,
                    fluxes.wet_share(), fluxes.wet_remainder()};
        }
        return {two_source_surface_mixing_ratio(r_a, r_c, r_soil, f_veg, q_sat, rh_ground, q_air),
                two_source_ground_share(r_a, r_c, r_soil, f_veg, q_sat, rh_ground, q_air), r_c};
    }

    /// Fraction of the leaves under water, or no_wet_leaves: dry leaves. Not used with soil
    /// under the canopy (RadChoice stops that pair).
    amrex::Real wet_leaves = erf_surface_moisture::no_wet_leaves;
    /// Largest upward flux of the wet leaves [kg/kg m/s], or no_wet_leaf_limit: no limit
    amrex::Real wet_limit = erf_surface_moisture::no_wet_leaf_limit;
    /// Snow-covered fraction of the column with a flux of its own, or 0: none
    /// (erf.radiation.seb_snow_direct_sublimation); f_veg is then that of the rest
    amrex::Real snow_fraction = amrex::Real(0.0);
    /// Largest upward flux of the snow [kg/kg m/s], or no_snow_limit: no limit
    amrex::Real snow_limit = erf_surface_moisture::no_snow_limit;

    amrex::Real r_c_alone = erf_surface_moisture::no_flux_resistance; ///< set_canopy_resistance

    /** Form the canopy resistance of a column without soil under its leaves, once. */
    AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
    void
    set_canopy_resistance ()
    {
        using namespace erf_surface_moisture;
        if (!use_ball_berry) {
            r_c_alone = canopy_resistance(r_c_without_vpd, hs, q_sat, q_air);
        } else if (f_veg > amrex::Real(0.0)) {
            r_c_alone = erf_ball_berry::canopy_resistance(leaf, leaf_area_index,
                                                          no_flux_resistance);
        }
    }
};

/** What the surface_temp kernel takes of the column, on a low z face. */
struct Air
{
    amrex::Real z_ref;       ///< reference height [m]
    amrex::Real z0;          ///< roughness length [m]
    amrex::Real wind;        ///< horizontal wind at z_ref, without w* and without a floor [m/s]
    amrex::Real theta;       ///< potential temperature at z_ref [K]
    amrex::Real theta_v;     ///< virtual potential temperature at z_ref [K]
    amrex::Real theta_surf;  ///< surface potential temperature [K]
    amrex::Real q_air;       ///< mixing ratio at z_ref [kg/kg]
    bool        use_wstar;   ///< whether the kernel adds w* to the wind (most.include_wstar)
    amrex::Real pblh;        ///< boundary layer height for w* [m]
};

/** r_a and u* of the kernel at a z/L, for a given wind. */
struct Transfer
{
    amrex::Real r_a;
    amrex::Real u_star;
};

AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
Transfer
transfer_at (const similarity_funs& sfuns, const amrex::Real C, const amrex::Real wind,
             const amrex::Real zeta)
{
    const amrex::Real u_star = KAPPA * wind / most_bracket(C, sfuns.calc_psi_m2(zeta));
    return {most_bracket(C, sfuns.calc_psi_h2(zeta)) / (KAPPA * u_star), u_star};
}

/** The sources and the kernel's equation at one z/L. */
struct Point
{
    amrex::Real zeta;                 ///< z_ref / L
    amrex::Real resid;                ///< residual of the kernel's z/L equation
    amrex::Real u_star;               ///< friction velocity [m/s]
    erf_canopy_air::Surface surface;  ///< what the sources give
};

/**
 * Residual of the kernel's z/L equation (most_rib_resid) with the surface mixing ratio the
 * sources give at that z/L, for a wind that includes w*.
 */
struct Residual
{
    const similarity_funs& sfuns;
    const Sources& sources;
    const Air& air;
    amrex::Real C;     ///< ln(z_ref / z0)
    amrex::Real wind;  ///< wind with w*, floored [m/s]

    AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
    Point
    at (const amrex::Real zeta) const
    {
        const Transfer t = transfer_at(sfuns, C, wind, zeta);
        const erf_canopy_air::Surface surface = sources.surface(t.r_a, t.u_star);
        const amrex::Real q_s = surface_temp_buoyant_q_surf(surface.q_surf, air.q_air);
        const amrex::Real thv_s = air.theta_surf * (amrex::Real(1.0) + epsv * q_s);
        const amrex::Real thv_a = air.theta * (amrex::Real(1.0) + epsv * air.q_air);
        const amrex::Real Rib = most_bulk_richardson(CONST_GRAV, air.z_ref, air.theta,
                                                     thv_a, thv_s, wind);
        return {zeta, most_rib_resid(sfuns, C, Rib, zeta), t.u_star, surface};
    }

    AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
    amrex::Real operator() (const amrex::Real zeta) const { return at(zeta).resid; }

    /**
     * The surface mixing ratio with which the kernel's equation holds at a z/L. The Richardson
     * number is limited as the kernel's is, so that the kernel finds it again.
     */
    AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
    amrex::Real
    q_surf_of_kernel (const amrex::Real zeta) const
    {
        const amrex::Real lim = most_rib_lim;
        const amrex::Real cm = most_bracket(C, sfuns.calc_psi_m2(zeta));
        const amrex::Real Rib = amrex::max(-lim, amrex::min(lim,
            zeta * most_bracket(C, sfuns.calc_psi_h2(zeta)) / (cm * cm)));
        const amrex::Real thv_a = air.theta * (amrex::Real(1.0) + epsv * air.q_air);
        const amrex::Real thv_s = thv_a - Rib * wind * wind * air.theta / (CONST_GRAV * air.z_ref);
        return (thv_s / air.theta_surf - amrex::Real(1.0)) / epsv;
    }
};

/** Half-width of the interval a root of the residual is found to. */
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
amrex::Real
zeta_tolerance (const amrex::Real zeta0)
{
    using amrex::Real;
    return amrex::max(Real(1.0), std::abs(zeta0)) *
           ((sizeof(Real) == 8) ? Real(1.0e-7) : Real(1.0e-5));
}

/**
 * The sources at the root of the residual next to zeta0.
 *
 * From one step to the next the root usually moves little, and a few secant steps find it. They
 * are kept near zeta0 and to a rising residual, the side of a root that the kernel's iteration
 * settles on. Otherwise the root is bracketed (most_zeta_bracketed). Each evaluation can
 * include a Ball-Berry canopy, so the number of them matters.
 */
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
Point
root_near (const Residual& resid, const amrex::Real zeta0)
{
    using amrex::Real;
    const Real scale = amrex::max(Real(1.0), std::abs(zeta0));
    const Real tol = zeta_tolerance(zeta0);
    Point a = resid.at(zeta0);
    if (std::abs(a.resid) <= tol) { return a; }
    Real z_b = a.zeta - a.resid;
    for (int n = 0; n < 6; ++n) {
        if (!(std::abs(z_b - zeta0) < Real(0.1) * scale) || !(std::abs(z_b) < most_zeta_lim)) { break; }
        const Point b = resid.at(z_b);
        const Real dz = b.zeta - a.zeta;
        // Not rising (or not finite): leave it to the bracketing
        if (!((b.resid - a.resid) * dz > Real(0.0))) { break; }
        if (std::abs(b.resid) <= tol) { return b; }
        z_b = b.zeta - b.resid * dz / (b.resid - a.resid);
        a = b;
    }
    return resid.at(most_zeta_bracketed(resid, zeta0, tol));
}

/**
 * The part w of one solution of the sources and 1 - w of another, at the same r_a.
 *
 * The mixing ratio, the soil's flux and the leaves' flux are each weighted, so the soil's share
 * and the canopy resistance are those of the flux that is applied. (The leaves' flux times r_c is
 * linear in the canopy air's humidity, which gives r_c.)
 */
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
erf_canopy_air::Surface
weighted_surface (const erf_canopy_air::Surface& a, const erf_canopy_air::Surface& b,
                  const amrex::Real w, const amrex::Real q_air)
{
    using amrex::Real;
    const Real v = Real(1.0) - w;
    const Real E_a = a.q_surf - q_air;
    const Real E_b = b.q_surf - q_air;
    // What is not the soil's: the leaves' flux and, on a column with snow
    // (Sources::surface), the snow's with it; r_c is held between the two either way
    const Real leaves_a = (Real(1.0) - a.ground_share) * E_a;
    const Real leaves_b = (Real(1.0) - b.ground_share) * E_b;
    const Real leaves = v * leaves_a + w * leaves_b;
    const Real ground = v * a.ground_share * E_a + w * b.ground_share * E_b;
    // Between the two; the shares are regularized where a flux is near zero, so it is held there
    Real r_c = (w < Real(0.5)) ? a.r_c : b.r_c;
    if (std::abs(leaves) > Real(0.0)) {
        r_c = amrex::max(amrex::min(a.r_c, b.r_c), amrex::min(amrex::max(a.r_c, b.r_c),
            (v * leaves_a * a.r_c + w * leaves_b * b.r_c) / leaves));
    }
    return {v * a.q_surf + w * b.q_surf,
            erf_surface_moisture::ground_share_of_fluxes(ground, leaves), r_c};
}

/**
 * What the sources give at the z/L where the search ended, made to agree with the kernel.
 *
 * Where Ball-Berry leaves share the canopy air with the soil, one solution of that air can end
 * and q_surf jump to another. The search then stops at the jump, with no root. The part of each
 * solution with which the kernel keeps this z/L is taken: the kernel would otherwise move far
 * away and the flux alternate. The result lies between the two solutions.
 *
 * @param[in] resid residual that was searched
 * @param[in] p     where the search ended
 * @param[in] tol   tolerance of that search (zeta_tolerance of its start): the jump is within it
 */
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
erf_canopy_air::Surface
surface_at (const Residual& resid, const Point& p, const amrex::Real tol)
{
    using amrex::Real;
    const Real scale = amrex::max(Real(1.0), std::abs(p.zeta));
    if (!(std::abs(p.resid) > Real(1.0e-3) * scale) || !(std::abs(p.zeta) < most_zeta_lim)) {
        return p.surface;
    }
    const Real dz = Real(2.0) * amrex::max(tol, zeta_tolerance(p.zeta));
    const Point a = resid.at(p.zeta - dz);
    const Point b = resid.at(p.zeta + dz);
    const Real dq = b.surface.q_surf - a.surface.q_surf;
    const Real q_kernel = resid.q_surf_of_kernel(p.zeta);
    if ((a.resid > Real(0.0)) == (b.resid > Real(0.0)) || !(std::abs(dq) > Real(0.0))) {
        // No jump between the two (not expected). The kernel must keep the z/L all the same.
        const Real q_air = resid.air.q_air;
        const Real q_sat = resid.sources.q_sat;
        erf_canopy_air::Surface s = p.surface;
        s.q_surf = amrex::max(amrex::min(q_air, resid.sources.rh_ground * q_sat),
                              amrex::min(amrex::max(q_air, q_sat), q_kernel));
        resid.sources.set_snow_share(s, transfer_at(resid.sfuns, resid.C, resid.wind, p.zeta).r_a);
        return s;
    }
    const Real w = (q_kernel - a.surface.q_surf) / dq;
    erf_canopy_air::Surface s = weighted_surface(
        a.surface, b.surface, amrex::max(Real(0.0), amrex::min(Real(1.0), w)), resid.air.q_air);
    // The snow's flux is the same in the two solutions; its share is that of the mixture's
    resid.sources.set_snow_share(s, transfer_at(resid.sfuns, resid.C, resid.wind, p.zeta).r_a);
    return s;
}

/** Result of solve: the surface mixing ratio with its pieces, and the flux state it goes with. */
struct Solution
{
    erf_canopy_air::Surface surface;
    amrex::Real zeta;    ///< z_ref / L
    amrex::Real u_star;  ///< friction velocity [m/s]
};

/**
 * Solve the surface mixing ratio and the kernel's z/L together.
 *
 * With w* (most.include_wstar) the kernel's wind depends on the flux, as a cube root. It is
 * iterated around the solve, with bisection where the plain iteration cycles.
 *
 * @param[in] sfuns   similarity functions of the kernel
 * @param[in] sources sources of vapor, with set_canopy_resistance called
 * @param[in] air     the kernel's inputs
 * @param[in] u_star  friction velocity of the step before, or bogus_large_value
 * @param[in] olen    Obukhov length of the step before
 */
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
Solution
solve (const similarity_funs& sfuns, const Sources& sources, const Air& air,
       const amrex::Real u_star, const amrex::Real olen)
{
    using amrex::Real;
    const Real wind_min = most_min_wind_speed;
    const Real C = std::log(air.z_ref / air.z0);
    // The kernel's start: the last z/L, or 1e3 m for L before the first flux
    const bool first = (u_star == bogus_large_value) || !amrex::Math::isfinite(u_star);
    Real zeta = air.z_ref / (first ? Real(1.0e3) : olen);
    if (!amrex::Math::isfinite(zeta)) { zeta = Real(0.0); }
    // A local copy: amrex::min takes references, which CUDA cannot bind to a namespace constexpr
    const Real zeta_lim = most_zeta_lim;
    zeta = amrex::max(-zeta_lim, amrex::min(zeta_lim, zeta));

    const Real wind_mean = amrex::max(air.wind, wind_min);
    Real wind = wind_mean;
    if (air.use_wstar && !first) {
        // The wind of the last step's u*, w* included
        wind = amrex::max(wind_mean, u_star * most_bracket(C, sfuns.calc_psi_m2(zeta)) / KAPPA);
    }
    Point p{};
    erf_canopy_air::Surface surface{};
    // Bounds of the wind that reproduces itself; hi is unset until a wind is found too large
    Real lo = wind_mean;
    Real hi = Real(-1.0);
    constexpr int max_winds = 60;
    for (int n = 0; n < max_winds; ++n) {
        const Residual resid{sfuns, sources, air, C, wind};
        const Real zeta_tol = zeta_tolerance(zeta);
        p = root_near(resid, zeta);
        zeta = p.zeta;
        surface = surface_at(resid, p, zeta_tol);
        // The result belongs to the wind just used: the loop ends here, before the next one
        if (!air.use_wstar || n == max_winds - 1) { break; }
        const Real q_s = surface_temp_buoyant_q_surf(surface.q_surf, air.q_air);
        const Real wstar =
            surface_temp_wstar(sfuns, C, zeta, wind_mean, KAPPA, air.theta, air.theta_v, air.q_air,
                               air.theta_surf, air.q_air - q_s, air.pblh);
        const Real wind_new = surface_temp_wind(air.wind, wstar);
        const Real tol = (sizeof(Real) == 8) ? Real(1.0e-10) : Real(1.0e-6);
        if (!(std::abs(wind_new - wind) > tol * wind)) { break; }
        if (wind_new > wind) { lo = wind; } else { hi = wind; }
        if (hi > Real(0.0) && !(hi - lo > tol * hi)) { break; }
        // Near a zero heat flux w* rises steeply from 0 and the plain iteration can cycle
        const bool inside = wind_new > lo && (hi < Real(0.0) || wind_new < hi);
        wind = (hi < Real(0.0) || (inside && n < 4)) ? wind_new : Real(0.5) * (lo + hi);
    }
    return {surface, zeta, p.u_star};
}

} // namespace erf_skin_moisture

#endif
