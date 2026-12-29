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
 * solutions, no z/L may balance; the flux then lies between those of two of them.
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
     * @param[in] r_a    aerodynamic resistance [s/m]
     * @param[in] u_star friction velocity [m/s]
     */
    AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
    erf_canopy_air::Surface
    surface (const amrex::Real r_a, const amrex::Real u_star) const
    {
        using namespace erf_surface_moisture;
        if (f_veg > amrex::Real(0.0) && r_u_ustar > amrex::Real(0.0)) {
            // The canopy air joins the leaves and the soil under them
            // (erf.radiation.seb_soil_under_canopy). Where several humidities of the canopy
            // air balance, the search starts from the last step's.
            const amrex::Real r_u = r_u_ustar / u_star;
            return use_ball_berry
                ? erf_canopy_air::surface_with_soil_under_canopy(
                      r_a, r_u, r_soil, f_veg, q_sat, rh_ground, q_air, q_surf_before,
                      erf_canopy_air::BallBerryCanopy{leaf, leaf_area_index, q_sat, RdoRv})
                : erf_canopy_air::surface_with_soil_under_canopy(
                      r_a, r_u, r_soil, f_veg, q_sat, rh_ground, q_air, q_surf_before,
                      erf_canopy_air::JarvisCanopy{r_c_without_vpd, hs, q_sat});
        }
        // Without soil under the leaves the canopy resistance does not depend on r_a
        const amrex::Real r_c = r_c_alone;
        return {two_source_surface_mixing_ratio(r_a, r_c, r_soil, f_veg, q_sat, rh_ground, q_air),
                two_source_ground_share(r_a, r_c, r_soil, f_veg, q_sat, rh_ground, q_air), r_c};
    }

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

/** The mixing ratio the kernel's virtual temperature takes: the air's where none is given. */
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
amrex::Real
buoyant_q_surf (const amrex::Real q_surf, const amrex::Real q_air)
{
    return (q_surf > amrex::Real(0.0)) ? q_surf : q_air;
}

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
    amrex::Real
    operator() (const amrex::Real zeta) const
    {
        const Transfer t = transfer_at(sfuns, C, wind, zeta);
        const amrex::Real q_s = buoyant_q_surf(sources.surface(t.r_a, t.u_star).q_surf, air.q_air);
        const amrex::Real thv_s = air.theta_surf * (amrex::Real(1.0) + epsv * q_s);
        const amrex::Real thv_a = air.theta * (amrex::Real(1.0) + epsv * air.q_air);
        amrex::Real Rib = (CONST_GRAV * air.z_ref / air.theta) * ((thv_a - thv_s) / (wind * wind));
        Rib = amrex::min(amrex::max(Rib, amrex::Real(-4.0)), amrex::Real(4.0));
        return most_rib_resid(sfuns, C, Rib, zeta);
    }

    /** The surface mixing ratio with which the kernel's equation holds at a z/L. */
    AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
    amrex::Real
    q_surf_of_kernel (const amrex::Real zeta) const
    {
        const amrex::Real cm = most_bracket(C, sfuns.calc_psi_m2(zeta));
        const amrex::Real Rib = zeta * most_bracket(C, sfuns.calc_psi_h2(zeta)) / (cm * cm);
        const amrex::Real thv_a = air.theta * (amrex::Real(1.0) + epsv * air.q_air);
        const amrex::Real thv_s = thv_a - Rib * wind * wind * air.theta / (CONST_GRAV * air.z_ref);
        return (thv_s / air.theta_surf - amrex::Real(1.0)) / epsv;
    }
};

/**
 * Root of the residual next to zeta0.
 *
 * From one step to the next the root usually moves little, and a few secant steps find it. They
 * are kept near zeta0 and to a rising residual, the side of a root that the kernel's iteration
 * settles on. Otherwise the root is bracketed (most_zeta_bracketed). Each evaluation can
 * include a Ball-Berry canopy, so the number of them matters.
 */
template <typename F>
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
amrex::Real
root_near (const F& resid, const amrex::Real zeta0)
{
    using amrex::Real;
    const Real scale = amrex::max(Real(1.0), std::abs(zeta0));
    const Real tol = scale * ((sizeof(Real) == 8) ? Real(1.0e-7) : Real(1.0e-5));
    Real z_a = zeta0;
    Real f_a = resid(z_a);
    if (std::abs(f_a) <= tol) { return z_a; }
    Real z_b = z_a - f_a;
    for (int n = 0; n < 6; ++n) {
        if (!(std::abs(z_b - zeta0) < Real(0.1) * scale) || !(std::abs(z_b) < most_zeta_lim)) { break; }
        const Real f_b = resid(z_b);
        const Real dz = z_b - z_a;
        // Not rising (or not finite): leave it to the bracketing
        if (!((f_b - f_a) * dz > Real(0.0))) { break; }
        if (std::abs(f_b) <= tol) { return z_b; }
        const Real z_c = z_b - f_b * dz / (f_b - f_a);
        z_a = z_b;
        f_a = f_b;
        z_b = z_c;
    }
    return most_zeta_bracketed(resid, zeta0, tol);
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
    Transfer t{};
    erf_canopy_air::Surface surface{};
    // Bounds of the wind that reproduces itself; hi is unset until a wind is found too large
    Real lo = wind_mean;
    Real hi = Real(-1.0);
    for (int n = 0; n < 60; ++n) {
        const Residual resid{sfuns, sources, air, C, wind};
        zeta = root_near(resid, zeta);
        t = transfer_at(sfuns, C, wind, zeta);
        surface = sources.surface(t.r_a, t.u_star);
        // Where Ball-Berry leaves share the canopy air with the soil, one solution of that air
        // can end and q_surf jump to another. The search can then stop at the jump, with no
        // root. The mixing ratio between the two that the kernel keeps this z/L with is taken;
        // the kernel would otherwise move far away and the flux alternate.
        if (std::abs(zeta) < zeta_lim &&
            std::abs(resid(zeta)) > Real(1.0e-3) * amrex::max(Real(1.0), std::abs(zeta))) {
            surface.q_surf = resid.q_surf_of_kernel(zeta);
        }
        if (!air.use_wstar) { break; }
        const Real q_s = buoyant_q_surf(surface.q_surf, air.q_air);
        const Real wstar = most_data{}.Bjr_beta *
            surface_temp_wstar(sfuns, C, zeta, wind_mean, KAPPA, air.theta, air.theta_v, air.q_air,
                               air.theta_surf, air.q_air - q_s, air.pblh);
        const Real wind_new = amrex::max(std::sqrt(air.wind*air.wind + wstar*wstar), wind_min);
        const Real tol = (sizeof(Real) == 8) ? Real(1.0e-10) : Real(1.0e-6);
        if (!(std::abs(wind_new - wind) > tol * wind)) { break; }
        if (wind_new > wind) { lo = wind; } else { hi = wind; }
        // Near a zero heat flux w* rises steeply from 0 and the plain iteration can cycle
        const bool inside = wind_new > lo && (hi < Real(0.0) || wind_new < hi);
        wind = (hi < Real(0.0) || (inside && n < 4)) ? wind_new : Real(0.5) * (lo + hi);
        if (hi > Real(0.0) && !(hi - lo > tol * hi)) { break; }
    }
    return {surface, zeta, t.u_star};
}

} // namespace erf_skin_moisture

#endif
