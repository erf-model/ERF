#ifndef ERF_FORCE_RESTORE_SNOW_H_
#define ERF_FORCE_RESTORE_SNOW_H_

#include <limits>

#include <AMReX_Algorithm.H>
#include <AMReX_GpuQualifiers.H>
#include <AMReX_Math.H>
#include <AMReX_REAL.H>

#include <ERF_Constants.H>               // CONST_GRAV
#include <ERF_MicrophysicsConstants.H>   // lat_ice, the latent heat of fusion
#include <ERF_NumericalConstants.H>      // zero

/**
 * @file ERF_ForceRestoreSnow.H
 * @brief One bulk snow layer on the two-stream force-restore surface
 *        (erf.radiation.seb_snow_enable): the snow routine of the ISBA scheme as Douville,
 *        Royer and Mahfouf (1995, "DRM95") describe it in their Sec. 2.1 (their ISBA0), on
 *        bare ground and under vegetation (erf.radiation.seb_vegetation_type).
 *
 * The state is the snow water equivalent W_n [kg/m^2] (1 kg/m^2 of water is 1 mm).
 *
 * - Mass (DRM95 Eq. 6):
 *     dW_n/dt = P_n - E_n - F_n,
 *   with P_n the frozen precipitation, E_n the sublimation and F_n the melt.
 * - Cover fraction (DRM95 Eq. 7):
 *     p_ng = W_n / (W_n + W_crn),   W_crn = 10 kg/m^2 (erf.radiation.seb_snow_critical_swe_kg_m2).
 * - Albedo (DRM95 Eq. 8):
 *     alpha_t = (1 - veg)(1 - p_ng) alpha_g + p_ng alpha_n + veg (1 - p_ng) alpha_v
 *             = (1 - p_ng) alpha_sf + p_ng alpha_n,
 *   with alpha_sf = (1 - veg) alpha_g + veg alpha_v the snow-free albedo of the column, the
 *   one albedo the balance holds (erf.radiation.surface_albedo_sw, or the file's ALBBCK).
 *   alpha_n = 0.70 (erf.radiation.seb_snow_albedo), "the uniform and constant value of the
 *   snow albedo". In this scheme the snow covers the canopy as it covers the ground: under
 *   deep snow a forest takes the snow albedo.
 * - Roughness (DRM95 Eqs. 9-10), with erf.radiation.seb_snow_roughness:
 *     z_0t = (1 - p_nz0) z_0 + p_nz0 z_0n,   p_nz0 = W_n / (W_n + W_crn + beta g z_0),
 *   with z_0 the snow-free roughness length [m], z_0n = 1e-3 m the snow roughness length
 *   (erf.radiation.seb_snow_roughness_length_m), beta = 0.408 an empirical factor
 *   [kg s^2/m^4] and g the acceleration of gravity. A rougher surface needs more snow to be
 *   smoothed.
 * - Sublimation. DRM95 states that p_ng partitions the surface evaporation between the soil
 *   and the snow, without an equation. Here E_n = p_ng E for an upward E = LE / L_v, at most
 *   the snow there is; the soil keeps the rest. A downward flux (dew, frost) stays with the
 *   soil, as in the balance without snow.
 * - Heat of sublimation. Snow that sublimates takes L_s = L_v + L_f per unit mass. The balance
 *   has taken L_v E for the whole evaporation (its latent heat flux uses L_v everywhere), so
 *   the snow step takes the rest, L_f E_n dt, from the surface:
 *     T_s = T_s* - L_f E_n dt / C_s,
 *   not below the balance's lower bound (erf.radiation.seb_prognostic_t_min_k). It comes
 *   before the melt, which then acts on the temperature the sublimation leaves. The latent
 *   heat flux the atmosphere and the plotfile see (seb_lh) stays L_v E. With a vegetation
 *   type the latent heat flux uses the canopy's resistance over the snow too.
 * - Melt (DRM95 Eq. 12). The balance gives a first estimate T_s* of the surface temperature.
 *   Where snow lies and T_s* > T_00 = 273.16 K,
 *     F_n dt = (T_s* - T_00) / (C_t L_f),
 *   at most the snow there is. C_t [K m^2/J] is the inverse of the surface heat capacity
 *   C_s [J/m^2/K] (erf.radiation.seb_surface_heat_capacity). The melt takes L_f F_n dt from
 *   the surface, so T_s = T_s* - L_f F_n dt / C_s: T_00 while snow remains ("the surface
 *   temperature can only exceed the melting point when all the snow has melted on the
 *   ground", DRM95 Sec. 2.1).
 * - Melt water and the sublimated water the balance took from the soil go to the soil with
 *   the rain (ERF_ForceRestoreHydrology.H).
 *
 * The update is forward Euler, in the order snowfall, sublimation (with its heat), melt, and
 * satisfies to round-off W_n_new - W_n_old = snowfall - sublimation - melt.
 *
 * Not here (DRM95 Sec. 2.2, their new scheme, ISBA1): prognostic snow density and albedo,
 * the snow heat capacity, and the masking of the snow by the canopy (DRM95 Eqs. 20-22).
 *
 * Reference:
 * - Douville, H., J.-F. Royer, and J.-F. Mahfouf, 1995: A new snow parameterization for the
 *   Meteo-France climate model. Part I: validation in stand-alone experiments. Climate
 *   Dynamics, 12, 21-35.
 */

/// The melting point T_00 [K] of DRM95 Eq. (12).
constexpr amrex::Real force_restore_snow_t_melt = amrex::Real(273.16);

/// The empirical factor beta [kg s^2/m^4] of DRM95 Eq. (10).
constexpr amrex::Real force_restore_snow_beta = amrex::Real(0.408);

/**
 * @brief Parameters of one snow step (from erf.radiation.seb_*).
 */
struct ForceRestoreSnowParams
{
    amrex::Real w_crn  = amrex::Real(10.0);   ///< Critical snow water equivalent W_crn [kg/m^2] (seb_snow_critical_swe_kg_m2)
    amrex::Real albedo = amrex::Real(0.70);   ///< Snow albedo alpha_n [-] (seb_snow_albedo)
    amrex::Real c_s    = amrex::Real(2.0e4);  ///< Surface heat capacity C_s = 1 / C_t [J/m^2/K] (seb_surface_heat_capacity)
    /// Upper bound of T_s after the melt [K] (seb_prognostic_t_max_k); no bound by default
    amrex::Real t_max  = std::numeric_limits<amrex::Real>::max();
    /// Lower bound of T_s after the heat of sublimation [K] (seb_prognostic_t_min_k); no bound by default
    amrex::Real t_min  = std::numeric_limits<amrex::Real>::lowest();
    amrex::Real z0n    = amrex::Real(1.0e-3); ///< Snow roughness length z_0n [m] (seb_snow_roughness_length_m)
};

/**
 * @brief What one snow step moved in one column [kg/m^2].
 */
struct ForceRestoreSnowFluxes
{
    amrex::Real snowfall    = amrex::Real(0.0);  ///< Frozen precipitation taken in
    amrex::Real sublimation = amrex::Real(0.0);  ///< Snow sublimated
    amrex::Real melt        = amrex::Real(0.0);  ///< Snow melted
    /// Cooling of T_s by the latent heat of fusion of the sublimated snow [K], >= 0
    amrex::Real sublimation_cooling = amrex::Real(0.0);
};

/**
 * @brief Snow cover fraction p_ng of the ground, DRM95 Eq. (7).
 *
 * @param[in] w_n   snow water equivalent [kg/m^2]
 * @param[in] w_crn critical snow water equivalent [kg/m^2], > 0
 * @return W_n / (W_n + W_crn) in [0, 1); zero for no snow or a non-finite W_n.
 */
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
amrex::Real force_restore_snow_fraction (amrex::Real w_n, amrex::Real w_crn) noexcept
{
    if (!(w_n > amrex::Real(0.0)) || !amrex::Math::isfinite(w_n)) { return amrex::Real(0.0); }
    return w_n / (w_n + w_crn);
}

/**
 * @brief Surface albedo with snow, DRM95 Eq. (8).
 *
 * @param[in] alb_ground snow-free albedo of the column [-]: alpha_g on bare ground,
 *                       (1 - veg) alpha_g + veg alpha_v with vegetation
 * @param[in] w_n        snow water equivalent [kg/m^2]
 * @param[in] prm        parameters
 * @return (1 - p_ng) alpha_g + p_ng alpha_n
 */
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
amrex::Real force_restore_snow_albedo (amrex::Real alb_ground, amrex::Real w_n,
                                       const ForceRestoreSnowParams& prm) noexcept
{
    const amrex::Real p_ng = force_restore_snow_fraction(w_n, prm.w_crn);
    return (amrex::Real(1.0) - p_ng) * alb_ground + p_ng * prm.albedo;
}

/**
 * @brief Snow cover fraction p_nz0 for the roughness length, DRM95 Eq. (10).
 *
 * @param[in] w_n   snow water equivalent [kg/m^2]
 * @param[in] w_crn critical snow water equivalent [kg/m^2], > 0
 * @param[in] z0    snow-free roughness length [m], >= 0
 * @return W_n / (W_n + W_crn + beta g z0) in [0, 1] (1 only by rounding); zero for no snow or a non-finite W_n.
 */
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
amrex::Real force_restore_snow_roughness_fraction (amrex::Real w_n, amrex::Real w_crn,
                                                   amrex::Real z0) noexcept
{
    if (!(w_n > amrex::Real(0.0)) || !amrex::Math::isfinite(w_n)) { return amrex::Real(0.0); }
    return w_n / (w_n + w_crn + force_restore_snow_beta * CONST_GRAV * z0);
}

/**
 * @brief Roughness length with snow, DRM95 Eq. (9).
 *
 * @param[in] z0  snow-free roughness length [m], > 0
 * @param[in] w_n snow water equivalent [kg/m^2]
 * @param[in] prm parameters
 * @return (1 - p_nz0) z0 + p_nz0 z_0n: z0 without snow, toward z_0n under deep snow.
 */
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
amrex::Real force_restore_snow_roughness (amrex::Real z0, amrex::Real w_n,
                                          const ForceRestoreSnowParams& prm) noexcept
{
    const amrex::Real p_nz0 = force_restore_snow_roughness_fraction(w_n, prm.w_crn, z0);
    return (amrex::Real(1.0) - p_nz0) * z0 + p_nz0 * prm.z0n;
}

/**
 * @brief One step of the snow layer of one column, after the balance has updated T_s.
 *
 * @param[in,out] w_n snow water equivalent [kg/m^2]
 * @param[in,out] t_s surface temperature [K]: the balance's estimate in, the value after
 *                    the heat of sublimation and the melt out, at least prm.t_min (where the
 *                    estimate was) and at most prm.t_max. The estimate of a snow-covered column
 *                    comes in without the upper bound, so the heat above it melts snow first.
 * @param[in]     p_n frozen precipitation [kg/m^2/s]
 * @param[in]     e   evaporation LE / L_v [kg/m^2/s], positive upward
 * @param[in]     dt  the step [s]
 * @param[in]     prm parameters
 * @return the snow taken in, sublimated and melted, and the cooling by the sublimation
 */
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
ForceRestoreSnowFluxes
force_restore_snow_step (amrex::Real& w_n, amrex::Real& t_s, amrex::Real p_n, amrex::Real e,
                         amrex::Real dt, const ForceRestoreSnowParams& prm) noexcept
{
    ForceRestoreSnowFluxes out;
    if (!(p_n > zero) || !amrex::Math::isfinite(p_n)) { p_n = zero; }
    if (!(e > zero) || !amrex::Math::isfinite(e)) { e = zero; }

    // The cover fraction of the snow at the start of the step: DRM95 Eq. (7).
    const amrex::Real p_ng = force_restore_snow_fraction(w_n, prm.w_crn);

    // Each term below reports what W_n actually changed by, not the amount asked for: in
    // single precision an increment below the resolution of a deep pack leaves W_n as it
    // was, and the soil must then not be handed water the snow did not lose.

    // Snowfall: DRM95 Eq. (6), first term.
    amrex::Real w_new = w_n + p_n * dt;
    out.snowfall = w_new - w_n;
    w_n = w_new;

    // Sublimation from the covered fraction: DRM95 Eq. (6), second term. A negative W_n (a
    // corrupt state, which the caller refuses after the step) gives none.
    // amrex::max takes references: a namespace-scope constant passed to it is odr-used, which
    // CUDA refuses in device code, so the constants are passed as temporaries here and below.
    w_new = w_n - amrex::min(p_ng * e * dt, amrex::max(w_n, amrex::Real(0.0)));
    out.sublimation = w_n - w_new;
    w_n = w_new;

    // The heat of sublimation the balance did not take: its latent heat flux is L_v E, and
    // the part of E that left the snow costs L_f more per unit mass (L_s = L_v + L_f). It is
    // the heat of what W_n actually lost, and it does not take T_s below the balance's lower
    // bound; an estimate already below that bound (a corrupt state) is left as it is.
    // In single precision an increment below the resolution of T_s is lost or rounded up,
    // as in the balance's own update; sublimation_cooling reports what T_s changed by.
    if (out.sublimation > zero) {
        const amrex::Real t_cooled = amrex::max(amrex::min(t_s, prm.t_min),
                                                t_s - lat_ice * out.sublimation / prm.c_s);
        out.sublimation_cooling = t_s - t_cooled;
        t_s = t_cooled;
    }

    // Melt: DRM95 Eq. (12), with C_t = 1 / C_s.
    if (w_n > zero && t_s > force_restore_snow_t_melt) {
        const amrex::Real potential = prm.c_s * (t_s - force_restore_snow_t_melt) / lat_ice;
        if (potential < w_n) {
            w_new = w_n - potential;
            out.melt = w_n - w_new;
            w_n = w_new;
            // The heat of the part W_n did not take stays in T_s for the next step; it is
            // zero to round-off in double precision.
            t_s = amrex::max(amrex::Real(force_restore_snow_t_melt),
                             force_restore_snow_t_melt + lat_ice * (potential - out.melt) / prm.c_s);
        } else {
            out.melt = w_n;
            w_n = zero;
            t_s -= lat_ice * out.melt / prm.c_s;
        }
    }
    // The balance's upper bound, after the melt has taken its heat.
    if (t_s > prm.t_max) { t_s = prm.t_max; }
    return out;
}

#endif // ERF_FORCE_RESTORE_SNOW_H_
