#ifndef ERF_FORCE_RESTORE_SNOW_H_
#define ERF_FORCE_RESTORE_SNOW_H_

#include <cmath>
#include <limits>

#include <AMReX_Algorithm.H>
#include <AMReX_GpuQualifiers.H>
#include <AMReX_Math.H>
#include <AMReX_REAL.H>

#include <ERF_Constants.H>               // CONST_GRAV
#include <ERF_MicrophysicsConstants.H>   // lat_ice, the latent heat of fusion
#include <ERF_NumericalConstants.H>      // zero
#include <ERF_ForceRestoreSoilIce.H>     // ice specific heat, density and conductivity (B00 Table 1)
#include <ERF_SimplifiedSEB.H>           // seb_force_restore_heat_capacity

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
 *   type the latent heat flux uses the canopy's resistance over the snow too, unless
 *   erf.radiation.seb_snow_direct_sublimation is set (next item).
 * - Sublimation of the snow's own (erf.radiation.seb_snow_direct_sublimation). DRM95 Fig. 1
 *   divides the column into bare soil, vegetation and snow, and the text gives no equation
 *   for the snow's flux. With the input the snow-covered part p_n of the column is a surface
 *   of ice in contact with the air, which gives vapor at the potential rate:
 *     E_n = rho p_n (q_sat(T_s) - q_a) / r_a,
 *   with r_a the aerodynamic resistance, at most the snow there is over the step. No canopy
 *   resistance and no soil resistance or soil-water factor act on it; the soil and the
 *   canopy act on the rest of the column, 1 - p_n (force_restore_snow_areas;
 *   erf_surface_moisture::snow_flux forms the flux in the surface layer, which hands back
 *   E_n as a share of the step's vapor flux). The snow step takes this E_n in place of
 *   p_ng E. p_n = p_ng; with erf.radiation.seb_snow_canopy_masking the snow lies on the part
 *   of the column the canopy leaves open, p_n = (1 - veg) p_ng with veg the apparent
 *   vegetation fraction of DRM95 Eq. 21, as in the albedo of Eq. 22. A downward flux (frost)
 *   forms on the snow at the potential rate; its water still goes to the soil.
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
 * With erf.radiation.seb_snow_ageing_enable the layer also carries the snow density rho_n
 * and the snow albedo alpha_n, and the snow enters the heat capacity of the surface and the
 * melt (DRM95 Sec. 2.2, their new scheme, ISBA1). A third field counts the snowfall since
 * the albedo was last refreshed.
 *
 * - Density (DRM95 Eq. 13), for a pack that is there at the end of the step:
 *     rho_n(t + dt) = (rho_n(t) - rho_max) exp(-tau_f dt / tau_1) + rho_max,
 *   with rho_max = 300 kg/m^3 (seb_snow_density_max_kg_m3), tau_f = 0.24 and
 *   tau_1 = 86400 s. New snow has rho_min = 100 kg/m^3 (seb_snow_density_min_kg_m3); after
 *   a snowfall rho_n is "the weighted average of the previous density and that of new
 *   snow". DRM95 does not name the weights; here they are the two masses:
 *     rho_n = (W_old rho_n + dW rho_min) / (W_old + dW).
 * - Albedo (DRM95 Eqs. 18-19), with T_s the surface temperature the step leaves:
 *     T_s <  T_00:  alpha_n(t + dt) = alpha_n(t) - tau_a dt / tau_1,
 *     T_s >= T_00:  alpha_n(t + dt) = (alpha_n(t) - alpha_min) exp(-tau_f dt / tau_1) + alpha_min,
 *   with tau_a = 0.008, alpha_min = 0.50 (seb_snow_albedo_min) and alpha_max = 0.85
 *   (seb_snow_albedo_max); the linear decrease stops at alpha_min. DRM95 Eq. 19 is printed
 *   with a positive exponent, which would let the albedo grow; the text calls it "an
 *   exponential decrease", so the exponent is negative here as in their Eq. 13.
 * - Refresh. "A snowfall refreshes the albedo back to 0.85 when it exceeds the threshold
 *   value of 10 mm" (DRM95 Sec. 2.2.2), with no period given. Here the snowfall since the
 *   last refresh is summed; when the sum reaches 10 kg/m^2
 *   (seb_snow_refresh_swe_kg_m2) the albedo returns to alpha_max and the sum to zero.
 * - A column that loses all its snow returns to rho_min, alpha_max and a zero sum: the
 *   next snow on it is new snow.
 * - Heat capacity and conductivity (DRM95 Sec. 2.2.1 and Eq. 14):
 *     c_n = c_i rho_n / rho_i,   lambda_n = lambda_i (rho_n / rho_w)^1.88,
 *   with c_i the volumetric heat capacity of ice. DRM95 gives lambda_i = 2.22 W/m/K and no
 *   value for c_i and rho_i; they are those of Boone et al. (2000, Table 1), 2106 J/kg/K
 *   times 900 kg/m^3, as in ERF_ForceRestoreSoilIce.H.
 * - Snow thermal coefficient (DRM95 Eq. 15): C_n = 2 (pi / (lambda_n c_n tau_1))^(1/2). Its
 *   inverse is the heat capacity of the snow the daily wave reaches [J/m^2/K],
 *   seb_force_restore_heat_capacity(lambda_n, c_n, tau) with tau the restore period of the
 *   balance (erf.radiation.seb_restore_timescale_s, one day by default).
 * - Total coefficient (DRM95 Eqs. 16-17):
 *     1 / C_t = (1 - veg)(1 - p_nc) / C_g + (1 - veg) p_nc / C_n + veg / C_v,
 *     p_nc = min(1, W_n / W_1),   W_1 = 70 kg/m^2 (seb_snow_thermal_swe_kg_m2).
 *   The balance holds one heat capacity C_s for the soil and the canopy
 *   (1 / C_g = 1 / C_v = C_s), so the heat capacity of the surface with snow is
 *     C = C_s + (1 - veg) p_nc (1 / C_n - C_s),
 *   with veg the vegetation fraction of the column (zero without seb_vegetation_type). The
 *   balance, the heat of sublimation and the melt all use this C, with W_n and rho_n at the
 *   start of the step.
 * - Melt (DRM95 Eq. 24 without vegetation): where snow lies and T_s* > T_00,
 *     F_n dt = p_nc (T_s* - T_00) / (C_n L_f),
 *   at most the snow there is. The melt takes L_f F_n dt from the surface, so
 *   T_s = T_s* - L_f F_n dt / C: the rest of the heat stays in the surface, which can be
 *   above T_00 with snow on the ground. With vegetation the same form is used, with the
 *   heat of the melt at most C (T_s* - T_00); with erf.radiation.seb_snow_canopy_masking the
 *   melt under a canopy follows DRM95 Eq. 23 (below).
 *   For W_n < W_1 the melt of a step is a fraction of the pack (p_nc = W_n / W_1), so this
 *   form alone never takes the last snow. A melting pack that would be left with less than
 *   1e-6 kg/m^2 (force_restore_snow_trace) melts whole; this is a choice of this code.
 *   Each step melts with the fraction p_nc / (C_n C) of the heat above T_00, whatever the
 *   step: over many short steps the surface of a pack that keeps receiving heat stays close
 *   to T_00, as with DRM95 Eq. 12.
 *
 * With erf.radiation.seb_snow_canopy_masking as well (it needs seb_snow_ageing_enable,
 * seb_deep_prognostic_enable and seb_vegetation_type), the canopy masks the snow (DRM95
 * Sec. 2.2.2) and the snow under it melts at a temperature of its own (DRM95 Sec. 2.2.3):
 *
 * - Snow on the canopy (DRM95 Eq. 20, from Pitman et al. 1991):
 *     p_nv = h_n / (h_n + 5 z_0),   h_n = W_n / rho_n,
 *   with h_n the snow depth [m] and z_0 the roughness length of the vegetation [m]: here
 *   Z0MVT of the column's land-use category (ERF_NoahMPVegetationTable.H), not the
 *   roughness length of the surface layer.
 * - Apparent vegetation fraction (DRM95 Eq. 21): veg = veg_0 (1 - p_nv), with veg_0 the
 *   snow-free vegetation fraction of the column. It is the veg of DRM95 Eq. 16 (the heat
 *   capacity C above), of Eq. 22 and of Eq. 23.
 * - Albedo (DRM95 Eq. 22):
 *     alpha_t = (1 - veg)(1 - p_ng) alpha_g + (1 - veg) p_ng alpha_n + veg alpha_v.
 *   The balance holds one snow-free albedo alpha_sf per column; here alpha_g = alpha_v =
 *   alpha_sf, as 1 / C_g = 1 / C_v = C_s in Eq. 16. A canopy that the snow does not bury
 *   keeps its snow-free albedo instead of taking the snow's as in Eq. 8.
 * - Snow temperature under a canopy (DRM95 Eq. 23): T_n = (1 - veg) T_s* + veg T_p, with
 *   T_p the deep temperature at the start of the step. DRM95's T_p is the prognostic daily
 *   mean of ISBA, so the masking needs seb_deep_prognostic_enable, where T_deep relaxes
 *   toward T_s (NP89 Eq. 6); without it T_deep would be the constant seb_t_deep_default.
 *   The melt of Eq. 24 uses T_n:
 *     F_n dt = p_nc (T_n - T_00) / (C_n L_f),
 *   where snow lies, T_n > T_00 and T_s* > T_00. DRM95 does not say where the heat of this
 *   melt comes from; here, as without the canopy, from the surface, at most C (T_s* - T_00):
 *   a warm deep soil under a surface below T_00 melts no snow, and the melt takes no more
 *   heat than the surface holds above T_00 (the trace rule above can add up to
 *   L_f * 1e-6 J/m^2 when it melts the last of the snow).
 *   Without vegetation (veg = 0) this is the melt above.
 *
 * Not here: the evaporation with the apparent vegetation fraction (the canopy's latent
 * heat flux uses veg_0; with erf.radiation.seb_snow_direct_sublimation it uses the apparent
 * one, force_restore_snow_areas), and the canopy factor of the soil ice (Boone et al. 2000;
 * ERF_ForceRestoreSoilIce.H), which also uses veg_0. The ageing of Eqs. 18-19 is
 * conditioned on the surface temperature at the end of the step, T_s+, as in DRM95.
 *
 * Reference:
 * - Pitman, A. J., Z.-L. Yang, J. G. Cogley, and A. Henderson-Sellers, 1991: Description of
 *   bare essentials of surface transfer for the Bureau of Meteorology Research Centre AGCM.
 *   BMRC Research Report 32 (as DRM95 cite it for Eq. 20; not seen here).
 * - Douville, H., J.-F. Royer, and J.-F. Mahfouf, 1995: A new snow parameterization for the
 *   Meteo-France climate model. Part I: validation in stand-alone experiments. Climate
 *   Dynamics, 12, 21-35.
 * - Boone, A., V. Masson, T. Meyers, and J. Noilhan, 2000: The influence of the inclusion
 *   of soil freezing on simulations by a soil-vegetation-atmosphere transfer scheme.
 *   J. Appl. Meteor., 39, 1544-1569 (Table 1: the specific heat and density of ice).
 */

/// The melting point T_00 [K] of DRM95 Eq. (12).
constexpr amrex::Real force_restore_snow_t_melt = amrex::Real(273.16);

/// The empirical factor beta [kg s^2/m^4] of DRM95 Eq. (10).
constexpr amrex::Real force_restore_snow_beta = amrex::Real(0.408);

/// The time unit tau_1 [s] of the ageing rates of DRM95 Eqs. (13), (18) and (19): one day.
constexpr amrex::Real force_restore_snow_tau_day = amrex::Real(86400.0);

/// The exponential rate tau_f [-] of DRM95 Eqs. (13) and (19).
constexpr amrex::Real force_restore_snow_tau_f = amrex::Real(0.24);

/// The linear rate tau_a [-] of DRM95 Eq. (18).
constexpr amrex::Real force_restore_snow_tau_a = amrex::Real(0.008);

/// With seb_snow_ageing_enable, a melting pack that DRM95 Eq. (24) would leave with less
/// snow than this [kg/m^2] melts whole (its heat, at most 0.34 J/m^2, from the surface).
constexpr amrex::Real force_restore_snow_trace = amrex::Real(1.0e-6);

/// The exponent of the snow conductivity, DRM95 Eq. (14).
constexpr amrex::Real force_restore_snow_conductivity_exponent = amrex::Real(1.88);

/// The factor of the roughness length in the snow fraction of the canopy, DRM95 Eq. (20).
constexpr amrex::Real force_restore_snow_canopy_z0_factor = amrex::Real(5.0);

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
    // DRM95 Sec. 2.2 (seb_snow_ageing_enable); albedo above is then the albedo at the start.
    bool        ageing    = false;                ///< Prognostic density and albedo, snow heat capacity (seb_snow_ageing_enable)
    amrex::Real rho_min   = amrex::Real(100.0);   ///< Density of new snow rho_min [kg/m^3] (seb_snow_density_min_kg_m3)
    amrex::Real rho_max   = amrex::Real(300.0);   ///< Density of old snow rho_max [kg/m^3] (seb_snow_density_max_kg_m3)
    amrex::Real alb_min   = amrex::Real(0.50);    ///< Albedo of old snow alpha_min [-] (seb_snow_albedo_min)
    amrex::Real alb_max   = amrex::Real(0.85);    ///< Albedo of new snow alpha_max [-] (seb_snow_albedo_max)
    amrex::Real w_refresh = amrex::Real(10.0);    ///< Snowfall that refreshes the albedo [kg/m^2] (seb_snow_refresh_swe_kg_m2)
    amrex::Real w_1       = amrex::Real(70.0);    ///< W_1 of p_nc [kg/m^2] (seb_snow_thermal_swe_kg_m2)
    amrex::Real tau       = amrex::Real(86400.0); ///< Restore period of the balance [s] (seb_restore_timescale_s)
    // DRM95 Eqs. 20-23 (seb_snow_canopy_masking; needs ageing).
    bool        canopy_masking = false;          ///< The canopy masks the snow; melt at T_n (seb_snow_canopy_masking)
    /// The step is handed the snow's own sublimation E_n, not the column's evaporation
    /// (seb_snow_direct_sublimation)
    bool        direct_sublimation = false;
};

/**
 * @brief The ageing state of the snow of one column (seb_snow_ageing_enable).
 */
struct ForceRestoreSnowAge
{
    amrex::Real rho   = amrex::Real(100.0);  ///< Snow density rho_n [kg/m^3]
    amrex::Real alb   = amrex::Real(0.85);   ///< Snow albedo alpha_n [-]
    amrex::Real fresh = amrex::Real(0.0);    ///< Snowfall since the albedo was last refreshed [kg/m^2]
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
 * @brief Surface albedo with snow of albedo @p alb_n, DRM95 Eq. (8) with the prognostic
 *        snow albedo of their Sec. 2.2.2.
 *
 * @param[in] alb_ground snow-free albedo of the column [-]
 * @param[in] w_n        snow water equivalent [kg/m^2]
 * @param[in] alb_n      snow albedo alpha_n [-]
 * @param[in] prm        parameters
 * @return (1 - p_ng) alpha_g + p_ng alpha_n
 */
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
amrex::Real force_restore_snow_albedo (amrex::Real alb_ground, amrex::Real w_n, amrex::Real alb_n,
                                       const ForceRestoreSnowParams& prm) noexcept
{
    const amrex::Real p_ng = force_restore_snow_fraction(w_n, prm.w_crn);
    return (amrex::Real(1.0) - p_ng) * alb_ground + p_ng * alb_n;
}

/**
 * @brief Snow fraction p_nc of the heat transfer coefficient, DRM95 Eq. (17).
 *
 * @param[in] w_n snow water equivalent [kg/m^2]
 * @param[in] w_1 W_1 [kg/m^2], > 0
 * @return min(1, W_n / W_1); zero for no snow or a non-finite W_n.
 */
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
amrex::Real force_restore_snow_thermal_fraction (amrex::Real w_n, amrex::Real w_1) noexcept
{
    if (!(w_n > amrex::Real(0.0)) || !amrex::Math::isfinite(w_n)) { return amrex::Real(0.0); }
    return amrex::min(amrex::Real(1.0), w_n / w_1);
}

/**
 * @brief Snow fraction p_nv of the canopy, DRM95 Eq. (20).
 *
 * @param[in] w_n   snow water equivalent [kg/m^2]
 * @param[in] rho_n snow density [kg/m^3]
 * @param[in] z0    roughness length of the vegetation [m]; a value <= 0 counts as 0
 * @return h_n / (h_n + 5 z0) with h_n = W_n / rho_n, in [0, 1]; zero for no snow, or for a
 *         W_n or a density that is not finite and positive.
 */
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
amrex::Real force_restore_snow_canopy_fraction (amrex::Real w_n, amrex::Real rho_n,
                                                amrex::Real z0) noexcept
{
    if (!(w_n > amrex::Real(0.0)) || !amrex::Math::isfinite(w_n) ||
        !(rho_n > amrex::Real(0.0)) || !amrex::Math::isfinite(rho_n)) { return amrex::Real(0.0); }
    const amrex::Real h_n = w_n / rho_n;
    // A trace of snow can give h_n = 0 (underflow); with z_0 = 0 that would be 0 / 0.
    if (!(h_n > amrex::Real(0.0))) { return amrex::Real(0.0); }
    const amrex::Real z = (z0 > amrex::Real(0.0)) ? z0 : amrex::Real(0.0);
    return h_n / (h_n + force_restore_snow_canopy_z0_factor * z);
}

/**
 * @brief The vegetation fraction the snow scheme uses: with prm.canopy_masking the
 *        apparent fraction veg_0 (1 - p_nv) of DRM95 Eq. (21), otherwise @p veg.
 *
 * The balance (the heat capacity of DRM95 Eq. 16) and the snow step call this with the
 * same state at the start of the step, so that both use one fraction.
 *
 * @param[in] veg   snow-free vegetation fraction veg_0 of the column [-]
 * @param[in] w_n   snow water equivalent [kg/m^2]
 * @param[in] rho_n snow density [kg/m^3]
 * @param[in] z0    roughness length of the vegetation [m]
 * @param[in] prm   parameters
 * @return a fraction in [0, 1] with prm.canopy_masking; @p veg as given otherwise
 */
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
amrex::Real force_restore_snow_vegetation (amrex::Real veg, amrex::Real w_n, amrex::Real rho_n,
                                           amrex::Real z0, const ForceRestoreSnowParams& prm) noexcept
{
    if (!prm.canopy_masking) { return veg; }
    const amrex::Real veg_0 = amrex::max(amrex::Real(0.0), amrex::min(amrex::Real(1.0), veg));
    if (!(veg_0 > amrex::Real(0.0))) { return amrex::Real(0.0); }
    return veg_0 * (amrex::Real(1.0) - force_restore_snow_canopy_fraction(w_n, rho_n, z0));
}

/**
 * @brief The parts of a column for the vapor flux with erf.radiation.seb_snow_direct_sublimation.
 */
struct ForceRestoreSnowAreas
{
    amrex::Real snow = amrex::Real(0.0);           ///< Snow-covered fraction p_n of the column [-]
    amrex::Real veg_snow_free = amrex::Real(0.0);  ///< Vegetated fraction of the rest of the column [-]
};

/**
 * @brief The snow-covered fraction of a column and the vegetated fraction of the rest
 *        (DRM95 Fig. 1), for the vapor flux of erf.radiation.seb_snow_direct_sublimation.
 *
 * Without prm.canopy_masking the snow covers the ground and the canopy alike (DRM95 Eq. 8):
 * the parts are bare soil (1 - veg_0)(1 - p_ng), vegetation veg_0 (1 - p_ng) and snow p_ng,
 * so the rest of the column keeps the vegetated fraction veg_0. With prm.canopy_masking
 * the parts are those of the albedo of DRM95 Eq. 22: bare soil (1 - veg)(1 - p_ng), snow
 * (1 - veg) p_ng and vegetation veg, with veg the apparent fraction of Eq. 21
 * (force_restore_snow_vegetation), so the rest of the column has the vegetated fraction
 * veg / (1 - (1 - veg) p_ng). The three parts add up to 1 in both cases.
 *
 * @param[in] veg   snow-free vegetation fraction veg_0 of the column [-]
 * @param[in] w_n   snow water equivalent [kg/m^2]
 * @param[in] rho_n snow density [kg/m^3]; used only with prm.canopy_masking
 * @param[in] z0    roughness length of the vegetation [m]; used only with prm.canopy_masking
 * @param[in] prm   parameters
 * @return the two fractions, each in [0, 1]; without snow, 0 and veg_0
 */
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
ForceRestoreSnowAreas
force_restore_snow_areas (amrex::Real veg, amrex::Real w_n, amrex::Real rho_n, amrex::Real z0,
                          const ForceRestoreSnowParams& prm) noexcept
{
    const amrex::Real veg_0 = amrex::max(amrex::Real(0.0), amrex::min(amrex::Real(1.0), veg));
    const amrex::Real p_ng = force_restore_snow_fraction(w_n, prm.w_crn);
    if (!prm.canopy_masking) { return {p_ng, veg_0}; }
    const amrex::Real veg_a = force_restore_snow_vegetation(veg_0, w_n, rho_n, z0, prm);
    const amrex::Real snow = (amrex::Real(1.0) - veg_a) * p_ng;
    const amrex::Real open = amrex::Real(1.0) - snow;
    return {snow, (open > amrex::Real(0.0)) ? amrex::min(amrex::Real(1.0), veg_a / open)
                                            : amrex::Real(0.0)};
}

/**
 * @brief The sublimation rate E_n [kg/m^2/s] a snow step takes from the snow.
 *
 * @param[in] e    with prm.direct_sublimation the snow's own vapor flux, as the surface
 *                 layer formed it; otherwise the evaporation of the column, of which the
 *                 snow gives the part p_ng. Positive upward, >= 0
 * @param[in] p_ng snow cover fraction of DRM95 Eq. (7) at the start of the step
 * @param[in] prm  parameters
 */
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
amrex::Real force_restore_snow_sublimation_rate (amrex::Real e, amrex::Real p_ng,
                                                 const ForceRestoreSnowParams& prm) noexcept
{
    return prm.direct_sublimation ? e : p_ng * e;
}

/**
 * @brief Surface albedo with snow under a canopy that masks it, DRM95 Eq. (22).
 *
 * @param[in] alb_g snow-free albedo alpha_g of the bare ground [-]
 * @param[in] alb_v albedo alpha_v of the canopy [-]
 * @param[in] w_n   snow water equivalent [kg/m^2]
 * @param[in] alb_n snow albedo alpha_n [-]
 * @param[in] veg   apparent vegetation fraction [-], force_restore_snow_vegetation()
 * @param[in] prm   parameters
 * @return (1 - veg)(1 - p_ng) alpha_g + (1 - veg) p_ng alpha_n + veg alpha_v
 */
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
amrex::Real force_restore_snow_albedo_masked (amrex::Real alb_g, amrex::Real alb_v, amrex::Real w_n,
                                              amrex::Real alb_n, amrex::Real veg,
                                              const ForceRestoreSnowParams& prm) noexcept
{
    const amrex::Real p_ng = force_restore_snow_fraction(w_n, prm.w_crn);
    const amrex::Real open = amrex::Real(1.0) - veg;
    return open * (amrex::Real(1.0) - p_ng) * alb_g + open * p_ng * alb_n + veg * alb_v;
}

/**
 * @brief Surface albedo with snow under a canopy that masks it, DRM95 Eq. (22) with one
 *        snow-free albedo for the ground and the canopy.
 *
 * @param[in] alb_sf snow-free albedo of the column [-] (alpha_g = alpha_v)
 * @param[in] w_n    snow water equivalent [kg/m^2]
 * @param[in] alb_n  snow albedo alpha_n [-]
 * @param[in] veg    apparent vegetation fraction [-], force_restore_snow_vegetation()
 * @param[in] prm    parameters
 * @return (1 - veg)(1 - p_ng) alpha_sf + (1 - veg) p_ng alpha_n + veg alpha_sf; the albedo
 *         of DRM95 Eq. (8) for veg = 0
 */
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
amrex::Real force_restore_snow_albedo_masked (amrex::Real alb_sf, amrex::Real w_n,
                                              amrex::Real alb_n, amrex::Real veg,
                                              const ForceRestoreSnowParams& prm) noexcept
{
    return force_restore_snow_albedo_masked(alb_sf, alb_sf, w_n, alb_n, veg, prm);
}

/**
 * @brief Temperature of the snow under a canopy, DRM95 Eq. (23).
 *
 * @param[in] t_s the balance's estimate T_s* of the surface temperature [K]
 * @param[in] t_p the deep temperature T_p of the balance [K]
 * @param[in] veg apparent vegetation fraction [-]
 * @return (1 - veg) T_s* + veg T_p
 */
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
amrex::Real force_restore_snow_canopy_temperature (amrex::Real t_s, amrex::Real t_p,
                                                   amrex::Real veg) noexcept
{
    return (amrex::Real(1.0) - veg) * t_s + veg * t_p;
}

/**
 * @brief Volumetric heat capacity of snow c_n = c_i rho_n / rho_i [J/m^3/K], DRM95
 *        Sec. 2.2.1, with c_i the volumetric heat capacity of ice (B00 Table 1).
 */
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
amrex::Real force_restore_snow_heat_capacity (amrex::Real rho_n) noexcept
{
    return force_restore_soil_ice_c_i * rho_n;
}

/**
 * @brief Thermal conductivity of snow lambda_n = lambda_i (rho_n / rho_w)^1.88 [W/m/K],
 *        DRM95 Eq. (14).
 */
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
amrex::Real force_restore_snow_conductivity (amrex::Real rho_n) noexcept
{
    return force_restore_soil_ice_lambda_i *
           std::pow(rho_n / rhor, force_restore_snow_conductivity_exponent);
}

/**
 * @brief Heat capacity of the snow the wave of period @p tau reaches, 1 / C_n [J/m^2/K],
 *        DRM95 Eq. (15): sqrt(lambda_n c_n tau / pi) / 2.
 *
 * @param[in] rho_n snow density [kg/m^3], > 0
 * @param[in] tau   restore period of the balance [s], > 0
 */
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
amrex::Real force_restore_snow_thermal_inertia (amrex::Real rho_n, amrex::Real tau) noexcept
{
    return seb_force_restore_heat_capacity(force_restore_snow_conductivity(rho_n),
                                           force_restore_snow_heat_capacity(rho_n), tau);
}

/**
 * @brief Heat capacity of the surface with snow, 1 / C_t [J/m^2/K], DRM95 Eq. (16) with one
 *        heat capacity C_s for the soil and the canopy.
 *
 * @param[in] w_n   snow water equivalent [kg/m^2]
 * @param[in] rho_n snow density [kg/m^3]
 * @param[in] veg   vegetation fraction of the column [-], in [0, 1]
 * @param[in] prm   parameters
 * @return C_s + (1 - veg) p_nc (1 / C_n - C_s); C_s without snow, without
 *         seb_snow_ageing_enable, or for a density that is not finite and positive (a
 *         corrupt state, which the snow step reports).
 */
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
amrex::Real force_restore_snow_surface_heat_capacity (amrex::Real w_n, amrex::Real rho_n,
                                                      amrex::Real veg,
                                                      const ForceRestoreSnowParams& prm) noexcept
{
    if (!prm.ageing) { return prm.c_s; }
    const amrex::Real p_nc = force_restore_snow_thermal_fraction(w_n, prm.w_1);
    if (!(p_nc > amrex::Real(0.0)) || !(rho_n > amrex::Real(0.0)) ||
        !amrex::Math::isfinite(rho_n)) { return prm.c_s; }
    const amrex::Real bare = amrex::Real(1.0) - amrex::max(amrex::Real(0.0),
                                                           amrex::min(amrex::Real(1.0), veg));
    return prm.c_s + bare * p_nc * (force_restore_snow_thermal_inertia(rho_n, prm.tau) - prm.c_s);
}

/// The change of the net surface heating per kelvin of T_s [W/m^2/K] that
/// force_restore_snow_step_limit() takes: the emitted longwave (about 5) and a strong
/// turbulent exchange.
constexpr amrex::Real force_restore_snow_step_limit_lambda = amrex::Real(100.0);
/// What the snow's own vapor flux (erf.radiation.seb_snow_direct_sublimation) adds to it: the
/// flux is explicit in T_s through q_sat(T_s) and takes L_v + L_f, so it adds
/// rho (L_v + L_f) p_n (dq_sat/dT) / r_a, about 100 W/m^2/K at 273.16 K under full cover with
/// an aerodynamic resistance of 10 s/m (rho = 1.2 kg/m^3, dq_sat/dT = 2.8e-4 1/K).
constexpr amrex::Real force_restore_snow_step_limit_lambda_sublimation = amrex::Real(100.0);

/// lambda of force_restore_snow_step_limit() [W/m^2/K] for @p prm.
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
amrex::Real force_restore_snow_step_lambda (const ForceRestoreSnowParams& prm) noexcept
{
    return force_restore_snow_step_limit_lambda +
           (prm.direct_sublimation ? force_restore_snow_step_limit_lambda_sublimation : amrex::Real(0.0));
}

/**
 * @brief The step above which the explicit balance can oscillate under new snow [s].
 *
 * The balance advances T_s with the gain 1 - dt (lambda / C + 2 pi / tau), lambda the change
 * of the net surface heating per kelvin of T_s. T_s oscillates for dt above
 * 1 / (lambda / C + 2 pi / tau) and grows for twice that. This is that step for
 * lambda = force_restore_snow_step_lambda(prm) and the smaller of C_s and the heat capacity
 * of new snow, 1 / C_n at rho_min: 65 s for the defaults (197 s for C_s = 2e4 alone), and
 * 32 s with erf.radiation.seb_snow_direct_sublimation. An estimate for a warning, not a bound
 * the code enforces.
 */
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
amrex::Real force_restore_snow_step_limit (const ForceRestoreSnowParams& prm) noexcept
{
    const amrex::Real c = amrex::min(prm.c_s, force_restore_snow_thermal_inertia(prm.rho_min, prm.tau));
    return amrex::Real(1.0) / (force_restore_snow_step_lambda(prm) / c
                               + amrex::Real(2.0) * amrex::Real(3.14159265358979323846) / prm.tau);
}

/**
 * @brief Snow density after @p dt of settling, DRM95 Eq. (13).
 *
 * Written as an increment with expm1, so that a step much shorter than tau_1 / tau_f is not
 * lost in the rounding of exp() (single precision).
 *
 * @return (rho_n - rho_max) exp(-tau_f dt / tau_1) + rho_max
 */
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
amrex::Real force_restore_snow_age_density (amrex::Real rho_n, amrex::Real dt,
                                            const ForceRestoreSnowParams& prm) noexcept
{
    const amrex::Real gain = -std::expm1(-force_restore_snow_tau_f * dt / force_restore_snow_tau_day);
    return rho_n + (prm.rho_max - rho_n) * gain;
}

/**
 * @brief Snow albedo after @p dt of ageing, DRM95 Eqs. (18) and (19).
 *
 * @param[in] alb_n snow albedo [-]
 * @param[in] t_s   surface temperature [K]
 * @param[in] dt    the step [s]
 * @param[in] prm   parameters
 * @return below T_00 the linear decrease of Eq. (18), not below alpha_min; at or above T_00
 *         the exponential decrease toward alpha_min of Eq. (19)
 *
 * @note The decrease of Eq. (18) in one step is 9.3e-8 dt. In single precision the albedo
 *       resolves 6e-8, so a step below about 1 s ages the cold albedo at a wrong rate and a
 *       step below about 0.3 s does not age it. Double precision has no such limit.
 */
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
amrex::Real force_restore_snow_age_albedo (amrex::Real alb_n, amrex::Real t_s, amrex::Real dt,
                                           const ForceRestoreSnowParams& prm) noexcept
{
    if (t_s < force_restore_snow_t_melt) {
        return amrex::max(prm.alb_min,
                          alb_n - force_restore_snow_tau_a * dt / force_restore_snow_tau_day);
    }
    const amrex::Real gain = -std::expm1(-force_restore_snow_tau_f * dt / force_restore_snow_tau_day);
    return alb_n + (prm.alb_min - alb_n) * gain;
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
 * @param[in]     e   evaporation LE / L_v [kg/m^2/s], positive upward; with
 *                    prm.direct_sublimation the snow's own part of it, E_n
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
    w_new = w_n - amrex::min(force_restore_snow_sublimation_rate(e, p_ng, prm) * dt,
                             amrex::max(w_n, amrex::Real(0.0)));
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

/**
 * @brief One step of the snow layer of one column with erf.radiation.seb_snow_ageing_enable
 *        (DRM95 Sec. 2.2), after the balance has updated T_s with the heat capacity
 *        force_restore_snow_surface_heat_capacity() of the state at the start of the step.
 *
 * The order is snowfall (with the density of the mixture and the albedo refresh),
 * sublimation (with its heat), melt (DRM95 Eq. 24), and the ageing of the pack that is left
 * (DRM95 Eqs. 13, 18, 19). The snow budget closes as in force_restore_snow_step().
 *
 * @param[in,out] w_n snow water equivalent [kg/m^2]
 * @param[in,out] t_s surface temperature [K]: the balance's estimate in; out, the value
 *                    after the heat of sublimation and the melt, at least prm.t_min (where
 *                    the estimate was) and at most prm.t_max. It can be above T_00 with snow
 *                    left.
 * @param[in,out] age density, albedo and snowfall since the last refresh
 * @param[in]     p_n frozen precipitation [kg/m^2/s]
 * @param[in]     e   evaporation LE / L_v [kg/m^2/s], positive upward; with
 *                    prm.direct_sublimation the snow's own part of it, E_n
 * @param[in]     veg snow-free vegetation fraction of the column [-]
 * @param[in]     dt  the step [s]
 * @param[in]     prm parameters
 * @param[in]     z0  with prm.canopy_masking, the roughness length of the vegetation [m]
 *                    (DRM95 Eq. 20); not used otherwise
 * @param[in]     t_p with prm.canopy_masking, the deep temperature [K] (DRM95 Eq. 23); not
 *                    used otherwise
 * @return the snow taken in, sublimated and melted, and the cooling by the sublimation
 */
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
ForceRestoreSnowFluxes
force_restore_snow_step_ageing (amrex::Real& w_n, amrex::Real& t_s, ForceRestoreSnowAge& age,
                                amrex::Real p_n, amrex::Real e, amrex::Real veg,
                                amrex::Real dt, const ForceRestoreSnowParams& prm,
                                amrex::Real z0 = amrex::Real(0.0),
                                amrex::Real t_p = amrex::Real(0.0)) noexcept
{
    ForceRestoreSnowFluxes out;
    if (!(p_n > zero) || !amrex::Math::isfinite(p_n)) { p_n = zero; }
    if (!(e > zero) || !amrex::Math::isfinite(e)) { e = zero; }

    // A column without snow holds no density and no albedo of its own (at the start of a
    // run, or after a restart from a checkpoint without these fields): its next snow is new.
    if (w_n == zero) {
        age.rho = prm.rho_min;
        age.alb = prm.alb_max;
        age.fresh = zero;
    }
    // A rounding guard, not a range check: the mean over fine columns or the fill of a new
    // level can leave a value on a bound one rounding step outside it. ForceRestoreSnow::step()
    // counts the columns that came in further out.
    age.rho = amrex::min(prm.rho_max, amrex::max(prm.rho_min, age.rho));
    age.alb = amrex::min(prm.alb_max, amrex::max(prm.alb_min, age.alb));

    // The state at the start of the step: the cover fraction of DRM95 Eq. (7), the snow
    // fraction of Eq. (17), the vegetation fraction (apparent, Eq. 21, with
    // prm.canopy_masking), and the heat capacities the balance used for T_s.
    const amrex::Real p_ng = force_restore_snow_fraction(w_n, prm.w_crn);
    const amrex::Real p_nc = force_restore_snow_thermal_fraction(w_n, prm.w_1);
    const amrex::Real veg_s = force_restore_snow_vegetation(veg, w_n, age.rho, z0, prm);
    const amrex::Real c_t  = force_restore_snow_surface_heat_capacity(w_n, age.rho, veg_s, prm);
    const bool rho_ok = age.rho > zero && amrex::Math::isfinite(age.rho);
    const amrex::Real c_n = rho_ok ? force_restore_snow_thermal_inertia(age.rho, prm.tau) : zero;

    // Snowfall: DRM95 Eq. (6), first term. As in force_restore_snow_step(), each term
    // reports what W_n actually changed by.
    amrex::Real w_new = w_n + p_n * dt;
    out.snowfall = w_new - w_n;
    if (out.snowfall > zero) {
        // The density of the mixture, weighted by the two masses, as a step from the old
        // density toward that of new snow: snow on the lower bound stays on it exactly.
        const amrex::Real w_old = amrex::max(w_n, amrex::Real(0.0));
        age.rho += (prm.rho_min - age.rho) * (out.snowfall / (w_old + out.snowfall));
        // The snowfall since the last refresh; enough of it makes the albedo that of new snow.
        age.fresh += out.snowfall;
        if (age.fresh >= prm.w_refresh) {
            age.alb = prm.alb_max;
            age.fresh = zero;
        }
    }
    w_n = w_new;

    // Sublimation from the covered fraction: DRM95 Eq. (6), second term.
    w_new = w_n - amrex::min(force_restore_snow_sublimation_rate(e, p_ng, prm) * dt,
                             amrex::max(w_n, amrex::Real(0.0)));
    out.sublimation = w_n - w_new;
    w_n = w_new;

    // The heat of sublimation the balance did not take, from the surface with its snow.
    if (out.sublimation > zero) {
        const amrex::Real t_cooled = amrex::max(amrex::min(t_s, prm.t_min),
                                                t_s - lat_ice * out.sublimation / c_t);
        out.sublimation_cooling = t_s - t_cooled;
        t_s = t_cooled;
    }

    // Melt: DRM95 Eq. (24) without vegetation, F_n dt = p_nc (T_s* - T_00) / (C_n L_f). Its
    // heat is at most the heat the surface holds above T_00 (the bound acts only with
    // vegetation, where C leaves out the snow under the canopy). With prm.canopy_masking the
    // snow under the canopy melts at T_n of DRM95 Eq. (23), with the same bound.
    bool melts = false;
    amrex::Real potential = zero;
    if (prm.canopy_masking) {
        const amrex::Real t_n = force_restore_snow_canopy_temperature(t_s, t_p, veg_s);
        melts = w_n > zero && t_s > force_restore_snow_t_melt &&
                t_n > force_restore_snow_t_melt && p_nc > zero;
        if (melts) {
            potential = amrex::min(p_nc * c_n * (t_n - force_restore_snow_t_melt),
                                   c_t * (t_s - force_restore_snow_t_melt)) / lat_ice;
        }
    } else {
        melts = w_n > zero && t_s > force_restore_snow_t_melt && p_nc > zero;
        if (melts) {
            const amrex::Real c_melt = amrex::min(p_nc * c_n, c_t);
            potential = c_melt * (t_s - force_restore_snow_t_melt) / lat_ice;
        }
    }
    if (melts) {
        // With p_nc = W_n / W_1 the melt of a thin pack is a fraction of the pack, so Eq. 24
        // alone never takes the last snow: a melting pack that would be left with less than
        // force_restore_snow_trace melts whole.
        if (potential < w_n && w_n - potential >= force_restore_snow_trace) {
            w_new = w_n - potential;
            out.melt = w_n - w_new;
            w_n = w_new;
        } else {
            out.melt = w_n;
            w_n = zero;
        }
        // The rest of the heat stays in the surface, not below T_00.
        t_s = amrex::max(amrex::Real(force_restore_snow_t_melt),
                         t_s - lat_ice * out.melt / c_t);
    }
    // The balance's upper bound, after the melt has taken its heat.
    if (t_s > prm.t_max) { t_s = prm.t_max; }

    if (w_n > zero) {
        // The pack that is left settles and darkens: DRM95 Eqs. (13), (18), (19).
        age.rho = force_restore_snow_age_density(age.rho, dt, prm);
        age.alb = force_restore_snow_age_albedo(age.alb, t_s, dt, prm);
    } else {
        // No snow left: the next snow on this column is new snow.
        age.rho = prm.rho_min;
        age.alb = prm.alb_max;
        age.fresh = zero;
    }
    return out;
}

#endif // ERF_FORCE_RESTORE_SNOW_H_
