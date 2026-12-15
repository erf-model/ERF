#ifndef ERF_FORCE_RESTORE_SOIL_ICE_H_
#define ERF_FORCE_RESTORE_SOIL_ICE_H_

#include <cmath>

#include <AMReX_Algorithm.H>
#include <AMReX_GpuQualifiers.H>
#include <AMReX_Math.H>
#include <AMReX_REAL.H>

#include <ERF_MicrophysicsConstants.H>   // lat_ice, the latent heat of fusion; rhor, the density of water
#include <ERF_SimplifiedSEB.H>           // seb_force_restore_heat_capacity, seb_soil_heat_capacity

/**
 * @file ERF_ForceRestoreSoilIce.H
 * @brief Frozen soil water on the two-stream force-restore surface
 *        (erf.radiation.seb_soil_freezing_enable): the two-reservoir soil ice scheme of
 *        Boone, Masson, Meyers and Noilhan (2000, "B00"), their Sec. 3a.
 *
 * The state is the liquid water equivalent volumetric ice content [m^3/m^3] of two
 * reservoirs: w_sf, in the surface layer d_s deep (erf.radiation.seb_moisture_layer_depth_m),
 * and w_pf, in the layer below it, d_2 - d_s deep (d_2 is
 * erf.radiation.seb_deep_layer_depth_m). The liquid water is the balance's q_s (B00's w_s)
 * and the hydrology's q_deep (B00's w_p, the mean of the whole column d_2).
 *
 * - Ice (B00 Eqs. 6-7, without the sublimation of soil ice E_gf):
 *     dw_sf/dt = F_sw / (rho_w d_s),   dw_pf/dt = F_pw / (rho_w (d_2 - d_s)),
 *   and the liquid water loses what freezes (B00 Eqs. 4-5):
 *     dq_s/dt = -F_sw / (rho_w d_s),   dq_deep/dt = -F_pw / (rho_w d_2).
 * - Net phase change (B00 Eqs. 8a-b), freezing minus melting [kg/m^2/s]:
 *     F_sw = (1 - p_ng)(F_sf - F_sm),  F_pw = (1 - p_ng)(F_pf - F_pm).
 *   B00 writes the snow fraction p_nc; the snow layer here holds one fraction, p_ng of
 *   Douville et al. (1995) Eq. (7) (ERF_ForceRestoreSnow.H), which is used in its place,
 *   formed from the snow at the start of the step (before the snow step), as the balance's
 *   heat capacity and albedo are.
 * - Rates (B00 Eqs. 9a-b, 10a-b), with T_f = 273.16 K and tau_i = 3300 s:
 *     F_sf = (1/tau_i) min[K_s eps_sf max(0, T_f - T_s) / (C_I L_f), rho_w d_s (q_s - w_min)],
 *     F_sm = (1/tau_i) min[K_s eps_sm max(0, T_s - T_f) / (C_I L_f), rho_w d_s w_sf],
 *     F_pf = (delta_pf/tau_i) min[eps_pf max(0, T_f - T_2) / (C_I L_f),
 *                                 rho_w (d_2 - d_s)(q_deep - w_min)],
 *     F_pm = (1/tau_i) min[eps_pm max(0, T_2 - T_f) / (C_I L_f), rho_w (d_2 - d_s) w_pf].
 * - Canopy factor (B00 Eq. 11): K_s = (1 - veg/K_2)(1 - LAI/K_3), K_2 = 5, K_3 = 30.
 * - Water available (B00 Eqs. 12a-b), w_min = 0.01:
 *     eps_jf = (w_j - w_min) / w_sat,   eps_jm = w_jf / (w_sat - w_min),   each in [0, 1].
 * - Depth limit of the deep ice (B00 Eqs. 13-15): delta_pf = 1 while
 *     z_f = d_2 w_pf / (w_pf + q_deep)  <  z_fmax = 4 / (C_G c_g),
 *   and 0 beyond. C_G is the soil thermal coefficient [K m^2/J]; here 1 / C_G is the
 *   surface heat capacity C_s of the balance (erf.radiation.seb_surface_heat_capacity), and
 *   c_g the heat capacity of the soil at its liquid water content (seb_soil_heat_capacity).
 *   B00's C_G with ice (their Eq. B2) is not used.
 * - Ice thermal coefficient (B00 Eq. B3 and Table 1):
 *     C_I = 2 [pi / (lambda_i c_i rho_i tau)]^(1/2),
 *   with lambda_i = 2.22 W/m/K, c_i = 2106 J/kg/K, rho_i = 900 kg/m^3 and tau the restore
 *   period (erf.radiation.seb_restore_timescale_s; one day in B00). 1 / C_I is
 *   seb_force_restore_heat_capacity(lambda_i, c_i rho_i, tau), 1.70e5 J/m^2/K for one day.
 * - Latent heat (B00 Eqs. 1-2): freezing warms and melting cools the layer,
 *     dT_s/dt = L_f F_sw / C_T,   dT_2/dt = L_f F_pw / C_s.
 *   B00 Eq. (1) takes the latent heat of the surface layer with the total coefficient
 *   C_T of the surface, and Eq. (2) that of the deep layer with the soil's C_G. C_T is the
 *   heat capacity of the surface the balance uses in the same step: C_s, or with
 *   erf.radiation.seb_snow_ageing_enable that of the surface with snow (Douville et al.
 *   1995, Eq. 16; force_restore_snow_surface_heat_capacity in ERF_ForceRestoreSnow.H), formed
 *   from the snow at the start of the step. C_T = C_s without snow.
 *
 * Time integration. B00 applies the phase change at the end of a step, forward in time.
 * With the first argument of each min, the latent heat relaxes the temperature toward T_f
 * at the rate r = (1 - p_ng) K_s eps / (tau_i C_I C), with C = C_T for the surface layer and
 * C_s for the deep layer, which is linear in the temperature
 * while eps is held at its value at the start of the step. It is integrated exactly here,
 *     T_new - T_f = (T_old - T_f) exp(-r dt),
 * as the hydrology integrates its relaxation terms: the temperature cannot cross T_f
 * whatever the step, and for r dt << 1 this is B00's rate times dt. The second argument
 * (the water there is) becomes the fraction 1 - exp(-(1 - p_ng) dt/tau_i) of it, at most
 * all of it. With eps held, a step of an hour freezes up to a few per cent more than the
 * coupled equations give (eps falls as the water freezes).
 *
 * Each layer conserves its water and heat to round-off:
 *     rho_w d_s (dq_s + dw_sf) = 0,   rho_w [d_2 dq_deep + (d_2 - d_s) dw_pf] = 0,
 *     C dT = L_f (mass frozen - mass melted).
 *
 * Not here: the sublimation of soil ice (B00 Eq. 20), and the changes to the coefficients
 * C_1, C_2, w_seq and C_G (B00 appendix B), which the balance does not use. The reduced
 * porosity, field capacity and wilting point (B00 Eqs. 16-17) are applied by the hydrology
 * (ERF_ForceRestoreHydrology.H) and by ForceRestoreLand::seb_surface_moisture.
 *
 * Reference:
 * - Boone, A., V. Masson, T. Meyers, and J. Noilhan, 2000: The influence of the inclusion
 *   of soil freezing on simulations by a soil-vegetation-atmosphere transfer scheme.
 *   J. Appl. Meteor., 39, 1544-1569, doi:10.1175/1520-0450(2000)039<1544:TIOTIO>2.0.CO;2.
 */

/// The triple point temperature T_f [K] of B00 Eqs. (9)-(10).
constexpr amrex::Real force_restore_soil_ice_t_freeze = amrex::Real(273.16);
/// The minimum volumetric liquid water content w_min [m^3/m^3] of B00 Sec. 3a.
constexpr amrex::Real force_restore_soil_ice_w_min = amrex::Real(0.01);
/// The time scale of the phase change tau_i [s] of B00 Eqs. (9)-(10).
constexpr amrex::Real force_restore_soil_ice_tau = amrex::Real(3300.0);
/// The canopy coefficients K_2 and K_3 [-] of B00 Eq. (11).
constexpr amrex::Real force_restore_soil_ice_k2 = amrex::Real(5.0);
constexpr amrex::Real force_restore_soil_ice_k3 = amrex::Real(30.0);
/// Ice specific heat [J/kg/K], density [kg/m^3] and thermal conductivity [W/m/K], B00 Table 1.
constexpr amrex::Real force_restore_soil_ice_c_i = amrex::Real(2106.0);
constexpr amrex::Real force_restore_soil_ice_rho_i = amrex::Real(900.0);
constexpr amrex::Real force_restore_soil_ice_lambda_i = amrex::Real(2.22);

/**
 * @brief Parameters of one soil ice step (from erf.radiation.seb_*).
 */
struct ForceRestoreSoilIceParams
{
    amrex::Real d_s    = amrex::Real(0.1);    ///< Surface layer depth d_s [m] (seb_moisture_layer_depth_m)
    amrex::Real d_2    = amrex::Real(1.0);    ///< Column depth d_2 [m] (seb_deep_layer_depth_m), > d_s
    amrex::Real w_sat  = amrex::Real(1.0);    ///< Porosity [m^3/m^3] (the soil type's), > w_min
    amrex::Real c_s    = amrex::Real(2.0e4);  ///< Surface heat capacity C_s = 1 / C_G [J/m^2/K] (seb_surface_heat_capacity)
    amrex::Real c_ice  = amrex::Real(1.7e5);  ///< 1 / C_I [J/m^2/K] (force_restore_soil_ice_inertia)
    amrex::Real c_soil = amrex::Real(2.0e6);  ///< Heat capacity of the soil solids [J/m^3/K] (Noah-MP's CSOIL)
    amrex::Real lai    = amrex::Real(0.0);    ///< Leaf area index of a vegetated column [-] (seb_leaf_area_index)
    amrex::Real w_crn  = amrex::Real(10.0);   ///< Critical snow water equivalent of p_ng [kg/m^2] (seb_snow_critical_swe_kg_m2)
};

/**
 * @brief What one soil ice step moved in one column [kg/m^2], each >= 0.
 */
struct ForceRestoreSoilIceFluxes
{
    amrex::Real sfc_freeze  = amrex::Real(0.0);  ///< Surface layer water frozen
    amrex::Real sfc_melt    = amrex::Real(0.0);  ///< Surface layer ice melted
    amrex::Real deep_freeze = amrex::Real(0.0);  ///< Deep layer water frozen
    amrex::Real deep_melt   = amrex::Real(0.0);  ///< Deep layer ice melted
};

/**
 * @brief 1 / C_I [J/m^2/K], the inverse of the ice thermal coefficient of B00 Eq. (B3) with
 *        the constants of B00 Table 1, for a restore period @p tau [s].
 */
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
amrex::Real force_restore_soil_ice_inertia (amrex::Real tau) noexcept
{
    return seb_force_restore_heat_capacity(
        amrex::Real(force_restore_soil_ice_lambda_i),
        amrex::Real(force_restore_soil_ice_c_i) * amrex::Real(force_restore_soil_ice_rho_i), tau);
}

/**
 * @brief Canopy factor K_s of B00 Eq. (11), in [0, 1]: 1 on bare ground.
 *
 * @param[in] veg vegetation fraction [-]
 * @param[in] lai leaf area index [-]
 */
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
amrex::Real force_restore_soil_ice_canopy_factor (amrex::Real veg, amrex::Real lai) noexcept
{
    if (!amrex::Math::isfinite(veg) || !amrex::Math::isfinite(lai)) { return amrex::Real(0.0); }
    const amrex::Real a = amrex::Real(1.0) - veg / amrex::Real(force_restore_soil_ice_k2);
    const amrex::Real b = amrex::Real(1.0) - lai / amrex::Real(force_restore_soil_ice_k3);
    return amrex::max(amrex::Real(0.0), amrex::min(amrex::Real(1.0), a)) *
           amrex::max(amrex::Real(0.0), amrex::min(amrex::Real(1.0), b));
}

/**
 * @brief Water available to freeze, eps_jf of B00 Eq. (12a), in [0, 1].
 *
 * @param[in] w     liquid water content of the layer [m^3/m^3]
 * @param[in] w_sat porosity [m^3/m^3]
 */
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
amrex::Real force_restore_soil_ice_eps_freeze (amrex::Real w, amrex::Real w_sat) noexcept
{
    if (!amrex::Math::isfinite(w) || !(w_sat > amrex::Real(0.0))) { return amrex::Real(0.0); }
    return amrex::max(amrex::Real(0.0), amrex::min(amrex::Real(1.0),
                      (w - amrex::Real(force_restore_soil_ice_w_min)) / w_sat));
}

/**
 * @brief Ice available to melt, eps_jm of B00 Eq. (12b), in [0, 1].
 *
 * @param[in] w_f   ice content of the layer [m^3/m^3]
 * @param[in] w_sat porosity [m^3/m^3]
 */
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
amrex::Real force_restore_soil_ice_eps_melt (amrex::Real w_f, amrex::Real w_sat) noexcept
{
    const amrex::Real room = w_sat - amrex::Real(force_restore_soil_ice_w_min);
    if (!amrex::Math::isfinite(w_f) || !(room > amrex::Real(0.0))) { return amrex::Real(0.0); }
    return amrex::max(amrex::Real(0.0), amrex::min(amrex::Real(1.0), w_f / room));
}

/**
 * @brief Effective depth of the deep soil ice z_f [m], B00 Eq. (15), in [0, d_2].
 *
 * @param[in] w_pf   deep ice content [m^3/m^3]
 * @param[in] q_deep column liquid water content [m^3/m^3]
 * @param[in] d_2    column depth [m]
 */
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
amrex::Real force_restore_soil_ice_depth (amrex::Real w_pf, amrex::Real q_deep,
                                          amrex::Real d_2) noexcept
{
    if (!(w_pf > amrex::Real(0.0))) { return amrex::Real(0.0); }
    const amrex::Real total = w_pf + amrex::max(q_deep, amrex::Real(0.0));
    // total > 0 here; the guard keeps a speculated division off 0 / 0.
    return d_2 * w_pf / ((total > amrex::Real(0.0)) ? total : amrex::Real(1.0));
}

/**
 * @brief Largest depth the deep ice reaches z_fmax [m], B00 Eq. (14) with 1 / C_G = C_s:
 *        4 C_s / c_g, with c_g the heat capacity of the soil at the liquid content q_deep.
 */
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
amrex::Real force_restore_soil_ice_max_depth (amrex::Real q_deep,
                                              const ForceRestoreSoilIceParams& prm) noexcept
{
    const amrex::Real theta = amrex::max(amrex::Real(0.0), amrex::min(q_deep, prm.w_sat));
    const amrex::Real c_g = seb_soil_heat_capacity(theta, prm.w_sat, prm.c_soil);
    if (!(c_g > amrex::Real(0.0))) { return amrex::Real(0.0); }
    return amrex::Real(4.0) * prm.c_s / c_g;
}

/**
 * @brief Phase change of one layer over one step: B00 Eqs. (9) or (10) with (8), and the
 *        latent heat of Eqs. (1) or (2).
 *
 * Below T_f water freezes (where @p may_freeze), above it ice melts, at T_f nothing moves.
 * The mass moved is what the ice content actually changed by, so that in single precision
 * the liquid water and the temperature are not handed a change the ice did not take.
 *
 * @param[in,out] t         temperature of the layer [K]
 * @param[in,out] w_liq     liquid water content [m^3/m^3], a mean over @p d_liq
 * @param[in,out] w_ice     ice content [m^3/m^3], a mean over @p d_ice
 * @param[in]     d_liq     depth w_liq is a mean over [m]: d_s, or d_2 for the deep layer
 * @param[in]     d_ice     depth of the layer that freezes [m]: d_s, or d_2 - d_s
 * @param[in]     k_s       canopy factor of B00 Eq. (11); 1 for the deep layer
 * @param[in]     c_layer   heat capacity of the layer [J/m^2/K]: C_T of the surface for the
 *                          surface layer (B00 Eq. 1), C_s for the deep layer (B00 Eq. 2)
 * @param[in]     snow_free 1 - p_ng of B00 Eq. (8)
 * @param[in]     may_freeze delta_pf of B00 Eq. (13); true for the surface layer
 * @param[in]     dt        the step [s]
 * @param[in]     prm       parameters
 * @return the mass frozen (> 0) or melted (< 0) [kg/m^2]
 */
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
amrex::Real force_restore_soil_ice_layer (amrex::Real& t, amrex::Real& w_liq, amrex::Real& w_ice,
                                          amrex::Real d_liq, amrex::Real d_ice, amrex::Real k_s,
                                          amrex::Real c_layer,
                                          amrex::Real snow_free, bool may_freeze, amrex::Real dt,
                                          const ForceRestoreSoilIceParams& prm) noexcept
{
    const amrex::Real t_f = amrex::Real(force_restore_soil_ice_t_freeze);
    const amrex::Real w_min = amrex::Real(force_restore_soil_ice_w_min);
    const amrex::Real tau_i = amrex::Real(force_restore_soil_ice_tau);
    if (!amrex::Math::isfinite(t) || !amrex::Math::isfinite(w_liq) ||
        !amrex::Math::isfinite(w_ice) || !(dt > amrex::Real(0.0)) ||
        !(snow_free > amrex::Real(0.0)) || !amrex::Math::isfinite(c_layer) ||
        !(c_layer > amrex::Real(0.0)) ||
        !(prm.w_sat > w_min) || !(d_liq > amrex::Real(0.0)) || !(d_ice > amrex::Real(0.0))) {
        return amrex::Real(0.0);
    }
    snow_free = amrex::min(snow_free, amrex::Real(1.0));
    // The fraction of the water there is that one step may move, at the rate
    // (1 - p_ng) / tau_i: (1 - p_ng) dt / tau_i for a short step.
    const amrex::Real mass_fraction = -std::expm1(-snow_free * dt / tau_i);

    if (t < t_f && may_freeze) {
        const amrex::Real eps = force_restore_soil_ice_eps_freeze(w_liq, prm.w_sat);
        const amrex::Real rate = snow_free * k_s * eps * prm.c_ice / (tau_i * c_layer);
        // First argument of the min of B00 Eqs. (9a), (10a), integrated exactly.
        const amrex::Real by_heat = c_layer * (t_f - t) * (-std::expm1(-rate * dt)) / lat_ice;
        // Second argument: the liquid water above w_min, in the layer that freezes.
        const amrex::Real by_water = mass_fraction * rhor * d_ice *
                                     amrex::max(amrex::Real(0.0), w_liq - w_min);
        // The ice fills the pores up to the porosity less w_min (B00 Eqs. 6-7).
        const amrex::Real by_room = rhor * d_ice *
                                    amrex::max(amrex::Real(0.0), prm.w_sat - w_min - w_ice);
        const amrex::Real asked = amrex::max(amrex::Real(0.0),
                                             amrex::min(by_heat, amrex::min(by_water, by_room)));
        const amrex::Real w_new = w_ice + asked / (rhor * d_ice);
        const amrex::Real moved = (w_new - w_ice) * rhor * d_ice;
        w_ice = w_new;
        w_liq -= moved / (rhor * d_liq);
        // The exact relaxation ends at or below T_f; the bound guards the round-off.
        t = amrex::min(t_f, t + lat_ice * moved / c_layer);
        return moved;
    }
    if (t > t_f && w_ice > amrex::Real(0.0)) {
        const amrex::Real eps = force_restore_soil_ice_eps_melt(w_ice, prm.w_sat);
        const amrex::Real rate = snow_free * k_s * eps * prm.c_ice / (tau_i * c_layer);
        // First argument of the min of B00 Eqs. (9b), (10b), integrated exactly.
        const amrex::Real by_heat = c_layer * (t - t_f) * (-std::expm1(-rate * dt)) / lat_ice;
        // Second argument: the ice there is.
        const amrex::Real by_ice = mass_fraction * rhor * d_ice * w_ice;
        const amrex::Real asked = amrex::max(amrex::Real(0.0), amrex::min(by_heat, by_ice));
        const amrex::Real w_new = amrex::max(amrex::Real(0.0), w_ice - asked / (rhor * d_ice));
        const amrex::Real moved = (w_ice - w_new) * rhor * d_ice;
        w_ice = w_new;
        w_liq += moved / (rhor * d_liq);
        t = amrex::max(t_f, t - lat_ice * moved / c_layer);
        return -moved;
    }
    return amrex::Real(0.0);
}

/**
 * @brief One step of the soil ice of one column, after the balance and the snow layer have
 *        updated T_s and before the hydrology.
 *
 * @param[in,out] t_s    surface temperature [K]
 * @param[in,out] t_deep deep temperature T_2 [K]
 * @param[in,out] q_s    surface layer liquid water content [m^3/m^3]
 * @param[in,out] q_deep column liquid water content [m^3/m^3]
 * @param[in,out] w_sf   surface layer ice content [m^3/m^3]
 * @param[in,out] w_pf   deep layer ice content [m^3/m^3]
 * @param[in]     w_n    snow water equivalent [kg/m^2] at the start of the step; 0 without
 *                       the snow layer
 * @param[in]     veg    vegetation fraction of the column [-]; 0 on bare ground
 * @param[in]     c_t    heat capacity of the surface C_T [J/m^2/K] the balance used in this
 *                       step (B00 Eq. 1): prm.c_s, or with the snow in it that of
 *                       force_restore_snow_surface_heat_capacity()
 * @param[in]     dt     the step [s]
 * @param[in]     prm    parameters
 * @return the water frozen and the ice melted in each layer
 */
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
ForceRestoreSoilIceFluxes
force_restore_soil_ice_step (amrex::Real& t_s, amrex::Real& t_deep, amrex::Real& q_s,
                             amrex::Real& q_deep, amrex::Real& w_sf, amrex::Real& w_pf,
                             amrex::Real w_n, amrex::Real veg, amrex::Real c_t, amrex::Real dt,
                             const ForceRestoreSoilIceParams& prm) noexcept
{
    ForceRestoreSoilIceFluxes out;
    // The snow-free fraction of B00 Eq. (8): p_ng of Douville et al. (1995) Eq. (7).
    amrex::Real p_ng = amrex::Real(0.0);
    if (w_n > amrex::Real(0.0) && amrex::Math::isfinite(w_n)) { p_ng = w_n / (w_n + prm.w_crn); }
    const amrex::Real snow_free = amrex::Real(1.0) - p_ng;

    // Surface layer: B00 Eqs. (9a-b), with the canopy factor of Eq. (11).
    const amrex::Real k_s = force_restore_soil_ice_canopy_factor(
        veg, (veg > amrex::Real(0.0)) ? prm.lai : amrex::Real(0.0));
    const amrex::Real m_s = force_restore_soil_ice_layer(t_s, q_s, w_sf, prm.d_s, prm.d_s, k_s,
                                                         c_t, snow_free, true, dt, prm);
    if (m_s > amrex::Real(0.0)) { out.sfc_freeze = m_s; } else { out.sfc_melt = -m_s; }

    // Deep layer: B00 Eqs. (10a-b), freezing while the ice is shallower than z_fmax (Eq. 13).
    const bool may_freeze = force_restore_soil_ice_depth(w_pf, q_deep, prm.d_2) <
                            force_restore_soil_ice_max_depth(q_deep, prm);
    const amrex::Real m_p = force_restore_soil_ice_layer(t_deep, q_deep, w_pf, prm.d_2,
                                                         prm.d_2 - prm.d_s, amrex::Real(1.0),
                                                         prm.c_s, snow_free, may_freeze, dt, prm);
    if (m_p > amrex::Real(0.0)) { out.deep_freeze = m_p; } else { out.deep_melt = -m_p; }
    return out;
}

/**
 * @brief Porosity left to liquid water by the ice, B00 Eq. (16): w_sat - w_f, at least
 *        w_min and at most w_sat.
 */
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
amrex::Real force_restore_soil_ice_porosity (amrex::Real w_sat, amrex::Real w_f) noexcept
{
    if (!(w_f > amrex::Real(0.0))) { return w_sat; }
    return amrex::max(amrex::min(w_sat, amrex::Real(force_restore_soil_ice_w_min)), w_sat - w_f);
}

#endif // ERF_FORCE_RESTORE_SOIL_ICE_H_
