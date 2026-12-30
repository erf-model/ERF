#ifndef ERF_SURFACE_MOISTURE_H_
#define ERF_SURFACE_MOISTURE_H_

#include <AMReX_Math.H>
#include <AMReX_Algorithm.H>

#include <ERF_MOSTUtils.H>

#include <cmath>

/**
 * Pieces of the surface layer's land surface mixing ratio when the two-stream balance
 * supplies the surface's moisture (erf.radiation.seb_surface_layer_uses_moisture): the
 * surface evaporates at beta times the potential rate, and its mixing ratio is
 * beta * q_sat + (1 - beta) * q_air. Without a soil type, beta is the soil-water factor.
 * With one, the surface mixing ratio comes from two source fluxes instead
 * (two_source_surface_mixing_ratio): bare soil evaporates from its pore air (RH q_sat)
 * through its resistance, and with a vegetation type a canopy transpires from q_sat
 * through its own, each in series with the aerodynamic resistance.
 */
namespace erf_surface_moisture {

/**
 * Components of the per-column field the balance hands the surface layer
 * (ForceRestoreLand::seb_surface_moisture): the soil-water factor beta in [0, 1]; with a
 * soil type, the bare-soil resistance [s/m] and the relative humidity of the bare soil's
 * pore air; with a vegetation type as well, the vegetated fraction and the canopy
 * resistance without its vapor-deficit factor [s/m], and the canopy's vapor-deficit
 * parameter HS [1/(kg/kg)], which canopy_resistance applies with the air's mixing ratio;
 * and the roughness length of the vegetation [m] (Noah-MP's Z0MVT of the land-use category),
 * which the snow's masking by the canopy takes (erf.radiation.seb_snow_canopy_masking,
 * ERF_ForceRestoreSnow.H). With erf.radiation.seb_stomatal_resistance = ball_berry the canopy
 * resistance needs the air's humidity inside its iteration, so the surface layer forms it
 * whole (ERF_BallBerry.H) from the components LeafCapacity to LeafMinTemperature: the
 * leaf's carboxylation rate at 25 C with its nitrogen and soil-water factors [umol/m^2/s],
 * the slope MP, the absorbed light [W/m^2], the leaf area index and TMIN [K]; it writes
 * the result into CanopyResistanceWithoutVPD, with an HS of 0. The five are 0 with the
 * Jarvis form. With erf.radiation.seb_soil_under_canopy the vegetated fraction has soil
 * under its leaves: UnderCanopyResistance is the aerodynamic resistance between that soil
 * and the canopy air times u* [1] (ERF_CanopyAir.H), and 0 without. With
 * erf.radiation.seb_canopy_interception the leaves hold water
 * (ERF_ForceRestoreCanopyWater.H): WetLeafFraction is the fraction of them under a film of
 * water, in [0, 1], no_wet_leaves (-1) in a column whose leaves can hold none (no canopy,
 * no leaf area, water, a building footprint), and 0 without the reservoir;
 * WetLeafWaterRate is that water over the step [kg/m^2/s], the most the wet leaves can
 * give, or no_wet_leaf_limit (-1) where no step is known or there is no reservoir. Absent pieces are a
 * fraction of 0, a roughness length of 0, resistances of no_flux_resistance (1e6 s/m), a
 * relative humidity of 1 and an HS of 0. With erf.radiation.seb_soil_type_from_file and
 * seb_vegetation_type_from_file the parameters differ from column to column.
 */
enum Component : int {
    SoilFactor = 0,
    VegetationFraction,
    CanopyResistanceWithoutVPD,
    SoilResistance,
    GroundRelativeHumidity,
    VaporDeficitParameter,
    VegetationRoughness,
    LeafCapacity,
    LeafSlope,
    LeafLight,
    LeafAreaIndex,
    LeafMinTemperature,
    UnderCanopyResistance,
    WetLeafFraction,
    WetLeafWaterRate,
    NumComponents
};

/**
 * What the surface layer hands back about the water on the leaves
 * (erf.radiation.seb_canopy_interception), per column: E_r, the vapor flux of that water,
 * is LeavesShare times the vapor flux of the step plus LeavesRemainder
 * (WetLeafFluxes::wet_share and wet_remainder).
 */
enum LeavesFlux : int {
    LeavesShare = 0,  ///< the leaves' share of the vapor flux [-]
    LeavesRemainder,  ///< the part of E_r the share does not carry [kg/m^2/s]
    NumLeavesFlux
};

/**
 * WetLeafFraction of a column whose leaves can hold no water: the dry-leaf form applies.
 * Use it by value (a comparison, a ternary); never hand it to amrex::min or amrex::max in
 * device code, which take references.
 */
inline constexpr amrex::Real no_wet_leaves = amrex::Real(-1.0);

/**
 * WetLeafWaterRate where the evaporation of the water on the leaves has no limit (no
 * step is known yet, or the column holds no reservoir). Used by value, as no_wet_leaves.
 */
inline constexpr amrex::Real no_wet_leaf_limit = amrex::Real(-1.0);

/**
 * Surface mixing ratio of a surface with moisture availability beta: the saturation
 * mixing ratio at the surface temperature where beta = 1, the air's own where beta = 0
 * (no moisture flux), linear in between. A surface-layer moisture flux proportional to
 * (q_surface - q_air) is then beta times the potential one.
 *
 * @param[in] beta  moisture availability, clamped to [0, 1]
 * @param[in] q_sat saturation mixing ratio at the surface temperature and pressure [kg/kg]
 * @param[in] q_air mixing ratio of the air at the surface layer's reference height [kg/kg]
 */
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
amrex::Real
surface_mixing_ratio (const amrex::Real beta,
                      const amrex::Real q_sat,
                      const amrex::Real q_air)
{
    const amrex::Real b = amrex::max(amrex::Real(0.0), amrex::min(amrex::Real(1.0), beta));
    return b * q_sat + (amrex::Real(1.0) - b) * q_air;
}

/**
 * The vapor-deficit factor of the Jarvis canopy resistance,
 * 1 / (1 + HS * max(0, q_sat - q_air)), floored at 0.01 as in Noah-MP
 * (ResistanceCanopyStomataJarvisMod).
 */
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
amrex::Real
vapor_deficit_factor (const amrex::Real hs,
                       const amrex::Real q_sat,
                       const amrex::Real q_air)
{
    const amrex::Real deficit = amrex::max(amrex::Real(0.0), q_sat - q_air);
    return amrex::max(amrex::Real(0.01), amrex::Real(1.0) / (amrex::Real(1.0) + hs * deficit));
}

/**
 * The largest resistance [s/m]: a canopy or soil at this resistance does not transpire or
 * evaporate. Noah-MP has no such cap; it keeps the resistances finite.
 */
inline constexpr amrex::Real no_flux_resistance = amrex::Real(1.0e6);

/**
 * The canopy resistance the surface layer uses [s/m]: the balance's resistance without the
 * vapor-deficit factor (TwoStream's seb_canopy_resistance_without_vpd) divided by that
 * factor, capped at no_flux_resistance after the divide (the factor alone can raise it
 * 100-fold).
 *
 * @param[in] r_c_without_vpd canopy resistance without the vapor-deficit factor [s/m]
 * @param[in] hs              the canopy's vapor-deficit parameter [1/(kg/kg)]
 * @param[in] q_sat           saturation mixing ratio at the surface temperature [kg/kg]
 * @param[in] q_air           mixing ratio of the air at the reference height [kg/kg]
 */
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
amrex::Real
canopy_resistance (const amrex::Real r_c_without_vpd,
                   const amrex::Real hs,
                   const amrex::Real q_sat,
                   const amrex::Real q_air)
{
    // A local copy: amrex::min takes references, which CUDA cannot bind to
    // a namespace constexpr in device code
    const amrex::Real r_max = no_flux_resistance;
    return amrex::min(r_max, r_c_without_vpd / vapor_deficit_factor(hs, q_sat, q_air));
}

/**
 * Aerodynamic resistance to the moisture flux between the surface and the reference
 * height [s/m]: max(ln(z_ref / z0) - psi_h, 1) / (kappa u*).
 *
 * This is the limited CmPsih of the surface layer's surface_temp kernel
 * (ERF_MOSTStress.H), which uses z0 for heat and moisture too. Its q* is
 * kappa (q_air - q_surf) / CmPsih, so the flux is u* q* = (q_air - q_surf) / r_a.
 * u* is floored at 1e-3 m/s.
 */
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
amrex::Real
aerodynamic_resistance (const amrex::Real z_ref,
                        const amrex::Real z0,
                        const amrex::Real psi_h,
                        const amrex::Real kappa,
                        const amrex::Real u_star)
{
    const amrex::Real cm_psi_h = amrex::max(std::log(z_ref / z0) - psi_h, amrex::Real(1.0));
    return cm_psi_h / (kappa * amrex::max(u_star, amrex::Real(1.0e-3)));
}

/**
 * The friction velocity [m/s] of surface_layer_aerodynamic_resistance: the last u*, or
 * before the first flux (u* is @p unset or non-finite) its neutral first guess, floored at
 * 1e-3 m/s as there.
 */
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
amrex::Real
surface_layer_friction_velocity (const amrex::Real z_ref,
                                 const amrex::Real z0,
                                 const amrex::Real u_star,
                                 const amrex::Real wind,
                                 const amrex::Real wind_min,
                                 const amrex::Real kappa,
                                 const amrex::Real unset)
{
    const bool known = (u_star != unset) && amrex::Math::isfinite(u_star);
    const amrex::Real ustar = known ? u_star
        : kappa * amrex::max(wind, wind_min) / amrex::max(std::log(z_ref / z0), amrex::Real(1.0));
    return amrex::max(ustar, amrex::Real(1.0e-3));
}

/**
 * The aerodynamic resistance [s/m] the surface layer's moisture flux sees over a land
 * column whose skin temperature the two-stream balance gives it.
 *
 * Skin coupling needs a prescribed surface temperature, so that flux comes from the surface_temp
 * kernel. Its stability function is Jimenez's psi_h2 at z_ref / L (calc_psi_h2), not
 * Businger-Dyer's psi_h, and it is limited as in aerodynamic_resistance.
 *
 * The resistance uses the last u* and Obukhov length L. Before the first flux, u* is
 * @p unset or non-finite, and a neutral first guess is used:
 * u* = kappa max(U, U_min) / max(ln(z_ref / z0), 1), with psi_h2 = 0.
 * An unset, non-finite or zero L also gives psi_h2 = 0.
 */
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
amrex::Real
surface_layer_aerodynamic_resistance (const similarity_funs& sfuns,
                                      const amrex::Real z_ref,
                                      const amrex::Real z0,
                                      const amrex::Real u_star,
                                      const amrex::Real olen,
                                      const amrex::Real wind,
                                      const amrex::Real wind_min,
                                      const amrex::Real kappa,
                                      const amrex::Real unset)
{
    const amrex::Real ustar = surface_layer_friction_velocity(z_ref, z0, u_star, wind,
                                                              wind_min, kappa, unset);
    amrex::Real psi_h = amrex::Real(0.0);
    if (u_star != unset && amrex::Math::isfinite(u_star) &&
        olen != unset && amrex::Math::isfinite(olen) && olen != amrex::Real(0.0)) {
        psi_h = sfuns.calc_psi_h2(z_ref / olen);
    }
    return aerodynamic_resistance(z_ref, z0, psi_h, kappa, ustar);
}

/**
 * Surface mixing ratio [kg/kg] of a surface whose vegetated fraction f_veg transpires
 * through a canopy resistance r_c from q_sat, and whose bare fraction evaporates through
 * a soil resistance r_soil from its pore air, rh_ground * q_sat (Noah-MP's bare ground),
 * each in series with the aerodynamic resistance r_a:
 *
 *   q_surf = q_air + r_a [ f_veg (q_sat - q_air) / (r_a + r_c)
 *                          + (1 - f_veg) (rh_ground q_sat - q_air) / (r_a + r_soil) ],
 *
 * so that the surface layer's flux (q_surf - q_air) / r_a is the sum of the two. With
 * rh_ground = 1 it is beta q_sat + (1 - beta) q_air with
 * beta = f_veg r_a/(r_a + r_c) + (1 - f_veg) r_a/(r_a + r_soil). Over dry soil q_surf can
 * fall below q_air: the soil then takes up water vapor, as in Noah-MP.
 */
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
amrex::Real
two_source_surface_mixing_ratio (const amrex::Real r_a,
                                 const amrex::Real r_c,
                                 const amrex::Real r_soil,
                                 const amrex::Real f_veg,
                                 const amrex::Real q_sat,
                                 const amrex::Real rh_ground,
                                 const amrex::Real q_air)
{
    const amrex::Real f = amrex::max(amrex::Real(0.0), amrex::min(amrex::Real(1.0), f_veg));
    const amrex::Real rh = amrex::max(amrex::Real(0.0), amrex::min(amrex::Real(1.0), rh_ground));
    return q_air + r_a * (f * (q_sat - q_air) / (r_a + r_c) +
                          (amrex::Real(1.0) - f) * (rh * q_sat - q_air) / (r_a + r_soil));
}

/**
 * The soil's share g / (g + c) of a flux made of the soil's part g and the canopy's part c.
 * The force-restore surface water takes C1 on this part of
 * the latent heat only (Noilhan and Planton 1989, Eq. 11). s E = g / (g + c) E is the
 * bare-soil flux, bounded as the total E (proportional to g + c) goes to zero; where the two
 * parts cancel (the soil takes up the vapor the canopy gives off) the ratio itself is
 * regularized continuously,
 *
 *   s = g (g + c) / ((g + c)^2 + eps^2),  eps = 1e-3 (|g| + |c|),
 *
 * which differs from g / (g + c) by a relative 1e-6 where |g + c| >= |g| + |c| / 1000 and is 0
 * where g + c = 0, and where neither part carries a flux. s is negative when the soil takes up
 * vapor while the canopy transpires, and above 1 when it takes up more than the net dew.
 */
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
amrex::Real
ground_share_of_fluxes (const amrex::Real g, const amrex::Real c)
{
    const amrex::Real sum = g + c;
    const amrex::Real eps = amrex::Real(1.0e-3) * (std::abs(g) + std::abs(c));
    const amrex::Real den = sum * sum + eps * eps;
    if (!amrex::Math::isfinite(den) || !(den > amrex::Real(0.0))) { return amrex::Real(0.0); }
    const amrex::Real s = g * sum / den;
    return amrex::Math::isfinite(s) ? s : amrex::Real(0.0);
}

/**
 * The bare-soil share of the two-source flux of two_source_surface_mixing_ratio
 * (ground_share_of_fluxes), with
 *
 *   g = (1 - f_veg) (rh_ground q_sat - q_air) / (r_a + r_soil),
 *   c = f_veg (q_sat - q_air) / (r_a + r_c),
 *
 * 1 without a canopy (f_veg = 0).
 */
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
amrex::Real
two_source_ground_share (const amrex::Real r_a,
                         const amrex::Real r_c,
                         const amrex::Real r_soil,
                         const amrex::Real f_veg,
                         const amrex::Real q_sat,
                         const amrex::Real rh_ground,
                         const amrex::Real q_air)
{
    const amrex::Real f = amrex::max(amrex::Real(0.0), amrex::min(amrex::Real(1.0), f_veg));
    if (!(f > amrex::Real(0.0))) { return amrex::Real(1.0); }
    const amrex::Real rh = amrex::max(amrex::Real(0.0), amrex::min(amrex::Real(1.0), rh_ground));
    const amrex::Real g = (amrex::Real(1.0) - f) * (rh * q_sat - q_air) / (r_a + r_soil);
    const amrex::Real c = f * (q_sat - q_air) / (r_a + r_c);
    return ground_share_of_fluxes(g, c);
}

/**
 * The three vapor fluxes of a column whose leaves hold water, each divided by the air's
 * density [kg/kg m/s], positive upward. Their sum times r_a plus q_air is the surface
 * mixing ratio the surface layer takes.
 */
struct WetLeafFluxes
{
    amrex::Real ground; ///< bare soil, as in two_source_surface_mixing_ratio
    amrex::Real dry;    ///< transpiration of the dry part of the leaves
    amrex::Real wet;    ///< evaporation of the water on the leaves, or the dew onto them

    /** The surface mixing ratio [kg/kg] whose flux through @p r_a is the sum of the three. */
    [[nodiscard]] AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
    amrex::Real surface_mixing_ratio (const amrex::Real r_a, const amrex::Real q_air) const
    {
        return q_air + r_a * (ground + dry + wet);
    }

    /** The bare soil's share of the sum (ground_share_of_fluxes). */
    [[nodiscard]] AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
    amrex::Real ground_share () const { return ground_share_of_fluxes(ground, dry + wet); }

    /**
     * The share of the sum that leaves or enters the water on the leaves
     * (ground_share_of_fluxes). Where the leaves' flux and the rest nearly cancel (dry soil
     * that takes up vapor beside evaporating wet leaves) the regularized share falls to 0
     * with the sum, and wet_remainder() carries what it leaves out.
     */
    [[nodiscard]] AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
    amrex::Real wet_share () const { return ground_share_of_fluxes(wet, ground + dry); }

    /**
     * The part of the leaves' flux that wet_share() times the sum does not give
     * [kg/kg m/s]: with s the share and S the sum, wet = s S + wet_remainder() to rounding,
     * for every pair of fluxes. With the regularization of ground_share_of_fluxes,
     * s S = wet S^2 / (S^2 + eps^2), so the remainder is wet eps^2 / (S^2 + eps^2): a
     * relative 1e-6 of wet away from the cancellation and all of wet where S = 0.
     */
    [[nodiscard]] AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
    amrex::Real wet_remainder () const
    {
        const amrex::Real rest = ground + dry;
        const amrex::Real sum = wet + rest;
        const amrex::Real eps = amrex::Real(1.0e-3) * (std::abs(wet) + std::abs(rest));
        const amrex::Real den = sum * sum + eps * eps;
        if (!amrex::Math::isfinite(den) || !(den > amrex::Real(0.0))) { return amrex::Real(0.0); }
        const amrex::Real r = wet * (eps * eps / den);
        return amrex::Math::isfinite(r) ? r : amrex::Real(0.0);
    }
};

/**
 * The fluxes of two_source_surface_mixing_ratio for leaves of which the fraction
 * @p wet is under a film of water (Noilhan and Planton 1989, Eqs. 29-31;
 * erf.radiation.seb_canopy_interception). With an upward flux (q_sat > q_air) the wet
 * part evaporates at the potential rate and the rest transpires through r_c:
 *
 *   dry = f_veg (1 - wet) (q_sat - q_air) / (r_a + r_c),
 *   wet = f_veg wet (q_sat - q_air) / r_a,
 *
 * which is the paper's Halstead coefficient h_v = (1 - wet) r_a / (r_a + r_c) + wet. With a
 * downward flux (q_sat <= q_air) the leaves take dew at the potential rate, h_v = 1, and
 * do not transpire:
 *
 *   dry = 0,  wet = f_veg (q_sat - q_air) / r_a.
 *
 * The bare soil is unchanged. With wet = 0 and an upward flux these are the fluxes of
 * two_source_surface_mixing_ratio.
 *
 * The wet fraction is that of the water at the start of the step, and Eq. 32 gives a
 * wet fraction of 0.01 for a reservoir at 1e-3 of its capacity. So that the leaves are
 * not asked for more than they hold, the upward wet flux is held to @p wet_limit, the
 * water on the leaves over the step and the air's density: the rest of the potential
 * rate is not evaporated, by the leaves or by the soil.
 *
 * @param[in] wet       fraction of the leaves under water, held in [0, 1]
 * @param[in] wet_limit the largest upward wet flux [kg/kg m/s]; negative: no limit
 */
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
WetLeafFluxes
two_source_fluxes_with_wet_leaves (const amrex::Real r_a,
                                   const amrex::Real r_c,
                                   const amrex::Real r_soil,
                                   const amrex::Real f_veg,
                                   const amrex::Real q_sat,
                                   const amrex::Real rh_ground,
                                   const amrex::Real q_air,
                                   const amrex::Real wet,
                                   const amrex::Real wet_limit = no_wet_leaf_limit)
{
    const amrex::Real f = amrex::max(amrex::Real(0.0), amrex::min(amrex::Real(1.0), f_veg));
    const amrex::Real rh = amrex::max(amrex::Real(0.0), amrex::min(amrex::Real(1.0), rh_ground));
    const amrex::Real d = amrex::max(amrex::Real(0.0), amrex::min(amrex::Real(1.0), wet));
    const amrex::Real deficit = q_sat - q_air;
    WetLeafFluxes out{};
    out.ground = (amrex::Real(1.0) - f) * (rh * q_sat - q_air) / (r_a + r_soil);
    if (deficit > amrex::Real(0.0)) {
        out.dry = f * (amrex::Real(1.0) - d) * deficit / (r_a + r_c);
        out.wet = f * d * deficit / r_a;
        if (wet_limit >= amrex::Real(0.0) && out.wet > wet_limit) { out.wet = wet_limit; }
    } else {
        out.dry = amrex::Real(0.0);
        out.wet = f * deficit / r_a;
    }
    return out;
}

} // namespace erf_surface_moisture

#endif
