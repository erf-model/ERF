#ifndef ERF_SEB_SURFACE_ALBEDO_H_
#define ERF_SEB_SURFACE_ALBEDO_H_

#include <AMReX_Algorithm.H>
#include <AMReX_GpuQualifiers.H>
#include <AMReX_INT.H>
#include <AMReX_iMultiFab.H>
#include <AMReX_MultiFab.H>
#include <AMReX_REAL.H>

/**
 * @file ERF_SEBSurfaceAlbedo.H
 * @brief The snow-free albedo of the force-restore ground as a function of the water of
 * the surface soil (erf.radiation.seb_albedo_saturated) and, for the direct beam, of the
 * sun's height (erf.radiation.seb_albedo_sun_angle).
 *
 * Soil water: Noah-MP's soil albedo (He et al. 2023, NCAR/TN-575+STR, Eqs. 3.6.53-3.6.54;
 * GroundAlbedoMod.F90),
 *
 *   alpha = min(alpha_sat + max(0.11 - 0.40 theta, 0), alpha_dry),
 *
 * with theta the total (liquid and frozen) water of the surface layer [m^3/m^3]. Noah-MP
 * takes it in each of its two bands; the ground here holds one broadband albedo.
 *
 * Sun: Yang et al. (2008), J. Appl. Meteor. Climatol. 47, 2963-2982,
 * doi:10.1175/2008JAMC1843.1, Eq. 14, a fit to nine snow-free ARM and SURFRAD stations,
 *
 *   alpha_dir / alpha_dif = (1 + 1.14) / (1 + 1.48 mu),   mu = cosine of the zenith angle.
 *
 * The diffuse albedo does not depend on the sun.
 */

/** @brief The largest ratio of the direct to the diffuse albedo, that of a sun on the horizon. */
constexpr amrex::Real seb_sun_angle_ratio_max = amrex::Real(2.14);

/**
 * @brief The albedo of a soil whose surface layer holds the water @p theta [m^3/m^3], from
 * its albedo when dry, @p alb_dry, and when saturated, @p alb_sat.
 */
[[nodiscard]] AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
amrex::Real seb_soil_albedo (amrex::Real alb_dry, amrex::Real alb_sat, amrex::Real theta) noexcept
{
    const amrex::Real wet = amrex::max(amrex::Real(0.11) - amrex::Real(0.40) * theta, amrex::Real(0.0));
    return amrex::min(alb_sat + wet, alb_dry);
}

/**
 * @brief The snow-free albedo for the direct beam of a sun at zenith cosine @p mu over a
 * surface of diffuse albedo @p alb_dif. At most 1, which only a diffuse albedo above
 * 1/2.14 = 0.467 reaches. With the sun at or below the horizon there is no beam, and the
 * diffuse albedo is returned.
 */
[[nodiscard]] AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
amrex::Real seb_direct_albedo (amrex::Real alb_dif, amrex::Real mu) noexcept
{
    if (!(mu > amrex::Real(0.0))) { return alb_dif; }
    const amrex::Real ratio = seb_sun_angle_ratio_max / (amrex::Real(1.0) + amrex::Real(1.48) * mu);
    return amrex::min(alb_dif * ratio, amrex::Real(1.0));
}

/**
 * @brief The shortwave down at the ground [W/m^2] behind the net shortwave @p sw_net of a
 * ground with one albedo @p alb.
 */
[[nodiscard]] AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
amrex::Real seb_shortwave_down (amrex::Real sw_net, amrex::Real alb) noexcept
{
    return (alb < amrex::Real(1.0)) ? sw_net / (amrex::Real(1.0) - alb) : amrex::Real(0.0);
}

/**
 * @brief The diffuse shortwave down at the ground [W/m^2] after the walls around it changed
 * what the ground absorbs of it by @p d_absorbed: the sweep's @p diffuse plus the light
 * behind that change, with @p absorbed_share = 1 - the diffuse albedo. A ground that absorbs
 * none of it gives nothing to read back and keeps @p diffuse.
 */
[[nodiscard]] AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
amrex::Real seb_diffuse_down_with_walls (amrex::Real diffuse, amrex::Real d_absorbed,
                                         amrex::Real absorbed_share) noexcept
{
    if (!(absorbed_share > amrex::Real(0.0))) { return diffuse; }
    return amrex::max(diffuse + d_absorbed / absorbed_share, amrex::Real(0.0));
}

/**
 * @brief Darken @p alb, which holds the dry albedo, with the soil water of each column
 * (seb_soil_albedo). The canopy keeps the value in @p alb: a column with the vegetated
 * fraction f takes f alb + (1 - f) seb_soil_albedo(alb).
 *
 * Valid cells. A building's footprint and a water column keep @p alb.
 *
 * @param alb_sat   the albedo of the saturated soil
 * @param q_s       liquid water of the surface layer [m^3/m^3]
 * @param ice       frozen water in component @p ice_comp [m^3/m^3], or nullptr
 * @param veg       vegetated fraction in component @p veg_comp, or nullptr (bare ground)
 * @param footprint 1 on a building's footprint, or nullptr
 * @param land_mask 0 on water, or nullptr
 */
void seb_apply_soil_wetness (amrex::MultiFab& alb, amrex::Real alb_sat,
                             const amrex::MultiFab& q_s,
                             const amrex::MultiFab* ice, int ice_comp,
                             const amrex::MultiFab* veg, int veg_comp,
                             const amrex::MultiFab* footprint,
                             const amrex::iMultiFab* land_mask);

/**
 * @brief Write into @p alb_dir the albedo for the direct beam (seb_direct_albedo) of the
 * diffuse albedo @p alb_dif under the sun of zenith cosine @p mu. Valid cells. A building's
 * footprint and a water column take @p alb_dif.
 */
void seb_fill_direct_albedo (amrex::MultiFab& alb_dir, const amrex::MultiFab& alb_dif,
                             const amrex::MultiFab& mu,
                             const amrex::MultiFab* footprint,
                             const amrex::iMultiFab* land_mask);

/**
 * @brief The land columns of @p alb_dif, on this rank, whose direct albedo seb_direct_albedo
 * holds at 1 for a sun low enough: those above 1/2.14 = 0.467. The caller sums over the ranks.
 */
[[nodiscard]] amrex::Long seb_count_capped_columns (const amrex::MultiFab& alb_dif,
                                                    const amrex::iMultiFab* land_mask);

#endif
