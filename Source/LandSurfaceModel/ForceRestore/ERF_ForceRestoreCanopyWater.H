#ifndef ERF_FORCE_RESTORE_CANOPY_WATER_H_
#define ERF_FORCE_RESTORE_CANOPY_WATER_H_

#include <AMReX_Algorithm.H>
#include <AMReX_GpuQualifiers.H>
#include <AMReX_Math.H>
#include <AMReX_REAL.H>
#include <cmath>

/**
 * @file ERF_ForceRestoreCanopyWater.H
 * @brief Water held on the leaves of the two-stream force-restore surface
 *        (erf.radiation.seb_canopy_interception): the interception reservoir of Noilhan and
 *        Planton (1989, "NP89"), Sec. 5, as pure functions.
 *
 * The reservoir W_r [kg/m^2 of ground] takes the rain that falls on the vegetated fraction
 * and the dew that forms on the leaves, loses the water that evaporates from the wet part
 * of the leaves, and drips to the soil what it cannot hold (NP89 Eq. 23):
 *
 *   dW_r/dt = veg P - (E_v - E_tr) - R_r,   0 <= W_r <= W_rmax,
 *
 * with P the rain at the top of the vegetation, E_v the vapor flux of the vegetated
 * fraction, E_tr its transpiration, so that E_r = E_v - E_tr is the evaporation of the
 * water on the leaves (positive) or the dew (negative, with E_tr = 0), and R_r the drip.
 * The reservoir holds at most (NP89 Eq. 24, after Dickinson 1984)
 *
 *   W_rmax = 0.2 veg LAI   [kg/m^2],
 *
 * with the 0.2 the input erf.radiation.seb_canopy_water_capacity_kg_m2. The fraction of
 * the leaves under a film of water is (NP89 Eq. 32, after Deardorff 1978)
 *
 *   delta = (W_r / W_rmax)^(2/3).
 *
 * The wet fraction evaporates at the potential rate and the rest transpires (NP89
 * Eqs. 29-31); a downward flux onto the leaves is dew at the potential rate. The surface
 * layer forms both (erf_surface_moisture::two_source_fluxes_with_wet_leaves) and hands
 * back E_r as a share of its flux.
 *
 * The soil then receives (1 - veg) P + R_r in place of P, and the soil water loses
 * E - E_r in place of E (ERF_ForceRestoreHydrologyState.H, ForceRestoreLand::step).
 *
 * The step is forward Euler, as the balance's. The surface layer took E_r with delta of
 * the start of the step, so over a long step it can ask for more water than the leaves
 * hold; the reservoir gives what it has and the rest stays with the soil water, as all of
 * the flux does without the reservoir. No water is made or lost.
 *
 * References:
 * - Noilhan, J., and S. Planton, 1989: A simple parameterization of land surface processes
 *   for meteorological models. Mon. Wea. Rev., 117, 536-549.
 */

/** @brief Parameters of one canopy water step (from erf.radiation.seb_*). */
struct ForceRestoreCanopyWaterParams
{
    /// Water the leaves hold per unit of veg LAI [kg/m^2] (seb_canopy_water_capacity_kg_m2)
    amrex::Real capacity = amrex::Real(0.2);
};

/**
 * @brief The most water the leaves of a column hold [kg/m^2 of ground], NP89 Eq. (24):
 *        capacity * veg * LAI; 0 without vegetation or leaves, or for a non-finite input.
 */
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
amrex::Real force_restore_canopy_water_capacity (amrex::Real capacity, amrex::Real f_veg,
                                                 amrex::Real lai) noexcept
{
    if (!amrex::Math::isfinite(capacity) || !amrex::Math::isfinite(f_veg) ||
        !amrex::Math::isfinite(lai)) {
        return amrex::Real(0.0);
    }
    const amrex::Real f = amrex::max(amrex::Real(0.0), amrex::min(amrex::Real(1.0), f_veg));
    return amrex::max(amrex::Real(0.0), capacity) * f * amrex::max(amrex::Real(0.0), lai);
}

/**
 * @brief The fraction of the leaves under a film of water, NP89 Eq. (32):
 *        (W_r / W_rmax)^(2/3), in [0, 1]; 0 where the leaves hold no water or can hold
 *        none (W_rmax = 0), or for a non-finite input.
 */
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
amrex::Real force_restore_wet_leaf_fraction (amrex::Real w_r, amrex::Real w_max) noexcept
{
    if (!amrex::Math::isfinite(w_r) || !amrex::Math::isfinite(w_max) ||
        !(w_max > amrex::Real(0.0)) || !(w_r > amrex::Real(0.0))) {
        return amrex::Real(0.0);
    }
    if (w_r >= w_max) { return amrex::Real(1.0); }
    return std::cbrt((w_r / w_max) * (w_r / w_max));
}

/** @brief Water one canopy water step moved in a column [kg/m^2], each >= 0. */
struct ForceRestoreCanopyWaterFluxes
{
    amrex::Real intercepted = amrex::Real(0.0); ///< rain that fell on the leaves, veg P dt
    amrex::Real dew         = amrex::Real(0.0); ///< dew the leaves took, -E_r dt where E_r < 0
    amrex::Real evaporated  = amrex::Real(0.0); ///< water that left the leaves as vapor
    amrex::Real drip        = amrex::Real(0.0); ///< water above W_rmax, to the soil (R_r dt)
    amrex::Real throughfall = amrex::Real(0.0); ///< water to the soil: (1 - veg) P dt + drip
    /// The part of E_r dt the leaves did not hold: it stays with the soil's evaporation.
    amrex::Real shortfall   = amrex::Real(0.0);
};

/**
 * @brief One step of NP89 Eq. (23) for one column.
 *
 * In order: the rain on the vegetated fraction and the dew enter; the evaporation leaves,
 * at most the water there is; what is above W_rmax drips. The column then satisfies
 *
 *   W_r_new - W_r_old = intercepted + dew - evaporated - drip
 *
 * and the water that leaves the column upward through the leaves is evaporated - dew.
 *
 * @param[in,out] w_r   water on the leaves [kg/m^2]; a negative or non-finite value is
 *                      taken as 0
 * @param[in]     w_max W_rmax [kg/m^2] (force_restore_canopy_water_capacity)
 * @param[in]     f_veg vegetated fraction of the column, held in [0, 1]
 * @param[in]     p     rain at the top of the vegetation [kg/m^2/s]; negative or
 *                      non-finite: none
 * @param[in]     e_r   vapor flux of the water on the leaves [kg/m^2/s], positive upward
 *                      (evaporation), negative for dew; non-finite: none
 * @param[in]     dt    the step [s]
 */
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
ForceRestoreCanopyWaterFluxes
force_restore_canopy_water_step (amrex::Real& w_r, amrex::Real w_max, amrex::Real f_veg,
                                 amrex::Real p, amrex::Real e_r, amrex::Real dt) noexcept
{
    using amrex::Real;
    ForceRestoreCanopyWaterFluxes out;
    if (!amrex::Math::isfinite(w_r) || w_r < Real(0.0)) { w_r = Real(0.0); }
    if (!amrex::Math::isfinite(w_max) || w_max < Real(0.0)) { w_max = Real(0.0); }
    if (!amrex::Math::isfinite(p) || p < Real(0.0)) { p = Real(0.0); }
    if (!amrex::Math::isfinite(e_r)) { e_r = Real(0.0); }
    if (!amrex::Math::isfinite(f_veg)) { f_veg = Real(0.0); }
    const Real f = amrex::max(Real(0.0), amrex::min(Real(1.0), f_veg));

    out.intercepted = f * p * dt;
    out.dew = amrex::max(Real(0.0), -e_r * dt);
    Real w = w_r + out.intercepted + out.dew;

    const Real asked = amrex::max(Real(0.0), e_r * dt);
    out.evaporated = amrex::min(asked, w);
    out.shortfall = asked - out.evaporated;
    w -= out.evaporated;

    if (w > w_max) {
        out.drip = w - w_max;
        w = w_max;
    }
    out.throughfall = (Real(1.0) - f) * p * dt + out.drip;
    w_r = w;
    return out;
}

#endif // ERF_FORCE_RESTORE_CANOPY_WATER_H_
