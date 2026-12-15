/**
 * @file ERF_PBLScaleAwareBlending.H
 * @brief GPU-inline blending functions for PBL diffusivity at gray-zone resolution.
 *
 * Provides scale-aware reduction of PBL vertical diffusivity (K_h) when the
 * horizontal grid spacing falls between mesoscale and LES resolution.
 *
 * Designed as a standalone header callable from any PBL scheme (MRF, YSU,
 * MYNN) without code duplication. All functions are AMREX_GPU_HOST_DEVICE
 * AMREX_FORCE_INLINE free functions with no state.
 *
 * Usage in an MFIter loop after K_h is computed:
 *   K_h_eff = pbl_kh_blend_and_cap(K_h, dx, L_blend, C_s, c_max, SmnSmn, use_smag);
 *
 * K_h is a kinematic diffusivity [m^2/s], because that is the unit of the ceilings
 * applied here.  Schemes that carry rho*K in K_turb (all of the ERF PBL models do)
 * must divide by rho on the way in and multiply by rho on the way out, or the cap
 * ends up scaling like 1/rho instead of being a constant diffusivity.
 *
 * Gating: pbl_kh_blend_and_cap returns K_h unchanged when L_blend <= 0.
 * Setting L_blend = 0 recovers original PBL behavior exactly.
 *
 * References:
 *   Boutle, I.A. et al. (2014). Mon. Wea. Rev., 142, 1655.
 *     https://doi.org/10.1175/MWR-D-13-00229.1
 *   Smagorinsky, J. (1963). Mon. Wea. Rev., 91, 99.
 *     https://doi.org/10.1175/1520-0493(1963)091<0099:GCEWTP>2.3.CO;2
 *   Honnert, R., V. Masson, and F. Couvreux (2011). J. Atmos. Sci., 68, 3112.
 *     https://doi.org/10.1175/JAS-D-11-061.1
 *   Beare, R.J. (2014). Bound.-Layer Meteor., 153, 345.
 *     https://doi.org/10.1007/s10546-013-9881-3
 *   Hong, S.-Y., & Pan, H.-L. (1996). Mon. Wea. Rev., 124, 2322.
 *     https://doi.org/10.1175/1520-0493(1996)124<2322:NBLVDI>2.0.CO;2
 */

#ifndef ERF_PBL_SCALE_AWARE_BLENDING_H
#define ERF_PBL_SCALE_AWARE_BLENDING_H

#include <AMReX_REAL.H>
#include <AMReX_GpuQualifiers.H>
#include <cmath>

/**
 * @brief Boutle et al. (2014) blending factor.
 *
 * f = (dx/L_blend)^2 / (1 + (dx/L_blend)^2)
 *
 * Returns 1 when L_blend <= 0 (gate: no blending).
 * Asymptotes to 1 as dx >> L_blend (mesoscale grid, full PBL K_h).
 * Asymptotes to 0 as dx << L_blend (LES grid, no PBL K_h contribution).
 *
 * This is the weight on the parameterized (subgrid) part of the turbulence, so it
 * must grow with dx: the coarser the grid, the less of the boundary layer overturning
 * is resolved and the more the PBL scheme has to supply. It was previously written as
 * 1/(1+(dx/L_blend)^2), which has both limits backwards -- it switched the PBL scheme
 * off at mesoscale resolution and left it at full strength at LES resolution, on top of
 * whatever the resolved motions were already doing (issue #3619).
 *
 * @param dx       Horizontal grid spacing [m].
 * @param L_blend  Blending length scale [m]. Typical: 750 m. 0 = disabled.
 */
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
amrex::Real pbl_blend_factor (amrex::Real dx,
                              amrex::Real L_blend) noexcept
{
    // dx^2 / (L^2 + dx^2): the denominator is never 0, so no inf/inf under amrex.fpe_trap_invalid
    const amrex::Real L  = amrex::max(L_blend, amrex::Real(0.0));
    const amrex::Real d2 = dx * dx;
    return d2 / (L * L + d2);
}

/**
 * @brief Smagorinsky-Lilly K_h ceiling.
 *
 * K_h_max = (C_s * dx)^2 * sqrt(2 * SmnSmn)
 *
 * Used when strain rate SmnSmn is available (e.g. from SmnSmn_lev in ERF).
 *
 * @param dx      Horizontal grid spacing [m].
 * @param SmnSmn  S_ij*S_ij strain rate squared [s^-2]. Must be >= 0.
 * @param C_s     Smagorinsky coefficient. Typical: 0.17.
 */
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
amrex::Real pbl_kh_ceiling_smag (amrex::Real dx,
                                  amrex::Real SmnSmn,
                                  amrex::Real C_s) noexcept
{
    const amrex::Real Lmix = C_s * dx;
    return Lmix * Lmix * std::sqrt(2.0 * amrex::max(SmnSmn, amrex::Real(0.0)));
}

/**
 * @brief Power-law K_h ceiling (fallback when SmnSmn not available).
 *
 * K_h_max = c_max * dx^(4/3)
 *
 * Derived from dimensional analysis of the inertial subrange.
 *
 * @param dx     Horizontal grid spacing [m].
 * @param c_max  Coefficient [m^(2/3) s^-1]. Typical: 0.1.
 */
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
amrex::Real pbl_kh_ceiling_powerlaw (amrex::Real dx,
                                     amrex::Real c_max) noexcept
{
    return c_max * std::pow(dx, amrex::Real(4.0) / amrex::Real(3.0));
}

/**
 * @brief Apply scale-aware blending and ceiling to a single K_h value.
 *
 * K_h_eff = min(K_h * f_blend(dx, L_blend), K_h_max)
 *
 * Gate: returns K_h unchanged when L_blend <= 0.
 *
 * Ceiling selection:
 *   use_smag = true  and SmnSmn >= 0: Smagorinsky ceiling.
 *   otherwise: power-law ceiling.
 *
 * Callable from any PBL scheme (MRF, YSU, MYNN) without modification.
 *
 * @param K_h      PBL vertical diffusivity [m^2/s] before blending.
 * @param dx       Horizontal grid spacing [m].
 * @param L_blend  Boutle blending length [m]. 0 = no blending (returns K_h).
 * @param C_s      Smagorinsky coefficient (used when use_smag=true).
 * @param c_max    Power-law coefficient [m^(2/3)/s] (used when use_smag=false).
 * @param SmnSmn   Strain rate squared [s^-2]. Use -1 when not available.
 * @param use_smag Use Smagorinsky ceiling when SmnSmn >= 0.
 * @return         Blended and capped K_h [m^2/s].
 */
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
amrex::Real pbl_kh_blend_and_cap (amrex::Real K_h,
                                   amrex::Real dx,
                                   amrex::Real L_blend,
                                   amrex::Real C_s,
                                   amrex::Real c_max,
                                   amrex::Real SmnSmn,
                                   bool        use_smag) noexcept
{
    if (L_blend <= 0.0) return K_h;

    const amrex::Real f       = pbl_blend_factor(dx, L_blend);
    const amrex::Real K_blend = K_h * f;

    amrex::Real K_max;
    if (use_smag && SmnSmn >= 0.0) {
        K_max = pbl_kh_ceiling_smag(dx, SmnSmn, C_s);
    } else {
        K_max = pbl_kh_ceiling_powerlaw(dx, c_max);
    }
    return amrex::min(K_blend, K_max);
}

/**
 * @brief Physical horizontal grid spacing from nominal computational spacing and map factors.
 *
 * @param dx_nom  Nominal computational horizontal grid spacing [m].
 * @param mf_x    Cell-centered x map-scale factor.
 * @param mf_y    Cell-centered y map-scale factor.
 * @return        Physical horizontal grid spacing dx_nom / sqrt(mf_x * mf_y) [m].
 */
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
amrex::Real pbl_phys_dx (amrex::Real dx_nom,
                         amrex::Real mf_x,
                         amrex::Real mf_y) noexcept
{
    return dx_nom / std::sqrt(amrex::max(mf_x * mf_y, amrex::Real(1.0e-12)));
}

/**
 * @brief Shin & Hong (2015, MWR, Eq. 3; WRF module_bl_shinhong.F csfac) coherent-structure factor C_cs.
 *
 * Accounts for wider horizontal roll wavelengths (C_cs -> 2) in shear-convective
 * boundary layers (0.35 <= ustar / wstar <= 0.65, e.g. cold-air outbreak roll vortices)
 * versus cellular thermals (ustar / wstar <= 0.25, C_cs -> 1) and shear streaks
 * (ustar / wstar >= 0.75, C_cs -> 1), using WRF's hyperbolic-tangent fit:
 *   C_cs = 0.5 * (tanh(-80 * |ustar / wstar - 0.5| + 14) + 3)
 *
 * Reference:
 *   Shin, H. H., & S.-Y. Hong (2015). Mon. Wea. Rev., 143, 250-271.
 *     https://doi.org/10.1175/MWR-D-14-00116.1
 *   WRF phys/module_bl_shinhong.F (csfac).
 *
 * @param ustar  Surface friction velocity [m/s].
 * @param wstar  Surface-flux Deardorff convective velocity scale [m/s].
 * @return       Dimensionless structure scale factor C_cs in [1.0, 2.0].
 */
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
amrex::Real shinhong_c_cs (amrex::Real ustar,
                           amrex::Real wstar) noexcept
{
    if (wstar <= amrex::Real(1.0e-6)) {
        return amrex::Real(1.0);
    }
    const amrex::Real uwst  = std::abs(amrex::max(ustar, amrex::Real(0.0)) / wstar - amrex::Real(0.5));
    const amrex::Real uwstx = amrex::Real(-80.0) * uwst + amrex::Real(14.0);
    const amrex::Real c_cs  = amrex::Real(0.5) * (std::tanh(uwstx) + amrex::Real(3.0));
    return amrex::min(amrex::max(c_cs, amrex::Real(1.0)), amrex::Real(2.0));
}

/**
 * @brief Effective horizontal grid spacing for Shin & Hong (2015) local diffusivity partitioning.
 *
 * Preserves full subgrid surface-layer transport near the ground (z_rel < 0.2 * pblh)
 * by amplifying dx by max(0.2 * pblh / z_rel, 1.0), matching WRF module_bl_shinhong.F
 * (zfacdx = 0.2 * hpbl / zq(k+1); delxy_loc = delxy * max(zfacdx, 1.0)).
 *
 * @param dx     Physical horizontal grid spacing [m].
 * @param pblh   Boundary-layer height above local surface [m].
 * @param z_rel  Interface height above local surface [m].
 * @return       Effective horizontal spacing for local partition evaluation [m].
 */
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
amrex::Real shinhong_local_dx (amrex::Real dx,
                               amrex::Real pblh,
                               amrex::Real z_rel) noexcept
{
    const amrex::Real h_safe = amrex::max(pblh, amrex::Real(10.0));
    const amrex::Real z_safe = amrex::max(z_rel, amrex::Real(1.0e-4));
    const amrex::Real zfacdx = amrex::max(amrex::Real(0.2) * h_safe / z_safe, amrex::Real(1.0));
    return amrex::max(dx, amrex::Real(0.0)) * zfacdx;
}

/**
 * @brief Shin & Hong (2015, MWR, Eq. 6; WRF pthnl) nonlocal heat flux partition function.
 *
 * Scales down parameterized nonlocal potential-temperature transport (and optional
 * PBL-top heat entrainment) as d / h enters the turbulence gray zone, where
 * h = C_cs * pblh: P_thnl -> 1 for d >> h (mesoscale) and P_thnl -> 0 for d << h (LES).
 *
 * @param d  Physical horizontal grid spacing [m].
 * @param h  Coherent-structure length scale C_cs * pblh [m].
 * @return   Nonlocal potential-temperature subgrid partition weight in [0.0, 1.0].
 */
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
amrex::Real shinhong_p_thnl (amrex::Real d,
                             amrex::Real h) noexcept
{
    if (h <= amrex::Real(0.0)) {
        return amrex::Real(1.0);
    }
    const amrex::Real doh    = amrex::max(d, amrex::Real(0.0)) / h;
    const amrex::Real doh2   = doh * doh;
    const amrex::Real doh875 = std::pow(doh, amrex::Real(0.875));
    const amrex::Real num    = doh2 + amrex::Real(0.936) * doh875 - amrex::Real(1.110);
    const amrex::Real den    = doh2 + amrex::Real(0.312) * doh875 + amrex::Real(0.329);
    const amrex::Real pthnl  = amrex::Real(0.243) * (num / den) + amrex::Real(0.757);
    return amrex::min(amrex::max(pthnl, amrex::Real(0.0)), amrex::Real(1.0));
}

/**
 * @brief Shin & Hong (2015, MWR, Eq. 7; WRF pthl) local heat eddy-diffusivity partition function.
 *
 * Evaluates P_thl(d / h) for local potential-temperature diffusivity inside the
 * unstable/neutral PBL, typically with d = shinhong_local_dx(dx, pblh, z_rel) and h = pblh.
 *
 * @param d  Effective horizontal grid spacing [m].
 * @param h  Boundary-layer height above local surface [m].
 * @return   Local potential-temperature subgrid partition weight in [0.0, 1.0].
 */
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
amrex::Real shinhong_p_thl (amrex::Real d,
                            amrex::Real h) noexcept
{
    if (h <= amrex::Real(0.0)) {
        return amrex::Real(1.0);
    }
    const amrex::Real doh   = amrex::max(d, amrex::Real(0.0)) / h;
    const amrex::Real doh2  = doh * doh;
    const amrex::Real doh05 = std::sqrt(doh);
    const amrex::Real num   = doh2 + amrex::Real(0.870) * doh05 - amrex::Real(0.913);
    const amrex::Real den   = doh2 + amrex::Real(0.153) * doh05 + amrex::Real(0.278);
    const amrex::Real pthl  = amrex::Real(0.280) * (num / den) + amrex::Real(0.720);
    return amrex::min(amrex::max(pthl, amrex::Real(0.0)), amrex::Real(1.0));
}

/**
 * @brief WRF module_bl_shinhong.F moisture subgrid partition function pq(d, h).
 *
 * Used with (dx, C_cs * pblh) for nonlocal moisture entrainment and with
 * (shinhong_local_dx(dx, pblh, z_rel), pblh) for local moisture eddy diffusivity.
 *
 * @param d  Horizontal grid spacing (raw for nonlocal, surface-guarded for local) [m].
 * @param h  Reference length scale (C_cs * pblh for nonlocal, pblh for local) [m].
 * @return   Moisture subgrid partition weight in [0.0, 1.0].
 */
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
amrex::Real shinhong_p_q (amrex::Real d,
                          amrex::Real h) noexcept
{
    if (h <= amrex::Real(0.0)) {
        return amrex::Real(1.0);
    }
    const amrex::Real doh  = amrex::max(d, amrex::Real(0.0)) / h;
    const amrex::Real doh2 = doh * doh;
    const amrex::Real num  = doh2 - amrex::Real(0.098);
    const amrex::Real den  = doh2 + amrex::Real(0.106);
    const amrex::Real pq   = amrex::Real(0.5) * (num / den) + amrex::Real(0.5);
    return amrex::min(amrex::max(pq, amrex::Real(0.0)), amrex::Real(1.0));
}

/**
 * @brief WRF module_bl_shinhong.F momentum subgrid partition function pu(d, h).
 *
 * Used with (dx, C_cs * pblh) for nonlocal momentum transport/entrainment and with
 * (shinhong_local_dx(dx, pblh, z_rel), pblh) for local momentum eddy viscosity.
 *
 * @param d  Horizontal grid spacing (raw for nonlocal, surface-guarded for local) [m].
 * @param h  Reference length scale (C_cs * pblh for nonlocal, pblh for local) [m].
 * @return   Momentum subgrid partition weight in [0.0, 1.0].
 */
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
amrex::Real shinhong_p_u (amrex::Real d,
                          amrex::Real h) noexcept
{
    if (h <= amrex::Real(0.0)) {
        return amrex::Real(1.0);
    }
    const amrex::Real doh   = amrex::max(d, amrex::Real(0.0)) / h;
    const amrex::Real doh2  = doh * doh;
    const amrex::Real doh23 = std::pow(doh, amrex::Real(2.0) / amrex::Real(3.0));
    const amrex::Real num   = doh2 + amrex::Real(0.070) * doh23;
    const amrex::Real den   = doh2 + amrex::Real(0.142) * doh23 + amrex::Real(0.071);
    const amrex::Real pu    = num / den;
    return amrex::min(amrex::max(pu, amrex::Real(0.0)), amrex::Real(1.0));
}

#endif // ERF_PBL_SCALE_AWARE_BLENDING_H
