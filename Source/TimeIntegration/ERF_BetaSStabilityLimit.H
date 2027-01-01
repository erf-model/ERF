#ifndef ERF_BETA_S_STABILITY_LIMIT_H_
#define ERF_BETA_S_STABILITY_LIMIT_H_

#include <AMReX_Algorithm.H>
#include <AMReX_GpuQualifiers.H>
#include <AMReX_REAL.H>

/**
 * The large-Courant (high-Z) limit of beta_s on a w-face with terrain slope
 * sigma2 = h_xi^2 + h_eta^2: the beta_s at which the maximum acoustic amplification factor per
 * substep on the high-dissipation branch equals lambda, capped at 1.  For lambda = 1 this is the
 * neutral stability limit min(sigma^2, 1).  make_fast_coeffs uses it as beta_hi of the variable
 * beta_s, and ERF::CheckBetaSStability as the smallest stable constant beta_s.
 *
 * @param[in] sigma2  h_xi^2 + h_eta^2 on the face
 * @param[in] lambda  target amplification factor (erf.beta_s_lambda), in [0.8, 1]
 */
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
amrex::Real
BetaSHighCourantLimit (amrex::Real sigma2, amrex::Real lambda)
{
    const amrex::Real m_one(1.0);
    const amrex::Real m_two(2.0);
    return amrex::min((m_two*sigma2 + m_one - lambda)/(m_one + lambda), m_one);
}

/**
 * The constant beta_s, raised if needed to the large-Courant limit BetaSHighCourantLimit of the
 * steepest w-face of a level (largest terrain slope sigma2_max = max(h_xi^2 + h_eta^2)), so that
 * the implicit acoustic substepping stays stable there.  A beta_s already at or above the limit
 * is returned unchanged.  ERF::CheckBetaSStability sets erf.beta_s to it when
 * erf.use_variable_beta_s is not given in the inputs.
 *
 * @param[in] beta_s      constant beta_s (erf.beta_s)
 * @param[in] sigma2_max  largest h_xi^2 + h_eta^2 over the w-faces of the level
 * @param[in] lambda      target amplification factor (erf.beta_s_lambda)
 */
inline amrex::Real
StableConstantBetaS (amrex::Real beta_s, amrex::Real sigma2_max, amrex::Real lambda)
{
    return amrex::max(beta_s, BetaSHighCourantLimit(sigma2_max, lambda));
}

#endif
