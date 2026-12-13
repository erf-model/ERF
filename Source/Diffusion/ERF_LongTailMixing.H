/** \file ERF_LongTailMixing.H
 *
 *  Long-tail stable mixing of the one-equation k RANS closure
 *  (erf.rans_long_tail_length): the stability functions of the ECMWF model
 *  (Beljaars and Viterbo 1998; IFS documentation Part IV, Cy50r1, Eqs. 3.55
 *  and 3.57), as device-inline functions so that
 *  ComputeTurbulentViscosityRANS and the unit tests evaluate the same
 *  expressions.
 *
 *  With Ri = N^2 / S^2 and 1/l = 1/(kappa z) + 1/lambda,
 *
 *      K_m = l^2 S / (1 + 2 b Ri / sqrt(1 + d Ri)),
 *      K_h = l^2 S / (1 + 2 b Ri sqrt(1 + d Ri)),     b = 5, d = 1.
 *
 *  In stable cells the k-eqn eddy viscosity and diffusivity are raised to at
 *  least K_m and K_h. Unlike the k-l closure these do not vanish with k or at
 *  a critical Richardson number; the momentum function decays as Ri^(-1/2)
 *  and the heat function as Ri^(-3/2).
 */
#ifndef ERF_LONG_TAIL_MIXING_H_
#define ERF_LONG_TAIL_MIXING_H_

#include <cmath>
#include <AMReX_REAL.H>
#include <AMReX_GpuQualifiers.H>

namespace long_tail {

//! Coefficients b and d of the ECMWF long-tail functions
constexpr amrex::Real b = amrex::Real(5.0);
constexpr amrex::Real d = amrex::Real(1.0);

//! Eddy viscosity (Km) and diffusivity (Kh) of the long-tail mixing (m^2/s)
struct Diffusivities
{
    amrex::Real Km = amrex::Real(0.0);
    amrex::Real Kh = amrex::Real(0.0);
};

/**
 * Long-tail diffusivities; zero (off) unless lambda > 0, N^2 > 0, S > 0 and z > 0.
 *
 * @param lambda asymptotic mixing length (m), erf.rans_long_tail_length
 * @param kappa  von Karman constant
 * @param z      height above the wall (m)
 * @param N2     squared buoyancy frequency (1/s^2)
 * @param S      strain-rate magnitude sqrt(2 S_ij S_ij) (1/s)
 */
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
Diffusivities
diffusivities (amrex::Real lambda, amrex::Real kappa, amrex::Real z,
               amrex::Real N2, amrex::Real S) noexcept
{
    Diffusivities K;
    if (!(lambda > amrex::Real(0.0)) || !(N2 > amrex::Real(0.0)) ||
        !(S > amrex::Real(0.0)) || !(z > amrex::Real(0.0))) {
        return K;
    }
    const amrex::Real Ri   = N2 / (S * S);
    // S * S can underflow in single precision: Ri = inf would give inf / inf = NaN below;
    // K tends to 0 there (K_m ~ Ri^(-1/2) l^2 S)
    if (!(Ri < amrex::Real(1.0e30))) {
        return K;
    }
    const amrex::Real l    = amrex::Real(1.0) / (amrex::Real(1.0) / (kappa * z) + amrex::Real(1.0) / lambda);
    const amrex::Real q    = std::sqrt(amrex::Real(1.0) + d * Ri);
    const amrex::Real base = l * l * S;
    K.Km = base / (amrex::Real(1.0) + amrex::Real(2.0) * b * Ri / q);
    K.Kh = base / (amrex::Real(1.0) + amrex::Real(2.0) * b * Ri * q);
    return K;
}

} // namespace long_tail

#endif
