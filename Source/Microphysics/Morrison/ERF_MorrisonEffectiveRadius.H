#ifndef ERF_MORRISON_EFFECTIVE_RADIUS_H_
#define ERF_MORRISON_EFFECTIVE_RADIUS_H_

/**
 * @file ERF_MorrisonEffectiveRadius.H
 * @brief Cloud-water and cloud-ice effective radii of the Morrison two-moment scheme.
 *
 * The scheme diagnoses these radii from its gamma size distributions at the end of
 * every step (ERF_AdvanceMorrison.cpp).  Radiation calls the same functions on the
 * state it is handed, so RRTMGP sees the sizes the microphysics assumed instead of
 * fixed ones (issue #5560).
 */

#include <cmath>

#include <AMReX_REAL.H>
#include <AMReX_Algorithm.H>
#include <AMReX_GpuQualifiers.H>
#include <AMReX_Math.H>

namespace MorrisonRadius {

using amrex::Real;

//! Mixing ratio (kg/kg) below which a species is treated as absent (QSMALL)
constexpr Real qsmall = Real(1.0e-14);

//! Default constant droplet number concentration (cm^-3), erf.morrison_ndcnst
constexpr Real default_ndcnst = Real(250.0);

//! Bulk density of cloud ice (kg/m^3)
constexpr Real rhoi = Real(500.0);

//! Density of liquid water (kg/m^3)
constexpr Real rhow = Real(997.0);

//! Threshold size for cloud ice autoconversion (m)
constexpr Real dcs = Real(125.0e-6);

//! Cloud ice slope limits (1/m): mean diameter between 1 um and 2*dcs + 100 um
constexpr Real lammaxi = Real(1.0) / Real(1.0e-6);
constexpr Real lammini = Real(1.0) / (Real(2) * dcs + Real(100.0e-6));

//! Radii (um) RRTMGP is given where the scheme has none to offer
constexpr Real default_rel = Real(10.0);
constexpr Real default_rei = Real(25.0);

/**
 * @brief Effective radius (um) of an exponential distribution with slope lam (1/m),
 *        as for cloud ice, rain, snow and graupel: 3 / (2 lam).
 */
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
Real effective_radius_from_slope (const Real lam) noexcept
{
    return Real(1.5e6) / lam;
}

/**
 * @brief Effective radius (um) of the cloud-droplet gamma distribution with shape
 *        pgam and slope lamc (1/m): Gamma(pgam+4) / (Gamma(pgam+3) 2 lamc).
 */
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
Real cloud_effective_radius_from_slope (const Real pgam, const Real lamc) noexcept
{
    return (pgam + Real(3.0)) / (Real(2.0) * lamc) * Real(1.0e6);
}

/**
 * @brief Cloud-ice effective radius (um) from the ice mixing ratio and number.
 *
 * lam = (pi rhoi Gamma(4)/6 ni/qi)^(1/3), bounded by [lammini, lammaxi] as in the
 * scheme.  Without ice mass or number the default radius is returned.
 *
 * @param qi Cloud ice mixing ratio (kg/kg)
 * @param ni Cloud ice number mixing ratio (1/kg)
 */
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
Real ice_effective_radius (const Real qi, const Real ni) noexcept
{
    if (qi < qsmall || ni <= Real(0.)) { return default_rei; }
    const Real cons12 = amrex::Math::pi<Real>() * rhoi;
    // Copies: Clamp takes const references, which nvcc cannot bind to namespace-scope constants
    const Real lami = amrex::Clamp(std::cbrt(cons12 * ni / qi), Real(lammini), Real(lammaxi));
    return effective_radius_from_slope(lami);
}

/**
 * @brief Cloud-droplet effective radius (um) from the cloud water mixing ratio and number.
 *
 * The shape parameter follows Martin et al. (1994) and the slope is bounded to mean
 * diameters between 1 and 60 um, as in the scheme.  Without cloud water or number the
 * default radius is returned.
 *
 * @param qc Cloud water mixing ratio (kg/kg)
 * @param nc Droplet number mixing ratio (1/kg)
 * @param p  Pressure (Pa)
 * @param t  Temperature (K)
 */
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
Real cloud_effective_radius (const Real qc, const Real nc, const Real p, const Real t) noexcept
{
    if (qc < qsmall || nc <= Real(0.)) { return default_rel; }
    // Droplet concentration in cm^-3 with the scheme's air density
    const Real nc_cm3 = nc * p / (Real(287.15) * t) * Real(1.0e-6);
    Real pgam = Real(0.0005714) * nc_cm3 + Real(0.2714);
    pgam = amrex::Clamp(Real(1.0) / (pgam * pgam) - Real(1.0), Real(2.0), Real(10.0));
    // Gamma(pgam+4) / Gamma(pgam+1)
    const Real gratio = (pgam + Real(1.0)) * (pgam + Real(2.0)) * (pgam + Real(3.0));
    const Real cons26 = amrex::Math::pi<Real>() / Real(6.0) * rhow;
    const Real lamc = amrex::Clamp(std::cbrt(cons26 * nc * gratio / qc),
                                   (pgam + Real(1.0)) / Real(60.0e-6),
                                   (pgam + Real(1.0)) / Real(1.0e-6));
    return cloud_effective_radius_from_slope(pgam, lamc);
}

} // namespace MorrisonRadius

#endif
