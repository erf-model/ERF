#ifndef ERF_WSM_EFFECTIVE_RADIUS_H_
#define ERF_WSM_EFFECTIVE_RADIUS_H_

/**
 * @file ERF_WSMEffectiveRadius.H
 * @brief Cloud-water and cloud-ice effective radii of the WSM6 and WDM6 schemes.
 *
 * These follow WRF's mp_wsm6_effectRad (physics_mmm/mp_wsm6_effectRad.F90) and
 * effectRad_wdm6 (module_mp_wdm6.F), which WRF hands to RRTMG when use_mp_re = 1.
 * Radiation evaluates them on the state it is handed (issue #5560).
 *
 * Both schemes are single-moment in ice, with the ice number diagnosed from the ice
 * mass as in the schemes themselves.  WSM6 assumes a fixed droplet number; WDM6
 * predicts it.
 */

#include <cmath>

#include <AMReX_REAL.H>
#include <AMReX_Algorithm.H>
#include <AMReX_GpuQualifiers.H>
#include <AMReX_Math.H>

#include "ERF_WSMIceNumber.H"

namespace WSMRadius {

using amrex::Real;

//! Smallest mixing ratio the schemes use (qmin)
constexpr Real qmin = Real(1.0e-12);

//! Minimum mass (kg/m^3) and number (m^-3) densities that count as present (R1, R2)
constexpr Real r1 = Real(1.0e-12);
constexpr Real r2 = Real(1.0e-6);

//! Density of liquid water (kg/m^3)
constexpr Real denr = Real(1000.0);

//! WSM6's fixed droplet number concentration (m^-3)
constexpr Real nc0 = Real(3.0e8);

//! Radius bounds (um) of WRF's effectRad routines.  Pass copies (Real(rel_min)) to
//! amrex::Clamp: it takes const references, which nvcc cannot bind to these in device code.
constexpr Real rel_min = Real(2.51);
constexpr Real rel_max = Real(50.0);
constexpr Real rei_min = Real(10.01);
constexpr Real rei_max = Real(125.0);

//! Background radii (um) of WRF's module_model_constants (RE_QC_BG, RE_QI_BG)
constexpr Real rel_bg = Real(2.49);
constexpr Real rei_bg = Real(4.99);

/**
 * @brief Cloud-ice effective radius (um), shared by WSM6 and WDM6.
 *
 * The ice number is the schemes' own diagnostic (wsm_ice_number), the crystal
 * diameter is 11.9 sqrt(mass), and the radius is 0.75 * 0.163 of it.
 *
 * @param qi  Cloud ice mixing ratio (kg/kg)
 * @param rho Air density (kg/m^3)
 */
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
Real ice_effective_radius (const Real qi, const Real rho) noexcept
{
    const Real rqi = rho * qi;
    if (rqi <= r1) { return rei_bg; }
    const Real ni = wsm_ice_number(qi, rho, qmin);
    const Real diai = Real(11.9) * std::sqrt(rqi / ni);
    return amrex::Clamp(Real(0.75) * Real(0.163) * diai * Real(1.0e6), Real(rei_min), Real(rei_max));
}

/**
 * @brief WSM6 cloud-droplet effective radius (um), for its fixed droplet number nc0.
 *
 * @param qc  Cloud water mixing ratio (kg/kg)
 * @param rho Air density (kg/m^3)
 */
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
Real wsm6_cloud_effective_radius (const Real qc, const Real rho) noexcept
{
    const Real rqc = rho * qc;
    if (rqc <= r1) { return rel_bg; }
    const Real pidnc = amrex::Math::pi<Real>() * denr / Real(6.0);
    const Real lamdac = std::cbrt(pidnc * nc0 / rqc);
    return amrex::Clamp(Real(1.5) / lamdac * Real(1.0e6), Real(rel_min), Real(rel_max));
}

/**
 * @brief WDM6 cloud-droplet effective radius (um), from its predicted droplet number.
 *
 * WDM6 uses its droplet number as a concentration (m^-3) in the slope, and so does
 * this: lamc = 2 Gamma(5/3) (pi denr nc / (6 rho qc))^(1/3) and the radius is 1/lamc.
 *
 * @param qc  Cloud water mixing ratio (kg/kg)
 * @param nc  Droplet number, as WDM6 carries it (state component divided by rho)
 * @param rho Air density (kg/m^3)
 */
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
Real wdm6_cloud_effective_radius (const Real qc, const Real nc, const Real rho) noexcept
{
    const Real rqc = rho * qc;
    if (rqc <= r1 || rho * nc <= r2) { return rel_bg; }
    const Real pidnc = amrex::Math::pi<Real>() * denr / Real(6.0);
    // Gamma(5/3)
    const Real gamma_cdm = Real(0.902745292950933611);
    const Real lamc = Real(2.0) * gamma_cdm * std::cbrt(pidnc * nc / rqc);
    return amrex::Clamp(Real(1.0e6) / lamc, Real(rel_min), Real(rel_max));
}

} // namespace WSMRadius

#endif
