#ifndef ERF_WSM_ICE_NUMBER_H_
#define ERF_WSM_ICE_NUMBER_H_

/**
 * @file ERF_WSMIceNumber.H
 * @brief Cloud-ice number concentration diagnosed from the ice mass, as in WSM6 and WDM6.
 */

#include <cmath>

#include <AMReX_REAL.H>
#include <AMReX_Algorithm.H>
#include <AMReX_GpuQualifiers.H>

/**
 * @brief Ice crystal number concentration (m^-3) of the single-moment WSM/WDM ice,
 *        5.38e7 (den max(qi, qmin))^(3/4) bounded to [1e3, 1e6] (Hong et al. 2004).
 *
 * @param qi       Cloud ice mixing ratio (kg/kg)
 * @param den      Air density (kg/m^3)
 * @param qmin_arg Smallest mixing ratio the scheme uses
 */
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
amrex::Real wsm_ice_number (amrex::Real qi, amrex::Real den, amrex::Real qmin_arg) noexcept
{
    amrex::Real temp = den * amrex::max(qi, qmin_arg);
    temp = std::sqrt(std::sqrt(temp * temp * temp));
    return amrex::min(amrex::max(amrex::Real(5.38e7) * temp, amrex::Real(1.e3)), amrex::Real(1.e6));
}

#endif
