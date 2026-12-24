/*
 * The condensation heating of a saturated cell diagnosed from the flow, for the preview of the
 * microphysical heating on a pseudo-incompressible level (ERF::add_pi_mp_preview).
 *
 * Following Duarte, Almgren and Bell (2015, J. Atmos. Sci. 72, 1605-1620, Sec. 3 and App. B),
 * a saturated parcel stays at saturation, q_v = q_s(T, p), so its rate of condensation follows
 * from how its temperature and pressure change.  On a pseudo-incompressible level the
 * microphysics takes p = p0(z) and T = theta (p0/p_00)^(R_d/c_p) and heats at constant
 * pressure, dtheta = (theta/T) (L/c_p) dq_c.  For a parcel rising with w,
 *
 *     dp/dt = w dp0/dz,   dT/dt = (L/c_p) C + T (R_d/c_p) (dp/dt) / p,
 *
 * and C = -dq_s/dt = -(q_T dT/dt + q_p dp/dt) gives the rate of condensation
 *
 *     C = -(q_T T R_d/c_p / p + q_p) w dp0/dz / (1 + q_T L/c_p),
 *
 * with q_T and q_p the derivatives of q_s at fixed p and fixed T.  (Writing q_s as a function of
 * T and p, rather than of rho and T as the paper does, leaves no div(u) term; the paper reports
 * that the forms give practically identical results.)
 */
#ifndef ERF_MOIST_PREVIEW_H_
#define ERF_MOIST_PREVIEW_H_

#include <AMReX_REAL.H>
#include <AMReX_GpuQualifiers.H>
#include <AMReX_Algorithm.H>
#include <ERF_Constants.H>
#include <ERF_SaturationUtils.H>

/**
 * The rate of condensation C (1/s, positive for condensation, negative for evaporation) of a
 * saturated parcel with cloud water qc rising with w.  Evaporation is limited to the cloud water
 * the parcel holds over dt.
 *
 * @param[in] T        temperature [K]
 * @param[in] p        pressure [Pa]
 * @param[in] dpdz     vertical gradient of the base-state pressure [Pa/m]
 * @param[in] w        vertical velocity [m/s]
 * @param[in] qc       cloud water mixing ratio
 * @param[in] dt       time step [s]
 * @param[in] fac_cond L/c_p [K]
 * @param[in] rdOcp    R_d/c_p
 * @param[in] method   saturation vapor pressure correlation
 */
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
amrex::Real
saturated_condensation_rate (amrex::Real T, amrex::Real p, amrex::Real dpdz, amrex::Real w,
                             amrex::Real qc, amrex::Real dt, amrex::Real fac_cond,
                             amrex::Real rdOcp, SatMethod method)
{
    const amrex::Real p_mbar = amrex::Real(0.01) * p;
    amrex::Real qs, qs_T;
    erf_qsatw_dtqsatw(T, p_mbar, qs, qs_T, method);

    // dq_s/dp at fixed T: q_s = R_d/R_v e/(p - e), so -q_s/(p - e), zero on the capped branch
    const amrex::Real es = erf_esatw(T, method);
    const amrex::Real qs_p = (p_mbar - es >= es) ? -qs / (amrex::Real(100) * (p_mbar - es))
                                                 : amrex::Real(0);

    const amrex::Real dpdt = w * dpdz;
    amrex::Real C = -(qs_T * T * rdOcp / p + qs_p) * dpdt / (amrex::Real(1) + qs_T * fac_cond);
    C = amrex::max(C, -qc / dt);
    return C;
}

#endif
