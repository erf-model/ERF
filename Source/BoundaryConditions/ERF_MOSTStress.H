#ifndef ERF_MOSTStress_H
#define ERF_MOSTStress_H

#include "ERF_Constants.H"
#include "ERF_IndexDefines.H"
#include "ERF_MOSTUtils.H"
#include "ERF_Wstar.H"

/**
 * Minimum wind speed [m/s] of the surface-layer flux kernels below (their WSMIN), and of
 * the solve for the skin's surface mixing ratio with the surface_temp kernel's z/L
 * (ERF_SkinMoistureFlux.H).
 */
inline constexpr amrex::Real most_min_wind_speed = amrex::Real(0.1);

// The pieces of the surface_temp kernel below are shared with erf_skin_moisture::solve
// (ERF_SkinMoistureFlux.H), whose z/L the kernel must keep: change them for both.

/**
 * Surface mixing ratio of the surface_temp kernel's virtual temperature: the air's where none
 * was given, since there is no flux then.
 */
AMREX_GPU_HOST_DEVICE
AMREX_FORCE_INLINE
amrex::Real
surface_temp_buoyant_q_surf (amrex::Real q_surf, amrex::Real q_air)
{
    return (q_surf > zero) ? q_surf : q_air;
}

/**
 * Wind of the surface_temp kernel with the convective velocity scale (Beljaars 1995).
 *
 * @param[in] umm   averaged wind, without a floor [m/s]
 * @param[in] wstar convective velocity scale [m/s]
 */
AMREX_GPU_HOST_DEVICE
AMREX_FORCE_INLINE
amrex::Real
surface_temp_wind (amrex::Real umm, amrex::Real wstar)
{
    const amrex::Real wind_min = most_min_wind_speed;
    const amrex::Real gust = most_bjr_beta * wstar;
    return amrex::max(std::sqrt(umm*umm + gust*gust), wind_min);
}

/**
 * Convective velocity scale [m/s] of the surface_temp kernel (Beljaars 1995), from the
 * virtual heat flux that a z/L and a wind without w* give.
 *
 * @param[in] sfuns  similarity functions
 * @param[in] C      ln(zref/z0)
 * @param[in] zeta   z/L
 * @param[in] umm    wind without w*, floored [m/s]
 * @param[in] kappa  von Karman constant
 * @param[in] tm     potential temperature at zref [K]
 * @param[in] tvm    virtual potential temperature at zref [K]
 * @param[in] qvm    mixing ratio at zref [kg/kg]
 * @param[in] t_surf surface potential temperature [K]
 * @param[in] dqv    mixing ratio at zref less the surface's [kg/kg]
 * @param[in] pblh   boundary layer height [m]
 * @param[in] qflux_given moisture flux to use in place of the one from dqv, or nullptr
 */
AMREX_GPU_HOST_DEVICE
AMREX_FORCE_INLINE
amrex::Real
surface_temp_wstar (const similarity_funs& sfuns, amrex::Real C, amrex::Real zeta,
                    amrex::Real umm, amrex::Real kappa, amrex::Real tm, amrex::Real tvm,
                    amrex::Real qvm, amrex::Real t_surf, amrex::Real dqv, amrex::Real pblh,
                    const amrex::Real* qflux_given = nullptr)
{
    // NOTE: Thv flux is lagged, similar to WRF
    const amrex::Real psi_m = sfuns.calc_psi_m2(zeta);
    const amrex::Real psi_h = sfuns.calc_psi_h2(zeta);
    const amrex::Real ustar = kappa * umm / most_bracket(C, psi_m);
    const amrex::Real tstar = kappa * (tm - t_surf) / most_bracket(C, psi_h);
    const amrex::Real qflux = (qflux_given) ? *qflux_given :
                              -ustar * kappa * dqv / most_bracket(C, psi_h);
    const amrex::Real tflux = -ustar*tstar*(one + epsv*qvm) + epsv*tm*qflux;
    return calc_wstar(tflux, pblh, tvm);
}

/**
 * Adiabatic with constant roughness
 */
struct adiabatic
{
    /**
     * Construct adiabatic constant-roughness MOST data.
     *
     * @param[in] Tflux  prescribed heat flux
     * @param[in] Qvflux prescribed moisture flux
     */
    adiabatic (amrex::Real Tflux,
               amrex::Real Qvflux)
    {
        mdata.surf_temp_flux  = Tflux;
        mdata.surf_moist_flux = Qvflux;
    }

    /**
     * Iterate MOST state for one surface point.
     *
     * @par Calling sequence
     * i, j, k, max_iters, zref_arr, z0_arr, umm_arr, tm_arr, tvm_arr,
     * qvm_arr, u_star_arr, w_star_arr, t_star_arr, q_star_arr,
     * t_surf_arr, q_surf_arr, olen_arr, pblh_arr, Hwave_arr, Lwave_arr,
     * eta_arr.
     */
    AMREX_GPU_DEVICE
    AMREX_FORCE_INLINE
    void
    iterate_flux (const int& i,
                  const int& j,
                  const int& k,
                  const int& /*max_iters*/,
                  const amrex::Array4<const amrex::Real>& zref_arr,
                  const amrex::Array4<const amrex::Real>& z0_arr,
                  const amrex::Array4<const amrex::Real>& umm_arr,
                  const amrex::Array4<const amrex::Real>& /*tm_arr*/,
                  const amrex::Array4<const amrex::Real>& /*tvm_arr*/,
                  const amrex::Array4<const amrex::Real>& /*qvm_arr*/,
                  const amrex::Array4<amrex::Real>& u_star_arr,
                  const amrex::Array4<amrex::Real>& /*w_star_arr*/,
                  const amrex::Array4<amrex::Real>& t_star_arr,
                  const amrex::Array4<amrex::Real>& q_star_arr,
                  const amrex::Array4<amrex::Real>& /*t_surf_arr*/,
                  const amrex::Array4<amrex::Real>& /*q_surf_arr*/,
                  const amrex::Array4<amrex::Real>& olen_arr,
                  const amrex::Array4<amrex::Real>& /*pblh_arr*/,
                  const amrex::Array4<amrex::Real>& /*Hwave_arr*/,
                  const amrex::Array4<amrex::Real>& /*Lwave_arr*/,
                  const amrex::Array4<amrex::Real>& /*eta_arr*/) const
    {
        olen_arr(i,j,k)   = bogus_large_value;
        amrex::Real umm   = std::max(umm_arr(i,j,k), WSMIN);
        u_star_arr(i,j,k) = mdata.kappa * umm / most_bracket(std::log(zref_arr(i,j,k) / z0_arr(i,j,k)), zero);
        t_star_arr(i,j,k) = zero;
        q_star_arr(i,j,k) = zero;
    }

    /**
     * Take the similarity functions of the surface layer (most.stable_functions).
     *
     * @param[in] sf similarity functions
     */
    void set_similarity_funs (const similarity_funs& sf) { sfuns = sf; }

private:
    most_data mdata;
    similarity_funs sfuns;
    const amrex::Real WSMIN = most_min_wind_speed; // minimum wind speed
};


/**
 * Adiabatic with charnock roughness
 */
struct adiabatic_charnock
{
    /**
     * Construct adiabatic Charnock-roughness MOST data.
     *
     * @param[in] Tflux    prescribed heat flux
     * @param[in] Qvflux   prescribed moisture flux
     * @param[in] cnk_a    Charnock parameter
     * @param[in] cnk_visc whether to include viscous roughness
     */
    adiabatic_charnock (amrex::Real Tflux,
                        amrex::Real Qvflux,
                        amrex::Real cnk_a,
                        bool use_visc)
    {
        mdata.surf_temp_flux  = Tflux;
        mdata.surf_moist_flux = Qvflux;
        mdata.Cnk_a = cnk_a;
        mdata.visc  = use_visc;
    }

    /**
     * Iterate MOST state for one surface point.
     *
     * @par Calling sequence
     * i, j, k, max_iters, zref_arr, z0_arr, umm_arr, tm_arr, tvm_arr,
     * qvm_arr, u_star_arr, w_star_arr, t_star_arr, q_star_arr,
     * t_surf_arr, q_surf_arr, olen_arr, pblh_arr, Hwave_arr, Lwave_arr,
     * eta_arr.
     */
    AMREX_GPU_DEVICE
    AMREX_FORCE_INLINE
    void
    iterate_flux (const int& i,
                  const int& j,
                  const int& k,
                  const int& max_iters,
                  const amrex::Array4<const amrex::Real>& zref_arr,
                  const amrex::Array4<amrex::Real>& z0_arr,
                  const amrex::Array4<const amrex::Real>& umm_arr,
                  const amrex::Array4<const amrex::Real>& tm_arr,
                  const amrex::Array4<const amrex::Real>& /*tvm_arr*/,
                  const amrex::Array4<const amrex::Real>& /*qvm_arr*/,
                  const amrex::Array4<amrex::Real>& u_star_arr,
                  const amrex::Array4<amrex::Real>& /*w_star_arr*/,
                  const amrex::Array4<amrex::Real>& t_star_arr,
                  const amrex::Array4<amrex::Real>& q_star_arr,
                  const amrex::Array4<amrex::Real>& /*t_surf_arr*/,
                  const amrex::Array4<amrex::Real>& /*q_surf_arr*/,
                  const amrex::Array4<amrex::Real>& olen_arr,
                  const amrex::Array4<amrex::Real>& /*pblh_arr*/,
                  const amrex::Array4<amrex::Real>& /*Hwave_arr*/,
                  const amrex::Array4<amrex::Real>& /*Lwave_arr*/,
                  const amrex::Array4<amrex::Real>& /*eta_arr*/) const
    {
        amrex::Real ustar  = zero;
        amrex::Real zref   = zref_arr(i,j,k);
        amrex::Real z0     = z0_arr(i,j,k);
        amrex::Real z0_old = z0;
        amrex::Real psi_m  = zero;
        amrex::Real umm    = std::max(umm_arr(i,j,k), WSMIN);
        amrex::Real C      = std::log(zref / z0);

        // Fixed point iteration on roughness
        int iter_z = 0;
        do {
            // Transfer curr to old
            z0_old = z0;

            // Update
            C = std::log(zref / z0_old);
            ustar = mdata.kappa * umm / most_bracket(C, psi_m);
            if (mdata.Cnk_a > 0) {
                // NOTE: air_viscosity should take T and not Th!
                z0 = Charnock_roughness(ustar, mdata.Cnk_a,
                                        air_viscosity(tm_arr(i,j,k)), mdata.visc);
            } else {
                // NOTE: air_viscosity should take T and not Th!
                z0 = COARE3_roughness(zref, umm, ustar,
                                      air_viscosity(tm_arr(i,j,k)), mdata.visc);
            }

            ++iter_z;
        } while ( (std::abs(z0 - z0_old) > tol_z) && (iter_z <= max_iters) );
        AMREX_ALWAYS_ASSERT_WITH_MESSAGE(std::abs(z0 - z0_old) <= tol_z,
                                         "Maximum number of MOST roughness iterations reached.");
        C = std::log(zref / z0);

        // Populate the stored MOST arrays
        z0_arr(i,j,k)     = z0;
        olen_arr(i,j,k)   = bogus_large_value;
        u_star_arr(i,j,k) = mdata.kappa * umm / most_bracket(C, psi_m);
        t_star_arr(i,j,k) = zero;
        q_star_arr(i,j,k) = zero;
    }

    /**
     * Take the similarity functions of the surface layer (most.stable_functions).
     *
     * @param[in] sf similarity functions
     */
    void set_similarity_funs (const similarity_funs& sf) { sfuns = sf; }

private:
    most_data mdata;
    similarity_funs sfuns;
#ifdef AMREX_USE_FLOAT
    const amrex::Real tol_z = amrex::Real(1.0e-6);
#else
    const amrex::Real tol_z = amrex::Real(1.0e-10);
#endif
    const amrex::Real WSMIN = most_min_wind_speed; // minimum wind speed
};


/**
 * Adiabatic with modified charnock roughness
 */
struct adiabatic_mod_charnock
{
    /**
     * Construct adiabatic modified-Charnock MOST data.
     *
     * @param[in] Tflux  prescribed heat flux
     * @param[in] Qvflux prescribed moisture flux
     * @param[in] depth  water depth for modified Charnock roughness
     */
    adiabatic_mod_charnock (amrex::Real Tflux,
                            amrex::Real Qvflux,
                            amrex::Real depth,
                            bool use_visc)
    {
        mdata.surf_temp_flux  = Tflux;
        mdata.surf_moist_flux = Qvflux;
        mdata.Cnk_d = depth;
        mdata.Cnk_b = mdata.Cnk_b1 * std::log(mdata.Cnk_b2 / mdata.Cnk_d);
        mdata.visc  = use_visc;
    }

    /**
     * Iterate MOST state for one surface point.
     *
     * @par Calling sequence
     * i, j, k, max_iters, zref_arr, z0_arr, umm_arr, tm_arr, tvm_arr,
     * qvm_arr, u_star_arr, w_star_arr, t_star_arr, q_star_arr,
     * t_surf_arr, q_surf_arr, olen_arr, pblh_arr, Hwave_arr, Lwave_arr,
     * eta_arr.
     */
    AMREX_GPU_DEVICE
    AMREX_FORCE_INLINE
    void
    iterate_flux (const int& i,
                  const int& j,
                  const int& k,
                  const int& max_iters,
                  const amrex::Array4<const amrex::Real>& zref_arr,
                  const amrex::Array4<amrex::Real>& z0_arr,
                  const amrex::Array4<const amrex::Real>& umm_arr,
                  const amrex::Array4<const amrex::Real>& /*tm_arr*/,
                  const amrex::Array4<const amrex::Real>& /*tvm_arr*/,
                  const amrex::Array4<const amrex::Real>& /*qvm_arr*/,
                  const amrex::Array4<amrex::Real>& u_star_arr,
                  const amrex::Array4<amrex::Real>& /*w_star_arr*/,
                  const amrex::Array4<amrex::Real>& t_star_arr,
                  const amrex::Array4<amrex::Real>& q_star_arr,
                  const amrex::Array4<amrex::Real>& /*t_surf_arr*/,
                  const amrex::Array4<amrex::Real>& /*q_surf_arr*/,
                  const amrex::Array4<amrex::Real>& olen_arr,
                  const amrex::Array4<amrex::Real>& /*pblh_arr*/,
                  const amrex::Array4<amrex::Real>& /*Hwave_arr*/,
                  const amrex::Array4<amrex::Real>& /*Lwave_arr*/,
                  const amrex::Array4<amrex::Real>& /*eta_arr*/) const
    {
        amrex::Real ustar  = zero;
        amrex::Real zref   = zref_arr(i,j,k);
        amrex::Real z0     = z0_arr(i,j,k);
        amrex::Real z0_old = z0;
        amrex::Real psi_m  = zero;
        amrex::Real umm    = std::max(umm_arr(i,j,k), WSMIN);
        amrex::Real C      = std::log(zref / z0);

        // Fixed point iteration on roughness
        int iter_z = 0;
        do {
            // Transfer curr to old
            z0_old = z0;

            // Update
            C = std::log(zref / z0_old);
            ustar = mdata.kappa * umm / most_bracket(C, psi_m);
            z0    = Mod_Charnock_roughness(ustar, mdata.Cnk_b);
            ++iter_z;
        } while ( (std::abs(z0 - z0_old) > tol_z) && (iter_z <= max_iters) );
        AMREX_ALWAYS_ASSERT_WITH_MESSAGE(std::abs(z0 - z0_old) <= tol_z,
                                         "Maximum number of MOST roughness iterations reached.");
        C = std::log(zref / z0);

        // Populate the stored MOST arrays
        z0_arr(i,j,k)     = z0;
        olen_arr(i,j,k)   = bogus_large_value;
        u_star_arr(i,j,k) = mdata.kappa * umm / most_bracket(C, psi_m);
        t_star_arr(i,j,k) = zero;
        q_star_arr(i,j,k) = zero;
    }

    /**
     * Take the similarity functions of the surface layer (most.stable_functions).
     *
     * @param[in] sf similarity functions
     */
    void set_similarity_funs (const similarity_funs& sf) { sfuns = sf; }

private:
    most_data mdata;
    similarity_funs sfuns;
#ifdef AMREX_USE_FLOAT
    const amrex::Real tol_z = amrex::Real(1.0e-6);
#else
    const amrex::Real tol_z = amrex::Real(1.0e-10);
#endif
    const amrex::Real WSMIN = most_min_wind_speed; // minimum wind speed
};


/**
 * Adiabatic with Donelan roughness
 */
struct adiabatic_donelan
{
    /**
     * Construct adiabatic Donelan-roughness MOST data.
     *
     * @param[in] Tflux  prescribed heat flux
     * @param[in] Qvflux prescribed moisture flux
     */
    adiabatic_donelan (amrex::Real Tflux,
                       amrex::Real Qvflux,
                       bool use_visc)
    {
        mdata.surf_temp_flux  = Tflux;
        mdata.surf_moist_flux = Qvflux;
        mdata.visc  = use_visc;
    }

    /**
     * Iterate MOST state for one surface point.
     *
     * @par Calling sequence
     * i, j, k, max_iters, zref_arr, z0_arr, umm_arr, tm_arr, tvm_arr,
     * qvm_arr, u_star_arr, w_star_arr, t_star_arr, q_star_arr,
     * t_surf_arr, q_surf_arr, olen_arr, pblh_arr, Hwave_arr, Lwave_arr,
     * eta_arr.
     */
    AMREX_GPU_DEVICE
    AMREX_FORCE_INLINE
    void
    iterate_flux (const int& i,
                  const int& j,
                  const int& k,
                  const int& max_iters,
                  const amrex::Array4<const amrex::Real>& zref_arr,
                  const amrex::Array4<amrex::Real>& z0_arr,
                  const amrex::Array4<const amrex::Real>& umm_arr,
                  const amrex::Array4<const amrex::Real>& tm_arr,
                  const amrex::Array4<const amrex::Real>& /*tvm_arr*/,
                  const amrex::Array4<const amrex::Real>& /*qvm_arr*/,
                  const amrex::Array4<amrex::Real>& u_star_arr,
                  const amrex::Array4<amrex::Real>& /*w_star_arr*/,
                  const amrex::Array4<amrex::Real>& t_star_arr,
                  const amrex::Array4<amrex::Real>& q_star_arr,
                  const amrex::Array4<amrex::Real>& /*t_surf_arr*/,
                  const amrex::Array4<amrex::Real>& /*q_surf_arr*/,
                  const amrex::Array4<amrex::Real>& olen_arr,
                  const amrex::Array4<amrex::Real>& /*pblh_arr*/,
                  const amrex::Array4<amrex::Real>& /*Hwave_arr*/,
                  const amrex::Array4<amrex::Real>& /*Lwave_arr*/,
                  const amrex::Array4<amrex::Real>& /*eta_arr*/) const
    {
        amrex::Real ustar  = zero;
        amrex::Real zref   = zref_arr(i,j,k);
        amrex::Real z0     = z0_arr(i,j,k);
        amrex::Real z0_old = z0;
        amrex::Real psi_m  = zero;
        amrex::Real umm    = std::max(umm_arr(i,j,k), WSMIN);
        amrex::Real C      = std::log(zref / z0);

        // Fixed point iteration on roughness
        int iter_z = 0;
        do {
            // Transfer curr to old
            z0_old = z0;

            // Update
            C = std::log(zref / z0_old);
            ustar = mdata.kappa * umm / most_bracket(C, psi_m);
            // NOTE: air_viscosity should take T and not Th!
            z0    = Donelan_roughness(ustar, air_viscosity(tm_arr(i,j,k)), mdata.visc);
            ++iter_z;
        } while ( (std::abs(z0 - z0_old) > tol_z) && (iter_z <= max_iters) );
        AMREX_ALWAYS_ASSERT_WITH_MESSAGE(std::abs(z0 - z0_old) <= tol_z,
                                         "Maximum number of MOST roughness iterations reached.");
        C = std::log(zref / z0);

        // Populate the stored MOST arrays
        z0_arr(i,j,k)     = z0;
        olen_arr(i,j,k)   = bogus_large_value;
        u_star_arr(i,j,k) = mdata.kappa * umm / most_bracket(C, psi_m);
        t_star_arr(i,j,k) = zero;
        q_star_arr(i,j,k) = zero;
    }

    /**
     * Take the similarity functions of the surface layer (most.stable_functions).
     *
     * @param[in] sf similarity functions
     */
    void set_similarity_funs (const similarity_funs& sf) { sfuns = sf; }

private:
    most_data mdata;
    similarity_funs sfuns;
#ifdef AMREX_USE_FLOAT
    const amrex::Real tol_z = amrex::Real(1.0e-6);
#else
    const amrex::Real tol_z = amrex::Real(1.0e-10);
#endif
    const amrex::Real WSMIN = most_min_wind_speed; // minimum wind speed
};


/**
 * Adiabatic with wave-coupled roughness
 */
struct adiabatic_wave_coupled
{
    /**
     * Construct adiabatic wave-coupled roughness MOST data.
     *
     * @param[in] Tflux  prescribed heat flux
     * @param[in] Qvflux prescribed moisture flux
     */
    adiabatic_wave_coupled (amrex::Real Tflux,
                            amrex::Real Qvflux,
                            bool use_visc)
    {
        mdata.surf_temp_flux  = Tflux;
        mdata.surf_moist_flux = Qvflux;
        mdata.visc  = use_visc;
    }

    /**
     * Iterate MOST state for one surface point.
     *
     * @par Calling sequence
     * i, j, k, max_iters, zref_arr, z0_arr, umm_arr, tm_arr, tvm_arr,
     * qvm_arr, u_star_arr, w_star_arr, t_star_arr, q_star_arr,
     * t_surf_arr, q_surf_arr, olen_arr, pblh_arr, Hwave_arr, Lwave_arr,
     * eta_arr.
     */
    AMREX_GPU_DEVICE
    AMREX_FORCE_INLINE
    void
    iterate_flux (const int& i,
                  const int& j,
                  const int& k,
                  const int& max_iters,
                  const amrex::Array4<const amrex::Real>& zref_arr,
                  const amrex::Array4<amrex::Real>& z0_arr,
                  const amrex::Array4<const amrex::Real>& umm_arr,
                  const amrex::Array4<const amrex::Real>& tm_arr,
                  const amrex::Array4<const amrex::Real>& /*tvm_arr*/,
                  const amrex::Array4<const amrex::Real>& /*qvm_arr*/,
                  const amrex::Array4<amrex::Real>& u_star_arr,
                  const amrex::Array4<amrex::Real>& /*w_star_arr*/,
                  const amrex::Array4<amrex::Real>& t_star_arr,
                  const amrex::Array4<amrex::Real>& q_star_arr,
                  const amrex::Array4<amrex::Real>& /*t_surf_arr*/,
                  const amrex::Array4<amrex::Real>& /*q_surf_arr*/,
                  const amrex::Array4<amrex::Real>& olen_arr,
                  const amrex::Array4<amrex::Real>& /*pblh_arr*/,
                  const amrex::Array4<amrex::Real>& Hwave_arr,
                  const amrex::Array4<amrex::Real>& Lwave_arr,
                  const amrex::Array4<amrex::Real>& /*eta_arr*/) const
    {
        amrex::Real ustar  = zero;
        amrex::Real zref   = zref_arr(i,j,k);
        amrex::Real z0     = z0_arr(i,j,k);
        amrex::Real z0_old = z0;
        amrex::Real psi_m  = zero;
        amrex::Real umm    = std::max(umm_arr(i,j,k), WSMIN);
        amrex::Real C      = std::log(zref / z0);

        // Fixed point iteration on roughness
        int iter_z = 0;
        do {
            // Transfer curr to old
            z0_old = z0;

            // Update
            C = std::log(zref / z0_old);
            ustar = mdata.kappa * umm / most_bracket(C, psi_m);
            // NOTE: air_viscosity should take T and not Th!
            z0    = WaveCoupled_roughness(Hwave_arr(i,j,k), Lwave_arr(i,j,k), eps, ustar,
                                          air_viscosity(tm_arr(i,j,k)), mdata.visc);
            ++iter_z;
        } while ( (std::abs(z0 - z0_old) > tol_z) && (iter_z <= max_iters) );
        AMREX_ALWAYS_ASSERT_WITH_MESSAGE(std::abs(z0 - z0_old) <= tol_z,
                                         "Maximum number of MOST roughness iterations reached.");
        C = std::log(zref / z0);

        // Populate the stored MOST arrays
        z0_arr(i,j,k)     = z0;
        olen_arr(i,j,k)   = bogus_large_value;
        u_star_arr(i,j,k) = mdata.kappa * umm / most_bracket(C, psi_m);
        t_star_arr(i,j,k) = zero;
        q_star_arr(i,j,k) = zero;
    }

    /**
     * Take the similarity functions of the surface layer (most.stable_functions).
     *
     * @param[in] sf similarity functions
     */
    void set_similarity_funs (const similarity_funs& sf) { sfuns = sf; }

private:
    most_data mdata;
    similarity_funs sfuns;
#ifdef AMREX_USE_FLOAT
    const amrex::Real tol_z = amrex::Real(1.0e-6);
#else
    const amrex::Real tol_z = amrex::Real(1.0e-10);
#endif
#ifdef AMREX_USE_FLOAT
    const amrex::Real eps = amrex::Real(1e-8);
#else
    const amrex::Real eps = amrex::Real(1e-15);
#endif
    const amrex::Real WSMIN  = most_min_wind_speed; // minimum wind speed
};


/**
 * Surface flux with constant roughness
 */
struct surface_flux
{
    /**
     * Construct specified-flux, constant-roughness MOST data.
     *
     * @param[in] Tflux      prescribed heat flux
     * @param[in] Qvflux     prescribed moisture flux
     * @param[in] cons_qflux whether the moisture flux is specified
     */
    surface_flux (amrex::Real Tflux,
                  amrex::Real Qvflux,
                  bool cons_qflux)
    {
        mdata.surf_temp_flux  = Tflux;
        mdata.surf_moist_flux = Qvflux;
        spec_qflux = cons_qflux;
    }

    /**
     * Iterate MOST state for one surface point.
     *
     * @par Calling sequence
     * i, j, k, max_iters, zref_arr, z0_arr, umm_arr, tm_arr, tvm_arr,
     * qvm_arr, u_star_arr, w_star_arr, t_star_arr, q_star_arr,
     * t_surf_arr, q_surf_arr, olen_arr, pblh_arr, Hwave_arr, Lwave_arr,
     * eta_arr.
     */
    AMREX_GPU_DEVICE
    AMREX_FORCE_INLINE
    void
    iterate_flux (const int& i,
                  const int& j,
                  const int& k,
                  const int& max_iters,
                  const amrex::Array4<const amrex::Real>& zref_arr,
                  const amrex::Array4<const amrex::Real>& z0_arr,
                  const amrex::Array4<const amrex::Real>& umm_arr,
                  const amrex::Array4<const amrex::Real>& tm_arr,
                  const amrex::Array4<const amrex::Real>& tvm_arr,
                  const amrex::Array4<const amrex::Real>& qvm_arr,
                  const amrex::Array4<amrex::Real>& u_star_arr,
                  const amrex::Array4<amrex::Real>& w_star_arr,
                  const amrex::Array4<amrex::Real>& t_star_arr,
                  const amrex::Array4<amrex::Real>& q_star_arr,
                  const amrex::Array4<amrex::Real>& t_surf_arr,
                  const amrex::Array4<amrex::Real>& q_surf_arr,
                  const amrex::Array4<amrex::Real>& olen_arr,
                  const amrex::Array4<amrex::Real>& pblh_arr,
                  const amrex::Array4<amrex::Real>& /*Hwave_arr*/,
                  const amrex::Array4<amrex::Real>& /*Lwave_arr*/,
                  const amrex::Array4<amrex::Real>& /*eta_arr*/) const
    {
        int iter = 0;
        amrex::Real ustar = zero;
        amrex::Real wstar = zero;
        amrex::Real tflux = zero;
        amrex::Real qflux = zero;
        amrex::Real zeta  = zero;
        amrex::Real psi_m = zero;
        amrex::Real psi_h = zero;
        amrex::Real Olen  = zero;
        amrex::Real zref  = zref_arr(i,j,k);
        amrex::Real C     = std::log(zref / z0_arr(i,j,k));
        amrex::Real zeta_fold = sfuns.calc_zeta_fold(C);
        bool at_fold = false;
        amrex::Real umm   = std::max(umm_arr(i,j,k), WSMIN);
        if (u_star_arr(i,j,k) == bogus_large_value) {
            u_star_arr(i,j,k) = mdata.kappa * umm / most_bracket(C, zero);
        } else {
            Olen  = olen_arr(i,j,k);
            zeta  = most_clamp_zeta(zref / Olen, zeta_fold, at_fold);
            psi_m = sfuns.calc_psi_m(zeta);
            psi_h = sfuns.calc_psi_h(zeta);
        }
        most_aitken accel;
        do {
            ustar = u_star_arr(i,j,k);
            qflux = (spec_qflux) ? mdata.surf_moist_flux :
                                 -(qvm_arr(i,j,k) - q_surf_arr(i,j,k)) * ustar * mdata.kappa /
                                  most_bracket(C, psi_h); // <w'Qv'>
            tflux = mdata.surf_temp_flux*(one + epsv*qvm_arr(i,j,k)) + qflux*epsv*tm_arr(i,j,k);
            if (w_star_arr) {
                // update w* and Umagmean
                w_star_arr(i,j,k) = calc_wstar(tflux, pblh_arr(i,j,k), tvm_arr(i,j,k));
                wstar = mdata.Bjr_beta * w_star_arr(i,j,k);
                amrex::Real umm_new = std::sqrt(umm_arr(i,j,k)*umm_arr(i,j,k) + wstar*wstar);
                umm = (one - alpha) * umm + alpha * umm_new;
                umm = std::max(umm, WSMIN);
            }
            amrex::Real ustar_floor = amrex::max(ustar, USTARMIN);
            Olen  = -ustar_floor * ustar_floor * ustar_floor * tvm_arr(i,j,k) /
                    (mdata.kappa * mdata.gravity * tflux);
            // Stable side bounded at the fold, where the prescribed flux stops having a solution
            zeta  = most_clamp_zeta(zref / Olen, zeta_fold, at_fold);
            psi_m = sfuns.calc_psi_m(zeta);
            psi_h = sfuns.calc_psi_h(zeta);
            {
                amrex::Real ustar_new = mdata.kappa * umm / most_bracket(C, psi_m);
                u_star_arr(i,j,k) = (one - alpha) * ustar + alpha * ustar_new;
            }
            ++iter;
            u_star_arr(i,j,k) = accel.update(u_star_arr(i,j,k), iter);
        } while ((accel.extrapolated || std::abs(u_star_arr(i,j,k) - ustar) > tol) &&
                 iter <= max_iters);
        AMREX_ALWAYS_ASSERT_WITH_MESSAGE(!accel.extrapolated &&
                                         std::abs(u_star_arr(i,j,k) - ustar) <= tol,
                                         "Maximum number of MOST iterations reached.");

        // Populate the stored MOST arrays; below the fold, apply the flux the wind can carry
        most_flux_outputs(mdata, spec_qflux, at_fold, zeta_fold, C, psi_h, u_star_arr(i,j,k), zref,
                          tm_arr(i,j,k), tvm_arr(i,j,k), qvm_arr(i,j,k), qflux, Olen,
                          t_surf_arr(i,j,k), t_star_arr(i,j,k), q_surf_arr(i,j,k), q_star_arr(i,j,k));
        olen_arr(i,j,k)   = Olen;
    }

    /**
     * Take the similarity functions of the surface layer (most.stable_functions).
     *
     * @param[in] sf similarity functions
     */
    void set_similarity_funs (const similarity_funs& sf) { sfuns = sf; }

private:
    most_data mdata;
    bool spec_qflux;
    similarity_funs sfuns;
    const amrex::Real tol = amrex::Real(1.0e-5);
    const amrex::Real WSMIN = most_min_wind_speed; // minimum wind speed
    const amrex::Real USTARMIN = most_min_ustar; // minimum friction velocity
    const amrex::Real alpha = amrex::Real(0.5); // under-relaxation factor for umm/u* iteration
};


/**
 * Surface flux with charnock roughness
 */
struct surface_flux_charnock
{
    /**
     * Construct specified-flux, Charnock-roughness MOST data.
     *
     * @param[in] Tflux    prescribed heat flux
     * @param[in] Qvflux   prescribed moisture flux
     * @param[in] cnk_a    Charnock parameter
     * @param[in] cnk_visc whether to include viscous roughness
     * @param[in] cons_qflux whether the moisture flux is specified
     */
    surface_flux_charnock (amrex::Real Tflux,
                           amrex::Real Qvflux,
                           amrex::Real cnk_a,
                           bool use_visc,
                           bool cons_qflux)
    {
        mdata.surf_temp_flux  = Tflux;
        mdata.surf_moist_flux = Qvflux;
        mdata.Cnk_a = cnk_a;
        mdata.visc  = use_visc;
        spec_qflux  = cons_qflux;
    }

    /**
     * Iterate MOST state for one surface point.
     *
     * @par Calling sequence
     * i, j, k, max_iters, zref_arr, z0_arr, umm_arr, tm_arr, tvm_arr,
     * qvm_arr, u_star_arr, w_star_arr, t_star_arr, q_star_arr,
     * t_surf_arr, q_surf_arr, olen_arr, pblh_arr, Hwave_arr, Lwave_arr,
     * eta_arr.
     */
    AMREX_GPU_DEVICE
    AMREX_FORCE_INLINE
    void
    iterate_flux (const int& i,
                  const int& j,
                  const int& k,
                  const int& max_iters,
                  const amrex::Array4<const amrex::Real>& zref_arr,
                  const amrex::Array4<amrex::Real>& z0_arr,
                  const amrex::Array4<const amrex::Real>& umm_arr,
                  const amrex::Array4<const amrex::Real>& tm_arr,
                  const amrex::Array4<const amrex::Real>& tvm_arr,
                  const amrex::Array4<const amrex::Real>& qvm_arr,
                  const amrex::Array4<amrex::Real>& u_star_arr,
                  const amrex::Array4<amrex::Real>& w_star_arr,
                  const amrex::Array4<amrex::Real>& t_star_arr,
                  const amrex::Array4<amrex::Real>& q_star_arr,
                  const amrex::Array4<amrex::Real>& t_surf_arr,
                  const amrex::Array4<amrex::Real>& q_surf_arr,
                  const amrex::Array4<amrex::Real>& olen_arr,
                  const amrex::Array4<amrex::Real>& pblh_arr,
                  const amrex::Array4<amrex::Real>& /*Hwave_arr*/,
                  const amrex::Array4<amrex::Real>& /*Lwave_arr*/,
                  const amrex::Array4<amrex::Real>& /*eta_arr*/) const
    {
        int iter = 0;
        amrex::Real ustar = zero;
        amrex::Real wstar = zero;
        amrex::Real tflux = zero;
        amrex::Real qflux = zero;
        amrex::Real z0    = zero;
        amrex::Real zeta  = zero;
        amrex::Real psi_m = zero;
        amrex::Real psi_h = zero;
        amrex::Real Olen  = zero;
        amrex::Real zref  = zref_arr(i,j,k);
        amrex::Real C     = std::log(zref / z0_arr(i,j,k));
        amrex::Real zeta_fold = sfuns.calc_zeta_fold(C);
        bool at_fold = false;
        amrex::Real umm   = std::max(umm_arr(i,j,k), WSMIN);
        if (u_star_arr(i,j,k) == bogus_large_value) {
            u_star_arr(i,j,k) = mdata.kappa * umm / most_bracket(C, zero);
        } else {
            Olen  = olen_arr(i,j,k);
            zeta  = most_clamp_zeta(zref / Olen, zeta_fold, at_fold);
            psi_m = sfuns.calc_psi_m(zeta);
            psi_h = sfuns.calc_psi_h(zeta);
        }
        most_aitken accel;
        do {
            ustar = u_star_arr(i,j,k);
            if (mdata.Cnk_a > 0) {
                // NOTE: air_viscosity should take T and not Th!
                z0 = Charnock_roughness(ustar, mdata.Cnk_a,
                                        air_viscosity(tm_arr(i,j,k)), mdata.visc);
            } else {
                // NOTE: air_viscosity should take T and not Th!
                z0 = COARE3_roughness(zref, umm, ustar,
                                      air_viscosity(tm_arr(i,j,k)), mdata.visc);
            }
            C         = std::log(zref / z0);
            zeta_fold = sfuns.calc_zeta_fold(C);
            qflux = (spec_qflux) ? mdata.surf_moist_flux :
                                 -(qvm_arr(i,j,k) - q_surf_arr(i,j,k)) * ustar * mdata.kappa /
                                  most_bracket(C, psi_h); // <w'Qv'>
            tflux = mdata.surf_temp_flux*(one + epsv*qvm_arr(i,j,k)) + qflux*epsv*tm_arr(i,j,k);
            if (w_star_arr) {
                // update w* and Umagmean
                w_star_arr(i,j,k) = calc_wstar(tflux, pblh_arr(i,j,k), tvm_arr(i,j,k));
                wstar = mdata.Bjr_beta * w_star_arr(i,j,k);
                umm = std::sqrt(umm_arr(i,j,k)*umm_arr(i,j,k) + wstar*wstar);
                umm = std::max(umm, WSMIN);
            }
            Olen  = -ustar * ustar * ustar * tvm_arr(i,j,k) / (mdata.kappa * mdata.gravity * tflux);
            // Stable side bounded at the fold, where the prescribed flux stops having a solution
            zeta  = most_clamp_zeta(zref / Olen, zeta_fold, at_fold);
            psi_m = sfuns.calc_psi_m(zeta);
            psi_h = sfuns.calc_psi_h(zeta);
            {
                amrex::Real ustar_new = mdata.kappa * umm / most_bracket(C, psi_m);
                u_star_arr(i,j,k) = (one - alpha) * ustar + alpha * ustar_new;
            }
            ++iter;
            u_star_arr(i,j,k) = accel.update(u_star_arr(i,j,k), iter);
        } while ((accel.extrapolated || std::abs(u_star_arr(i,j,k) - ustar) > tol) &&
                 iter <= max_iters);
        AMREX_ALWAYS_ASSERT_WITH_MESSAGE(!accel.extrapolated &&
                                         std::abs(u_star_arr(i,j,k) - ustar) <= tol,
                                         "Maximum number of MOST iterations reached.");

        // Populate the stored MOST arrays; below the fold, apply the flux the wind can carry
        z0_arr(i,j,k)     = z0;
        most_flux_outputs(mdata, spec_qflux, at_fold, zeta_fold, C, psi_h, u_star_arr(i,j,k), zref,
                          tm_arr(i,j,k), tvm_arr(i,j,k), qvm_arr(i,j,k), qflux, Olen,
                          t_surf_arr(i,j,k), t_star_arr(i,j,k), q_surf_arr(i,j,k), q_star_arr(i,j,k));
        olen_arr(i,j,k)   = Olen;
    }

    /**
     * Take the similarity functions of the surface layer (most.stable_functions).
     *
     * @param[in] sf similarity functions
     */
    void set_similarity_funs (const similarity_funs& sf) { sfuns = sf; }

private:
    most_data mdata;
    bool spec_qflux;
    similarity_funs sfuns;
    const amrex::Real tol = amrex::Real(1.0e-5);
    const amrex::Real alpha = amrex::Real(0.5); // under-relaxation factor for the u* iteration
    const amrex::Real WSMIN = most_min_wind_speed; // minimum wind speed
};


/**
 * Surface flux with modified charnock roughness
 */
struct surface_flux_mod_charnock
{
    /**
     * Construct specified-flux, modified-Charnock MOST data.
     *
     * @param[in] Tflux      prescribed heat flux
     * @param[in] Qvflux     prescribed moisture flux
     * @param[in] depth      water depth for modified Charnock roughness
     * @param[in] cons_qflux whether the moisture flux is specified
     */
    surface_flux_mod_charnock (amrex::Real Tflux,
                               amrex::Real Qvflux,
                               amrex::Real depth,
                               bool use_visc,
                               bool cons_qflux)
    {
        mdata.surf_temp_flux  = Tflux;
        mdata.surf_moist_flux = Qvflux;
        mdata.Cnk_d = depth;
        mdata.visc  = use_visc;
        mdata.Cnk_b = mdata.Cnk_b1 * std::log(mdata.Cnk_b2 / mdata.Cnk_d);
        spec_qflux  = cons_qflux;
    }

    /**
     * Iterate MOST state for one surface point.
     *
     * @par Calling sequence
     * i, j, k, max_iters, zref_arr, z0_arr, umm_arr, tm_arr, tvm_arr,
     * qvm_arr, u_star_arr, w_star_arr, t_star_arr, q_star_arr,
     * t_surf_arr, q_surf_arr, olen_arr, pblh_arr, Hwave_arr, Lwave_arr,
     * eta_arr.
     */
    AMREX_GPU_DEVICE
    AMREX_FORCE_INLINE
    void
    iterate_flux (const int& i,
                  const int& j,
                  const int& k,
                  const int& max_iters,
                  const amrex::Array4<const amrex::Real>& zref_arr,
                  const amrex::Array4<amrex::Real>& z0_arr,
                  const amrex::Array4<const amrex::Real>& umm_arr,
                  const amrex::Array4<const amrex::Real>& tm_arr,
                  const amrex::Array4<const amrex::Real>& tvm_arr,
                  const amrex::Array4<const amrex::Real>& qvm_arr,
                  const amrex::Array4<amrex::Real>& u_star_arr,
                  const amrex::Array4<amrex::Real>& w_star_arr,
                  const amrex::Array4<amrex::Real>& t_star_arr,
                  const amrex::Array4<amrex::Real>& q_star_arr,
                  const amrex::Array4<amrex::Real>& t_surf_arr,
                  const amrex::Array4<amrex::Real>& q_surf_arr,
                  const amrex::Array4<amrex::Real>& olen_arr,
                  const amrex::Array4<amrex::Real>& pblh_arr,
                  const amrex::Array4<amrex::Real>& /*Hwave_arr*/,
                  const amrex::Array4<amrex::Real>& /*Lwave_arr*/,
                  const amrex::Array4<amrex::Real>& /*eta_arr*/) const
    {
        int iter = 0;
        amrex::Real ustar = zero;
        amrex::Real wstar = zero;
        amrex::Real tflux = zero;
        amrex::Real qflux = zero;
        amrex::Real z0    = zero;
        amrex::Real zeta  = zero;
        amrex::Real psi_m = zero;
        amrex::Real psi_h = zero;
        amrex::Real Olen  = zero;
        amrex::Real zref  = zref_arr(i,j,k);
        amrex::Real C     = std::log(zref / z0_arr(i,j,k));
        amrex::Real zeta_fold = sfuns.calc_zeta_fold(C);
        bool at_fold = false;
        amrex::Real umm   = std::max(umm_arr(i,j,k), WSMIN);
        if (u_star_arr(i,j,k) == bogus_large_value) {
            u_star_arr(i,j,k) = mdata.kappa * umm / most_bracket(C, zero);
        } else {
            Olen  = olen_arr(i,j,k);
            zeta  = most_clamp_zeta(zref / Olen, zeta_fold, at_fold);
            psi_m = sfuns.calc_psi_m(zeta);
            psi_h = sfuns.calc_psi_h(zeta);
        }
        most_aitken accel;
        do {
            ustar = u_star_arr(i,j,k);
            z0    = Mod_Charnock_roughness(ustar, mdata.Cnk_b);
            C         = std::log(zref / z0);
            zeta_fold = sfuns.calc_zeta_fold(C);
            qflux = (spec_qflux) ? mdata.surf_moist_flux :
                                 -(qvm_arr(i,j,k) - q_surf_arr(i,j,k)) * ustar * mdata.kappa /
                                  most_bracket(C, psi_h); // <w'Qv'>
            tflux = mdata.surf_temp_flux*(one + epsv*qvm_arr(i,j,k)) + qflux*epsv*tm_arr(i,j,k);
            if (w_star_arr) {
                // update w* and Umagmean
                w_star_arr(i,j,k) = calc_wstar(tflux, pblh_arr(i,j,k), tvm_arr(i,j,k));
                wstar = mdata.Bjr_beta * w_star_arr(i,j,k);
                umm = std::sqrt(umm_arr(i,j,k)*umm_arr(i,j,k) + wstar*wstar);
                umm = std::max(umm, WSMIN);
            }
            Olen  = -ustar * ustar * ustar * tvm_arr(i,j,k) / (mdata.kappa * mdata.gravity * tflux);
            // Stable side bounded at the fold, where the prescribed flux stops having a solution
            zeta  = most_clamp_zeta(zref / Olen, zeta_fold, at_fold);
            psi_m = sfuns.calc_psi_m(zeta);
            psi_h = sfuns.calc_psi_h(zeta);
            {
                amrex::Real ustar_new = mdata.kappa * umm / most_bracket(C, psi_m);
                u_star_arr(i,j,k) = (one - alpha) * ustar + alpha * ustar_new;
            }
            ++iter;
            u_star_arr(i,j,k) = accel.update(u_star_arr(i,j,k), iter);
        } while ((accel.extrapolated || std::abs(u_star_arr(i,j,k) - ustar) > tol) &&
                 iter <= max_iters);
        AMREX_ALWAYS_ASSERT_WITH_MESSAGE(!accel.extrapolated &&
                                         std::abs(u_star_arr(i,j,k) - ustar) <= tol,
                                         "Maximum number of MOST iterations reached.");

        // Populate the stored MOST arrays; below the fold, apply the flux the wind can carry
        z0_arr(i,j,k)     = z0;
        most_flux_outputs(mdata, spec_qflux, at_fold, zeta_fold, C, psi_h, u_star_arr(i,j,k), zref,
                          tm_arr(i,j,k), tvm_arr(i,j,k), qvm_arr(i,j,k), qflux, Olen,
                          t_surf_arr(i,j,k), t_star_arr(i,j,k), q_surf_arr(i,j,k), q_star_arr(i,j,k));
        olen_arr(i,j,k)   = Olen;
    }

    /**
     * Take the similarity functions of the surface layer (most.stable_functions).
     *
     * @param[in] sf similarity functions
     */
    void set_similarity_funs (const similarity_funs& sf) { sfuns = sf; }

private:
    most_data mdata;
    bool spec_qflux;
    similarity_funs sfuns;
    const amrex::Real tol = amrex::Real(1.0e-5);
    const amrex::Real alpha = amrex::Real(0.5); // under-relaxation factor for the u* iteration
    const amrex::Real WSMIN = most_min_wind_speed; // minimum wind speed
};


/**
 * Surface flux with donelan roughness
 */
struct surface_flux_donelan
{
    /**
     * Construct specified-flux, Donelan-roughness MOST data.
     *
     * @param[in] Tflux      prescribed heat flux
     * @param[in] Qvflux     prescribed moisture flux
     * @param[in] cons_qflux whether the moisture flux is specified
     */
    surface_flux_donelan (amrex::Real Tflux,
                          amrex::Real Qvflux,
                          bool use_visc,
                          bool cons_qflux)
    {
        mdata.surf_temp_flux  = Tflux;
        mdata.surf_moist_flux = Qvflux;
        mdata.visc = use_visc;
        spec_qflux = cons_qflux;
    }

    /**
     * Iterate MOST state for one surface point.
     *
     * @par Calling sequence
     * i, j, k, max_iters, zref_arr, z0_arr, umm_arr, tm_arr, tvm_arr,
     * qvm_arr, u_star_arr, w_star_arr, t_star_arr, q_star_arr,
     * t_surf_arr, q_surf_arr, olen_arr, pblh_arr, Hwave_arr, Lwave_arr,
     * eta_arr.
     */
    AMREX_GPU_DEVICE
    AMREX_FORCE_INLINE
    void
    iterate_flux (const int& i,
                  const int& j,
                  const int& k,
                  const int& max_iters,
                  const amrex::Array4<const amrex::Real>& zref_arr,
                  const amrex::Array4<amrex::Real>& z0_arr,
                  const amrex::Array4<const amrex::Real>& umm_arr,
                  const amrex::Array4<const amrex::Real>& tm_arr,
                  const amrex::Array4<const amrex::Real>& tvm_arr,
                  const amrex::Array4<const amrex::Real>& qvm_arr,
                  const amrex::Array4<amrex::Real>& u_star_arr,
                  const amrex::Array4<amrex::Real>& w_star_arr,
                  const amrex::Array4<amrex::Real>& t_star_arr,
                  const amrex::Array4<amrex::Real>& q_star_arr,
                  const amrex::Array4<amrex::Real>& t_surf_arr,
                  const amrex::Array4<amrex::Real>& q_surf_arr,
                  const amrex::Array4<amrex::Real>& olen_arr,
                  const amrex::Array4<amrex::Real>& pblh_arr,
                  const amrex::Array4<amrex::Real>& /*Hwave_arr*/,
                  const amrex::Array4<amrex::Real>& /*Lwave_arr*/,
                  const amrex::Array4<amrex::Real>& /*eta_arr*/) const
    {
        int iter = 0;
        amrex::Real ustar = zero;
        amrex::Real wstar = zero;
        amrex::Real tflux = zero;
        amrex::Real qflux = zero;
        amrex::Real z0    = zero;
        amrex::Real zeta  = zero;
        amrex::Real psi_m = zero;
        amrex::Real psi_h = zero;
        amrex::Real Olen  = zero;
        amrex::Real zref  = zref_arr(i,j,k);
        amrex::Real C     = std::log(zref / z0_arr(i,j,k));
        amrex::Real zeta_fold = sfuns.calc_zeta_fold(C);
        bool at_fold = false;
        amrex::Real umm   = std::max(umm_arr(i,j,k), WSMIN);
        if (u_star_arr(i,j,k) == bogus_large_value) {
            u_star_arr(i,j,k) = mdata.kappa * umm / most_bracket(C, zero);
        } else {
            Olen  = olen_arr(i,j,k);
            zeta  = most_clamp_zeta(zref / Olen, zeta_fold, at_fold);
            psi_m = sfuns.calc_psi_m(zeta);
            psi_h = sfuns.calc_psi_h(zeta);
        }
        most_aitken accel;
        do {
            ustar = u_star_arr(i,j,k);
            // NOTE: air_viscosity should take T and not Th!
            z0    = Donelan_roughness(ustar, air_viscosity(tm_arr(i,j,k)), mdata.visc);
            C         = std::log(zref / z0);
            zeta_fold = sfuns.calc_zeta_fold(C);
            qflux = (spec_qflux) ? mdata.surf_moist_flux :
                                 -(qvm_arr(i,j,k) - q_surf_arr(i,j,k)) * ustar * mdata.kappa /
                                  most_bracket(C, psi_h); // <w'Qv'>
            tflux = mdata.surf_temp_flux*(one + epsv*qvm_arr(i,j,k)) + qflux*epsv*tm_arr(i,j,k);
            if (w_star_arr) {
                // update w* and Umagmean
                w_star_arr(i,j,k) = calc_wstar(tflux, pblh_arr(i,j,k), tvm_arr(i,j,k));
                wstar = mdata.Bjr_beta * w_star_arr(i,j,k);
                umm = std::sqrt(umm_arr(i,j,k)*umm_arr(i,j,k) + wstar*wstar);
                umm = std::max(umm, WSMIN);
            }
            Olen  = -ustar * ustar * ustar * tvm_arr(i,j,k) / (mdata.kappa * mdata.gravity * tflux);
            // Stable side bounded at the fold, where the prescribed flux stops having a solution
            zeta  = most_clamp_zeta(zref / Olen, zeta_fold, at_fold);
            psi_m = sfuns.calc_psi_m(zeta);
            psi_h = sfuns.calc_psi_h(zeta);
            {
                amrex::Real ustar_new = mdata.kappa * umm / most_bracket(C, psi_m);
                u_star_arr(i,j,k) = (one - alpha) * ustar + alpha * ustar_new;
            }
            ++iter;
            u_star_arr(i,j,k) = accel.update(u_star_arr(i,j,k), iter);
        } while ((accel.extrapolated || std::abs(u_star_arr(i,j,k) - ustar) > tol) &&
                 iter <= max_iters);
        AMREX_ALWAYS_ASSERT_WITH_MESSAGE(!accel.extrapolated &&
                                         std::abs(u_star_arr(i,j,k) - ustar) <= tol,
                                         "Maximum number of MOST iterations reached.");

        // Populate the stored MOST arrays; below the fold, apply the flux the wind can carry
        z0_arr(i,j,k)     = z0;
        most_flux_outputs(mdata, spec_qflux, at_fold, zeta_fold, C, psi_h, u_star_arr(i,j,k), zref,
                          tm_arr(i,j,k), tvm_arr(i,j,k), qvm_arr(i,j,k), qflux, Olen,
                          t_surf_arr(i,j,k), t_star_arr(i,j,k), q_surf_arr(i,j,k), q_star_arr(i,j,k));
        olen_arr(i,j,k)   = Olen;
    }

    /**
     * Take the similarity functions of the surface layer (most.stable_functions).
     *
     * @param[in] sf similarity functions
     */
    void set_similarity_funs (const similarity_funs& sf) { sfuns = sf; }

private:
    most_data mdata;
    bool spec_qflux;
    similarity_funs sfuns;
    const amrex::Real tol = amrex::Real(1.0e-5);
    const amrex::Real alpha = amrex::Real(0.5); // under-relaxation factor for the u* iteration
    const amrex::Real WSMIN = most_min_wind_speed; // minimum wind speed
};


/**
 * Surface flux with wave-coupled roughness
 */
struct surface_flux_wave_coupled
{
    /**
     * Construct specified-flux, wave-coupled roughness MOST data.
     *
     * @param[in] Tflux      prescribed heat flux
     * @param[in] Qvflux     prescribed moisture flux
     * @param[in] cons_qflux whether the moisture flux is specified
     */
    surface_flux_wave_coupled (amrex::Real Tflux,
                               amrex::Real Qvflux,
                               bool use_visc,
                               bool cons_qflux)
    {
        mdata.surf_temp_flux  = Tflux;
        mdata.surf_moist_flux = Qvflux;
        mdata.visc = use_visc;
        spec_qflux = cons_qflux;
    }

    /**
     * Iterate MOST state for one surface point.
     *
     * @par Calling sequence
     * i, j, k, max_iters, zref_arr, z0_arr, umm_arr, tm_arr, tvm_arr,
     * qvm_arr, u_star_arr, w_star_arr, t_star_arr, q_star_arr,
     * t_surf_arr, q_surf_arr, olen_arr, pblh_arr, Hwave_arr, Lwave_arr,
     * eta_arr.
     */
    AMREX_GPU_DEVICE
    AMREX_FORCE_INLINE
    void
    iterate_flux (const int& i,
                  const int& j,
                  const int& k,
                  const int& max_iters,
                  const amrex::Array4<const amrex::Real>& zref_arr,
                  const amrex::Array4<amrex::Real>& z0_arr,
                  const amrex::Array4<const amrex::Real>& umm_arr,
                  const amrex::Array4<const amrex::Real>& tm_arr,
                  const amrex::Array4<const amrex::Real>& tvm_arr,
                  const amrex::Array4<const amrex::Real>& qvm_arr,
                  const amrex::Array4<amrex::Real>& u_star_arr,
                  const amrex::Array4<amrex::Real>& w_star_arr,
                  const amrex::Array4<amrex::Real>& t_star_arr,
                  const amrex::Array4<amrex::Real>& q_star_arr,
                  const amrex::Array4<amrex::Real>& t_surf_arr,
                  const amrex::Array4<amrex::Real>& q_surf_arr,
                  const amrex::Array4<amrex::Real>& olen_arr,
                  const amrex::Array4<amrex::Real>& pblh_arr,
                  const amrex::Array4<amrex::Real>& Hwave_arr,
                  const amrex::Array4<amrex::Real>& Lwave_arr,
                  const amrex::Array4<amrex::Real>& /*eta_arr*/) const
    {
        int iter = 0;
        amrex::Real ustar = zero;
        amrex::Real wstar = zero;
        amrex::Real tflux = zero;
        amrex::Real qflux = zero;
        amrex::Real z0    = zero;
        amrex::Real zeta  = zero;
        amrex::Real psi_m = zero;
        amrex::Real psi_h = zero;
        amrex::Real Olen  = zero;
        amrex::Real zref  = zref_arr(i,j,k);
        amrex::Real C     = std::log(zref / z0_arr(i,j,k));
        amrex::Real zeta_fold = sfuns.calc_zeta_fold(C);
        bool at_fold = false;
        amrex::Real umm   = std::max(umm_arr(i,j,k), WSMIN);
        if (u_star_arr(i,j,k) == bogus_large_value) {
            u_star_arr(i,j,k) = mdata.kappa * umm / most_bracket(C, zero);
        } else {
            Olen  = olen_arr(i,j,k);
            zeta  = most_clamp_zeta(zref / Olen, zeta_fold, at_fold);
            psi_m = sfuns.calc_psi_m(zeta);
            psi_h = sfuns.calc_psi_h(zeta);
        }
        most_aitken accel;
        do {
            ustar = u_star_arr(i,j,k);
            // NOTE: air_viscosity should take T and not Th!
            z0    = WaveCoupled_roughness(Hwave_arr(i,j,k), Lwave_arr(i,j,k), eps, ustar,
                                          air_viscosity(tm_arr(i,j,k)), mdata.visc);
            C         = std::log(zref / z0);
            zeta_fold = sfuns.calc_zeta_fold(C);
            qflux = (spec_qflux) ? mdata.surf_moist_flux :
                                 -(qvm_arr(i,j,k) - q_surf_arr(i,j,k)) * ustar * mdata.kappa /
                                  most_bracket(C, psi_h); // <w'Qv'>
            tflux = mdata.surf_temp_flux*(one + epsv*qvm_arr(i,j,k)) + qflux*epsv*tm_arr(i,j,k);
            if (w_star_arr) {
                // update w* and Umagmean
                w_star_arr(i,j,k) = calc_wstar(tflux, pblh_arr(i,j,k), tvm_arr(i,j,k));
                wstar = mdata.Bjr_beta * w_star_arr(i,j,k);
                umm = std::sqrt(umm_arr(i,j,k)*umm_arr(i,j,k) + wstar*wstar);
                umm = std::max(umm, WSMIN);
            }
            Olen  = -ustar * ustar * ustar * tvm_arr(i,j,k) / (mdata.kappa * mdata.gravity * tflux);
            // Stable side bounded at the fold, where the prescribed flux stops having a solution
            zeta  = most_clamp_zeta(zref / Olen, zeta_fold, at_fold);
            psi_m = sfuns.calc_psi_m(zeta);
            psi_h = sfuns.calc_psi_h(zeta);
            {
                amrex::Real ustar_new = mdata.kappa * umm / most_bracket(C, psi_m);
                u_star_arr(i,j,k) = (one - alpha) * ustar + alpha * ustar_new;
            }
            ++iter;
            u_star_arr(i,j,k) = accel.update(u_star_arr(i,j,k), iter);
        } while ((accel.extrapolated || std::abs(u_star_arr(i,j,k) - ustar) > tol) &&
                 iter <= max_iters);
        AMREX_ALWAYS_ASSERT_WITH_MESSAGE(!accel.extrapolated &&
                                         std::abs(u_star_arr(i,j,k) - ustar) <= tol,
                                         "Maximum number of MOST iterations reached.");

        // Populate the stored MOST arrays; below the fold, apply the flux the wind can carry
        z0_arr(i,j,k)     = z0;
        most_flux_outputs(mdata, spec_qflux, at_fold, zeta_fold, C, psi_h, u_star_arr(i,j,k), zref,
                          tm_arr(i,j,k), tvm_arr(i,j,k), qvm_arr(i,j,k), qflux, Olen,
                          t_surf_arr(i,j,k), t_star_arr(i,j,k), q_surf_arr(i,j,k), q_star_arr(i,j,k));
        olen_arr(i,j,k)   = Olen;
    }

    /**
     * Take the similarity functions of the surface layer (most.stable_functions).
     *
     * @param[in] sf similarity functions
     */
    void set_similarity_funs (const similarity_funs& sf) { sfuns = sf; }

private:
    most_data mdata;
    bool spec_qflux;
    similarity_funs sfuns;
    const amrex::Real tol = amrex::Real(1.0e-5);
    const amrex::Real alpha = amrex::Real(0.5); // under-relaxation factor for the u* iteration
#ifdef AMREX_USE_FLOAT
    const amrex::Real eps = amrex::Real(1e-8);
#else
    const amrex::Real eps = amrex::Real(1e-15);
#endif
    const amrex::Real WSMIN  = most_min_wind_speed; // minimum wind speed
};


/**
 * Surface temperature with constant roughness
 */
struct surface_temp
{
    /**
     * Construct specified-temperature, constant-roughness MOST data.
     *
     * @param[in] Tflux       prescribed heat flux
     * @param[in] Qvflux      prescribed moisture flux
     * @param[in] cons_qflux  whether the moisture flux is specified
     * @param[in] face_dir    face direction (x,y,z)
     * @param[in] face_is_low face orientation (low or high face: 0 or 1)
     */
    surface_temp (amrex::Real Tflux,
                  amrex::Real Qvflux,
                  bool cons_qflux,
                  int face_dir,
                  bool face_is_low)
    {
        mdata.surf_temp_flux  = Tflux;
        mdata.surf_moist_flux = Qvflux;
        spec_qflux = cons_qflux;
        dir = face_dir;
        is_low = face_is_low;
    }

    /**
     * Iterate MOST state for one surface point.
     *
     * @par Calling sequence
     * i, j, k, max_iters, zref_arr, z0_arr, umm_arr, tm_arr, tvm_arr,
     * qvm_arr, u_star_arr, w_star_arr, t_star_arr, q_star_arr,
     * t_surf_arr, q_surf_arr, olen_arr, pblh_arr, Hwave_arr, Lwave_arr,
     * eta_arr.
     */
    AMREX_GPU_DEVICE
    AMREX_FORCE_INLINE
    void
    iterate_flux (const int& i,
                  const int& j,
                  const int& k,
                  const int& max_iters,
                  const amrex::Array4<const amrex::Real>& zref_arr,
                  const amrex::Array4<const amrex::Real>& z0_arr,
                  const amrex::Array4<const amrex::Real>& umm_arr,
                  const amrex::Array4<const amrex::Real>& tm_arr,
                  const amrex::Array4<const amrex::Real>& tvm_arr,
                  const amrex::Array4<const amrex::Real>& qvm_arr,
                  const amrex::Array4<amrex::Real>& u_star_arr,
                  const amrex::Array4<amrex::Real>& w_star_arr,
                  const amrex::Array4<amrex::Real>& t_star_arr,
                  const amrex::Array4<amrex::Real>& q_star_arr,
                  const amrex::Array4<amrex::Real>& t_surf_arr,
                  const amrex::Array4<amrex::Real>& q_surf_arr,
                  const amrex::Array4<amrex::Real>& olen_arr,
                  const amrex::Array4<amrex::Real>& pblh_arr,
                  const amrex::Array4<amrex::Real>& /*Hwave_arr*/,
                  const amrex::Array4<amrex::Real>& /*Lwave_arr*/,
                  const amrex::Array4<amrex::Real>& /*eta_arr*/) const
    {
        amrex::Real Rib      = zero;
        amrex::Real zeta     = zero;
        amrex::Real zeta_old = zero;
        amrex::Real psi_m    = zero;
        amrex::Real psi_h    = zero;
        amrex::Real CmPsim   = zero;
        amrex::Real CmPsih   = zero;
        amrex::Real zref     = zref_arr(i,j,k);
        amrex::Real z0       = z0_arr(i,j,k);
        // NOTE: umm here will be either mean x/y velocity if on a Z-face, x/z velocity if on a Y-face, or y/z velocity if on an X-face
        amrex::Real umm      = std::max(umm_arr(i,j,k), WSMIN);
        amrex::Real C        = std::log(zref / z0);

        // First iteration we assume neutral (L -> inf)
        if (u_star_arr(i,j,k) == bogus_large_value) { olen_arr(i,j,k) = amrex::Real(1.0e3); }
        zeta  = zref / olen_arr(i,j,k);

        amrex::Real t_surf   = t_surf_arr(i,j,k);
        amrex::Real t_mean   = tm_arr(i,j,k);

        // Water vapor in the atmosphere and at the surface
        const amrex::Real qv_a_raw = qvm_arr(i,j,k);
        const amrex::Real qv_s_raw = q_surf_arr(i,j,k);
        amrex::Real qv_s = surface_temp_buoyant_q_surf(qv_s_raw, qv_a_raw);
        amrex::Real qv_a = qv_a_raw;

        amrex::Real thv_s = t_surf_arr(i,j,k) * (one + epsv*qv_s);
        amrex::Real thv_a =     tm_arr(i,j,k) * (one + epsv*qv_a);

        if (dir == 2 && !is_low) {
            // On the hi-Z face, swap surf and mean values to force unstable condition
            thv_a = thv_s;
            thv_s = tm_arr(i,j,k) * (one + epsv*qv_a);
            t_mean = t_surf;
            t_surf = tm_arr(i,j,k);
            qv_a = qv_s;
            qv_s = qv_a_raw;
        }

        // update w* and Umagmean from Beljaars (1995)
        if (w_star_arr) {
            w_star_arr(i,j,k) = surface_temp_wstar(
                sfuns, C, zeta, umm, mdata.kappa, tm_arr(i,j,k), tvm_arr(i,j,k), qvm_arr(i,j,k),
                t_surf_arr(i,j,k), qv_a - qv_s, pblh_arr(i,j,k),
                spec_qflux ? &mdata.surf_moist_flux : nullptr);
            umm = surface_temp_wind(umm_arr(i,j,k), w_star_arr(i,j,k));
        }

        // Bulk Richardson number w/ moisture
        Rib = most_bulk_richardson(mdata.gravity, zref, t_mean, thv_a, thv_s, umm);

        // Fixed point iteration on zeta
        const amrex::Real zeta_start = zeta;
        int iter = 0;
        do {
            // Transfer curr to old
            zeta_old = zeta;

            // Stability functions
            psi_m = sfuns.calc_psi_m2(zeta_old);
            psi_h = sfuns.calc_psi_h2(zeta_old);

            // Limiting
            CmPsim = most_bracket(C, psi_m);
            CmPsih = most_bracket(C, psi_h);

            // Update with under relaxation
            zeta = (one - alpha) * zeta_old + alpha * Rib * CmPsim * CmPsim / CmPsih;

            ++iter;
        } while ( (std::abs(zeta - zeta_old) > tol) && (iter <= max_iters) );
        if (iter > max_iters ||
            !most_rib_zeta_is_root(sfuns, C, Rib, zeta, amrex::Real(10.0) * tol)) {
            // The relaxed iteration stalls, or stops where no root is near, where its residual
            // nearly touches zero (z0 comparable to zref); solve the same equation by bracketing
            zeta   = most_rib_zeta_bracketed(sfuns, C, Rib, zeta_start, tol);
            CmPsim = most_bracket(C, sfuns.calc_psi_m2(zeta));
            CmPsih = most_bracket(C, sfuns.calc_psi_h2(zeta));
        }

        // Populate the stored MOST arrays
        olen_arr(i,j,k)   = zref / zeta;
        u_star_arr(i,j,k) = mdata.kappa * umm / CmPsim;
        t_star_arr(i,j,k) = mdata.kappa * (t_mean - t_surf) / CmPsih;
        if (spec_qflux) {
            q_surf_arr(i,j,k) = mdata.surf_moist_flux * CmPsih /
                                (u_star_arr(i,j,k) * mdata.kappa) + qv_a_raw;
            q_star_arr(i,j,k) = -mdata.surf_moist_flux / u_star_arr(i,j,k);
        } else {
            // q_star follows the raw atmospheric/surface contrast.  The
            // existing high-z orientation reverses this contrast, matching
            // the corresponding thermodynamic and flux calculations above.
            const amrex::Real qv_delta = (dir == 2 && !is_low)
                ? (qv_s_raw - qv_a_raw)
                : (qv_a_raw - qv_s_raw);
            q_star_arr(i,j,k) = mdata.kappa * qv_delta / CmPsih;
        }
    }

    /**
     * Take the similarity functions of the surface layer (most.stable_functions).
     *
     * @param[in] sf similarity functions
     */
    void set_similarity_funs (const similarity_funs& sf) { sfuns = sf; }

private:
    most_data mdata;
    bool spec_qflux{false};
    similarity_funs sfuns;
    int dir; // coordinate direction (X,Y,Z)
    bool is_low = true; // whether this is on the low or hi side face

    const amrex::Real tol   = amrex::Real(1.0e-3);
    const amrex::Real alpha = myhalf;
    const amrex::Real WSMIN = most_min_wind_speed; // minimum wind speed
};


/**
 * Surface temperature with charnock roughness
 */
struct surface_temp_charnock
{
    /**
     * Construct specified-temperature, Charnock-roughness MOST data.
     *
     * @param[in] Tflux      prescribed heat flux
     * @param[in] Qvflux     prescribed moisture flux
     * @param[in] cnk_a      Charnock parameter
     * @param[in] cnk_visc   whether to include viscous roughness
     * @param[in] cons_qflux whether the moisture flux is specified
     */
    surface_temp_charnock (amrex::Real Tflux,
                           amrex::Real Qvflux,
                           amrex::Real cnk_a,
                           bool use_visc,
                           bool cons_qflux)
    {
        mdata.surf_temp_flux  = Tflux;
        mdata.surf_moist_flux = Qvflux;
        mdata.Cnk_a = cnk_a;
        mdata.visc  = use_visc;
        spec_qflux  = cons_qflux;
    }

    /**
     * Iterate MOST state for one surface point.
     *
     * @par Calling sequence
     * i, j, k, max_iters, zref_arr, z0_arr, umm_arr, tm_arr, tvm_arr,
     * qvm_arr, u_star_arr, w_star_arr, t_star_arr, q_star_arr,
     * t_surf_arr, q_surf_arr, olen_arr, pblh_arr, Hwave_arr, Lwave_arr,
     * eta_arr.
     */
    AMREX_GPU_DEVICE
    AMREX_FORCE_INLINE
    void
    iterate_flux (const int& i,
                  const int& j,
                  const int& k,
                  const int& max_iters,
                  const amrex::Array4<const amrex::Real>& zref_arr,
                  const amrex::Array4<amrex::Real>& z0_arr,
                  const amrex::Array4<const amrex::Real>& umm_arr,
                  const amrex::Array4<const amrex::Real>& tm_arr,
                  const amrex::Array4<const amrex::Real>& tvm_arr,
                  const amrex::Array4<const amrex::Real>& qvm_arr,
                  const amrex::Array4<amrex::Real>& u_star_arr,
                  const amrex::Array4<amrex::Real>& w_star_arr,
                  const amrex::Array4<amrex::Real>& t_star_arr,
                  const amrex::Array4<amrex::Real>& q_star_arr,
                  const amrex::Array4<amrex::Real>& t_surf_arr,
                  const amrex::Array4<amrex::Real>& q_surf_arr,
                  const amrex::Array4<amrex::Real>& olen_arr,
                  const amrex::Array4<amrex::Real>& pblh_arr,
                  const amrex::Array4<amrex::Real>& /*Hwave_arr*/,
                  const amrex::Array4<amrex::Real>& /*Lwave_arr*/,
                  const amrex::Array4<amrex::Real>& /*eta_arr*/) const
    {
        amrex::Real Rib      = zero;
        amrex::Real zeta     = zero;
        amrex::Real zeta_old = zero;
        amrex::Real psi_m    = zero;
        amrex::Real psi_h    = zero;
        amrex::Real CmPsim   = zero;
        amrex::Real CmPsih   = zero;
        amrex::Real z0       = z0_arr(i,j,k);
        amrex::Real z0_old   = z0;
        amrex::Real ustar    = zero;
        amrex::Real zref     = zref_arr(i,j,k);
        amrex::Real umm      = std::max(umm_arr(i,j,k), WSMIN);
        amrex::Real C        = std::log(zref / z0);

        // First iteration we assume neutral (L -> inf)
        if (u_star_arr(i,j,k) == bogus_large_value) {
            olen_arr(i,j,k) = amrex::Real(1.0e3);
        }
        zeta  = zref / olen_arr(i,j,k);

        // Water vapor in atmos and surface
        amrex::Real qv_s, qv_a;
        if (q_surf_arr(i,j,k) > zero) {
            qv_s = q_surf_arr(i,j,k);
        } else {
            // First iteration and no qv_surf was specified
            // Use mean since there will be no flux
            qv_s = qvm_arr(i,j,k);
        }
        qv_a = qvm_arr(i,j,k);

        // update w* and Umagmean from Beljaars (1995)
        if (w_star_arr) {
            // NOTE: Thv flux is lagged, similar to WRF
            psi_m = sfuns.calc_psi_m2(zeta);
            psi_h = sfuns.calc_psi_h2(zeta);
                        ustar = mdata.kappa * umm / most_bracket(C, psi_m);
            amrex::Real tstar = mdata.kappa * (tm_arr(i,j,k) - t_surf_arr(i,j,k)) / most_bracket(C, psi_h);
            amrex::Real qflux = (spec_qflux) ? mdata.surf_moist_flux :
                                 -ustar * mdata.kappa * (qv_a - qv_s) / most_bracket(C, psi_h);
            amrex::Real tflux = -ustar*tstar*(one + epsv*qvm_arr(i,j,k)) + epsv*tm_arr(i,j,k)*qflux;
            w_star_arr(i,j,k) = calc_wstar(tflux, pblh_arr(i,j,k), tvm_arr(i,j,k));
            amrex::Real wstar = mdata.Bjr_beta * w_star_arr(i,j,k);
            umm = std::sqrt(umm_arr(i,j,k)*umm_arr(i,j,k) + wstar*wstar);
            umm = std::max(umm, WSMIN);
        }

        // Bulk Richardson number w/ moisture
        amrex::Real thv_s = t_surf_arr(i,j,k) * (one + epsv*qv_s);
        amrex::Real thv_a =     tm_arr(i,j,k) * (one + epsv*qv_a);
        Rib = ( (mdata.gravity * zref) / tm_arr(i,j,k) ) *
              ( (thv_a - thv_s) / (umm * umm) );
        Rib = std::min(std::max(Rib,-amrex::Real(4.0)),amrex::Real(4.0));

        // Fixed point iteration on zeta
        int iter = 0;
        do {
            // Transfer curr to old
            zeta_old = zeta;

            // Stability functions
            psi_m = sfuns.calc_psi_m2(zeta_old);
            psi_h = sfuns.calc_psi_h2(zeta_old);

            // Fixed point iteration on roughness
            int iter_z = 0;
            do {
                // Transfer curr to old
                z0_old = z0;

                // Update
                C      = std::log(zref / z0_old);
                CmPsim = most_bracket(C, psi_m);
                ustar  = mdata.kappa * umm / CmPsim;
                if (mdata.Cnk_a > 0) {
                    // NOTE: air_viscosity should take T and not Th!
                    z0 = Charnock_roughness(ustar, mdata.Cnk_a,
                                            air_viscosity(tm_arr(i,j,k)), mdata.visc);
                } else {
                    // NOTE: air_viscosity should take T and not Th!
                    z0 = COARE3_roughness(zref, umm, ustar,
                                          air_viscosity(tm_arr(i,j,k)), mdata.visc);
                }

                ++iter_z;
            } while ( (std::abs(z0 - z0_old) > tol_z) && (iter_z <= max_iters) );
            AMREX_ALWAYS_ASSERT_WITH_MESSAGE(std::abs(z0 - z0_old) <= tol_z,
                                             "Maximum number of MOST roughness iterations reached.");
            C = std::log(zref / z0);

            // Limiting
            CmPsim = most_bracket(C, psi_m);
            CmPsih = most_bracket(C, psi_h);

            // Update with under relaxation
            zeta = (amrex::Real(1.0) - alpha) * zeta_old + alpha * Rib * CmPsim * CmPsim / CmPsih;

            ++iter;
        } while ( (std::abs(zeta - zeta_old) > tol) && (iter <= max_iters) );
        AMREX_ALWAYS_ASSERT_WITH_MESSAGE(std::abs(zeta - zeta_old) <= tol,
                                         "Maximum number of MOST iterations reached.");

        // Populate the stored MOST arrays
        z0_arr(i,j,k)     = z0;
        olen_arr(i,j,k)   = zref / zeta;
        u_star_arr(i,j,k) = mdata.kappa * umm / CmPsim;
        t_star_arr(i,j,k) = mdata.kappa * (tm_arr(i,j,k) - t_surf_arr(i,j,k)) / CmPsih;
        if (spec_qflux) {
            q_surf_arr(i,j,k) = mdata.surf_moist_flux * CmPsih /
                                (u_star_arr(i,j,k) * mdata.kappa) + qvm_arr(i,j,k);
            q_star_arr(i,j,k) = -mdata.surf_moist_flux / u_star_arr(i,j,k);
        } else {
            q_star_arr(i,j,k) = mdata.kappa * (qvm_arr(i,j,k) - q_surf_arr(i,j,k)) / CmPsih;
        }
    }

    /**
     * Take the similarity functions of the surface layer (most.stable_functions).
     *
     * @param[in] sf similarity functions
     */
    void set_similarity_funs (const similarity_funs& sf) { sfuns = sf; }

private:
    most_data mdata;
    bool spec_qflux;
    similarity_funs sfuns;
    const amrex::Real tol   = amrex::Real(1.0e-3);
#ifdef AMREX_USE_FLOAT
    const amrex::Real tol_z = amrex::Real(1.0e-6);
#else
    const amrex::Real tol_z = amrex::Real(1.0e-10);
#endif
    const amrex::Real alpha = myhalf;
    const amrex::Real WSMIN = most_min_wind_speed; // minimum wind speed
};


/**
 * Surface temperature with modified charnock roughness
 */
struct surface_temp_mod_charnock
{
    /**
     * Construct specified-temperature, modified-Charnock MOST data.
     *
     * @param[in] Tflux      prescribed heat flux
     * @param[in] Qvflux     prescribed moisture flux
     * @param[in] depth      water depth for modified Charnock roughness
     * @param[in] cons_qflux whether the moisture flux is specified
     */
    surface_temp_mod_charnock (amrex::Real Tflux,
                               amrex::Real Qvflux,
                               amrex::Real depth,
                               bool use_visc,
                               bool cons_qflux)
    {
        mdata.surf_temp_flux  = Tflux;
        mdata.surf_moist_flux = Qvflux;
        mdata.Cnk_d = depth;
        mdata.visc  = use_visc;
        mdata.Cnk_b = mdata.Cnk_b1 * std::log(mdata.Cnk_b2 / mdata.Cnk_d);
        spec_qflux  = cons_qflux;
    }

    /**
     * Iterate MOST state for one surface point.
     *
     * @par Calling sequence
     * i, j, k, max_iters, zref_arr, z0_arr, umm_arr, tm_arr, tvm_arr,
     * qvm_arr, u_star_arr, w_star_arr, t_star_arr, q_star_arr,
     * t_surf_arr, q_surf_arr, olen_arr, pblh_arr, Hwave_arr, Lwave_arr,
     * eta_arr.
     */
    AMREX_GPU_DEVICE
    AMREX_FORCE_INLINE
    void
    iterate_flux (const int& i,
                  const int& j,
                  const int& k,
                  const int& max_iters,
                  const amrex::Array4<const amrex::Real>& zref_arr,
                  const amrex::Array4<amrex::Real>& z0_arr,
                  const amrex::Array4<const amrex::Real>& umm_arr,
                  const amrex::Array4<const amrex::Real>& tm_arr,
                  const amrex::Array4<const amrex::Real>& tvm_arr,
                  const amrex::Array4<const amrex::Real>& qvm_arr,
                  const amrex::Array4<amrex::Real>& u_star_arr,
                  const amrex::Array4<amrex::Real>& w_star_arr,
                  const amrex::Array4<amrex::Real>& t_star_arr,
                  const amrex::Array4<amrex::Real>& q_star_arr,
                  const amrex::Array4<amrex::Real>& t_surf_arr,
                  const amrex::Array4<amrex::Real>& q_surf_arr,
                  const amrex::Array4<amrex::Real>& olen_arr,
                  const amrex::Array4<amrex::Real>& pblh_arr,
                  const amrex::Array4<amrex::Real>& /*Hwave_arr*/,
                  const amrex::Array4<amrex::Real>& /*Lwave_arr*/,
                  const amrex::Array4<amrex::Real>& /*eta_arr*/) const
    {
        amrex::Real Rib      = zero;
        amrex::Real zeta     = zero;
        amrex::Real zeta_old = zero;
        amrex::Real psi_m    = zero;
        amrex::Real psi_h    = zero;
        amrex::Real CmPsim   = zero;
        amrex::Real CmPsih   = zero;
        amrex::Real z0       = z0_arr(i,j,k);
        amrex::Real z0_old   = z0;
        amrex::Real ustar    = zero;
        amrex::Real zref     = zref_arr(i,j,k);
        amrex::Real umm      = std::max(umm_arr(i,j,k), WSMIN);
        amrex::Real C        = std::log(zref / z0);

        // First iteration we assume neutral (L -> inf)
        if (u_star_arr(i,j,k) == bogus_large_value) {
            olen_arr(i,j,k) = amrex::Real(1000);
        }
        zeta  = zref / olen_arr(i,j,k);

        // Water vapor in atmos and surface
        amrex::Real qv_s, qv_a;
        if (q_surf_arr(i,j,k) > zero) {
            qv_s = q_surf_arr(i,j,k);
        } else {
            // First iteration and no qv_surf was specified
            // Use mean since there will be no flux
            qv_s = qvm_arr(i,j,k);
        }
        qv_a = qvm_arr(i,j,k);

        // update w* and Umagmean from Beljaars (1995)
        if (w_star_arr) {
            // NOTE: Thv flux is lagged, similar to WRF
            psi_m = sfuns.calc_psi_m2(zeta);
            psi_h = sfuns.calc_psi_h2(zeta);
                        ustar = mdata.kappa * umm / most_bracket(C, psi_m);
            amrex::Real tstar = mdata.kappa * (tm_arr(i,j,k) - t_surf_arr(i,j,k)) / most_bracket(C, psi_h);
            amrex::Real qflux = (spec_qflux) ? mdata.surf_moist_flux :
                                 -ustar * mdata.kappa * (qv_a - qv_s) / most_bracket(C, psi_h);
            amrex::Real tflux = -ustar*tstar*(one + epsv*qvm_arr(i,j,k)) + epsv*tm_arr(i,j,k)*qflux;
            w_star_arr(i,j,k) = calc_wstar(tflux, pblh_arr(i,j,k), tvm_arr(i,j,k));
            amrex::Real wstar = mdata.Bjr_beta * w_star_arr(i,j,k);
            umm = std::sqrt(umm_arr(i,j,k)*umm_arr(i,j,k) + wstar*wstar);
            umm = std::max(umm, WSMIN);
        }

        // Bulk Richardson number w/ moisture
        amrex::Real thv_s = t_surf_arr(i,j,k) * (one + epsv*qv_s);
        amrex::Real thv_a =     tm_arr(i,j,k) * (one + epsv*qv_a);
        Rib = ( (mdata.gravity * zref) / tm_arr(i,j,k) ) *
              ( (thv_a - thv_s) / (umm * umm) );
        Rib = std::min(std::max(Rib,-amrex::Real(4.0)),amrex::Real(4.0));

        // Fixed point iteration on zeta
        int iter = 0;
        do {
            // Transfer curr to old
            zeta_old = zeta;

            // Stability functions
            psi_m = sfuns.calc_psi_m2(zeta_old);
            psi_h = sfuns.calc_psi_h2(zeta_old);

            // Fixed point iteration on roughness
            int iter_z = 0;
            do {
                // Transfer curr to oldgoto
                z0_old = z0;

                // Update
                C      = std::log(zref / z0_old);
                CmPsim = most_bracket(C, psi_m);
                ustar  = mdata.kappa * umm / CmPsim;
                z0     = Mod_Charnock_roughness(ustar, mdata.Cnk_b);

                ++iter_z;
            } while ( (std::abs(z0 - z0_old) > tol_z) && (iter_z <= max_iters) );
            AMREX_ALWAYS_ASSERT_WITH_MESSAGE(std::abs(z0 - z0_old) <= tol_z,
                                             "Maximum number of MOST roughness iterations reached.");
            C = std::log(zref / z0);

            // Limiting
            CmPsim = most_bracket(C, psi_m);
            CmPsih = most_bracket(C, psi_h);

            // Update with under relaxation
            zeta = (amrex::Real(1.0) - alpha) * zeta_old + alpha * Rib * CmPsim * CmPsim / CmPsih;

            ++iter;
        } while ( (std::abs(zeta - zeta_old) > tol) && (iter <= max_iters) );
        AMREX_ALWAYS_ASSERT_WITH_MESSAGE(std::abs(zeta - zeta_old) <= tol,
                                         "Maximum number of MOST iterations reached.");

        // Populate the stored MOST arrays
        z0_arr(i,j,k)     = z0;
        olen_arr(i,j,k)   = zref / zeta;
        u_star_arr(i,j,k) = mdata.kappa * umm / CmPsim;
        t_star_arr(i,j,k) = mdata.kappa * (tm_arr(i,j,k) - t_surf_arr(i,j,k)) / CmPsih;
        if (spec_qflux) {
            q_surf_arr(i,j,k) = mdata.surf_moist_flux * CmPsih /
                                (u_star_arr(i,j,k) * mdata.kappa) + qvm_arr(i,j,k);
            q_star_arr(i,j,k) = -mdata.surf_moist_flux / u_star_arr(i,j,k);
        } else {
            q_star_arr(i,j,k) = mdata.kappa * (qvm_arr(i,j,k) - q_surf_arr(i,j,k)) / CmPsih;
        }
    }

    /**
     * Take the similarity functions of the surface layer (most.stable_functions).
     *
     * @param[in] sf similarity functions
     */
    void set_similarity_funs (const similarity_funs& sf) { sfuns = sf; }

private:
    most_data mdata;
    bool spec_qflux;
    similarity_funs sfuns;
    const amrex::Real tol   = amrex::Real(1.0e-3);
#ifdef AMREX_USE_FLOAT
    const amrex::Real tol_z = amrex::Real(1.0e-6);
#else
    const amrex::Real tol_z = amrex::Real(1.0e-10);
#endif
    const amrex::Real alpha = myhalf;
    const amrex::Real WSMIN = most_min_wind_speed; // minimum wind speed
};


/**
 * Surface temperature with donelan roughness
 */
struct surface_temp_donelan
{
    /**
     * Construct specified-temperature, Donelan-roughness MOST data.
     *
     * @param[in] Tflux      prescribed heat flux
     * @param[in] Qvflux     prescribed moisture flux
     * @param[in] cons_qflux whether the moisture flux is specified
     */
    surface_temp_donelan (amrex::Real Tflux,
                          amrex::Real Qvflux,
                          bool use_visc,
                          bool cons_qflux)
    {
        mdata.surf_temp_flux  = Tflux;
        mdata.surf_moist_flux = Qvflux;
        mdata.visc = use_visc;
        spec_qflux = cons_qflux;
    }

    /**
     * Iterate MOST state for one surface point.
     *
     * @par Calling sequence
     * i, j, k, max_iters, zref_arr, z0_arr, umm_arr, tm_arr, tvm_arr,
     * qvm_arr, u_star_arr, w_star_arr, t_star_arr, q_star_arr,
     * t_surf_arr, q_surf_arr, olen_arr, pblh_arr, Hwave_arr, Lwave_arr,
     * eta_arr.
     */
    AMREX_GPU_DEVICE
    AMREX_FORCE_INLINE
    void
    iterate_flux (const int& i,
                  const int& j,
                  const int& k,
                  const int& max_iters,
                  const amrex::Array4<const amrex::Real>& zref_arr,
                  const amrex::Array4<amrex::Real>& z0_arr,
                  const amrex::Array4<const amrex::Real>& umm_arr,
                  const amrex::Array4<const amrex::Real>& tm_arr,
                  const amrex::Array4<const amrex::Real>& tvm_arr,
                  const amrex::Array4<const amrex::Real>& qvm_arr,
                  const amrex::Array4<amrex::Real>& u_star_arr,
                  const amrex::Array4<amrex::Real>& w_star_arr,
                  const amrex::Array4<amrex::Real>& t_star_arr,
                  const amrex::Array4<amrex::Real>& q_star_arr,
                  const amrex::Array4<amrex::Real>& t_surf_arr,
                  const amrex::Array4<amrex::Real>& q_surf_arr,
                  const amrex::Array4<amrex::Real>& olen_arr,
                  const amrex::Array4<amrex::Real>& pblh_arr,
                  const amrex::Array4<amrex::Real>& /*Hwave_arr*/,
                  const amrex::Array4<amrex::Real>& /*Lwave_arr*/,
                  const amrex::Array4<amrex::Real>& /*eta_arr*/) const
    {
        amrex::Real Rib      = zero;
        amrex::Real zeta     = zero;
        amrex::Real zeta_old = zero;
        amrex::Real psi_m    = zero;
        amrex::Real psi_h    = zero;
        amrex::Real CmPsim   = zero;
        amrex::Real CmPsih   = zero;
        amrex::Real z0       = z0_arr(i,j,k);
        amrex::Real z0_old   = z0;
        amrex::Real ustar    = zero;
        amrex::Real zref     = zref_arr(i,j,k);
        amrex::Real umm      = std::max(umm_arr(i,j,k), WSMIN);
        amrex::Real C        = std::log(zref / z0);

        // First iteration we assume neutral (L -> inf)
        if (u_star_arr(i,j,k) == bogus_large_value) {
            olen_arr(i,j,k) = amrex::Real(1.0e3);
        }
        zeta  = zref / olen_arr(i,j,k);

        // Water vapor in atmos and surface
        amrex::Real qv_s, qv_a;
        if (q_surf_arr(i,j,k) > zero) {
            qv_s = q_surf_arr(i,j,k);
        } else {
            // First iteration and no qv_surf was specified
            // Use mean since there will be no flux
            qv_s = qvm_arr(i,j,k);
        }
        qv_a = qvm_arr(i,j,k);

        // update w* and Umagmean from Beljaars (1995)
        if (w_star_arr) {
            // NOTE: Thv flux is lagged, similar to WRF
            psi_m = sfuns.calc_psi_m2(zeta);
            psi_h = sfuns.calc_psi_h2(zeta);
                        ustar = mdata.kappa * umm / most_bracket(C, psi_m);
            amrex::Real tstar = mdata.kappa * (tm_arr(i,j,k) - t_surf_arr(i,j,k)) / most_bracket(C, psi_h);
            amrex::Real qflux = (spec_qflux) ? mdata.surf_moist_flux :
                                 -ustar * mdata.kappa * (qv_a - qv_s) / most_bracket(C, psi_h);
            amrex::Real tflux = -ustar*tstar*(one + epsv*qvm_arr(i,j,k)) + epsv*tm_arr(i,j,k)*qflux;
            w_star_arr(i,j,k) = calc_wstar(tflux, pblh_arr(i,j,k), tvm_arr(i,j,k));
            amrex::Real wstar = mdata.Bjr_beta * w_star_arr(i,j,k);
            umm = std::sqrt(umm_arr(i,j,k)*umm_arr(i,j,k) + wstar*wstar);
            umm = std::max(umm, WSMIN);
        }

        // Bulk Richardson number w/ moisture
        amrex::Real thv_s = t_surf_arr(i,j,k) * (one + epsv*qv_s);
        amrex::Real thv_a =     tm_arr(i,j,k) * (one + epsv*qv_a);
        Rib = ( (mdata.gravity * zref) / tm_arr(i,j,k) ) *
              ( (thv_a - thv_s) / (umm * umm) );
        Rib = std::min(std::max(Rib,-amrex::Real(4.0)),amrex::Real(4.0));

        // Fixed point iteration on zeta
        int iter = 0;
        do {
            // Transfer curr to old
            zeta_old = zeta;

            // Stability functions
            psi_m = sfuns.calc_psi_m2(zeta_old);
            psi_h = sfuns.calc_psi_h2(zeta_old);

            // Fixed point iteration on roughness
            int iter_z = 0;
            do {
                // Transfer curr to old
                z0_old = z0;

                // Update
                C      = std::log(zref / z0_old);
                CmPsim = most_bracket(C, psi_m);
                ustar  = mdata.kappa * umm / CmPsim;
                // NOTE: air_viscosity should take T and not Th!
                z0     = Donelan_roughness(ustar, air_viscosity(tm_arr(i,j,k)), mdata.visc);

                ++iter_z;
            } while ( (std::abs(z0 - z0_old) > tol_z) && (iter_z <= max_iters) );
            AMREX_ALWAYS_ASSERT_WITH_MESSAGE(std::abs(z0 - z0_old) <= tol_z,
                                             "Maximum number of MOST roughness iterations reached.");
            C = std::log(zref / z0);

            // Limiting
            CmPsim = most_bracket(C, psi_m);
            CmPsih = most_bracket(C, psi_h);

            // Update with under relaxation
            zeta = (amrex::Real(1.0) - alpha) * zeta_old + alpha * Rib * CmPsim * CmPsim / CmPsih;

            ++iter;
        } while ( (std::abs(zeta - zeta_old) > tol) && (iter <= max_iters) );
        AMREX_ALWAYS_ASSERT_WITH_MESSAGE(std::abs(zeta - zeta_old) <= tol,
                                         "Maximum number of MOST iterations reached.");

        // Populate the stored MOST arrays
        z0_arr(i,j,k)     = z0;
        olen_arr(i,j,k)   = zref / zeta;
        u_star_arr(i,j,k) = mdata.kappa * umm / CmPsim;
        t_star_arr(i,j,k) = mdata.kappa * (tm_arr(i,j,k) - t_surf_arr(i,j,k)) / CmPsih;
        if (spec_qflux) {
            q_surf_arr(i,j,k) = mdata.surf_moist_flux * CmPsih /
                                (u_star_arr(i,j,k) * mdata.kappa) + qvm_arr(i,j,k);
            q_star_arr(i,j,k) = -mdata.surf_moist_flux / u_star_arr(i,j,k);
        } else {
            q_star_arr(i,j,k) = mdata.kappa * (qvm_arr(i,j,k) - q_surf_arr(i,j,k)) / CmPsih;
        }
    }

    /**
     * Take the similarity functions of the surface layer (most.stable_functions).
     *
     * @param[in] sf similarity functions
     */
    void set_similarity_funs (const similarity_funs& sf) { sfuns = sf; }

private:
    most_data mdata;
    bool spec_qflux;
    similarity_funs sfuns;
    const amrex::Real tol   = amrex::Real(1.0e-3);
#ifdef AMREX_USE_FLOAT
    const amrex::Real tol_z = amrex::Real(1.0e-6);
#else
    const amrex::Real tol_z = amrex::Real(1.0e-10);
#endif
    const amrex::Real alpha = myhalf;
    const amrex::Real WSMIN = most_min_wind_speed; // minimum wind speed
};


/**
 * Surface temperature with wave-coupled roughness
 */
struct surface_temp_wave_coupled
{
    /**
     * Construct specified-temperature, wave-coupled roughness MOST data.
     *
     * @param[in] Tflux      prescribed heat flux
     * @param[in] Qvflux     prescribed moisture flux
     * @param[in] cons_qflux whether the moisture flux is specified
     */
    surface_temp_wave_coupled (amrex::Real Tflux,
                               amrex::Real Qvflux,
                               bool use_visc,
                               bool cons_qflux)
    {
        mdata.surf_temp_flux  = Tflux;
        mdata.surf_moist_flux = Qvflux;
        mdata.visc = use_visc;
        spec_qflux = cons_qflux;
    }

    /**
     * Iterate MOST state for one surface point.
     *
     * @par Calling sequence
     * i, j, k, max_iters, zref_arr, z0_arr, umm_arr, tm_arr, tvm_arr,
     * qvm_arr, u_star_arr, w_star_arr, t_star_arr, q_star_arr,
     * t_surf_arr, q_surf_arr, olen_arr, pblh_arr, Hwave_arr, Lwave_arr,
     * eta_arr.
     */
    AMREX_GPU_DEVICE
    AMREX_FORCE_INLINE
    void
    iterate_flux (const int& i,
                  const int& j,
                  const int& k,
                  const int& max_iters,
                  const amrex::Array4<const amrex::Real>& zref_arr,
                  const amrex::Array4<amrex::Real>& z0_arr,
                  const amrex::Array4<const amrex::Real>& umm_arr,
                  const amrex::Array4<const amrex::Real>& tm_arr,
                  const amrex::Array4<const amrex::Real>& tvm_arr,
                  const amrex::Array4<const amrex::Real>& qvm_arr,
                  const amrex::Array4<amrex::Real>& u_star_arr,
                  const amrex::Array4<amrex::Real>& w_star_arr,
                  const amrex::Array4<amrex::Real>& t_star_arr,
                  const amrex::Array4<amrex::Real>& q_star_arr,
                  const amrex::Array4<amrex::Real>& t_surf_arr,
                  const amrex::Array4<amrex::Real>& q_surf_arr,
                  const amrex::Array4<amrex::Real>& olen_arr,
                  const amrex::Array4<amrex::Real>& pblh_arr,
                  const amrex::Array4<amrex::Real>& Hwave_arr,
                  const amrex::Array4<amrex::Real>& Lwave_arr,
                  const amrex::Array4<amrex::Real>& /*eta_arr*/) const
    {
        amrex::Real Rib      = zero;
        amrex::Real zeta     = zero;
        amrex::Real zeta_old = zero;
        amrex::Real psi_m    = zero;
        amrex::Real psi_h    = zero;
        amrex::Real CmPsim   = zero;
        amrex::Real CmPsih   = zero;
        amrex::Real z0       = z0_arr(i,j,k);
        amrex::Real z0_old   = z0;
        amrex::Real ustar    = zero;
        amrex::Real zref     = zref_arr(i,j,k);
        amrex::Real umm      = std::max(umm_arr(i,j,k), WSMIN);
        amrex::Real C        = std::log(zref / z0);

        // First iteration we assume neutral (L -> inf)
        if (u_star_arr(i,j,k) == bogus_large_value) {
            olen_arr(i,j,k) = amrex::Real(1.0e3);
        }
        zeta  = zref / olen_arr(i,j,k);

        // Water vapor in atmos and surface
        amrex::Real qv_s, qv_a;
        if (q_surf_arr(i,j,k) > zero) {
            qv_s = q_surf_arr(i,j,k);
        } else {
            // First iteration and no qv_surf was specified
            // Use mean since there will be no flux
            qv_s = qvm_arr(i,j,k);
        }
        qv_a = qvm_arr(i,j,k);

        // update w* and Umagmean from Beljaars (1995)
        if (w_star_arr) {
            // NOTE: Thv flux is lagged, similar to WRF
            psi_m = sfuns.calc_psi_m2(zeta);
            psi_h = sfuns.calc_psi_h2(zeta);
            ustar = mdata.kappa * umm / most_bracket(C, psi_m);
            amrex::Real tstar = mdata.kappa * (tm_arr(i,j,k) - t_surf_arr(i,j,k)) / most_bracket(C, psi_h);
            amrex::Real qflux = (spec_qflux) ? mdata.surf_moist_flux :
                                 -ustar * mdata.kappa * (qv_a - qv_s) / most_bracket(C, psi_h);
            amrex::Real tflux = -ustar*tstar*(one + epsv*qvm_arr(i,j,k)) + epsv*tm_arr(i,j,k)*qflux;
            w_star_arr(i,j,k) = calc_wstar(tflux, pblh_arr(i,j,k), tvm_arr(i,j,k));
            amrex::Real wstar = mdata.Bjr_beta * w_star_arr(i,j,k);
            umm = std::sqrt(umm_arr(i,j,k)*umm_arr(i,j,k) + wstar*wstar);
            umm = std::max(umm, WSMIN);
        }

        // Bulk Richardson number w/ moisture
        amrex::Real thv_s = t_surf_arr(i,j,k) * (one + epsv*qv_s);
        amrex::Real thv_a =     tm_arr(i,j,k) * (one + epsv*qv_a);
        Rib = ( (mdata.gravity * zref) / tm_arr(i,j,k) ) *
              ( (thv_a - thv_s) / (umm * umm) );
        Rib = std::min(std::max(Rib,-amrex::Real(4.0)),amrex::Real(4.0));

        // Fixed point iteration on zeta
        int iter = 0;
        do {
            // Transfer curr to old
            zeta_old = zeta;

            // Stability functions
            psi_m = sfuns.calc_psi_m2(zeta_old);
            psi_h = sfuns.calc_psi_h2(zeta_old);

            // Fixed point iteration on roughness
            int iter_z = 0;
            do {
                // Transfer curr to old
                z0_old = z0;

                // Update
                C      = std::log(zref / z0_old);
                CmPsim = most_bracket(C, psi_m);
                ustar  = mdata.kappa * umm / CmPsim;
                // NOTE: air_viscosity should take T and not Th!
                z0     = WaveCoupled_roughness(Hwave_arr(i,j,k), Lwave_arr(i,j,k), eps, ustar,
                                               air_viscosity(tm_arr(i,j,k)), mdata.visc);

                ++iter_z;
            } while ( (std::abs(z0 - z0_old) > tol_z) && (iter_z <= max_iters) );
            AMREX_ALWAYS_ASSERT_WITH_MESSAGE(std::abs(z0 - z0_old) <= tol_z,
                                             "Maximum number of MOST roughness iterations reached.");
            C = std::log(zref / z0);

            // Limiting
            CmPsim = most_bracket(C, psi_m);
            CmPsih = most_bracket(C, psi_h);

            // Update with under relaxation
            zeta = (amrex::Real(1.0) - alpha) * zeta_old + alpha * Rib * CmPsim * CmPsim / CmPsih;

            ++iter;
        } while ( (std::abs(zeta - zeta_old) > tol) && (iter <= max_iters) );
        AMREX_ALWAYS_ASSERT_WITH_MESSAGE(std::abs(zeta - zeta_old) <= tol,
                                         "Maximum number of MOST iterations reached.");

        // Populate the stored MOST arrays
        z0_arr(i,j,k)     = z0;
        olen_arr(i,j,k)   = zref / zeta;
        u_star_arr(i,j,k) = mdata.kappa * umm / CmPsim;
        t_star_arr(i,j,k) = mdata.kappa * (tm_arr(i,j,k) - t_surf_arr(i,j,k)) / CmPsih;
        if (spec_qflux) {
            q_surf_arr(i,j,k) = mdata.surf_moist_flux * CmPsih /
                                (u_star_arr(i,j,k) * mdata.kappa) + qvm_arr(i,j,k);
            q_star_arr(i,j,k) = -mdata.surf_moist_flux / u_star_arr(i,j,k);
        } else {
            q_star_arr(i,j,k) = mdata.kappa * (qvm_arr(i,j,k) - q_surf_arr(i,j,k)) / CmPsih;
        }
    }

    /**
     * Take the similarity functions of the surface layer (most.stable_functions).
     *
     * @param[in] sf similarity functions
     */
    void set_similarity_funs (const similarity_funs& sf) { sfuns = sf; }

private:
    most_data mdata;
    bool spec_qflux;
    similarity_funs sfuns;
    const amrex::Real tol   = amrex::Real(1.0e-3);
#ifdef AMREX_USE_FLOAT
    const amrex::Real tol_z = amrex::Real(1.0e-6);
    const amrex::Real eps   = amrex::Real(1e-8);
#else
    const amrex::Real tol_z = amrex::Real(1.0e-10);
    const amrex::Real eps   = amrex::Real(1e-15);
#endif
    const amrex::Real alpha = myhalf;
    const amrex::Real WSMIN = most_min_wind_speed; // minimum wind speed
};


/**
 * Moeng flux formulation
 */
struct moeng_flux
{
    /**
     * Construct the Moeng flux calculator.
     */
    moeng_flux (const amrex::Real wsmin = 0.1,
                const bool face_is_low = true,
                const int zlo = 0,
                const int zhi = 0) {
        WSMIN = wsmin;
        is_low = face_is_low;
        m_zlo = zlo;
        m_zhi = zhi;
    }

    /**
     * Read the instantaneous wind, theta and qv at the reference point instead of in the
     * wall-adjacent cell (MOSTAverage::get_reference_sample()), so that every input of
     * the flux is taken at one height when erf.most.zref or erf.most.k_arr_in places the
     * reference above the first cell (erf-model/ERF#5707).  The samples are 2D fields at
     * the wall index, so they are read at the indices the wall-cell fields are.  Density
     * is still the wall-adjacent cell's.
     *
     * @param[in] u, v, w  velocity samples (on the averages' staggering)
     * @param[in] t, q     theta and qv samples
     */
    void set_reference_sample (const amrex::Array4<const amrex::Real>& u,
                               const amrex::Array4<const amrex::Real>& v,
                               const amrex::Array4<const amrex::Real>& w,
                               const amrex::Array4<const amrex::Real>& t,
                               const amrex::Array4<const amrex::Real>& q)
    {
        ref_u = u; ref_v = v; ref_w = w; ref_t = t; ref_q = q;
        has_ref = true;
    }

    /**
     * Compute moisture flux for one surface point.
     *
     * @par Calling sequence
     * i, j, k, cons_arr, velx_arr, vely_arr, umm_arr, qvm_arr,
     * u_star_arr, q_star_arr, q_surf_arr.
     */
    AMREX_GPU_DEVICE
    AMREX_FORCE_INLINE
    amrex::Real
    compute_q_flux (const int& i,
                    const int& j,
                    const int& k,
                    const int& dir,
                    const amrex::Array4<const amrex::Real>& cons_arr,
                    const amrex::Array4<const amrex::Real>& velx_in,
                    const amrex::Array4<const amrex::Real>& vely_in,
                    const amrex::Array4<const amrex::Real>& velz_in,
                    const amrex::Array4<const amrex::Real>& umm_arr,
                    const amrex::Array4<const amrex::Real>& qvm_arr,
                    const amrex::Array4<const amrex::Real>& u_star_arr,
                    const amrex::Array4<const amrex::Real>& q_star_arr,
                    const amrex::Array4<const amrex::Real>& q_surf_arr) const
    {
        amrex::Real rho   = cons_arr(i,j,k,Rho_comp);
        amrex::Real qv    = has_ref ? ref_q(i,j,k) : cons_arr(i,j,k,RhoQ1_comp) / rho;

        const auto& velx_arr = has_ref ? ref_u : velx_in;
        const auto& vely_arr = has_ref ? ref_v : vely_in;
        const auto& velz_arr = has_ref ? ref_w : velz_in;
        amrex::Real velx, vely;
        if (dir == 0) {
            // X-face: y/z velocity, velx = vely, vely = velz here
            velx  = myhalf * ( vely_arr(i,j,k) + vely_arr(i  ,j+1,k) );
            vely  = myhalf * ( velz_arr(i,j,k) + velz_arr(i  ,j  ,k+1) );
        } else if (dir == 1) {
            // Y-face: x/z velocity, vely = velz here
            velx  = myhalf * ( velx_arr(i,j,k) + velx_arr(i+1,j  ,k) );
            vely  = myhalf * ( velz_arr(i,j,k) + velz_arr(i  ,j  ,k+1) );
        } else {
            // Z face: x/y velocity
            velx = myhalf * ( velx_arr(i,j,k) + velx_arr(i+1,j  ,k) );
            vely = myhalf * ( vely_arr(i,j,k) + vely_arr(i  ,j+1,k) );
        }

        amrex::Real qv_mean  = qvm_arr(i,j,k);
        amrex::Real ustar    = u_star_arr(i,j,k);
        amrex::Real qstar    = q_star_arr(i,j,k);
        amrex::Real qv_surf  = q_surf_arr(i,j,k);
        amrex::Real wsp_mean = umm_arr(i,j,k);
        wsp_mean = std::max(wsp_mean, WSMIN);
        if (dir == 2 && !is_low) {
            // flip qv_mean and qv_surf for hi-z face
            qv_mean = qv_surf;
            qv_surf = qvm_arr(i, j, k);
        }

        amrex::Real wsp     = std::sqrt(velx*velx+vely*vely);
        amrex::Real num1    = wsp * (qv_mean-qv_surf);
        amrex::Real num2    = wsp_mean * (qv-qvm_arr(i,j,k));

        // NOTE: this is rho*<Qv'w'> = -K dQvdz
        amrex::Real moflux  = (std::abs(qstar) > eps) ?
                              -rho*qstar*ustar*(num1+num2)/((qv_mean-qv_surf)*wsp_mean) : zero;

        return moflux;
    }

    /**
     * Compute heat flux for one surface point.
     *
     * @par Calling sequence
     * i, j, k, cons_arr, velx_arr, vely_arr, umm_arr, tm_arr,
     * u_star_arr, t_star_arr, t_surf_arr.
     */
    AMREX_GPU_DEVICE
    AMREX_FORCE_INLINE
    amrex::Real
    compute_t_flux (const int& i,
                    const int& j,
                    const int& k,
                    const int& dir,
                    const amrex::Array4<const amrex::Real>& cons_arr,
                    const amrex::Array4<const amrex::Real>& velx_in,
                    const amrex::Array4<const amrex::Real>& vely_in,
                    const amrex::Array4<const amrex::Real>& velz_in,
                    const amrex::Array4<const amrex::Real>& umm_arr,
                    const amrex::Array4<const amrex::Real>& tm_arr,
                    const amrex::Array4<const amrex::Real>& u_star_arr,
                    const amrex::Array4<const amrex::Real>& t_star_arr,
                    const amrex::Array4<const amrex::Real>& t_surf_arr) const
    {
        amrex::Real rho   = cons_arr(i,j,k,Rho_comp);
        amrex::Real theta = has_ref ? ref_t(i,j,k) : cons_arr(i,j,k,RhoTheta_comp) / rho;

        const auto& velx_arr = has_ref ? ref_u : velx_in;
        const auto& vely_arr = has_ref ? ref_v : vely_in;
        const auto& velz_arr = has_ref ? ref_w : velz_in;
        amrex::Real velx, vely;
        if (dir == 0) {
            // X-face: y/z velocity, velx = vely, vely = velz here
            velx  = myhalf * ( vely_arr(i,j,k) + vely_arr(i  ,j+1,k) );
            vely  = myhalf * ( velz_arr(i,j,k) + velz_arr(i  ,j  ,k+1) );
        } else if (dir == 1) {
            // Y-face: x/z velocity, vely = velz here
            velx  = myhalf * ( velx_arr(i,j,k) + velx_arr(i+1,j  ,k) );
            vely  = myhalf * ( velz_arr(i,j,k) + velz_arr(i  ,j  ,k+1) );
        } else {
            // Z face: x/y velocity
            velx = myhalf * ( velx_arr(i,j,k) + velx_arr(i+1,j  ,k) );
            vely = myhalf * ( vely_arr(i,j,k) + vely_arr(i  ,j+1,k) );
        }

        amrex::Real theta_mean  = tm_arr(i,j,k);
        amrex::Real ustar       = u_star_arr(i,j,k);
        amrex::Real tstar       = t_star_arr(i,j,k);
        amrex::Real theta_surf  = t_surf_arr(i,j,k);
        amrex::Real wsp_mean    = umm_arr(i,j,k);

        if (dir == 2 && !is_low) {
            // flip theta and surf for hi-z face
            theta_mean = theta_surf;
            theta_surf = tm_arr(i, j, k);
        }

        wsp_mean = std::max(wsp_mean, WSMIN);

        amrex::Real wsp     = std::sqrt(velx*velx+vely*vely);
        amrex::Real num1    = wsp * (theta_mean-theta_surf);
        amrex::Real num2    = wsp_mean * (theta-tm_arr(i,j,k));

        // NOTE: this is rho*<T'w'> = -K dTdz
        amrex::Real moflux  = (std::abs(tstar) > eps) ?
                              -rho*tstar*ustar*(num1+num2)/((theta_mean-theta_surf)*wsp_mean) : zero;

        return moflux;
    }

    /**
     * Compute x-momentum flux for one surface face.
     *
     * @par Calling sequence
     * i, j, k, cons_arr, velx_arr, vely_arr, umm_arr, um_arr,
     * u_star_arr.
     */
    AMREX_GPU_DEVICE
    AMREX_FORCE_INLINE
    amrex::Real
    compute_u_flux (const int& i,
                    const int& j,
                    const int& k,
                    const int& dir,
                    const amrex::Array4<const amrex::Real>& cons_arr,
                    const amrex::Array4<const amrex::Real>& velx_in,
                    const amrex::Array4<const amrex::Real>& vely_in,
                    const amrex::Array4<const amrex::Real>& velz_in,
                    const amrex::Array4<const amrex::Real>& umm_arr,
                    const amrex::Array4<const amrex::Real>& um_arr,
                    const amrex::Array4<const amrex::Real>& vm_arr,
                    const amrex::Array4<const amrex::Real>& /*wm_arr*/,
                    const amrex::Array4<const amrex::Real>& u_star_arr) const
    {
        // The caller supplies indices on the stress face. On a high wall the
        // normal index is one past the adjacent cell, so use the interior cell
        // for all input fields while retaining the stress index tangentially.
        const int ic = (!is_low && dir == 0) ? i - 1 : i;
        const int jc = (!is_low && dir == 1) ? j - 1 : j;
        const int kc = (!is_low && dir != 0 && dir != 1) ? k - 1 : k;

        const auto& velx_arr = has_ref ? ref_u : velx_in;
        const auto& vely_arr = has_ref ? ref_v : vely_in;
        const auto& velz_arr = has_ref ? ref_w : velz_in;

        amrex::Real velx, vely, rho, umean, ustar, wsp_mean;
        if (dir == 0) {
            // X wall: V-momentum flux at tau21. V is already y-nodal;
            // interpolate W and the cell-centered fields to that y node.
            velx = vely_arr(ic,j,kc);
            vely = fourth * ( velz_arr(ic,j-1,kc  ) + velz_arr(ic,j,kc  )
                            + velz_arr(ic,j-1,kc+1) + velz_arr(ic,j,kc+1) );
            rho = myhalf * (cons_arr(ic,j-1,kc,Rho_comp) + cons_arr(ic,j,kc,Rho_comp));
            umean = vm_arr(ic,j,kc);
            ustar = myhalf * (u_star_arr(ic,j-1,kc) + u_star_arr(ic,j,kc));
            wsp_mean = myhalf * (umm_arr(ic,j-1,kc) + umm_arr(ic,j,kc));
        } else if (dir == 1) {
            // Y wall: U-momentum flux at tau12. U is already x-nodal;
            // interpolate W and the cell-centered fields to that x node.
            velx = velx_arr(i,jc,kc);
            vely = fourth * ( velz_arr(i-1,jc,kc  ) + velz_arr(i,jc,kc  )
                            + velz_arr(i-1,jc,kc+1) + velz_arr(i,jc,kc+1) );
            rho = myhalf * (cons_arr(i-1,jc,kc,Rho_comp) + cons_arr(i,jc,kc,Rho_comp));
            umean = um_arr(i,jc,kc);
            ustar = myhalf * (u_star_arr(i-1,jc,kc) + u_star_arr(i,jc,kc));
            wsp_mean = myhalf * (umm_arr(i-1,jc,kc) + umm_arr(i,jc,kc));
        } else {
            // Z wall: U-momentum flux at tau13.
            velx = velx_arr(i,j,kc);
            vely = fourth * ( vely_arr(i-1,j  ,kc) + vely_arr(i,j  ,kc)
                            + vely_arr(i-1,j+1,kc) + vely_arr(i,j+1,kc) );
            rho = myhalf * (cons_arr(i-1,j,kc,Rho_comp) + cons_arr(i,j,kc,Rho_comp));
            umean = um_arr(i,j,kc);
            ustar = myhalf * (u_star_arr(i-1,j,kc) + u_star_arr(i,j,kc));
            wsp_mean = myhalf * (umm_arr(i-1,j,kc) + umm_arr(i,j,kc));
        }
        wsp_mean = std::max(wsp_mean, WSMIN);

        // Note: The surface mean shear stress is decomposed into tau_xz by
        //       multiplying the modeled shear stress (rho*ustar^2) with
        //       a factor of umean/wsp_mean for directionality; this factor
        //       modifies the denominator from what is in Moeng amrex::Real(1984.)
        amrex::Real wsp     = std::sqrt(velx*velx+vely*vely);
        amrex::Real num1    = wsp * umean;
        amrex::Real num2    = wsp_mean * (velx-umean);

        // NOTE: this is rho*<u'w'> = -K dudz
        amrex::Real stressx = -rho*ustar*ustar * (num1+num2)/(wsp_mean*wsp_mean);
        stressx = (is_low) ? stressx : -stressx;

        return stressx;
    }

    /**
     * Compute y-momentum flux for one surface face.
     *
     * @par Calling sequence
     * i, j, k, cons_arr, velx_arr, vely_arr, umm_arr, vm_arr,
     * u_star_arr.
     */
    AMREX_GPU_DEVICE
    AMREX_FORCE_INLINE
    amrex::Real
    compute_v_flux (const int& i,
                    const int& j,
                    const int& k,
                    const int& dir,
                    const amrex::Array4<const amrex::Real>& cons_arr,
                    const amrex::Array4<const amrex::Real>& velx_in,
                    const amrex::Array4<const amrex::Real>& vely_in,
                    const amrex::Array4<const amrex::Real>& velz_in,
                    const amrex::Array4<const amrex::Real>& umm_arr,
                    const amrex::Array4<const amrex::Real>& /*um_arr*/,
                    const amrex::Array4<const amrex::Real>& vm_arr,
                    const amrex::Array4<const amrex::Real>& wm_arr,
                    const amrex::Array4<const amrex::Real>& u_star_arr) const
    {
        // See compute_u_flux: stress indices on high walls must be mapped back
        // to the adjacent cell before reading cell-centered or tangential data.
        const int ic = (!is_low && dir == 0) ? i - 1 : i;
        const int jc = (!is_low && dir == 1) ? j - 1 : j;
        const int kc = (!is_low && dir != 0 && dir != 1) ? k - 1 : k;

        const auto& velx_arr = has_ref ? ref_u : velx_in;
        const auto& vely_arr = has_ref ? ref_v : vely_in;
        const auto& velz_arr = has_ref ? ref_w : velz_in;

        amrex::Real velx, vely, rho, vmean, ustar, wsp_mean;
        if (dir == 0) {
            // X wall: W-momentum flux at tau31. W is already z-nodal;
            // interpolate V and the cell-centered fields to that z node.
            const int klo = amrex::max(k - 1, m_zlo);
            const int khi = amrex::min(k,     m_zhi);
            velx = fourth * ( vely_arr(ic,j  ,klo) + vely_arr(ic,j+1,klo)
                            + vely_arr(ic,j  ,khi) + vely_arr(ic,j+1,khi) );
            vely = velz_arr(ic,j,k);
            rho = myhalf * (cons_arr(ic,j,klo,Rho_comp) + cons_arr(ic,j,khi,Rho_comp));
            vmean = wm_arr(ic,j,k);
            ustar = myhalf * (u_star_arr(ic,j,klo) + u_star_arr(ic,j,khi));
            wsp_mean = myhalf * (umm_arr(ic,j,klo) + umm_arr(ic,j,khi));
        } else if (dir == 1) {
            // Y wall: W-momentum flux at tau32. W is already z-nodal;
            // interpolate U and the cell-centered fields to that z node.
            const int klo = amrex::max(k - 1, m_zlo);
            const int khi = amrex::min(k,     m_zhi);
            velx = fourth * ( velx_arr(i  ,jc,klo) + velx_arr(i+1,jc,klo)
                            + velx_arr(i  ,jc,khi) + velx_arr(i+1,jc,khi) );
            vely = velz_arr(i,jc,k);
            rho = myhalf * (cons_arr(i,jc,klo,Rho_comp) + cons_arr(i,jc,khi,Rho_comp));
            vmean = wm_arr(i,jc,k);
            ustar = myhalf * (u_star_arr(i,jc,klo) + u_star_arr(i,jc,khi));
            wsp_mean = myhalf * (umm_arr(i,jc,klo) + umm_arr(i,jc,khi));
        } else {
            // Z wall: V-momentum flux at tau23.
            velx = fourth * ( velx_arr(i  ,j-1,kc) + velx_arr(i+1,j-1,kc)
                            + velx_arr(i  ,j  ,kc) + velx_arr(i+1,j  ,kc) );
            vely = vely_arr(i,j,kc);
            rho = myhalf * (cons_arr(i,j-1,kc,Rho_comp) + cons_arr(i,j,kc,Rho_comp));
            vmean = vm_arr(i,j,kc);
            ustar = myhalf * (u_star_arr(i,j-1,kc) + u_star_arr(i,j,kc));
            wsp_mean = myhalf * (umm_arr(i,j-1,kc) + umm_arr(i,j,kc));
        }
        wsp_mean = std::max(wsp_mean, WSMIN);

        // Note: The surface mean shear stress is decomposed into tau_yz by
        //       multiplying the modeled shear stress (rho*ustar^2) with
        //       a factor of vmean/wsp_mean for directionality; this factor
        //       modifies the denominator from what is in Moeng amrex::Real(1984.)
        amrex::Real wsp     = std::sqrt(velx*velx+vely*vely);
        amrex::Real num1    = wsp * vmean;
        amrex::Real num2    = wsp_mean * (vely-vmean);

        // NOTE: this is rho*<v'w'> = -K dvdz
        amrex::Real stressy = -rho*ustar*ustar * (num1+num2)/(wsp_mean*wsp_mean);
        stressy = (is_low) ? stressy : -stressy;

        return stressy;
    }

private:
#ifdef AMREX_USE_FLOAT
    const amrex::Real eps = amrex::Real(1e-8);
#else
    const amrex::Real eps = amrex::Real(1e-15);
#endif
    bool is_low = true; // whether this is on the low or hi side face
    amrex::Real   WSMIN = most_min_wind_speed; // minimum wind speed
    int m_zlo = 0;
    int m_zhi = 0;
    // Reference-point samples (set_reference_sample())
    bool has_ref = false;
    amrex::Array4<const amrex::Real> ref_u, ref_v, ref_w, ref_t, ref_q;
};


/**
 * Custom flux formulation
 */
struct custom_flux
{
    /**
     * Construct the custom flux calculator.
     *
     * @param[in] specified_rho_surf whether the supplied custom fluxes include density
     */
    custom_flux (bool specified_rho_surf)
    : fluxes_include_rho(specified_rho_surf)
    {}

    /**
     * Compute moisture flux for one surface point.
     *
     * @par Calling sequence
     * i, j, k, cons_arr, velx_arr, vely_arr, umm_arr, qvm_arr,
     * u_star_arr, q_star_arr, q_surf_arr.
     */
    AMREX_GPU_DEVICE
    AMREX_FORCE_INLINE
    amrex::Real
    compute_q_flux (const int& i,
                    const int& j,
                    const int& k,
                    const int& /*dir*/,
                    const amrex::Array4<const amrex::Real>& cons_arr,
                    const amrex::Array4<const amrex::Real>& /*velx_arr*/,
                    const amrex::Array4<const amrex::Real>& /*vely_arr*/,
                    const amrex::Array4<const amrex::Real>& /*velz_arr*/,
                    const amrex::Array4<const amrex::Real>& /*umm_arr*/,
                    const amrex::Array4<const amrex::Real>& /*qm_arr*/,
                    const amrex::Array4<const amrex::Real>& /*u_star_arr*/,
                    const amrex::Array4<const amrex::Real>& q_star_arr,
                    const amrex::Array4<const amrex::Real>& /*q_surf_arr*/) const
    {
        amrex::Real rho   = (fluxes_include_rho) ? one : cons_arr(i,j,k,Rho_comp);
        amrex::Real qstar = q_star_arr(i,j,0);

        // NOTE: this is rho*<q'w'> = -K dqdz
        amrex::Real moflux  = (std::abs(qstar) > eps) ? rho * qstar : zero;

        return moflux;
    }

    /**
     * Compute heat flux for one surface point.
     *
     * @par Calling sequence
     * i, j, k, cons_arr, velx_arr, vely_arr, umm_arr, tm_arr,
     * u_star_arr, t_star_arr, t_surf_arr.
     */
    AMREX_GPU_DEVICE
    AMREX_FORCE_INLINE
    amrex::Real
    compute_t_flux (const int& i,
                    const int& j,
                    const int& k,
                    const int& /*dir*/,
                    const amrex::Array4<const amrex::Real>& cons_arr,
                    const amrex::Array4<const amrex::Real>& /*velx_arr*/,
                    const amrex::Array4<const amrex::Real>& /*vely_arr*/,
                    const amrex::Array4<const amrex::Real>& /*velz_arr*/,
                    const amrex::Array4<const amrex::Real>& /*umm_arr*/,
                    const amrex::Array4<const amrex::Real>& /*tm_arr*/,
                    const amrex::Array4<const amrex::Real>& /*u_star_arr*/,
                    const amrex::Array4<const amrex::Real>& t_star_arr,
                    const amrex::Array4<const amrex::Real>& /*t_surf_arr*/) const
    {
        amrex::Real rho   = (fluxes_include_rho) ? one : cons_arr(i,j,k,Rho_comp);
        amrex::Real tstar = t_star_arr(i,j,0);

        // NOTE: this is rho*<T'w'> = -K dTdz
        amrex::Real moflux  = (std::abs(tstar) > eps) ? rho * tstar : zero;

        return moflux;
    }

    /**
     * Compute x-momentum flux for one surface face.
     *
     * @par Calling sequence
     * i, j, k, cons_arr, velx_arr, vely_arr, umm_arr, um_arr,
     * u_star_arr.
     */
    AMREX_GPU_DEVICE
    AMREX_FORCE_INLINE
    amrex::Real
    compute_u_flux (const int& i,
                    const int& j,
                    const int& k,
                    const int& /*dir*/,
                    const amrex::Array4<const amrex::Real>& cons_arr,
                    const amrex::Array4<const amrex::Real>& velx_arr,
                    const amrex::Array4<const amrex::Real>& vely_arr,
                    const amrex::Array4<const amrex::Real>& /*velz_arr*/,
                    const amrex::Array4<const amrex::Real>& /*umm_arr*/,
                    const amrex::Array4<const amrex::Real>& /*um_arr*/,
                    const amrex::Array4<const amrex::Real>& /*vm_arr*/,
                    const amrex::Array4<const amrex::Real>& /*wm_arr*/,
                    const amrex::Array4<const amrex::Real>& u_star_arr) const
    {
        amrex::Real velx  = velx_arr(i,j,k);
        amrex::Real vely  = fourth * ( vely_arr(i  ,j,k) + vely_arr(i  ,j+1,k)
                                     + vely_arr(i-1,j,k) + vely_arr(i-1,j+1,k) );
        amrex::Real rho   = (fluxes_include_rho) ? one : myhalf * ( cons_arr(i-1,j,k,Rho_comp) + cons_arr(i,j,k,Rho_comp) );

        amrex::Real ustar   = myhalf * ( u_star_arr(i-1,j,0) + u_star_arr(i,j,0) );
        amrex::Real wsp     = std::sqrt(velx*velx+vely*vely);

        // NOTE: this is rho*<u'w'> = -K dudz; still air has no stress direction, so no stress
        amrex::Real stressx = (wsp > zero) ? -rho * ustar * ustar * velx / wsp : zero;

        return stressx;
    }

    /**
     * Compute y-momentum flux for one surface face.
     *
     * @par Calling sequence
     * i, j, k, cons_arr, velx_arr, vely_arr, umm_arr, vm_arr,
     * u_star_arr.
     */
    AMREX_GPU_DEVICE
    AMREX_FORCE_INLINE
    amrex::Real
    compute_v_flux (const int& i,
                    const int& j,
                    const int& k,
                    const int& /*dir*/,
                    const amrex::Array4<const amrex::Real>& cons_arr,
                    const amrex::Array4<const amrex::Real>& velx_arr,
                    const amrex::Array4<const amrex::Real>& vely_arr,
                    const amrex::Array4<const amrex::Real>& /*velz_arr*/,
                    const amrex::Array4<const amrex::Real>& /*umm_arr*/,
                    const amrex::Array4<const amrex::Real>& /*um_arr*/,
                    const amrex::Array4<const amrex::Real>& /*vm_arr*/,
                    const amrex::Array4<const amrex::Real>& /*wm_arr*/,
                    const amrex::Array4<const amrex::Real>& u_star_arr) const
    {
        amrex::Real velx  = fourth * ( velx_arr(i,j  ,k) + velx_arr(i+1,j  ,k)
                                     + velx_arr(i,j-1,k) + velx_arr(i+1,j-1,k) );
        amrex::Real vely  = vely_arr(i,j,k);
        amrex::Real rho   = (fluxes_include_rho) ? one : myhalf * ( cons_arr(i,j-1,k,Rho_comp) + cons_arr(i,j,k,Rho_comp) );

        amrex::Real ustar   = myhalf * ( u_star_arr(i,j-1,0) + u_star_arr(i,j,0) );
        amrex::Real wsp     = std::sqrt(velx*velx+vely*vely);

        // NOTE: this is rho*<v'w'> = -K dvdz; still air has no stress direction, so no stress
        amrex::Real stressy = (wsp > zero) ? -rho * ustar * ustar * vely / wsp : zero;

        return stressy;
    }

private:
#ifdef AMREX_USE_FLOAT
    const amrex::Real eps = amrex::Real(1e-8);
#else
    const amrex::Real eps = amrex::Real(1e-15);
#endif
    const bool fluxes_include_rho{false};
};


/**
 * Bulk coefficient flux formulation
 */
struct bulk_coeff_flux
{
    /**
     * Construct the bulk-coefficient flux calculator.
     *
     * @param[in] m_Cd drag coefficient
     * @param[in] m_Ch heat-transfer coefficient
     * @param[in] m_Cq moisture-transfer coefficient
     * @param[in] use_fixed_tflux impose fixed_tflux as the heat flux instead of using m_Ch
     * @param[in] fixed_tflux imposed kinematic heat flux <theta'w'> [K m/s], positive upward
     */
    bulk_coeff_flux (amrex::Real m_Cd,
                     amrex::Real m_Ch,
                     amrex::Real m_Cq,
                     bool use_fixed_tflux = false,
                     amrex::Real fixed_tflux = amrex::Real(0.0))
    {
        mdata.Cd = m_Cd;
        mdata.Ch = m_Ch;
        mdata.Cq = m_Cq;
        m_use_fixed_tflux = use_fixed_tflux;
        m_fixed_tflux = fixed_tflux;
    }

    /**
     * Compute moisture flux for one surface point.
     *
     * @par Calling sequence
     * i, j, k, cons_arr, velx_arr, vely_arr, umm_arr, qvm_arr,
     * u_star_arr, q_star_arr, q_surf_arr.
     */
    AMREX_GPU_DEVICE
    AMREX_FORCE_INLINE
    amrex::Real
    compute_q_flux (const int& i,
                    const int& j,
                    const int& k,
                    const int& /*dir*/,
                    const amrex::Array4<const amrex::Real>& cons_arr,
                    const amrex::Array4<const amrex::Real>& velx_arr,
                    const amrex::Array4<const amrex::Real>& vely_arr,
                    const amrex::Array4<const amrex::Real>& /*velz_arr*/,
                    const amrex::Array4<const amrex::Real>& /*umm_arr*/,
                    const amrex::Array4<const amrex::Real>& /*qm_arr*/,
                    const amrex::Array4<const amrex::Real>& /*u_star_arr*/,
                    const amrex::Array4<const amrex::Real>& /*q_star_arr*/,
                    const amrex::Array4<const amrex::Real>& q_surf_arr) const
    {
        amrex::Real rho    = cons_arr(i,j,k,Rho_comp);
        amrex::Real qv     = cons_arr(i,j,k,RhoQ1_comp)/cons_arr(i,j,k,Rho_comp);
        amrex::Real qvsurf = q_surf_arr(i,j,0);
        amrex::Real velx   = myhalf * ( velx_arr(i,j,k) + velx_arr(i+1,j  ,k) );
        amrex::Real vely   = myhalf * ( vely_arr(i,j,k) + vely_arr(i  ,j+1,k) );
        amrex::Real wsp    = std::sqrt(velx*velx+vely*vely);

        // NOTE: this is rho*<q'w'> = -K dqdz
        amrex::Real moflux  = rho * mdata.Cq * wsp * (qvsurf - qv);

        return moflux;
    }

    /**
     * Compute heat flux for one surface point.
     *
     * @par Calling sequence
     * i, j, k, cons_arr, velx_arr, vely_arr, umm_arr, tm_arr,
     * u_star_arr, t_star_arr, t_surf_arr.
     */
    AMREX_GPU_DEVICE
    AMREX_FORCE_INLINE
    amrex::Real
    compute_t_flux (const int& i,
                    const int& j,
                    const int& k,
                    const int& /*dir*/,
                    const amrex::Array4<const amrex::Real>& cons_arr,
                    const amrex::Array4<const amrex::Real>& velx_arr,
                    const amrex::Array4<const amrex::Real>& vely_arr,
                    const amrex::Array4<const amrex::Real>& /*velz_arr*/,
                    const amrex::Array4<const amrex::Real>& /*umm_arr*/,
                    const amrex::Array4<const amrex::Real>& /*tm_arr*/,
                    const amrex::Array4<const amrex::Real>& /*u_star_arr*/,
                    const amrex::Array4<const amrex::Real>& /*t_star_arr*/,
                    const amrex::Array4<const amrex::Real>& t_surf_arr) const
    {
        amrex::Real rho    = cons_arr(i,j,k,Rho_comp);
        amrex::Real th     = cons_arr(i,j,k,RhoTheta_comp)/cons_arr(i,j,k,Rho_comp);
        amrex::Real thsurf = t_surf_arr(i,j,0);
        amrex::Real velx   = myhalf * ( velx_arr(i,j,k) + velx_arr(i+1,j  ,k) );
        amrex::Real vely   = myhalf * ( vely_arr(i,j,k) + vely_arr(i  ,j+1,k) );
        amrex::Real wsp    = std::sqrt(velx*velx+vely*vely);

        // NOTE: this is rho*<T'w'> = -K dTdz
        // With most.surf_temp_flux given, the kinematic heat flux is imposed (WRF's constant
        // drag coefficient with an imposed heat flux) and Ch, the wind and theta_surf are not used.
        amrex::Real moflux  = (m_use_fixed_tflux) ? rho * m_fixed_tflux
                                                  : rho * mdata.Ch * wsp * (thsurf - th);

        return moflux;
    }

    /**
     * Compute x-momentum flux for one surface face.
     *
     * @par Calling sequence
     * i, j, k, cons_arr, velx_arr, vely_arr, umm_arr, um_arr,
     * u_star_arr.
     */
    AMREX_GPU_DEVICE
    AMREX_FORCE_INLINE
    amrex::Real
    compute_u_flux (const int& i,
                    const int& j,
                    const int& k,
                    const int& /*dir*/,
                    const amrex::Array4<const amrex::Real>& cons_arr,
                    const amrex::Array4<const amrex::Real>& velx_arr,
                    const amrex::Array4<const amrex::Real>& vely_arr,
                    const amrex::Array4<const amrex::Real>& /*velz_arr*/,
                    const amrex::Array4<const amrex::Real>& /*umm_arr*/,
                    const amrex::Array4<const amrex::Real>& /*um_arr*/,
                    const amrex::Array4<const amrex::Real>& /*vm_arr*/,
                    const amrex::Array4<const amrex::Real>& /*wm_arr*/,
                    const amrex::Array4<const amrex::Real>& /*u_star_arr*/) const
    {
        amrex::Real rho   = myhalf * ( cons_arr(i-1,j,k,Rho_comp) + cons_arr(i,j,k,Rho_comp) );
        amrex::Real velx  = velx_arr(i,j,k);
        amrex::Real vely  = fourth * ( vely_arr(i  ,j,k) + vely_arr(i  ,j+1,k)
                                     + vely_arr(i-1,j,k) + vely_arr(i-1,j+1,k) );
        amrex::Real wsp   = std::sqrt(velx*velx+vely*vely);

        // NOTE: this is rho*<u'w'> = -K dudz
        // NOTE: tau_tot = rho * Cd * wsp^2, multiply by u/wsp to get tau_13
        amrex::Real stressx = -rho * mdata.Cd * wsp * velx;

        return stressx;
    }

    /**
     * Compute y-momentum flux for one surface face.
     *
     * @par Calling sequence
     * i, j, k, cons_arr, velx_arr, vely_arr, umm_arr, vm_arr,
     * u_star_arr.
     */
    AMREX_GPU_DEVICE
    AMREX_FORCE_INLINE
    amrex::Real
    compute_v_flux (const int& i,
                    const int& j,
                    const int& k,
                    const int& /*dir*/,
                    const amrex::Array4<const amrex::Real>& cons_arr,
                    const amrex::Array4<const amrex::Real>& velx_arr,
                    const amrex::Array4<const amrex::Real>& vely_arr,
                    const amrex::Array4<const amrex::Real>& /*velz_arr*/,
                    const amrex::Array4<const amrex::Real>& /*umm_arr*/,
                    const amrex::Array4<const amrex::Real>& /*um_arr*/,
                    const amrex::Array4<const amrex::Real>& /*vm_arr*/,
                    const amrex::Array4<const amrex::Real>& /*wm_arr*/,
                    const amrex::Array4<const amrex::Real>& /*u_star_arr*/) const
    {
        amrex::Real rho   = myhalf * ( cons_arr(i,j-1,k,Rho_comp) + cons_arr(i,j,k,Rho_comp) );
        amrex::Real velx  = fourth * ( velx_arr(i,j  ,k) + velx_arr(i+1,j  ,k)
                                     + velx_arr(i,j-1,k) + velx_arr(i+1,j-1,k) );
        amrex::Real vely  = vely_arr(i,j,k);
        amrex::Real wsp   = std::sqrt(velx*velx+vely*vely);

        // NOTE: this is rho*<v'w'> = -K dvdz
        // NOTE: tau_tot = rho * Cd * wsp^2, multiply by v/wsp to get tau_13
        amrex::Real stressy = -rho * mdata.Cd * wsp * vely;

        return stressy;
    }

private:
    most_data mdata;
    bool m_use_fixed_tflux{false};
    amrex::Real m_fixed_tflux{0};
};


/**
 * RICO flux formulation
 */
struct rico_flux
{
    /**
     * Construct the RICO flux calculator.
     *
     * @param[in] l_theta_z0 surface reference potential temperature
     * @param[in] l_qsat_z0  surface saturation specific humidity
     */
    rico_flux (amrex::Real l_theta_z0, amrex::Real l_qsat_z0)
      : theta_z0{l_theta_z0}, qsat_z0{l_qsat_z0} {}


    /**
     * Compute moisture flux for one surface point.
     *
     * @par Calling sequence
     * i, j, k, cons_arr, velx_arr, vely_arr, umm_arr, qvm_arr,
     * u_star_arr, q_star_arr, q_surf_arr.
     */
    AMREX_GPU_DEVICE
    AMREX_FORCE_INLINE
    amrex::Real
    compute_q_flux (const int& i,
                    const int& j,
                    const int& k,
                    const int& /*dir*/,
                    const amrex::Array4<const amrex::Real>& cons_arr,
                    const amrex::Array4<const amrex::Real>& velx_arr,
                    const amrex::Array4<const amrex::Real>& vely_arr,
                    const amrex::Array4<const amrex::Real>& /*velz_arr*/,
                    const amrex::Array4<const amrex::Real>& /*umm_arr*/,
                    const amrex::Array4<const amrex::Real>& /*qm_arr*/,
                    const amrex::Array4<const amrex::Real>& /*u_star_arr*/,
                    const amrex::Array4<const amrex::Real>& q_star_arr,
                    const amrex::Array4<const amrex::Real>& /*t_surf_arr*/) const
    {
        amrex::Real rho   = cons_arr(i,j,k,Rho_comp);
        amrex::Real qstar = q_star_arr(i,j,0);
        amrex::Real q     = cons_arr(i, j, k, RhoQ1_comp) / rho;

        amrex::Real velx = myhalf * (velx_arr(i,j,k) + velx_arr(i+1,j,k));
        amrex::Real vely = myhalf * (vely_arr(i,j,k) + vely_arr(i,j+1,k));
        amrex::Real wsp = std::sqrt(velx*velx + vely*vely);

        // NOTE: this is rho*<q'w'> = -K dqdz
        amrex::Real moflux  = (std::abs(qstar) > eps) ? - rho * qstar * wsp * (q - qsat_z0) : zero;

        return moflux;
    }

    /**
     * Compute heat flux for one surface point.
     *
     * @par Calling sequence
     * i, j, k, cons_arr, velx_arr, vely_arr, umm_arr, tm_arr,
     * u_star_arr, t_star_arr, t_surf_arr.
     */
    AMREX_GPU_DEVICE
    AMREX_FORCE_INLINE
    amrex::Real
    compute_t_flux (const int& i,
                    const int& j,
                    const int& k,
                    const int& /*dir*/,
                    const amrex::Array4<const amrex::Real>& cons_arr,
                    const amrex::Array4<const amrex::Real>& velx_arr,
                    const amrex::Array4<const amrex::Real>& vely_arr,
                    const amrex::Array4<const amrex::Real>& /*velz_arr*/,
                    const amrex::Array4<const amrex::Real>& /*umm_arr*/,
                    const amrex::Array4<const amrex::Real>& /*tm_arr*/,
                    const amrex::Array4<const amrex::Real>& /*u_star_arr*/,
                    const amrex::Array4<const amrex::Real>& t_star_arr,
                    const amrex::Array4<const amrex::Real>& /*t_surf_arr*/) const
    {
        amrex::Real rho   = cons_arr(i,j,k,Rho_comp);
        amrex::Real tstar = t_star_arr(i, j, 0);
        amrex::Real theta = cons_arr(i, j, k, RhoTheta_comp) / rho;

        amrex::Real velx = myhalf * (velx_arr(i,j,k) + velx_arr(i+1,j,k));
        amrex::Real vely = myhalf * (vely_arr(i,j,k) + vely_arr(i,j+1,k));
        amrex::Real wsp = std::sqrt(velx*velx + vely*vely);

        // NOTE: this is rho*<T'w'> = -K dTdz
        amrex::Real moflux  = (std::abs(tstar) > eps) ? - rho * tstar * wsp * (theta - theta_z0) : zero;

        return moflux;
    }

    /**
     * Compute x-momentum flux for one surface face.
     *
     * @par Calling sequence
     * i, j, k, cons_arr, velx_arr, vely_arr, umm_arr, um_arr,
     * u_star_arr.
     */
    AMREX_GPU_DEVICE
    AMREX_FORCE_INLINE
    amrex::Real
    compute_u_flux (const int& i,
                    const int& j,
                    const int& k,
                    const int& /*dir*/,
                    const amrex::Array4<const amrex::Real>& cons_arr,
                    const amrex::Array4<const amrex::Real>& velx_arr,
                    const amrex::Array4<const amrex::Real>& vely_arr,
                    const amrex::Array4<const amrex::Real>& /*velz_arr*/,
                    const amrex::Array4<const amrex::Real>& /*umm_arr*/,
                    const amrex::Array4<const amrex::Real>& /*um_arr*/,
                    const amrex::Array4<const amrex::Real>& /*vm_arr*/,
                    const amrex::Array4<const amrex::Real>& /*wm_arr*/,
                    const amrex::Array4<const amrex::Real>& u_star_arr) const
    {
        amrex::Real velx = velx_arr(i,j,k);
        amrex::Real vely = fourth * ( vely_arr(i  ,j,k) + vely_arr(i  ,j+1,k)
                                    + vely_arr(i-1,j,k) + vely_arr(i-1,j+1,k) );
        amrex::Real rho  = myhalf * ( cons_arr(i-1,j,k,Rho_comp) + cons_arr(i,j,k,Rho_comp) );

        amrex::Real ustar = myhalf * ( u_star_arr(i-1,j,0) + u_star_arr(i,j,0) );
        amrex::Real wsp   = std::sqrt(velx*velx+vely*vely);

        // NOTE: this is rho*<u'w'> = -K dudz
        amrex::Real stressx = -rho * ustar * wsp * velx;

        return stressx;
    }

    /**
     * Compute y-momentum flux for one surface face.
     *
     * @par Calling sequence
     * i, j, k, cons_arr, velx_arr, vely_arr, umm_arr, vm_arr,
     * u_star_arr.
     */
    AMREX_GPU_DEVICE
    AMREX_FORCE_INLINE
    amrex::Real
    compute_v_flux (const int& i,
                    const int& j,
                    const int& k,
                    const int& /*dir*/,
                    const amrex::Array4<const amrex::Real>& cons_arr,
                    const amrex::Array4<const amrex::Real>& velx_arr,
                    const amrex::Array4<const amrex::Real>& vely_arr,
                    const amrex::Array4<const amrex::Real>& /*velz_arr*/,
                    const amrex::Array4<const amrex::Real>& /*umm_arr*/,
                    const amrex::Array4<const amrex::Real>& /*um_arr*/,
                    const amrex::Array4<const amrex::Real>& /*vm_arr*/,
                    const amrex::Array4<const amrex::Real>& /*wm_arr*/,
                    const amrex::Array4<const amrex::Real>& u_star_arr) const
    {
        amrex::Real velx  = fourth * ( velx_arr(i,j  ,k) + velx_arr(i+1,j  ,k)
                                     + velx_arr(i,j-1,k) + velx_arr(i+1,j-1,k) );
        amrex::Real vely  = vely_arr(i,j,k);
        amrex::Real rho   = myhalf * ( cons_arr(i,j-1,k,Rho_comp) + cons_arr(i,j,k,Rho_comp) );

        amrex::Real ustar   = myhalf * ( u_star_arr(i,j-1,0) + u_star_arr(i,j,0) );
        amrex::Real wsp     = std::sqrt(velx*velx+vely*vely);

        // NOTE: this is rho*<v'w'> = -K dvdz
        amrex::Real stressy = -rho * ustar * wsp * vely;

        return stressy;
    }

private:
#ifdef AMREX_USE_FLOAT
    const amrex::Real eps = amrex::Real(1e-8);
#else
    const amrex::Real eps = amrex::Real(1e-15);
#endif
    amrex::Real theta_z0 = amrex::Real(298.0);
    amrex::Real qsat_z0 = amrex::Real(0.0010);
};


/**
 * Rotate flux formulation
 */
struct rotate_flux
{
    /**
     * Construct the rotated-flux calculator.
     */
    rotate_flux () {}

    /**
     * Compute moisture flux for one surface point.
     *
     * @par Calling sequence
     * i, j, k, cons_arr, velx_arr, vely_arr, umm_arr, qvm_arr,
     * u_star_arr, q_star_arr, q_surf_arr.
     */
    AMREX_GPU_DEVICE
    AMREX_FORCE_INLINE
    amrex::Real
    compute_q_flux (const int& i,
                    const int& j,
                    const int& k,
                    const int& /*dir*/,
                    const amrex::Array4<const amrex::Real>& cons_arr,
                    const amrex::Array4<const amrex::Real>& /*velx_arr*/,
                    const amrex::Array4<const amrex::Real>& /*vely_arr*/,
                    const amrex::Array4<const amrex::Real>& /*velz_arr*/,
                    const amrex::Array4<const amrex::Real>& /*umm_arr*/,
                    const amrex::Array4<const amrex::Real>& qvm_arr,
                    const amrex::Array4<const amrex::Real>& /*u_star_arr*/,
                    const amrex::Array4<const amrex::Real>& q_star_arr,
                    const amrex::Array4<const amrex::Real>& q_surf_arr) const
    {
        // NOTE: this is the total stress
        amrex::Real qv_mean = qvm_arr(i,j,0);
        amrex::Real qv_surf = q_surf_arr(i,j,0);
        amrex::Real rho     = cons_arr(i,j,k,Rho_comp);
        amrex::Real qstar   = q_star_arr(i,j,0);
        amrex::Real moflux  = (std::abs(qstar) > eps) ? -rho * qstar * (qv_mean-qv_surf): zero;

        return moflux;
    }

    /**
     * Compute heat flux for one surface point.
     *
     * @par Calling sequence
     * i, j, k, cons_arr, velx_arr, vely_arr, umm_arr, tm_arr,
     * u_star_arr, t_star_arr, t_surf_arr.
     */
    AMREX_GPU_DEVICE
    AMREX_FORCE_INLINE
    amrex::Real
    compute_t_flux (const int& i,
                    const int& j,
                    const int& k,
                    const int& /*dir*/,
                    const amrex::Array4<const amrex::Real>& cons_arr,
                    const amrex::Array4<const amrex::Real>& /*velx_arr*/,
                    const amrex::Array4<const amrex::Real>& /*vely_arr*/,
                    const amrex::Array4<const amrex::Real>& /*velz_arr*/,
                    const amrex::Array4<const amrex::Real>& /*umm_arr*/,
                    const amrex::Array4<const amrex::Real>& tm_arr,
                    const amrex::Array4<const amrex::Real>& /*u_star_arr*/,
                    const amrex::Array4<const amrex::Real>& t_star_arr,
                    const amrex::Array4<const amrex::Real>& t_surf_arr) const
    {
        // NOTE: this is the total stress
        amrex::Real theta_mean = tm_arr(i,j,0);
        amrex::Real theta_surf = t_surf_arr(i,j,0);
        amrex::Real rho        = cons_arr(i,j,k,Rho_comp);
        amrex::Real tstar      = t_star_arr(i,j,0);
        amrex::Real moflux = (std::abs(tstar) > eps) ? -rho * tstar * (theta_mean-theta_surf) : zero;

        return moflux;
    }

    /**
     * Compute x-momentum flux for one surface face.
     *
     * @par Calling sequence
     * i, j, k, cons_arr, velx_arr, vely_arr, umm_arr, um_arr,
     * u_star_arr.
     */
    AMREX_GPU_DEVICE
    AMREX_FORCE_INLINE
    amrex::Real
    compute_u_flux (const int& i,
                    const int& j,
                    const int& k,
                    const int& /*dir*/,
                    const amrex::Array4<const amrex::Real>& cons_arr,
                    const amrex::Array4<const amrex::Real>& /*velx_arr*/,
                    const amrex::Array4<const amrex::Real>& /*vely_arr*/,
                    const amrex::Array4<const amrex::Real>& /*velz_arr*/,
                    const amrex::Array4<const amrex::Real>& /*umm_arr*/,
                    const amrex::Array4<const amrex::Real>& /*um_arr*/,
                    const amrex::Array4<const amrex::Real>& /*vm_arr*/,
                    const amrex::Array4<const amrex::Real>& /*wm_arr*/,
                    const amrex::Array4<const amrex::Real>& u_star_arr) const
    {
        // NOTE: this is the total stress
        amrex::Real rho     = myhalf *( cons_arr(i-1,j,k,Rho_comp) + cons_arr(i  ,j,k,Rho_comp) );
        amrex::Real ustar   = myhalf * ( u_star_arr(i-1,j,0) + u_star_arr(i,j,0) );
        amrex::Real stressx = -rho * ustar * ustar;

        return stressx;
    }

    /**
     * Compute y-momentum flux for one surface face.
     *
     * @par Calling sequence
     * i, j, k, cons_arr, velx_arr, vely_arr, umm_arr, vm_arr,
     * u_star_arr.
     */
    AMREX_GPU_DEVICE
    AMREX_FORCE_INLINE
    amrex::Real
    compute_v_flux (const int& /*i*/,
                    const int& /*j*/,
                    const int& /*k*/,
                    const int& /*dir*/,
                    const amrex::Array4<const amrex::Real>& /*cons_arr*/,
                    const amrex::Array4<const amrex::Real>& /*velx_arr*/,
                    const amrex::Array4<const amrex::Real>& /*vely_arr*/,
                    const amrex::Array4<const amrex::Real>& /*velz_arr*/,
                    const amrex::Array4<const amrex::Real>& /*umm_arr*/,
                    const amrex::Array4<const amrex::Real>& /*um_arr*/,
                    const amrex::Array4<const amrex::Real>& /*vm_arr*/,
                    const amrex::Array4<const amrex::Real>& /*wm_arr*/,
                    const amrex::Array4<const amrex::Real>& /*u_star_arr*/) const
    {
        // NOTE: this is the total stress
        amrex::Real stressy = zero;

        return stressy;
    }

private:
#ifdef AMREX_USE_FLOAT
    const amrex::Real eps = amrex::Real(1e-8);
#else
    const amrex::Real eps = amrex::Real(1e-15);
#endif
};
#endif
