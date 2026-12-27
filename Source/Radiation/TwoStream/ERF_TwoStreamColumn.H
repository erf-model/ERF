#ifndef ERF_TWO_STREAM_COLUMN_H_
#define ERF_TWO_STREAM_COLUMN_H_

#include <algorithm>
#include <cmath>
#include <type_traits>

#include <AMReX_Array4.H>
#include <AMReX_Box.H>
#include <AMReX_Geometry.H>
#include <AMReX_GpuControl.H>
#include <AMReX_Math.H>
#include <AMReX_REAL.H>

#include <ERF_Constants.H>
#include <ERF_EOS.H>
#include <ERF_IndexDefines.H>
#include <ERF_RadStruct.H>
#include <ERF_TwoStreamSW.H>
#include <ERF_TwoStreamLW.H>
#include <ERF_PrognosticCloudFraction.H>
#include <ERF_AerosolOpticalDepth.H>
#include <ERF_OrbCosZenith.H>
#include <ERF_SurfaceTemperature.H>
#include <ERF_TerrainMetrics.H>

/**
 * @file ERF_TwoStreamColumn.H
 * @brief Per-column two-stream radiation kernels.
 *
 * Everything needed to evaluate one (i,j) column of the two-stream model:
 * temperature from the equation of state, per-column surface properties,
 * per-layer optical depth assembly, and vertical_two_stream_sweep(), which
 * performs the SW and LW sweeps and writes per-level heating rates.
 *
 * Vertical orientation follows ERF: k = kmin is the surface layer and
 * k = kmax the top layer. SW sweeps downward from kmax to kmin; LW sweeps
 * downward (TOA -> surface) and then upward (surface -> TOA) on layer
 * interfaces. Layer temperature is obtained from rho*theta through the Exner
 * function.
 *
 * The functions are header-only and GPU-safe so that the column physics can
 * be exercised directly by unit tests (Tests/Unit/Radiation) as well as by
 * the level driver in ERF_TwoStreamRadiation.cpp (TwoStreamRadiation::advance).
 */

/**
 * @brief Trivially copyable subset of RadChoice used by the column kernels.
 *
 * RadChoice carries std::string members (diagnostics file name, call-site
 * mode) and therefore cannot be captured by value in a GPU device lambda.
 * The level driver builds one TwoStreamParams per call with
 * make_two_stream_params() and passes that to vertical_two_stream_sweep()
 * and its helpers. Field names match RadChoice.
 */
struct TwoStreamParams
{
    bool sw_enabled = true;
    bool lw_enabled = true;
    amrex::Real tau_per_layer = 0.05;
    amrex::Real tau_lw_per_layer = 1.0;

    TauProfileType tau_profile_type = TauProfileType::Constant;
    amrex::Real cloud_base_height_m = 500.0;
    amrex::Real cloud_top_height_m = 1000.0;
    amrex::Real cloud_tau_per_layer = 0.5;

    amrex::Real single_scattering_albedo = 0.0;
    amrex::Real asymmetry_factor = 0.0;
    amrex::Real cloud_single_scattering_albedo = 0.0;
    amrex::Real cloud_asymmetry_factor = 0.0;

    amrex::Real surface_albedo_sw = 0.3;
    amrex::Real surface_albedo_sw_diffuse = -1.0;
    amrex::Real sw_visible_fraction = 0.5;
    amrex::Real surface_emissivity_lw = 0.99;
    amrex::Real t_sfc_default = 300.0;   // erf.rad_t_sfc
    amrex::Real rdOcp = RdoCp;

    bool tau_sw_dynamic_enable = false;
    bool tau_lw_dynamic_enable = false;
    amrex::Real tau_sw_coeff_qv = 0.0;
    amrex::Real tau_sw_coeff_qc = 0.0;
    amrex::Real tau_lw_coeff_qv = 0.0;
    amrex::Real tau_lw_coeff_qc = 0.0;

    bool cloud_fraction_prog_enable = false;
    amrex::Real cloud_fraction_rh_min = 0.0;
    amrex::Real cloud_fraction_rh_max = 1.0;
    amrex::Real cloud_fraction_qc_scale = 1.0e-3;

    bool aerosol_enable = false;
    AerosolProfileType aerosol_profile_type = AerosolProfileType::Constant;
    amrex::Real aerosol_tau_per_layer = 0.0;
    amrex::Real aerosol_scale_height_m = 2000.0;
    amrex::Real aerosol_tau_surface = 0.0;

    TauModel tau_model = TauModel::PerLayer;
    amrex::Real sw_kabs_dry = 4.0e-6;
    amrex::Real sw_kscat_dry = 3.0e-6;
    amrex::Real sw_kabs_vapor = 4.0e-3;
    amrex::Real sw_kext_cloud = 150.0;
    amrex::Real sw_cloud_omega = 0.9999;
    amrex::Real sw_cloud_g = 0.85;

    bool lw_mass_absorption_enable = false;
    amrex::Real lw_kabs_dry = 1.0e-4;
    amrex::Real lw_kabs_vapor = 0.1;
    amrex::Real lw_kabs_cloud = 158.0;

    // The sun of this call, set by the driver from the inputs shared with
    // RRTMGP (erf.fixed_solar_zenith_angle, erf.fixed_total_solar_irradiance,
    // erf.rad_cons_lat/lon, erf.rad_orbital_*) and start_datetime.
    bool solar_dynamic = false;          // false: cos_zenith_fixed applies to every column
    amrex::Real cos_zenith_fixed = 0.5;  // erf.fixed_solar_zenith_angle (a cosine)
    amrex::Real S0 = 1360.9;             // top-of-atmosphere irradiance of this call [W/m^2]
    amrex::Real calday = 1.0;            // day of the year plus fraction, UTC (dynamic sun)
    amrex::Real declin = 0.0;            // solar declination [rad] (dynamic sun)
    amrex::Real lat_cons_rad = 0.0;      // erf.rad_cons_lat [rad], used where the grid has no lat field
    amrex::Real lon_cons_rad = 0.0;      // erf.rad_cons_lon [rad]
};
static_assert(std::is_trivially_copyable<TwoStreamParams>::value,
              "TwoStreamParams must stay trivially copyable so it can be captured by device lambdas");

/**
 * @brief Copy the column-kernel parameters out of a RadChoice.
 */
inline TwoStreamParams make_two_stream_params (const RadChoice& rc,
                                                const amrex::Real rdOcp)
{
    TwoStreamParams p;
    p.sw_enabled = rc.sw_enabled;
    p.lw_enabled = rc.lw_enabled;
    p.tau_per_layer = rc.tau_per_layer;
    p.tau_lw_per_layer = rc.tau_lw_per_layer;
    p.tau_profile_type = rc.tau_profile_type;
    p.cloud_base_height_m = rc.cloud_base_height_m;
    p.cloud_top_height_m = rc.cloud_top_height_m;
    p.cloud_tau_per_layer = rc.cloud_tau_per_layer;
    p.single_scattering_albedo = rc.single_scattering_albedo;
    p.asymmetry_factor = rc.asymmetry_factor;
    p.cloud_single_scattering_albedo = rc.cloud_single_scattering_albedo;
    p.cloud_asymmetry_factor = rc.cloud_asymmetry_factor;
    p.surface_albedo_sw = rc.surface_albedo_sw;
    p.surface_albedo_sw_diffuse = rc.surface_albedo_sw_diffuse;
    p.sw_visible_fraction = rc.sw_visible_fraction;
    p.surface_emissivity_lw = rc.surface_emissivity_lw;
    p.t_sfc_default = rc.rad_t_sfc;
    p.rdOcp = rdOcp;
    p.tau_sw_dynamic_enable = rc.tau_sw_dynamic_enable;
    p.tau_lw_dynamic_enable = rc.tau_lw_dynamic_enable;
    p.tau_sw_coeff_qv = rc.tau_sw_coeff_qv;
    p.tau_sw_coeff_qc = rc.tau_sw_coeff_qc;
    p.tau_lw_coeff_qv = rc.tau_lw_coeff_qv;
    p.tau_lw_coeff_qc = rc.tau_lw_coeff_qc;
    p.cloud_fraction_prog_enable = rc.cloud_fraction_prog_enable;
    p.cloud_fraction_rh_min = rc.cloud_fraction_rh_min;
    p.cloud_fraction_rh_max = rc.cloud_fraction_rh_max;
    p.cloud_fraction_qc_scale = rc.cloud_fraction_qc_scale;
    p.aerosol_enable = rc.aerosol_enable;
    p.aerosol_profile_type = rc.aerosol_profile_type;
    p.aerosol_tau_per_layer = rc.aerosol_tau_per_layer;
    p.aerosol_scale_height_m = rc.aerosol_scale_height_m;
    p.aerosol_tau_surface = rc.aerosol_tau_surface;
    p.tau_model = rc.tau_model;
    p.sw_kabs_dry = rc.sw_kabs_dry;
    p.sw_kscat_dry = rc.sw_kscat_dry;
    p.sw_kabs_vapor = rc.sw_kabs_vapor;
    p.sw_kext_cloud = rc.sw_kext_cloud;
    p.sw_cloud_omega = rc.sw_cloud_omega;
    p.sw_cloud_g = rc.sw_cloud_g;
    p.lw_mass_absorption_enable = rc.lw_mass_absorption_enable;
    p.lw_kabs_dry = rc.lw_kabs_dry;
    p.lw_kabs_vapor = rc.lw_kabs_vapor;
    p.lw_kabs_cloud = rc.lw_kabs_cloud;
    // Sun: a fixed cosine when given; the date-dependent quantities (calday,
    // declination and the irradiance of the date) are filled by the driver.
    p.solar_dynamic = !(rc.fixed_solar_zenith_angle > 0.0);
    p.cos_zenith_fixed = rc.fixed_solar_zenith_angle;
    p.S0 = (rc.fixed_total_solar_irradiance >= 0.0) ? rc.fixed_total_solar_irradiance : 1360.9;
    p.lat_cons_rad = rc.rad_cons_lat * PI / 180.0;
    p.lon_cons_rad = rc.rad_cons_lon * PI / 180.0;
    return p;
}

/**
 * @brief GPU-safe helper to compute absolute temperature from (rho, rho*theta).
 *
 * ERF stores dry density and dry potential temperature. The pressure follows
 * from the equation of state,
 *   p = p_0 * (R_d * rho * theta_m / p_0)^gamma,   theta_m = theta * (1 + R_v/R_d * qv),
 * and the absolute temperature is recovered through the Exner function,
 *   T = theta * (p / p_0)^(R_d / c_p),
 * which getTgivenRandRTh() evaluates as p / (R_d * rho * (1 + R_v/R_d * qv)).
 *
 * @param[in] rho_theta RhoTheta component [K·kg/m^3]
 * @param[in] rho Density [kg/m^3]
 * @param[in] qv Water-vapor mixing ratio [kg/kg] (0 for dry air)
 * @return Temperature [K], clamped to [100, 400]; 288.15 for unphysical input.
 */
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
amrex::Real get_temperature_from_rhotheta (amrex::Real rho_theta,
                                           amrex::Real rho,
                                           amrex::Real qv = 0.0)
{
    if (!(rho > 0.0) || !amrex::Math::isfinite(rho) ||
        !(rho_theta > 0.0) || !amrex::Math::isfinite(rho_theta)) {
        return 288.15;  // Defensive: fallback to standard T
    }
    if (!(qv >= 0.0) || !amrex::Math::isfinite(qv)) {
        qv = 0.0;
    }

    amrex::Real T = getTgivenRandRTh(rho, rho_theta, qv);
    if (!amrex::Math::isfinite(T) || T <= 0.0) {
        return 288.15;  // Defensive: fallback
    }

    // Defensive clipping to a sensible terrestrial range
    T = std::max(T, amrex::Real(100.0));
    T = std::min(T, amrex::Real(400.0));
    return T;
}

/** @brief Check whether a heterogeneous absolute surface temperature is valid. */
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
bool valid_surface_temperature (amrex::Real value)
{
    return amrex::Math::isfinite(value) && value > 0.0 && value < lsm_undefined;
}

/**
 * @brief Resolve per-column shortwave surface albedo from hetero field or fallback.
 *
 * Precedence:
 * 1. If hetero_alb_sw array available and value at (i,j) is finite ∈ [0,1], use it
 * 2. Otherwise, use rad_choice.surface_albedo_sw (already clamped by init_params)
 * 3. Hard default: 0.3
 *
 * @param[in] i,j Column index
 * @param[in] hetero_alb_sw Heterogeneous SW albedo field (may be nullptr)
 * @param[in] rad_choice Radiation parameters with fallback surface_albedo_sw
 * @param[in] has_hetero_alb true if hetero_alb_sw is available
 * @return SW albedo in [0, 1]
 */
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
amrex::Real resolve_surface_albedo_sw (
    int i, int j,
    const amrex::Array4<const amrex::Real>* hetero_alb_sw,
    const TwoStreamParams& rad_choice,
    bool has_hetero_alb)
{
    amrex::Real alb = rad_choice.surface_albedo_sw;  // Default fallback (already clamped)

    if (has_hetero_alb && hetero_alb_sw != nullptr && hetero_alb_sw->contains(i, j, 0)) {
        amrex::Real hetero_val = (*hetero_alb_sw)(i, j, 0, 0);
        if (amrex::Math::isfinite(hetero_val) && hetero_val >= 0.0 && hetero_val <= 1.0) {
            alb = hetero_val;
        }
    }

    return alb;
}

AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
bool valid_surface_albedo (int i, int j, const amrex::Array4<const amrex::Real>* a) noexcept
{
    return a != nullptr && a->contains(i, j, 0) &&
           amrex::Math::isfinite((*a)(i, j, 0, 0)) &&
           (*a)(i, j, 0, 0) >= 0.0 && (*a)(i, j, 0, 0) <= 1.0;
}

/**
 * @brief The ground's albedo for diffuse shortwave: the input @p surface_albedo_sw_diffuse, or the
 * direct-beam albedo @p alb_dir of the column when that input is negative (not set).
 * The one expression for the sweep and for what the sweep hands on
 * (erf.ibseb.ground_sky_view).
 */
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
amrex::Real resolve_surface_albedo_sw_diffuse (amrex::Real alb_dir, amrex::Real surface_albedo_sw_diffuse) noexcept
{
    return (surface_albedo_sw_diffuse >= 0.0) ? surface_albedo_sw_diffuse : alb_dir;
}

struct TwoStreamSurfaceAlbedos
{
    amrex::Real direct;
    amrex::Real diffuse;
};

/**
 * @brief Resolve the gray direct and diffuse albedos used by TwoStream.
 *
 * For SLM, combine its explicit visible and near-infrared albedos with the same
 * spectral fraction used to partition the gray forcing. The force-restore ground's two
 * albedos (erf.radiation.seb_albedo_sun_angle) are broadband: they come in the visible
 * arguments with null near-infrared ones and are taken as they are. Otherwise, or where a
 * column's value is not in [0, 1], retain the broadband heterogeneous/default precedence.
 */
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
TwoStreamSurfaceAlbedos resolve_two_stream_surface_albedos (
    int i, int j,
    const amrex::Array4<const amrex::Real>* hetero_alb_sw,
    const TwoStreamParams& rad_choice,
    bool has_hetero_alb,
    const amrex::Array4<const amrex::Real>* slm_alb_dir_vis = nullptr,
    const amrex::Array4<const amrex::Real>* slm_alb_dir_nir = nullptr,
    const amrex::Array4<const amrex::Real>* slm_alb_dif_vis = nullptr,
    const amrex::Array4<const amrex::Real>* slm_alb_dif_nir = nullptr) noexcept
{
    TwoStreamSurfaceAlbedos result;
    result.direct = resolve_surface_albedo_sw(i, j, hetero_alb_sw, rad_choice, has_hetero_alb);
    if (slm_alb_dir_nir == nullptr) {
        if (valid_surface_albedo(i, j, slm_alb_dir_vis)) { result.direct = (*slm_alb_dir_vis)(i, j, 0, 0); }
    } else if (valid_surface_albedo(i, j, slm_alb_dir_vis) &&
               valid_surface_albedo(i, j, slm_alb_dir_nir)) {
        result.direct = rad_choice.sw_visible_fraction * (*slm_alb_dir_vis)(i, j, 0, 0) +
                        (1.0 - rad_choice.sw_visible_fraction) * (*slm_alb_dir_nir)(i, j, 0, 0);
    }

    result.diffuse = resolve_surface_albedo_sw_diffuse(
        result.direct, rad_choice.surface_albedo_sw_diffuse);
    if (slm_alb_dif_nir == nullptr) {
        if (valid_surface_albedo(i, j, slm_alb_dif_vis)) { result.diffuse = (*slm_alb_dif_vis)(i, j, 0, 0); }
    } else if (valid_surface_albedo(i, j, slm_alb_dif_vis) &&
               valid_surface_albedo(i, j, slm_alb_dif_nir)) {
        result.diffuse = rad_choice.sw_visible_fraction * (*slm_alb_dif_vis)(i, j, 0, 0) +
                         (1.0 - rad_choice.sw_visible_fraction) * (*slm_alb_dif_nir)(i, j, 0, 0);
    }
    return result;
}

/**
 * @brief A roof as the lower boundary of a column (erf.ibseb.two_stream_roofs): the
 * column under a building starts at the first cell above the building, on a gray,
 * diffuse surface with the roof face's own albedo, emissivity and skin temperature,
 * in place of the ground under the building seen through the building's cells.
 */
struct TwoStreamRoof
{
    int k_lower = 0;                 ///< First cell of the column above the roof (the roof is its lower interface)
    amrex::Real albedo = 0.0;        ///< Shortwave albedo of the roof, for the beam and for diffuse light [1]
    amrex::Real emissivity = 1.0;    ///< Longwave emissivity of the roof [1]
    amrex::Real temperature = 0.0;   ///< Skin temperature of the roof [K]
    amrex::Real lit = 1.0;           ///< Share of the direct beam that reaches the roof: 0 where a taller building shades it [1]
};

/**
 * @brief Whether a column starts on a roof: the layer on the roof, @p k_lower, is above the
 * box's bottom layer @p kbot. The one condition for the sweep and for what the sweep's
 * caller hands the faces of that column (the albedo and the interface the column starts at).
 */
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
bool two_stream_starts_on_roof (int k_lower, int kbot) noexcept
{
    return k_lower > kbot;
}

/**
 * @brief The longwave a gray surface sends up: what it emits and the part of the
 * longwave coming down that it reflects (Kirchhoff's law). The one expression for the
 * ground and for a roof (TwoStreamRoof), so the two give the same number to the last bit.
 */
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
amrex::Real gray_surface_lw_up (amrex::Real emissivity, amrex::Real temperature, amrex::Real lw_down,
                                amrex::Real sigma) noexcept
{
    return emissivity * compute_thermal_intensity(temperature, sigma) + (amrex::Real(1.0) - emissivity) * lw_down;
}

/**
 * @brief Resolve per-column longwave surface emissivity from hetero field or fallback.
 *
 * Precedence:
 * 1. If hetero_emiss_lw array available and value at (i,j) is finite ∈ [0,1], use it
 * 2. Otherwise, use rad_choice.surface_emissivity_lw (already clamped by init_params)
 * 3. Hard default: 0.99
 *
 * @param[in] i,j Column index
 * @param[in] hetero_emiss_lw Heterogeneous LW emissivity field (may be nullptr)
 * @param[in] rad_choice Radiation parameters with fallback surface_emissivity_lw
 * @param[in] has_hetero_emiss true if hetero_emiss_lw is available
 * @return LW emissivity in [0, 1]
 */
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
amrex::Real resolve_surface_emissivity_lw (
    int i, int j,
    const amrex::Array4<const amrex::Real>* hetero_emiss_lw,
    const TwoStreamParams& rad_choice,
    bool has_hetero_emiss)
{
    amrex::Real emiss = rad_choice.surface_emissivity_lw;  // Default fallback (already clamped)

    if (has_hetero_emiss && hetero_emiss_lw != nullptr && hetero_emiss_lw->contains(i, j, 0)) {
        amrex::Real hetero_val = (*hetero_emiss_lw)(i, j, 0, 0);  // Assume single component
        if (amrex::Math::isfinite(hetero_val) && hetero_val >= 0.0 && hetero_val <= 1.0) {
            emiss = hetero_val;
        }
    }

    return emiss;
}

/**
 * @brief Resolve the per-column surface-temperature boundary condition.
 *
 * The candidates remain separate until this per-cell resolver runs. This is
 * important for an LSM field that exists globally but contains an undefined
 * value in an individual column.
 *
 * Precedence for each column:
 * 1. valid LSM absolute temperature;
 * 2. valid prognostic SEB absolute temperature;
 * 3. valid SurfaceLayer potential temperature (marked for Exner conversion);
 * 4. the scalar absolute-temperature fallback, erf.rad_t_sfc.
 *
 * Only the SurfaceLayer candidate is converted by the caller. The LSM and
 * prognostic SEB candidates already satisfy the absolute-temperature contract.
 *
 * @param[in] i,j Column index
 * @param[in] lsm_t_sfc LSM absolute-temperature field (may be nullptr)
 * @param[in] has_lsm_t_sfc true if the LSM field is available
 * @param[in] seb_t_sfc prognostic SEB absolute-temperature field (may be nullptr)
 * @param[in] has_seb_t_sfc true if the prognostic SEB field is available
 * @param[in] surface_layer_theta SurfaceLayer potential-temperature field (may be nullptr)
 * @param[in] has_surface_layer true if the SurfaceLayer field is available
 * @param[in] rad_choice Radiation parameters with the fallback t_sfc_default
 * @param[out] from_surface_layer true when the returned value is SurfaceLayer theta
 * @return Surface temperature candidate [K]
 */
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
amrex::Real resolve_surface_temp_k (
    int i, int j,
    const amrex::Array4<const amrex::Real>* lsm_t_sfc,
    bool has_lsm_t_sfc,
    const amrex::Array4<const amrex::Real>* seb_t_sfc,
    bool has_seb_t_sfc,
    const amrex::Array4<const amrex::Real>* surface_layer_theta,
    bool has_surface_layer,
    const TwoStreamParams& rad_choice,
    bool& from_surface_layer)
{
    amrex::Real t_surf = rad_choice.t_sfc_default;  // erf.rad_t_sfc (already validated)
    from_surface_layer = false;

    if (has_lsm_t_sfc && lsm_t_sfc != nullptr && lsm_t_sfc->contains(i, j, 0)) {
        const amrex::Real lsm_value = (*lsm_t_sfc)(i, j, 0, 0);
        if (valid_surface_temperature(lsm_value)) {
            return lsm_value;
        }
    }

    if (has_seb_t_sfc && seb_t_sfc != nullptr && seb_t_sfc->contains(i, j, 0)) {
        const amrex::Real seb_value = (*seb_t_sfc)(i, j, 0, 0);
        if (valid_surface_temperature(seb_value)) {
            return seb_value;
        }
    }

    if (has_surface_layer && surface_layer_theta != nullptr &&
        surface_layer_theta->contains(i, j, 0)) {
        const amrex::Real theta = (*surface_layer_theta)(i, j, 0, 0);
        if (valid_surface_temperature(theta)) {
            from_surface_layer = true;
            return theta;
        }
    }

    return t_surf;
}

/**
 * @brief GPU-safe helper to determine whether a layer falls within the
 * cloud band [cloud_base_height_m, cloud_top_height_m].
 *
 * @param[in] z_center Height of the layer center above the surface [m].
 * @param[in] rad_choice Radiation parameters.
 * @return true if this layer is inside the configured cloud band.
 */
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
bool is_cloud_level (amrex::Real z_center, const TwoStreamParams& rad_choice)
{
    return (z_center >= rad_choice.cloud_base_height_m &&
            z_center <= rad_choice.cloud_top_height_m);
}

/**
 * @brief Water-vapor mixing ratio qv = RhoQv / Rho at (i,j,k).
 *
 * Returns 0 when the state carries no moisture components, or when the
 * stored values are non-finite or negative.
 */
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
amrex::Real get_qv_from_state (int i, int j, int k,
                               const amrex::Array4<const amrex::Real>& state_arr)
{
    if (state_arr.nComp() <= RhoQ1_comp) return 0.0;
    amrex::Real rho    = state_arr(i, j, k, Rho_comp);
    amrex::Real rho_qv = state_arr(i, j, k, RhoQ1_comp);
    if (!(rho > 0.0) || !amrex::Math::isfinite(rho) || !amrex::Math::isfinite(rho_qv)) return 0.0;
    amrex::Real qv = rho_qv / rho;
    return (amrex::Math::isfinite(qv) && qv > 0.0) ? qv : 0.0;
}

/**
 * @brief Inverse Exner function 1/pi at (i,j,k) from the state, with
 * pi = (p / p_0)^(R_d/c_p) evaluated by getExnergivenRTh(). Used to convert
 * a temperature tendency dT/dt into the potential-temperature tendency
 * dtheta/dt = (dT/dt) / pi that the RhoTheta source term expects.
 * Returns 1 for unphysical input.
 */
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
amrex::Real get_inverse_exner (int i, int j, int k,
                               const amrex::Array4<const amrex::Real>& state_arr)
{
    amrex::Real rho_theta = state_arr(i, j, k, RhoTheta_comp);
    if (!(rho_theta > 0.0) || !amrex::Math::isfinite(rho_theta)) return 1.0;
    const amrex::Real qv = get_qv_from_state(i, j, k, state_arr);
    const amrex::Real pi = getExnergivenRTh(rho_theta, RdoCp, qv);
    return (amrex::Math::isfinite(pi) && pi > 0.0) ? 1.0 / pi : 1.0;
}

/**
 * @brief Cloud-water mixing ratio qc = RhoQc / Rho at (i,j,k).
 *
 * Returns 0 when the state carries no cloud-water component, or when the
 * stored values are non-finite or negative.
 */
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
amrex::Real get_qc_from_state (int i, int j, int k,
                               const amrex::Array4<const amrex::Real>& state_arr)
{
    if (state_arr.nComp() <= RhoQ2_comp) return 0.0;
    amrex::Real rho    = state_arr(i, j, k, Rho_comp);
    amrex::Real rho_qc = state_arr(i, j, k, RhoQ2_comp);
    if (!(rho > 0.0) || !amrex::Math::isfinite(rho) || !amrex::Math::isfinite(rho_qc)) return 0.0;
    amrex::Real qc = rho_qc / rho;
    return (amrex::Math::isfinite(qc) && qc > 0.0) ? qc : 0.0;
}

/**
 * @brief Moisture-dependent (dynamic) per-layer optical depth.
 *
 *   tau = tau_base + coeff_qv * qv + coeff_qc * qc
 *
 * clamped to [0, 100]. With both coefficients zero this returns tau_base
 * unchanged, so the static configuration is reproduced exactly. Used for
 * both the SW and the LW band with the respective coefficient pair.
 *
 * @param[in] tau_base Optical depth before the moisture contribution [unitless].
 * @param[in] qv Water-vapor mixing ratio [kg/kg].
 * @param[in] qc Cloud-water mixing ratio [kg/kg].
 * @param[in] coeff_qv Optical depth per unit qv [unitless per kg/kg].
 * @param[in] coeff_qc Optical depth per unit qc [unitless per kg/kg].
 * @return Optical depth for this layer [unitless].
 */
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
amrex::Real diagnose_tau_dynamic (amrex::Real tau_base, amrex::Real qv, amrex::Real qc,
                                  amrex::Real coeff_qv, amrex::Real coeff_qc)
{
    if (!(qv > 0.0) || !amrex::Math::isfinite(qv)) qv = 0.0;
    if (!(qc > 0.0) || !amrex::Math::isfinite(qc)) qc = 0.0;
    amrex::Real tau = tau_base + coeff_qv * qv + coeff_qc * qc;
    if (!amrex::Math::isfinite(tau)) return tau_base;
    if (tau < 0.0) tau = 0.0;
    if (tau > 100.0) tau = 100.0;
    return tau;
}

/**
 * @brief GPU-safe helper to compute the per-layer optical depth at level k,
 * given the base (clear-sky) optical depth and cloud-layer
 * parameters.
 *
 * When rad_choice.tau_profile_type == Constant, returns tau_base unchanged
 * (byte-identical). When == CloudLayer, adds
 * rad_choice.cloud_tau_per_layer whenever the level height falls within
 * [cloud_base_height_m, cloud_top_height_m].
 *
 * @param[in] z_center Height of the layer center above the surface [m].
 * @param[in] tau_base Clear-sky optical depth per layer.
 * @param[in] rad_choice Radiation parameters.
 * @param[in] apply_cloud If false, always returns tau_base (used for the
 * clear-sky column computation even when cloud_fraction > 0).
 * @return Optical depth for this layer [unitless].
 */
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
amrex::Real tau_layer_value (
    amrex::Real z_center, amrex::Real tau_base,
    const TwoStreamParams& rad_choice, bool apply_cloud)
{
    if (!apply_cloud || rad_choice.tau_profile_type != TauProfileType::CloudLayer) {
        return tau_base;
    }
    if (is_cloud_level(z_center, rad_choice)) {
        return tau_base + rad_choice.cloud_tau_per_layer;
    }
    return tau_base;
}

/**
 * @brief GPU-safe helper to select the single-scattering albedo
 * and asymmetry factor to use for level k's diffuse SW calculation.
 *
 * When this column evaluation applies the cloud-layer enhancement
 * (apply_cloud == true, tau_profile_type == CloudLayer, and level k falls
 * within the cloud band), the cloud scattering properties
 * (cloud_single_scattering_albedo, cloud_asymmetry_factor) are used.
 * Otherwise, the clear-sky scattering properties (single_scattering_albedo,
 * asymmetry_factor) are used. Both default to 0.0, so by default this
 * function always yields omega == 0.0 and the layers neither scatter the
 * direct beam nor reflect diffuse light; the diffuse field then consists of
 * the surface-reflected beam only.
 *
 * @param[in] z_center Height of the layer center above the surface [m].
 * @param[in] rad_choice Radiation parameters.
 * @param[in] apply_cloud Same flag passed to tau_layer_value(); true for the
 * cloudy-column evaluation, false for the clear-sky column evaluation.
 * @param[out] omega Selected single-scattering albedo for this level.
 * @param[out] g Selected asymmetry factor for this level.
 */
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
void select_scattering_props (
    amrex::Real z_center, const TwoStreamParams& rad_choice, bool apply_cloud,
    amrex::Real& omega, amrex::Real& g)
{
    bool use_cloud_props = apply_cloud &&
        rad_choice.tau_profile_type == TauProfileType::CloudLayer &&
        is_cloud_level(z_center, rad_choice);

    if (use_cloud_props) {
        omega = rad_choice.cloud_single_scattering_albedo;
        g = rad_choice.cloud_asymmetry_factor;
    } else {
        omega = rad_choice.single_scattering_albedo;
        g = rad_choice.asymmetry_factor;
    }
}

/**
 * @brief GPU-safe helper to diagnose prognostic cloud fraction
 * from per-level relative humidity and cloud liquid water.
 *
 * Computes cloud fraction from RH and qc using:
 *   cf_rh(k) = linear ramp from 0 at rh_min to 1 at rh_max
 *   cf_qc(k) = min(1, qc(k) / qc_scale)
 *   cf(k) = min(1, cf_rh + cf_qc)  [saturated blend]
 *
 * Temperature comes from the equation of state (Exner function) and
 * pressure from getPgivenRTh(), both evaluated with the local qv.
 * Returns 0 when cloud_fraction_prog_enable is false.
 *
 * @param[in] i, j, k Grid indices
 * @param[in] state_arr State array proxy (contains Rho, RhoTheta, qv, qc)
 * @param[in] rad_choice Radiation parameters (prognostic cloud fraction settings)
 * @return Diagnosed cloud fraction [0, 1] if enabled; 0 if disabled
 */
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
amrex::Real diagnose_cloud_fraction_prognostic (
    int i, int j, int k,
    const amrex::Array4<const amrex::Real>& state_arr,
    const TwoStreamParams& rad_choice)
{
    if (!rad_choice.cloud_fraction_prog_enable) {
        return 0.0;
    }

    const amrex::Real qv = get_qv_from_state(i, j, k, state_arr);
    const amrex::Real qc = get_qc_from_state(i, j, k, state_arr);

    amrex::Real rho       = state_arr(i, j, k, Rho_comp);
    amrex::Real rho_theta = state_arr(i, j, k, RhoTheta_comp);
    // Unreachable from TwoStreamRadiation::advance, which refuses a state with
    // a non-finite or non-positive density or rho*theta before the sweep;
    // kept so a direct kernel caller (unit tests) cannot divide by zero.
    if (rho <= 0.0 || !amrex::Math::isfinite(rho)) rho = 1.0;
    if (rho_theta <= 0.0 || !amrex::Math::isfinite(rho_theta)) rho_theta = 288.15;

    // Temperature (via the Exner function) and pressure from the equation of state
    amrex::Real T = get_temperature_from_rhotheta(rho_theta, rho, qv);
    amrex::Real P = getPgivenRTh(rho_theta, qv);
    if (P <= 0.0 || !amrex::Math::isfinite(P)) P = p_0;

    const amrex::Real rh = compute_relative_humidity(qv, T, P);

    return diagnose_cloud_fraction_from_rh_qc(
        rh, qc,
        rad_choice.cloud_fraction_rh_min,
        rad_choice.cloud_fraction_rh_max,
        rad_choice.cloud_fraction_qc_scale);
}

/**
 * @brief Per-column scratch the sweep keeps in a caller-provided Array4.
 *
 * The SW adding method and the LW sweeps need full interface profiles
 * (direct beam, adding-method albedo and source, LW up/down fluxes) and the
 * per-layer thickness, height and optical depths. Keeping those as
 * fixed-size arrays inside the device lambda cost about 37 kB of local
 * memory per GPU thread, so they live in a scratch FArrayBox that the level
 * driver allocates once per box with NCOMP components on the box grown by
 * one cell at its top (nlev + 1 interfaces per column), and the sweep
 * addresses them as scratch(i, j, kmin + m, field). Each thread touches
 * only its own column.
 */
namespace TwoStreamScratch {
    constexpr int DZ     = 0;  // layer thickness [m]
    constexpr int Z      = 1;  // layer-center height above the surface [m]
    constexpr int TAU_SW = 2;  // shortwave optical depth per layer
    constexpr int F_DIR  = 3;  // direct beam at interfaces
    constexpr int A      = 4;  // adding-method albedo at interfaces
    constexpr int S      = 5;  // adding-method source at interfaces
    constexpr int LW_UP  = 6;  // longwave upward flux at interfaces
    constexpr int LW_DN  = 7;  // longwave downward flux at interfaces
    constexpr int TAU_LW = 8;  // longwave optical depth per layer
    constexpr int NCOMP  = 9;
}

/** @brief Box of the scratch FArrayBox a sweep over box bx needs. */
inline amrex::Box two_stream_scratch_box (const amrex::Box& bx)
{
    amrex::Box sbx(bx);
    sbx.growHi(2, 1);
    return sbx;
}

/**
 * @brief GPU-safe helper to assemble the total per-layer optical depth at
 * level k for either the SW or the LW band.
 *
 * The contributions are applied in the same order for both bands:
 * 1. clear-sky base value, plus the cloud-layer enhancement when the column
 *    is evaluated as "cloudy" and the level lies inside the cloud band;
 * 2. optional moisture-dependent (dynamic) term from qv and qc;
 * 3. optional prognostic cloud fraction, which replaces the cloud-band
 *    enhancement by cf(k) * cloud_tau_per_layer;
 * 4. optional prescribed aerosol term (constant, exponential or table).
 *
 * @param[in] i, j, k Grid indices (k increases upward; kmin is the surface layer).
 * @param[in] dz_layer Thickness of this layer [m].
 * @param[in] z_center Height of the layer center above the surface [m]
 *            (cloud-band detection and the aerosol profile).
 * @param[in] state_arr State array (read-only).
 * @param[in] tau_base Clear-sky optical depth per layer for this band
 *            (for LW, replaced by the mass-path value when
 *            lw_mass_absorption_enable or tau_model = mass is set).
 * @param[in] is_sw true for the shortwave band, false for longwave.
 * @param[in] cloudy true for the cloudy-column evaluation.
 * @param[in] rad_choice Radiation parameters.
 * @return Optical depth of layer k [unitless].
 */
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
amrex::Real diagnose_layer_tau (
    int i, int j, int k,
    amrex::Real dz_layer, amrex::Real z_center,
    const amrex::Array4<const amrex::Real>& state_arr,
    amrex::Real tau_base, bool is_sw, bool cloudy,
    const TwoStreamParams& rad_choice)
{
    // Longwave option: gray optical depth from the layer mass path,
    //   tau = rho dz (k_dry + k_vapor qv + k_cloud qc),
    // which makes the column optical depth independent of the vertical
    // resolution and gives water vapor and cloud water a real greenhouse
    // effect. Replaces the fixed tau_lw_per_layer as the clear-sky base.
    amrex::Real base = tau_base;
    if (!is_sw && (rad_choice.lw_mass_absorption_enable || rad_choice.tau_model == TauModel::Mass)) {
        amrex::Real rho = state_arr(i, j, k, Rho_comp);
        if (!(rho > 0.0) || !amrex::Math::isfinite(rho)) rho = 0.0;
        const amrex::Real qv = get_qv_from_state(i, j, k, state_arr);
        const amrex::Real qc = get_qc_from_state(i, j, k, state_arr);
        base = rho * dz_layer * (rad_choice.lw_kabs_dry
                                 + rad_choice.lw_kabs_vapor * qv
                                 + rad_choice.lw_kabs_cloud * qc);
        if (!amrex::Math::isfinite(base) || base < 0.0) base = 0.0;
    }

    // Base (clear-sky) value, plus cloud-band enhancement for cloudy columns.
    amrex::Real tau = tau_layer_value(z_center, base, rad_choice, cloudy);

    // Dynamic (moisture-dependent) contribution.
    const bool dynamic_enabled = is_sw ? rad_choice.tau_sw_dynamic_enable
                                       : rad_choice.tau_lw_dynamic_enable;
    if (dynamic_enabled) {
        const amrex::Real qv = get_qv_from_state(i, j, k, state_arr);
        const amrex::Real qc = get_qc_from_state(i, j, k, state_arr);
        tau = is_sw ? diagnose_tau_dynamic(tau, qv, qc, rad_choice.tau_sw_coeff_qv, rad_choice.tau_sw_coeff_qc)
                    : diagnose_tau_dynamic(tau, qv, qc, rad_choice.tau_lw_coeff_qv, rad_choice.tau_lw_coeff_qc);
    }

    // Prognostic cloud fraction: scale the cloud-band enhancement by cf(k).
    if (rad_choice.cloud_fraction_prog_enable && cloudy &&
        rad_choice.tau_profile_type == TauProfileType::CloudLayer &&
        is_cloud_level(z_center, rad_choice)) {
        // tau already holds the full cloud-band enhancement (this is a cloudy
        // column inside the band) plus the dynamic term; scale only the
        // enhancement by cf(k) and leave the dynamic term in place.
        amrex::Real cf_prog = diagnose_cloud_fraction_prognostic(i, j, k, state_arr, rad_choice);
        tau += (cf_prog - 1.0) * rad_choice.cloud_tau_per_layer;
    }

    // Prescribed bulk aerosol contribution (added on top of everything above).
    if (rad_choice.aerosol_enable) {
        amrex::Real tau_aerosol = 0.0;
        if (rad_choice.aerosol_profile_type == AerosolProfileType::Constant) {
            tau_aerosol = diagnose_tau_aerosol_constant(rad_choice.aerosol_tau_per_layer);
        } else if (rad_choice.aerosol_profile_type == AerosolProfileType::Exponential) {
            tau_aerosol = diagnose_tau_aerosol_exponential(z_center, dz_layer,
                                                           rad_choice.aerosol_tau_surface,
                                                           rad_choice.aerosol_scale_height_m);
        } else if (rad_choice.aerosol_profile_type == AerosolProfileType::Table) {
            tau_aerosol = diagnose_tau_aerosol_table(k);
        }
        tau += tau_aerosol;
    }

    return tau;
}

/**
 * @brief Optical depth, single-scattering albedo and asymmetry factor of
 * layer k for one band, for either optical-depth model.
 *
 * Per-layer model (default): the optical depth comes from
 * diagnose_layer_tau() and the scattering properties from the clear-sky or
 * cloud-band inputs through select_scattering_props(), exactly as before.
 *
 * Mass model (tau_model = mass), shortwave: each constituent contributes an
 * extinction optical depth from the layer mass path,
 *   dry absorption   rho dz sw_kabs_dry            (omega = 0)
 *   Rayleigh         rho dz sw_kscat_dry           (omega = 1, g = 0)
 *   water vapor      rho dz sw_kabs_vapor qv       (omega = 0)
 *   cloud water      rho dz sw_kext_cloud qc       (sw_cloud_omega, sw_cloud_g)
 * plus the prescribed cloud-band enhancement (with the cloud-band scattering
 * inputs) and the absorbing moisture-coefficient and aerosol additions. The
 * layer properties are the extinction-weighted mixtures
 *   tau   = sum tau_i,
 *   omega = sum omega_i tau_i / tau,
 *   g     = sum g_i omega_i tau_i / sum omega_i tau_i.
 * Longwave uses diagnose_layer_tau(), whose clear-sky base is the mass path
 * rho dz (lw_kabs_dry + lw_kabs_vapor qv + lw_kabs_cloud qc) in this model.
 *
 * @param[in] i, j, k Grid indices (kmin is the surface layer).
 * @param[in] dz_layer Thickness of this layer [m].
 * @param[in] z_center Height of the layer center above the surface [m].
 * @param[in] state_arr State array (read-only).
 * @param[in] tau_base Per-layer-model clear-sky optical depth for this band.
 * @param[in] is_sw true for the shortwave band, false for longwave.
 * @param[in] cloudy true for the cloudy-column evaluation.
 * @param[in] rad_choice Column-kernel parameters.
 * @param[out] tau Optical depth of the layer [unitless].
 * @param[out] omega Single-scattering albedo of the layer (0 for LW).
 * @param[out] g Asymmetry factor of the layer (0 for LW).
 */
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
void diagnose_layer_optics (
    int i, int j, int k,
    amrex::Real dz_layer, amrex::Real z_center,
    const amrex::Array4<const amrex::Real>& state_arr,
    amrex::Real tau_base, bool is_sw, bool cloudy,
    const TwoStreamParams& rad_choice,
    amrex::Real& tau, amrex::Real& omega, amrex::Real& g)
{
    omega = 0.0;
    g = 0.0;
    if (!is_sw || rad_choice.tau_model != TauModel::Mass) {
        tau = diagnose_layer_tau(i, j, k, dz_layer, z_center, state_arr, tau_base, is_sw, cloudy, rad_choice);
        if (is_sw) {
            select_scattering_props(z_center, rad_choice, cloudy, omega, g);
        }
        return;
    }

    // Shortwave mass model: constituent extinction optical depths.
    amrex::Real rho = state_arr(i, j, k, Rho_comp);
    if (!(rho > 0.0) || !amrex::Math::isfinite(rho)) rho = 0.0;
    const amrex::Real qv = get_qv_from_state(i, j, k, state_arr);
    const amrex::Real qc = get_qc_from_state(i, j, k, state_arr);
    const amrex::Real path = rho * dz_layer;

    const amrex::Real tau_dry_abs = path * rad_choice.sw_kabs_dry;
    const amrex::Real tau_rayleigh = path * rad_choice.sw_kscat_dry;
    const amrex::Real tau_vapor = path * rad_choice.sw_kabs_vapor * qv;
    const amrex::Real tau_cloud = path * rad_choice.sw_kext_cloud * qc;

    amrex::Real ext = tau_dry_abs + tau_rayleigh + tau_vapor + tau_cloud;
    amrex::Real sca = tau_rayleigh + rad_choice.sw_cloud_omega * tau_cloud;
    amrex::Real gsca = rad_choice.sw_cloud_g * rad_choice.sw_cloud_omega * tau_cloud;

    // Prescribed cloud band (optionally scaled by the prognostic cloud
    // fraction) with the cloud-band scattering inputs.
    amrex::Real band = tau_layer_value(z_center, 0.0, rad_choice, cloudy);
    if (rad_choice.cloud_fraction_prog_enable && cloudy &&
        rad_choice.tau_profile_type == TauProfileType::CloudLayer &&
        is_cloud_level(z_center, rad_choice)) {
        band = diagnose_cloud_fraction_prognostic(i, j, k, state_arr, rad_choice) * rad_choice.cloud_tau_per_layer;
    }
    if (band > 0.0) {
        ext += band;
        sca += rad_choice.cloud_single_scattering_albedo * band;
        gsca += rad_choice.cloud_asymmetry_factor * rad_choice.cloud_single_scattering_albedo * band;
    }

    // Absorbing additions (moisture coefficients, aerosol): everything that
    // diagnose_layer_tau() adds on top of a zero base, minus the band.
    const amrex::Real additions = diagnose_layer_tau(i, j, k, dz_layer, z_center, state_arr,
                                                     0.0, /*is_sw=*/true, cloudy, rad_choice) - band;
    if (additions > 0.0) ext += additions;

    if (!amrex::Math::isfinite(ext) || ext <= 0.0) {
        tau = 0.0;
        return;
    }
    tau = ext;
    omega = sca / ext;
    if (omega > 1.0) omega = 1.0;
    if (omega < 0.0) omega = 0.0;
    g = (sca > 0.0) ? gsca / sca : 0.0;
    if (g > 1.0) g = 1.0;
    if (g < -1.0) g = -1.0;
}

/**
 * @brief Cosine of the solar zenith angle over column (i,j) for one call.
 *
 * The fixed value of erf.fixed_solar_zenith_angle, or the sun's position over
 * this column at the calendar time of the call, with the same formula RRTMGP
 * uses (orbital_cos_zenith without the interval average). The latitude and
 * longitude are the column's own where the grid carries them, else the
 * erf.rad_cons_lat/lon constants. Negative when the sun is below the horizon.
 */
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
amrex::Real two_stream_cos_zenith (int i, int j,
                                   const TwoStreamParams& rad_choice,
                                   bool has_latlon,
                                   const amrex::Array4<const amrex::Real>* lat_arr,
                                   const amrex::Array4<const amrex::Real>* lon_arr)
{
    if (rad_choice.solar_dynamic) {
        const amrex::Real lat_rad = (has_latlon && lat_arr != nullptr && lat_arr->contains(i, j, 0))
                                        ? (*lat_arr)(i, j, 0) * PI / 180.0 : rad_choice.lat_cons_rad;
        const amrex::Real lon_rad = (has_latlon && lon_arr != nullptr && lon_arr->contains(i, j, 0))
                                        ? (*lon_arr)(i, j, 0) * PI / 180.0 : rad_choice.lon_cons_rad;
        return static_cast<amrex::Real>(
            orbital_cos_zenith_instant(rad_choice.calday, lat_rad, lon_rad, rad_choice.declin));
    }
    return rad_choice.cos_zenith_fixed;
}

/**
 * @brief The radiative forcing a land-surface model integrates on, for column (i,j).
 *
 * Reads the interface fluxes a sweep wrote in RRTMGP's level layout (see
 * vertical_two_stream_sweep): the surface is the lower interface of the bottom
 * layer, index @p kmin. What a land model wants there is the *downwelling*
 * flux -- it applies its own albedo and emissivity -- not the net flux the
 * surface energy balance uses:
 *  - @p sw_dn: total downwelling shortwave, direct plus diffuse (component 1);
 *  - @p lw_dn: downwelling longwave (component 3);
 *  - @p coszen: cosine of the solar zenith angle, floored at zero, since a
 *    sun below the horizon delivers nothing and a land model reads a negative
 *    value as a (meaningless) grazing angle.
 * Call it after any clear/cloudy blending of @p rad_flux, so the fields match
 * the fluxes that heat the atmosphere.
 */
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
void two_stream_land_forcing (int i, int j, int kmin,
                              const amrex::Array4<const amrex::Real>& rad_flux,
                              amrex::Real cos_zenith,
                              amrex::Real& sw_dn,
                              amrex::Real& lw_dn,
                              amrex::Real& coszen)
{
    sw_dn  = rad_flux(i, j, kmin, 1);
    lw_dn  = rad_flux(i, j, kmin, 3);
    coszen = (cos_zenith > amrex::Real(0.0)) ? cos_zenith : amrex::Real(0.0);
}

/**
 * @brief GPU-safe per-column vertical integration kernel for two-stream
 * radiation, computing either the clear-sky or cloudy-column fluxes and
 * per-level heating rates, depending on the `cloudy` flag.
 *
 * **Vertical orientation.** ERF's vertical index increases upward: k = kmin
 * is the layer adjacent to the surface and k = kmax is the layer adjacent to
 * the top of the domain (TOA for this model). Layer k spans the interfaces
 * m = k - kmin (bottom) and m = k - kmin + 1 (top), so interface m = 0 is the
 * surface and m = nlev is the TOA.
 *
 * Per (i,j) column:
 * 1. SW: Beer-Lambert direct beam on the interfaces, then the two-stream
 *    diffuse field (upward and downward streams) by the adding method with
 *    the surface albedo as the lower boundary condition; the per-level SW
 *    heating rate from the net-flux divergence is written to
 *    qheating_arr(i,j,k,0).
 * 2. LW: sweep downward from the TOA (F_down = 0) to the surface, then upward
 *    from the surface (F_up = eps * sigma * T_s^4 + (1 - eps) * F_down) to
 *    the TOA, storing both interface profiles. The per-level LW heating rate from the net-flux
 *    divergence is written to qheating_arr(i,j,k,1).
 * 3. Scalar diagnostics (max heating rate, surface fluxes) are returned for
 *    the reduction in the caller.
 *
 * Layer temperature is obtained from (rho, rho*theta, qv) through the
 * equation of state, i.e. including the Exner function, so LW emission uses
 * absolute temperature rather than potential temperature.
 *
 * Integrates per-column heterogeneous surface properties (albedo,
 * emissivity, surface temperature) from optional fields with robust fallback
 * to RadChoice scalar parameters.
 *
 * @param[in] i, j Column indices
 * @param[in] bx Computational box (cell-centered, full vertical extent)
 * @param[in] dz_uniform Uniform vertical cell size [m], used when z_phys_cc
 *            is unavailable. Passed in rather than taken from a Geometry
 *            because Geometry::CellSize() is host-only and this runs on device.
 * @param[in] state_arr Array proxy to state data (read-only)
 * @param[in] rad_choice Column-kernel parameters (TwoStreamParams, built from RadChoice)
 * @param[in] cloudy If true and tau_profile_type == CloudLayer, apply the
 * cloud-layer optical depth enhancement (and cloud scattering properties).
 * @param[out] qheating_arr Component 0 receives the SW and component 1 the
 * LW radiative tendency of potential temperature, dtheta/dt = (dT/dt) / pi
 * [K/s], at every level k in [kmin, kmax]. This is the convention the
 * RhoTheta source term (ERF_MakeSources.cpp) and the RRTMGP path use.
 * @param[out] max_heating_rate Maximum |Q_sw|+|Q_lw| of the stored theta tendencies in this column
 * @param[out] sw_surface_flux SW absorbed by the surface, (1 - alb_dir) F_dir + (1 - alb_dif) F_dif [W/m^2]
 * @param[out] sw_up_toa Upwelling (reflected) SW at the top of the atmosphere [W/m^2]
 * @param[out] lw_net_surface Net LW (up - down) at the surface [W/m^2]
 * @param[out] lw_up_toa Upwelling LW at the top of the atmosphere (outgoing longwave) [W/m^2]
 * @param[out] sw_down_toa Incident SW at the top of the atmosphere, S0 cos(zenith) or zero at night [W/m^2]
 * @param[in] z_phys_nd Optional nodal physical heights (layer interfaces on a nonuniform grid)
 * @param[in] has_hetero_alb_sw true if hetero_alb_sw is available
 * @param[in] hetero_alb_sw Optional per-column SW surface albedo field
 * @param[in] has_hetero_emiss_lw true if hetero_emiss_lw is available
 * @param[in] hetero_emiss_lw Optional per-column LW surface emissivity field
 * @param[in] has_lsm_t_sfc true if the LSM absolute-temperature field is available
 * @param[in] lsm_t_sfc Optional LSM absolute surface-temperature field [K]
 * @param[in] has_seb_t_sfc true if the prognostic SEB absolute-temperature field is available
 * @param[in] seb_t_sfc Optional prognostic SEB absolute surface-temperature field [K]
 * @param[in] has_surface_layer true if the SurfaceLayer potential-temperature field is available
 * @param[in] surface_layer_theta Optional SurfaceLayer potential-temperature field [K]
 * @param[in] has_latlon true if per-column latitude and longitude fields are available
 * @param[in] lat_arr Optional per-column latitude [degrees] (dynamic sun)
 * @param[in] lon_arr Optional per-column longitude [degrees, east positive] (dynamic sun)
 * @param[out] rad_flux_out Optional 4-component flux output in RRTMGP's level layout:
 * at index k the lower interface of layer k, and at kmax + 1 the top-of-atmosphere
 * interface (the array must extend one cell above the column); component 0 is the
 * upward SW, 1 the downward SW (direct plus diffuse), 2 the upward LW and 3 the
 * downward LW [W/m^2]
 * @param[out] cos_zenith_out Optional: the cosine of the solar zenith angle this column
 * was swept with (two_stream_cos_zenith, before any flooring), so a caller that needs the
 * sun the sweep used reads it rather than evaluating it again
 * @param[out] sw_beam_absorbed_out Optional: the part of the absorbed shortwave at the
 * surface that the direct beam brings, (1 - direct albedo) times the beam at the surface
 * [W/m^2] (zero with the shortwave off or the sun down), so a caller can take the beam off
 * the ground where something the column does not hold shades it
 * @param[in] roof Optional: the roof this column starts on (TwoStreamRoof). The layers
 * and interfaces below roof->k_lower then get no heating and no flux, the surface
 * outputs are the roof's, and heights (the cloud band, the aerosol profile) are still
 * measured from the ground. A roof at or below the box's bottom cell is the ground;
 * one above the top cell leaves the column empty.
 */
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
void vertical_two_stream_sweep (
    int i, int j,
    const amrex::Box& bx,
    amrex::Real dz_uniform,
    const amrex::Array4<const amrex::Real>& state_arr,
    const TwoStreamParams& rad_choice,
    bool cloudy,
    const amrex::Array4<amrex::Real>& qheating_arr,
    amrex::Real& max_heating_rate,
    amrex::Real& sw_surface_flux,
    amrex::Real& sw_up_toa,
    amrex::Real& lw_net_surface,
    amrex::Real& lw_up_toa,
    amrex::Real& sw_down_toa,
    const amrex::Array4<const amrex::Real>& z_phys_nd,
    const amrex::Array4<amrex::Real>& scratch,
    bool has_hetero_alb_sw = false,
    const amrex::Array4<const amrex::Real>* hetero_alb_sw = nullptr,
    bool has_hetero_emiss_lw = false,
    const amrex::Array4<const amrex::Real>* hetero_emiss_lw = nullptr,
    bool has_lsm_t_sfc = false,
    const amrex::Array4<const amrex::Real>* lsm_t_sfc = nullptr,
    bool has_seb_t_sfc = false,
    const amrex::Array4<const amrex::Real>* seb_t_sfc = nullptr,
    bool has_surface_layer = false,
    const amrex::Array4<const amrex::Real>* surface_layer_theta = nullptr,
    bool has_latlon = false,
    const amrex::Array4<const amrex::Real>* lat_arr = nullptr,
    const amrex::Array4<const amrex::Real>* lon_arr = nullptr,
    const amrex::Array4<amrex::Real>* rad_flux_out = nullptr,
    amrex::Real* cos_zenith_out = nullptr,
    amrex::Real* sw_beam_absorbed_out = nullptr,
    const TwoStreamRoof* roof = nullptr,
    const amrex::Array4<const amrex::Real>* slm_alb_dir_vis = nullptr,
    const amrex::Array4<const amrex::Real>* slm_alb_dir_nir = nullptr,
    const amrex::Array4<const amrex::Real>* slm_alb_dif_vis = nullptr,
    const amrex::Array4<const amrex::Real>* slm_alb_dif_nir = nullptr)
{
    // Grid bounds: kbot is the box's bottom layer, kmin the layer on the column's lower
    // boundary (the ground, or the first layer above a roof), kmax the top layer.
    const int kbot = bx.smallEnd(2);
    const bool on_roof = (roof != nullptr && two_stream_starts_on_roof(roof->k_lower, kbot));
    const int kmin = on_roof ? roof->k_lower : kbot;
    const int kmax = bx.bigEnd(2);
    const int nlev = kmax - kmin + 1;

    // The scratch box must hold nlev + 1 interface entries for this column,
    // and so must the flux output when it is wanted.
    AMREX_ASSERT(scratch.contains(i, j, kbot) && scratch.contains(i, j, kmax + 1));
    AMREX_ASSERT(rad_flux_out == nullptr ||
                 (rad_flux_out->contains(i, j, kbot) && rad_flux_out->contains(i, j, kmax + 1)));

    // Per-column scratch accessors (see TwoStreamScratch). Layer fields are
    // indexed by layer m in [0, nlev), interface fields by m in [0, nlev].
    auto dz_level        = [&] (int m) -> amrex::Real& { return scratch(i, j, kmin + m, TwoStreamScratch::DZ); };
    auto z_level         = [&] (int m) -> amrex::Real& { return scratch(i, j, kmin + m, TwoStreamScratch::Z); };
    auto tau_sw_level    = [&] (int m) -> amrex::Real& { return scratch(i, j, kmin + m, TwoStreamScratch::TAU_SW); };
    auto F_dir           = [&] (int m) -> amrex::Real& { return scratch(i, j, kmin + m, TwoStreamScratch::F_DIR); };
    auto A               = [&] (int m) -> amrex::Real& { return scratch(i, j, kmin + m, TwoStreamScratch::A); };
    auto S               = [&] (int m) -> amrex::Real& { return scratch(i, j, kmin + m, TwoStreamScratch::S); };
    auto F_lw_up_iface   = [&] (int m) -> amrex::Real& { return scratch(i, j, kmin + m, TwoStreamScratch::LW_UP); };
    auto F_lw_down_iface = [&] (int m) -> amrex::Real& { return scratch(i, j, kmin + m, TwoStreamScratch::LW_DN); };
    auto tau_lw_level    = [&] (int m) -> amrex::Real& { return scratch(i, j, kmin + m, TwoStreamScratch::TAU_LW); };

    // Physical constants
    const amrex::Real sigma  = stefan_boltzmann;  // Stefan-Boltzmann [W/(m^2·K^4)]
    const amrex::Real cp_air = Cp_d;              // Dry-air specific heat at constant pressure [J/(kg·K)]

    // ------------------------------------------------------------------
    // Layer thickness dz_level(m) and layer-center height z_level(m) above
    // the surface. On a stretched or terrain-following grid both come from
    // the interface heights: the height of face k over cell (i,j) is the
    // mean of its four nodes in z_phys_nd, so the thickness is the distance
    // between the layer's two interfaces (not the center-to-center spacing,
    // which differs by the stretch ratio) and the top layer gets its own
    // thickness. Without z_phys_nd the spacing is uniform. The heating
    // divergence dF/(rho cp dz) and the mass path rho dz both use this
    // thickness; z_level locates the cloud band and the aerosol profile.
    // ------------------------------------------------------------------
    if (z_phys_nd) {
        auto z_face = [&] (int k) -> amrex::Real {
            return 0.25 * (z_phys_nd(i, j, k) + z_phys_nd(i + 1, j, k) +
                           z_phys_nd(i, j + 1, k) + z_phys_nd(i + 1, j + 1, k));
        };
        const amrex::Real z_surface = z_face(kbot);
        for (int m = 0; m < nlev; ++m) {
            const amrex::Real z_lo = z_face(kmin + m);
            const amrex::Real z_hi = z_face(kmin + m + 1);
            const amrex::Real dz_computed = z_hi - z_lo;
            dz_level(m) = (dz_computed > 0.0 && amrex::Math::isfinite(dz_computed)) ? dz_computed : dz_uniform;
            z_level(m)  = 0.5 * (z_lo + z_hi) - z_surface;
        }
    } else {
        for (int m = 0; m < nlev; ++m) {
            dz_level(m) = dz_uniform;
            z_level(m)  = (static_cast<amrex::Real>(kmin - kbot + m) + 0.5) * dz_uniform;
        }
    }

    const amrex::Real cos_zenith = two_stream_cos_zenith(i, j, rad_choice, has_latlon, lat_arr, lon_arr);
    if (cos_zenith_out != nullptr) { *cos_zenith_out = cos_zenith; }

    // Top-of-atmosphere irradiance of this call (fixed, or 1360.9 W/m^2
    // times the Earth-Sun distance factor of the date; set by the driver).
    const amrex::Real S0 = rad_choice.S0;
    const amrex::Real tau_sw_base = rad_choice.tau_per_layer;
    const amrex::Real tau_lw_base = rad_choice.tau_lw_per_layer;

    amrex::Real local_max_heating = 0.0;

    // Zero-initialize this column's heating rate output (covers the
    // sw_enabled=false and lw_enabled=false cases), and the interface fluxes
    // when they are wanted (a disabled band or night leaves zeros).
    for (int k = kbot; k <= kmax; ++k) {
        qheating_arr(i, j, k, 0) = 0.0;
        qheating_arr(i, j, k, 1) = 0.0;
    }
    if (rad_flux_out != nullptr) {
        for (int k = kbot; k <= kmax + 1; ++k) {
            for (int comp = 0; comp < 4; ++comp) { (*rad_flux_out)(i, j, k, comp) = 0.0; }
        }
    }
    sw_down_toa = (rad_choice.sw_enabled && cos_zenith > 0.0) ? S0 * cos_zenith : 0.0;

    // Under a roof the column holds nothing: the beam a caller reads from the scratch
    // (the building faces' canopy forcing) is zero there, like the fluxes above.
    // (A building that fills the column leaves every interface without a beam, the top one too.)
    const int k_dark = (nlev <= 0) ? kmax + 1 : kmin - 1;
    for (int k = kbot; k <= k_dark; ++k) {
        scratch(i, j, k, TwoStreamScratch::F_DIR) = 0.0;
    }
    // A building that fills the column to the top leaves no layer to sweep.
    if (nlev <= 0) {
        max_heating_rate = 0.0;
        sw_surface_flux = 0.0;
        sw_up_toa = 0.0;
        lw_net_surface = 0.0;
        lw_up_toa = 0.0;
        if (sw_beam_absorbed_out != nullptr) { *sw_beam_absorbed_out = 0.0; }
        return;
    }

    // ========================================================================
    // SHORTWAVE. Interfaces m = 0 (surface) .. nlev (TOA); layer m lies
    // between interfaces m and m+1.
    //  1. Direct beam F_dir(m) by Beer-Lambert from the TOA downward.
    //  2. Adding method, upward pass: A(m) is the albedo of everything below
    //     interface m for diffuse light, S(m) the upward diffuse flux at m
    //     produced by the direct beam illuminating everything below m. The
    //     surface starts the recursion with A(0) = diffuse albedo and
    //     S(0) = direct albedo * F_dir(0).
    //  3. Downward pass from the TOA (no incident diffuse flux): diffuse
    //     downward d(m), diffuse upward u(m) = A(m) d(m) + S(m), and the net
    //     flux F_dir + d - u whose divergence gives the heating rate.
    // ========================================================================
    amrex::Real tau_sw_cum = 0.0;          // Column SW optical depth accumulated from the top
    amrex::Real sw_surface_absorbed = 0.0; // absorbed direct + diffuse at the surface
    amrex::Real sw_up_at_toa = 0.0;        // u(nlev)
    // Direct-beam albedo (per column, LSM field or fallback) and diffuse albedo
    // (surface_albedo_sw_diffuse, or the direct value when negative).
    // A roof reflects the beam and the diffuse light alike (one albedo per face).
    const TwoStreamSurfaceAlbedos ground_albedos = resolve_two_stream_surface_albedos(
        i, j, hetero_alb_sw, rad_choice, has_hetero_alb_sw,
        slm_alb_dir_vis, slm_alb_dir_nir, slm_alb_dif_vis, slm_alb_dif_nir);
    // A roof owns its boundary properties and must not inherit the underlying land
    // column's albedos.
    const amrex::Real alb_dir = on_roof ? roof->albedo : ground_albedos.direct;
    const amrex::Real alb_dif = on_roof ? roof->albedo : ground_albedos.diffuse;

    if (rad_choice.sw_enabled && cos_zenith > 0.0) {

        // 1. Per-layer optical depth and the direct beam on the interfaces.
        F_dir(nlev) = S0 * cos_zenith;
        for (int k = kmax; k >= kmin; --k) {
            const int m = k - kmin;
            amrex::Real omega_m = 0.0, g_m = 0.0;
            diagnose_layer_optics(i, j, k, dz_level(m), z_level(m), state_arr, tau_sw_base,
                                  /*is_sw=*/true, cloudy, rad_choice, tau_sw_level(m), omega_m, g_m);
            tau_sw_cum += tau_sw_level(m);
            F_dir(m) = compute_sw_direct_flux(tau_sw_cum, S0, cos_zenith);
        }

        // Two-stream properties of layer m (evaluated in both passes).
        auto layer_props = [&](int m) {
            amrex::Real tau_m = 0.0, omega = 0.0, g = 0.0;
            diagnose_layer_optics(i, j, kmin + m, dz_level(m), z_level(m), state_arr, tau_sw_base,
                                  /*is_sw=*/true, cloudy, rad_choice, tau_m, omega, g);
            return compute_sw_layer_two_stream(tau_sw_level(m), omega, g, cos_zenith);
        };

        // The beam the lower boundary takes: all of it at the ground (a shadow there is the
        // ground balance's), the lit share on a roof a taller building shades.
        const amrex::Real beam_sfc = on_roof ? roof->lit * F_dir(0) : F_dir(0);

        // 2. Upward pass of the adding method.
        A(0) = alb_dif;
        S(0) = alb_dir * beam_sfc;
        for (int m = 0; m < nlev; ++m) {
            const TwoStreamLayerSW L = layer_props(m);
            amrex::Real denom = 1.0 - L.R_dif * A(m);
            if (denom < 1.0e-12) denom = 1.0e-12;
            A(m + 1) = L.R_dif + L.T_dif * L.T_dif * A(m) / denom;
            S(m + 1) = L.R_dir * F_dir(m + 1)
                     + L.T_dif * (S(m) + A(m) * L.T_dir * F_dir(m + 1)) / denom;
        }

        // 3. Downward pass: fluxes on the interfaces and layer heating rates.
        amrex::Real d_above = 0.0;          // No diffuse flux incident at the TOA
        amrex::Real u_above = S(nlev);
        sw_up_at_toa = u_above;
        amrex::Real F_net_above = F_dir(nlev) + d_above - u_above;
        if (rad_flux_out != nullptr) {
            (*rad_flux_out)(i, j, kmax + 1, 0) = u_above;      // SW up at the top of the atmosphere
            (*rad_flux_out)(i, j, kmax + 1, 1) = F_dir(nlev);  // SW down at the top: the incident beam
        }
        for (int k = kmax; k >= kmin; --k) {
            const int m = k - kmin;
            const TwoStreamLayerSW L = layer_props(m);
            amrex::Real denom = 1.0 - L.R_dif * A(m);
            if (denom < 1.0e-12) denom = 1.0e-12;

            const amrex::Real d_m = (L.T_dif * d_above + L.T_dir * F_dir(m + 1) + L.R_dif * S(m)) / denom;
            const amrex::Real u_m = A(m) * d_m + S(m);
            const amrex::Real F_net_m = F_dir(m) + d_m - u_m;
            if (rad_flux_out != nullptr) {
                (*rad_flux_out)(i, j, k, 0) = u_m;              // SW up at the lower interface of layer k
                (*rad_flux_out)(i, j, k, 1) = F_dir(m) + d_m;   // SW down, direct plus diffuse
            }

            amrex::Real rho = state_arr(i, j, k, Rho_comp);
            if (rho <= 0.0 || !amrex::Math::isfinite(rho)) rho = 1.0;

            // dT/dt from the flux divergence, stored as dtheta/dt = (dT/dt)/pi
            // (the RhoTheta source term and RRTMGP use the same convention).
            const amrex::Real Q_sw = compute_sw_heating_rate(F_net_above, F_net_m,
                                                             dz_level(m), rho, cp_air)
                                     * get_inverse_exner(i, j, k, state_arr);
            qheating_arr(i, j, k, 0) = Q_sw;
            local_max_heating = std::max(local_max_heating, std::abs(Q_sw));

            d_above = d_m;
            F_net_above = F_net_m;
            if (m == 0) {
                sw_surface_absorbed = (1.0 - alb_dir) * beam_sfc + (1.0 - alb_dif) * d_m;
            }
        }
    }

    // ========================================================================
    // LONGWAVE: interface flux profiles, index m = 0 at the surface and
    // m = nlev at the TOA.
    // ========================================================================

    if (rad_choice.lw_enabled) {
        // Downward sweep: TOA -> surface. Also caches the per-layer LW optical
        // depth for the upward sweep.
        F_lw_down_iface(nlev) = 0.0;  // No incoming LW from space
        for (int k = kmax; k >= kmin; --k) {
            const int m = k - kmin;

            amrex::Real rho       = state_arr(i, j, k, Rho_comp);
            amrex::Real rho_theta = state_arr(i, j, k, RhoTheta_comp);
            if (rho <= 0.0 || !amrex::Math::isfinite(rho)) rho = 1.0;
            if (rho_theta <= 0.0 || !amrex::Math::isfinite(rho_theta)) rho_theta = 288.15;
            amrex::Real qv = get_qv_from_state(i, j, k, state_arr);
            amrex::Real T_layer = get_temperature_from_rhotheta(rho_theta, rho, qv);

            tau_lw_level(m) = diagnose_layer_tau(i, j, k, dz_level(m), z_level(m),
                                                 state_arr, tau_lw_base, /*is_sw=*/false, cloudy,
                                                 rad_choice);

            F_lw_down_iface(m) = compute_lw_flux_down(F_lw_down_iface(m + 1), T_layer, sigma, tau_lw_level(m));
        }

        // Upward sweep: surface -> TOA. The surface emits eps * sigma * T_s^4
        // and reflects the fraction (1 - eps) of the downwelling flux that
        // reaches it (gray surface, Kirchhoff's law).
        if (on_roof) {
            F_lw_up_iface(0) = gray_surface_lw_up(roof->emissivity, roof->temperature, F_lw_down_iface(0), sigma);
        } else {
            bool t_sfc_from_surface_layer = false;
            amrex::Real t_surface = resolve_surface_temp_k(
                i, j, lsm_t_sfc, has_lsm_t_sfc, seb_t_sfc, has_seb_t_sfc,
                surface_layer_theta, has_surface_layer, rad_choice,
                t_sfc_from_surface_layer);
            // The surface layer carries a potential temperature (MOST works in
            // theta); the emission needs the temperature, so convert with the
            // physical surface pressure diagnosed from the lowest atmospheric
            // cell.
            if (t_sfc_from_surface_layer) {
                const amrex::Real rho = state_arr(i, j, kmin, Rho_comp);
                const amrex::Real rho_theta = state_arr(i, j, kmin, RhoTheta_comp);
                const amrex::Real qv = get_qv_from_state(i, j, kmin, state_arr);
                const amrex::Real delta_z = z_level(0);
                const amrex::Real pressure = erf_surface_temperature::pressure_at_surface(
                    rho, rho_theta, qv, delta_z);
                if (!erf_surface_temperature::theta_to_temperature(
                        t_surface, pressure, rad_choice.rdOcp, t_surface)) {
                    t_surface = rad_choice.t_sfc_default;
                }
            }
            amrex::Real emiss_lw  = resolve_surface_emissivity_lw(i, j, hetero_emiss_lw, rad_choice, has_hetero_emiss_lw);
            F_lw_up_iface(0) = gray_surface_lw_up(emiss_lw, t_surface, F_lw_down_iface(0), sigma);
        }
        for (int k = kmin; k <= kmax; ++k) {
            const int m = k - kmin;

            amrex::Real rho       = state_arr(i, j, k, Rho_comp);
            amrex::Real rho_theta = state_arr(i, j, k, RhoTheta_comp);
            if (rho <= 0.0 || !amrex::Math::isfinite(rho)) rho = 1.0;
            if (rho_theta <= 0.0 || !amrex::Math::isfinite(rho_theta)) rho_theta = 288.15;
            amrex::Real qv = get_qv_from_state(i, j, k, state_arr);
            amrex::Real T_layer = get_temperature_from_rhotheta(rho_theta, rho, qv);

            F_lw_up_iface(m + 1) = compute_lw_flux_up(F_lw_up_iface(m), T_layer, sigma, tau_lw_level(m));
        }

        // Per-level LW heating rate from the net-flux divergence across
        // each layer (bottom interface m, top interface m+1).
        for (int k = kmin; k <= kmax; ++k) {
            const int m = k - kmin;
            amrex::Real rho = state_arr(i, j, k, Rho_comp);
            if (rho <= 0.0 || !amrex::Math::isfinite(rho)) rho = 1.0;
            if (rad_flux_out != nullptr) {
                (*rad_flux_out)(i, j, k, 2) = F_lw_up_iface(m);    // LW up at the lower interface of layer k
                (*rad_flux_out)(i, j, k, 3) = F_lw_down_iface(m);  // LW down
                if (k == kmax) {
                    (*rad_flux_out)(i, j, kmax + 1, 2) = F_lw_up_iface(nlev);    // outgoing LW at the top
                    (*rad_flux_out)(i, j, kmax + 1, 3) = F_lw_down_iface(nlev);  // zero: nothing comes in from space
                }
            }

            amrex::Real F_net_top = F_lw_up_iface(m + 1) - F_lw_down_iface(m + 1);
            amrex::Real F_net_bot = F_lw_up_iface(m)     - F_lw_down_iface(m);

            // dT/dt from the net-flux divergence, stored as dtheta/dt = (dT/dt)/pi.
            amrex::Real Q_lw = compute_lw_heating_rate(F_net_top, F_net_bot, dz_level(m), rho, cp_air)
                               * get_inverse_exner(i, j, k, state_arr);
            qheating_arr(i, j, k, 1) = Q_lw;

            amrex::Real Q_sw_here = qheating_arr(i, j, k, 0);
            local_max_heating = std::max(local_max_heating, std::abs(Q_sw_here) + std::abs(Q_lw));
        }
    }

    // ========================================================================
    // SURFACE AND DIAGNOSTICS
    // ========================================================================
    if (sw_beam_absorbed_out != nullptr) {
        // Select the beam before any arithmetic: with the shortwave off or the sun down
        // the scratch was never written, and a product formed ahead of the selection
        // would raise the invalid flag on its signaling NaN.
        const bool lit = rad_choice.sw_enabled && cos_zenith > 0.0;
        const amrex::Real beam_low = lit ? F_dir(0) : amrex::Real(0.0);
        const amrex::Real beam_taken = on_roof ? roof->lit * beam_low : beam_low;
        *sw_beam_absorbed_out = (amrex::Real(1.0) - alb_dir) * beam_taken;
    }
    if (rad_choice.sw_enabled) {
        // Absorbed direct plus diffuse (see the SW block above)
        sw_surface_flux = sw_surface_absorbed;
        sw_up_toa = sw_up_at_toa;
    } else {
        sw_surface_flux = 0.0;
        sw_up_toa = 0.0;
    }

    if (rad_choice.lw_enabled) {
        amrex::Real F_lw_up_sfc   = F_lw_up_iface(0);
        amrex::Real F_lw_down_sfc = F_lw_down_iface(0);
        lw_up_toa = F_lw_up_iface(nlev);
        lw_net_surface = F_lw_up_sfc - F_lw_down_sfc;
    } else {
        lw_net_surface = 0.0;
        lw_up_toa = 0.0;
    }

    max_heating_rate = local_max_heating;
}

#endif // ERF_TWO_STREAM_COLUMN_H_
