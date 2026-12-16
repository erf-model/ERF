#ifndef ERF_RAD_STRUCT_H_
#define ERF_RAD_STRUCT_H_

#include <cmath>
#include <string>
#include <iostream>

#include <AMReX_ParmParse.H>
#include <AMReX_ParallelDescriptor.H>
#include <AMReX_Print.H>
#include <AMReX_Gpu.H>
#include <ERF_IndexDefines.H>
#include <ERF_TurbStruct.H>
#include <ERF_NoahMPSoilTable.H>
#include <ERF_NoahMPVegetationTable.H>
#include <ERF_SimplifiedSEB.H>
#include <cstdio>

/**
 * @file ERF_RadStruct.H
 * @brief Radiation model type and control parameters.
 */

/**
 * @brief Optical depth profile type for the two-stream solver.
 *
 * - Constant: tau_per_layer / tau_lw_per_layer applied uniformly at every
 *   level, independent of layer thickness.
 * - CloudLayer: an additional cloud optical depth is added within
 *   [cloud_base_height_m, cloud_top_height_m], on top of the clear-sky
 *   background tau_per_layer / tau_lw_per_layer.
 */
AMREX_ENUM(TauProfileType, Constant, CloudLayer);

/**
 * @brief Aerosol optical depth profile type for the two-stream solver.
 *
 * - Constant: uniform aerosol tau_per_layer applied at every level.
 * - Exponential: aerosol tau decays exponentially with height via
 *   tau_aerosol(k) = tau_surface * exp(-z(k) / scale_height).
 * - Table: aerosol tau prescribed per level via lookup (future extension).
 */
AMREX_ENUM(AerosolProfileType, Constant, Exponential, Table);

/**
 * @brief How the clear-sky optical depth of a layer is obtained.
 *
 * - PerLayer: the fixed tau_per_layer / tau_lw_per_layer for every layer
 *   regardless of its thickness (the original model; the column optical
 *   depth then scales with the number of vertical cells).
 * - Mass: from the layer mass path, tau = rho dz (k_dry + k_vapor qv + ...),
 *   so the column optical depth is set by the atmosphere, not by the grid.
 *   Shortwave uses sw_kabs_dry, sw_kscat_dry (Rayleigh, scattering),
 *   sw_kabs_vapor and sw_kext_cloud with sw_cloud_omega / sw_cloud_g;
 *   longwave uses lw_kabs_dry, lw_kabs_vapor and lw_kabs_cloud.
 */
AMREX_ENUM(TauModel, PerLayer, Mass);

/**
 * @brief Where the simplified surface energy balance takes its sensible (H) and
 * latent (LE) heat fluxes from when no land-surface model supplies them.
 *
 * - SurfaceLayer: the fluxes the lower surface layer applies to the air, in
 *   W/m^2 (the same conversion as the sensible_heat_flux / latent_heat_flux 2D
 *   outputs), so the ground loses what the air receives. Used only where a zlo
 *   surface layer exists and applies a flux; otherwise the scalar defaults.
 * - Defaults: the constants seb_hfx_default and seb_lh_default everywhere.
 */
AMREX_ENUM(SEBTurbulentFluxSource, SurfaceLayer, Defaults);

/**
 * @brief Where the force-restore surface takes its rain from (ERF_ForceRestoreHydrology.H).
 *
 * - None: no rain reaches the soil (the balance as before).
 * - Microphysics: the change over each step of the microphysics scheme's surface
 *   precipitation accumulation, as liquid water (snow, graupel and hail count with their
 *   liquid-water equivalent).
 */
AMREX_ENUM(SEBPrecipitationSource, None, Microphysics);

/** Inputs shared by RRTMGP and the topographic surface correction. */
struct RRTMGPSolarChoice
{
  amrex::Real fixed_mu = -9999.0;
  amrex::Real latitude = 39.809860;
  amrex::Real longitude = -98.555183;
  int radiation_interval = 1;

  void read (const std::string& prefix)
  {
    amrex::ParmParse pp(prefix);
    pp.queryAdd("fixed_solar_zenith_angle", fixed_mu);
    pp.queryAdd("rad_cons_lat", latitude);
    pp.queryAdd("rad_cons_lon", longitude);
    pp.queryAdd("rad_freq_in_steps", radiation_interval);
    if (!std::isfinite(latitude) || latitude < -90.0 || latitude > 90.0) {
      amrex::Abort("erf.rad_cons_lat = " + std::to_string(latitude) +
                   " must lie in [-90, 90] degrees.");
    }
    if (!std::isfinite(longitude) || longitude < -180.0 || longitude > 180.0) {
      amrex::Abort("erf.rad_cons_lon = " + std::to_string(longitude) +
                   " must lie in [-180, 180] degrees.");
    }
    if (fixed_mu > 1.0) {
      amrex::Abort("erf.fixed_solar_zenith_angle = " + std::to_string(fixed_mu) +
                   " is the cosine of the solar zenith angle and cannot exceed 1; 60 degrees is 0.5.");
    }
  }
};

/** Inputs for the optional terrain and immersed-building correction of land forcing. */
struct TopographicShadingChoice
{
  bool slope_rad = false;
  bool topo_shading = false;
  bool if_building_shading = false;
  amrex::Real shadlen = 25000;
  // TwoStream sweeps every ERF step.  A nonzero interval limits the expensive
  // ray tracing while still applying the current direct flux and slope factor
  // on each sweep.  Zero (the default) refreshes on every TwoStream sweep.
  amrex::Real shading_update_interval = 0;
  amrex::Real fixed_mu = 0;
  amrex::Real fixed_azimuth = -1; // degrees clockwise from geographic north
  amrex::Real latitude = 0;
  amrex::Real longitude = 0;
  int radiation_interval = 0;

  bool active () const { return slope_rad || topo_shading || if_building_shading; }
  void read (const std::string& prefix, amrex::Real solar_fixed_mu,
             amrex::Real solar_latitude, amrex::Real solar_longitude,
             int solar_radiation_interval);
};

/**
 * @brief Container holding radiation-related choices and parameters.
 *
 * Manages the runtime selection and configuration of radiation solvers.
 *
 * The two-stream solver builds up from a clear-sky, no-scattering column of
 * uniform optical depth. On top of that it offers height-varying optical
 * depth (a cloud layer) with cloud-fraction masking, which blends clear-sky
 * and cloudy-column fluxes, and a diffuse shortwave component from a
 * two-stream scattering approximation parameterized by single-scattering
 * albedo and asymmetry factor, with independent clear-sky and cloud values.
 * Every addition is off by default, so the defaults reproduce the plain
 * clear-sky column.
 */
struct RadChoice
{
public:
  /**
   * @brief True when erf.radiation_model = TwoStream. Set by init_params from
   * the model SolverChoice read; the erf.radiation.* sub-options are read only then.
   */
  bool enabled = false;

  /**
   * @brief True when erf.radiation_model = RRTMGP drives the force-restore ground
   * (ForceRestoreRRTMGP): set by init_params when an erf.radiation.seb_* switch is on
   * with RRTMGP.
   */
  bool rrtmgp_drives_seb = false;

  /**
   * @brief True when the radiation model drives the force-restore ground
   * (ForceRestoreLand): the two-stream model, or RRTMGP (rrtmgp_drives_seb). The
   * erf.radiation.seb_* inputs are read only then.
   */
  [[nodiscard]] bool seb_radiation_selected () const { return enabled || rrtmgp_drives_seb; }

  /**
   * @brief Enable shortwave (solar) radiation computation.
   * Only used by the two-stream model.
   */
  bool sw_enabled = true;

  /**
   * @brief Enable longwave (thermal) radiation computation.
   * Only used by the two-stream model.
   */
  bool lw_enabled = true;

  /**
   * @brief Shortwave optical depth per layer (constant for all layers).
   * Used in Beer-Lambert direct-beam formula.
   * Only used by the two-stream model.
   */
  amrex::Real tau_per_layer = 0.05;

  /**
   * @brief Longwave optical depth per layer (constant for all layers).
   * Used in gray-gas LW two-stream solver.
   * Only used by the two-stream model.
   */
  amrex::Real tau_lw_per_layer = 1.0;

  /**
   * @name Inputs shared with the RRTMGP interface
   * The two-stream model reads the sun, site and surface-temperature inputs
   * under the same keys, with the same meaning, as the RRTMGP interface
   * (Source/Radiation/RRTMGP/ERF_Radiation.H), so a deck switches
   * between the two models by changing erf.radiation_model alone.
   * @{
   */

  /**
   * @brief erf.fixed_solar_zenith_angle: the COSINE of the solar zenith
   * angle (mu0), as RRTMGP takes it, applied to every column when > 0.
   * Otherwise (default) the sun follows the calendar: start_datetime sets
   * the date and time, the position is evaluated at rad_cons_lat/lon or at
   * the per-column latitude and longitude when the grid carries them.
   */
  amrex::Real fixed_solar_zenith_angle = -9999.0;

  /**
   * @brief erf.fixed_total_solar_irradiance: top-of-atmosphere irradiance
   * [W/m^2] when >= 0. Otherwise (default) 1360.9 W/m^2 scaled by the
   * Earth-Sun distance factor of the date, as RRTMGP does.
   */
  amrex::Real fixed_total_solar_irradiance = -9999.0;

  /**
   * @brief erf.rad_t_sfc: surface temperature [K] used as the longwave
   * boundary condition wherever no land-surface model, surface layer or
   * prognostic surface energy balance supplies one; also the initial value
   * of the prognostic surface temperature. Required, as for RRTMGP.
   */
  amrex::Real rad_t_sfc = -1.0;

  /** @brief erf.rad_cons_lat / erf.rad_cons_lon: site latitude and longitude [degrees] when the grid has no lat/lon fields (RRTMGP defaults). */
  amrex::Real rad_cons_lat = 39.809860;
  amrex::Real rad_cons_lon = -98.555183;

  /**
   * @brief erf.rad_orbital_year and the orbital overrides: negative means
   * the year of the timestamp and the Berger (1978) values for that year.
   */
  int rad_orbital_year = -9999;
  amrex::Real rad_orbital_eccentricity = -9999.0;
  amrex::Real rad_orbital_obliquity = -9999.0;
  amrex::Real rad_orbital_mvelp = -9999.0;
  /** @} */

  /**
   * @brief Optical depth model: "per_layer" (default, fixed tau per layer)
   * or "mass" (from the layer mass path in both bands; see TauModel).
   */
  TauModel tau_model = TauModel::PerLayer;

  /** @brief Mass model, SW: dry-air gray absorption coefficient [m^2/kg]. */
  amrex::Real sw_kabs_dry = 4.0e-6;

  /** @brief Mass model, SW: dry-air (Rayleigh) scattering coefficient [m^2/kg], omega = 1, g = 0. */
  amrex::Real sw_kscat_dry = 3.0e-6;

  /** @brief Mass model, SW: water-vapor gray absorption coefficient [m^2/kg]. */
  amrex::Real sw_kabs_vapor = 4.0e-3;

  /** @brief Mass model, SW: cloud-water extinction coefficient [m^2/kg] (~1500/r_e[um]: 150 for r_e = 10 um). */
  amrex::Real sw_kext_cloud = 150.0;

  /** @brief Mass model, SW: cloud-water single-scattering albedo. */
  amrex::Real sw_cloud_omega = 0.9999;

  /** @brief Mass model, SW: cloud-water asymmetry factor. */
  amrex::Real sw_cloud_g = 0.85;

  /**
   * @brief Gray longwave optical depth from the layer mass path instead of
   * the fixed tau_lw_per_layer (also selected by tau_model = mass):
   *   tau_lw(k) = rho dz (lw_kabs_dry + lw_kabs_vapor qv + lw_kabs_cloud qc)
   * The cloud term is the Stephens (1978) emissivity, eps = 1 - exp(-a LWP)
   * with a = 0.158 m^2/g, written as an optical depth. The column optical
   * depth is then independent of the vertical resolution. The cloud-band,
   * moisture-coefficient and aerosol additions still apply on top.
   * Default false keeps tau_lw_per_layer.
   */
  bool lw_mass_absorption_enable = false;

  /** @brief Dry-air gray LW mass absorption coefficient [m^2/kg]. */
  amrex::Real lw_kabs_dry = 1.0e-4;

  /** @brief Water-vapor gray LW mass absorption coefficient [m^2/kg]. */
  amrex::Real lw_kabs_vapor = 0.1;

  /** @brief Cloud-water LW mass absorption coefficient [m^2/kg] (Stephens 1978: 0.158 m^2/g). */
  amrex::Real lw_kabs_cloud = 158.0;

  /**
   * @brief Debug verbosity level (0=off, 1+=debug output).
   * Gated debug prints only emit when this is >= 1.
   */
  int verbosity = 0;

  /**
   * @brief Output file path for radiation diagnostics CSV.
   * Paths are relative to the simulation working directory.
   */
  std::string diag_file = "radiation_diag.dat";

  /**
   * @brief Master switch for radiation diagnostics emission.
   * When false, no diagnostics output (stdout/tagged/regtest/csv).
   * Default false: a run that did not ask for the diagnostics should not
   * write a CSV row and a stdout block on every step. The per-stream
   * switches below stay on by default, so setting this one input to true
   * turns the whole set on.
   */
  bool diag_enable = false;

  /**
   * @brief Enable human-readable stdout diagnostics block.
   * Controls tagged [RAD][...] debug line emission (when verbosity >= 1).
   * Default true.
   */
  bool diag_stdout_enable = true;

  /**
   * @brief Enable tagged [RAD][...] debug lines.
   * Controls emission of bracketed-tag debug output.
   * Default true.
   */
  bool diag_tagged_enable = true;

  /**
   * @brief Enable RADIATION_DIAG: line emission.
   * Controls regtest-parsing diagnostics line.
   * Default true.
   */
  bool diag_regtest_line_enable = true;

  /**
   * @brief Enable CSV file append behavior.
   * When false, no file writes; other enabled streams may still print.
   * Default true.
   */
  bool diag_csv_enable = true;

  /**
   * @brief Call-site filtering mode: "both" (pre+post rows),
   * "pre_only", or "post_only".
   */
  std::string diag_callsite_mode = "both";

  /**
   * @brief Tolerance for time equality in duplicate guard [s].
   * Times within this tolerance are considered equal.
   * Default 1e-12.
   */
  amrex::Real diag_dedup_tol = 1.0e-12;

  /**
   * @brief Optical depth profile type: "constant" (default,
   * the thickness-independent tau) or "cloud_layer" (adds height-varying
   * cloud optical depth between cloud_base_height_m and cloud_top_height_m).
   */
  TauProfileType tau_profile_type = TauProfileType::Constant;

  /**
   * @brief Cloud layer base height [m]. Only used when
   * tau_profile_type == CloudLayer.
   */
  amrex::Real cloud_base_height_m = 500.0;

  /**
   * @brief Cloud layer top height [m]. Only used when
   * tau_profile_type == CloudLayer. Must be >= cloud_base_height_m.
   */
  amrex::Real cloud_top_height_m = 1000.0;

  /**
   * @brief Additional optical depth per layer contributed by the
   * cloud, added on top of the clear-sky tau_per_layer/tau_lw_per_layer
   * background within [cloud_base_height_m, cloud_top_height_m]. Only used
   * when tau_profile_type == CloudLayer.
   */
  amrex::Real cloud_tau_per_layer = 0.5;

  /**
   * @brief Cloud fraction in [0, 1] used to blend clear-sky and
   * cloudy-column fluxes: F = (1 - cloud_fraction) * F_clear +
   * cloud_fraction * F_cloudy. Default 0.0 (fully clear sky), which
   * reduces exactly to the clear-sky column regardless of tau_profile_type.
   */
  amrex::Real cloud_fraction = 0.0;

  /**
   * @brief Clear-sky (background gas) single-scattering albedo
   * in [0, 1] for the SW diffuse (scattering) two-stream calculation.
   * Default 0.0 means the clear-sky column is purely absorbing, and the
   * diffuse SW contribution from the clear-sky column is exactly zero —
   * reducing exactly to the direct-beam-only result.
   * Only used by the two-stream model and sw_enabled == true.
   */
  amrex::Real single_scattering_albedo = 0.0;

  /**
   * @brief Clear-sky (background gas) scattering asymmetry
   * factor in [-1, 1] (0 = isotropic scattering, close to 1 = strongly
   * forward-scattering). Only meaningful when single_scattering_albedo
   * > 0. Default 0.0.
   */
  amrex::Real asymmetry_factor = 0.0;

  /**
   * @brief Cloud single-scattering albedo in [0, 1], used
   * instead of single_scattering_albedo for levels where the
   * cloud-layer optical depth enhancement applies (i.e., within
   * [cloud_base_height_m, cloud_top_height_m] on the "cloudy" column
   * evaluation). Default 0.0 leaves the cloud band non-scattering
   * for SW_Cloud_Layer unless explicitly configured otherwise. Typical
   * liquid water cloud values are close to 1 (e.g., 0.9999).
   * Only used when tau_profile_type == CloudLayer.
   */
  amrex::Real cloud_single_scattering_albedo = 0.0;

  /**
   * @brief Cloud scattering asymmetry factor in [-1, 1], used
   * instead of asymmetry_factor for levels where the cloud-layer
   * optical depth enhancement applies. Default 0.0. Typical liquid water
   * cloud droplet values are around 0.85 (strongly forward-scattering).
   * Only meaningful when cloud_single_scattering_albedo > 0.
   */
  amrex::Real cloud_asymmetry_factor = 0.0;

  /**
   * @brief Shortwave surface albedo fallback [0, 1] for per-column
   * heterogeneous-surface-property resolution. Used when per-column LSM/radiation
   * interface albedo field is unavailable or invalid. Default 0.3 represents
   * typical land/water reflectivity. Only used when hetero surface fields not
   * present or disabled.
   */
  amrex::Real surface_albedo_sw = 0.3;

  /**
   * @brief Shortwave surface albedo for diffuse light [0,1]. A negative
   * value (default) uses surface_albedo_sw for both direct and diffuse light.
   */
  amrex::Real surface_albedo_sw_diffuse = -1.0;
  // Gray SW has no spectrum. This assumed fraction partitions both direct and
  // diffuse forcing for SLM and combines its VIS/NIR albedos for the sweep.
  amrex::Real sw_visible_fraction = 0.5;

  /**
   * @brief Longwave surface emissivity fallback [0, 1] for per-column
   * heterogeneous-surface-property resolution. Used when per-column LSM/radiation
   * interface emissivity field is unavailable or invalid. Default 0.99 represents
   * typical land/water/ice emissivity (nearly blackbody). Only used when hetero
   * surface fields not present or disabled.
   */
  amrex::Real surface_emissivity_lw = 0.99;

  /**
   * @brief Master switch for simplified SEB infrastructure.
   * When false (default), no SEB MultiFabs are allocated and behavior is unchanged.
   */
  bool seb_enable = false;

  /**
   * @brief Take the SEB's net surface shortwave and longwave fluxes from the
   * two-stream sweep itself (per column, absorbed fluxes positive) wherever
   * the LSM does not expose them. When false (default) those fluxes are the
   * LSM fields or, without an LSM, the seb_sw_flux_default and
   * seb_lw_flux_default constants. Sensible, latent and ground heat fluxes
   * are unaffected.
   */
  bool seb_use_radiation_fluxes = false;

  /**
   * @brief Fallback SEB surface net shortwave flux [W/m^2].
   */
  amrex::Real seb_sw_flux_default = 0.0;

  /**
   * @brief Fallback SEB surface net longwave flux [W/m^2].
   */
  amrex::Real seb_lw_flux_default = 0.0;

  /**
   * @brief Source of the SEB's sensible and latent heat fluxes when no
   * land-surface model supplies them: "surface_layer" (default) or "defaults".
   * See SEBTurbulentFluxSource.
   */
  SEBTurbulentFluxSource seb_turbulent_flux_source = SEBTurbulentFluxSource::SurfaceLayer;

  /**
   * @brief Two-way coupling with the zlo surface layer: the surface layer takes
   * its land surface temperature from the SEB's prognostic skin temperature T_s
   * (converted to potential temperature), so its sensible heat flux responds to
   * T_s. Requires seb_prognostic_enable and seb_turbulent_flux_source =
   * surface_layer. Default false: the surface layer keeps its own temperature.
   */
  bool seb_surface_layer_uses_skin = false;

  /**
   * @brief At a fresh start, the skin temperature T_s of a land column begins at the skin
   * temperature of the initial file (TSK of a wrfinput file, SKINTEMP of a metgrid file)
   * in place of rad_t_sfc. A water column keeps rad_t_sfc. Requires seb_prognostic_enable
   * (without it T_s is reset to rad_t_sfc at every radiation step) and an initial file
   * with the field; a land value that is not finite or lies outside
   * [seb_prognostic_t_min_k, seb_prognostic_t_max_k] stops the run. Not used on a restart:
   * the checkpoint holds T_s. Default false: every column begins at rad_t_sfc.
   */
  bool seb_init_skin_from_file = false;

  /**
   * @brief At a fresh start, the deep (restoring) temperature T_deep of a land column is
   * the deep soil temperature of the wrfinput file (TMN) in place of seb_t_deep_default. A
   * water column keeps seb_t_deep_default. T_deep is then part of the state of the
   * balance: it is not reset to seb_t_deep_default, it follows the grids through a regrid
   * and it is written to the checkpoint and read back. Without seb_deep_prognostic_enable
   * a column holds its value for the run; with it the file's value is the first value of
   * the evolving T_deep. Requires seb_prognostic_enable and a wrfinput file with TMN; a
   * land value that is not finite or lies outside [seb_prognostic_t_min_k,
   * seb_prognostic_t_max_k] stops the run. Default false: T_deep is seb_t_deep_default in
   * every column.
   */
  bool seb_init_t_deep_from_file = false;

  /**
   * @brief At a fresh start, the soil water of a land column is the soil moisture profile
   * of the wrfinput file (SMOIS, with the layer thicknesses DZS) in place of
   * seb_q_sfc_default and seb_q_deep_default: q_s is the thickness-weighted mean over the
   * top seb_moisture_layer_depth_m, q_deep the mean over the top seb_deep_layer_depth_m
   * (ERF_SEBSoilInit.H). A water column keeps the defaults. q_deep is then part of the
   * state of the balance: it is not reset to seb_q_deep_default, it follows the grids
   * through a regrid and it is written to the checkpoint and read back. Without
   * seb_deep_prognostic_enable a column holds its q_deep for the run; with it the file's
   * value is the first value of the reservoir. Requires seb_prognostic_enable and a
   * wrfinput file with SMOIS and DZS whose layers reach seb_deep_layer_depth_m; a land
   * mean that is not finite, lies outside [seb_prognostic_q_min, seb_prognostic_q_max] or,
   * with a porosity, above it stops the run. Default false: q_s and q_deep begin at the
   * defaults in every column.
   */
  bool seb_init_soil_moisture_from_file = false;

  /**
   * @brief The shortwave albedo of the ground is, column by column, the background
   * (snow-free) albedo of the wrfinput file (ALBBCK; ALBEDO when the file holds no usable
   * ALBBCK) in place of the one value surface_albedo_sw. Land and water columns alike: the
   * file holds a value for both. The sweep and the balance read it every step; with
   * seb_snow_enable the snow albedo is blended onto it as onto surface_albedo_sw, which
   * needs ALBBCK (ALBEDO already holds the snow of the file's time). A level without a file
   * of its own takes the columns of the level below it, and a restart takes the field from
   * the checkpoint. Requires seb_prognostic_enable (the wrfinput reader keeps the field only
   * then), no land-surface, urban or surface model, and a file whose field is finite and in
   * [0, 1] on every column; a level without the field stops the run. With
   * seb_use_radiation_fluxes = false the balance takes its net fluxes from the
   * seb_*_flux_default inputs, and the field then acts on the sweep only. Default false:
   * the albedo is surface_albedo_sw in every column.
   */
  bool seb_albedo_from_file = false;

  /**
   * @brief The longwave emissivity of the ground is, column by column, the EMISS of the
   * wrfinput file in place of the one value surface_emissivity_lw. A wrfinput file written
   * by real.exe holds no EMISS; a wrfout file does. The rules are those of
   * seb_albedo_from_file. Default false: the emissivity is surface_emissivity_lw in every
   * column.
   */
  bool seb_emissivity_from_file = false;

  /**
   * @brief Two-way coupling of moisture as well: the surface layer takes its land surface
   * mixing ratio from the balance's surface water, so its moisture flux follows the soil
   * and dries as the balance's q_s does. Without seb_soil_type it is
   * beta * q_sat(T_s, p_s) + (1 - beta) * q_air with beta the soil-water factor
   * clamp((q_s - seb_soil_moisture_wilt) / (seb_soil_moisture_fc - seb_soil_moisture_wilt),
   * 0, 1). With seb_soil_type, the bare soil evaporates from its pore air (Noah-MP's
   * relative humidity exp(psi g / (R_v T_s)) times q_sat) through Noah-MP's bare-soil
   * resistance, and with seb_vegetation_type the canopy transpires through its own, each in
   * series with the aerodynamic one (erf_surface_moisture::two_source_surface_mixing_ratio).
   * q_s is then the
   * volumetric water content [m^3/m^3] of the top seb_moisture_layer_depth_m of soil.
   * Requires seb_surface_layer_uses_skin. Default false: the surface layer keeps its own
   * surface moisture (erf.most.surf_moist).
   */
  bool seb_surface_layer_uses_moisture = false;

  /**
   * @brief Wilting point [m^3/m^3]: at or below it the soil-water factor is 0, so the
   * vegetation does not transpire and, without seb_soil_type, the surface does not
   * evaporate (with one, the bare soil's nearly dry pore air keeps it near zero)
   * (seb_surface_layer_uses_moisture; giving it otherwise stops at start-up). Default
   * 0.066, Noah-MP's loam (WLTSMC, STAS soil type 6).
   */
  amrex::Real seb_soil_moisture_wilt = 0.066;

  /**
   * @brief Field capacity [m^3/m^3]: at or above it the soil-water factor is 1, so without
   * seb_soil_type the surface evaporates at the potential rate
   * (seb_surface_layer_uses_moisture; giving it otherwise stops at start-up). Default
   * 0.329, Noah-MP's loam (REFSMC, STAS soil type 6).
   */
  amrex::Real seb_soil_moisture_fc = 0.329;

  /**
   * @brief Noah-MP soil category (STAS, 1-19, not 14 (water), as in NoahmpTable.TBL; see
   * ERF_NoahMPSoilTable.H). The balance takes its wilting point (WLTSMC) and field
   * capacity (REFSMC) -- giving either seb_soil_moisture_wilt or seb_soil_moisture_fc as
   * well is an error --, the surface heat capacity of the soil unless
   * seb_surface_heat_capacity is given, with seb_surface_layer_uses_moisture the bare-soil
   * resistance (vegetation or not), and with seb_surface_layer_uses_skin the surface
   * layer's land roughness unless
   * erf.most.z0 is given. 0 (the default): none of these.
   */
  int seb_soil_type = 0;

  /**
   * @brief Noah-MP land-use category (modified IGBP MODIS, 1-20 except the unvegetated 15,
   * 16 and 17, as in NoahmpTable.TBL; see ERF_NoahMPVegetationTable.H) of the vegetated
   * fraction. With it, the surface's moisture
   * availability comes from a canopy resistance (Jarvis, Noah-MP's parameters RS, RGL, HS,
   * TOPT, RSMAX) for the vegetated fraction and a bare-soil resistance (Noah-MP's
   * Sakaguchi-Zeng form, on seb_soil_type) for the rest, each in series with the
   * aerodynamic one. Needs seb_surface_layer_uses_moisture and seb_soil_type. 0 (the
   * default): bare soil, the soil's resistance alone (f_veg = 0).
   */
  int seb_vegetation_type = 0;

  /**
   * @brief The soil of the moisture coupling is, column by column, the STAS category of the
   * wrfinput file (ISLTYP) in place of the one category seb_soil_type: each land column
   * takes that category's wilting point, field capacity, porosity, Clapp-Hornberger b and
   * saturated matric potential (ERF_SEBTypeMaps.H) in its soil-water factor, its bare-soil
   * resistance and its pore air's relative humidity. A water column keeps seb_soil_type's.
   * The hydrology's porosity and field capacity, the soil's heat capacity (unless
   * seb_heat_capacity_from_soil_water, which takes the porosity and quartz fraction of each
   * land column's category) and the roughness length keep seb_soil_type's too. A level without a file of its own takes the categories
   * of the level below, and a restart takes them from the checkpoint. Requires
   * seb_surface_layer_uses_moisture, seb_soil_type, erf.init_type = WRFInput and no
   * land-surface or urban model; a land column whose category is not 1-19, or is 14 (water),
   * stops the run at start-up. Default false: every column takes seb_soil_type's values.
   */
  bool seb_soil_type_from_file = false;

  /**
   * @brief The canopy of the moisture coupling is, column by column, the MODIS land-use
   * category of the wrfinput file (IVGTYP) in place of the one category
   * seb_vegetation_type: each land column takes that category's RS, RSMAX, RGL, TOPT and
   * HS, and a column of a category without vegetation (LAI 0 all year in Noah-MP's table:
   * 13 urban, 15 snow and ice, 16 barren, 17 water, 20 barren tundra) is bare ground
   * (vegetated fraction 0). The other land columns keep
   * seb_vegetation_fraction and seb_leaf_area_index, one value for the domain, and a water
   * column keeps seb_vegetation_type's values. The roughness length keeps
   * seb_vegetation_type's. Holder, levels and restart as for seb_soil_type_from_file.
   * Requires seb_surface_layer_uses_moisture, seb_vegetation_type (so seb_soil_type too),
   * erf.init_type = WRFInput with the MODIS land-use categories (the file's MMINLU, when it
   * has one) and no land-surface or urban model; a land column whose category is not 1-20
   * stops the run at start-up. Default false: every column takes seb_vegetation_type's
   * values.
   */
  bool seb_vegetation_type_from_file = false;

  /**
   * @brief Vegetated fraction of the surface [0, 1] (seb_vegetation_type; giving it otherwise
   * stops at start-up). Default 1.
   */
  amrex::Real seb_vegetation_fraction = 1.0;

  /**
   * @brief Leaf area index [m^2/m^2] of the vegetated fraction (seb_vegetation_type;
   * giving it otherwise stops at start-up). Default: the land-use category's monthly
   * values interpolated to the run's start date and time (start_datetime), as Noah-MP does
   * with its table LAI (noahmp_day_of_year: day 0 at 00:00 on 1 January), shifted half a year when erf.rad_cons_lat < 0 (one latitude for the domain,
   * where Noah-MP uses each column's); fixed for the run unless
   * seb_leaf_area_index_follows_date.
   */
  amrex::Real seb_leaf_area_index = -1.0;

  /**
   * @brief Let the leaf area index follow the model date: at every step of each level, the
   * land-use category's monthly table values interpolated to start_datetime plus the
   * level's time at the start of the step, as the start-date value above is
   * (ForceRestoreLand::set_model_time).
   * Needs seb_vegetation_type (which needs seb_surface_layer_uses_moisture) and a valid
   * start_datetime; not with seb_leaf_area_index given. Default false: the start-date value
   * for the whole run.
   */
  bool seb_leaf_area_index_follows_date = false;

  /**
   * @brief Land roughness length [m] the coupled surface layer takes when erf.most.z0 is
   * not given (derived, not an input): with seb_surface_layer_uses_skin and seb_soil_type,
   * f_veg Z0MVT + (1 - f_veg) Z0SOIL from Noah-MP's tables (f_veg = 0 without
   * seb_vegetation_type); -1 otherwise. ERF::InitData_post hands it to the zlo surface
   * layer as it builds it (SurfaceLayer::set_default_roughness).
   */
  amrex::Real seb_land_roughness = -1.0;

  /**
   * @brief Fallback SEB sensible heat flux [W/m^2].
   */
  amrex::Real seb_hfx_default = 0.0;

  /**
   * @brief Fallback SEB latent heat flux [W/m^2].
   */
  amrex::Real seb_lh_default = 0.0;

  /**
   * @brief Fallback SEB ground heat flux [W/m^2]. The force-restore restoring
   * term already represents the flux into the soil, so a nonzero value with
   * seb_prognostic_enable counts that flux twice.
   */
  amrex::Real seb_grdflx_default = 0.0;

  /**
   * @brief Fallback SEB surface moisture, and the initial value of the prognostic one.
   * With seb_prognostic_enable q_s follows prognostic_dqs_dt, a volumetric water content
   * [m^3/m^3] of the top seb_moisture_layer_depth_m of soil; with a land model that has
   * one, the balance shows the land model's 2 m mixing ratio [kg/kg] instead.
   */
  amrex::Real seb_q_sfc_default = 0.0;

  /**
   * @brief SEB deep soil temperature [K] of every column; with seb_init_t_deep_from_file,
   * of the water columns and of a restart from a checkpoint without the deep temperature.
   */
  amrex::Real seb_t_deep_default = 300.0;

  /**
   * @brief Deep soil moisture the prognostic q_s restores to, in q_s's units (see
   * seb_q_sfc_default).
   */
  amrex::Real seb_q_deep_default = 0.0;

  /**
   * @brief Enable diagnostic SEB residual computation and reporting.
   * When true, computes and reports SEB residual = (SW_net + LW_net) - H - LE - G.
   * When false (default), no residual computation or new diagnostic output.
   * Requires seb_enable=true to be meaningful; if false but seb_enable=true, auto-enables internally.
   * Note: this is diagnostic-only; it makes no prognostic T_s or flux update.
   * Set seb_prognostic_enable for that.
   */
  bool seb_diagnostic_enable = false;

  /**
   * @brief Enable prognostic SEB surface temperature and moisture evolution.
   * When true, integrates SEB residual forward in time to evolve T_s and q_s using
   * force-restore formulation. When false (default), no prognostic update occurs.
   * Requires seb_enable=true and seb_diagnostic_enable=true; auto-enables internally if needed.
   * Only active when Noah-MP is NOT driving LSM fields at that level.
   */
  bool seb_prognostic_enable = false;

  /**
   * @brief Effective surface heat capacity [J/(m^2*K)].
   * Used in force-restore prognostic T_s equation: dT_s/dt = SEB_residual / C_s - (2*pi/tau)*(T_s - T_deep).
   * Default 2.0e4 J/(m^2*K) represents a thin surface-active layer. With seb_soil_type
   * it is derived from Noah-MP's soil instead (seb_force_restore_heat_capacity of the
   * soil's heat capacity and conductivity at seb_q_sfc_default, over
   * seb_restore_timescale_s) unless it is given explicitly.
   * Only used when seb_prognostic_enable=true. Must be > 0: init_params() stops otherwise.
   * With seb_heat_capacity_from_soil_water it is not used, and giving it stops at
   * start-up.
   */
  amrex::Real seb_surface_heat_capacity = 2.0e4;

  /**
   * @brief Form the surface heat capacity of each land column at every step from its soil
   * and its deep water q_deep at the start of the step, in place of the one value
   * seb_surface_heat_capacity: seb_soil_surface_heat_capacity (ERF_SimplifiedSEB.H), the
   * 1 / C_G of Noilhan and Planton (1989), Eq. (9), with Noah-MP's heat capacity and
   * conductivity of the column's soil category (seb_soil_type, or with
   * seb_soil_type_from_file the category of each land column). Needs seb_prognostic_enable,
   * seb_soil_type and seb_deep_prognostic_enable (so q_deep evolves); not with
   * seb_surface_heat_capacity given, seb_snow_enable or seb_soil_freezing_enable, which
   * take one heat capacity for the run. Default false: the one value.
   */
  bool seb_heat_capacity_from_soil_water = false;

  /**
   * @brief Form the coefficient C1 of the surface soil-water equation in each land column
   * from its soil and its surface water q_s, in place of C1 = 1: seb_surface_moisture_c1 (ERF_SimplifiedSEB.H), Noilhan and Planton
   * (1989), Eq. (19), with C1sat of their Table 2 for the column's soil category scaled by
   * seb_moisture_layer_depth_m / 0.1 m, and the porosity, wilting point and exponent b of
   * Noah-MP's category. The bare-soil evaporation of the balance (the surface layer's
   * bare-soil share of the latent heat) and, with the hydrology, the rain and snow water
   * enter the surface layer through C1, integrated over each step (SEBMoistureC1); the
   * transpiration does not enter it (NP89 Eq. 11; the deep reservoir takes it, Eq. 12),
   * and the surface layer is bounded by the column's porosity. Needs seb_prognostic_enable and a seb_soil_type with a
   * Table 2 texture (1-4, 6-12); with seb_soil_type_from_file a column of a category
   * without one keeps C1 = 1. Not with seb_soil_freezing_enable or a land-surface model.
   * Default false: C1 = 1.
   */
  bool seb_moisture_c1_from_soil = false;

  /**
   * @brief Force-restore timescale for surface temperature [s].
   * Relaxation time constant toward T_deep in prognostic T_s equation.
   * Default 86400.0 s (1 day) provides weak damping on diurnal timescales.
   * Only used when seb_prognostic_enable=true. Must be > 0: init_params() stops otherwise.
   * With seb_deep_prognostic_enable it is also the relaxation time of T_deep toward T_s
   * (Noilhan and Planton 1989, Eq. 6). The drainage does not use it (seb_drainage_enable).
   */
  amrex::Real seb_restore_timescale_s = 86400.0;

  /**
   * @brief Effective surface moisture layer depth [m].
   * Used in force-restore prognostic q_s equation: dq_s/dt = -(LE/(L_v*rho_w*d_s)) - (1/tau_q)*(q_s - q_deep).
   * Default 0.1 m represents a thin surface-active moisture layer.
   * Only used when seb_prognostic_enable=true. Must be > 0: init_params() stops otherwise.
   */
  amrex::Real seb_moisture_layer_depth_m = 0.1;

  /**
   * @brief Force-restore timescale for surface moisture [s].
   * Relaxation time constant toward q_deep in prognostic q_s equation.
   * Default 86400.0 s (1 day) provides weak damping on diurnal timescales.
   * Only used when seb_prognostic_enable=true. Must be > 0: init_params() stops otherwise.
   */
  amrex::Real seb_moisture_restore_timescale_s = 86400.0;

  /**
   * @brief Minimum clamping bound for prognostic surface temperature [K].
   * After each Euler update, T_s is clamped to [seb_prognostic_t_min_k, seb_prognostic_t_max_k]
   * to prevent instability if dt is large relative to C_s/tau.
   * Default 200.0 K (far below realistic surface temperatures).
   * Only used when seb_prognostic_enable=true.
   */
  amrex::Real seb_prognostic_t_min_k = 200.0;

  /**
   * @brief Maximum clamping bound for prognostic surface temperature [K].
   * After each Euler update, T_s is clamped to [seb_prognostic_t_min_k, seb_prognostic_t_max_k].
   * Default 340.0 K (above typical surface temperatures, but prevents unrealistic excursions).
   * Only used when seb_prognostic_enable=true.
   */
  amrex::Real seb_prognostic_t_max_k = 340.0;

  /**
   * @brief Minimum clamping bound for prognostic surface moisture [kg/kg].
   * After each Euler update, q_s is clamped to [seb_prognostic_q_min, seb_prognostic_q_max].
   * Default 0.0 kg/kg prevents negative moisture.
   * Only used when seb_prognostic_enable=true.
   */
  amrex::Real seb_prognostic_q_min = 0.0;

  /**
   * @brief Maximum clamping bound for prognostic surface moisture [kg/kg].
   * After each Euler update, q_s is clamped to [seb_prognostic_q_min, seb_prognostic_q_max].
   * Default 1.0 kg/kg ensures physically meaningful moisture.
   * Only used when seb_prognostic_enable=true.
   */
  amrex::Real seb_prognostic_q_max = 1.0;

  /**
   * @brief Rain into the force-restore surface (ERF_ForceRestoreHydrology.H). Default none:
   * the balance as before. microphysics needs seb_prognostic_enable, a microphysics scheme
   * with surface precipitation, and a porosity (seb_soil_porosity or seb_soil_type): water
   * above it runs off.
   */
  SEBPrecipitationSource seb_precipitation_source = SEBPrecipitationSource::None;

  /**
   * @brief Porosity w_sat [m^3/m^3] of the force-restore soil: above it, water runs off.
   * Needed with seb_precipitation_source = microphysics or seb_deep_prognostic_enable;
   * with seb_soil_type it is Noah-MP's MAXSMC and giving it stops at start-up. In (0, 1];
   * with seb_drainage_enable also above field capacity; at or above seb_q_sfc_default (and
   * seb_q_deep_default with the deep reservoir); with rain, at or below seb_prognostic_q_max.
   * -1 = not given.
   */
  amrex::Real seb_soil_porosity = -1.0;

  /**
   * @brief Make seb_q_deep and seb_t_deep prognostic (ERF_ForceRestoreHydrology.H): q_deep
   * becomes the mean water content of a soil column seb_deep_layer_depth_m deep, which gains
   * rain and loses evaporation, and the deep temperature relaxes toward T_s over
   * seb_restore_timescale_s. Needs seb_prognostic_enable and a porosity. Default false: both
   * stay at seb_q_deep_default and seb_t_deep_default.
   */
  bool seb_deep_prognostic_enable = false;

  /**
   * @brief Depth d_2 [m] of the soil column of seb_deep_prognostic_enable, and the depth
   * over which seb_init_soil_moisture_from_file averages the file's soil moisture for
   * q_deep. Default 1 m. Must be finite and deeper than seb_moisture_layer_depth_m; giving
   * it without either input stops at start-up.
   */
  amrex::Real seb_deep_layer_depth_m = 1.0;

  /**
   * @brief Gravitational drainage of the soil column toward field capacity (Mahfouf and
   * Noilhan 1996, Eq. 4) at the rate C_3 / (1 day): their Table 1 gives C_3 for a 1-day
   * restore period, so seb_restore_timescale_s does not enter. Needs
   * seb_deep_prognostic_enable, seb_drainage_c3_m and a field capacity (seb_soil_moisture_fc
   * or seb_soil_type); init_params() stops otherwise. Default false.
   */
  bool seb_drainage_enable = false;

  /**
   * @brief Drainage coefficient times column depth, C_3 d_2 [m] (Mahfouf and Noilhan 1996,
   * Eq. 16; their Table 1 lists C_3 for d_2 = 1 m, from 0.098 to 1.705). The step uses
   * C_3 = seb_drainage_c3_m / seb_deep_layer_depth_m. Required with seb_drainage_enable and
   * must be > 0; giving it otherwise stops at start-up. -1 = not given.
   */
  amrex::Real seb_drainage_c3_m = -1.0;

  /**
   * @brief One bulk snow layer on the force-restore surface (ERF_ForceRestoreSnow.H): the
   * snow routine of the ISBA scheme as in Douville, Royer and Mahfouf (1995), Sec. 2.1, on
   * bare ground and under vegetation (seb_vegetation_type; the snow then covers the canopy
   * as it covers the ground, their Eq. 8). Frozen surface precipitation (snow, graupel,
   * hail; for WSM6 and WDM6 also the cloud ice that fell out) builds a snow water
   * equivalent; the snow raises the surface albedo, sublimates (taking the latent heat of
   * fusion from the surface as well, not below seb_prognostic_t_min_k), and melts where
   * the balance takes T_s above 273.16 K, with the melt water going to the soil as rain.
   * Needs seb_prognostic_enable, seb_use_radiation_fluxes,
   * seb_precipitation_source = microphysics, no surface_albedo_sw_diffuse and
   * seb_prognostic_t_min_k at or below 273.16; init_params() stops otherwise. Default
   * false: the surface has no snow and results are unchanged.
   */
  bool seb_snow_enable = false;

  /**
   * @brief Snow water equivalent at the start of the run [kg/m^2], every column, every
   * level. Must be finite and >= 0; given without seb_snow_enable stops at start-up. A
   * water column of the land mask loses it at the first step.
   */
  amrex::Real seb_snow_initial_swe_kg_m2 = 0.0;

  /**
   * @brief Snow albedo alpha_n [-] (Douville et al. 1995, Eq. 8; their constant 0.70).
   * Must be in [0, 1]; given without seb_snow_enable stops at start-up. With
   * seb_snow_ageing_enable it is the albedo of the snow at the start of the run and must be
   * in [seb_snow_albedo_min, seb_snow_albedo_max].
   */
  amrex::Real seb_snow_albedo = 0.70;

  /**
   * @brief With seb_snow_enable, the snow layer carries its density and its albedo, and the
   * snow enters the heat capacity of the surface and the melt (Douville et al. 1995,
   * Sec. 2.2, Eqs. 13-19 and Eq. 24 without vegetation; ERF_ForceRestoreSnow.H). The
   * density rises from seb_snow_density_min_kg_m3 toward seb_snow_density_max_kg_m3, the
   * albedo falls from seb_snow_albedo_max toward seb_snow_albedo_min and returns to
   * seb_snow_albedo_max after seb_snow_refresh_swe_kg_m2 of snowfall, and the surface
   * can be above 273.16 K with snow on the ground. Needs seb_snow_enable. With
   * seb_soil_freezing_enable the latent heat of the surface ice uses the same heat capacity
   * of the surface with snow (Boone et al. 2000, Eq. 1). Default false: the snow has the
   * constant albedo seb_snow_albedo, no density, and results are unchanged.
   */
  bool seb_snow_ageing_enable = false;

  /**
   * @brief Density of new snow rho_min [kg/m^3] (Douville et al. 1995, Eq. 13; their 100).
   * Must be finite, > 0 and below seb_snow_density_max_kg_m3; given without
   * seb_snow_ageing_enable stops at start-up.
   */
  amrex::Real seb_snow_density_min_kg_m3 = 100.0;

  /**
   * @brief Density of old snow rho_max [kg/m^3] (Douville et al. 1995, Eq. 13; their 300).
   * Must be finite, above seb_snow_density_min_kg_m3 and at most 900, the density of ice;
   * given without seb_snow_ageing_enable stops at start-up.
   */
  amrex::Real seb_snow_density_max_kg_m3 = 300.0;

  /**
   * @brief Density [kg/m^3] of the snow of seb_snow_initial_swe_kg_m2 at the start of the
   * run. Must be in [seb_snow_density_min_kg_m3, seb_snow_density_max_kg_m3]; the default is
   * seb_snow_density_min_kg_m3. Given without seb_snow_ageing_enable stops at start-up.
   */
  amrex::Real seb_snow_initial_density_kg_m3 = 100.0;

  /**
   * @brief Albedo of old snow alpha_min [-] (Douville et al. 1995, Eqs. 18-19; their 0.50).
   * Must be in [0, seb_snow_albedo_max); given without seb_snow_ageing_enable stops at
   * start-up.
   */
  amrex::Real seb_snow_albedo_min = 0.50;

  /**
   * @brief Albedo of new snow alpha_max [-] (Douville et al. 1995, Sec. 2.2.2; their 0.85).
   * Must be in (seb_snow_albedo_min, 1]; given without seb_snow_ageing_enable stops at
   * start-up.
   */
  amrex::Real seb_snow_albedo_max = 0.85;

  /**
   * @brief Snowfall [kg/m^2] since the last refresh that returns the snow albedo to
   * seb_snow_albedo_max (Douville et al. 1995, Sec. 2.2.2; their 10 mm). Must be finite and
   * > 0; given without seb_snow_ageing_enable stops at start-up.
   */
  amrex::Real seb_snow_refresh_swe_kg_m2 = 10.0;

  /**
   * @brief W_1 [kg/m^2] of the snow fraction p_nc = min(1, W_n / W_1) of the heat transfer
   * coefficient and the melt (Douville et al. 1995, Eq. 17; their 70 mm). Must be finite
   * and > 0; given without seb_snow_ageing_enable stops at start-up.
   */
  amrex::Real seb_snow_thermal_swe_kg_m2 = 70.0;

  /**
   * @brief With seb_snow_ageing_enable, the canopy masks the snow and the snow under it melts
   * at a temperature of its own (Douville et al. 1995, Eqs. 20-23; ERF_ForceRestoreSnow.H).
   * The snow covers the canopy by p_nv = h_n / (h_n + 5 z_0), h_n the snow depth and z_0 the
   * roughness length Z0MVT of the column's land-use category; the apparent vegetation
   * fraction veg_0 (1 - p_nv) then enters the heat capacity of the surface (Eq. 16), the
   * albedo (Eq. 22, one snow-free albedo for the ground and the canopy) and the snow
   * temperature (1 - veg) T_s + veg T_deep at which the snow melts (Eqs. 23-24). Needs
   * seb_snow_ageing_enable (the snow depth needs the density), seb_deep_prognostic_enable
   * (T_deep evolves as the daily mean of Eq. 23) and seb_vegetation_type (no canopy
   * otherwise); init_params() stops otherwise. Default false: the snow covers the
   * canopy as it covers the ground and results are unchanged.
   */
  bool seb_snow_canopy_masking = false;

  /**
   * @brief Critical snow water equivalent W_crn [kg/m^2] of the snow cover fraction
   * p_ng = W_n / (W_n + W_crn) (Douville et al. 1995, Eq. 7; their 10 mm). Must be finite
   * and > 0; given without seb_snow_enable stops at start-up.
   */
  amrex::Real seb_snow_critical_swe_kg_m2 = 10.0;

  /**
   * @brief With seb_snow_enable, the snow moves the roughness length of the zlo surface
   * layer's land columns toward the snow's (Douville et al. 1995, Eqs. 9-10): z_0t =
   * (1 - p_nz0) z_0 + p_nz0 z_0n with p_nz0 = W_n / (W_n + W_crn + 0.408 g z_0), z_0 the
   * snow-free roughness. Needs seb_snow_enable and a zlo surface layer with the moeng or
   * rotated flux, a land roughness that is constant or erf.most.roughness_type_land =
   * vegetation_table, no erf.most.roughness_file_name and no EB terrain (checked by ERF at
   * start-up, SurfaceLayer::snow_roughness_conflict). Default
   * false: the snow does not change the roughness and results are unchanged.
   */
  bool seb_snow_roughness = false;

  /**
   * @brief Snow roughness length z_0n [m] (Douville et al. 1995, Eq. 9; their 1e-3 m).
   * Must be finite and > 0, and below the surface layer's reference height (checked by ERF
   * once the surface layer exists); given without seb_snow_roughness stops at start-up.
   */
  amrex::Real seb_snow_roughness_length_m = 1.0e-3;

  /**
   * @brief Frozen soil water on the force-restore surface (ERF_ForceRestoreSoilIce.H): the
   * two-reservoir soil ice of Boone et al. (2000, Sec. 3a). Each land column carries the ice
   * content of the surface layer (seb_moisture_layer_depth_m deep) and of the layer below it
   * (down to seb_deep_layer_depth_m). Water freezes where T_s or T_deep is below 273.16 K
   * and the ice melts above it, at the rates of their Eqs. (8)-(13); the latent heat of
   * fusion warms or cools the layer (their Eqs. 1-2), the surface layer with the heat
   * capacity the balance uses (with seb_snow_ageing_enable, that of the surface with snow),
   * the layer below with seb_surface_heat_capacity; the ice takes pore space from the
   * liquid water, so runoff starts sooner and the field capacity and wilting point fall
   * (their Eqs. 16-17). Needs seb_deep_prognostic_enable (so a porosity), a porosity above
   * 0.01, and seb_prognostic_t_min_k <= 273.16 <= seb_prognostic_t_max_k; init_params()
   * stops otherwise. Default false: the soil holds no ice and results are unchanged.
   */
  bool seb_soil_freezing_enable = false;

  /**
   * @brief Ice content of the surface layer at the start of the run [m^3/m^3 of liquid
   * water equivalent], every land column, every level. Must be finite, >= 0 and at most
   * the porosity less 0.01, and seb_q_sfc_default plus it must not exceed the porosity;
   * given without seb_soil_freezing_enable stops at start-up.
   */
  amrex::Real seb_soil_ice_sfc_default = 0.0;

  /**
   * @brief Ice content of the layer below the surface layer at the start of the run
   * [m^3/m^3 of liquid water equivalent], every land column, every level. Must be finite,
   * >= 0 and at most the porosity less 0.01, and seb_q_deep_default plus it must not exceed
   * the porosity; given without seb_soil_freezing_enable stops at start-up.
   */
  amrex::Real seb_soil_ice_deep_default = 0.0;

  /// True when any of the force-restore hydrology inputs is on.
  [[nodiscard]] bool seb_hydrology_enabled () const noexcept
  {
      return seb_precipitation_source != SEBPrecipitationSource::None ||
             seb_deep_prognostic_enable;
  }


  /**
   * @brief Enable dynamic longwave optical depth diagnosis from moisture/clouds.
   * When true, LW optical depth is computed per-level from qv and qc.
   * When false (default), uses the static tau_lw_per_layer.
   * Only used by the two-stream model and lw_enabled == true.
   */
  bool tau_lw_dynamic_enable = false;
  bool tau_sw_dynamic_enable = false;

  /**
   * @brief Shortwave optical depth coefficient for water vapor [dimensionless].
   * Dynamic SW tau = tau_sw_coeff_qv * qv + tau_sw_coeff_qc * qc + tau_per_layer.
   * Default 0.0 means tau is purely from static tau_per_layer (no dynamic component).
   * Only used when tau_sw_dynamic_enable == true.
   */
  amrex::Real tau_sw_coeff_qv = 0.0;

  /**
   * @brief Shortwave optical depth coefficient for cloud liquid water [dimensionless].
   * Default 0.0. When both coefficients are 0, dynamic path still invoked but yields
   * tau_per_layer unchanged.
   * Only used when tau_sw_dynamic_enable == true.
   */
  amrex::Real tau_sw_coeff_qc = 0.0;

  /**
   * @brief Longwave optical depth coefficient for water vapor [dimensionless].
   * Dynamic LW tau = tau_lw_coeff_qv * qv + tau_lw_coeff_qc * qc + tau_lw_per_layer.
   * Default 0.0 means tau is purely from static tau_lw_per_layer (no dynamic component).
   * Only used when tau_lw_dynamic_enable == true.
   */
  amrex::Real tau_lw_coeff_qv = 0.0;

  /**
   * @brief Longwave optical depth coefficient for cloud liquid water [dimensionless].
   * Default 0.0. When both coefficients are 0, dynamic path still invoked but yields
   * tau_lw_per_layer unchanged.
   * Only used when tau_lw_dynamic_enable == true.
   */
  amrex::Real tau_lw_coeff_qc = 0.0;

  /**
   * @brief Enable prognostic cloud fraction diagnosis from RH/qc.
   * When true, cloud fraction is computed per-level from relative humidity and cloud water.
   * When false (default), uses the static cloud_fraction.
   * Only used by the two-stream model.
   */
  bool cloud_fraction_prog_enable = false;

  /**
   * @brief Minimum relative humidity threshold for cloud fraction diagnosis [0, 1].
   * Cloud fraction ramps from 0 at rh < cloud_fraction_rh_min to 1 at rh >= cloud_fraction_rh_max.
   * Default 0.0 means cloud fraction depends primarily on qc content.
   * Only used when cloud_fraction_prog_enable == true.
   */
  amrex::Real cloud_fraction_rh_min = 0.0;

  /**
   * @brief Maximum relative humidity threshold for cloud fraction diagnosis [0, 1].
   * Must be >= cloud_fraction_rh_min. Cloud fraction saturates to 1 at this RH.
   * Default 1.0 means cloud fraction increases linearly from rh_min to 1.0 RH.
   * Only used when cloud_fraction_prog_enable == true.
   */
  amrex::Real cloud_fraction_rh_max = 1.0;

  /**
   * @brief Cloud water [kg/kg] at which the liquid-water term alone gives a
   * cloud fraction of 1: cf += min(1, qc / cloud_fraction_qc_scale).
   * Default 1.0e-3 kg/kg, so a typical stratus cloud water saturates the term.
   * Only used when cloud_fraction_prog_enable == true.
   */
  amrex::Real cloud_fraction_qc_scale = 1.0e-3;

  /**
   * @brief Enable prescribed bulk aerosol/turbidity optical depth.
   * When true, aerosol optical depth is added on top of existing tau_base + cloud + dynamic-moisture contributions.
   * When false (default), there is no aerosol contribution.
   * Only used by the two-stream model and sw_enabled == true.
   */
  bool aerosol_enable = false;

  /**
   * @brief Aerosol optical depth profile type: Constant, Exponential, or Table.
   * - Constant: uniform aerosol tau per layer (aerosol_tau_per_layer).
   * - Exponential: tau decays with height via tau_aerosol(k) = aerosol_tau_surface * exp(-z(k) / aerosol_scale_height_m).
   * - Table: per-level tau prescribed via lookup (future extension, currently not supported).
   * Default Constant. Only used when aerosol_enable == true.
   */
  AerosolProfileType aerosol_profile_type = AerosolProfileType::Constant;

  /**
   * @brief Constant aerosol optical depth per layer [dimensionless].
   * Used for AerosolProfileType::Constant profile. Default 0.0 (no aerosol contribution).
   * Only used when aerosol_enable == true and aerosol_profile_type == Constant.
   */
  amrex::Real aerosol_tau_per_layer = 0.0;

  /**
   * @brief Scale height for exponential aerosol profile [m].
   * Controls decay rate: tau_aerosol(k) = aerosol_tau_surface * exp(-z(k) / scale_height).
   * Default 2000.0 m (typical scale height for tropospheric aerosols).
   * Only used when aerosol_enable == true and aerosol_profile_type == Exponential.
   */
  amrex::Real aerosol_scale_height_m = 2000.0;

  /**
   * @brief Total-column aerosol optical depth at surface [dimensionless].
   * Used for AerosolProfileType::Exponential profile as the surface boundary condition.
   * Default 0.0 (no aerosol contribution).
   * Only used when aerosol_enable == true and aerosol_profile_type == Exponential.
   */
  amrex::Real aerosol_tau_surface = 0.0;

  /**
   * @brief Read radiation options from the input parameter database.
   *
   * @param[in] two_stream_selected Whether the two-stream solver is the selected model.
   * @param[in] pp_prefix ParmParse prefix for the ERF input namespace (e.g., "erf").
   *
   * Queries:
   * - erf.radiation_model = TwoStream (read by SolverChoice) selects the model
   * - erf.radiation.sw_enabled (bool, optional, default true)
   * - erf.radiation.lw_enabled (bool, optional, default true)
   * - erf.radiation.tau_per_layer (real, optional)
   * - erf.radiation.tau_lw_per_layer (real, optional)
   * - erf.fixed_solar_zenith_angle, erf.fixed_total_solar_irradiance, erf.rad_t_sfc
   *   (required), erf.rad_cons_lat, erf.rad_cons_lon, erf.rad_orbital_year,
   *   erf.rad_orbital_eccentricity, erf.rad_orbital_obliquity, erf.rad_orbital_mvelp:
   *   the RRTMGP interface's keys, with its meanings (see the members above)
   * - erf.radiation.tau_model (string "per_layer"|"mass", optional, default "per_layer")
   * - erf.radiation.sw_kabs_dry, sw_kscat_dry, sw_kabs_vapor, sw_kext_cloud (real, optional, mass model)
   * - erf.radiation.sw_cloud_omega, sw_cloud_g (real, optional, mass model)
   * - erf.radiation.lw_mass_absorption_enable (bool, optional, default false)
   * - erf.radiation.lw_kabs_dry (real, optional, default 1.0e-4 m^2/kg)
   * - erf.radiation.lw_kabs_vapor (real, optional, default 0.1 m^2/kg)
   * - erf.radiation.lw_kabs_cloud (real, optional, default 158.0 m^2/kg)
   * - erf.radiation.surface_albedo_sw_diffuse (real, optional, default -1 = same as direct)
   * - erf.radiation.sw_visible_fraction (real in [0,1], optional, default 0.5; SLM gray-band partition)
   * - erf.radiation.v (int, optional, debug verbosity)
   * - erf.radiation.diag_file (string, optional)
   * - erf.radiation.tau_profile_type (string "constant"|"cloud_layer", optional)
   * - erf.radiation.cloud_base_height_m (real, optional)
   * - erf.radiation.cloud_top_height_m (real, optional)
   * - erf.radiation.cloud_tau_per_layer (real, optional)
   * - erf.radiation.cloud_fraction (real, optional)
   * - erf.radiation.single_scattering_albedo (real, optional)
   * - erf.radiation.asymmetry_factor (real, optional)
   * - erf.radiation.cloud_single_scattering_albedo (real, optional)
   * - erf.radiation.cloud_asymmetry_factor (real, optional)
   * - erf.radiation.diag_enable (bool, optional, default false)
   * - erf.radiation.diag_stdout_enable (bool, optional, default true)
   * - erf.radiation.diag_tagged_enable (bool, optional, default true)
   * - erf.radiation.diag_regtest_line_enable (bool, optional, default true)
   * - erf.radiation.diag_csv_enable (bool, optional, default true)
   * - erf.radiation.diag_callsite_mode (string, optional, default "both")
   * - erf.radiation.diag_dedup_tol (real, optional, default 1e-12)
   * - erf.radiation.tau_sw_dynamic_enable (bool, optional, default false)
   * - erf.radiation.tau_lw_dynamic_enable (bool, optional, default false)
   * - erf.radiation.tau_sw_coeff_qv (real, optional, default 0.0)
   * - erf.radiation.tau_sw_coeff_qc (real, optional, default 0.0)
   * - erf.radiation.tau_lw_coeff_qv (real, optional, default 0.0)
   * - erf.radiation.tau_lw_coeff_qc (real, optional, default 0.0)
   * - erf.radiation.cloud_fraction_prog_enable (bool, optional, default false)
   * - erf.radiation.cloud_fraction_rh_min (real, optional, default 0.0)
   * - erf.radiation.cloud_fraction_rh_max (real, optional, default 1.0)
   * - erf.radiation.cloud_fraction_qc_scale (real, optional, default 1.0e-3)
   * - erf.radiation.aerosol_enable (bool, optional, default false)
   * - erf.radiation.aerosol_profile_type (string "constant"|"exponential"|"table", optional, default "constant")
   * - erf.radiation.aerosol_tau_per_layer (real, optional, default 0.0)
   * - erf.radiation.aerosol_scale_height_m (real, optional, default 2000.0)
   * - erf.radiation.aerosol_tau_surface (real, optional, default 0.0)
   * - erf.radiation.seb_enable (bool, optional, default false)
   * - erf.radiation.seb_sw_flux_default (real, optional, default 0.0)
   * - erf.radiation.seb_lw_flux_default (real, optional, default 0.0)
   * - erf.radiation.seb_turbulent_flux_source (string "surface_layer"|"defaults", optional, default "surface_layer")
   * - erf.radiation.seb_surface_layer_uses_skin (bool, optional, default false)
   * - erf.radiation.seb_init_skin_from_file (bool, optional, default false)
   * - erf.radiation.seb_init_t_deep_from_file (bool, optional, default false)
   * - erf.radiation.seb_init_soil_moisture_from_file (bool, optional, default false)
   * - erf.radiation.seb_albedo_from_file (bool, optional, default false)
   * - erf.radiation.seb_emissivity_from_file (bool, optional, default false)
   * - erf.radiation.seb_surface_layer_uses_moisture (bool, optional, default false)
   * - erf.radiation.seb_soil_moisture_wilt (real, optional, default 0.066, 0 <= wilt < fc)
   * - erf.radiation.seb_soil_moisture_fc (real, optional, default 0.329, wilt < fc <= 1)
   * - erf.radiation.seb_soil_type (int, optional, default 0 = unset; 1-19, a Noah-MP STAS soil category)
   * - erf.radiation.seb_vegetation_type (int, optional, default 0 = unset; 1-20 except 13, 15, 16, 17 and 20 (LAI 0 all year: no vegetation), a Noah-MP MODIS land-use category)
   * - erf.radiation.seb_vegetation_fraction (real, optional, default 1, in [0, 1])
   * - erf.radiation.seb_leaf_area_index (real, optional, default from the table at the start date, >= 0)
   * - erf.radiation.seb_leaf_area_index_follows_date (bool, optional, default false; needs seb_vegetation_type and start_datetime; not with seb_leaf_area_index)
   * - erf.radiation.seb_soil_type_from_file (bool, optional, default false)
   * - erf.radiation.seb_vegetation_type_from_file (bool, optional, default false)
   * - erf.radiation.seb_hfx_default (real, optional, default 0.0)
   * - erf.radiation.seb_lh_default (real, optional, default 0.0)
   * - erf.radiation.seb_grdflx_default (real, optional, default 0.0)
   * - erf.radiation.seb_q_sfc_default (real, optional, default 0.0)
   * - erf.radiation.seb_t_deep_default (real, optional, default 300.0)
   * - erf.radiation.seb_q_deep_default (real, optional, default 0.0)
   * - erf.radiation.seb_diagnostic_enable (bool, optional, default false)
   * - erf.radiation.seb_prognostic_enable (bool, optional, default false)
   * - erf.radiation.seb_surface_heat_capacity (real, optional, default 2.0e4, > 0, stops at start-up otherwise)
   * - erf.radiation.seb_heat_capacity_from_soil_water (bool, optional, default false; needs seb_prognostic_enable, seb_soil_type and seb_deep_prognostic_enable; not with seb_surface_heat_capacity, seb_snow_enable or seb_soil_freezing_enable)
   * - erf.radiation.seb_moisture_c1_from_soil (bool, optional, default false; needs seb_prognostic_enable and seb_soil_type 1-4 or 6-12; not with seb_soil_freezing_enable or a land-surface model)
   * - erf.radiation.seb_restore_timescale_s (real, optional, default 86400.0, > 0, stops at start-up otherwise)
   * - erf.radiation.seb_moisture_layer_depth_m (real, optional, default 0.1, > 0, stops at start-up otherwise)
   * - erf.radiation.seb_moisture_restore_timescale_s (real, optional, default 86400.0, > 0, stops at start-up otherwise)
   * - erf.radiation.seb_prognostic_t_min_k (real, optional, default 200.0)
   * - erf.radiation.seb_prognostic_t_max_k (real, optional, default 340.0)
   * - erf.radiation.seb_prognostic_q_min (real, optional, default 0.0, clamped to [0, 1])
   * - erf.radiation.seb_prognostic_q_max (real, optional, default 1.0, clamped to [0, 1]; at least 0.476 with seb_moisture_c1_from_soil, seb_soil_type_from_file and rain, stops at start-up otherwise)
   * - erf.radiation.seb_precipitation_source (string "none"|"microphysics", optional, default "none")
   * - erf.radiation.seb_soil_porosity (real, needed with rain or the deep reservoir unless seb_soil_type, in (0, 1]; above fc with drainage; at most seb_prognostic_q_max with rain)
   * - erf.radiation.seb_deep_prognostic_enable (bool, optional, default false)
   * - erf.radiation.seb_deep_layer_depth_m (real, optional, default 1.0, > seb_moisture_layer_depth_m)
   * - erf.radiation.seb_drainage_enable (bool, optional, default false)
   * - erf.radiation.seb_drainage_c3_m (real, required with seb_drainage_enable, > 0)
   * - erf.radiation.seb_snow_enable (bool, optional, default false)
   * - erf.radiation.seb_snow_initial_swe_kg_m2 (real, optional, default 0, >= 0; only with seb_snow_enable)
   * - erf.radiation.seb_snow_albedo (real, optional, default 0.70, in [0, 1]; only with seb_snow_enable)
   * - erf.radiation.seb_snow_critical_swe_kg_m2 (real, optional, default 10, > 0; only with seb_snow_enable)
   * - erf.radiation.seb_snow_roughness (bool, optional, default false; only with seb_snow_enable)
   * - erf.radiation.seb_snow_roughness_length_m (real, optional, default 1e-3, > 0; only with seb_snow_roughness)
   * - erf.radiation.seb_snow_ageing_enable (bool, optional, default false; only with seb_snow_enable)
   * - erf.radiation.seb_snow_density_min_kg_m3 (real, optional, default 100, > 0 and < seb_snow_density_max_kg_m3; only with seb_snow_ageing_enable)
   * - erf.radiation.seb_snow_density_max_kg_m3 (real, optional, default 300, > seb_snow_density_min_kg_m3 and <= 900; only with seb_snow_ageing_enable)
   * - erf.radiation.seb_snow_initial_density_kg_m3 (real, optional, default seb_snow_density_min_kg_m3, in [seb_snow_density_min_kg_m3, seb_snow_density_max_kg_m3]; only with seb_snow_ageing_enable)
   * - erf.radiation.seb_snow_albedo_min (real, optional, default 0.50, in [0, seb_snow_albedo_max); only with seb_snow_ageing_enable)
   * - erf.radiation.seb_snow_albedo_max (real, optional, default 0.85, in (seb_snow_albedo_min, 1]; only with seb_snow_ageing_enable)
   * - erf.radiation.seb_snow_refresh_swe_kg_m2 (real, optional, default 10, > 0; only with seb_snow_ageing_enable)
   * - erf.radiation.seb_snow_thermal_swe_kg_m2 (real, optional, default 70, > 0; only with seb_snow_ageing_enable)
   * - erf.radiation.seb_snow_canopy_masking (bool, optional, default false; only with seb_snow_ageing_enable; true needs seb_deep_prognostic_enable and seb_vegetation_type)
   * - erf.radiation.seb_soil_freezing_enable (bool, optional, default false; needs seb_deep_prognostic_enable; not with seb_soil_type_from_file)
   * - erf.radiation.seb_soil_ice_sfc_default (real, optional, default 0, in [0, porosity - 0.01]; only with seb_soil_freezing_enable)
   * - erf.radiation.seb_soil_ice_deep_default (real, optional, default 0, in [0, porosity - 0.01]; only with seb_soil_freezing_enable)
   *
   * Sub-option queries are only performed when the two-stream model is selected.
   */
  /**
   * @brief Bring an out-of-range input back into its valid range and say so.
   * Every erf.radiation.* value with a physical range passes through one of
   * these, so a typo in a deck is reported instead of silently corrected.
   */
  static void clamp_low (const char* key, amrex::Real& value, amrex::Real lo)
  {
    if (value < lo) {
      if (amrex::ParallelDescriptor::IOProcessor()) {
        amrex::Print() << "WARNING: erf.radiation." << key << " = " << value
                       << " is below its minimum " << lo << "; using " << lo << "\n";
      }
      value = lo;
    }
  }
  static void clamp_high (const char* key, amrex::Real& value, amrex::Real hi)
  {
    if (value > hi) {
      if (amrex::ParallelDescriptor::IOProcessor()) {
        amrex::Print() << "WARNING: erf.radiation." << key << " = " << value
                       << " is above its maximum " << hi << "; using " << hi << "\n";
      }
      value = hi;
    }
  }
  static void reset_nonpositive (const char* key, amrex::Real& value, amrex::Real fallback)
  {
    if (!std::isfinite(value) || value <= 0.0) {
      if (amrex::ParallelDescriptor::IOProcessor()) {
        amrex::Print() << "WARNING: erf.radiation." << key << " = " << value
                       << " must be positive; using " << fallback << "\n";
      }
      value = fallback;
    }
  }

  void init_params (bool two_stream_selected, bool rrtmgp_selected, std::string pp_prefix)
  {
    amrex::ParmParse pp(pp_prefix);
    enabled = two_stream_selected;
    rrtmgp_drives_seb = false;

    // A refined hierarchy is supported: every level runs its own column sweep
    // and writes its own heating rates. The one requirement is that each
    // level's grids span that level's domain in z, because the sweep imposes
    // top-of-atmosphere and surface boundary conditions at the ends of a box.
    // That is checked where the grids exist, not here: ERF_RefineBox.cpp for
    // an explicit erf.boxN refinement box, and TwoStreamRadiation::define_level
    // for every path including tagged refinement and regrid.

    // Only query sub-options if the two-stream model is selected
    if (enabled) {
      pp.query("radiation.sw_enabled", sw_enabled);
      pp.query("radiation.lw_enabled", lw_enabled);
      pp.query("radiation.tau_per_layer", tau_per_layer);
      pp.query("radiation.tau_lw_per_layer", tau_lw_per_layer);

      // The sun, the site and the surface temperature come from the keys the
      // RRTMGP interface reads, so the two models share one set of inputs.
      // ParmParse ignores a key nobody reads, so a deck still carrying one of
      // the earlier two-stream-only keys would run with silently different
      // settings: stop and name the replacement instead.
      static const char* retired_keys[][2] = {
          {"radiation.solar_zenith",
           "erf.fixed_solar_zenith_angle, which is the cosine of the angle (60 degrees is 0.5)"},
          {"radiation.solar_zenith_deg",
           "erf.fixed_solar_zenith_angle, which is the cosine of the angle (60 degrees is 0.5)"},
          {"radiation.S0", "erf.fixed_total_solar_irradiance"},
          {"radiation.earth_sun_distance_enable",
           "nothing: leave erf.fixed_total_solar_irradiance unset and the irradiance follows the date"},
          {"radiation.surface_temp_k", "erf.rad_t_sfc"},
          {"radiation.solar_geometry_dynamic_enable",
           "nothing: leave erf.fixed_solar_zenith_angle unset and the sun follows start_datetime"},
          {"radiation.latitude_deg", "erf.rad_cons_lat"},
          {"radiation.longitude_deg", "erf.rad_cons_lon"},
          {"radiation.day_of_year", "start_datetime"},
          {"radiation.time_zone_offset_hours",
           "nothing: start_datetime is UTC and the longitude sets the local solar time"},
      };
      for (const auto& entry : retired_keys) {
          if (pp.contains(entry[0])) {
              amrex::Abort(std::string("erf.") + entry[0] + " is no longer read by the "
                           "two-stream model; use " + entry[1] + ".");
          }
      }
      pp.query("fixed_solar_zenith_angle", fixed_solar_zenith_angle);
      if (fixed_solar_zenith_angle > 1.0) {
          amrex::Abort("erf.fixed_solar_zenith_angle = " + std::to_string(fixed_solar_zenith_angle) +
                       " is the cosine of the solar zenith angle (as for RRTMGP) and cannot "
                       "exceed 1; 60 degrees is 0.5.");
      }
      pp.query("fixed_total_solar_irradiance", fixed_total_solar_irradiance);
      if (!pp.query("rad_t_sfc", rad_t_sfc)) {
          amrex::Abort("erf.radiation_model = TwoStream needs erf.rad_t_sfc, the surface "
                       "temperature [K] used where no land-surface model or surface layer "
                       "supplies one (the same input RRTMGP requires).");
      }
      if (!std::isfinite(rad_t_sfc) || rad_t_sfc <= 0.0) {
          amrex::Abort("erf.rad_t_sfc = " + std::to_string(rad_t_sfc) + " must be a positive temperature [K].");
      }
      pp.query("rad_cons_lat", rad_cons_lat);
      pp.query("rad_cons_lon", rad_cons_lon);
      if (!std::isfinite(rad_cons_lat) || rad_cons_lat < -90.0 || rad_cons_lat > 90.0) {
          amrex::Abort("erf.rad_cons_lat = " + std::to_string(rad_cons_lat) + " must lie in [-90, 90] degrees.");
      }
      if (!std::isfinite(rad_cons_lon) || rad_cons_lon < -180.0 || rad_cons_lon > 180.0) {
          amrex::Abort("erf.rad_cons_lon = " + std::to_string(rad_cons_lon) + " must lie in [-180, 180] degrees.");
      }
      pp.query("rad_orbital_year", rad_orbital_year);
      pp.query("rad_orbital_eccentricity", rad_orbital_eccentricity);
      pp.query("rad_orbital_obliquity", rad_orbital_obliquity);
      pp.query("rad_orbital_mvelp", rad_orbital_mvelp);
      if (pp.contains("rad_freq_in_steps") && amrex::ParallelDescriptor::IOProcessor()) {
          amrex::Print() << "WARNING: erf.rad_freq_in_steps is not read by the two-stream model, "
                            "which runs every step.\n";
      }
      std::string tau_model_str = "per_layer";
      pp.query("radiation.tau_model", tau_model_str);
      if (tau_model_str == "per_layer") {
        tau_model = TauModel::PerLayer;
      } else if (tau_model_str == "mass") {
        tau_model = TauModel::Mass;
      } else {
        // The two models give very different column optical depths, so say so
        // rather than let a misspelling quietly pick the default.
        tau_model = TauModel::PerLayer;
      if (amrex::ParallelDescriptor::IOProcessor()) {
        amrex::Print() << "WARNING: unknown erf.radiation.tau_model '"
                         << tau_model_str << "'; valid values are per_layer "
                            "and mass. Using per_layer.\n";
        }
      }
      pp.query("radiation.sw_kabs_dry", sw_kabs_dry);
      pp.query("radiation.sw_kscat_dry", sw_kscat_dry);
      pp.query("radiation.sw_kabs_vapor", sw_kabs_vapor);
      pp.query("radiation.sw_kext_cloud", sw_kext_cloud);
      pp.query("radiation.sw_cloud_omega", sw_cloud_omega);
      pp.query("radiation.sw_cloud_g", sw_cloud_g);
      clamp_low("sw_kabs_dry", sw_kabs_dry, 0.0);
      clamp_low("sw_kscat_dry", sw_kscat_dry, 0.0);
      clamp_low("sw_kabs_vapor", sw_kabs_vapor, 0.0);
      clamp_low("sw_kext_cloud", sw_kext_cloud, 0.0);
      clamp_low("sw_cloud_omega", sw_cloud_omega, 0.0);
      clamp_high("sw_cloud_omega", sw_cloud_omega, 1.0);
      clamp_low("sw_cloud_g", sw_cloud_g, -1.0);
      clamp_high("sw_cloud_g", sw_cloud_g, 1.0);
      pp.query("radiation.lw_mass_absorption_enable", lw_mass_absorption_enable);
      pp.query("radiation.lw_kabs_dry", lw_kabs_dry);
      pp.query("radiation.lw_kabs_vapor", lw_kabs_vapor);
      pp.query("radiation.lw_kabs_cloud", lw_kabs_cloud);
      clamp_low("lw_kabs_dry", lw_kabs_dry, 0.0);
      clamp_low("lw_kabs_vapor", lw_kabs_vapor, 0.0);
      clamp_low("lw_kabs_cloud", lw_kabs_cloud, 0.0);
      pp.query("radiation.v", verbosity);
      pp.query("radiation.diag_file", diag_file);

      // Cloud optical properties (all optional; the defaults leave the
      // column clear-sky)
      std::string tau_profile_type_str = "constant";
      pp.query("radiation.tau_profile_type", tau_profile_type_str);
      if (tau_profile_type_str == "constant") {
        tau_profile_type = TauProfileType::Constant;
      } else if (tau_profile_type_str == "cloud_layer") {
        tau_profile_type = TauProfileType::CloudLayer;
      } else {
        // Falling back to constant drops a requested cloud layer, so say so.
        tau_profile_type = TauProfileType::Constant;
      if (amrex::ParallelDescriptor::IOProcessor()) {
        amrex::Print() << "WARNING: unknown erf.radiation.tau_profile_type '"
                         << tau_profile_type_str << "'; valid values are "
                            "constant and cloud_layer. Using constant, so no "
                            "cloud layer is applied.\n";
        }
      }
      pp.query("radiation.cloud_base_height_m", cloud_base_height_m);
      pp.query("radiation.cloud_top_height_m", cloud_top_height_m);
      pp.query("radiation.cloud_tau_per_layer", cloud_tau_per_layer);
      pp.query("radiation.cloud_fraction", cloud_fraction);

      // Parameter validation (R5/R5'): clip cloud_fraction to [0, 1]
      clamp_low("cloud_fraction", cloud_fraction, 0.0);
      clamp_high("cloud_fraction", cloud_fraction, 1.0);
      clamp_low("cloud_tau_per_layer", cloud_tau_per_layer, 0.0);
      if (cloud_top_height_m < cloud_base_height_m) {
        cloud_top_height_m = cloud_base_height_m;
      }

      // Scattering parameters (all optional; the defaults leave the
      // shortwave direct-beam only)
      pp.query("radiation.single_scattering_albedo", single_scattering_albedo);
      pp.query("radiation.asymmetry_factor", asymmetry_factor);
      pp.query("radiation.cloud_single_scattering_albedo", cloud_single_scattering_albedo);
      pp.query("radiation.cloud_asymmetry_factor", cloud_asymmetry_factor);

      // Parameter validation (R5/R5'): clip albedos to [0, 1] and
      // asymmetry factors to [-1, 1]
      clamp_low("single_scattering_albedo", single_scattering_albedo, 0.0);
      clamp_high("single_scattering_albedo", single_scattering_albedo, 1.0);
      clamp_low("asymmetry_factor", asymmetry_factor, -1.0);
      clamp_high("asymmetry_factor", asymmetry_factor, 1.0);
      clamp_low("cloud_single_scattering_albedo", cloud_single_scattering_albedo, 0.0);
      clamp_high("cloud_single_scattering_albedo", cloud_single_scattering_albedo, 1.0);
      clamp_low("cloud_asymmetry_factor", cloud_asymmetry_factor, -1.0);
      clamp_high("cloud_asymmetry_factor", cloud_asymmetry_factor, 1.0);

      // Runtime diagnostics controls (all optional; every channel is on
      // by default)
      pp.query("radiation.diag_enable", diag_enable);
      pp.query("radiation.diag_stdout_enable", diag_stdout_enable);
      pp.query("radiation.diag_tagged_enable", diag_tagged_enable);
      pp.query("radiation.diag_regtest_line_enable", diag_regtest_line_enable);
      pp.query("radiation.diag_csv_enable", diag_csv_enable);
      pp.query("radiation.diag_callsite_mode", diag_callsite_mode);
      pp.query("radiation.diag_dedup_tol", diag_dedup_tol);

      // Validate the call-site mode
      if (diag_callsite_mode != "both" &&
          diag_callsite_mode != "pre_only" &&
          diag_callsite_mode != "post_only") {
      if (amrex::ParallelDescriptor::IOProcessor()) {
        amrex::Print() << "WARNING: unknown erf.radiation.diag_callsite_mode '"
                         << diag_callsite_mode << "'; valid values are both, "
                            "pre_only and post_only. Using both.\n";
        }
        diag_callsite_mode = "both";
      }
      // Ensure dedup tolerance is non-negative
      clamp_low("diag_dedup_tol", diag_dedup_tol, 0.0);

      // Surface heterogeneity fallback parameters (all optional; only used
      // when hetero
      // LSM/radiation interface fields are absent or invalid)
      pp.query("radiation.surface_albedo_sw", surface_albedo_sw);
      pp.query("radiation.surface_emissivity_lw", surface_emissivity_lw);
      pp.query("radiation.surface_albedo_sw_diffuse", surface_albedo_sw_diffuse);
      pp.query("radiation.sw_visible_fraction", sw_visible_fraction);
      if (!std::isfinite(sw_visible_fraction) || sw_visible_fraction < 0.0 || sw_visible_fraction > 1.0) {
          amrex::Abort("erf.radiation.sw_visible_fraction must be finite and in [0, 1]");
      }
      clamp_high("surface_albedo_sw_diffuse", surface_albedo_sw_diffuse, 1.0);

      // Clamp albedo/emissivity to [0, 1]
      clamp_low("surface_albedo_sw", surface_albedo_sw, 0.0);
      clamp_high("surface_albedo_sw", surface_albedo_sw, 1.0);
      clamp_low("surface_emissivity_lw", surface_emissivity_lw, 0.0);
      clamp_high("surface_emissivity_lw", surface_emissivity_lw, 1.0);

      // Dynamic optical depth diagnosis from moisture/clouds
      // (all optional; disabled by default)
      pp.query("radiation.tau_sw_dynamic_enable", tau_sw_dynamic_enable);
      pp.query("radiation.tau_lw_dynamic_enable", tau_lw_dynamic_enable);
      pp.query("radiation.tau_sw_coeff_qv", tau_sw_coeff_qv);
      pp.query("radiation.tau_sw_coeff_qc", tau_sw_coeff_qc);
      pp.query("radiation.tau_lw_coeff_qv", tau_lw_coeff_qv);
      pp.query("radiation.tau_lw_coeff_qc", tau_lw_coeff_qc);

      // Clamp the dynamic tau coefficients
      // to nonnegative (negative would give unphysical behavior)
      clamp_low("tau_sw_coeff_qv", tau_sw_coeff_qv, 0.0);
      clamp_low("tau_sw_coeff_qc", tau_sw_coeff_qc, 0.0);
      clamp_low("tau_lw_coeff_qv", tau_lw_coeff_qv, 0.0);
      clamp_low("tau_lw_coeff_qc", tau_lw_coeff_qc, 0.0);

      // Prognostic cloud fraction diagnosis from RH/qc
      // (all optional; disabled by default)
      pp.query("radiation.cloud_fraction_prog_enable", cloud_fraction_prog_enable);
      pp.query("radiation.cloud_fraction_rh_min", cloud_fraction_rh_min);
      pp.query("radiation.cloud_fraction_rh_max", cloud_fraction_rh_max);
      pp.query("radiation.cloud_fraction_qc_scale", cloud_fraction_qc_scale);

      // Clamp the cloud fraction parameters
      // to physically reasonable ranges
      clamp_low("cloud_fraction_rh_min", cloud_fraction_rh_min, 0.0);
      clamp_high("cloud_fraction_rh_min", cloud_fraction_rh_min, 1.0);
      clamp_low("cloud_fraction_rh_max", cloud_fraction_rh_max, 0.0);
      clamp_high("cloud_fraction_rh_max", cloud_fraction_rh_max, 1.0);
      if (cloud_fraction_rh_max < cloud_fraction_rh_min) {
        cloud_fraction_rh_max = cloud_fraction_rh_min;
      }
      // qc is divided by this scale, and the kernel drops the qc term when it is not
      // positive; clamping a bad value to zero would switch that term off silently
      if (!(cloud_fraction_qc_scale > 0.0)) {
        amrex::Abort("erf.radiation.cloud_fraction_qc_scale = " + std::to_string(cloud_fraction_qc_scale) +
                     " must be positive [kg/kg].");
      }

      // Prescribed bulk aerosol/turbidity optical depth
      // (all optional; disabled by default)
      pp.query("radiation.aerosol_enable", aerosol_enable);

      // Parse aerosol profile type as string
      std::string aerosol_profile_type_str = "constant";
      pp.query("radiation.aerosol_profile_type", aerosol_profile_type_str);
      if (aerosol_profile_type_str == "constant") {
        aerosol_profile_type = AerosolProfileType::Constant;
      } else if (aerosol_profile_type_str == "exponential") {
        aerosol_profile_type = AerosolProfileType::Exponential;
      } else if (aerosol_profile_type_str == "table") {
        // The table lookup is not implemented and contributes no optical
        // depth. Keep the selection so the run is not silently given a
        // different profile, and say what it means.
        aerosol_profile_type = AerosolProfileType::Table;
      if (amrex::ParallelDescriptor::IOProcessor()) {
        amrex::Print() << "WARNING: erf.radiation.aerosol_profile_type = table is "
                            "not implemented and contributes no aerosol optical "
                            "depth. Use constant or exponential.\n";
        }
      } else {
        // Falling through to constant would hide a misspelling.
        aerosol_profile_type = AerosolProfileType::Constant;
      if (amrex::ParallelDescriptor::IOProcessor()) {
        amrex::Print() << "WARNING: unknown erf.radiation.aerosol_profile_type '"
                         << aerosol_profile_type_str << "'; valid values are "
                            "constant and exponential. Using constant.\n";
        }
      }

      pp.query("radiation.aerosol_tau_per_layer", aerosol_tau_per_layer);
      pp.query("radiation.aerosol_scale_height_m", aerosol_scale_height_m);
      pp.query("radiation.aerosol_tau_surface", aerosol_tau_surface);

      // Clamp the aerosol parameters
      // to physically reasonable ranges
      clamp_low("aerosol_tau_per_layer", aerosol_tau_per_layer, 0.0);
      clamp_low("aerosol_tau_surface", aerosol_tau_surface, 0.0);
      reset_nonpositive("aerosol_scale_height_m", aerosol_scale_height_m, 2000.0);

      read_seb_params(pp);
    } else if (rrtmgp_selected) {
      // RRTMGP drives the force-restore ground (ForceRestoreRRTMGP) with the same
      // erf.radiation.seb_* inputs. The ground's starting skin is erf.rad_t_sfc, which
      // RRTMGP itself requires; its albedo and emissivity are the two inputs below.
      // The two-stream model's other erf.radiation.* inputs are not read.
      pp.query("radiation.seb_enable", seb_enable);
      bool seb_diag = false;
      bool seb_prog = false;
      pp.query("radiation.seb_diagnostic_enable", seb_diag);
      pp.query("radiation.seb_prognostic_enable", seb_prog);
      if (seb_enable || seb_diag || seb_prog) {
        rrtmgp_drives_seb = true;
        read_rrtmgp_ground_params(pp);
        read_seb_params(pp);
        // The ground is RRTMGP's lower boundary as soon as a switch is on; it must then also
        // take RRTMGP's fluxes, or RRTMGP would see a ground that the radiation does not heat.
        if (!seb_use_radiation_fluxes) {
          amrex::Abort("erf.radiation_model = RRTMGP with the force-restore ground needs "
                       "erf.radiation.seb_use_radiation_fluxes = true: the ground is RRTMGP's "
                       "lower boundary and takes RRTMGP's shortwave and longwave.");
        }
      }
    }
  }

  /**
   * @brief The erf.radiation.seb_* inputs of the force-restore ground, with their checks.
   * Read by init_params for whichever radiation model drives the ground: the two-stream
   * model or RRTMGP (seb_radiation_selected()).
   */
  void read_seb_params (amrex::ParmParse& pp)
  {
    // Simplified SEB infrastructure fallback parameters
    pp.query("radiation.seb_enable", seb_enable);
    pp.query("radiation.seb_use_radiation_fluxes", seb_use_radiation_fluxes);
    pp.query("radiation.seb_sw_flux_default", seb_sw_flux_default);
    pp.query("radiation.seb_lw_flux_default", seb_lw_flux_default);
    // Through the AMREX_ENUM, case-insensitive and ignoring underscores, so
    // surface_layer, SurfaceLayer and surfacelayer all select SurfaceLayer. The
    // parser throws on any other value; turn that into an abort naming the input.
    try {
        pp.query_enum_sloppy("radiation.seb_turbulent_flux_source",
                             seb_turbulent_flux_source, "_");
    } catch (...) {
        std::string value;
        pp.query("radiation.seb_turbulent_flux_source", value);
        amrex::Abort("erf.radiation.seb_turbulent_flux_source must be surface_layer "
                     "or defaults, not '" + value + "'");
    }
    pp.query("radiation.seb_surface_layer_uses_skin", seb_surface_layer_uses_skin);
    pp.query("radiation.seb_init_skin_from_file", seb_init_skin_from_file);
    pp.query("radiation.seb_init_t_deep_from_file", seb_init_t_deep_from_file);
    pp.query("radiation.seb_init_soil_moisture_from_file", seb_init_soil_moisture_from_file);
    pp.query("radiation.seb_albedo_from_file", seb_albedo_from_file);
    pp.query("radiation.seb_emissivity_from_file", seb_emissivity_from_file);
    pp.query("radiation.seb_surface_layer_uses_moisture", seb_surface_layer_uses_moisture);
    // Checked here, before the checks of seb_soil_type and seb_vegetation_type, which also
    // need the moisture coupling, so that the message names the input that was set.
    pp.query("radiation.seb_soil_type_from_file", seb_soil_type_from_file);
    pp.query("radiation.seb_vegetation_type_from_file", seb_vegetation_type_from_file);
    if ((seb_soil_type_from_file || seb_vegetation_type_from_file) &&
        !seb_surface_layer_uses_moisture) {
        amrex::Abort(std::string("erf.radiation.seb_") +
                     (seb_soil_type_from_file ? "soil" : "vegetation") +
                     "_type_from_file = true needs "
                     "erf.radiation.seb_surface_layer_uses_moisture = true: the surface's "
                     "moisture is what the categories of the file are for");
    }
    pp.query("radiation.seb_soil_moisture_wilt", seb_soil_moisture_wilt);
    pp.query("radiation.seb_soil_moisture_fc", seb_soil_moisture_fc);
    pp.query("radiation.seb_soil_type", seb_soil_type);
    if (seb_soil_type != 0) {
        if (pp.contains("radiation.seb_soil_moisture_wilt") ||
            pp.contains("radiation.seb_soil_moisture_fc")) {
            amrex::Abort("erf.radiation.seb_soil_type sets the wilting point and field "
                         "capacity from Noah-MP's soil table; do not also give "
                         "seb_soil_moisture_wilt or seb_soil_moisture_fc");
        }
        const NoahMPSoilParams* soil = noahmp_soil_params(seb_soil_type);
        if (soil == nullptr || !(soil->smc_ref > soil->smc_wilt)) {
            amrex::Abort("erf.radiation.seb_soil_type = " + std::to_string(seb_soil_type) +
                         " is not a Noah-MP soil category with a field capacity above its "
                         "wilting point (1-19, not 14, water; see ERF_NoahMPSoilTable.H)");
        }
        seb_soil_moisture_wilt = soil->smc_wilt;
        seb_soil_moisture_fc = soil->smc_ref;
    }
    pp.query("radiation.seb_vegetation_type", seb_vegetation_type);
    pp.query("radiation.seb_vegetation_fraction", seb_vegetation_fraction);
    pp.query("radiation.seb_leaf_area_index", seb_leaf_area_index);
    pp.query("radiation.seb_leaf_area_index_follows_date", seb_leaf_area_index_follows_date);
    if (seb_vegetation_type != 0) {
        const NoahMPVegetationParams* veg = noahmp_vegetation_params(seb_vegetation_type);
        if (veg == nullptr) {
            amrex::Abort("erf.radiation.seb_vegetation_type = " + std::to_string(seb_vegetation_type) +
                         " is not a Noah-MP MODIS land-use category (1-20; see "
                         "ERF_NoahMPVegetationTable.H)");
        }
        // Urban (13), snow and ice (15), barren (16), water (17) and barren tundra (20)
        // have LAI and SAI 0 all year in the table: Noah-MP treats such a surface as bare
        // ground. Urban and barren tundra have Z0MVT > 0, so Z0MVT is not the test.
        if (!noahmp_has_vegetation(*veg)) {
            amrex::Abort("erf.radiation.seb_vegetation_type = " + std::to_string(seb_vegetation_type) +
                         " has no vegetation in Noah-MP's table (LAI 0 all year). "
                         "For bare land leave seb_vegetation_type at 0: the soil's resistance "
                         "and roughness (Z0SOIL) then apply.");
        }
        if (!seb_surface_layer_uses_moisture || seb_soil_type == 0) {
            amrex::Abort("erf.radiation.seb_vegetation_type needs "
                         "erf.radiation.seb_surface_layer_uses_moisture = true and "
                         "erf.radiation.seb_soil_type (the bare-soil resistance uses the "
                         "soil's porosity and Clapp-Hornberger b)");
        }
        if (!(std::isfinite(seb_vegetation_fraction) && seb_vegetation_fraction >= 0.0 &&
              seb_vegetation_fraction <= 1.0)) {
            amrex::Abort("erf.radiation.seb_vegetation_fraction must be in [0, 1]; got " +
                         std::to_string(seb_vegetation_fraction));
        }
        if (pp.contains("radiation.seb_leaf_area_index") && seb_leaf_area_index_follows_date) {
            amrex::Abort("erf.radiation.seb_leaf_area_index_follows_date = true takes the leaf "
                         "area index from Noah-MP's table at each step: do not give "
                         "erf.radiation.seb_leaf_area_index as well");
        }
        if (pp.contains("radiation.seb_leaf_area_index")) {
            if (!(std::isfinite(seb_leaf_area_index) && seb_leaf_area_index >= 0.0)) {
                amrex::Abort("erf.radiation.seb_leaf_area_index must be >= 0; got " +
                             std::to_string(seb_leaf_area_index));
            }
        } else {
            // The table's monthly LAI at the start date and time, as Noah-MP interpolates it
            // (its day of the year counts from 0 at 00:00 on 1 January).
            std::string start;
            amrex::ParmParse pp_top;
            amrex::Real day = 0.0, days_in_year = 0.0;
            if (!pp_top.query("start_datetime", start) ||
                !noahmp_day_of_year(start, day, days_in_year)) {
                amrex::Abort(seb_leaf_area_index_follows_date
                    ? "erf.radiation.seb_leaf_area_index_follows_date = true needs a valid "
                      "start_datetime (YYYY-MM-DD HH:MM:SS): the leaf area index follows the "
                      "model date from it"
                    : "erf.radiation.seb_vegetation_type: give "
                      "erf.radiation.seb_leaf_area_index, or a valid start_datetime "
                      "(YYYY-MM-DD HH:MM:SS) so that it can be taken from the table");
            }
            seb_leaf_area_index = noahmp_leaf_area_index(*veg, day, days_in_year,
                                                         rad_cons_lat < 0.0);
            if (amrex::ParallelDescriptor::IOProcessor()) {
                amrex::Print() << "NOTE: erf.radiation.seb_leaf_area_index = "
                               << seb_leaf_area_index << ", Noah-MP's table value for land-use "
                                  "category " << seb_vegetation_type << " at " << start
                               << (seb_leaf_area_index_follows_date
                                   ? "; it follows the model date at every step "
                                     "(erf.radiation.seb_leaf_area_index_follows_date).\n"
                                   : ", fixed for the run.\n");
            }
        }
    }
    // The categories from the file feed the surface's moisture (and with
    // seb_heat_capacity_from_soil_water the heat capacity), and each refines the
    // one category of its kind, which still sets what the maps do not (the hydrology,
    // the heat capacity otherwise, the roughness, the vegetated fraction and leaf area index, and
    // the values of the water columns).
    if (seb_soil_type_from_file && seb_soil_type == 0) {
        amrex::Abort("erf.radiation.seb_soil_type_from_file = true needs "
                     "erf.radiation.seb_soil_type: it sets the soil of the water columns, "
                     "the hydrology and the roughness, which the file's categories do not, "
                     "and the heat capacity unless "
                     "erf.radiation.seb_heat_capacity_from_soil_water");
    }
    if (seb_vegetation_type_from_file && seb_vegetation_type == 0) {
        amrex::Abort("erf.radiation.seb_vegetation_type_from_file = true needs "
                     "erf.radiation.seb_vegetation_type: it sets the vegetated fraction, "
                     "the leaf area index and the roughness, which the file's categories "
                     "do not");
    }
    pp.query("radiation.seb_hfx_default", seb_hfx_default);
    pp.query("radiation.seb_lh_default", seb_lh_default);
    pp.query("radiation.seb_grdflx_default", seb_grdflx_default);
    pp.query("radiation.seb_q_sfc_default", seb_q_sfc_default);
    pp.query("radiation.seb_t_deep_default", seb_t_deep_default);
    pp.query("radiation.seb_q_deep_default", seb_q_deep_default);

    // SEB diagnostic mode
    pp.query("radiation.seb_diagnostic_enable", seb_diagnostic_enable);

    // Auto-enable seb_enable if seb_diagnostic_enable is requested but seb_enable is false
    if (seb_diagnostic_enable && !seb_enable) {
        seb_enable = true;  // Internal auto-enable for safety/simplicity
    }

    // SEB prognostic mode parameters
    pp.query("radiation.seb_prognostic_enable", seb_prognostic_enable);
    pp.query("radiation.seb_surface_heat_capacity", seb_surface_heat_capacity);
    pp.query("radiation.seb_heat_capacity_from_soil_water", seb_heat_capacity_from_soil_water);
    pp.query("radiation.seb_moisture_c1_from_soil", seb_moisture_c1_from_soil);
    pp.query("radiation.seb_restore_timescale_s", seb_restore_timescale_s);
    pp.query("radiation.seb_moisture_layer_depth_m", seb_moisture_layer_depth_m);
    pp.query("radiation.seb_moisture_restore_timescale_s", seb_moisture_restore_timescale_s);
    pp.query("radiation.seb_prognostic_t_min_k", seb_prognostic_t_min_k);
    pp.query("radiation.seb_prognostic_t_max_k", seb_prognostic_t_max_k);
    pp.query("radiation.seb_prognostic_q_min", seb_prognostic_q_min);
    pp.query("radiation.seb_prognostic_q_max", seb_prognostic_q_max);
    // The force-restore hydrology (ERF_ForceRestoreHydrology.H); checked at the end.
    try {
        pp.query_enum_sloppy("radiation.seb_precipitation_source",
                             seb_precipitation_source, "_");
    } catch (...) {
        std::string value;
        pp.query("radiation.seb_precipitation_source", value);
        amrex::Abort("erf.radiation.seb_precipitation_source must be none or microphysics, "
                     "not '" + value + "'");
    }
    pp.query("radiation.seb_soil_porosity", seb_soil_porosity);
    pp.query("radiation.seb_deep_prognostic_enable", seb_deep_prognostic_enable);
    pp.query("radiation.seb_deep_layer_depth_m", seb_deep_layer_depth_m);
    pp.query("radiation.seb_drainage_enable", seb_drainage_enable);
    pp.query("radiation.seb_drainage_c3_m", seb_drainage_c3_m);
    pp.query("radiation.seb_snow_enable", seb_snow_enable);
    pp.query("radiation.seb_snow_initial_swe_kg_m2", seb_snow_initial_swe_kg_m2);
    pp.query("radiation.seb_snow_albedo", seb_snow_albedo);
    pp.query("radiation.seb_snow_critical_swe_kg_m2", seb_snow_critical_swe_kg_m2);
    pp.query("radiation.seb_snow_roughness", seb_snow_roughness);
    pp.query("radiation.seb_snow_roughness_length_m", seb_snow_roughness_length_m);
    pp.query("radiation.seb_snow_ageing_enable", seb_snow_ageing_enable);
    pp.query("radiation.seb_snow_density_min_kg_m3", seb_snow_density_min_kg_m3);
    pp.query("radiation.seb_snow_density_max_kg_m3", seb_snow_density_max_kg_m3);
    // New snow unless given.
    seb_snow_initial_density_kg_m3 = seb_snow_density_min_kg_m3;
    pp.query("radiation.seb_snow_initial_density_kg_m3", seb_snow_initial_density_kg_m3);
    pp.query("radiation.seb_snow_albedo_min", seb_snow_albedo_min);
    pp.query("radiation.seb_snow_albedo_max", seb_snow_albedo_max);
    pp.query("radiation.seb_snow_refresh_swe_kg_m2", seb_snow_refresh_swe_kg_m2);
    pp.query("radiation.seb_snow_thermal_swe_kg_m2", seb_snow_thermal_swe_kg_m2);
    pp.query("radiation.seb_snow_canopy_masking", seb_snow_canopy_masking);
    pp.query("radiation.seb_soil_freezing_enable", seb_soil_freezing_enable);
    // Checked here, before the hydrology's checks, so that the message names the two
    // inputs that were set. The soil ice caps the ice and forms its rates with the one
    // porosity of the run, while the soil-water factor would scale each column's own.
    if (seb_soil_freezing_enable && seb_soil_type_from_file) {
        amrex::Abort("erf.radiation.seb_soil_freezing_enable = true cannot be used with "
                     "erf.radiation.seb_soil_type_from_file = true: the soil ice uses one "
                     "porosity for the run (erf.radiation.seb_soil_porosity or that of "
                     "erf.radiation.seb_soil_type), not that of each column's soil type");
    }
    pp.query("radiation.seb_soil_ice_sfc_default", seb_soil_ice_sfc_default);
    pp.query("radiation.seb_soil_ice_deep_default", seb_soil_ice_deep_default);

    // The prognostic update needs the SEB fields and the residual, so
    // requesting it turns on the infrastructure it depends on. Report that,
    // since it changes settings the user did not set.
    if (seb_prognostic_enable && (!seb_enable || !seb_diagnostic_enable)) {
        if (amrex::ParallelDescriptor::IOProcessor()) {
            amrex::Print() << "NOTE: erf.radiation.seb_prognostic_enable = true "
                              "also enables seb_enable and "
                              "seb_diagnostic_enable, which it depends on.\n";
        }
        seb_enable = true;
        seb_diagnostic_enable = true;
    }

    if (!std::isfinite(seb_sw_flux_default)) seb_sw_flux_default = 0.0;
    if (!std::isfinite(seb_lw_flux_default)) seb_lw_flux_default = 0.0;
    if (!std::isfinite(seb_hfx_default)) seb_hfx_default = 0.0;
    if (!std::isfinite(seb_lh_default)) seb_lh_default = 0.0;
    if (!std::isfinite(seb_grdflx_default)) seb_grdflx_default = 0.0;
    if (!std::isfinite(seb_q_sfc_default)) seb_q_sfc_default = 0.0;
    reset_nonpositive("seb_t_deep_default", seb_t_deep_default, 300.0);
    if (!std::isfinite(seb_q_deep_default)) seb_q_deep_default = 0.0;

    seb_sw_flux_default = amrex::max(amrex::Real(-2000.0), amrex::min(amrex::Real(2000.0), seb_sw_flux_default));
    seb_lw_flux_default = amrex::max(amrex::Real(-2000.0), amrex::min(amrex::Real(2000.0), seb_lw_flux_default));
    seb_hfx_default = amrex::max(amrex::Real(-2000.0), amrex::min(amrex::Real(2000.0), seb_hfx_default));
    seb_lh_default = amrex::max(amrex::Real(-2000.0), amrex::min(amrex::Real(2000.0), seb_lh_default));
    seb_grdflx_default = amrex::max(amrex::Real(-2000.0), amrex::min(amrex::Real(2000.0), seb_grdflx_default));
    seb_q_sfc_default = amrex::max(amrex::Real(0.0), amrex::min(amrex::Real(1.0), seb_q_sfc_default));
    seb_q_deep_default = amrex::max(amrex::Real(0.0), amrex::min(amrex::Real(1.0), seb_q_deep_default));

    // Two-way coupling needs a skin that evolves, and a balance that removes the
    // flux the surface layer computes from it.
    if (seb_surface_layer_uses_skin) {
        if (!seb_prognostic_enable) {
            amrex::Abort("erf.radiation.seb_surface_layer_uses_skin = true needs "
                         "erf.radiation.seb_prognostic_enable = true: without it the "
                         "skin temperature does not evolve");
        }
        if (seb_turbulent_flux_source != SEBTurbulentFluxSource::SurfaceLayer) {
            amrex::Abort("erf.radiation.seb_surface_layer_uses_skin = true needs "
                         "erf.radiation.seb_turbulent_flux_source = surface_layer: the "
                         "balance must remove the heat flux the surface layer computes "
                         "from the skin");
        }
    }

    // The skin of the initial file is a first value of a field that evolves. Without the
    // prognostic balance the skin is set back to rad_t_sfc at every radiation step.
    if (seb_init_skin_from_file && !seb_prognostic_enable) {
        amrex::Abort("erf.radiation.seb_init_skin_from_file = true needs "
                     "erf.radiation.seb_prognostic_enable = true: without it the skin "
                     "temperature is erf.rad_t_sfc at every radiation step");
    }

    // The deep temperature is read only by the prognostic update of the skin, and the
    // wrfinput reader holds TMN only when that update runs.
    if (seb_init_t_deep_from_file && !seb_prognostic_enable) {
        amrex::Abort("erf.radiation.seb_init_t_deep_from_file = true needs "
                     "erf.radiation.seb_prognostic_enable = true: only the prognostic "
                     "skin temperature restores toward the deep temperature");
    }

    // The soil water of the file is a first value of q_s, which evolves only in the
    // prognostic balance; without it q_s is seb_q_sfc_default at every radiation step.
    if (seb_init_soil_moisture_from_file && !seb_prognostic_enable) {
        amrex::Abort("erf.radiation.seb_init_soil_moisture_from_file = true needs "
                     "erf.radiation.seb_prognostic_enable = true: without it the soil "
                     "water is erf.radiation.seb_q_sfc_default at every radiation step");
    }

    // The wrfinput reader keeps the file's land fields (ALBBCK, ALBEDO, EMISS) only for
    // the prognostic balance without a land model; without it there is no map to take.
    if (seb_albedo_from_file && !seb_prognostic_enable) {
        amrex::Abort("erf.radiation.seb_albedo_from_file = true needs "
                     "erf.radiation.seb_prognostic_enable = true: the wrfinput reader "
                     "keeps the file's albedo only for the prognostic balance");
    }
    if (seb_emissivity_from_file && !seb_prognostic_enable) {
        amrex::Abort("erf.radiation.seb_emissivity_from_file = true needs "
                     "erf.radiation.seb_prognostic_enable = true: the wrfinput reader "
                     "keeps the file's emissivity only for the prognostic balance");
    }
    // The file holds one broadband albedo. A given diffuse albedo would stay one value
    // over the domain while the direct one follows the file.
    if (seb_albedo_from_file && surface_albedo_sw_diffuse >= 0.0) {
        amrex::Abort("erf.radiation.surface_albedo_sw_diffuse cannot be given with "
                     "erf.radiation.seb_albedo_from_file = true: the file holds one "
                     "broadband albedo for the direct and the diffuse beam");
    }

    // Moisture coupling: the surface mixing ratio is q_sat at the skin temperature, so
    // it needs the skin coupling; and beta needs a wilting point below field capacity.
    // The wilting point and field capacity: checked whenever they are given or used. The
    // drainage alone uses the field capacity and not the wilting point, so it checks fc only.
    if (seb_surface_layer_uses_moisture ||
        pp.contains("radiation.seb_soil_moisture_wilt") ||
        (pp.contains("radiation.seb_soil_moisture_fc") && !seb_drainage_enable)) {
        if (!(std::isfinite(seb_soil_moisture_wilt) && std::isfinite(seb_soil_moisture_fc) &&
              seb_soil_moisture_wilt >= 0.0 && seb_soil_moisture_wilt < seb_soil_moisture_fc &&
              seb_soil_moisture_fc <= 1.0)) {
            amrex::Abort("erf.radiation.seb_soil_moisture_wilt and seb_soil_moisture_fc must "
                         "satisfy 0 <= wilt < fc <= 1 (volumetric water contents); got wilt = " +
                         std::to_string(seb_soil_moisture_wilt) + ", fc = " +
                         std::to_string(seb_soil_moisture_fc));
        }
    } else if (seb_drainage_enable) {
        if (!(std::isfinite(seb_soil_moisture_fc) && seb_soil_moisture_fc > 0.0 &&
              seb_soil_moisture_fc <= 1.0)) {
            amrex::Abort("erf.radiation.seb_soil_moisture_fc must be in (0, 1] with "
                         "seb_drainage_enable (a volumetric water content); got " +
                         std::to_string(seb_soil_moisture_fc));
        }
    }
    // Inputs that only the moisture coupling, the drainage or a vegetation type use: say so
    // rather than ignore them.
    if (!seb_surface_layer_uses_moisture &&
        pp.contains("radiation.seb_soil_moisture_wilt")) {
        amrex::Abort("erf.radiation.seb_soil_moisture_wilt is used only with "
                     "erf.radiation.seb_surface_layer_uses_moisture = true");
    }
    if (!seb_surface_layer_uses_moisture && !seb_drainage_enable &&
        pp.contains("radiation.seb_soil_moisture_fc")) {
        amrex::Abort("erf.radiation.seb_soil_moisture_fc is used only with "
                     "erf.radiation.seb_surface_layer_uses_moisture = true or "
                     "erf.radiation.seb_drainage_enable = true");
    }
    if (seb_vegetation_type == 0 &&
        (pp.contains("radiation.seb_vegetation_fraction") ||
         pp.contains("radiation.seb_leaf_area_index"))) {
        amrex::Abort("erf.radiation.seb_vegetation_fraction and seb_leaf_area_index are used "
                     "only with erf.radiation.seb_vegetation_type");
    }
    if (seb_leaf_area_index_follows_date) {
        const std::string key = "erf.radiation.seb_leaf_area_index_follows_date = true";
        if (seb_vegetation_type == 0) {
            amrex::Abort(key + " needs erf.radiation.seb_vegetation_type (the leaf area index "
                         "comes from its Noah-MP category)");
        }
    }

    if (seb_surface_layer_uses_moisture) {
        if (!seb_surface_layer_uses_skin) {
            amrex::Abort("erf.radiation.seb_surface_layer_uses_moisture = true needs "
                         "erf.radiation.seb_surface_layer_uses_skin = true: the surface "
                         "mixing ratio is the saturation value at the balance's skin "
                         "temperature");
        }
        // With seb_init_soil_moisture_from_file the land columns start from the file and
        // the defaults are the values of the water columns, where the balance does not
        // run: the two NOTEs below would then describe a soil the run does not have.
        if (!seb_init_soil_moisture_from_file &&
            seb_q_sfc_default <= seb_soil_moisture_wilt &&
            amrex::ParallelDescriptor::IOProcessor()) {
            amrex::Print() << "NOTE: erf.radiation.seb_surface_layer_uses_moisture: the soil "
                              "starts at or below the wilting point (seb_q_sfc_default = "
                           << seb_q_sfc_default << ", seb_soil_moisture_wilt = "
                           << seb_soil_moisture_wilt << "), so its soil-water factor is zero: "
                           << (seb_soil_type != 0
                               ? "no transpiration, and the bare soil's pore air is nearly "
                                 "dry (Noah-MP's relative humidity exp(psi g / (R_v T))), so it "
                                 "hardly evaporates and may take up vapor."
                               : "no evaporation at all.")
                           << " Set seb_q_sfc_default (and seb_q_deep_default, which q_s "
                              "restores to) to the soil's water content if that is not meant.\n";
        }
        // q_s restores toward q_deep, which defaults to 0: a forgotten q_deep dries the soil
        // over seb_moisture_restore_timescale_s.
        if (!seb_init_soil_moisture_from_file &&
            seb_q_deep_default < seb_soil_moisture_wilt &&
            amrex::ParallelDescriptor::IOProcessor()) {
            amrex::Print() << "NOTE: erf.radiation.seb_surface_layer_uses_moisture: "
                              "seb_q_deep_default = " << seb_q_deep_default
                           << " is below the wilting point (" << seb_soil_moisture_wilt
                           << "), and q_s restores toward it over seb_moisture_restore_timescale_s"
                              " (" << seb_moisture_restore_timescale_s << " s), drying the soil."
                              " Set seb_q_deep_default to the deep soil's water content if that "
                              "is not meant.\n";
        }
    }

    // The restoring term -(2 pi / tau)(T_s - T_deep) of the force-restore update
    // is the ground heat flux, so a ground flux in the balance as well removes
    // that heat twice.
    if (seb_prognostic_enable && seb_grdflx_default != 0.0 &&
        amrex::ParallelDescriptor::IOProcessor()) {
        amrex::Print() << "WARNING: erf.radiation.seb_grdflx_default = " << seb_grdflx_default
                       << " with seb_prognostic_enable: the force-restore term already "
                          "carries the ground heat flux, so this counts it twice.\n";
    }


    // Validate the prognostic parameters: each must be positive and finite when given
    // (the defaults are), so a typo stops here rather than running on another value.
    auto require_positive = [] (const char* name, amrex::Real value) {
        if (!(std::isfinite(value) && value > 0.0)) {
            amrex::Abort(std::string("erf.radiation.") + name + " must be > 0; got " +
                         std::to_string(value));
        }
    };
    require_positive("seb_surface_heat_capacity", seb_surface_heat_capacity);
    require_positive("seb_restore_timescale_s", seb_restore_timescale_s);
    require_positive("seb_moisture_layer_depth_m", seb_moisture_layer_depth_m);
    require_positive("seb_moisture_restore_timescale_s", seb_moisture_restore_timescale_s);

    // With a Noah-MP soil, the surface heat capacity of that soil at its initial water
    // content: the layer the restore period's temperature wave reaches.
    // The coupled surface layer's land roughness, from the same tables.
    if (seb_surface_layer_uses_skin && seb_soil_type != 0) {
        const NoahMPVegetationParams* veg = (seb_vegetation_type != 0)
                                          ? noahmp_vegetation_params(seb_vegetation_type) : nullptr;
        const amrex::Real f_veg = veg ? seb_vegetation_fraction : amrex::Real(0.0);
        seb_land_roughness = f_veg * (veg ? veg->z0 : amrex::Real(0.0)) +
                             (amrex::Real(1.0) - f_veg) * noahmp_soil_roughness;
        // At least min(Z0MVT, Z0SOIL) > 0: the categories without vegetation stop above,
        // which include all those with Z0MVT = 0 (15, 16, 17).
        AMREX_ALWAYS_ASSERT_WITH_MESSAGE(seb_land_roughness > 0.0,
            "erf.radiation.seb_*: the land roughness from Noah-MP's tables is not positive");
    }

    // C1 of the surface soil water from the soil and its water: what it needs.
    if (seb_moisture_c1_from_soil) {
        const std::string key = "erf.radiation.seb_moisture_c1_from_soil = true";
        if (!seb_prognostic_enable) {
            amrex::Abort(key + " needs erf.radiation.seb_prognostic_enable = true");
        }
        if (seb_soil_type == 0) {
            amrex::Abort(key + " needs erf.radiation.seb_soil_type (C1sat, the porosity, wilting "
                         "point and b come from its category)");
        }
        if (!(seb_np89_c1_sat(seb_soil_type) > 0.0)) {
            amrex::Abort(key + ": erf.radiation.seb_soil_type = " + std::to_string(seb_soil_type) +
                         " has no texture in Noilhan and Planton (1989), Table 2; use 1-4 or "
                         "6-12");
        }
        if (seb_soil_freezing_enable) {
            amrex::Abort(key + " cannot be used with erf.radiation.seb_soil_freezing_enable = "
                         "true: Eq. (19) of Noilhan and Planton (1989) covers liquid soil "
                         "water only");
        }
        const NoahMPSoilParams* soil = noahmp_soil_params(seb_soil_type);
        if (amrex::ParallelDescriptor::IOProcessor()) {
            amrex::Print() << "NOTE: " << key << ": the bare-soil evaporation and the rain "
                           << "enter each land column's surface water through C1 of its soil "
                           << "(Noah-MP soil category " << seb_soil_type << "), integrated over "
                           << "each step";
            // With the soil moisture from file seb_q_sfc_default is the water columns'
            // value, not a land column's start.
            if (!seb_init_soil_moisture_from_file) {
                amrex::Print() << "; at seb_q_sfc_default = " << seb_q_sfc_default << " C1 = "
                               << seb_surface_moisture_c1(seb_q_sfc_default, soil->smc_max,
                                                          soil->smc_wilt, soil->bb,
                                                          seb_np89_c1_sat(seb_soil_type),
                                                          seb_moisture_layer_depth_m);
            }
            amrex::Print() << " (C1 = 1 without the option)"
                           << (seb_soil_type_from_file
                               ? "; land columns of a category without a Table 2 texture "
                                 "keep C1 = 1.\n"
                               : ".\n");
        }
    }

    // The heat capacity of each column from its soil and its deep water: what it needs,
    // and the inputs that take one heat capacity for the run.
    if (seb_heat_capacity_from_soil_water) {
        const std::string key = "erf.radiation.seb_heat_capacity_from_soil_water = true";
        if (!seb_prognostic_enable) {
            amrex::Abort(key + " needs erf.radiation.seb_prognostic_enable = true");
        }
        if (seb_soil_type == 0) {
            amrex::Abort(key + " needs erf.radiation.seb_soil_type (the soil's heat capacity and "
                         "conductivity come from its Noah-MP category)");
        }
        if (!seb_deep_prognostic_enable) {
            amrex::Abort(key + " needs erf.radiation.seb_deep_prognostic_enable = true (the heat "
                         "capacity follows the deep water q_deep, which is constant without it)");
        }
        if (pp.contains("radiation.seb_surface_heat_capacity")) {
            amrex::Abort(key + " forms the surface heat capacity of each column: do not give "
                         "erf.radiation.seb_surface_heat_capacity as well");
        }
        if (seb_snow_enable) {
            amrex::Abort(key + " cannot be used with erf.radiation.seb_snow_enable = true: the "
                         "snow layer takes one surface heat capacity for the run");
        }
        if (seb_soil_freezing_enable) {
            amrex::Abort(key + " cannot be used with erf.radiation.seb_soil_freezing_enable = "
                         "true: the soil ice takes one surface heat capacity for the run");
        }
    }

    // With seb_heat_capacity_from_soil_water each column forms its own at every step
    // (ForceRestoreLand::fill_surface_heat_capacity); the NOTE gives the start-up value.
    if (seb_prognostic_enable && seb_soil_type != 0 && seb_heat_capacity_from_soil_water) {
        const NoahMPSoilParams* soil = noahmp_soil_params(seb_soil_type);
        if (amrex::ParallelDescriptor::IOProcessor()) {
            amrex::Print() << "NOTE: erf.radiation.seb_heat_capacity_from_soil_water = "
                           << "true: each land column takes its surface heat capacity at every "
                           << "step from its soil and its deep water; Noah-MP soil category "
                           << seb_soil_type << " at seb_q_deep_default = " << seb_q_deep_default
                           << " gives "
                           << seb_soil_surface_heat_capacity(seb_q_deep_default, soil->smc_max,
                                                             soil->quartz, noahmp_soil_heat_capacity,
                                                             seb_restore_timescale_s)
                           << " J/m^2/K over " << seb_restore_timescale_s << " s"
                           << (seb_init_soil_moisture_from_file
                               ? " (land columns that start from the file's soil water differ).\n"
                               : ".\n");
        }
    } else if (seb_prognostic_enable && seb_soil_type != 0) {
        // A value given explicitly stands.
        const NoahMPSoilParams* soil = noahmp_soil_params(seb_soil_type);
        const amrex::Real theta = amrex::min(seb_q_sfc_default, soil->smc_max);
        const amrex::Real c = seb_soil_heat_capacity(theta, soil->smc_max, noahmp_soil_heat_capacity);
        const amrex::Real lambda = seb_soil_thermal_conductivity(theta, soil->smc_max, soil->quartz);
        const amrex::Real derived = seb_force_restore_heat_capacity(lambda, c, seb_restore_timescale_s);
        const bool given = pp.contains("radiation.seb_surface_heat_capacity");
        if (!given) { seb_surface_heat_capacity = derived; }
        if (amrex::ParallelDescriptor::IOProcessor()) {
            amrex::Print() << "NOTE: erf.radiation.seb_surface_heat_capacity = "
                           << seb_surface_heat_capacity << " J/m^2/K"
                           << (given ? " as given; Noah-MP soil category " :
                                       ", from Noah-MP soil category ")
                           << seb_soil_type << " at a water content of " << theta
                           << " (heat capacity " << c << " J/m^3/K, conductivity " << lambda
                           << " W/m/K) over " << seb_restore_timescale_s << " s"
                           << (given ? " gives " + std::to_string(derived) : std::string())
                           << ".\n";
        }
    }

    // The range the balance holds the skin in. With the prognostic balance a range that
    // is not one stops the run. erf.rad_t_sfc and seb_t_deep_default are not tested
    // against it: with the snow layer a start above the upper bound is a set-up in use
    // (the bound acts once the snow has melted; CTest TwoStream_SEBSnow, low_bound).
    if (seb_prognostic_enable) {
        if (!(std::isfinite(seb_prognostic_t_min_k) && std::isfinite(seb_prognostic_t_max_k) &&
              seb_prognostic_t_min_k > amrex::Real(0.0) &&
              seb_prognostic_t_min_k < seb_prognostic_t_max_k)) {
            amrex::Abort("erf.radiation.seb_prognostic_t_min_k and seb_prognostic_t_max_k "
                         "must satisfy 0 < t_min_k < t_max_k [K]; got t_min_k = " +
                         std::to_string(seb_prognostic_t_min_k) + ", t_max_k = " +
                         std::to_string(seb_prognostic_t_max_k));
        }
    } else {
        // Not used without the prognostic balance
        if (!std::isfinite(seb_prognostic_t_min_k)) seb_prognostic_t_min_k = 200.0;
        if (!std::isfinite(seb_prognostic_t_max_k)) seb_prognostic_t_max_k = 340.0;
        if (seb_prognostic_t_min_k > seb_prognostic_t_max_k) {
            amrex::Real tmp = seb_prognostic_t_min_k;
            seb_prognostic_t_min_k = seb_prognostic_t_max_k;
            seb_prognostic_t_max_k = tmp;
        }
    }

    // Clamp moisture bounds
    if (!std::isfinite(seb_prognostic_q_min)) seb_prognostic_q_min = 0.0;
    if (!std::isfinite(seb_prognostic_q_max)) seb_prognostic_q_max = 1.0;
    seb_prognostic_q_min = amrex::max(amrex::Real(0.0), amrex::min(amrex::Real(1.0), seb_prognostic_q_min));
    seb_prognostic_q_max = amrex::max(amrex::Real(0.0), amrex::min(amrex::Real(1.0), seb_prognostic_q_max));
    if (seb_prognostic_q_min > seb_prognostic_q_max) {
        amrex::Real tmp = seb_prognostic_q_min;
        seb_prognostic_q_min = seb_prognostic_q_max;
        seb_prognostic_q_max = tmp;
    }

    check_seb_hydrology(pp);
    check_seb_snow(pp);
    check_seb_soil_freezing(pp);
  }

  /**
   * @brief The ground inputs the force-restore ground takes under RRTMGP: its starting
   * skin erf.rad_t_sfc [K], its albedo erf.radiation.surface_albedo_sw [1] and its
   * emissivity erf.radiation.surface_emissivity_lw [1], under the keys the two-stream
   * model reads. Each stops the run naming the input, never clamps.
   */
  void read_rrtmgp_ground_params (amrex::ParmParse& pp)
  {
    if (!pp.query("rad_t_sfc", rad_t_sfc)) {
      amrex::Abort("erf.radiation_model = RRTMGP with the force-restore ground "
                   "(erf.radiation.seb_*) needs erf.rad_t_sfc, the ground's starting skin "
                   "temperature [K].");
    }
    // The site latitude, which RRTMGP reads too: with erf.radiation.seb_vegetation_type the
    // table leaf-area index is shifted half a year in the southern hemisphere.
    pp.query("rad_cons_lat", rad_cons_lat);
    if (!std::isfinite(rad_cons_lat) || rad_cons_lat < -90.0 || rad_cons_lat > 90.0) {
      amrex::Abort("erf.rad_cons_lat = " + std::to_string(rad_cons_lat) + " must lie in [-90, 90] degrees.");
    }
    // The ground's line per level and step (ForceRestoreRRTMGP::post_dycore), as for the
    // two-stream model's diagnostics
    pp.query("radiation.diag_stdout_enable", diag_stdout_enable);
    if (!std::isfinite(rad_t_sfc) || rad_t_sfc <= 0.0) {
      amrex::Abort("erf.rad_t_sfc = " + std::to_string(rad_t_sfc) + " must be a positive temperature [K].");
    }
    pp.query("radiation.surface_albedo_sw", surface_albedo_sw);
    if (!std::isfinite(surface_albedo_sw) || surface_albedo_sw < 0.0 || surface_albedo_sw > 1.0) {
      amrex::Abort("erf.radiation.surface_albedo_sw = " + std::to_string(surface_albedo_sw) +
                   " must lie in [0, 1].");
    }
    pp.query("radiation.surface_emissivity_lw", surface_emissivity_lw);
    if (!std::isfinite(surface_emissivity_lw) || surface_emissivity_lw < 0.0 || surface_emissivity_lw > 1.0) {
      amrex::Abort("erf.radiation.surface_emissivity_lw = " + std::to_string(surface_emissivity_lw) +
                   " must lie in [0, 1].");
    }
    // RRTMGP's shortwave reaching the ground is not split into the direct beam and the
    // diffuse light here, so the ground takes one albedo for both.
    if (pp.contains("radiation.surface_albedo_sw_diffuse")) {
      amrex::Abort("erf.radiation.surface_albedo_sw_diffuse cannot be used with erf.radiation_model "
                   "= RRTMGP: the ground takes erf.radiation.surface_albedo_sw for the direct and "
                   "the diffuse shortwave.");
    }
  }

  /**
   * @brief Checks of the force-restore hydrology inputs (ERF_ForceRestoreHydrology.H): each
   * stops the run naming the input, never clamps. Called at the end of init_params, after
   * the soil type has set the field capacity.
   */
  void check_seb_hydrology (amrex::ParmParse& pp)
  {
      const bool rain = seb_precipitation_source != SEBPrecipitationSource::None;
      const bool hydrology = rain || seb_deep_prognostic_enable;
      if ((hydrology || seb_drainage_enable) && !seb_prognostic_enable) {
          amrex::Abort("erf.radiation.seb_precipitation_source, seb_deep_prognostic_enable and "
                       "seb_drainage_enable need erf.radiation.seb_prognostic_enable = true: "
                       "they act on the force-restore state");
      }
      if (seb_drainage_enable && !seb_deep_prognostic_enable) {
          amrex::Abort("erf.radiation.seb_drainage_enable needs "
                       "erf.radiation.seb_deep_prognostic_enable = true: the drainage leaves "
                       "the bottom of the deep soil column (Mahfouf and Noilhan 1996, Eq. 4)");
      }
      if (pp.contains("radiation.seb_deep_layer_depth_m") && !seb_deep_prognostic_enable &&
          !seb_init_soil_moisture_from_file) {
          amrex::Abort("erf.radiation.seb_deep_layer_depth_m is used only with "
                       "erf.radiation.seb_deep_prognostic_enable = true or "
                       "erf.radiation.seb_init_soil_moisture_from_file = true");
      }
      // The depth is the reservoir's and the averaging depth of the file's soil moisture
      if ((seb_deep_prognostic_enable || seb_init_soil_moisture_from_file) &&
          !(std::isfinite(seb_deep_layer_depth_m) &&
            seb_deep_layer_depth_m > seb_moisture_layer_depth_m)) {
          amrex::Abort("erf.radiation.seb_deep_layer_depth_m must be deeper than "
                       "seb_moisture_layer_depth_m (" + std::to_string(seb_moisture_layer_depth_m) +
                       " m): the column contains the surface layer; got " +
                       std::to_string(seb_deep_layer_depth_m));
      }
      if (pp.contains("radiation.seb_drainage_c3_m") && !seb_drainage_enable) {
          amrex::Abort("erf.radiation.seb_drainage_c3_m is used only with "
                       "erf.radiation.seb_drainage_enable = true");
      }
      if (pp.contains("radiation.seb_soil_porosity") && !hydrology) {
          amrex::Abort("erf.radiation.seb_soil_porosity is used only with "
                       "erf.radiation.seb_precipitation_source = microphysics or "
                       "erf.radiation.seb_deep_prognostic_enable = true");
      }
      if (!hydrology) { return; }

      if (seb_drainage_enable && seb_soil_type == 0 &&
          !pp.contains("radiation.seb_soil_moisture_fc")) {
          amrex::Abort("erf.radiation.seb_drainage_enable needs a field capacity: give "
                       "erf.radiation.seb_soil_moisture_fc or erf.radiation.seb_soil_type");
      }
      if (seb_drainage_enable &&
          !(std::isfinite(seb_drainage_c3_m) && seb_drainage_c3_m > 0.0)) {
          amrex::Abort("erf.radiation.seb_drainage_c3_m must be given and > 0 with "
                       "seb_drainage_enable (Mahfouf and Noilhan 1996, Table 1: 0.098 m for "
                       "silty clay loam to 1.705 m for sand); got " +
                       std::to_string(seb_drainage_c3_m));
      }

      // The porosity: from the soil type, or given, never both.
      if (seb_soil_type != 0) {
          if (pp.contains("radiation.seb_soil_porosity")) {
              amrex::Abort("erf.radiation.seb_soil_type sets the porosity (Noah-MP's MAXSMC); "
                           "do not also give erf.radiation.seb_soil_porosity");
          }
          seb_soil_porosity = noahmp_soil_params(seb_soil_type)->smc_max;
      } else if (!pp.contains("radiation.seb_soil_porosity")) {
          amrex::Abort("erf.radiation.seb_precipitation_source = microphysics and "
                       "seb_deep_prognostic_enable need a porosity: give "
                       "erf.radiation.seb_soil_porosity or erf.radiation.seb_soil_type");
      }
      if (!(std::isfinite(seb_soil_porosity) && seb_soil_porosity > 0.0 &&
            seb_soil_porosity <= 1.0)) {
          amrex::Abort("erf.radiation.seb_soil_porosity must be in (0, 1]; got " +
                       std::to_string(seb_soil_porosity));
      }
      if (seb_drainage_enable && !(seb_soil_moisture_fc < seb_soil_porosity)) {
          amrex::Abort("erf.radiation.seb_soil_moisture_fc (" + std::to_string(seb_soil_moisture_fc) +
                       ") must be below erf.radiation.seb_soil_porosity (" +
                       std::to_string(seb_soil_porosity) + ")");
      }
      if (seb_q_sfc_default > seb_soil_porosity ||
          (seb_deep_prognostic_enable && seb_q_deep_default > seb_soil_porosity)) {
          amrex::Abort("erf.radiation.seb_q_sfc_default (" + std::to_string(seb_q_sfc_default) +
                       ") and, with seb_deep_prognostic_enable, seb_q_deep_default (" +
                       std::to_string(seb_q_deep_default) + ") must not exceed "
                       "erf.radiation.seb_soil_porosity (" + std::to_string(seb_soil_porosity) +
                       "): water above it runs off");
      }
      // The balance clamps q_s to seb_prognostic_q_max after its own update. Below the
      // porosity, that clamp would remove rain the runoff never records.
      if (seb_precipitation_source == SEBPrecipitationSource::Microphysics &&
          seb_prognostic_q_max < seb_soil_porosity) {
          amrex::Abort("erf.radiation.seb_prognostic_q_max (" + std::to_string(seb_prognostic_q_max) +
                       ") must be at or above erf.radiation.seb_soil_porosity (" +
                       std::to_string(seb_soil_porosity) + ") with seb_precipitation_source = "
                       "microphysics: a lower cap would remove rain without counting it as runoff");
      }
      // With C1 from the soil and a soil map, the surface layer of each column holds up to
      // the porosity of its own category (SEBMoistureC1::w_sat), not seb_soil_porosity: the
      // cap must not lie below the largest porosity a column with C1 can have.
      if (seb_precipitation_source == SEBPrecipitationSource::Microphysics &&
          seb_moisture_c1_from_soil && seb_soil_type_from_file) {
          amrex::Real w_sat_max = seb_soil_porosity;
          for (int cat = 1; cat <= 19; ++cat) {
              const NoahMPSoilParams* soil = noahmp_soil_params(cat);
              if (soil != nullptr && seb_np89_c1_sat(cat) > 0.0) {
                  w_sat_max = amrex::max(w_sat_max, soil->smc_max);
              }
          }
          if (seb_prognostic_q_max < w_sat_max) {
              amrex::Abort("erf.radiation.seb_prognostic_q_max (" +
                           std::to_string(seb_prognostic_q_max) + ") must be at or above " +
                           std::to_string(w_sat_max) + ", the largest porosity of a soil "
                           "category with C1, with seb_moisture_c1_from_soil, "
                           "seb_soil_type_from_file and seb_precipitation_source = "
                           "microphysics: a lower cap would remove rain without counting it "
                           "as runoff");
          }
      }
  }

  /**
   * @brief Checks of the force-restore snow inputs (ERF_ForceRestoreSnow.H): each stops the
   * run naming the input, never clamps. Called after check_seb_hydrology.
   */
  void check_seb_snow (amrex::ParmParse& pp)
  {
      if (!seb_snow_enable) {
          for (const char* name : {"seb_snow_initial_swe_kg_m2", "seb_snow_albedo",
                                   "seb_snow_critical_swe_kg_m2", "seb_snow_roughness",
                                   "seb_snow_roughness_length_m", "seb_snow_ageing_enable",
                                   "seb_snow_density_min_kg_m3", "seb_snow_density_max_kg_m3",
                                   "seb_snow_initial_density_kg_m3", "seb_snow_albedo_min",
                                   "seb_snow_albedo_max", "seb_snow_refresh_swe_kg_m2",
                                   "seb_snow_thermal_swe_kg_m2", "seb_snow_canopy_masking"}) {
              if (pp.contains((std::string("radiation.") + name).c_str())) {
                  amrex::Abort(std::string("erf.radiation.") + name + " is used only with "
                               "erf.radiation.seb_snow_enable = true");
              }
          }
          return;
      }
      // With seb_vegetation_type the routine is still DRM95 Sec. 2.1: the snow covers the
      // canopy as it covers the ground (their Eq. 8), and nothing more is checked here.
      if (!seb_snow_roughness && pp.contains("radiation.seb_snow_roughness_length_m")) {
          amrex::Abort("erf.radiation.seb_snow_roughness_length_m is used only with "
                       "erf.radiation.seb_snow_roughness = true");
      }
      if (!(std::isfinite(seb_snow_roughness_length_m) && seb_snow_roughness_length_m > 0.0)) {
          amrex::Abort("erf.radiation.seb_snow_roughness_length_m must be finite and > 0; got " +
                       std::to_string(seb_snow_roughness_length_m));
      }
      if (!seb_prognostic_enable) {
          amrex::Abort("erf.radiation.seb_snow_enable needs "
                       "erf.radiation.seb_prognostic_enable = true: the snow acts on the "
                       "force-restore surface temperature");
      }
      if (seb_precipitation_source != SEBPrecipitationSource::Microphysics) {
          amrex::Abort("erf.radiation.seb_snow_enable needs "
                       "erf.radiation.seb_precipitation_source = microphysics: the snowfall "
                       "comes from the microphysics and the melt water goes to the soil as rain");
      }
      if (!seb_use_radiation_fluxes) {
          amrex::Abort("erf.radiation.seb_snow_enable needs "
                       "erf.radiation.seb_use_radiation_fluxes = true: the snow acts on the "
                       "balance through the surface albedo of the radiation");
      }
      // The diffuse albedo follows the direct one only when it is not given; a given value
      // would not see the snow.
      if (surface_albedo_sw_diffuse >= 0.0) {
          amrex::Abort("erf.radiation.surface_albedo_sw_diffuse cannot be given with "
                       "erf.radiation.seb_snow_enable = true: the snow sets one broadband "
                       "albedo for the direct and the diffuse beam");
      }
      // The melt returns a snow-covered surface to 273.16 K; the balance's own lower bound
      // must allow that temperature.
      if (seb_prognostic_t_min_k > amrex::Real(273.16)) {
          amrex::Abort("erf.radiation.seb_prognostic_t_min_k (" +
                       std::to_string(seb_prognostic_t_min_k) + ") must be at or below 273.16 "
                       "with erf.radiation.seb_snow_enable = true: the melting snow holds the "
                       "surface at 273.16 K");
      }
      if (!(std::isfinite(seb_snow_initial_swe_kg_m2) && seb_snow_initial_swe_kg_m2 >= 0.0)) {
          amrex::Abort("erf.radiation.seb_snow_initial_swe_kg_m2 must be finite and >= 0; got " +
                       std::to_string(seb_snow_initial_swe_kg_m2));
      }
      if (!(seb_snow_albedo >= 0.0 && seb_snow_albedo <= 1.0)) {
          amrex::Abort("erf.radiation.seb_snow_albedo must be in [0, 1]; got " +
                       std::to_string(seb_snow_albedo));
      }
      if (!(std::isfinite(seb_snow_critical_swe_kg_m2) && seb_snow_critical_swe_kg_m2 > 0.0)) {
          amrex::Abort("erf.radiation.seb_snow_critical_swe_kg_m2 must be finite and > 0; got " +
                       std::to_string(seb_snow_critical_swe_kg_m2));
      }
      check_seb_snow_ageing(pp);
  }

  /**
   * @brief Checks of the inputs of erf.radiation.seb_snow_ageing_enable (Douville et al.
   * 1995, Sec. 2.2): each stops the run naming the input, never clamps. Called by
   * check_seb_snow with seb_snow_enable on.
   */
  void check_seb_snow_ageing (amrex::ParmParse& pp)
  {
      if (!seb_snow_ageing_enable) {
          for (const char* name : {"seb_snow_density_min_kg_m3", "seb_snow_density_max_kg_m3",
                                   "seb_snow_initial_density_kg_m3", "seb_snow_albedo_min",
                                   "seb_snow_albedo_max", "seb_snow_refresh_swe_kg_m2",
                                   "seb_snow_thermal_swe_kg_m2", "seb_snow_canopy_masking"}) {
              if (pp.contains((std::string("radiation.") + name).c_str())) {
                  amrex::Abort(std::string("erf.radiation.") + name + " is used only with "
                               "erf.radiation.seb_snow_ageing_enable = true");
              }
          }
          return;
      }
      if (!(std::isfinite(seb_snow_density_min_kg_m3) && seb_snow_density_min_kg_m3 > 0.0)) {
          amrex::Abort("erf.radiation.seb_snow_density_min_kg_m3 must be finite and > 0; got " +
                       std::to_string(seb_snow_density_min_kg_m3));
      }
      // At most the density of ice (Boone et al. 2000, Table 1).
      if (!(seb_snow_density_max_kg_m3 > seb_snow_density_min_kg_m3 &&
            seb_snow_density_max_kg_m3 <= 900.0)) {
          amrex::Abort("erf.radiation.seb_snow_density_max_kg_m3 must be above "
                       "erf.radiation.seb_snow_density_min_kg_m3 (" +
                       std::to_string(seb_snow_density_min_kg_m3) + ") and at most 900; got " +
                       std::to_string(seb_snow_density_max_kg_m3));
      }
      if (!(seb_snow_initial_density_kg_m3 >= seb_snow_density_min_kg_m3 &&
            seb_snow_initial_density_kg_m3 <= seb_snow_density_max_kg_m3)) {
          amrex::Abort("erf.radiation.seb_snow_initial_density_kg_m3 must be in "
                       "[seb_snow_density_min_kg_m3, seb_snow_density_max_kg_m3] = [" +
                       std::to_string(seb_snow_density_min_kg_m3) + ", " +
                       std::to_string(seb_snow_density_max_kg_m3) + "]; got " +
                       std::to_string(seb_snow_initial_density_kg_m3));
      }
      // The initial density is that of the snow of the start, or of the snow of a restart
      // from a checkpoint written without the density.
      std::string restart_erf, restart_amr;
      pp.query("restart", restart_erf);
      amrex::ParmParse("amr").query("restart", restart_amr);
      const bool on_restart = !restart_erf.empty() || !restart_amr.empty();
      if (pp.contains("radiation.seb_snow_initial_density_kg_m3") &&
          !(seb_snow_initial_swe_kg_m2 > 0.0) && !on_restart) {
          amrex::Abort("erf.radiation.seb_snow_initial_density_kg_m3 is used only with "
                       "erf.radiation.seb_snow_initial_swe_kg_m2 > 0 or on a restart: a run that starts without "
                       "snow has no snow to give a density to");
      }
      if (!(seb_snow_albedo_min >= 0.0 && seb_snow_albedo_min < 1.0)) {
          amrex::Abort("erf.radiation.seb_snow_albedo_min must be in [0, 1); got " +
                       std::to_string(seb_snow_albedo_min));
      }
      if (!(seb_snow_albedo_max > seb_snow_albedo_min && seb_snow_albedo_max <= 1.0)) {
          amrex::Abort("erf.radiation.seb_snow_albedo_max must be in "
                       "(seb_snow_albedo_min, 1] with erf.radiation.seb_snow_albedo_min = " +
                       std::to_string(seb_snow_albedo_min) + "; got " +
                       std::to_string(seb_snow_albedo_max));
      }
      if (!(seb_snow_albedo >= seb_snow_albedo_min && seb_snow_albedo <= seb_snow_albedo_max)) {
          amrex::Abort("erf.radiation.seb_snow_albedo, the snow albedo at the start with "
                       "erf.radiation.seb_snow_ageing_enable = true, must be in "
                       "[seb_snow_albedo_min, seb_snow_albedo_max] = [" +
                       std::to_string(seb_snow_albedo_min) + ", " +
                       std::to_string(seb_snow_albedo_max) + "]; got " +
                       std::to_string(seb_snow_albedo));
      }
      if (!(std::isfinite(seb_snow_refresh_swe_kg_m2) &&
            seb_snow_refresh_swe_kg_m2 > 0.0)) {
          amrex::Abort("erf.radiation.seb_snow_refresh_swe_kg_m2 must be finite and > 0; got " +
                       std::to_string(seb_snow_refresh_swe_kg_m2));
      }
      if (!(std::isfinite(seb_snow_thermal_swe_kg_m2) && seb_snow_thermal_swe_kg_m2 > 0.0)) {
          amrex::Abort("erf.radiation.seb_snow_thermal_swe_kg_m2 must be finite and > 0; got " +
                       std::to_string(seb_snow_thermal_swe_kg_m2));
      }
      // Eq. 23 takes the snow under the canopy to the deep temperature T_p, a daily mean in
      // DRM95. Without the deep reservoir T_deep is seb_t_deep_default (300 K by default)
      // every step, and the masked snow would melt faster under a canopy, not slower.
      if (seb_snow_canopy_masking && !seb_deep_prognostic_enable) {
          amrex::Abort("erf.radiation.seb_snow_canopy_masking = true needs "
                       "erf.radiation.seb_deep_prognostic_enable = true: the snow under the "
                       "canopy melts at the deep temperature (Douville et al. 1995, Eq. 23), "
                       "which is held at seb_t_deep_default without the deep reservoir");
      }
      // Without a vegetation type there is no canopy to mask the snow: the input would be
      // read and change nothing.
      if (seb_snow_canopy_masking && seb_vegetation_type == 0) {
          amrex::Abort("erf.radiation.seb_snow_canopy_masking = true needs "
                       "erf.radiation.seb_vegetation_type: without it the surface has no "
                       "canopy to mask the snow");
      }
  }

  /**
   * @brief Checks of the force-restore soil ice inputs (ERF_ForceRestoreSoilIce.H): each
   * stops the run naming the input, never clamps. Called after check_seb_hydrology, which
   * has set the porosity.
   */
  void check_seb_soil_freezing (amrex::ParmParse& pp)
  {
      if (!seb_soil_freezing_enable) {
          for (const char* name : {"seb_soil_ice_sfc_default", "seb_soil_ice_deep_default"}) {
              if (pp.contains((std::string("radiation.") + name).c_str())) {
                  amrex::Abort(std::string("erf.radiation.") + name + " is used only with "
                               "erf.radiation.seb_soil_freezing_enable = true");
              }
          }
          return;
      }
      // B00's w_min and T_f (ERF_ForceRestoreSoilIce.H).
      const amrex::Real w_min = amrex::Real(0.01);
      const amrex::Real t_f = amrex::Real(273.16);
      if (!seb_deep_prognostic_enable) {
          amrex::Abort("erf.radiation.seb_soil_freezing_enable needs "
                       "erf.radiation.seb_deep_prognostic_enable = true: the deep ice takes "
                       "its water from the deep reservoir and its latent heat changes the "
                       "deep temperature (Boone et al. 2000, Eqs. 2, 5 and 7)");
      }
      // check_seb_hydrology has required and checked the porosity (deep reservoir).
      if (!(seb_soil_porosity > w_min)) {
          amrex::Abort("erf.radiation.seb_soil_porosity (" + std::to_string(seb_soil_porosity) +
                       ") must be above 0.01 with erf.radiation.seb_soil_freezing_enable = "
                       "true: 0.01 is the liquid water that never freezes");
      }
      // The latent heat moves T_s and T_deep toward 273.16 K; the balance's bounds must
      // allow that temperature.
      if (seb_prognostic_t_min_k > t_f) {
          amrex::Abort("erf.radiation.seb_prognostic_t_min_k (" +
                       std::to_string(seb_prognostic_t_min_k) + ") must be at or below 273.16 "
                       "with erf.radiation.seb_soil_freezing_enable = true: melting soil ice "
                       "cools the surface toward 273.16 K");
      }
      if (seb_prognostic_t_max_k < t_f) {
          amrex::Abort("erf.radiation.seb_prognostic_t_max_k (" +
                       std::to_string(seb_prognostic_t_max_k) + ") must be at or above 273.16 "
                       "with erf.radiation.seb_soil_freezing_enable = true: freezing soil "
                       "water warms the surface toward 273.16 K");
      }
      // The balance and the hydrology bound q_s by these two. A lower bound above w_min
      // would put back the water a freezing layer gave to the ice, and an upper bound
      // below the porosity would cut melt water; neither is counted anywhere.
      if (seb_prognostic_q_min > w_min) {
          amrex::Abort("erf.radiation.seb_prognostic_q_min (" +
                       std::to_string(seb_prognostic_q_min) + ") must be at or below 0.01 "
                       "with erf.radiation.seb_soil_freezing_enable = true: freezing takes "
                       "the liquid water down to 0.01");
      }
      if (seb_prognostic_q_max < seb_soil_porosity) {
          amrex::Abort("erf.radiation.seb_prognostic_q_max (" +
                       std::to_string(seb_prognostic_q_max) + ") must be at or above "
                       "erf.radiation.seb_soil_porosity (" + std::to_string(seb_soil_porosity) +
                       ") with erf.radiation.seb_soil_freezing_enable = true: melt water "
                       "fills the pores");
      }
      const amrex::Real ice_max = seb_soil_porosity - w_min;
      if (!(std::isfinite(seb_soil_ice_sfc_default) && seb_soil_ice_sfc_default >= 0.0 &&
            seb_soil_ice_sfc_default <= ice_max)) {
          amrex::Abort("erf.radiation.seb_soil_ice_sfc_default must be in [0, " +
                       std::to_string(ice_max) + "] (the porosity less 0.01); got " +
                       std::to_string(seb_soil_ice_sfc_default));
      }
      if (!(std::isfinite(seb_soil_ice_deep_default) && seb_soil_ice_deep_default >= 0.0 &&
            seb_soil_ice_deep_default <= ice_max)) {
          amrex::Abort("erf.radiation.seb_soil_ice_deep_default must be in [0, " +
                       std::to_string(ice_max) + "] (the porosity less 0.01); got " +
                       std::to_string(seb_soil_ice_deep_default));
      }
      // With the soil water from a file the two defaults below are not the land columns'
      // water; the hydrology's bounds then act on each column in its first step.
      if (seb_init_soil_moisture_from_file) { return; }
      if (seb_q_sfc_default + seb_soil_ice_sfc_default > seb_soil_porosity) {
          amrex::Abort("erf.radiation.seb_soil_ice_sfc_default (" +
                       std::to_string(seb_soil_ice_sfc_default) + ") plus seb_q_sfc_default (" +
                       std::to_string(seb_q_sfc_default) + ") must not exceed "
                       "erf.radiation.seb_soil_porosity (" + std::to_string(seb_soil_porosity) +
                       "): ice and liquid water share the pores");
      }
      if (seb_q_deep_default + seb_soil_ice_deep_default > seb_soil_porosity) {
          amrex::Abort("erf.radiation.seb_soil_ice_deep_default (" +
                       std::to_string(seb_soil_ice_deep_default) + ") plus seb_q_deep_default (" +
                       std::to_string(seb_q_deep_default) + ") must not exceed "
                       "erf.radiation.seb_soil_porosity (" + std::to_string(seb_soil_porosity) +
                       "): ice and liquid water share the pores");
      }
  }

  /**
   * @brief Check if two-stream radiation is active.
   *
   * @return true when erf.radiation_model = TwoStream.
   */
  [[nodiscard]] bool uses_two_stream_radiation () const noexcept
  {
    return enabled;
  }
};

#endif // ERF_RAD_STRUCT_H_
