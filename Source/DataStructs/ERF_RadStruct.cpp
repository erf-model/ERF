#include <cmath>
#include <string>

#include <ERF_RadStruct.H>
#include <ERF_NoahMPSoilTable.H>
#include <ERF_NoahMPVegetationTable.H>
#include <ERF_SEBSurfaceAlbedo.H>
#include <ERF_SimplifiedSEB.H>

void
RadChoice::read_seb_params (amrex::ParmParse& pp)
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
    pp.query("radiation.seb_albedo_saturated", seb_albedo_saturated);
    pp.query("radiation.seb_albedo_sun_angle", seb_albedo_sun_angle);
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
    try {
        pp.query_enum_sloppy("radiation.seb_stomatal_resistance", seb_stomatal_resistance, "_");
    } catch (...) {
        std::string value;
        pp.query("radiation.seb_stomatal_resistance", value);
        amrex::Abort("erf.radiation.seb_stomatal_resistance must be jarvis or ball_berry, not '" +
                     value + "'");
    }
    if (seb_vegetation_type == 0 && pp.contains("radiation.seb_stomatal_resistance")) {
        amrex::Abort("erf.radiation.seb_stomatal_resistance is used only with "
                     "erf.radiation.seb_vegetation_type");
    }
    pp.query("radiation.seb_vegetation_fraction", seb_vegetation_fraction);
    pp.query("radiation.seb_leaf_area_index", seb_leaf_area_index);
    pp.query("radiation.seb_leaf_area_index_follows_date", seb_leaf_area_index_follows_date);
    pp.query("radiation.seb_soil_under_canopy", seb_soil_under_canopy);
    pp.query("radiation.seb_stem_area_index", seb_stem_area_index);
    if (seb_soil_under_canopy && seb_vegetation_type == 0) {
        amrex::Abort("erf.radiation.seb_soil_under_canopy = true needs "
                     "erf.radiation.seb_vegetation_type: without a canopy the soil is bare");
    }
    if (pp.contains("radiation.seb_stem_area_index") && !seb_soil_under_canopy) {
        amrex::Abort("erf.radiation.seb_stem_area_index is used only with "
                     "erf.radiation.seb_soil_under_canopy = true");
    }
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
        if (seb_soil_under_canopy && pp.contains("radiation.seb_stem_area_index")) {
            if (seb_leaf_area_index_follows_date) {
                amrex::Abort("erf.radiation.seb_leaf_area_index_follows_date = true takes the "
                             "stem area index from Noah-MP's table at each step too: do not give "
                             "erf.radiation.seb_stem_area_index as well");
            }
            if (!(std::isfinite(seb_stem_area_index) && seb_stem_area_index >= 0.0)) {
                amrex::Abort("erf.radiation.seb_stem_area_index must be >= 0; got " +
                             std::to_string(seb_stem_area_index));
            }
        } else if (seb_soil_under_canopy) {
            // From the table, as the leaf area index above.
            std::string start;
            amrex::ParmParse pp_top;
            amrex::Real day = 0.0, days_in_year = 0.0;
            if (!pp_top.query("start_datetime", start) ||
                !noahmp_day_of_year(start, day, days_in_year)) {
                amrex::Abort("erf.radiation.seb_soil_under_canopy = true: give "
                             "erf.radiation.seb_stem_area_index, or a valid start_datetime "
                             "(YYYY-MM-DD HH:MM:SS) so that it can be taken from the table");
            }
            seb_stem_area_index = noahmp_stem_area_index(*veg, day, days_in_year,
                                                         rad_cons_lat < 0.0);
            if (amrex::ParallelDescriptor::IOProcessor()) {
                amrex::Print() << "NOTE: erf.radiation.seb_stem_area_index = "
                               << seb_stem_area_index << ", Noah-MP's table value for land-use "
                                  "category " << seb_vegetation_type << " at " << start
                               << (seb_leaf_area_index_follows_date
                                   ? "; it follows the model date with the leaf area index.\n"
                                   : ", fixed for the run.\n");
            }
        }
        if (seb_soil_under_canopy &&
            seb_stomatal_resistance == SEBStomatalResistance::Jarvis &&
            amrex::ParallelDescriptor::IOProcessor()) {
            amrex::Print() << "NOTE: erf.radiation.seb_soil_under_canopy = true with "
                              "erf.radiation.seb_stomatal_resistance = jarvis: the input is "
                              "meant for ball_berry. Over the grass of the case "
                              "TwoStream_NoahMP_vs_ForceRestore it brings the latent heat "
                              "closer to Noah-MP's with ball_berry and further from it with "
                              "jarvis.\n";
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
    pp.query("radiation.seb_snow_direct_sublimation", seb_snow_direct_sublimation);
    // The water on the leaves (ERF_ForceRestoreCanopyWater.H), after the inputs it
    // depends on.
    pp.query("radiation.seb_canopy_interception", seb_canopy_interception);
    pp.query("radiation.seb_canopy_water_capacity_kg_m2", seb_canopy_water_capacity_kg_m2);
    pp.query("radiation.seb_canopy_water_initial_kg_m2", seb_canopy_water_initial_kg_m2);
    for (const char* key : {"seb_canopy_water_capacity_kg_m2", "seb_canopy_water_initial_kg_m2"}) {
        if (pp.contains((std::string("radiation.") + key).c_str()) && !seb_canopy_interception) {
            amrex::Abort(std::string("erf.radiation.") + key + " is used only with "
                         "erf.radiation.seb_canopy_interception = true");
        }
    }
    if (seb_canopy_interception) {
        if (seb_vegetation_type == 0) {
            amrex::Abort("erf.radiation.seb_canopy_interception = true needs "
                         "erf.radiation.seb_vegetation_type: without a canopy no leaves hold water");
        }
        if (seb_precipitation_source == SEBPrecipitationSource::None) {
            amrex::Abort("erf.radiation.seb_canopy_interception = true needs "
                         "erf.radiation.seb_precipitation_source = microphysics: the water "
                         "that drips from the leaves needs a soil that takes water");
        }
        if (seb_snow_enable) {
            amrex::Abort("erf.radiation.seb_canopy_interception = true cannot be used with "
                         "erf.radiation.seb_snow_enable = true: the reservoir holds liquid "
                         "water only, and the snow layer's sublimation does not know of it");
        }
        if (seb_soil_under_canopy) {
            amrex::Abort("erf.radiation.seb_canopy_interception = true cannot be used with "
                         "erf.radiation.seb_soil_under_canopy = true: the canopy air has no "
                         "leaf boundary-layer resistance for the wet leaves");
        }
        if (!(std::isfinite(seb_canopy_water_capacity_kg_m2) &&
              seb_canopy_water_capacity_kg_m2 > 0.0 && seb_canopy_water_capacity_kg_m2 <= 2.0)) {
            amrex::Abort("erf.radiation.seb_canopy_water_capacity_kg_m2 must be in (0, 2]; got " +
                         std::to_string(seb_canopy_water_capacity_kg_m2));
        }
        if (!(std::isfinite(seb_canopy_water_initial_kg_m2) &&
              seb_canopy_water_initial_kg_m2 >= 0.0)) {
            amrex::Abort("erf.radiation.seb_canopy_water_initial_kg_m2 must be >= 0; got " +
                         std::to_string(seb_canopy_water_initial_kg_m2));
        }
    }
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
            amrex::Print() << "NOTE: " << key << ": the soil's evaporation and the rain "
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
    check_seb_albedo(pp);
    check_seb_snow(pp);
    check_seb_soil_freezing(pp);
}

void
RadChoice::check_seb_hydrology (amrex::ParmParse& pp)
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
    // With C1 from the soil and a soil map, ERF::init_seb_type_maps checks the cap
    // against the porosity of each soil category that holds land columns.
}

void
RadChoice::check_seb_albedo (amrex::ParmParse& pp)
{
    const bool wetness = pp.contains("radiation.seb_albedo_saturated");
    if (!wetness && !seb_albedo_sun_angle) { return; }
    const std::string key = std::string("erf.radiation.") +
                            (wetness ? "seb_albedo_saturated" : "seb_albedo_sun_angle = true");
    if (!seb_prognostic_enable) {
        amrex::Abort(key + " needs erf.radiation.seb_prognostic_enable = true: it acts on the "
                     "albedo of the prognostic force-restore ground");
    }
    if (!seb_use_radiation_fluxes) {
        amrex::Abort(key + " needs erf.radiation.seb_use_radiation_fluxes = true: it acts on "
                     "the balance through the shortwave the ground absorbs from the radiation");
    }
    if (!rrtmgp_drives_seb && !sw_enabled) {
        amrex::Abort(key + " needs the two-stream shortwave (erf.radiation.sw_enabled = true): "
                     "without it the ground absorbs no shortwave");
    }
    if (surface_albedo_sw_diffuse >= 0.0) {
        amrex::Abort("erf.radiation.surface_albedo_sw_diffuse cannot be given with " + key +
                     ": the diffuse albedo is erf.radiation.surface_albedo_sw, with the soil "
                     "water when erf.radiation.seb_albedo_saturated is given");
    }
    if (wetness) {
        if (!(std::isfinite(seb_albedo_saturated) && seb_albedo_saturated >= 0.0 &&
              seb_albedo_saturated < surface_albedo_sw)) {
            amrex::Abort("erf.radiation.seb_albedo_saturated must be in [0, surface_albedo_sw), "
                         "below the albedo of the dry soil erf.radiation.surface_albedo_sw = " +
                         std::to_string(surface_albedo_sw) + "; got " +
                         std::to_string(seb_albedo_saturated));
        }
        if (seb_albedo_from_file) {
            amrex::Abort("erf.radiation.seb_albedo_saturated cannot be used with "
                         "erf.radiation.seb_albedo_from_file = true: the file's albedo is a "
                         "climatology that already holds the soil's usual water, not that of a "
                         "dry soil");
        }
        // Without a soil water the option holds the dry end of the formula for the whole run.
        if (!seb_init_soil_moisture_from_file &&
            seb_q_sfc_default <= 0.0 && seb_q_deep_default <= 0.0 &&
            amrex::ParallelDescriptor::IOProcessor()) {
            amrex::Print() << "NOTE: erf.radiation.seb_albedo_saturated: the soil starts without "
                              "water (seb_q_sfc_default = " << seb_q_sfc_default
                           << ", seb_q_deep_default = " << seb_q_deep_default
                           << "), so its albedo stays that of the dry soil until rain wets it."
                              " Set both to the soil's water content if that is not meant.\n";
        }
        // The formula's largest excess over the saturated value is 0.11 (completely dry soil).
        if (surface_albedo_sw - seb_albedo_saturated > amrex::Real(0.11) + amrex::Real(1.e-6) &&
            amrex::ParallelDescriptor::IOProcessor()) {
            amrex::Print() << "NOTE: erf.radiation.seb_albedo_saturated = " << seb_albedo_saturated
                           << ": Noah-MP's soil albedo rises at most 0.11 above it, so the bare "
                              "soil reaches " << seb_albedo_saturated + amrex::Real(0.11)
                           << " when completely dry, not erf.radiation.surface_albedo_sw = "
                           << surface_albedo_sw << "\n";
        }
    }
    if (seb_albedo_sun_angle) {
        if (rrtmgp_drives_seb) {
            amrex::Abort("erf.radiation.seb_albedo_sun_angle = true needs erf.radiation_model = "
                         "TwoStream: with RRTMGP the ground takes one albedo for the direct and "
                         "the diffuse shortwave");
        }
        // Here the direct albedo stays below 1 for every sun. The columns of a file's map are
        // not checked: seb_direct_albedo caps theirs at 1.
        if (surface_albedo_sw * seb_sun_angle_ratio_max > amrex::Real(1.0)) {
            amrex::Abort("erf.radiation.surface_albedo_sw = " + std::to_string(surface_albedo_sw) +
                         " must be at most 1/2.14 = 0.467 with erf.radiation.seb_albedo_sun_angle "
                         "= true: the direct albedo at a low sun, up to 2.14 times it, would "
                         "exceed 1");
        }
    }
}
