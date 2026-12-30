# ------------------  INPUTS TO MAIN PROGRAM  -------------------
# Regression motivation:
# erf.radiation.seb_snow_direct_sublimation lets the snow-covered part of a
# column of the two-stream force-restore surface sublimate at the potential
# rate, through the aerodynamic resistance alone
# (Source/LandSurfaceModel/ForceRestore/ERF_ForceRestoreSnow.H,
# Source/BoundaryConditions/ERF_SkinMoistureFlux.H). Without the input the
# snow gives the part p_ng of the column's evaporation, so the canopy
# resistance and the soil-water factor act on it.
#
# The deck is a snowpack on a closed canopy (grassland, vegetation fraction 1)
# over a sandy loam at its wilting point: the canopy does not transpire and
# there is no bare soil, so the column's own evaporation is zero and every
# vapor flux of the run is the snow's. The air is dry (0.5 g/kg) and the skin
# starts at 270 K, below the melting point, so the snow sublimates and does not
# melt.
#
# Tests/RunTwoStreamSEBSnowSublimation.cmake runs this deck in several legs and
# check_two_stream_seb_snow_sublimation.py (this folder) checks them; README.md
# lists the legs and the checks.

erf.prob_name = "ABL"

max_step = 10
stop_time = 1.0e6
amrex.fpe_trap_invalid = 0

geometry.prob_extent = 400 400 800
amr.n_cell           = 4 4 16
geometry.is_periodic = 1 1 0

zlo.type = "surface_layer"
erf.most.z0        = 0.1
erf.most.zref      = 25.0
erf.most.pot_surf_temp = 270.0   # replaced by the skin (seb_surface_layer_uses_skin)
erf.most.surf_moist = 0.0005     # replaced by the surface moisture of the balance
zhi.type = "SlipWall"
zhi.theta_grad = 0.003

erf.fixed_dt = 1.0
erf.fixed_dt_cfl_limit = false
erf.v = 0
amr.v = 0
amr.max_level = 0

erf.check_int = -1
erf.plot_file_1 = plt
erf.plot_int_1 = -1
erf.plot2d_file_1 = plt2d
erf.plot2d_int_1 = 1
erf.plot2d_vars_1 = seb_t_sfc seb_q_sfc seb_q_deep seb_lh seb_snow_swe seb_snowfall_total seb_snow_sublimation_total seb_snow_melt_total seb_rain_total seb_runoff_total seb_veg_fraction u_star

erf.use_gravity = true
erf.molec_diff_type = "None"
erf.les_type = "None"
erf.pbl_type = "MRF"
erf.theta_ref = 300.0
erf.moisture_model = "Kessler"

erf.init_type = "input_sounding"
erf.sounding_type = Ideal
erf.input_sounding_file = "input_sounding"
erf.use_coriolis = false
erf.abl_driver_type = "None"

# RADIATION - TwoStream, SW + LW, clear sky, fixed sun
erf.radiation_model = "TwoStream"
erf.radiation.sw_enabled = true
erf.radiation.lw_enabled = true
erf.radiation.tau_per_layer = 0.00625
erf.radiation.tau_lw_per_layer = 1.0
erf.fixed_solar_zenith_angle = 0.5    # cos(60 deg)
erf.fixed_total_solar_irradiance = 1361.0
erf.rad_t_sfc = 270.0    # the skin's starting temperature [K]
erf.radiation.v = 0
erf.radiation.surface_albedo_sw = 0.3

# The prognostic surface energy balance with the surface layer's H and LE, the
# skin temperature and the surface moisture of the balance in the surface layer.
erf.radiation.seb_enable = true
erf.radiation.seb_prognostic_enable = true
erf.radiation.seb_use_radiation_fluxes = true
erf.radiation.seb_turbulent_flux_source = surface_layer
erf.radiation.seb_surface_layer_uses_skin = true
erf.radiation.seb_surface_layer_uses_moisture = true
erf.radiation.seb_deep_prognostic_enable = true
erf.radiation.seb_t_deep_default = 270.0
erf.radiation.seb_surface_heat_capacity = 2.0e4
erf.radiation.seb_moisture_layer_depth_m = 0.1
erf.radiation.seb_restore_timescale_s = 86400.0

# A closed canopy of grassland (MODIS 10) on a sandy loam (category 3) at its
# wilting point, 0.047.
erf.radiation.seb_vegetation_type = 10
erf.radiation.seb_vegetation_fraction = 1.0
erf.radiation.seb_leaf_area_index = 2.0
erf.radiation.seb_soil_type = 3
erf.radiation.seb_q_sfc_default = 0.047
erf.radiation.seb_q_deep_default = 0.047

erf.radiation.seb_precipitation_source = microphysics

# The snow layer (Douville et al. 1995: W_crn = 10 kg/m^2, albedo 0.70), with
# the input under test.
erf.radiation.seb_snow_enable = true
erf.radiation.seb_snow_initial_swe_kg_m2 = 30.0
erf.radiation.seb_snow_albedo = 0.70
erf.radiation.seb_snow_critical_swe_kg_m2 = 10.0
erf.radiation.seb_snow_direct_sublimation = true
