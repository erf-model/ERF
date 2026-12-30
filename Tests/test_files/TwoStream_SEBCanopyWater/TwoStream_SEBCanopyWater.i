# ------------------  INPUTS TO MAIN PROGRAM  -------------------
# Regression motivation:
# erf.radiation.seb_canopy_interception lets the leaves of the two-stream
# force-restore surface hold water
# (Source/LandSurfaceModel/ForceRestore/ERF_ForceRestoreCanopyWater.H): the
# interception reservoir of Noilhan and Planton (1989, Mon. Wea. Rev. 117,
# 536-549), Sec. 5. The deck is the reservoir on grassland with dry leaves and
# a dry sounding; the legs of the test add water on the leaves, rain and dew.
#
# Tests/RunTwoStreamSEBCanopyWater.cmake runs this deck in several legs and
# check_two_stream_seb_canopy_water.py (this folder) checks them against the
# paper's equations; README.md lists the legs and the checks.
#
# The column is the TwoStream_SEBSurfaceLayerFluxes one: Kessler, a fixed sun,
# surface-layer fluxes, and a skin that starts at 299 K.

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
erf.most.pot_surf_temp = 301.5     # warmer than the air: H > 0
erf.most.surf_moist = 0.0095   # moister than the air: LE > 0
zhi.type = "SlipWall"
zhi.theta_grad = 0.003

erf.fixed_dt = 1.0
erf.fixed_dt_cfl_limit = false  # keep the fixed dt the test was set up with (erf-model/ERF#5238)
erf.v = 0
amr.v = 0
amr.max_level = 0

erf.check_int = -1
erf.plot_file_1 = plt
erf.plot_int_1 = -1
erf.plot2d_file_1 = plt2d
erf.plot2d_int_1 = 1
erf.plot2d_vars_1 = seb_t_sfc seb_q_sfc seb_q_deep seb_lh q_surf seb_canopy_water seb_wet_leaf_fraction seb_canopy_intercepted_total seb_canopy_dew_total seb_canopy_evaporation_total seb_canopy_drip_total seb_rain_total seb_runoff_total seb_drainage_total seb_deficit_total seb_moisture_c1 seb_ground_evaporation_share precip_total_accum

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
erf.rad_t_sfc = 299.0    # the skin's starting temperature [K]
erf.radiation.v = 0

# The prognostic surface energy balance, driven by the sweep's own surface
# fluxes and the surface layer's H and LE, which take the balance's skin
# temperature and surface moisture.
erf.radiation.seb_enable = true
erf.radiation.seb_prognostic_enable = true
erf.radiation.seb_use_radiation_fluxes = true
erf.radiation.seb_turbulent_flux_source = surface_layer
erf.radiation.seb_surface_layer_uses_skin = true
erf.radiation.seb_surface_layer_uses_moisture = true
erf.radiation.seb_t_deep_default = 300.0
erf.radiation.seb_q_sfc_default = 0.25
erf.radiation.seb_q_deep_default = 0.25
erf.radiation.seb_surface_heat_capacity = 2.0e4

# Noah-MP's silty clay loam under grassland on 80 % of the surface, LAI 2.
erf.radiation.seb_soil_type = 8
erf.radiation.seb_vegetation_type = 10
erf.radiation.seb_vegetation_fraction = 0.8
erf.radiation.seb_leaf_area_index = 2.0

# The soil takes the rain and what drips from the leaves; the column's water
# is prognostic, so that its budget can be checked.
erf.radiation.seb_precipitation_source = microphysics
erf.radiation.seb_deep_prognostic_enable = true
erf.radiation.seb_deep_layer_depth_m = 1.0

# The water on the leaves under test (Noilhan and Planton 1989, Eq. 24, with
# the default capacity: W_rmax = 0.2 veg LAI = 0.32 kg/m^2 here).
erf.radiation.seb_canopy_interception = true
