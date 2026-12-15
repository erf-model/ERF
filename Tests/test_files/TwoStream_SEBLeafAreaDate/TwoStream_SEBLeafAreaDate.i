# ------------------  INPUTS TO MAIN PROGRAM  -------------------
# Regression motivation:
# With erf.radiation.seb_vegetation_type and no erf.radiation.seb_leaf_area_index, the
# balance took the leaf area index of Noah-MP's monthly table at the start date and kept it
# for the run. With erf.radiation.seb_leaf_area_index_follows_date = true it takes the
# table's value at the model date at every step, interpolated between the months as Noah-MP
# does.
#
# RunTwoStreamSEBLeafAreaDate.cmake runs this deck in several legs and
# check_two_stream_seb_leaf_area_date.py checks them (see README.md). Grassland (category
# 10) in early April, when its table LAI rises by about 0.003 a day.

erf.prob_name = "ABL"
start_datetime = "2026-04-01 00:00:00"

max_step = 10
stop_time = 1.0e6
amrex.fpe_trap_invalid = 0

geometry.prob_extent = 400 400 800
amr.n_cell           = 4 4 16
amr.blocking_factor  = 2
amr.max_grid_size    = 2 2 16   # four 2D boxes: several per rank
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
erf.plot2d_vars_1 = seb_leaf_area_index seb_canopy_resistance seb_lh seb_t_sfc seb_q_sfc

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

# The prognostic surface energy balance over a loam under grassland, coupled with the
# surface layer, whose moisture flux takes the canopy resistance (Jarvis, Noah-MP option 2)
# with the leaf area index.
erf.radiation.seb_enable = true
erf.radiation.seb_prognostic_enable = true
erf.radiation.seb_use_radiation_fluxes = true
erf.radiation.seb_turbulent_flux_source = surface_layer
erf.radiation.seb_surface_layer_uses_skin = true
erf.radiation.seb_surface_layer_uses_moisture = true
erf.radiation.seb_t_deep_default = 300.0
erf.radiation.seb_soil_type = 6
erf.radiation.seb_q_sfc_default = 0.25
erf.radiation.seb_q_deep_default = 0.25
erf.radiation.seb_vegetation_type = 10
erf.radiation.seb_vegetation_fraction = 0.75
erf.radiation.seb_leaf_area_index_follows_date = true
