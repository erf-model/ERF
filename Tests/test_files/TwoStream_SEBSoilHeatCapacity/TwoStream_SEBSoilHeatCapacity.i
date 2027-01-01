# ------------------  INPUTS TO MAIN PROGRAM  -------------------
# Regression motivation:
# The force-restore balance took one surface heat capacity for the run:
# erf.radiation.seb_surface_heat_capacity, or with erf.radiation.seb_soil_type the
# capacity of that soil at seb_q_sfc_default, formed once at start-up. With
# erf.radiation.seb_heat_capacity_from_soil_water = true each land column forms
# it at every step from its soil and its deep water q_deep at the start of the step:
# 1 / C_G of Noilhan and Planton (1989), Eq. (9), with Noah-MP's heat capacity and
# conductivity of the soil.
#
# RunTwoStreamSEBSoilHeatCapacity.cmake runs this deck in several legs and
# check_two_stream_seb_soil_heat_capacity.py checks them (see README.md). The deep water
# starts above field capacity and drains, so q_deep and the heat capacity change at every
# step; the skin starts 1 K below the deep soil, so the restoring heat flux of each step,
# C_s (2 pi / tau) (T_s - T_deep), gives back the C_s the balance used.

erf.prob_name = "ABL"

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
erf.plot2d_vars_1 = seb_t_sfc seb_t_deep seb_q_sfc seb_q_deep seb_ground_heat_flux seb_surface_heat_capacity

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

# The prognostic surface energy balance over a loam (Noah-MP soil category 6), with the
# deep reservoir and drainage, and the surface heat capacity from the soil water.
erf.radiation.seb_enable = true
erf.radiation.seb_prognostic_enable = true
erf.radiation.seb_use_radiation_fluxes = true
erf.radiation.seb_turbulent_flux_source = surface_layer
erf.radiation.seb_t_deep_default = 300.0
erf.radiation.seb_soil_type = 6
erf.radiation.seb_q_sfc_default = 0.30
erf.radiation.seb_q_deep_default = 0.43       # above the field capacity 0.329: drains
erf.radiation.seb_deep_prognostic_enable = true
erf.radiation.seb_drainage_enable = true
erf.radiation.seb_drainage_c3_m = 0.5
erf.radiation.seb_heat_capacity_from_soil_water = true
