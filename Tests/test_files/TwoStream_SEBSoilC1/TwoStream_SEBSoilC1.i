# ------------------  INPUTS TO MAIN PROGRAM  -------------------
# Regression motivation:
# The force-restore surface soil water took C1 = 1 in
#     dq_s/dt = C1 (P - E) / (rho_w d_s) - (q_s - q_deep) / tau_q.
# With erf.radiation.seb_moisture_c1_from_soil = true each land column forms C1 at every
# step from its soil and its surface water at the start of the step: Noilhan and Planton
# (1989), Eq. (19), C1 = C1sat (d_s / 0.1 m) (w_sat / w)^(b/2 + 1), with C1sat of their
# Table 2 and Noah-MP's porosity, wilting point and b.
#
# RunTwoStreamSEBSoilC1.cmake runs this deck in several legs and
# check_two_stream_seb_soil_c1.py checks them (see README.md). The surface water starts at
# 0.20 over a loam, where C1 = 3.3: the evaporation of step 1 takes 3.3 times the water it
# takes without the input.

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
erf.plot2d_vars_1 = seb_t_sfc seb_q_sfc seb_q_deep seb_lh seb_moisture_c1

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

# The prognostic surface energy balance over a loam (Noah-MP soil category 6) with C1 of
# the surface soil water from the soil and its water.
erf.radiation.seb_enable = true
erf.radiation.seb_prognostic_enable = true
erf.radiation.seb_use_radiation_fluxes = true
erf.radiation.seb_turbulent_flux_source = surface_layer
erf.radiation.seb_t_deep_default = 300.0
erf.radiation.seb_soil_type = 6
erf.radiation.seb_q_sfc_default = 0.20        # between the wilting point 0.066 and the porosity 0.439
erf.radiation.seb_q_deep_default = 0.25
erf.radiation.seb_moisture_c1_from_soil = true
