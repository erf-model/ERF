# Motivation: the two-stream radiation and its force-restore balance used one shortwave
# albedo and one longwave emissivity for the ground of every column. With
# erf.radiation.seb_albedo_from_file and erf.radiation.seb_emissivity_from_file a column
# takes the ALBBCK and the EMISS of the wrfinput file. make_wrfinput.py writes
# ALBBCK = 0.125 + 0.03125 i + 0.015625 j and EMISS = 0.875 + 0.0078125 i - 0.00390625 j;
# the two inputs of the deck, 0.75 and 0.5, are values the file never takes. check_maps.py
# compares every column of the 2D plotfiles with the formulas.
max_step = 1
start_datetime = "2026-01-01 00:00:00"
geometry.prob_extent = 12000.0 8000.0 800.0
amr.n_cell = 12 8 8
geometry.is_periodic = 0 0 0
amr.max_level = 0
amr.max_grid_size = 8

xlo.type = "Outflow"
xhi.type = "Outflow"
ylo.type = "Outflow"
yhi.type = "Outflow"
zlo.type = "SlipWall"
zhi.type = "SlipWall"

erf.prob_name = "WPS"
erf.init_type = "WRFInput"
erf.nc_init_file_0 = "wrfinput_d01"
erf.nc_low_file = "wrflowinp_d01"
erf.use_real_bcs = false
erf.terrain_type = StaticFittedMesh
erf.terrain_reconstruction = average
erf.rebalance_wrf_input = false
erf.moisture_model = MoistNoCondensation
erf.pbl_type = None
erf.les_type = None
erf.fixed_dt = 1.0
erf.check_int = -1
erf.plot_int_1 = -1

# The ground's albedo and emissivity, the absorbed fluxes and the skin of every column, at
# the start and after the step
erf.plot2d_file_1 = plt2d
erf.plot2d_int_1 = 1
erf.plot2d_vars_1 = seb_albedo seb_emissivity seb_sw_net seb_lw_net seb_t_sfc

# The force-restore balance without a land model. The cosine of the solar zenith angle is 0.5
erf.radiation_model = "TwoStream"
erf.radiation.sw_enabled = true
erf.radiation.lw_enabled = true
erf.fixed_solar_zenith_angle = 0.5
# The default optics of the layers do not scatter: the shortwave that reaches the ground does
# not depend on the ground
erf.rad_t_sfc = 300.0
erf.radiation.seb_enable = true
erf.radiation.seb_prognostic_enable = true
erf.radiation.seb_use_radiation_fluxes = true
erf.radiation.surface_albedo_sw = 0.75
erf.radiation.surface_emissivity_lw = 0.5

# What this case tests
erf.radiation.seb_albedo_from_file = true
erf.radiation.seb_emissivity_from_file = true
