# Motivation: the two-stream force-restore balance started its soil water at the two values
# erf.radiation.seb_q_sfc_default and seb_q_deep_default in every column. With
# erf.radiation.seb_init_soil_moisture_from_file a land column starts at the means of the
# wrfinput file's SMOIS over the top seb_moisture_layer_depth_m (q_s) and the top
# seb_deep_layer_depth_m (q_deep), weighted with the layer thicknesses DZS. A water column
# keeps the defaults. make_wrfinput.py writes four layers 0.125, 0.25, 0.625 and 1 m thick
# with SMOIS = 0.0625 + 0.015625 n^2 + 0.00390625 i + 0.0078125 j, and check_soil.py
# compares the two fields of every column of the 2D plotfile with the layer means.
max_step = 0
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

# The surface and deep soil water of every column
erf.plot2d_file_1 = plt2d
erf.plot2d_int_1 = 1
erf.plot2d_vars_1 = seb_q_sfc seb_q_deep

# The force-restore balance without a land model. No surface layer: the latent heat flux is
# erf.radiation.seb_lh_default = 0, so q_s changes only by its restore toward q_deep.
erf.radiation_model = "TwoStream"
erf.radiation.sw_enabled = true
erf.radiation.lw_enabled = true
erf.rad_t_sfc = 300.0
erf.radiation.seb_enable = true
erf.radiation.seb_prognostic_enable = true
erf.radiation.seb_use_radiation_fluxes = true
# Values SMOIS never takes, so a column shows which it holds
erf.radiation.seb_q_sfc_default = 0.75
erf.radiation.seb_q_deep_default = 0.875
# 4096 s, a power of two, so that the test's relaxation is quick to see (default 86400 s)
erf.radiation.seb_moisture_restore_timescale_s = 4096.0

# What this case tests
erf.radiation.seb_init_soil_moisture_from_file = true
