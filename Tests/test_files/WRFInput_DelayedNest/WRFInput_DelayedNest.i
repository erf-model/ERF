# Three levels from wrfinput files whose nests start after the run: d02 2 s and d03 4 s
# after d01 (make_wrfinput.py). Each level must appear on the first coarse step that
# reaches its start, without erf.regrid_int.
max_step = 8
start_datetime = "2026-06-21 12:00:00"
geometry.prob_extent = 16000.0 16000.0 800.0
amr.n_cell           = 16 16 8
geometry.is_periodic = 0 0 0
amr.max_grid_size    = 8

xlo.type = "Outflow"
xhi.type = "Outflow"
ylo.type = "Outflow"
yhi.type = "Outflow"
zlo.type = "SlipWall"
zhi.type = "SlipWall"

erf.prob_name       = "WPS"
erf.init_type       = "WRFInput"
erf.nc_init_file_0  = "wrfinput_d01"
erf.nc_init_file_1  = "wrfinput_d02"
erf.nc_init_file_2  = "wrfinput_d03"
erf.use_real_bcs    = false
erf.terrain_type    = StaticFittedMesh
erf.moisture_model  = MoistNoCondensation
erf.pbl_type        = None
erf.les_type        = None
erf.fixed_dt        = 1.0
erf.dt_ref_ratio    = 1

amr.max_level = 2
amr.ref_ratio_vect = 2 2 1 2 2 1
amr.n_error_buf = 0
# With blocking factor 4 the proper-nesting buffer of level 2 inside level 1 is 2 blocks of
# 2 level-1 cells: wrfinput_d03 (4 cells in) fits, wrfinput_d03_edge (2 cells in) does not
amr.blocking_factor = 4
amr.refine_whole_domain_dir = 2

erf.v = 0
amr.v = 1
erf.check_file = chk
erf.check_int  = -1
erf.plot_file_1 = plt
erf.plot_int_1  = 1
erf.plot_vars_1 = density theta x_velocity z_velocity
