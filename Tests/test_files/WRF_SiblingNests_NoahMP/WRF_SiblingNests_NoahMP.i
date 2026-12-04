# ------------------  INPUTS TO MAIN PROGRAM  -------------------
# Regression test for two disjoint sibling WRF nests on AMR level 1
# with WRFInput initialization, terrain-fitted coordinates, and Noah-MP
# land-surface model (cold start, checkpoint/restart parity, and
# fail-closed partial-checkpoint detection).

max_step = 4
stop_time = 1000.0
amrex.fpe_trap_invalid = 0

geometry.prob_extent = 48000.0 48000.0 6000.0
amr.n_cell           = 16 16 12
geometry.is_periodic = 0 0 0

amr.max_level = 1
amr.ref_ratio_vect = 2 2 1
amr.n_error_buf = 0
amr.blocking_factor = 2
# Split both level 0 (4 boxes of 8x8x12) and each level-1 sibling nest
# (4 boxes of 6x6x12 per nest, 8 boxes total) across MPI ranks without
# splitting in z (Noah-MP requires full-column boxes).
amr.max_grid_size_x = 8 6
amr.max_grid_size_y = 8 6
amr.max_grid_size_z = 12 12
amr.refine_whole_domain_dir = 2

xlo.type = "Outflow"
xhi.type = "Outflow"
ylo.type = "Outflow"
yhi.type = "Outflow"
zlo.type = "surface_layer"
zhi.type = "SlipWall"
erf.most.z0   = 0.1
erf.most.zref = 250.0

erf.fixed_dt = 5.0
erf.dt_ref_ratio = 1
erf.v = 1

erf.prob_name = "WPS"
erf.init_type = "WRFInput"
erf.nc_init_file_0 = "wrfinput_d01"
erf.nc_init_file_1 = "wrfinput_d02" "wrfinput_d03"
erf.use_real_bcs = false

erf.terrain_type = StaticFittedMesh
erf.avg_grid_faces_to_nodes = false
erf.rebalance_wrf_input = true

erf.moisture_model = MoistNoCondensation
erf.use_gravity = true
erf.les_type = "Smagorinsky"
erf.Cs = 0.16
erf.pbl_type = "None"
erf.molec_diff_type = "None"
erf.coupling_type = OneWay

start_datetime = "2024-08-05 12:00:00"
erf.land_surface_model = "NOAHMP"

erf.check_file = chk
erf.check_int = 2
erf.plot_file_1 = plt
erf.plot_int_1 = 4
erf.plot_vars_1 = density x_velocity y_velocity z_velocity theta temp pressure z_phys
