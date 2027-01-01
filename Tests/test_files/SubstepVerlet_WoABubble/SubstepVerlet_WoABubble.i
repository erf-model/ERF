# Velocity Verlet acoustic substeps (erf.substep_verlet) on a static terrain-fitted mesh:
# a 2-D dry warm bubble (BF02) over a Witch of Agnesi hill. The substeps open each RK stage
# with half a kick of the horizontal momenta (erf_substep_T) and close it with the other half
# (verlet_closing_kick), with the lateral pressure-gradient stencil of erf.gradp_type.
erf.prob_name = "Bubble"
erf.init_type = Isentropic
max_step  = 10
stop_time = 100000.0
amrex.fpe_trap_invalid = 1
fabarray.mfiter_tile_size = 1024 1024 1024

geometry.prob_extent = 20000.0 8000.0 10000.0
amr.n_cell           = 100     4     50
geometry.is_periodic = 0 1 0
xlo.type = "SlipWall"
xhi.type = "SlipWall"
zlo.type = "SlipWall"
zhi.type = "SlipWall"

erf.terrain_type      = StaticFittedMesh
erf.terrain_smoothing = 0
prob.custom_terrain_type = "WoA"
prob.hmax = 1000.0
prob.L    = 2000.0

erf.fixed_dt           = 1.0
erf.fixed_dt_cfl_limit = false
erf.fixed_mri_dt_ratio = 6
erf.substep_verlet     = true

erf.sum_interval = 1
erf.v            = 1
amr.v            = 1
amr.max_level    = 0
erf.check_int    = -1
erf.plot_file_1  = plt
erf.plot_int_1   = 10
erf.plot_vars_1  = density theta x_velocity y_velocity z_velocity pert_pres

erf.use_gravity  = true
erf.use_coriolis = false
erf.dycore_horiz_adv_type  = "Upwind_5th"
erf.dycore_vert_adv_type   = "Upwind_5th"
erf.dryscal_horiz_adv_type = "Upwind_5th"
erf.dryscal_vert_adv_type  = "Upwind_5th"
erf.les_type        = "None"
erf.pbl_type        = "None"
erf.moisture_model  = "None"
erf.molec_diff_type = "None"

prob.T_pert = 2.0
prob.x_c = 10000.0
prob.z_c = 2000.0
prob.x_r = 2000.0
prob.z_r = 2000.0
prob.T_0 = 300.0
prob.do_moist_bubble   = false
prob.T_pert_is_airtemp = false
