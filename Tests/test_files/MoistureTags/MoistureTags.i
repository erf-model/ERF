# Moisture tags (erf.moisture_tags) on a rising moist bubble: the bubble's flow carries the
# water vapor and cloud water, which MoistNoCondensation leaves as they are, so the tags
# must follow their water species exactly. Smagorinsky and molecular diffusion mix them.
#
# Tags: "init" labels all the water at the start, "box" the water inside a box around the
# bubble at every step (taking it from "init"). Together they label all the water.
erf.prob_name = "Bubble"

erf.init_type = MoistBaseState

max_step  = 40
stop_time = 1.0e10

amrex.fpe_trap_invalid = 1

geometry.prob_extent = 20000.0 1250.0 10000.0
amr.n_cell           = 64      4      32
amr.max_grid_size    = 32 4 16
geometry.is_periodic = 0 1 0
xlo.type = "SlipWall"
xhi.type = "SlipWall"
zlo.type = "SlipWall"
zhi.type = "SlipWall"

erf.fixed_dt = 2.0
erf.fixed_mri_dt_ratio = 4

erf.sum_interval   = 1
erf.v              = 1
amr.v              = 1

amr.max_level       = 0

erf.check_file      = chk
erf.check_int       = -1

erf.plot_file_1     = plt
erf.plot_int_1      = 40
erf.plot_vars_1     = density x_velocity z_velocity theta qv qc tr_qv_init tr_qc_init tr_qv_box tr_qc_box

erf.use_gravity          = true
erf.use_coriolis         = false

erf.dycore_horiz_adv_type    = "Upwind_3rd"
erf.dycore_vert_adv_type     = "Upwind_3rd"
erf.dryscal_horiz_adv_type   = "Upwind_3rd"
erf.dryscal_vert_adv_type    = "Upwind_3rd"
erf.moistscal_horiz_adv_type = "WENO5"
erf.moistscal_vert_adv_type  = "WENO5"

erf.les_type        = "Smagorinsky"
erf.Cs              = 0.25
erf.pbl_type        = "None"

erf.moisture_model  = MoistNoCondensation

erf.molec_diff_type   = "ConstantAlpha"
erf.dynamic_viscosity = 0.0
erf.alpha_T           = 0.0
erf.alpha_C           = 50.0

erf.moisture_tags.names = init box
erf.moisture_tags.init.initial = true
erf.moisture_tags.box.source_boxes = 8000.0 0.0 1000.0  12000.0 1250.0 3000.0

prob.x_c    = 10000.0
prob.z_c    =  2000.0
prob.x_r    =  2000.0
prob.z_r    =  2000.0
prob.T_0    =   300.0

prob.do_moist_bubble = true
prob.theta_pert  = 2.0
prob.qt_init     = 0.02
prob.eq_pot_temp = 320.0
