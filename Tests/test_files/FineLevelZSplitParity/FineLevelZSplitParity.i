# A dry bubble on two levels, with an L-shaped level 1 that stops short of the ground and the
# top, for the box parity test FineLevelZSplitParity (erf-model/ERF#5653).  The z-faces of
# level 1 are of three kinds: inside a box, between two boxes of the level, and between the
# level and the coarse level.  Only the last take the coarse level's rate of change of
# (rho w); the others are advanced by the level, so the answer must not depend on whether
# the grids of level 1 are split in z.  The level is made by a regrid after the first step.

max_step = 5

amrex.fpe_trap_invalid = 1
fabarray.mfiter_tile_size = 1024 1024 1024

# PROBLEM SIZE & GEOMETRY
geometry.prob_extent = 20000.0 400.0 5000.0
amr.n_cell           = 200     4     50
geometry.is_periodic = 0 1 0

xlo.type = "SlipWall"
xhi.type = "SlipWall"
zlo.type = "SlipWall"
zhi.type = "SlipWall"

# TIME STEP CONTROL
erf.timestepping_type = RK3_NoSubstepping
erf.fixed_dt          = 0.05

# DIAGNOSTICS & VERBOSITY
erf.v   = 0
amr.v   = 0

# REFINEMENT: an L, x 8-12 km below z = 1100 m and x 10-12 km above, up to 1500 m
amr.max_level     = 1
amr.ref_ratio     = 2
amr.grid_eff      = 0.99
amr.n_error_buf   = 0
erf.regrid_int    = 1
erf.refinement_indicators = box1 box2
erf.box1.in_box_lo  =  8000.   0.  300.
erf.box1.in_box_hi  = 12000. 400. 1100.
erf.box1.start_time = 0.01
erf.box2.in_box_lo  = 10000.   0. 1100.
erf.box2.in_box_hi  = 12000. 400. 1500.
erf.box2.start_time = 0.01

# PLOTFILES
erf.check_int   = -1
erf.plot_file_1 = plt
erf.plot_int_1  = 5
erf.plot_vars_1 = density theta x_velocity y_velocity z_velocity

# SOLVER CHOICE
erf.use_gravity  = true
erf.use_coriolis = false

erf.dycore_horiz_adv_type  = "Upwind_3rd"
erf.dycore_vert_adv_type   = "Upwind_3rd"
erf.dryscal_horiz_adv_type = "Upwind_3rd"
erf.dryscal_vert_adv_type  = "Upwind_3rd"

erf.les_type        = "None"
erf.pbl_type        = "None"
erf.molec_diff_type = "None"

# z-split grids are refused with implicit vertical diffusion
erf.implicit_thermal_diffusion  = 0
erf.implicit_momentum_diffusion = 0

erf.moisture_model = None
erf.init_type      = Isentropic

# PROBLEM PARAMETERS: a warm bubble under the L
erf.prob_name = "Bubble"
prob.x_c = 10000.0
prob.z_c =  2000.0
prob.x_r =  2000.0
prob.z_r =  2000.0
prob.T_0 =   300.0
prob.T_pert = 2.0
