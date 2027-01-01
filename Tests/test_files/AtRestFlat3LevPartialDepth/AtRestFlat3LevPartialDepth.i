# ------------------  INPUTS TO MAIN PROGRAM  -------------------
#
# A stratified, dry atmosphere at rest on a flat mesh between two slip walls in x, with
# two refined levels on the ground: level 1 spans the domain in x and stops at
# mid-height, level 2 is a smaller box inside it.  The initial state is exactly the
# hydrostatic base state of each level with zero velocity, there is no forcing, no
# diffusion and no damping, so the exact solution is that nothing ever happens: w
# stays zero on every level.
#
# Level 1 is not the finest level, so its base state is the nested one
# (build_nested_base_state), and its boxes touch the walls in x and stop below the
# domain top.  The fill of that base state's ghost cells outside the walls has to
# stay inside the level's own boxes in z.
#
erf.prob_name = "Hydrostatic atmosphere at rest on a flat mesh"

erf.init_type = "input_sounding"
erf.input_sounding_file = "input_sounding"
erf.sounding_type = Ideal

max_step = 50

amrex.fpe_trap_invalid = 1

fabarray.mfiter_tile_size = 1024 1024 1024

# PROBLEM SIZE & GEOMETRY
geometry.prob_lo     =   0.0   0.0    0.0
geometry.prob_hi     = 600.0 600.0  600.0
amr.n_cell           =  32    32     32

geometry.is_periodic = 0 1 0

xlo.type = "SlipWall"
xhi.type = "SlipWall"
zlo.type = "SlipWall"
zhi.type = "SlipWall"

# TIME STEP CONTROL
# Fixed, and well inside the acoustic CFL of the finest level
erf.timestepping_type = RK3_ImplicitSubstep
erf.fixed_dt         = 0.005
erf.fixed_fast_dt    = 0.0025

# DIAGNOSTICS & VERBOSITY
erf.sum_interval = -1
erf.v            = 1
amr.v            = 1

# REFINEMENT / REGRIDDING
amr.max_level = 2
amr.ref_ratio = 2 2
erf.coupling_type = TwoWay
erf.refinement_indicators = box1 box2
# level 1: all of x, y in [150, 450] m, z up to 300 m
erf.box1.max_level = 1
erf.box1.in_box_lo =   0.0 150.0   0.0
erf.box1.in_box_hi = 600.0 450.0 300.0
# level 2: x, y in [225, 375] m, z up to 150 m
erf.box2.max_level = 2
erf.box2.in_box_lo = 225.0 225.0   0.0
erf.box2.in_box_hi = 375.0 375.0 150.0

# CHECKPOINT FILES
erf.check_int = -1

# PLOTFILES
erf.plot_file_1 = plt
erf.plot_int_1  = 50
erf.plot_vars_1 = density x_velocity y_velocity z_velocity pressure theta pert_pres pert_dens

# SOLVER CHOICE -- nothing that could damp or drive the flow
erf.use_gravity  = true
erf.use_coriolis = false
erf.les_type     = "None"

erf.molec_diff_type = "None"
