# ------------------  INPUTS TO MAIN PROGRAM  -------------------
#
# A stratified, moist atmosphere at rest over a round Witch of Agnesi hill, on a
# terrain-fitted mesh, with a refined level over the hill that stops at mid-height.
# The initial state is exactly the hydrostatic base state of each level with zero
# velocity, there is no forcing, no diffusion and no damping, and the atmosphere is
# subsaturated, so the exact solution is that nothing ever happens: w stays zero on
# both levels.
#
# The refined level has ghost cells above its top inside the domain.  The state
# there is filled as a perturbation from the refined level's base state, so that
# base state has to be in discrete hydrostatic balance with the level's top cells
# (continue_base_state_hse_vertical).  Where it is not, the horizontal pressure
# gradient of the top cells reaches into those ghost cells through the slope of
# the coordinate surfaces, which is why the coordinate surfaces here keep the
# shape of the terrain all the way up (terrain_smoothing = 0).
#
erf.prob_name = "Hydrostatic atmosphere at rest over terrain"

erf.init_type = "input_sounding"
erf.input_sounding_file = "input_sounding"
erf.sounding_type = Ideal

max_step = 200

amrex.fpe_trap_invalid = 1

fabarray.mfiter_tile_size = 1024 1024 1024

# PROBLEM SIZE & GEOMETRY
geometry.prob_lo     =   0.0   0.0    0.0
geometry.prob_hi     = 600.0 600.0  600.0
amr.n_cell           =  32    32     32

geometry.is_periodic = 0 0 0

xlo.type = "Outflow"
xhi.type = "Outflow"
ylo.type = "Outflow"
yhi.type = "Outflow"
zlo.type = "SlipWall"
zhi.type = "SlipWall"

# TIME STEP CONTROL
# Fixed, and well inside the acoustic CFL, so that the two runs march in step
erf.timestepping_type = RK3_ImplicitSubstep
erf.fixed_dt         = 0.005
erf.fixed_fast_dt    = 0.0025

# DIAGNOSTICS & VERBOSITY
erf.sum_interval = -1
erf.v            = 1
amr.v            = 1

# REFINEMENT / REGRIDDING
amr.max_level = 1
amr.ref_ratio_vect = 2 2 1
erf.coupling_type = TwoWay
erf.refinement_indicators = box1
erf.box1.max_level = 1
# x, y in [150, 450] m, z up to 300 m
erf.box1.in_box_lo_indices_crse =  8  8  0
erf.box1.in_box_hi_indices_crse = 23 23 15

# CHECKPOINT FILES
erf.check_int = -1

# PLOTFILES
erf.plot_file_1 = plt
erf.plot_int_1  = 200
erf.plot_vars_1 = density x_velocity y_velocity z_velocity pressure theta pert_pres pert_dens z_phys

# SOLVER CHOICE -- nothing that could damp or drive the flow
erf.use_gravity  = true
erf.use_coriolis = false
erf.les_type     = "None"

erf.molec_diff_type = "None"
erf.moisture_model = "Kessler"

# TERRAIN GRID TYPE
erf.terrain_type      = StaticFittedMesh
erf.terrain_smoothing = 0 # basic terrain-following: the coordinate surfaces keep the shape of the terrain

# PROBLEM PARAMETERS
prob.custom_terrain_type = "WoA"
prob.dir   = 2
prob.hmax  = 100.0
prob.L     = 200.0
prob.T_0   = 300.0
prob.rho_0 = 1.16
