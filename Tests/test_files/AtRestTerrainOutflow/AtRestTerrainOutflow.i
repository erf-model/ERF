# ------------------  INPUTS TO MAIN PROGRAM  -------------------
#
# A stratified, moist atmosphere at rest over a round Witch of Agnesi hill, on a
# terrain-fitted mesh, with acoustic substepping.  The initial state is exactly the
# hydrostatic base state with zero velocity and there is no forcing, no diffusion
# and no damping, so the exact solution is that nothing ever happens: w stays zero.
# The atmosphere is subsaturated everywhere, so the microphysics does nothing.
#
# The hill is wide enough that the terrain still slopes where it meets all four
# lateral boundaries, so a lateral ghost cell sits at a different height than the
# cell just inside it, and a corner ghost cell lies outside two faces at once.
# theta_0 and qv_0 vary with height, and qv enters the equation of state, so the
# conserved state copied into those ghost cells has to be a perturbation from the
# base state they hold at their own height, with the interior theta and qv.
#
# The runner drives this deck three times, with the x and y boundaries symmetry,
# outflow and ho_outflow, and compares max|w|.  Under symmetry the extension of the
# mesh past the domain is an exact mirror and the run is well balanced by
# construction -- it is the control.  Outflow extrapolates the state past the
# domain at zero order, ho_outflow linearly.
#
erf.prob_name = "Hydrostatic atmosphere at rest over terrain"

erf.init_type = "input_sounding"
erf.input_sounding_file = "../input_sounding"  # the runner runs each case in a subdirectory
erf.sounding_type = Ideal

max_step = 200

amrex.fpe_trap_invalid = 1

fabarray.mfiter_tile_size = 1024 1024 1024

# PROBLEM SIZE & GEOMETRY
geometry.prob_lo     =   0.0   0.0    0.0
geometry.prob_hi     = 600.0 600.0  600.0
amr.n_cell           =  32    32     32

geometry.is_periodic = 0 0 0

# The runner overrides the x and y boundaries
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
amr.max_level = 0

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
erf.terrain_smoothing = 2 # Sullivan TF

# PROBLEM PARAMETERS
prob.custom_terrain_type = "WoA"
prob.dir   = 2
prob.hmax  = 100.0
prob.L     = 200.0
prob.T_0   = 300.0
prob.rho_0 = 1.16
