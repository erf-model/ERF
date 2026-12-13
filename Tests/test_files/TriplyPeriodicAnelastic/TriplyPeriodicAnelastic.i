# ------------------  INPUTS TO MAIN PROGRAM  -------------------
max_step = 10

amrex.fpe_trap_invalid = 1

# PROBLEM SIZE & GEOMETRY
geometry.prob_lo     = 0.0 0.0 0.0
geometry.prob_hi     = 6.2831853071795865 6.2831853071795865 6.2831853071795865
amr.n_cell           = 16 16 16
amr.max_grid_size    = 8
amr.no_box_split_dir = -1

geometry.is_periodic = 1 1 1

# TIME STEP CONTROL
erf.fixed_dt           = 0.02
erf.compressibility_type = "Anelastic"
erf.timestepping_type  = "RK2"
erf.use_gravity        = false

# DIAGNOSTICS & VERBOSITY
erf.sum_interval   = 5
erf.v              = 1
amr.v              = 1

# REFINEMENT / REGRIDDING
amr.max_level      = 0

# CHECKPOINT FILES
erf.check_file     = chk
erf.check_int      = -1

# PLOTFILES
erf.plot_file_1    = plt_a
erf.plot_int_1     = 10
erf.plot_vars_1    = density theta scalar x_velocity y_velocity z_velocity divU

# SOLVER CHOICE
erf.dycore_horiz_adv_type  = "Centered_6th"
erf.dycore_vert_adv_type   = "Centered_6th"
erf.dryscal_horiz_adv_type = "Centered_6th"
erf.dryscal_vert_adv_type  = "Centered_6th"

erf.les_type         = "None"
erf.pbl_type         = "None"
erf.molec_diff_type  = "ConstantAlpha"
erf.dynamic_viscosity = 0.01
erf.alpha_T          = 0.01
erf.alpha_C          = 0.01
erf.rho0_trans       = 1.0

erf.poisson_reltol   = 1.0e-11
erf.poisson_abstol   = 1.0e-13

# PROBLEM PARAMETERS
erf.prob_name = "Taylor-Green Vortex"
erf.init_type = "Uniform"
prob.rho_0    = 1.0
prob.T_0      = 300.0
prob.V_0      = 1.0
prob.M_0      = 0.1
