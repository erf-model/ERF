# ------------------  INPUTS TO MAIN PROGRAM  -------------------
max_step = 5

amrex.fpe_trap_invalid = 1

# PROBLEM SIZE & GEOMETRY
geometry.prob_lo     = 0.0 0.0 0.0
geometry.prob_hi     = 6.2831853071795865 6.2831853071795865 6.2831853071795865
amr.n_cell           = 16 16 16
amr.max_grid_size    = 8
amr.no_box_split_dir = -1

geometry.is_periodic = 1 1 1

# TIME STEP CONTROL
erf.fixed_dt             = 0.02
erf.compressibility_type = "Anelastic"
erf.timestepping_type    = "RK2"
erf.use_gravity          = false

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
erf.plot_file_1    = plt_forced
erf.plot_int_1     = 5
erf.plot_vars_1    = density theta scalar x_velocity y_velocity z_velocity divU

# SOLVER CHOICE
erf.dycore_horiz_adv_type  = "Centered_6th"
erf.dycore_vert_adv_type   = "Centered_6th"
erf.dryscal_horiz_adv_type = "Centered_6th"
erf.dryscal_vert_adv_type  = "Centered_6th"
erf.transport_scalar       = true

erf.les_type          = "None"
erf.pbl_type          = "None"
erf.molec_diff_type   = "ConstantAlpha"
erf.dynamic_viscosity = 0.02
erf.alpha_T           = 0.02
erf.alpha_C           = 0.02

erf.poisson_reltol    = 1.0e-11
erf.poisson_abstol    = 1.0e-13

# CUSTOM FORCING HOOKS
erf.add_custom_momentum_forcing     = true
erf.add_custom_scalar_forcing       = true
erf.add_custom_rhotheta_forcing     = true
erf.spatial_rhotheta_forcing        = true
erf.custom_forcing_uses_primitive_vars = true

# PROBLEM PARAMETERS
erf.prob_name         = "hit_anelastic"
erf.init_type         = "Uniform"
prob.case_type        = "forced_hit"
prob.p_amb            = 98000.0
prob.T_amb            = 288.15
prob.V_0              = 0.25
prob.high_k_init_frac = 0.35
prob.theta_pert_amp   = 0.08
prob.scalar_pert_amp  = 0.08
prob.eps_target       = 0.05
prob.source_std_theta = 0.20
prob.source_std_scalar = 0.20
prob.corr_target      = 0.50
