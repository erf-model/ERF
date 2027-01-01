# ------------------  INPUTS TO MAIN PROGRAM  -------------------
# Scalar and potential-temperature blob straddling a stretched periodic z-seam
# (dz_0 = 0.02 vs dz_15 ~ 0.138, > 6x spacing jump across z = 0 <-> 1) with both
# molecular diffusion and 3-D Smagorinsky eddy diffusivity. Verifies exact flux
# telescoping F_z(0) == F_z(nz) using seam spacing 2 / (dz_0 + dz_{nz-1}) and
# halo-safe stretched strain/stress stencils.

erf.prob_name = "Scalar Advection/Diffusion"

max_step = 20

amrex.fpe_trap_invalid = 1

# PROBLEM SIZE & GEOMETRY
geometry.prob_lo     = 0.0 0.0 0.0
geometry.prob_hi     = 1.0 1.0 1.0
amr.n_cell           = 16 16 16
amr.max_grid_size_x  = 8
amr.max_grid_size_y  = 8
amr.no_box_split_dir = 2
amr.max_level        = 0

geometry.is_periodic = 1 1 1
erf.initial_dz       = 0.02

# TIME STEP CONTROL
erf.fixed_dt          = 2.0e-5
erf.timestepping_type = "RK3_NoSubstepping"
erf.use_gravity       = false

# DIAGNOSTICS & VERBOSITY
erf.sum_interval = 1
erf.v            = 1
amr.v            = 1

# CHECKPOINT & PLOTFILES
erf.check_file  = chk
erf.check_int   = -1
erf.plot_file_1 = plt
erf.plot_int_1  = -1

# ADVECTION & DIFFUSION
erf.dycore_horiz_adv_type  = "Centered_2nd"
erf.dycore_vert_adv_type   = "Centered_2nd"
erf.dryscal_horiz_adv_type = "Centered_2nd"
erf.dryscal_vert_adv_type  = "Centered_2nd"
erf.transport_scalar       = true

erf.les_type          = "Smagorinsky"
erf.Cs                = 0.2
erf.pbl_type          = "None"
erf.molec_diff_type   = "ConstantAlpha"
erf.dynamic_viscosity = 0.02
erf.alpha_T           = 0.5
erf.alpha_C           = 0.5
erf.rho0_trans        = 1.0

# INITIAL PERTURBATION NEAR PERIODIC Z-SEAM
erf.init_type       = "Uniform"
prob.rho_0          = 1.0
prob.T_0            = 300.0
prob.A_0            = 1.0
prob.theta_pert_amp = 10.0
prob.xc_frac        = 0.5
prob.yc_frac        = 0.5
prob.zc_frac        = 0.04
prob.uRef           = 5.0
prob.zRef           = 0.5
prob.z0             = 0.01
prob.test_flow_amp  = 2.0
prob.prob_type      = 10
