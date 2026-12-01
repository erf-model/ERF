# A short, coarse version of .Exec_dev/AcousticEnergy/inputs_ridge: a Gaussian acoustic
# pulse over a TriangularRidge (slope 0.5) with substepping, no gravity, uniform base state.
erf.prob_name = "Acoustic Energy"

max_step = 20

amrex.fpe_trap_invalid = 1

fabarray.mfiter_tile_size = 1024 1024 1024

# PROBLEM SIZE & GEOMETRY
geometry.prob_lo     = -3200.    0.    0.
geometry.prob_hi     =  3200.  400. 4000.
amr.n_cell           =    64     4    48

geometry.is_periodic = 1 1 0

erf.initial_dz = 10.0

zlo.type = "SlipWall"
zhi.type = "SlipWall"

# TIME STEP CONTROL
erf.timestepping_type = RK3_ImplicitSubstep
erf.fixed_dt          = 0.63
erf.fixed_dt_cfl_limit = false  # ERF would otherwise lower dt to Courant 0.8 (0.357 s)
erf.beta_s            = 0.2   # above the small-z limit s_x^2/(s_x^2+2) = 0.11
erf.beta_d            = 0.0

# DIAGNOSTICS & VERBOSITY
erf.sum_interval             = 1
erf.acoustic_energy_data_log = "acoustic_energy.log"
erf.v                        = 1
amr.v                        = 1

amr.max_level = 0

erf.check_int   = -1
erf.plot_file_1 = plt
erf.plot_int_1  = 20
erf.plot_vars_1 = pressure pres_hse dens_hse x_velocity y_velocity z_velocity detJ

# SOLVER CHOICE
erf.use_gravity  = false
erf.use_coriolis = false

erf.molec_diff_type = "None"
erf.les_type        = "None"

erf.dycore_horiz_adv_type  = Upwind_3rd
erf.dycore_vert_adv_type   = Upwind_3rd
erf.dryscal_horiz_adv_type = Upwind_3rd
erf.dryscal_vert_adv_type  = Upwind_3rd

erf.init_type = "uniform"

erf.terrain_type      = StaticFittedMesh
erf.terrain_smoothing = 2

# PROBLEM PARAMETERS
prob.custom_terrain_type = "TriangularRidge"
prob.ridge_half_width    = 1000.0
prob.ridge_slope         = 0.5
prob.ridge_xc            = 0.0
prob.T_0                 = 280.0
prob.p_inf               = 1.0e5

prob.pert_p_amp  = 100.0
prob.pert_u_amp  = 0.24
prob.pert_xc     = 0.0
prob.pert_zc     = 2000.0
prob.pert_radius = 500.0
