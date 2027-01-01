# An anelastic run that reads the planes of BndryPlanes_AnelasticFineLevelInflow_Writer.i on an
# inflow face that a refined level touches (Tests/RunBndryPlanesFineLevelInflow.cmake sets the
# faces and the refined box). The density is uniform, so the velocity the projection leaves is
# divergence-free to the solver's tolerance in every cell, the first fine cells beside the
# inflow face included.
erf.prob_name = "ABL"
max_step = 10
amrex.fpe_trap_invalid = 1
erf.compressibility_type = Anelastic
geometry.prob_lo =  256.  256.     0.
geometry.prob_hi =  768.  768.  1024.
amr.n_cell       =    8     8     16
zlo.type = "SlipWall"
zhi.type = "SlipWall"
erf.fixed_dt        = 2.0e-2
erf.v               = 1
amr.v               = 1
amr.max_level       = 1
amr.ref_ratio       = 2 2 2
amr.n_error_buf     = 0
erf.refinement_indicators = box1
erf.box1.max_level  = 1
erf.check_int       = -1
erf.plot_file_1     = plt
erf.plot_int_1      = 10
erf.plot_vars_1     = density x_velocity y_velocity z_velocity theta divU
erf.use_gravity     = false
erf.molec_diff_type = "None"
erf.les_type        = "None"
erf.init_type = "uniform"
prob.rho_0 = 1.0
prob.A_0 = 1.0
prob.T_0 = 300.0
prob.U_0 = 10.0
prob.V_0 = 0.0
prob.W_0 = 0.0
erf.input_bndry_planes = 1
erf.bndry_file = "BndryFiles"
erf.bndry_input_var_names = velocity temperature density
