# Two-way coupling of levels that both carry (rho KE) but of which only the finer one advects it
# (erf.advect_tke, MYNN25 on both), uniform wind through the refined level.  The flux register then
# holds the advective flux of level 1 alone; with that reflux the run stopped with a floating-point
# exception before step 50.
erf.prob_name = "ABL"

max_step = 200

amrex.fpe_trap_invalid = 1

# PROBLEM SIZE & GEOMETRY
geometry.prob_extent = 1600. 800. 400.
amr.n_cell           =   16    8    8
geometry.is_periodic = 1 1 0
zlo.type = "surface_layer"
erf.most.z0             = 0.1
erf.most.zref           = 25.0
erf.most.surf_temp_flux = 0.0
zhi.type = "SlipWall"

# REFINEMENT: full height, inside the domain in x and y
amr.max_level      = 1
amr.ref_ratio_vect = 2 2 1
amr.blocking_factor = 2
erf.refinement_indicators = box1
erf.box1.max_level = 1
erf.box1.in_box_lo =  400. 200.   0.
erf.box1.in_box_hi = 1200. 600. 400.
erf.regrid_int     = -1
erf.coupling_type  = "TwoWay"

# TIME STEP CONTROL
erf.fixed_dt           = 1.0
erf.fixed_mri_dt_ratio = 6

# SOLVER CHOICES
erf.use_gravity     = false
erf.abl_driver_type = "None"
erf.molec_diff_type = "None"
erf.pbl_type        = "MYNN25" "MYNN25"
erf.advect_tke      = false true
erf.les_type        = "None"
erf.theta_ref       = 290.0
erf.mix_isotropic   = false
erf.tke_min         = 0.0

# INITIAL STATE: uniform density, theta and wind, (rho KE) = 0.1 on both levels
erf.init_type           = "input_sounding"
erf.input_sounding_file = "input_sounding"
erf.sounding_type       = ConstantDensity
prob.rhoKE_0            = 0.1

erf.check_int   = -1
erf.plot_file_1 = plt
erf.plot_int_1  = 200
erf.plot_vars_1 = density x_velocity y_velocity z_velocity theta rhoKE

erf.v = 0
amr.v = 0
