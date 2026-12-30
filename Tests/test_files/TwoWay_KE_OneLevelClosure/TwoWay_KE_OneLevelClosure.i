# Two-way coupling of levels of which only the finer one carries (rho KE): Smagorinsky2D on level 0
# under Deardorff on level 1, uniform wind through the refined level.  Level 0 neither advects nor
# dissipates (rho KE), so the reflux must not add the finer level's flux to it: its uncovered cells
# stay at zero, and nothing produces KE on level 1, where it decays.  With the reflux of (rho KE) the
# coarse cells downwind of the refined level collected its outflow, and its ghost cells took that
# back in: the maximum grew threefold every 100 steps (1.0 at step 200, 9.6 at step 400).  The cells
# upwind of it went negative.
erf.prob_name = "ABL"

max_step = 200

amrex.fpe_trap_invalid = 1

# PROBLEM SIZE & GEOMETRY
geometry.prob_extent = 1600. 800. 400.
amr.n_cell           =   16    8    8
geometry.is_periodic = 1 1 0
zlo.type = "SlipWall"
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
erf.pbl_type        = "None"
erf.les_type        = "Smagorinsky2D" "Deardorff"
erf.Cs              = 0.25
erf.Ck              = 0.1
erf.Ce              = 0.93
erf.theta_ref       = 290.0
erf.mix_isotropic   = false
erf.tke_min         = 0.0

# INITIAL STATE: uniform density, theta and wind, (rho KE) = 0.1 on level 1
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
