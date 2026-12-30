# Two-way coupling of levels of which only the coarser one carries (rho KE): Deardorff on level 0
# under Smagorinsky2D on level 1, uniform wind.  Nothing produces KE and it is uniform, so on level 0
# it decays the same everywhere, to 0.0693 at step 200 (the value with Deardorff on both levels).
# (rho KE) of level 1 stays at its initial zero: averaged down onto level 0, and with the reflux of
# level 0's own flux, it made the maximum grow to 0.76.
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
erf.les_type        = "Deardorff" "Smagorinsky2D"
erf.Cs              = 0.25
erf.Ck              = 0.1
erf.Ce              = 0.93
erf.theta_ref       = 290.0
erf.mix_isotropic   = false
erf.tke_min         = 0.0

# INITIAL STATE: uniform density, theta and wind, (rho KE) = 0.1 on level 0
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
