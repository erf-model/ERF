# Native SHOC on level 0, a Deardorff LES level nested over the lower half of the column
# (erf-model/ERF#5589).  SHOC owns the vertical mixing on level 0, so that level has no
# implicit vertical diffusion; level 1 keeps it, in every RK stage.  The test
# runs the paths only such a hierarchy reaches: the fine implicit solves closed at the
# coarse/fine boundary with data from a level that solves nothing implicitly, and the implicit
# vertical fluxes of (rho theta), KE and moisture refluxed onto that level through the top of
# the patch.
erf.prob_name = "ABL"
erf.init_type = "input_sounding"
erf.sounding_type = Ideal
erf.input_sounding_file = "input_sounding_stable_clear"
erf.moisture_model = SatAdj

stop_time = 20.0
max_step = 20
erf.fixed_dt = 1.0
erf.fixed_dt_cfl_limit = false  # keep the fixed dt the test was set up with (erf-model/ERF#5238)
erf.fixed_mri_dt_ratio = 2
erf.fix_random_seed = 1

geometry.prob_extent = 400.0 400.0 480.0
amr.n_cell = 4 4 48
amr.max_grid_size = 64
fabarray.mfiter_tile_size = 1024 1024 1024
geometry.is_periodic = 1 1 0
zlo.type = "surface_layer"
zhi.type = "SlipWall"

# REFINEMENT: the patch stops below the domain top, so its top is a coarse/fine face
amr.max_level = 1
amr.ref_ratio = 2
erf.refinement_indicators = box1
erf.box1.max_level = 1
erf.box1.in_box_lo = 0.   0.   0.
erf.box1.in_box_hi = 400. 400. 240.
erf.coupling_type  = "TwoWay"

erf.surface_layer.flux_type = "custom"
erf.most.ustar = 0.30
erf.most.tstar = 0.02
erf.most.qstar = -0.00005
erf.most.z0 = 0.10
erf.most.zref = 10.0

erf.molec_diff_type = "None"
erf.rans_type = "None"
erf.les_type = "Smagorinsky2D" "Deardorff"
erf.pbl_type = "NATIVE_SHOC"   "None"
erf.Cs = 0.4
erf.mix_isotropic = false
erf.use_Ri_correction = true

erf.shoc.transport_mode = state_update
erf.shoc.momentum_transport = state_update

# Implicit vertical diffusion in every stage, so the refluxed (last) stage solves too
erf.vert_implicit_fac = 1
erf.use_gravity = true

erf.plot_file_1 = plt
erf.plot_int_1 = 20
erf.plot_vars_1 = density theta qv qc rhoKE x_velocity y_velocity z_velocity

amrex.fpe_trap_invalid = 1
erf.v = 0
amr.v = 0
