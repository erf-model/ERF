# ------------------  INPUTS TO MAIN PROGRAM  -------------------
# Exec/RegTests/SineMassFlux/inputs_Kessler (moist, with custom w subsidence and an Outflow top),
# without acoustic substepping or the vertical implicit solve, so that its grids can be split
# in z.  Its answer must not depend on how the columns are split.
erf.prob_name = "SinusoidalMassFlux"

max_step  = 20
stop_time = 3600

amrex.fpe_trap_invalid = 1

fabarray.mfiter_tile_size = 1024 1024 1024

# PROBLEM SIZE & GEOMETRY
geometry.prob_lo     =  0.   0.    0.
geometry.prob_hi     =  400. 400. 3260.
amr.n_cell           =  4    4    50      # dx=dy=100m

geometry.is_periodic = 1 1 0

zlo.type = "Outflow"
zhi.type = "Outflow"

# Let the grids be split in z
amr.no_box_split_dir = -1

# TIME STEP CONTROL
erf.timestepping_type = RK3_NoSubstepping
erf.vert_implicit_fac = 0 0 0
erf.fixed_dt          = 0.15

# DIAGNOSTICS & VERBOSITY
erf.v              = 1       # verbosity in ERF.cpp
amr.v              = 1       # verbosity in Amr.cpp

# REFINEMENT / REGRIDDING
amr.max_level       = 0       # maximum level number allowed

# CHECKPOINT FILES
erf.check_int       = -1

# PLOTFILES
erf.plot_file_1     = plt     # prefix of plotfile name
erf.plot_int_1      = 20      # number of timesteps between plotfiles
erf.plot_vars_1     = density rhotheta x_velocity y_velocity z_velocity theta qt qp qv qc

# SOLVER CHOICE
erf.use_gravity = true
erf.use_coriolis    = false

erf.dycore_horiz_adv_type    = Upwind_3rd
erf.dycore_vert_adv_type     = Upwind_3rd
erf.dryscal_horiz_adv_type   = Upwind_3rd
erf.dryscal_vert_adv_type    = Upwind_3rd
erf.moistscal_horiz_adv_type = WENO5
erf.moistscal_vert_adv_type  = WENO5

erf.moisture_model  = "Kessler"
erf.buoyancy_type   = 2

erf.molec_diff_type = "None"
erf.les_type        = "Smagorinsky"
erf.Cs              = 0.17
erf.Pr_t      = 0.33333333333333
erf.Sc_t      = 0.33333333333333

# INITIALIZATION
erf.init_type = "input_sounding"

# FORCING
erf.add_custom_rhotheta_forcing        = true
erf.add_custom_moisture_forcing        = true
erf.add_custom_geostrophic_profile     = true
erf.add_custom_w_subsidence            = true
erf.custom_forcing_uses_primitive_vars = true

# PROBLEM PARAMETERS
prob.U_0_Pert_Mag = 0.0
prob.V_0_Pert_Mag = 0.0
prob.W_0_Pert_Mag = 0.0
prob.pert_ref_height = 1600.0
prob.T_0_Pert_Mag    = 0.0
prob.qv_0_Pert_Mag   = 0.0

prob.advection_heating_rate   = 0.0
prob.source_cutoff            = 1500.0
prob.source_cutoff_transition = 1500.0

prob.advection_moisture_rate           = 0.0
prob.moisture_source_cutoff            = 300.0
prob.moisture_source_cutoff_transition = 200.0

prob.custom_TKE      = true
