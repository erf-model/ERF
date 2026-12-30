# Moisture tags (erf.moisture_tags) with evaporation from the surface: a sheared boundary
# layer over a surface that evaporates at a fixed rate (MOST surface layer with
# erf.most.surf_moist_flux), MoistNoCondensation, Smagorinsky. The surface layer's vapor
# flux reaches the tags.
#
# Tags: "init" labels all the water at the start, "sfc" the water evaporated from the whole
# surface. Together they label all the water.
erf.prob_name = "ABL"

max_step  = 40
stop_time = 1.0e10

amrex.fpe_trap_invalid = 1

erf.deterministic_ic_pert = 1
erf.random_seed = 1024

geometry.prob_extent = 640.0 640.0 320.0
amr.n_cell           = 16    16    16
amr.max_grid_size    = 8 8 16
geometry.is_periodic = 1 1 0

zlo.type = "surface_layer"
zhi.type = "SlipWall"

# One surface layer, at zlo: its inputs take the unqualified erf.most prefix
erf.most.pot_surf_temp = 289.5
erf.most.surf_moist_flux = 2.0e-4
erf.most.z0            = 0.1
erf.most.zref          = 10.0

erf.fixed_dt = 0.125

erf.sum_interval   = 1
erf.v              = 1
amr.v              = 1

amr.max_level       = 0

erf.check_file      = chk
erf.check_int       = -1

erf.plot_file_1     = plt
erf.plot_int_1      = 40
erf.plot_vars_1     = density x_velocity z_velocity theta qv tr_qv_init tr_qv_sfc

erf.use_gravity          = true
erf.use_coriolis         = false

erf.moistscal_horiz_adv_type = "WENO5"
erf.moistscal_vert_adv_type  = "WENO5"

erf.les_type        = "Smagorinsky"
erf.Cs              = 0.17
erf.pbl_type        = "None"
erf.molec_diff_type = "None"

erf.moisture_model  = MoistNoCondensation

erf.init_type           = "input_sounding"
erf.input_sounding_file = "input_sounding"

erf.moisture_tags.names = init sfc
erf.moisture_tags.init.initial = true
erf.moisture_tags.sfc.surface = all

prob.rho_0 = 1.2
prob.T_0   = 289.5
prob.U_0   = 5.0
prob.V_0   = 0.0
prob.W_0   = 0.0
prob.T_0_Pert_Mag = 0.2
prob.U_0_Pert_Mag = 0.5
prob.V_0_Pert_Mag = 0.5
prob.pert_ref_height = 160.0
