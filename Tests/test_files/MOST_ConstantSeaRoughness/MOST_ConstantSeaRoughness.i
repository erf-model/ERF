# Motivation: erf.most.roughness_type_sea = constant was accepted when read, but the surface
# layer's sea fluxes had no branch for it and stopped at the first step ("Unknown value for
# rough_type_sea"). With the fix a water column keeps erf.most.z0 and takes the fluxes of
# the land formulas. The legs (Tests/CTestList.cmake) run all-water (erf.is_land = 0) with a
# prescribed heat flux, a prescribed surface temperature and no flux (adiabatic), and
# check_sea_roughness.py checks that z0 stays erf.most.z0 in every column and that the run
# equals, bit for bit, the same run over land (erf.is_land = 1).
max_step = 3
geometry.prob_extent =  40   40  1000
amr.n_cell           =   4    4    51
geometry.is_periodic = 1 1 0
amr.max_level       = 0

zlo.type        = "surface_layer"
zhi.type        = "SlipWall"
erf.surface_layer.flux_type = "moeng"
erf.most.z0     = 0.1
erf.most.zref   = 10.0
erf.is_land     = 0
erf.most.roughness_type_sea = constant

erf.prob_name = "ABL"
erf.init_type          = "input_sounding"
erf.input_sounding_file = "input_sounding"
erf.fixed_mri_dt_ratio = 6
erf.fixed_dt = 10.0
erf.fixed_dt_cfl_limit = false

erf.check_int       = -1
erf.plot_file_1     = plt
erf.plot_int_1      = 3
erf.plot_vars_1     = density x_velocity y_velocity z_velocity theta
erf.plot2d_file_1   = plt2d
erf.plot2d_int_1    = 3
erf.plot2d_vars_1   = z0 u_star t_star

erf.moisture_model = None
erf.use_gravity  = true
erf.use_coriolis = false
erf.molec_diff_type = "None"
erf.les_type        = "None"
erf.pbl_type        = "MYNN25"
prob.KE_0            = 0.4
prob.KE_decay_height = 250.
prob.KE_decay_order  = 3
