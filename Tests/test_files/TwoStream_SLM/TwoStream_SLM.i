# Short end-to-end regression for TwoStream radiation coupled to SLM. The
# second sweep consumes the SLM albedos produced after the first sweep's
# direct/diffuse VIS/NIR forcing.
erf.prob_name = "ABL"

max_step  = 2
stop_time = 10.0

geometry.prob_lo     =   0.   0.   0.
geometry.prob_hi     = 400. 400. 400.
amr.n_cell           =   4    4   16
amr.max_grid_size_z  = 32
amr.max_level        = 0
geometry.is_periodic = 1 1 0

zlo.type = "surface_layer"
zhi.type = "SlipWall"

erf.surface_layer.flux_type = "moeng"
erf.most.z0   = 0.1
erf.most.zref = 12.5

erf.moisture_model     = "Kessler"
erf.land_surface_model = "SLM"

slm.nsoil     = 4
slm.soil_dz   = 0.05 0.10 0.30 0.55
slm.landtype0 = 10
slm.LAI0      = 2.0
slm.clay0     = 13.0
slm.sand0     = 17.0
slm.sw0       = 0.60 0.65 0.70 0.80
slm.st0       = 300.0 299.8 299.5 299.0
slm.relax_hgt = 0.0 0.0 0.0 1.0
slm.soiltnudging = false
slm.soilwnudging = false
slm.tabs_s   = 0.0
slm.t00      = 300.0
slm.z0_soil  = 0.0387
slm.mws_mx0  = 50.0
slm.Rc_max   = 5000.0
slm.T_opt    = 298.0

erf.radiation_model = "TwoStream"
erf.radiation.sw_enabled = true
erf.radiation.lw_enabled = true
erf.radiation.tau_per_layer = 0.0125
erf.radiation.tau_lw_per_layer = 0.25
erf.radiation.sw_visible_fraction = 0.4
erf.fixed_solar_zenith_angle = 0.5
erf.fixed_total_solar_irradiance = 1361.0
erf.rad_t_sfc = 300.0
erf.radiation.diag_csv_enable = false
erf.radiation.diag_stdout_enable = false

erf.fixed_dt    = 0.5
erf.use_gravity = true
erf.les_type = "Smagorinsky"
erf.Cs = 0.1
erf.pbl_type = "None"
erf.molec_diff_type = "None"

erf.init_type = "input_sounding"
erf.sounding_type = "Ideal"
erf.input_sounding_file = "input_sounding"

erf.check_int = -1
erf.plot_file_1 = "plt"
erf.plot_int_1 = 2
erf.plot_vars_1 = density theta qsrc_sw qsrc_lw
erf.plot_lsm = true

erf.v = 1
amr.v = 1
