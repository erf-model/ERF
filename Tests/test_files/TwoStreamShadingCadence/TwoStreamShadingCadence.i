# Short moving-sun fixture for comparing every-sweep shadow searches with the
# default 60 s cache.  The test runner may override max_step for a longer
# benchmark without changing this CI-sized deck.
erf.prob_name = ABL
max_step = 3
stop_time = 1.0e6
amrex.fpe_trap_invalid = 0

geometry.prob_lo = 0 0 0
geometry.prob_hi = 320 320 1600
amr.n_cell = 32 32 32
amr.max_grid_size = 16
geometry.is_periodic = 1 1 0
amr.max_level = 0

erf.terrain_type = None
erf.buildings_type = ImmersedForcing
erf.buildings_file_name = building_heights.txt
eb2.geometry = terrain
erf.if_building_shading = true
erf.topo_shading = false
erf.slope_rad = false

zlo.type = surface_layer
zhi.type = SlipWall
erf.surface_layer.flux_type = custom
erf.most.z0 = 0.1
erf.most.zref = 25.0
erf.most.ustar = 0.1
erf.most.tstar = 0.0
erf.most.qstar = 0.0

erf.moisture_model = Kessler
erf.land_surface_model = SLM
slm.nsoil = 4
slm.soil_dz = 0.05 0.10 0.30 0.55
slm.landtype0 = 10
slm.LAI0 = 2.0
slm.clay0 = 13.0
slm.sand0 = 17.0
slm.sw0 = 0.60 0.65 0.70 0.80
slm.st0 = 300.0 299.8 299.5 299.0
slm.relax_hgt = 0.0 0.0 0.0 1.0
slm.soiltnudging = true
slm.soilwnudging = true
slm.tausoil = 86400.0
slm.tabs_s = 0.0
slm.t00 = 300.0
slm.z0_soil = 0.0387
slm.mws_mx0 = 50.0
slm.Rc_max = 5000.0
slm.T_opt = 298.0

erf.init_type = input_sounding
erf.input_sounding_file = input_sounding
erf.use_gravity = true
erf.fixed_dt = 0.5
erf.les_type = Smagorinsky
erf.Cs = 0.1
erf.molec_diff_type = None

# Leave the zenith cosine unset so TwoStream follows this astronomical sun.
start_datetime = "2024-08-05 18:00:00"
erf.radiation_model = TwoStream
erf.rad_t_sfc = 300.0
erf.rad_cons_lat = 40.0
erf.rad_cons_lon = -100.0

erf.check_int = -1
erf.plot_file_1 = plt
erf.plot_int_1 = 1
erf.plot_vars_1 = density theta qv qsrc_sw qsrc_lw
erf.plot_lsm = true
erf.plot2d_file_2 = building
erf.plot2d_int_2 = 1
erf.plot2d_vars_2 = building_heights building_shadow building_direct_factor surface_direct_factor unshaded_sw_flux_dn building_sw_flux_dn surface_sw_flux_dn
