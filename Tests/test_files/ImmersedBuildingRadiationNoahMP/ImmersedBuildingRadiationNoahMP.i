# A two-cell (62.5 m) height-map wall casts a fixed-sun shadow through RRTMGP into Noah-MP.
erf.prob_name = ABL
max_step = 2
stop_time = 100.0
amrex.fpe_trap_invalid = 0

geometry.prob_extent = 1000 1000 1000
amr.n_cell = 4 4 32
amr.max_level = 0
geometry.is_periodic = 1 1 0

erf.terrain_type = None
erf.buildings_type = ImmersedForcing
erf.buildings_fc_factories = false
erf.buildings_file_name = building_heights_4x4.txt
eb2.geometry = terrain
erf.if_building_shading = true
erf.shadlen = 800

zlo.type = surface_layer
zhi.type = SlipWall
erf.most.z0 = 0.1
erf.most.zref = 20.0
erf.fixed_dt = 1.0
erf.v = 1
erf.init_type = input_sounding
erf.sounding_type = Ideal
erf.input_sounding_file = input_sounding
erf.use_gravity = true
erf.les_type = Smagorinsky
erf.Cs = 0.16
erf.pbl_type = None
erf.molec_diff_type = None
erf.moisture_model = Kessler
erf.land_surface_model = NOAHMP

start_datetime = "2024-08-05 18:00:00"
erf.radiation_model = RRTMGP
erf.rad_t_sfc = 300.0
erf.rad_cons_lat = 40.0
erf.rad_cons_lon = -100.0
erf.rad_freq_in_steps = 1
erf.rad_do_subcol_sampling = false
erf.rrtmgp_file_path = radiation_data
erf.rrtmgp_coeffs_sw = rrtmgp-data-sw-g224-2018-12-04.nc
erf.rrtmgp_coeffs_lw = rrtmgp-data-lw-g256-2018-12-04.nc
erf.rrtmgp_cloud_optics_sw = rrtmgp-cloud-optics-coeffs-sw.nc
erf.rrtmgp_cloud_optics_lw = rrtmgp-cloud-optics-coeffs-lw.nc
erf.co2vmr = 0.00042
erf.o3vmr = 3.0e-8
erf.n2ovmr = 3.2e-7
erf.covmr = 1.5e-7
erf.ch4vmr = 1.7e-6
erf.o2vmr = 0.209
erf.n2vmr = 0.7906
erf.fixed_solar_zenith_angle = 0.1
erf.fixed_solar_azimuth_angle = 90

erf.check_int = -1
erf.plot2d_file_1 = surface
erf.plot2d_int_1 = 2
erf.plot2d_vars_1 = building_heights building_shadow surface_direct_factor surface_sw_flux_dn sw_flux_dn sav
