# RRTMGP (its AMReX backend) drives the force-restore ground (erf.radiation.seb_enable).
# RRTMGP runs every third step; between its calls the ground holds the shortwave and
# longwave that reached it, and forms its net radiation at every step with its current
# albedo, emissivity and skin. Tests/check_rrtmgp_seb_held_down.py checks those closed
# forms, RRTMGP's own net fluxes at each call, and a restart between two calls.
max_step = 7
stop_time = 1.0e6

geometry.prob_lo = 0 0 0
geometry.prob_hi = 400 400 16000
amr.n_cell = 8 8 32
amr.max_grid_size = 4 8 32
amr.blocking_factor = 1
geometry.is_periodic = 1 1 0
amr.max_level = 0

zlo.type = surface_layer
zhi.type = SlipWall
erf.surface_layer.flux_type = moeng
erf.most.z0 = 0.1
erf.most.zref = 250.0
erf.most.pot_surf_temp = 300.0

erf.moisture_model = Kessler
erf.init_type = input_sounding
erf.input_sounding_file = input_sounding
erf.use_gravity = true
erf.fixed_dt = 0.1
erf.les_type = Smagorinsky
erf.Cs = 0.1
erf.molec_diff_type = None

# RRTMGP, AMReX backend, every third step
start_datetime = "2024-08-05 18:00:00"
erf.radiation_model = RRTMGP
erf.rrtmgp_backend = amrex
erf.rad_t_sfc = 300.0
erf.rad_cons_lat = 40.0
erf.rad_cons_lon = -100.0
erf.rad_freq_in_steps = 3
erf.rad_do_subcol_sampling = false
erf.rad_write_fluxes = true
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
erf.fixed_solar_zenith_angle = 0.5
erf.fixed_solar_azimuth_angle = 90

# The force-restore ground under test. A small heat capacity moves the skin by about
# 0.5 K a step, so the net longwave changes between two RRTMGP calls and RRTMGP's
# longwave up at its later calls tells the ground's skin from erf.rad_t_sfc.
erf.radiation.seb_enable = true
erf.radiation.seb_prognostic_enable = true
erf.radiation.seb_use_radiation_fluxes = true
erf.radiation.seb_surface_layer_uses_skin = true
erf.radiation.seb_surface_heat_capacity = 50.0
erf.radiation.surface_albedo_sw = 0.2
erf.radiation.surface_emissivity_lw = 0.9

erf.check_int = -1
erf.plot_file_1 = plt
erf.plot_int_1 = 1
erf.plot_vars_1 = density theta qv qsrc_sw qsrc_lw
erf.plot2d_file_1 = sfc
erf.plot2d_int_1 = 1
erf.plot2d_vars_1 = seb_t_sfc seb_sw_net seb_lw_net seb_sw_down seb_lw_down seb_albedo seb_emissivity t_surf
