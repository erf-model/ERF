# RRTMGP_SEBTerrainShading: the deck of TwoStream_SEBTerrainShading with RRTMGP (its AMReX
# backend) as the ground's radiation, every step. Run by RunTwoStreamSEBTerrainShading.cmake
# in NetCDF builds only.
#
# From the TwoStream deck:
# A ridge along y (terrain.txt, make_terrain.py: 100 m high, e-folding half-width 150 m) under
# a fixed sun from the east, 69.5 deg from the zenith. The east slope faces the sun (direct
# factor above 1), the steep part of the west slope faces away from it, and the ridge casts a
# shadow on the ground west of it (factor 0). Run by RunTwoStreamSEBTerrainShading.cmake with
# and without the two inputs; check_two_stream_seb_terrain_shading.py compares the two.
erf.prob_name = "ABL"
max_step = 3
stop_time = 1.0e6
amrex.fpe_trap_invalid = 0

geometry.prob_lo     = 0.0 0.0 0.0
geometry.prob_hi     = 800.0 200.0 800.0
amr.n_cell           = 16 4 16
amr.blocking_factor  = 2
amr.max_grid_size    = 8 4 16   # two boxes along the ridge's cross-section
geometry.is_periodic = 1 1 0

erf.terrain_type      = StaticFittedMesh
erf.terrain_file_name = "terrain.txt"

zlo.type = "surface_layer"
erf.most.z0        = 0.1
erf.most.zref      = 25.0
erf.most.pot_surf_temp = 301.5
erf.most.surf_moist = 0.0095
zhi.type = "SlipWall"
zhi.theta_grad = 0.003

erf.fixed_dt = 1.0
erf.fixed_dt_cfl_limit = false
erf.v = 0
amr.v = 0
amr.max_level = 0
erf.check_int = -1
erf.plot_file_1 = plt
erf.plot_int_1 = -1
erf.plot2d_file_1 = plt2d
erf.plot2d_int_1 = 1
erf.plot2d_vars_1 = seb_t_sfc seb_sw_net seb_sw_down seb_albedo

erf.use_gravity = true
erf.molec_diff_type = "None"
erf.les_type = "None"
erf.pbl_type = "MRF"
erf.theta_ref = 300.0
erf.moisture_model = "Kessler"
erf.init_type = "input_sounding"
erf.sounding_type = Ideal
erf.input_sounding_file = "input_sounding"
erf.use_coriolis = false
erf.abl_driver_type = "None"

start_datetime = "2024-08-05 18:00:00"
erf.radiation_model = RRTMGP
erf.rrtmgp_backend = amrex
erf.rad_t_sfc = 299.0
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
erf.fixed_solar_zenith_angle = 0.35   # as the TwoStream deck
erf.fixed_solar_azimuth_angle = 90.0
erf.radiation.surface_albedo_sw = 0.2
erf.radiation.surface_emissivity_lw = 0.9

erf.radiation.seb_enable = true
erf.radiation.seb_surface_layer_uses_skin = true
erf.radiation.seb_prognostic_enable = true
erf.radiation.seb_use_radiation_fluxes = true
erf.radiation.seb_turbulent_flux_source = surface_layer
erf.radiation.seb_t_deep_default = 300.0

erf.shadlen = 2000.0
