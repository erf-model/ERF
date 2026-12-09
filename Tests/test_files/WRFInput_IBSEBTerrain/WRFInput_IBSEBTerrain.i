# A generated WRFInput on ground z = 2 (i + 1/2) m, with one immersed building.
# With the sun overhead, its footprint is the only possible ground shadow.  Starting
# every ray at the level's lowest ground instead shades nearly every uphill column.
max_step = 0
start_datetime = "2026-01-01 00:00:00"
geometry.prob_extent = 120.0 80.0 160.0
amr.n_cell = 12 8 8
geometry.is_periodic = 0 0 0
amr.max_level = 0
amr.max_grid_size = 6

xlo.type = "Outflow"
xhi.type = "Outflow"
ylo.type = "Outflow"
yhi.type = "Outflow"
zlo.type = "SlipWall"
zhi.type = "SlipWall"

erf.prob_name = "WPS"
erf.init_type = "WRFInput"
erf.nc_init_file_0 = "wrfinput_d01"
erf.use_real_bcs = false
erf.terrain_type = StaticFittedMesh
erf.avg_grid_faces_to_nodes = true
erf.rebalance_wrf_input = false
erf.moisture_model = MoistNoCondensation
erf.pbl_type = None
erf.les_type = None
erf.fixed_dt = 0.1
erf.check_int = -1

erf.buildings_type = ImmersedForcing
erf.buildings_file_name = "building.txt"
erf.immersed_forcing_substep = true
erf.if_use_most = false

erf.ibseb.enable = true
erf.ibseb.prognostic = false
erf.ibseb.csv_int = -1
erf.ibseb.T_skin_init = 300.0
erf.ibseb.T_interior = 293.0
erf.ibseb.n_slab_layers = 2
erf.ibseb.view_n_az = 4
erf.ibseb.view_n_el = 2
erf.ibseb.radiation = "two_stream"
erf.ibseb.sun_mode = "fixed"
erf.ibseb.sun_zenith_deg = 0.0
erf.ibseb.sun_azimuth_deg = 0.0

erf.radiation_model = "TwoStream"
erf.fixed_solar_zenith_angle = 1.0
erf.fixed_total_solar_irradiance = 1000.0
erf.rad_t_sfc = 300.0
erf.radiation.tau_per_layer = 0.0
erf.radiation.tau_lw_per_layer = 0.0
erf.radiation.surface_albedo_sw = 0.2
erf.radiation.surface_emissivity_lw = 0.95
erf.radiation.seb_prognostic_enable = true
erf.radiation.seb_use_radiation_fluxes = true

erf.plot_file_1 = plt
erf.plot_int_1 = 1
erf.plot_vars_1 = terrain_IB_mask z_phys
erf.plot2d_file_1 = plt2d
erf.plot2d_int_1 = 1
erf.plot2d_vars_1 = ibseb_ground_shadow
