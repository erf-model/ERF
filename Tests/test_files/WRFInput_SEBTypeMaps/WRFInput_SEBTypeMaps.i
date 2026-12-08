# Motivation: the moisture coupling of the two-stream force-restore balance used the
# parameters of one soil category (erf.radiation.seb_soil_type) and one land-use category
# (erf.radiation.seb_vegetation_type) for the ground of every column. With
# erf.radiation.seb_soil_type_from_file and erf.radiation.seb_vegetation_type_from_file a
# land column takes those of the ISLTYP and IVGTYP of the wrfinput file. make_wrfinput.py
# writes a different pair of categories in neighboring columns, every category but water
# soil (14) on land; the deck's two categories, 6 and 10, stand for the rest. check_types.py
# recomputes every column of the moisture fields in the 2D plotfiles from Noah-MP's tables.
max_step = 1
start_datetime = "2026-07-01 18:00:00"
geometry.prob_extent = 12000.0 8000.0 800.0
amr.n_cell = 12 8 8
geometry.is_periodic = 0 0 0
amr.max_level = 0
amr.max_grid_size = 8

xlo.type = "Outflow"
xhi.type = "Outflow"
ylo.type = "Outflow"
yhi.type = "Outflow"
zlo.type = "surface_layer"
zhi.type = "SlipWall"
erf.most.zref = 50.0
# The surface layer forms its moisture flux from a surface mixing ratio; over land the
# balance replaces it (seb_surface_layer_uses_moisture)
erf.most.surf_moist = 0.01

erf.prob_name = "WPS"
erf.init_type = "WRFInput"
erf.nc_init_file_0 = "wrfinput_d01"
erf.nc_low_file = "wrflowinp_d01"
erf.use_real_bcs = false
erf.terrain_type = StaticFittedMesh
erf.terrain_reconstruction = average
erf.rebalance_wrf_input = false
erf.moisture_model = MoistNoCondensation
erf.pbl_type = MRF
erf.les_type = None
erf.fixed_dt = 1.0
erf.check_int = -1
erf.plot_int_1 = -1

# The moisture of the ground of every column, what it is formed from, and the latent heat
# flux, at the start and after the step; and the roughness length of the surface layer
# (erf.most.roughness_type_land = vegetation_table)
erf.plot2d_file_1 = plt2d
erf.plot2d_int_1 = 1
erf.plot2d_vars_1 = seb_soil_factor seb_veg_fraction seb_canopy_resistance seb_soil_resistance seb_ground_rh seb_canopy_hs seb_q_sfc seb_t_sfc seb_sw_net seb_albedo seb_lh z0

# The force-restore balance coupled with the surface layer, without a land model. The
# cosine of the solar zenith angle is 0.5
erf.radiation_model = "TwoStream"
erf.radiation.sw_enabled = true
erf.radiation.lw_enabled = true
erf.fixed_solar_zenith_angle = 0.5
erf.rad_t_sfc = 300.0
erf.radiation.seb_enable = true
erf.radiation.seb_prognostic_enable = true
erf.radiation.seb_use_radiation_fluxes = true
erf.radiation.seb_turbulent_flux_source = surface_layer
erf.radiation.seb_surface_layer_uses_skin = true
erf.radiation.seb_surface_layer_uses_moisture = true
# A water content below the porosity and above the wilting point of every land category
erf.radiation.seb_q_sfc_default = 0.18
erf.radiation.seb_q_deep_default = 0.18
erf.radiation.seb_soil_type = 6
erf.radiation.seb_vegetation_type = 10
erf.radiation.seb_vegetation_fraction = 0.75
erf.radiation.seb_leaf_area_index = 2.0

# What this case tests
erf.radiation.seb_soil_type_from_file = true
erf.radiation.seb_vegetation_type_from_file = true
