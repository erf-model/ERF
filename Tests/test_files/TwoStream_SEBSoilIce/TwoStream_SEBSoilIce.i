# ------------------  INPUTS TO MAIN PROGRAM  -------------------
# Regression motivation:
# erf.radiation.seb_soil_freezing_enable lets the water of the two-stream
# force-restore soil freeze and melt, with its latent heat in the surface and
# deep temperatures (Source/LandSurfaceModel/ForceRestore/ERF_ForceRestoreSoilIce.H),
# after Boone, Masson, Meyers and Noilhan (2000, J. Appl. Meteor. 39,
# 1544-1569), Sec. 3a. The deck is bare ground; the legs of the test add
# warm soil with ice, snow and a vegetation type.
#
# Tests/RunTwoStreamSEBSoilIce.cmake runs this deck in several legs and
# check_two_stream_seb_soil_ice.py (this folder) checks them against the
# paper's closed forms; README.md lists the legs and the checks.
#
# The column is the TwoStream_SEBSurfaceLayerFluxes one: Kessler, a fixed sun
# and surface-layer fluxes. The skin starts at 265 K and the deep soil at
# 268 K, both below the freezing point, so the soil water freezes.

erf.prob_name = "ABL"

max_step = 10
stop_time = 1.0e6
amrex.fpe_trap_invalid = 0

geometry.prob_extent = 400 400 800
amr.n_cell           = 4 4 16
geometry.is_periodic = 1 1 0

zlo.type = "surface_layer"
erf.most.z0        = 0.1
erf.most.zref      = 25.0
erf.most.pot_surf_temp = 301.5     # warmer than the air: H > 0
erf.most.surf_moist = 0.0095   # moister than the air: LE > 0
zhi.type = "SlipWall"
zhi.theta_grad = 0.003

erf.fixed_dt = 1.0
erf.fixed_dt_cfl_limit = false  # keep the fixed dt the test was set up with (erf-model/ERF#5238)
erf.v = 0
amr.v = 0
amr.max_level = 0

erf.check_int = -1
erf.plot_file_1 = plt
erf.plot_int_1 = -1
erf.plot2d_file_1 = plt2d
erf.plot2d_int_1 = 1
erf.plot2d_vars_1 = seb_t_sfc seb_q_sfc seb_lh seb_sw_net seb_ground_heat_flux seb_t_deep seb_q_deep seb_soil_ice_sfc seb_soil_ice_deep seb_soil_freeze_sfc_total seb_soil_melt_sfc_total seb_soil_freeze_deep_total seb_soil_melt_deep_total seb_rain_total seb_runoff_total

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

# RADIATION - TwoStream, SW + LW, clear sky, fixed sun
erf.radiation_model = "TwoStream"
erf.radiation.sw_enabled = true
erf.radiation.lw_enabled = true
erf.radiation.tau_per_layer = 0.00625
erf.radiation.tau_lw_per_layer = 1.0
erf.fixed_solar_zenith_angle = 0.5    # cos(60 deg)
erf.fixed_total_solar_irradiance = 1361.0
erf.rad_t_sfc = 265.0    # the skin's starting temperature [K]
erf.radiation.v = 0

# The prognostic surface energy balance, driven by the sweep's own surface
# fluxes and the surface layer's H and LE.
erf.radiation.seb_enable = true
erf.radiation.seb_prognostic_enable = true
erf.radiation.seb_use_radiation_fluxes = true
erf.radiation.seb_turbulent_flux_source = surface_layer
erf.radiation.seb_t_deep_default = 268.0
erf.radiation.seb_q_sfc_default = 0.30
erf.radiation.seb_q_deep_default = 0.30
erf.radiation.seb_surface_heat_capacity = 2.0e4

# The force-restore hydrology with the deep reservoir: the deep ice takes its
# water from it and its latent heat changes the deep temperature.
erf.radiation.seb_precipitation_source = microphysics
erf.radiation.seb_soil_porosity = 0.45
erf.radiation.seb_deep_prognostic_enable = true

# The soil ice under test (Boone et al. 2000). No ice at the start.
erf.radiation.seb_soil_freezing_enable = true
erf.radiation.seb_soil_ice_sfc_default = 0.0
erf.radiation.seb_soil_ice_deep_default = 0.0
