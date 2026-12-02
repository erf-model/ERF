# ------------------  INPUTS TO MAIN PROGRAM  -------------------
# Regression motivation:
# TwoStream_PrognosticSEBShallowNest with the zlo surface layer coupled both ways to
# the surface energy balance (erf.radiation.seb_surface_layer_uses_skin = true).
#
# A shallow nest on the ground runs its own ground balance (ERF::seb_balance_runs),
# so ERF::set_surface_layer_skin hands its skin to the nest's surface layer, as on
# level 0. Before erf-model/ERF#5431 the nest evolved no skin, and its surface layer
# kept erf.most.pot_surf_temp.
#
# Level 1 covers half of the domain in x and k = 0..7 of the 32-cell column (a
# shallow nest whose boxes start on the ground), as in the uncoupled case. The
# problem is horizontally uniform. The checker asserts, on the last output:
#   1. (--skin-to-surface-layer) on every level-1 cell and every uncovered level-0
#      cell, the surface layer's t_surf is the skin of the output before, as a
#      potential temperature: t_surf(n) = T_s(n-1) (p0 / p_sfc(n-1))^(R_d/c_p);
#   2. (--nest-like-uncovered) every level-1 skin cell matches the uncovered level-0
#      skin to 1 % of its change from erf.rad_t_sfc, and every covered level-0 cell
#      is the mean of its level-1 cells.
# The skin starts at 299 K, away from the surface layer's 301.5 K, and the surface
# pressure is 950 hPa, so the potential-temperature factor is 1.5 %. A nest surface
# layer that keeps its own temperature misses assertion 1 by about 1.9 K (6e-3
# relative, against a 1e-6 tolerance).
#
# Outputs every step and no subcycling (erf.dt_ref_ratio = 1): with two fine substeps
# per coarse step the nest's t_surf at an output would come from the skin of the
# last fine substep, which no output holds.

erf.prob_name = "ABL"

max_step = 6
stop_time = 10.0
amrex.fpe_trap_invalid = 0

geometry.prob_extent = 1024 1024 1024
amr.n_cell           = 4 4 32
amr.max_grid_size_z = 128
geometry.is_periodic = 1 1 0

zlo.type = "surface_layer"
erf.most.z0        = 0.1
erf.most.zref      = 16.0          # the lowest cell center (dz = 32 m)
# Must equal SEB_MOST_SURF_TEMP of this test in Tests/CTestList.cmake (configure stops if not).
erf.most.pot_surf_temp = 301.5     # warmer than the air: H > 0 (the skin, as theta ~303.4 K, is warmer still)
zhi.type = "SlipWall"
zhi.theta_grad = 0.003

erf.fixed_dt = 0.4    # the nest takes this step too (no subcycling): CFL number 0.73 as ERF reports it, under its 0.8 limit
erf.sum_interval = 1
erf.v = 1
amr.v = 1
amr.max_level = 1
amr.ref_ratio_vect = 2 2 1
amr.n_error_buf = 0
# Fine grids that start and stop on coarse-cell boundaries, so the checker can tell
# covered coarse cells from uncovered ones.
amr.blocking_factor = 2
erf.dt_ref_ratio = 1

# A fixed box over half of the domain in x and the lowest 256 m (k = 0..7) in z: the
# z bound makes level 1 a shallow nest. Do not drop it -- if level 1 spans z it
# sweeps for itself and this case tests the full-z path instead.
erf.refinement_indicators = shallow
erf.shallow.max_level = 1
erf.shallow.in_box_lo = 0.0 0.0 0.0
erf.shallow.in_box_hi = 512.0 1024.0 256.0

erf.check_file = chk
erf.check_int = -1

erf.plot_file_1 = plt
erf.plot_int_1 = 6
erf.plot_vars_1 = density theta qsrc_sw qsrc_lw

erf.plot2d_file_1 = plt2d
erf.plot2d_int_1 = 1
# sensible_heat_flux is not checked; it is written to diagnose a failure (H ~ 186 W/m^2 here).
erf.plot2d_vars_1 = seb_t_sfc t_surf surf_pres sensible_heat_flux

erf.use_gravity = true
erf.molec_diff_type = "None"
# A closure gives the surface layer its flux field. Not a PBL scheme: those need
# refinement boxes that span z to find the boundary-layer height.
erf.les_type = "Smagorinsky"
erf.Cs = 0.1
erf.pbl_type = "None"
erf.theta_ref = 300.0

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
erf.fixed_solar_zenith_angle = 0.5    # cos(60 deg): the cosine, as RRTMGP takes it
erf.fixed_total_solar_irradiance = 1361.0
erf.rad_t_sfc = 299.0    # the skin's starting temperature [K]
erf.radiation.v = 0
erf.radiation.diag_csv_enable = true
erf.radiation.diag_stdout_enable = true

# The prognostic surface energy balance, coupled both ways to the surface layer: the
# feature under test is the nest's surface layer reading the nest's skin.
erf.radiation.seb_enable = true
erf.radiation.seb_prognostic_enable = true
erf.radiation.diag_enable = true
erf.radiation.seb_use_radiation_fluxes = true
erf.radiation.seb_turbulent_flux_source = surface_layer
erf.radiation.seb_surface_layer_uses_skin = true
erf.radiation.seb_restore_timescale_s = 3600.0
erf.radiation.seb_t_deep_default = 300.0
erf.radiation.seb_surface_heat_capacity = 2.0e4
