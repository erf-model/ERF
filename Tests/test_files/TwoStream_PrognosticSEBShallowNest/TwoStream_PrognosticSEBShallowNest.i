# ------------------  INPUTS TO MAIN PROGRAM  -------------------
# Regression motivation:
# A SHALLOW nest -- a fine level no box of which spans the domain in z. Such a level
# cannot sweep: advance_radiation interpolates its radiation fields from the parent.
# Its surface energy balance still runs. ERF interpolates the parent's downwelling
# beam, diffuse shortwave and longwave at the ground onto the nest
# (ERF::fill_seb_nest_forcing), and the nest takes its own albedo, emissivity and
# skin temperature to form the net fluxes (seb_nest_net_radiation). The nest skin
# then evolves, and post_timestep averages it down like that of a full-z level.
#
# Level 1 here covers half of the domain in x (coarse x-cells 0-1) and k = 0..7 of
# the 32-cell column: in_box_hi has a z bound, so the level is shallow, and its boxes
# start on the ground. The problem is horizontally uniform, so the nest skin must
# follow the uncovered level-0 skin, which the sweep drives directly. The checker
# (--nest-like-uncovered) asserts:
#   - the uncovered level-0 skin moved away from erf.rad_t_sfc;
#   - every level-1 cell matches it, to 1 % of that change;
#   - every covered level-0 cell is the mean of its level-1 cells, to round-off. The
#     subcycled nest differs from the uncovered skin by about 1e-5 K (time splitting),
#     so a coarse level that kept its own skin under the nest fails this.
# A frozen nest (the behaviour before this change) leaves level 1 at exactly 300 K.
# Dropping the albedo factor from the nest's shortwave puts level 1 about 40 % of that
# change above the uncovered cells.
#
# This is the complement of TwoStream_PrognosticSEBMultiLevel, whose
# amr.refine_whole_domain_dir = 2 makes its fine boxes span z.

erf.prob_name = "ABL"

max_step = 6
stop_time = 10.0
amrex.fpe_trap_invalid = 0

# Deliberately left on AMReX's default MFIter tile size, which splits the
# domain in z. The column sweep must be independent of that tiling; an
# earlier version restarted the sweep at the bottom of every z tile and
# this case is what catches that.

geometry.prob_extent = 1024 1024 1024
amr.n_cell           = 4 4 32
amr.max_grid_size_z = 128
geometry.is_periodic = 1 1 0

zlo.type = "SlipWall"
zhi.type = "SlipWall"
zhi.theta_grad = 0.003

erf.fixed_dt = 0.5
erf.sum_interval = 1
erf.v = 1
amr.v = 1
amr.max_level = 1
amr.ref_ratio_vect = 2 2 1
amr.n_error_buf = 0
# Fine grids that start and stop on coarse-cell boundaries, so the checker can tell
# covered coarse cells from uncovered ones.
amr.blocking_factor = 2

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
erf.plot_int_1 = 2
erf.plot_vars_1 = density theta qsrc_sw qsrc_lw

erf.plot2d_file_1 = plt2d
erf.plot2d_int_1 = 2
erf.plot2d_vars_1 = seb_t_sfc seb_q_sfc

erf.use_gravity = true
erf.molec_diff_type = "None"
erf.les_type = "None"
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
erf.rad_t_sfc = 300.0    # surface temperature [K] where no LSM or surface layer supplies one (shared with RRTMGP)
erf.radiation.v = 0
erf.radiation.diag_csv_enable = true
erf.radiation.diag_stdout_enable = true

# The prognostic surface energy balance: the feature under test.
erf.radiation.seb_enable = true
erf.radiation.seb_prognostic_enable = true
erf.radiation.diag_enable = true
# Drive the surface from the sweep's own fluxes, or T_s never leaves erf.rad_t_sfc and
# the check passes on a constant.
erf.radiation.seb_use_radiation_fluxes = true
erf.radiation.seb_restore_timescale_s = 3600.0
