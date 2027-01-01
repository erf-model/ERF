# Writes boundary planes of temperature, velocity and density on the box [256,768]^2 from a
# periodic, inviscid run of a parallel shear flow, u = v = 5 + 0.01 z m/s (sounding_shear), for
# BndryPlanes_AnelasticFineLevelInflowShear.i (Tests/RunBndryPlanesFineLevelInflow.cmake).
# The flow is steady, so every plane holds the same profile.
erf.prob_name = "ABL"
max_step = 42
amrex.fpe_trap_invalid = 1
fabarray.mfiter_tile_size = 1024 1024 1024

geometry.prob_lo =    0.    0.     0.
geometry.prob_hi = 1024. 1024.  1024.
amr.n_cell       =   16    16     16
geometry.is_periodic = 1 1 0
zlo.type = "SlipWall"
zhi.type = "SlipWall"

erf.timestepping_type = RK3_NoSubstepping
erf.fixed_dt         = 2.0e-2
erf.v              = 1
amr.v              = 1
amr.max_level       = 0
erf.check_int       = -1
erf.plot_int_1      = -1

erf.use_gravity = true
erf.molec_diff_type = "None"
erf.les_type        = "None"

erf.init_type = "input_sounding"
erf.input_sounding_file = "sounding_shear"

erf.output_bndry_planes = 1
erf.bndry_output_planes_interval = 2
erf.bndry_output_start_time = 0.0
erf.bndry_output_planes_file = "BndryFiles"
erf.bndry_output_var_names = temperature velocity density
erf.bndry_output_box_lo = 256. 256.
erf.bndry_output_box_hi = 768. 768.
