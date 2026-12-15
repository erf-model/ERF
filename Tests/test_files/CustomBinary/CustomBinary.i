# ------------------  INPUTS TO MAIN PROGRAM  -------------------
# A start from a custom binary file (erf.init_type = CustomBinary) with lateral forcing from
# files of the same format, on the standard executable.  The files are small and synthetic:
# make_custom_binary_files.py in this directory writes them.
max_step = 10
stop_time = 1.0e6

amrex.fpe_trap_invalid = 1

fabarray.mfiter_tile_size = 1024 1024 1024

# PROBLEM SIZE & GEOMETRY
geometry.prob_lo     =     0.     0.     0.
geometry.prob_hi     = 40000. 40000. 10000.
amr.n_cell           =    16     16     20     # dx = dy = 2500 m, dz = 500 m

geometry.is_periodic = 0 0 0
xlo.type = "Outflow"
xhi.type = "Outflow"
ylo.type = "Outflow"
yhi.type = "Outflow"
zlo.type = "SlipWall"
zhi.type = "SlipWall"

# INITIAL STATE: the first of the forcing files
erf.init_type          = CustomBinary
erf.custom_binary.init_file = boundary/ERF_IC_2025_01_01_00_00.bin

# LATERAL FORCING from the files in boundary/, one an hour
erf.custom_binary.lateral_forcing         = true
erf.custom_binary.boundary_data_dir       = boundary
erf.custom_binary.data_interval_in_hrs    = 1.0
erf.custom_binary.lateral_sponge_strength = 0.3
erf.custom_binary.lateral_sponge_length   = 5000.0

# CORIOLIS, with the latitude of each column of the file (erf.variable_coriolis is true by
# default for CustomBinary)
erf.use_coriolis = true
erf.coriolis_3d  = true
erf.rotational_time_period = 86164.0

# HURRICANE EYE TRACKER, from the latitude and longitude of the file; the synthetic low is
# centered at x = y = 20 km
erf.hurricane_tracker.output = true
erf.hurricane_tracker.eye_latitude   =  25.18
erf.hurricane_tracker.eye_longitude  = -79.80

# TIME STEP CONTROL
erf.fixed_dt           = 6.0
erf.fixed_dt_cfl_limit = false
erf.fixed_fast_dt      = 1.0

# DIAGNOSTICS & VERBOSITY
erf.sum_interval   = 1
erf.v              = 1
amr.v              = 1

# REFINEMENT / REGRIDDING
amr.max_level       = 0

# CHECKPOINT FILES
erf.check_file      = chk
erf.check_int       = 1000

# PLOTFILES
erf.plot_file_1     = plt
erf.plot_int_1      = 5
erf.plot_vars_1     = density x_velocity y_velocity z_velocity pressure theta qv qc pres_hse dens_hse

# PHYSICS
erf.use_gravity     = true
erf.moisture_model  = "Kessler"
erf.les_type        = "None"
erf.molec_diff_type = "None"
