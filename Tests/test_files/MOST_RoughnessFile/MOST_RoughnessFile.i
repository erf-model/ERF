# Motivation: erf.most.roughness_file_name matched the file's coordinates to the grid within
# a fixed 1e-4 m. Far from the origin a single-precision build, or a file with rounded or
# single-precision coordinates, missed that, and the column silently got z0 = 0 in a release
# build. The grid of 2 m lies 160 km from the origin, where single-precision numbers are
# 0.016 m apart, and its corner is 5 mm off such a number, so that the grid points round
# differently from the file's coordinates. The legs are in Tests/CTestList.cmake;
# roughness_file.py takes the domain from this file, writes the roughness file and checks z0
# in every column.
max_step = 1
geometry.prob_lo     = 160000.005  170000.005     0.
geometry.prob_hi     = 160036.005  170018.005  1000.
amr.n_cell           =     18        9     51
geometry.is_periodic = 1 1 0
amr.max_level       = 0
amr.max_grid_size_x = 6

zlo.type        = "surface_layer"
zhi.type        = "SlipWall"
erf.surface_layer.flux_type = "moeng"
erf.most.roughness_file_name = "roughness.txt"
erf.most.zref   = 10.0
erf.most.surf_temp_flux = 0.1
erf.is_land     = 1

erf.prob_name = "ABL"
erf.init_type          = "input_sounding"
erf.input_sounding_file = "input_sounding"
erf.fixed_mri_dt_ratio = 6
erf.fixed_dt = 0.01

erf.check_int       = -1
erf.plot_int_1      = -1
erf.plot2d_file_1   = plt2d
erf.plot2d_int_1    = 1
erf.plot2d_vars_1   = z0 u_star

erf.moisture_model = None
erf.use_gravity  = true
erf.use_coriolis = false
erf.molec_diff_type = "None"
erf.les_type        = "None"
erf.pbl_type        = "MYNN25"
prob.KE_0            = 0.4
prob.KE_decay_height = 250.
prob.KE_decay_order  = 3
