# SLM's initial land state from met_em files must be the one real.exe would make
# (ERF issue #5514). The met_em files are a 32 x 32 window of a GFS pair, and
# real_land_reference.nc real.exe's land fields over the same window (make_test_files.py);
# check_metgrid_slm_real_parity.py compares SLM's initial state and ERF's land mask with it.
max_step = 0

erf.prob_name = WPS

geometry.prob_extent = 800000.0 800000.0 10000.0
amr.n_cell           = 32 32 40
geometry.is_periodic = 0 0 0
amr.max_level        = 0

xlo.type = "Outflow"
xhi.type = "Outflow"
ylo.type = "Outflow"
yhi.type = "Outflow"
zlo.type = "surface_layer"
zhi.type = "Slipwall"

erf.fixed_dt = 5.0

erf.use_real_bcs   = true
erf.real_width     = 5
erf.init_type      = "Metgrid"
erf.nc_init_file_0 = "met_em.d01.2026-05-13_00_00_00.nc" "met_em.d01.2026-05-13_03_00_00.nc"
erf.terrain_type   = StaticFittedMesh

erf.moisture_model = MoistNoCondensation
erf.les_type       = "Smagorinsky2D"
erf.Cs             = 0.1

erf.land_surface_model = "SLM"
slm.nsoil              = 4
slm.soil_dz            = 0.1 0.3 0.6 1.0
slm.use_parameter_file = true
slm.parameter_file     = "NoahmpTable.TBL"
slm.veg_dataset        = "modis"
slm.soil_dataset       = "stas"

erf.v = 1
erf.check_int   = -1
erf.plot_file_1 = plt
erf.plot_int_1  = 1
erf.plot_lsm    = true
erf.plot_vars_1   = density theta
erf.plot2d_file_1 = plt2d
erf.plot2d_int_1  = 1
erf.plot2d_vars_1 = landmask
