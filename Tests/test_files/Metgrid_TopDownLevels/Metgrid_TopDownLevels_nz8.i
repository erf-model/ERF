# Metgrid_TopDownLevels.i with 8 cells in z, far fewer than the 34 met_em levels. The reader
# once kept only nz+1 of the levels: the surface and the lowest ones of a bottom-up file, but
# the surface and the highest ones of a top-down file. The later definitions below win.
FILE = ../Metgrid_TopDownLevels.i

amr.n_cell      = 140 80 8
erf.plot_file_1 = pltnz8

# Moist, and theta computed on the met_em levels before interpolating: the vapor mixing ratio
# and theta are then computed on every met_em level, not only on the first nz
erf.moisture_model       = "MoistNoCondensation"
erf.metgrid_interp_theta = true
erf.plot_vars_1          = density dens_hse rhoadv_0 x_velocity y_velocity z_velocity pressure temp theta qv z_phys mapfac pres_hse pert_pres
