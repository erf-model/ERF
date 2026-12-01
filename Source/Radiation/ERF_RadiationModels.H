#ifndef ERF_RADIATION_MODELS_H
#define ERF_RADIATION_MODELS_H

#include "ERF_RadiationInterface.H"

// RRTMGP radiation needs netCDF for its lookup tables; its Kokkos backend also needs
// ERF_USE_RRTMGP, but its AMReX backend does not
#ifdef ERF_USE_NETCDF
#include "ERF_Radiation.H"
#endif

#include "Simple/ERF_RadiationSimple.H"

#endif
