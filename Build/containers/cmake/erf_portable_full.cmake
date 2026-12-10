# erf_full: RRTMGP radiation, Noah-MP land, parallel HDF5 and NetCDF, and FFT; EKAT without its Fortran part, and the MPI
# Fortran wrapper for Noah-MP. fcompare and the tiny profiler stay off (erf_common.cmake).
set(ERF_ENABLE_RRTMGP ON CACHE BOOL "")
set(ERF_ENABLE_NOAHMP ON CACHE BOOL "")
set(ERF_ENABLE_HDF5 ON CACHE BOOL "")
set(ERF_ENABLE_NETCDF ON CACHE BOOL "")
set(ERF_ENABLE_FFT ON CACHE BOOL "")
set(EKAT_ENABLE_FORTRAN OFF CACHE BOOL "")
set(CMAKE_Fortran_COMPILER mpifort CACHE FILEPATH "")
