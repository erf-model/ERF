# erf_full: RRTMGP radiation, Noah-MP land, parallel HDF5 and NetCDF, and FFT, with the MPI Fortran wrapper for Noah-MP.
# The tiny profiler stays off (erf_common.cmake); fcompare is turned on for this build by erf_portable_fcompare.cmake (EXTRA_CACHE).
set(ERF_ENABLE_RRTMGP ON CACHE BOOL "")
set(ERF_ENABLE_NOAHMP ON CACHE BOOL "")
set(ERF_ENABLE_HDF5 ON CACHE BOOL "")
set(ERF_ENABLE_NETCDF ON CACHE BOOL "")
set(ERF_ENABLE_FFT ON CACHE BOOL "")
set(CMAKE_Fortran_COMPILER mpifort CACHE FILEPATH "")
