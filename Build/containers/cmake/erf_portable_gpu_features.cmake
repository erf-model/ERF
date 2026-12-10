# erf_cuda: the full feature set on the GPU (RRTMGP, Noah-MP, parallel HDF5 and NetCDF), with the tiny profiler. fcompare comes from the
# CPU build (erf_full), so it runs without a GPU.
set(ERF_ENABLE_RRTMGP ON CACHE BOOL "")
set(ERF_ENABLE_NOAHMP ON CACHE BOOL "")
set(ERF_ENABLE_HDF5 ON CACHE BOOL "")
set(ERF_ENABLE_NETCDF ON CACHE BOOL "")
set(ERF_ENABLE_TINY_PROFILE ON CACHE BOOL "")
