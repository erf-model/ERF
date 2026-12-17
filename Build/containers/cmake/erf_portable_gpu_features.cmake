# erf_cuda: RRTMGP, Noah-MP, parallel HDF5 and NetCDF on the GPU, with the tiny profiler. FFT stays off (erf_common.cmake), unlike
# erf_full: it would need cuFFT in the runtime stage, which has not been tried. fcompare comes from the CPU build (erf_full), so it runs
# without a GPU.
set(ERF_ENABLE_RRTMGP ON CACHE BOOL "")
set(ERF_ENABLE_NOAHMP ON CACHE BOOL "")
set(ERF_ENABLE_HDF5 ON CACHE BOOL "")
set(ERF_ENABLE_NETCDF ON CACHE BOOL "")
set(ERF_ENABLE_TINY_PROFILE ON CACHE BOOL "")
