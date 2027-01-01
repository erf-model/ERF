# erf_cuda_physics (build_erf_container.sh --physics): erf_cuda with FFT and Lagrangian particles (tracer particles). FFT on the GPU uses
# cuFFT, which the runtime stage installs (libcufft-13-0) only for this variant. This file is the first -C of the build
# (build_erf_portable.sh), ahead of erf_common.cmake, which sets FFT OFF; the first value set wins.
set(ERF_ENABLE_FFT ON CACHE BOOL "")
set(ERF_ENABLE_PARTICLES ON CACHE BOOL "")
include(${CMAKE_CURRENT_LIST_DIR}/erf_portable_gpu_features.cmake)
