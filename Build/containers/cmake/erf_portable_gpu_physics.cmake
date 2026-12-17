# erf_cuda_physics (build_erf_container.sh --physics): erf_cuda with FFT and Lagrangian particles (tracer particles). FFT on the GPU uses
# cuFFT, which the runtime stage installs (libcufft-13-0) only for this variant. Set here, before erf_cuda's own settings are included,
# because the first value set wins (erf_common.cmake sets FFT OFF).
set(ERF_ENABLE_FFT ON CACHE BOOL "")
set(ERF_ENABLE_PARTICLES ON CACHE BOOL "")
include(${CMAKE_CURRENT_LIST_DIR}/erf_portable_gpu_features.cmake)
