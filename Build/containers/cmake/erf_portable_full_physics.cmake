# erf_full_physics (build_erf_container.sh --physics): erf_full with Lagrangian particles (tracer particles) and FFT, which erf_full has
# already. This file is the first -C of the build (build_erf_portable.sh), ahead of erf_common.cmake, and the first value set wins.
set(ERF_ENABLE_FFT ON CACHE BOOL "")
set(ERF_ENABLE_PARTICLES ON CACHE BOOL "")
include(${CMAKE_CURRENT_LIST_DIR}/erf_portable_full.cmake)
