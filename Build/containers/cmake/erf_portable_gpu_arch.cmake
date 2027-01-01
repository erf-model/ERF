# The image is built without a GPU, so Kokkos (ERF's submodule, for RRTMGP) cannot detect one: name the A100. Kokkos accepts one NVIDIA
# GPU architecture per build.
set(Kokkos_ARCH_AMPERE80 ON CACHE BOOL "")
set(CMAKE_CUDA_ARCHITECTURES 80 CACHE STRING "")
