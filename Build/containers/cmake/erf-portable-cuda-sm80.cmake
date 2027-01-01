# erf-portable (x86_64), erf_cuda: NVIDIA A100 (sm_80, as on Perlmutter and Polaris), CUDA 13 from the base image.
set(ERF_ENABLE_CUDA ON CACHE BOOL "")
set(AMReX_CUDA_ARCH 8.0 CACHE STRING "")
set(CMAKE_CUDA_COMPILER /usr/local/cuda/bin/nvcc CACHE FILEPATH "")
set(MPI_HOME /opt/mpich CACHE PATH "")
