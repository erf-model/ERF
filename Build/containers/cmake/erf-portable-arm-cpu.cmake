# erf-portable-arm (aarch64), erf_full and erf_min: no GPU; the image's Open MPI. gcc and g++ compile, with Open MPI found through
# MPI_HOME; the parallel HDF5 is the only one in the image.
set(ERF_ENABLE_CUDA OFF CACHE BOOL "")
set(MPI_HOME /opt/openmpi CACHE PATH "")
set(HDF5_PREFER_PARALLEL ON CACHE BOOL "")
