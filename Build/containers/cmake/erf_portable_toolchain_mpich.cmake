# erf-portable (x86_64): the image's MPICH wrappers compile everything, as in the tested build; nvcc's host compiler needs mpi.h.
# They were first needed because EKAT refused a plain gcc; EKAT is no longer used (#5382), and plain gcc has not been tried since.
# Loaded after the feature file and before erf_common.cmake (the first value set wins).
set(CMAKE_C_COMPILER /opt/mpich/bin/mpicc CACHE FILEPATH "")
set(CMAKE_CXX_COMPILER /opt/mpich/bin/mpicxx CACHE FILEPATH "")
set(CMAKE_Fortran_COMPILER /opt/mpich/bin/mpif90 CACHE FILEPATH "")
set(CMAKE_CUDA_HOST_COMPILER /opt/mpich/bin/mpicxx CACHE FILEPATH "")
set(MPI_HOME /opt/mpich CACHE PATH "")
set(MPI_H /opt/mpich/include/mpi.h CACHE FILEPATH "")
