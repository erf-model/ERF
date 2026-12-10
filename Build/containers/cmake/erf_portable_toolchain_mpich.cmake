# erf-portable (x86_64): the image's MPICH wrappers compile everything. EKAT refuses a plain gcc ("Unsupported MPI distribution"), and
# nvcc's host compiler needs mpi.h. Loaded after the feature file and before erf_common.cmake (the first value set wins).
set(CMAKE_C_COMPILER /opt/mpich/bin/mpicc CACHE FILEPATH "")
set(CMAKE_CXX_COMPILER /opt/mpich/bin/mpicxx CACHE FILEPATH "")
set(CMAKE_Fortran_COMPILER /opt/mpich/bin/mpif90 CACHE FILEPATH "")
set(CMAKE_CUDA_HOST_COMPILER /opt/mpich/bin/mpicxx CACHE FILEPATH "")
set(MPI_HOME /opt/mpich CACHE PATH "")
set(MPI_H /opt/mpich/include/mpi.h CACHE FILEPATH "")
