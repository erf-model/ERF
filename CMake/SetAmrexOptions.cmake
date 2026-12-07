#Set amrex options
set(USE_XSDK_DEFAULTS OFF)
set(AMReX_SPACEDIM "${ERF_DIM}" CACHE STRING "Number of physical dimensions" FORCE)
set(AMReX_PIC OFF)
set(AMReX_MPI ${ERF_ENABLE_MPI})
set(AMReX_OMP ${ERF_ENABLE_OPENMP})
set(AMReX_PRECISION "${ERF_PRECISION}" CACHE STRING "Floating point precision" FORCE)
set(AMReX_PARTICLES_PRECISION "${ERF_PARTICLES_PRECISION}" CACHE STRING "Particle floating point precision" FORCE)
set(AMReX_EB OFF)
set(AMReX_FORTRAN_INTERFACES OFF)
set(AMReX_AMRDATA OFF)
set(AMReX_SENSEI OFF)
set(AMReX_CONDUIT OFF)
set(AMReX_HDF5 "${ERF_ENABLE_HDF5}" CACHE STRING "Enable HDF5 support in AMReX" FORCE)
set(AMReX_ENABLE_TESTS OFF)
set(AMReX_FPE OFF)
# Test builds are AMReX testing builds, as the nightly GNU Make tests are (TEST=TRUE). ERF's
# tests trap floating-point exceptions (amrex.fpe_trap_*). That needs GCC's -ftrapping-math,
# which AMReX otherwise replaces by -fno-trapping-math in optimized GCC builds
# (AMReX-Codes/amrex#6309), so that guarded code such as b != 0 ? a/b : 0 traps where nothing
# is wrong. A testing build also starts MultiFabs as signaling NaNs, so a read of
# uninitialized data traps too. -DAMReX_TESTING=ON or OFF overrides this.
if(NOT DEFINED AMReX_TESTING)
  set(AMReX_TESTING ${ERF_ENABLE_TESTS})
endif()
set(AMReX_BASE_PROFILE OFF)
set(AMReX_TINY_PROFILE ${ERF_ENABLE_TINY_PROFILE})
set(AMReX_TRACE_PROFILE OFF)
set(AMReX_MEM_PROFILE OFF)
set(AMReX_COMM_PROFILE OFF)
set(AMReX_BACKTRACE OFF)
set(AMReX_PROFPARSER OFF)
set(AMReX_CUDA ${ERF_ENABLE_CUDA})
set(AMReX_ACC OFF)
# fcompare is required for regression tests; allow opt-in when not testing.
if(ERF_ENABLE_TESTS OR ERF_ENABLE_FCOMPARE)
  set(AMReX_PLOTFILE_TOOLS ON)
else()
  set(AMReX_PLOTFILE_TOOLS OFF)
endif()
if(ERF_ENABLE_MORR_FORT OR ERF_ENABLE_WSM6_FORT)
   set(AMReX_FORTRAN ON)
endif()
set(AMReX_EB ON)

set(AMReX_LINEAR_SOLVERS ON)
set(AMReX_LINEAR_SOLVERS_EM OFF)
set(AMReX_LINEAR_SOLVERS_INCFLO ON)

set(AMReX_PARTICLES OFF)
if(ERF_ENABLE_PARTICLES)
  set(AMReX_PARTICLES ON)
endif()

set(AMReX_FFT OFF)
if(ERF_ENABLE_FFT)
  set(AMReX_FFT ON)
endif()

if(ERF_ENABLE_HDF5)
  set(ENV{PKG_CONFIG_PATH} "$ENV{MPICH_DIR}/lib/pkgconfig:$ENV{PKG_CONFIG_PATH}")
endif()

if(ERF_ENABLE_CUDA)
  set(AMReX_GPU_BACKEND CUDA CACHE STRING "AMReX GPU type" FORCE)
  set(AMReX_CUDA_WARN_CAPTURE_THIS OFF)
  set(AMReX_CUDA_ERROR_CAPTURE_THIS ON)
endif()

if(ERF_ENABLE_HIP)
  set(AMReX_GPU_BACKEND HIP CACHE STRING "AMReX GPU type" FORCE)
endif()

if(ERF_ENABLE_SYCL)
  set(AMReX_GPU_BACKEND SYCL CACHE STRING "AMReX GPU type" FORCE)
endif()
