#!/bin/bash
# FFTW 3.3.10 (double and float: ERF's FFT needs both), parallel HDF5 1.14.6, NetCDF-C 4.9.3 and NetCDF-Fortran 4.6.2 (Noah-MP links it)
# into $DEPS (default /opt/deps), built with whichever MPI's mpicc is first on PATH. ERF's NetCDF interface includes netcdf_par.h and
# calls nc_open_par / nc_create_par, so MPI is required even for one rank. Usage: build_deps.sh   (JOBS sets build parallelism only)
set -euo pipefail
deps=${DEPS:-/opt/deps}; jobs=${JOBS:-2}
cd "${SRC:-/src}"
tar -xzf fftw-3.3.10.tar.gz
for p in double float; do
  mkdir -p fftw-$p
  flag=
  if [ "$p" = float ]; then flag=--enable-float; fi
  (cd fftw-$p && CC=gcc ../fftw-3.3.10/configure --prefix="$deps" --libdir="$deps/lib" --enable-shared --disable-fortran $flag && make -j"$jobs" && make install)
done
rm -rf fftw-3.3.10 fftw-double fftw-float
test -e "$deps/lib/libfftw3.so" && test -e "$deps/lib/libfftw3f.so"
tar -xzf hdf5-1.14.6.tar.gz
CC=mpicc cmake -S hdf5-1.14.6 -B hdf5-build -DCMAKE_INSTALL_PREFIX="$deps" -DCMAKE_INSTALL_LIBDIR=lib \
  -DCMAKE_BUILD_TYPE=Release -DHDF5_ENABLE_PARALLEL=ON -DHDF5_BUILD_HL_LIB=ON -DHDF5_BUILD_FORTRAN=OFF \
  -DBUILD_TESTING=OFF -DHDF5_BUILD_EXAMPLES=OFF -DHDF5_BUILD_TOOLS=OFF -DBUILD_SHARED_LIBS=ON
cmake --build hdf5-build -j"$jobs" && cmake --install hdf5-build && rm -rf hdf5-1.14.6 hdf5-build
tar -xzf netcdf-c-4.9.3.tar.gz
CC=mpicc cmake -S netcdf-c-4.9.3 -B netcdf-build -DCMAKE_INSTALL_PREFIX="$deps" -DCMAKE_INSTALL_LIBDIR=lib \
  -DCMAKE_BUILD_TYPE=Release -DCMAKE_PREFIX_PATH="$deps" -DNETCDF_ENABLE_DAP=OFF \
  -DNETCDF_ENABLE_TESTS=OFF -DNETCDF_ENABLE_EXAMPLES=OFF -DNETCDF_ENABLE_HDF5=ON -DBUILD_SHARED_LIBS=ON
cmake --build netcdf-build -j"$jobs" && cmake --install netcdf-build && rm -rf netcdf-c-4.9.3 netcdf-build
test -f "$deps/include/netcdf_par.h"                       # what ERF's NetCDF interface includes
tar -xzf netcdf-fortran-4.6.2.tar.gz
CC=mpicc FC=mpif90 cmake -S netcdf-fortran-4.6.2 -B nf-build -DCMAKE_INSTALL_PREFIX="$deps" -DCMAKE_INSTALL_LIBDIR=lib \
  -DCMAKE_BUILD_TYPE=Release -DCMAKE_PREFIX_PATH="$deps" -DENABLE_TESTS=OFF -DBUILD_SHARED_LIBS=ON
cmake --build nf-build -j"$jobs" && cmake --install nf-build && rm -rf netcdf-fortran-4.6.2 nf-build
test -f "$deps/include/netcdf.mod" && test -e "$deps/lib/libnetcdff.so"   # the Fortran module and library Noah-MP needs
