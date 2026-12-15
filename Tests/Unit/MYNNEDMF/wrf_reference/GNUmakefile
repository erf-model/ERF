# Comparison harness for the native MYNN-EDMF port against WRF v4.6.1 module_bl_mynn.F,
# compiled in double precision and linked into one program.  Not part of the ERF build;
# see README.md.
#
#   ./fetch_wrf.sh            # once: downloads the WRF v4.6.1 sources into ./wrf-v4.6.1
#   make AMREX_CONFIG_DIR=<dir holding AMReX_Config.H, e.g. build/Submodules/AMReX>
#   ./harness [name filter]
#   make clean && make POISON=1 && ./harness   # check that no work column is read unwritten

ERF  ?= $(abspath $(CURDIR)/../../../..)
WRF  ?= $(CURDIR)/wrf-v4.6.1
AMREX_CONFIG_DIR ?= $(ERF)/build/Submodules/AMReX
FC   = gfortran
CXX  = mpicxx

FFLAGS   = -cpp -ffree-form -ffree-line-length-none -fdefault-real-8 -fdefault-double-8 -O1 -g -ffp-contract=off -fno-fast-math
CXXFLAGS = -std=c++20 -O1 -g -ffp-contract=off -fno-fast-math -Wall -Wno-unused-function -Werror=vla \
           -I$(ERF)/Source/PBL/MYNNEDMF -I$(ERF)/Source -I$(ERF)/Source/Utils -I$(ERF)/Source/BoundaryConditions \
           -I$(ERF)/Submodules/AMReX/Src/Base -I$(ERF)/Submodules/AMReX/Src/Base/Parser -I$(AMREX_CONFIG_DIR)

# make POISON=1: fill new work columns with NaN instead of leaving them uninitialized,
# so a routine that reads a work value it never wrote fails the comparisons (make clean
# when switching)
ifdef POISON
CXXFLAGS += -DMYNN_WORKSPACE_POISON
endif

# make TOPDOWN=1: build WRF's module with bl_mynn_topdown = 1 (a compile-time parameter in
# WRF) and run the driver comparison with top-down mixing on (make clean when switching)
ifdef TOPDOWN
CXXFLAGS += -DMYNN_WRF_TOPDOWN
MYNN_F = module_bl_mynn_topdown.F
else
MYNN_F = $(WRF)/module_bl_mynn.F
endif

WRAPS = $(sort $(wildcard wrap_*.F90))
TESTS = $(sort $(wildcard test_*.cpp))
FOBJ  = stubs.o module_bl_mynn_common.o module_bl_mynn.o $(WRAPS:.F90=.o)
HDRS  = $(wildcard $(ERF)/Source/PBL/MYNNEDMF/*.H) harness.H

harness: main.o $(TESTS:.cpp=.o) $(FOBJ)
	$(CXX) -o $@ $^ -lgfortran

stubs.o: stubs.F90
	$(FC) $(FFLAGS) -c $<
module_bl_mynn_common.o: $(WRF)/module_bl_mynn_common.F stubs.o
	$(FC) $(FFLAGS) -c $<
module_bl_mynn_topdown.F: $(WRF)/module_bl_mynn.F
	sed 's/integer, parameter :: bl_mynn_topdown = 0/integer, parameter :: bl_mynn_topdown = 1/' $< > $@
	grep -q 'bl_mynn_topdown = 1' $@
module_bl_mynn.o: $(MYNN_F) module_bl_mynn_common.o
	$(FC) $(FFLAGS) -c $< -o $@
wrap_%.o: wrap_%.F90 module_bl_mynn.o
	$(FC) $(FFLAGS) -c $<
%.o: %.cpp $(HDRS)
	$(CXX) $(CXXFLAGS) -c $<

# Regenerate the gtest fixtures in ../fixtures
fixtures: harness
	MYNN_FIXTURE_DIR=$(abspath $(CURDIR)/../fixtures) ./harness write_fixtures

clean:
	rm -f *.o *.mod harness module_bl_mynn_topdown.F
.PHONY: clean fixtures
