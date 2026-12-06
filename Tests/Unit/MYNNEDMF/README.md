# MYNN-EDMF unit tests

`ERF_GTestMYNNEDMFColumn.cpp` runs the native MYNN-EDMF column driver
(`Source/PBL/MYNNEDMF/ERF_MYNNEDMFDriver.H`) on the columns in `fixtures/` and compares it
with WRF v4.6.1 `mynn_bl_driver`.  Each column is copied into a 3 x 2 block of columns and
stepped inside a `ParallelFor`, so on a GPU build the test runs the device code, with the
column views and work columns strided as in ERF.

## Fixtures

Each `fixtures/<options>_<column>.txt` holds one generated column (convective, stable or
near-neutral; dry or moist), its options and WRF's results for two steps of 30 s from
`initflag = 1`: the carried state, the exchange coefficients, the tendencies and the plume
summary.  Inputs are written to 17 digits so they reproduce exactly; results to 13.

## Regenerating them: `wrf_reference/`

The harness links WRF's `module_bl_mynn.F`, compiled in double precision with stub
`ccpp_kind_types`/`module_model_constants` modules, with the C++ column routines, and
compares every routine and the whole driver on 120 generated columns (at least 12 km deep:
WRF's `mym_length` reads past shallower columns).

```bash
cd Tests/Unit/MYNNEDMF/wrf_reference
./fetch_wrf.sh                      # WRF v4.6.1 sources, not kept in this repository
make AMREX_CONFIG_DIR=<dir with AMReX_Config.H>   # e.g. <build>/Submodules/AMReX
./harness                           # all comparisons; ./harness <filter> for some
make fixtures                       # rewrite ../fixtures
```

It needs gfortran and an MPI C++ compiler if the AMReX configuration has MPI.
