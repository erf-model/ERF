# WRFInput_DelayedNest

## Purpose

A wrfinput nest may start after the run: its file's `Times` is later than level 0's. The
level is made on the first coarse step that reaches that start, by a regrid of level 0, so
the run needs no `erf.regrid_int`. Every start is measured from level 0's, so a nest inside
a parent that itself started late is not made early.

The case checks that:

- d02 (2 s after d01) and d03 (4 s after) each appear on the step that reaches their start,
  on exactly the boxes of their files, with `erf.regrid_int` unset;
- the run is byte for byte the run with `erf.regrid_int = 1`, which used to be the only way
  to catch a nest that starts late. This holds without subcycling (`erf.dt_ref_ratio = 1`,
  as here); with subcycling a periodic regrid of level 1 inside a coarse step can make d03
  before that step ends;
- a restart from a step where d02 exists and d03 does not yet keeps the checkpoint's grids
  and matches the uninterrupted run byte for byte;
- so do restarts from the checkpoints at the end of the steps before d02 and d03 start. A
  checkpoint is written at the end of a step and a nest is made at the start of the next,
  so neither holds the nest that starts next, and the restart must still make it;
- with steps of 0.2 s, whose sum after ten steps is 1.9999999999999998 s, each nest still
  appears on the step that starts at its start time: the start is reached to within a
  thousandth of the level-0 step, as `stop_time` is;
- a d03 that starts with d02 appears on the same step as d02, although it can only be tagged
  once level 1 exists;
- a d03 closer to d02's corner than the proper-nesting buffer stops the run. Without the
  check, a regrid would either clip d03 or grow level 1 beyond d02;
- with the SLM land model, each nest reads its land state from its own file when it is
  made. SLM must exist on the level before that read; it used to be built after it, and
  the run crashed (issue 5559). Each SLM file has its own soil temperature, soil moisture
  and vegetation fraction, and on the step a nest appears it must hold its own file's, not
  its parent's.
- with SLM and TwoStream radiation, a shallow vertically refined d02 starts after level 0 and
  completes its first ground-energy solve. Its `DZS`, `ZS`, `TSLB`, `SMOIS`, vegetation type
  and soil type are checked against d02, so the cropped WRFInput reader cannot silently leave
  any of those SLM fields at d01's configured allocation defaults.

Before the change, without `erf.regrid_int` neither nest appeared; with it, d03 was tagged
at t = 2 s, the time of d02's start plus the elapsed time, which counts d02's delay twice.

## Files

| File | Role |
|---|---|
| `WRFInput_DelayedNest.i` | The deck: 16 x 16 x 8 cells of 1 km, three levels, ratio 2 in x and y, blocking factor 4, a plotfile every step for 8 steps of 1 s. |
| `make_wrfinput.py` | Writes `wrfinput_d01`, `wrfinput_d02` (12 x 12 cells of 500 m, level-1 cells 12..23, 8..19), `wrfinput_d03` (8 x 8 cells of 250 m, level-2 cells 32..39, 24..31), `wrfinput_d03_same` (that d03 starting with d02) and `wrfinput_d03_edge` (d03 two d02 cells in from its corner), and `wrfinput_slm_d01`..`d03`: the first three with the land and soil fields SLM reads (grassland on loam, four Noah soil layers), each with its own soil temperature, moisture and vegetation fraction (`SLM_LAND`). The state is at rest with a 0.5 K theta bump, placed by position so the files agree where they overlap. |
| `check_delayed_nest.py` | The checker (below). |
| `../../RunWRFInputDelayedNest.cmake` | Writes the files, runs the nine legs, checks that the edge leg stops, then runs the checker. |

## Data

None. `make_wrfinput.py` writes the input files.

## How to run

With CTest, from a build directory configured with `-DERF_ENABLE_TESTS=ON`,
`-DERF_ENABLE_NETCDF=ON` and a Python 3 with `netCDF4` and `numpy`, after building
`erf_exec`:

```bash
ctest -R WRFInput_DelayedNest --output-on-failure
```

By hand, from an empty directory:

```bash
cmake -DPYTHON=python3 -DTEST_DIR=<ERF>/Tests/test_files/WRFInput_DelayedNest \
      -DRUN_DIR=$PWD -DERF_EXECUTABLE=<erf executable> \
      -DPLOTFILE_READER_DIR=<ERF>/Exec/Tools \
      -DSLM_PARAMETER_FILE=<ERF>/Tests/test_files/SLM_AWAKEN/NoahmpTable.TBL \
      -P <ERF>/Tests/RunWRFInputDelayedNest.cmake
```

## Expected Results

The legs run in `noregrid/`, `regrid1/`, `restart/`, `restart2/`, `restart4/`, `same/`,
`dt02/`, `slm/`, `slm_twostream/` and `edge/`. The checker prints:

```
noregrid: d02 and d03 appear at (2.0, 4.0) s on the boxes of their files
same: d02 and d03 appear at (2.0, 2.0) s on the boxes of their files
dt02: d02 and d03 appear at (2.0, 4.0) s on the boxes of their files
slm: d02 and d03 appear at (2.0, 4.0) s on the boxes of their files
slm: d02 holds the land state of its own file on plt_lsm_<n>
slm: d03 holds the land state of its own file on plt_lsm_<n>
slm_twostream: delayed d02 retains its file's DZS, ZS, TSLB, SMOIS and land types on plt_lsm_<n>
regrid1: <n> plotfile files equal to noregrid, byte for byte
restart: <n> plotfile files equal to noregrid, byte for byte
restart2: <n> plotfile files equal to noregrid, byte for byte
restart4: <n> plotfile files equal to noregrid, byte for byte
```

and the edge leg stops with "The level-2 region of wrfinput_d03_edge does not fit inside the
level-1 grids with the proper-nesting buffer".

## CTest

| Test | What it runs | Passes when |
| --- | --- | --- |
| `WRFInput_DelayedNest` | the ten legs above, one rank each | the checker passes, the TwoStream SLM leg reaches its delayed ground solve, and the edge leg stops with the proper-nesting message |

It has the labels `regression;wrfinput` and is registered only with `ERF_ENABLE_NETCDF` and
a Python that has `netCDF4` and `numpy`.
