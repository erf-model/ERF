# TwoStream_SEBLeafAreaDate

## Purpose

Checks the leaf area index of the force-restore balance at the model date
(`erf.radiation.seb_leaf_area_index_follows_date`, `noahmp_leaf_area_index_at` in
`Source/LandSurfaceModel/ForceRestore/ERF_NoahMPVegetationTable.H`). With
`erf.radiation.seb_vegetation_type` and no `erf.radiation.seb_leaf_area_index`, the balance
takes the leaf area index of Noah-MP's monthly table for the land-use category at
`start_datetime`, and keeps it for the run. With the input it takes, at every step of each
level, the table value at `start_datetime` plus the level's time at the start of the step,
interpolated between the months as Noah-MP does, with the months moved by half a year in
the southern hemisphere (`erf.rad_cons_lat < 0`). The canopy resistance of the surface
layer's moisture flux uses it.

The column is the one of `TwoStream_SEBSurfaceLayerFluxes`: 4 x 4 x 16 cells, Kessler
microphysics, a fixed sun and surface-layer fluxes, over a loam under grassland (Noah-MP
land-use category 10), from 1 April 2026.

## Files

| File | Role |
|---|---|
| `TwoStream_SEBLeafAreaDate.i` | The deck: loam under grassland, the surface layer with the balance's moisture, the input on. |
| `input_sounding` | The sounding of `TwoStream_SEBSurfaceLayerFluxes`. |
| `check_two_stream_seb_leaf_area_date.py` | Reads the 2D plotfiles with `Exec/Tools/erf_plotfile.py` and checks them against its own copy of Noah-MP's interpolation and of the LAI_JAN ... LAI_DEC row of category 10. |
| `../../RunTwoStreamSEBLeafAreaDate.cmake` | Runs the legs, the `fcompare` comparison and the checker. |

## Data and acknowledgements

No downloaded data. The monthly leaf area index of category 10 is that of Noah-MP's
`NoahmpTable.TBL` (`&noahmp_modis_parameters`; Submodules/Noah-MP, with the Noah-MP model;
thanks to its developers at NCAR), copied into the checker.

## How to run

With CTest, from a build directory configured with `-DERF_ENABLE_TESTS=ON` and
`-DERF_ENABLE_FCOMPARE=ON`, after building `erf_exec` and `fcompare`:

```bash
ctest -R TwoStream_SEBLeafAreaDate --output-on-failure
```

By hand, the deck runs as it is (the `date` leg):

```bash
mpiexec -n 1 ./erf_exec TwoStream_SEBLeafAreaDate.i max_step=10
```

## Expected Results

| Leg | Inputs changed from the deck | Check |
|---|---|---|
| `date` | none, 10 steps, checkpoint at step 5 | every plotfile n and column: `seb_leaf_area_index` = the table value at start + n dt to 1e-13 (the value the next step takes); it moves over the run |
| `south` | `erf.rad_cons_lat = -30` | as `date`, with the months moved by half a year |
| `two_level` | a level 1 over the middle half of x, made after step 5, regridded every step, no subcycling | as `date`, on level 0 and level 1 |
| `jump` | restart from the `date` leg's step 5 with `start_datetime` = 2026-06-01 00:00:00, 1 step | as `date` at the new date, from the plotfile written at the restart (LAI 2.04 against 0.65) |
| `fixed` | the `jump` restart with the input off and `seb_leaf_area_index` = the table value at the new date + 5 dt | `seb_canopy_resistance`, `seb_lh`, `seb_t_sfc` and `seb_q_sfc` of step 6 equal the `jump` leg's bit for bit: the step used the table value at the date of its start |
| `stay` | the `jump` restart with the old `start_datetime` | `seb_canopy_resistance` differs from the `jump` leg's by more than 10 % in every column (62 %) |
| `restart` | the `date` leg restarted from step 5 to step 10 | last 2D plotfile equal to the `date` leg's (`fcompare`) |

The abort tests `TwoStream_SEBLeafAreaDateAbort*` check the start-up messages: the input with
`seb_leaf_area_index` given, without `seb_vegetation_type`, and with a `start_datetime` that is
not a date (month 13).

## CTest

`TwoStream_SEBLeafAreaDate` (labels `regression;radiation`) and the three
`TwoStream_SEBLeafAreaDateAbort*` tests, in `Tests/CTestList.cmake`.
