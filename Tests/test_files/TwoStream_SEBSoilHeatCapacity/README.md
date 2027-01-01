# TwoStream_SEBSoilHeatCapacity

## Purpose

Checks the surface heat capacity of the force-restore balance formed from the soil and the
soil water (`erf.radiation.seb_heat_capacity_from_soil_water`,
`seb_soil_surface_heat_capacity` in
`Source/LandSurfaceModel/ForceRestore/ERF_SimplifiedSEB.H`). Each land column takes, at every
step, 1 / C_G of Noilhan and Planton (1989), Eq. 9,

    C_s = sqrt(lambda c tau / pi) / 2,

with Noah-MP's unfrozen heat capacity c and (Johansen) conductivity lambda of its soil
category at its deep water q_deep at the start of the step, held in [0, porosity].

The column is the one of `TwoStream_SEBSurfaceLayerFluxes`: 4 x 4 x 16 cells, Kessler
microphysics, a fixed sun and surface-layer fluxes, over a loam (Noah-MP soil category 6).
The deep water starts at 0.43, above the field capacity 0.329, and drains, so q_deep and
C_s change at every step. The skin starts at 299 K, 1 K below the deep soil, so the
heat conducted into the ground in a step, C_s (2 pi / tau) (T_s - T_deep), gives back the
C_s the balance used in that step.

## Files

| File | Role |
|---|---|
| `TwoStream_SEBSoilHeatCapacity.i` | The deck: loam, the deep reservoir with drainage, the input on. It does not set `seb_surface_heat_capacity`. |
| `input_sounding` | The sounding of `TwoStream_SEBSurfaceLayerFluxes`. |
| `check_two_stream_seb_soil_heat_capacity.py` | Reads the 2D plotfiles with `Exec/Tools/erf_plotfile.py` and checks them per column against its own copy of the formulas and of the Noah-MP soil rows (MAXSMC, QTZ, REFSMC, WLTSMC). |
| `../../RunTwoStreamSEBSoilHeatCapacity.cmake` | Runs the legs, the `fcompare` comparison and the checker. |

## Data and acknowledgements

No downloaded data. The soil porosity (MAXSMC) and quartz fraction (QTZ) of each category
are those of Noah-MP's `NoahmpTable.TBL` (Submodules/Noah-MP, with the Noah-MP model; thanks
to its developers at NCAR), copied into the checker so it does not read the table ERF reads.
The `map` leg builds its wrfinput file with
`Tests/test_files/WRFInput_SEBTypeMaps/make_wrfinput.py`; no WRF output is redistributed.

The formula is that of Noilhan, J. and S. Planton, 1989: A simple parameterization of land
surface processes for meteorological models. Mon. Wea. Rev., 117, 536-549.

## How to run

With CTest, from a build directory configured with `-DERF_ENABLE_TESTS=ON` and
`-DERF_ENABLE_FCOMPARE=ON`, after building `erf_exec` and `fcompare`:

```bash
ctest -R TwoStream_SEBSoilHeatCapacity --output-on-failure
```

By hand, the deck runs as it is (the `water` leg):

```bash
mpiexec -n 1 ./erf_exec TwoStream_SEBSoilHeatCapacity.i max_step=10
```

## Expected Results

| Leg | Inputs changed from the deck | Check |
|---|---|---|
| `water` | none, 10 steps | every plotfile and column: `seb_surface_heat_capacity` = C_s(`seb_q_deep`) to 1e-12; every step n >= 1: `seb_ground_heat_flux` / ((2 pi / tau) (`seb_t_sfc` - `seb_t_deep`) of plotfile n - 1) = `seb_surface_heat_capacity` of plotfile n - 1 to 1e-9 (the balance used the deep water at the start of the step); q_deep and C_s change over the run, and C_s of step 1 differs by more than 1 % from the capacity at `seb_q_sfc_default` |
| `fixed` | the input off, 3 steps | `seb_surface_heat_capacity` and the capacity each step used are C_s(`seb_q_sfc_default` = 0.30) at every step: the start-up rule of before |
| `restart` | checkpoint at step 5, restart to step 10 | last 2D plotfile equal to the `water` leg's (`fcompare`) |
| `two_level` | a level 1 over the middle half of x, made after step 5, regridded every step, no subcycling | the `water` checks on level 0, and on level 1 for every column and every step the level held the column at its start |
| `map` | the `WRFInput_SEBTypeMaps` deck with `seb_soil_type_from_file`, the input, the deep reservoir and `seb_t_deep_default = 301` (1 K above the skin), 1 step | each land column (LANDMASK 1) takes the porosity and quartz of its ISLTYP, and a water column, which the balance does not update, holds -999; the `water` checks at steps 0 and 1 on land over at least 10 soil categories. Run only with NetCDF and Python's netCDF4 |

At 0.43 the loam's C_s is 1.76e5 J/m^2/K; at 0.30, the start-up value of before, 1.48e5.

The abort tests `TwoStream_SEBSoilHeatCapacityAbort*` check the start-up messages: the input
without `seb_prognostic_enable`, without `seb_soil_type`, without
`seb_deep_prognostic_enable`, with `seb_surface_heat_capacity` given, with
`seb_snow_enable`, and with `seb_soil_freezing_enable`.

## CTest

`TwoStream_SEBSoilHeatCapacity` (labels `regression;radiation`) and the six
`TwoStream_SEBSoilHeatCapacityAbort*` tests, in `Tests/CTestList.cmake`.
