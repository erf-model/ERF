# TwoStream_SEBCanopyWater

## Purpose

Checks the water on the leaves of the two-stream force-restore surface
(`erf.radiation.seb_canopy_interception`,
`Source/LandSurfaceModel/ForceRestore/ERF_ForceRestoreCanopyWater.H`) against the equations
of the scheme it implements: the interception reservoir of Noilhan and Planton (1989),
Sec. 5 and 6. The leaves take the vegetated fraction of the rain and the dew, give the water
back to the air at the potential rate, and drip what is above their capacity onto the soil.

The column is the one of `TwoStream_SEBSurfaceLayerFluxes`: 4 x 4 x 16 cells, Kessler
microphysics, a fixed sun, surface-layer fluxes, and a skin that starts at 299 K. The
surface is Noah-MP's silty clay loam under grassland on 80 % of the area with a leaf area
index of 2, so the leaves hold at most `0.2 * 0.8 * 2 = 0.32 kg/m^2` (Eq. 24).

## Files

| File | Role |
|---|---|
| `TwoStream_SEBCanopyWater.i` | The deck: the reservoir with dry leaves under a dry sounding. |
| `input_sounding` | The sounding of `TwoStream_SEBSurfaceLayerFluxes`. |
| `input_sounding_rain` | The same, saturated below 400 m (24 g/kg), so that Kessler makes rain at once. |
| `check_two_stream_seb_canopy_water.py` | Reads the 2D plotfiles of the legs with `amrex_fextract` along one line of cells in x (4 of the 16 columns; 12 cells in `two_level`) and checks each of those cells. |
| `../../RunTwoStreamSEBCanopyWater.cmake` | Runs the legs, the four `fcompare` comparisons, the two NOTE checks and the checker. |

## Data and acknowledgements

None. The test uses no external data set; every expected value is an equation of the paper
evaluated from the run's own inputs and plotfiles.

## How to run

With CTest, from a build directory configured with `-DERF_ENABLE_TESTS=ON` and
`-DERF_ENABLE_FCOMPARE=ON`, after building `erf_exec`, `fcompare` and `fextract`:

```bash
ctest -R TwoStream_SEBCanopyWater --output-on-failure
```

By hand, the deck runs as it is (the `idle` leg):

```bash
mpiexec -n 1 ./erf_exec TwoStream_SEBCanopyWater.i
```

## Expected Results

Every leg with the reservoir, every step and every cell of the line: the reservoir's budget,
`W_r(n) - W_r(n-1) = intercepted + dew - evaporation - drip` over the step (Eq. 23);
`0 <= W_r <= W_rmax` (Eq. 24); the wet fraction `seb_wet_leaf_fraction` is
`(W_r / W_rmax)^(2/3)` of the water at the start of the step (Eq. 32); the rain on the
leaves is `veg` times the step's rain; no total decreases; a step has dew or evaporation,
not both. At the last step the water of the column and the leaves together closes against
the rain, `sum(LE dt / L_v)`, the drainage, the runoff and the deficit.

| Leg | Inputs changed from the deck | Check |
|---|---|---|
| `off` | `seb_canopy_interception = false` | reference for the `idle` and `evap` legs |
| `idle` | none | last 2D plotfile equal to the `off` leg's (`fcompare`): with dry leaves, an upward vapor flux and no rain the reservoir changes nothing |
| `off_c1`, `idle_c1` | the `off` and `idle` legs with `seb_moisture_c1_from_soil = true` | last 2D plotfile of `idle_c1` equal to that of `off_c1` (`fcompare`), with the soil's share of the flux (`seb_ground_evaporation_share`), which C1 uses |
| `off_bare_c1`, `idle_bare_c1` | that pair with `seb_vegetation_fraction = 0` | the same (`fcompare`): without a canopy the soil's share stays 1 |
| `evap` | `seb_canopy_water_initial_kg_m2 = 0.1` | the common checks; `W_r` falls every step; the leaves give part of `E`, and `seb_q_sfc` loses the rest, `(LE dt / L_v - evaporation) / (rho_w d_s)`, and its restore term; `LE` is at least 1.5 times the `off` leg's at every step (Eqs. 29-30; 910 against 331 W/m^2 at step 2) |
| `evap_c1` | the `evap` leg with `seb_moisture_c1_from_soil = true` | at every step from 2 the surface water loses C1 times the bare soil's share of the whole vapor flux, within 10 % (6.7e-6 here): the leaves' part is not taken out of the flux first |
| `wet` | `seb_vegetation_fraction = 1`, `seb_canopy_water_initial_kg_m2 = 0.4` (full leaves) | the common checks; at step 1 the wet fraction is 1 and the leaves give all of `E`: evaporation = `LE dt / L_v` (`h_v = 1`, Eq. 29) |
| `dew` | `seb_vegetation_fraction = 1`, `erf.rad_t_sfc = 280` (a skin below the air's dew point), `seb_canopy_water_capacity_kg_m2 = 2` (the upper bound of the input) | the common checks; `LE < 0` every step and the dew on the leaves is `-LE dt / L_v`; `seb_q_sfc` changes by its restore term only; `LE` is at least 10 % larger in size than the `dew_off` leg's at every step, where the dew passes the stomata (-5.25 against -4.57 W/m^2 at step 2) |
| `dew_off` | the `dew` leg with `seb_canopy_interception = false` | `seb_q_sfc` rises every step: without the reservoir the dew wets the soil; the six outputs of the reservoir are -999 |
| `rain` | `input_sounding_rain`, `erf.most.surf_moist = 0.024`, `seb_canopy_water_capacity_kg_m2 = 0.001` (`W_rmax` = 0.0016 kg/m^2, below the rain of the leg), 60 steps | the common checks with rain; at step 30 the leaves hold water below their capacity and the totals are above 0 (the state the `restart` and `two_level` legs carry); the leaves are full at the end and have dripped |
| `restart` | the `rain` leg with a checkpoint at step 30, restart to step 60 | last 2D plotfile equal to the `rain` leg's (`fcompare`): the water on the leaves and its totals are checkpointed |
| `restart_new` | the `off` leg to step 5, restarted with the reservoir and `seb_canopy_water_initial_kg_m2 = 0.1` | the NOTE that the checkpoint has no canopy water is printed once; one step later `W_r` = 0.1 less the evaporation total |
| `restart_drop` | the `evap` leg to step 5, restarted with `seb_canopy_interception = false` | the NOTE that the water on the leaves is dropped is printed once |
| `rain_bb` | the `rain` leg with `seb_stomatal_resistance = ball_berry` | the checks of `rain` |
| `rain_c1` | the `rain` leg with `seb_moisture_c1_from_soil = true` | the checks of `rain` |
| `two_level` | the `rain` leg with a second level over the middle half of x after step 30 | the checks of `rain` on every cell of the finest data; the last plotfile has level 1 |

Equation numbers are those of Noilhan and Planton (1989). `veg` is
`erf.radiation.seb_vegetation_fraction`, `E = LE / L_v`.

The start-up checks of the three inputs have one abort test each
(`TwoStream_SEBCanopyWaterAbort*` in `Tests/CTestList.cmake`).

## CTest

`TwoStream_SEBCanopyWater` (labels `regression`, `radiation`) and eleven
`TwoStream_SEBCanopyWaterAbort*` tests. The unit tests of the reservoir are
`ForceRestoreCanopyWater.*`, `SurfaceLayer.WetLeavesEnterTheSurfaceMixingRatio` and
`SEBTypeMaps.WetLeafFractionMarksColumnsWithoutLeaves` in
`erf_unit_tests`.

## Reference

Noilhan, J. and S. Planton, 1989: A simple parameterization of land surface processes for
meteorological models. Mon. Wea. Rev., 117, 536-549,
doi:10.1175/1520-0493(1989)117<0536:ASPOLS>2.0.CO;2.
