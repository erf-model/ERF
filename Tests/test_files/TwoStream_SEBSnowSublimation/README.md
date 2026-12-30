# TwoStream_SEBSnowSublimation

## Purpose

Checks the snow's own vapor flux of the two-stream force-restore surface
(`erf.radiation.seb_snow_direct_sublimation`,
`Source/LandSurfaceModel/ForceRestore/ERF_ForceRestoreSnow.H`,
`Source/BoundaryConditions/ERF_SkinMoistureFlux.H`). With the input the snow-covered part
`p_n` of a column sublimates at the potential rate,

    E_n = rho p_n (q_sat(T_s) - q_air) / r_a,   at most W_n / dt,

through the aerodynamic resistance `r_a` alone. Without it the snow gives the part `p_ng` of
the column's evaporation, so the canopy resistance and the soil-water factor act on it.

The column is 4 x 4 x 16 cells with Kessler microphysics, a fixed sun and surface-layer
fluxes. A 30 kg/m^2 snowpack lies on a closed canopy (grassland, vegetation fraction 1) over
a sandy loam at its wilting point (0.047). The canopy does not transpire and there is no bare
soil, so the column without snow gives no vapor and every vapor flux of the run is the
snow's. The air holds 0.5 g/kg of vapor and the skin starts at 270 K: the snow sublimates and
does not melt.

## Files

| File | Role |
|---|---|
| `TwoStream_SEBSnowSublimation.i` | The deck (the `direct` leg). |
| `input_sounding` | Dry air: 0.5 g/kg at every height. |
| `input_sounding_moist` | The moisture of the `TwoStream_SEBSnow` sounding (8 g/kg near the ground), for the `frost` legs. |
| `check_two_stream_seb_snow_sublimation.py` | Reads the 2D plotfiles of the legs with `amrex_fextract` and checks them per cell. |
| `../../RunTwoStreamSEBSnowSublimation.cmake` | Runs the legs, the `fcompare` comparison and the checker. |

## Data

None. The test uses no external data set; every expected value is a closed form evaluated
from the run's own inputs and plotfiles.

## How to run

With CTest, from a build directory configured with `-DERF_ENABLE_TESTS=ON` and
`-DERF_ENABLE_FCOMPARE=ON`, after building `erf_exec`, `fcompare` and `fextract`:

```bash
ctest -R TwoStream_SEBSnowSublimation --output-on-failure
```

By hand, the deck runs as it is (the `direct` leg):

```bash
mpiexec -n 1 ./erf_exec TwoStream_SEBSnowSublimation.i
```

## Expected Results

`LE` is `seb_lh`, `W_n` is `seb_snow_swe`, and "sublimation" is the change of
`seb_snow_sublimation_total` over the step.

| Leg | Inputs changed from the deck | Check |
|---|---|---|
| `direct` | none | every step: `W_n - 30 = snowfall - sublimation - melt` with no melt; `LE > 0` and the sublimation, above 1e-6 kg/m^2, is `dt LE / L_v` to 2e-3 below it (the snow takes the flux; a canopy that does not transpire has a resistance of 1e6 s/m, not an infinite one, and gives the rest); the soil column loses that rest, `rho_w d_2 (q_deep(n) - q_deep(n-1)) = -(dt LE / L_v - sublimation)` |
| `old` | `seb_snow_direct_sublimation = false` | the sublimation total after the last step is below 1e-3 of the `direct` leg's: the old form gives the part `p_ng` of an evaporation that is zero here |
| `limit` | `seb_snow_initial_swe_kg_m2 = 1e-6`, `seb_snow_critical_swe_kg_m2 = 1e-6` | the first step takes the snow there is to 1e-3 below it (the limit uses the air density of the start of the step, the latent heat flux that of its last stage), with `dt LE / L_v` at most 2e-2 above the sublimation (`LE` = 2.5 W/m^2); by the last step the sublimation total is 1e-6 kg/m^2 to 1e-9 and no snow is left |
| `frost` | `input_sounding_moist` | every step: `LE < -1 W/m^2` (frost at the potential rate); the sublimation total stays 0 and `W_n` stays 30; the soil column takes the whole flux |
| `frost_old` | `frost` with the input false | none; its `LE` is printed beside the `frost` leg's |
| `wet` | `seb_vegetation_fraction = 0.6`, `seb_q_sfc_default = seb_q_deep_default = 0.25` | every step: the snow budget; 0 < sublimation < `dt LE / L_v`; the soil column loses `dt LE / L_v` less the sublimation |
| `masking` | `seb_snow_ageing_enable = true`, `seb_snow_initial_density_kg_m3 = 200`, `seb_snow_canopy_masking = true` | the snow budget; the first step's sublimation over the `direct` leg's is `p_nv = h / (h + 5 z0)` = 0.2 within 10 % (`h` = 0.15 m, `z0` = 0.12 m) |
| `restart` | checkpoint at step 5, restart to step 10 | last 2D plotfile equal to the `direct` leg's (`fcompare`) |
| `two_level` | a second level over the middle half of x from step 5 | on every cell of the finest data at the last step: the snow budget, the sublimation against `dt LE / L_v` as in `direct`, and `W_n` equal to the `direct` leg's |

The closed form of the flux itself, with a known `r_a`, its limit, the shares the surface
layer hands to the snow step and the parts of the column with and without the canopy masking
are pinned by the unit tests `SurfaceLayer.SnowGivesItsOwnFluxAtThePotentialRate`,
`ForceRestoreSnowDirectSublimation*`, `SEBTypeMaps.SnowCoveredPartAndTheVegetatedFractionOfTheRest`
and `ForceRestoreCanopyWater.SnowFluxIsThePotentialRateOfItsPart`.

## CTest

`TwoStream_SEBSnowSublimation` (labels `regression`, `radiation`). The start-up checks of the
input are the abort tests `TwoStream_SEBSnowAbortDirectSublimationUnused`,
`TwoStream_SEBSnowAbortDirectSublimationNeedsMoisture` and
`TwoStream_SEBSnowAbortDirectSublimationNeedsSoilType`.
