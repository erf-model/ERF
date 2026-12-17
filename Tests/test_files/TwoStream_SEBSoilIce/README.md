# TwoStream_SEBSoilIce

## Purpose

Checks the soil ice of the two-stream force-restore surface
(`erf.radiation.seb_soil_freezing_enable`,
`Source/LandSurfaceModel/ForceRestore/ERF_ForceRestoreSoilIce.H`) against the closed forms
of the scheme it implements: Sec. 3a of Boone, Masson, Meyers and Noilhan (2000). The legs
cover freezing and melting in the surface and deep layers, the depth limit of the deep ice,
snow cover, a canopy, drainage with ice in the pores, a restart and a second level.

The column is the one of `TwoStream_SEBSurfaceLayerFluxes`: 4 x 4 x 16 cells, Kessler
microphysics, a fixed sun and surface-layer fluxes. The skin starts at 265 K and the deep
soil at 268 K, so the soil water freezes.

## Files

| File | Role |
|---|---|
| `TwoStream_SEBSoilIce.i` | The deck: cold bare soil with a water content of 0.30, a porosity of 0.45 and no ice at the start. |
| `input_sounding` | The sounding of `TwoStream_SEBSurfaceLayerFluxes`. |
| `check_two_stream_seb_soil_ice.py` | Reads the 2D plotfiles of the legs with `amrex_fextract` and checks them per cell. |
| `../../RunTwoStreamSEBSoilIce.cmake` | Runs the legs, the two `fcompare` comparisons and the checker. |

## Data and acknowledgements

None. The test uses no external data set; every expected value is a closed form of the
paper evaluated from the run's own inputs and plotfiles.

Reference: Boone, A., V. Masson, T. Meyers, and J. Noilhan, 2000: The influence of the
inclusion of soil freezing on simulations by a soil-vegetation-atmosphere transfer scheme.
J. Appl. Meteor., 39, 1544-1569, doi:10.1175/1520-0450(2000)039<1544:TIOTIO>2.0.CO;2.

## How to run

With CTest, from a build directory configured with `-DERF_ENABLE_TESTS=ON` and
`-DERF_ENABLE_FCOMPARE=ON`, after building `erf_exec`, `fcompare` and `fextract`:

```bash
ctest -R TwoStream_SEBSoilIce --output-on-failure
```

By hand, the deck runs as it is (the freeze leg):

```bash
mpiexec -n 1 ./erf_exec TwoStream_SEBSoilIce.i
```

## Expected Results

The phase change of a layer over one step, from the temperature `T`, liquid water `w` and
ice `w_f` the layer starts the step with, is (Eqs. 8-12, integrated over the step):

- freeze, `T < T_f`: `m = min[C_s (T_f - T) (1 - exp(-r dt)) / L_f, rho_w d (w - w_min) (1 - exp(-(1 - p_ng) dt / tau_i))]`, `r = (1 - p_ng) K_s (w - w_min) / (w_sat tau_i C_I C_s)`;
- melt, `T > T_f`: the same with `T - T_f`, the ice `w_f` in place of `w - w_min` in the second argument, and `w_f / (w_sat - w_min)` in `r`.

`T_f` = 273.16 K, `w_min` = 0.01, `tau_i` = 3300 s, `1 / C_I` = 170090 J/m^2/K (Eq. B3 with
Table 1 and a period of one day). For the deck's steps `r dt` is between 6e-4 (the melt leg) and 2e-3 (the freeze leg), so
`m` is the paper's rate times `dt` to that accuracy.

A leg with the soil ice is checked against the same leg without it ("off"), which gives the
`T_s` and `q_s` the soil ice of step 1 started from.

| Leg | Inputs changed from the deck | Check |
|---|---|---|
| `cold_off` | the `seb_soil_freezing_enable` and `seb_soil_ice_*` lines removed | reference for `freeze` |
| `freeze` | none | step 1, surface: frozen mass = `m` from the off leg's `T_s` and `q_s` (8.1e-4 kg/m^2); `seb_t_sfc` above the off leg's by `L_f m / C_s` (0.0135 K) and below `T_f`; `seb_q_sfc` below the off leg's by `m / (rho_w d_s)`; `seb_soil_ice_sfc` = `m / (rho_w d_s)`. Every step, deep: frozen mass = `m` from `seb_t_deep`, `seb_q_deep` and `seb_soil_ice_deep` one step earlier; the deep ice grows by `m / (rho_w (d_2 - d_s))`. Step 1, deep: `seb_q_deep` below the off leg's by `m / (rho_w d_2)`; `seb_t_deep` above it by the latent heat. Every step: each layer's ice equals its freeze total less its melt total; both freeze totals grow; both melt totals stay zero |
| `deep_limit` | `seb_soil_ice_deep_default = 0.02` | the deep ice reaches 0.0625 m, beyond the limit `4 C_s / c_g` = 0.034 m (Eqs. 13-15): no deep freezing in any step at 268 K, while the surface freezes |
| `restart` | checkpoint at step 5, restart to step 10 | last 2D plotfile equal to the `freeze` leg's (`fcompare`) |
| `two_level` | 8 x 4 cells with a second level over the middle half of x from step 5 | at step 10 on the finest data: the budgets; the ice and the freeze totals equal to the `freeze` leg's to 1e-5; level 1 present |
| `warm_off` | soil-ice lines removed; skin 299 K, deep soil 280 K, water content 0.25 | reference for the next two legs |
| `warm_on` | the warm soil with the soil ice on and no ice | last 2D plotfile equal to the `warm_off` leg's (`fcompare`): without ice above `T_f` the soil ice changes nothing |
| `melt` | the warm soil with `seb_soil_ice_sfc_default = 0.10`, `seb_soil_ice_deep_default = 0.05` | the `freeze` leg's checks in the melting direction: step 1 surface melt 9.1e-4 kg/m^2, `seb_t_sfc` below the off leg's by 0.015 K and above `T_f`; both melt totals grow, both freeze totals stay zero |
| `snow_off`, `snow_freeze` | `seb_snow_enable = true` with 5 kg/m^2 of snow (`W_crn` = 10 kg/m^2) | the `freeze` leg's checks with `1 - p_ng` = 0.667 in the rates (Eq. 8, with the snow layer's `p_ng`): step 1 surface freeze 5.4e-4 kg/m^2 |
| `snow_melt_off`, `snow_melt` | the `warm_off` and `melt` legs under 1 kg/m^2 of snow, which melts out in the first step | the `melt` leg's checks with `1 - p_ng` of the snow at the start of step 1 (10/11); the off leg must have no snow left after step 1 (erf-model/ERF#5636) |
| `snow_heat_off`, `snow_heat_freeze` | the snow legs with `seb_snow_ageing_enable = true`, snow density 100 kg/m^3 and `W_1` = 70 kg/m^2 | the `snow_freeze` checks with the surface layer's rate and latent heat taken with the heat capacity of the surface with snow (Eq. 1; Douville et al. 1995, Eq. 16), C_T = 1.90e4 J/m^2/K for C_s = 2e4; the deep layer keeps C_s (Eq. 2) |
| `snow_heat_restart` | the `snow_heat_freeze` leg checkpointed after 5 steps and restarted | its last 2D plotfile equals the `snow_heat_freeze` leg's (fcompare): the heat capacity the soil ice takes is formed each step from the checkpointed snow |
| `veg_off`, `veg_freeze` | `seb_vegetation_type = 10`, `seb_soil_type = 3`, `seb_leaf_area_index = 2`, water content 0.25, `seb_surface_layer_uses_skin` and `_uses_moisture` | the `freeze` leg's checks with `K_s = (1 - veg / 5)(1 - LAI / 30)` = 0.747 in the surface rate only (Eq. 11) and the soil type's porosity 0.434 |
| `veg_ice0` | the `veg_freeze` leg with `seb_soil_ice_sfc_default = 0.05` | `seb_soil_factor` at step 1 = `(q_s - R w_wilt) / (R (w_fc - w_wilt))` with `R = (w_sat - w_sf) / w_sat` (Eqs. 16-17): 0.889, against 0.766 in the `veg_off` leg |
| `drain_off`, `drain` | `seb_drainage_enable = true`, `seb_drainage_c3_m = 1`, `seb_soil_moisture_fc = 0.329`, deep soil at 273.16 K; `drain` adds `seb_soil_ice_deep_default = 0.10` | the water content 0.30 is below the field capacity 0.329, so `drain_off` does not drain; it is above the field capacity of the pores the ice leaves, `0.329 (0.45 - 0.10 x 0.9) / 0.45` = 0.263 (Eq. 17a, with the ice of the 0.9 m layer per depth of the 1 m column), so `drain` drains in every step by the hydrology's relaxation toward that value (4.3e-4 kg/m^2 in step 1); the deep ice does not change |

The tolerances are 1e-8 relative on the masses and on the changes they cause, 1e-10 on the
budgets, and 1e-12 on the soil-water factor.

## CTest

| Test | What it runs |
|---|---|
| `TwoStream_SEBSoilIce` | The legs above and the checker (`Tests/RunTwoStreamSEBSoilIce.cmake`). |
| `TwoStream_SEBSoilIceAbort*` | Fifteen one-step runs, one per start-up check of the soil-ice inputs: an initial ice content given without `seb_soil_freezing_enable` (2); the soil ice without the deep reservoir; the soil ice with `seb_soil_type_from_file`; a porosity at 0.01; `seb_prognostic_t_min_k` above and `seb_prognostic_t_max_k` below 273.16 K; an initial ice content below zero or above the porosity less 0.01 (4); ice plus liquid water above the porosity (2); `seb_prognostic_q_min` above 0.01 and `seb_prognostic_q_max` below the porosity. Each must stop with its own message. |

The unit tests of the kernel and of the state class are in
`Tests/Unit/Radiation/ERF_GTestForceRestoreSoilIce.cpp`.
