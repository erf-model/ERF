# TwoStream_SEBSnow

## Purpose

Checks the force-restore snow layer of the two-stream surface energy balance
(`erf.radiation.seb_snow_enable`, `Source/LandSurfaceModel/ForceRestore/ERF_ForceRestoreSnow.H`)
against the closed forms of the scheme it implements: the snow routine of ISBA as described
in Sec. 2.1 of Douville, Royer and Mahfouf (1995), on bare ground, with vegetation
(`erf.radiation.seb_vegetation_type`) and with the snow roughness length
(`erf.radiation.seb_snow_roughness`, their Eqs. 9-10); and, with
`erf.radiation.seb_snow_ageing_enable`, the snow density, the snow albedo, the snow in the
heat capacity of the surface and the melt of their Sec. 2.2 (Eqs. 13-19, and Eq. 24 without
vegetation); and, with `erf.radiation.seb_snow_canopy_masking` as well, the masking of the
snow by the canopy and the snow temperature under it (Eqs. 20-23).

The column is the one of `TwoStream_SEBSurfaceLayerFluxes`: 4 x 4 x 16 cells, Kessler
microphysics, a fixed sun, surface-layer fluxes, and a skin that starts at 299 K. A snowpack
given at the start therefore melts.

## Files

| File | Role |
|---|---|
| `TwoStream_SEBSnow.i` | The deck: a 50 kg/m^2 snowpack with the paper's albedo (0.70) and critical snow water equivalent (10 kg/m^2). |
| `input_sounding` | The sounding of `TwoStream_SEBSurfaceLayerFluxes`. |
| `snow_roughness.txt` | A roughness file for the 5 x 5 nodes of the deck (0.1 m), read only by the abort test `TwoStream_SEBSnowAbortRoughnessFile`. |
| `check_two_stream_seb_snow.py` | Reads the 2D plotfiles of the legs with `amrex_fextract` and checks them per cell. |
| `../../RunTwoStreamSEBSnow.cmake` | Runs the legs, the six `fcompare` comparisons and the checker. |

## Data

None. The test uses no external data set; every expected value is a closed form of the
paper evaluated from the run's own inputs and plotfiles.

## How to run

With CTest, from a build directory configured with `-DERF_ENABLE_TESTS=ON` and
`-DERF_ENABLE_FCOMPARE=ON`, after building `erf_exec`, `fcompare` and `fextract`:

```bash
ctest -R TwoStream_SEBSnow --output-on-failure
```

By hand, the deck runs as it is (the melt leg):

```bash
mpiexec -n 1 ./erf_exec TwoStream_SEBSnow.i
```

## Expected Results

| Leg | Inputs changed from the deck | Check |
|---|---|---|
| `bare` | the `erf.radiation.seb_snow_*` lines removed | reference for the next two legs |
| `no_snow` | `seb_snow_initial_swe_kg_m2 = 0` | last 2D plotfile equal to the `bare` leg's (`fcompare`): the snow layer without snow changes nothing |
| `melt` | none | every step: `seb_t_sfc` = 273.16 K (Eq. 12); `seb_snow_swe - 50 = snowfall - sublimation - melt` (Eq. 6); the step's sublimation = `dt max(LE, 0) / L_v * p_ng` (Eq. 7); `seb_sw_net` = the bare leg's times `(1 - alpha_t) / (1 - alpha_g)` (Eq. 8) |
| `low_bound` | `seb_prognostic_t_max_k = 274` | last 2D plotfile equal to the `melt` leg's (`fcompare`): under snow the upper bound of `T_s` applies after the melt, so the heat above it still melts snow |
| `full_melt` | `seb_snow_initial_swe_kg_m2 = 1`, `seb_snow_albedo = 0.3` (the ground's) | after step 1: no snow left; melt + sublimation = 1 kg/m^2; `seb_t_sfc` below the bare leg's by `L_f (melt + sublimation) / C_s` (16.7 K: the sublimated snow takes `L_f` from the surface too) and above 273.16 K; `seb_q_sfc` above the bare leg's by `1 / (rho_w d_s)` = 0.01 |
| `bare`, `melt`, `full_melt` | none further | every step n >= 1 and cell: `seb_ground_heat_flux` = `C_s (2 pi / tau) (seb_t_sfc - seb_t_deep)` of the plotfile one step earlier, the heat the last update conducted into the deep soil (positive into the ground; the deck's deep soil is at 300 K, so it is negative under the snow); -999 at step 0, before any update |
| `restart` | checkpoint at step 5, restart to step 10 | last 2D plotfile equal to the `melt` leg's (`fcompare`) |
| `veg` | `seb_vegetation_type = 10`, `seb_soil_type = 3`, `seb_leaf_area_index = 2`, `seb_surface_layer_uses_skin` and `_uses_moisture` | the `melt` leg's four checks with the canopy in the balance; an upward `LE` is not required, so the sublimation check holds for either sign |
| `rough` | `seb_snow_roughness = true`, `seb_snow_roughness_length_m = 0.002` | every step and cell: `z0 = (1 - p) 0.1 + p 0.002` with `p = W_n / (W_n + W_crn + 0.408 g 0.1)` (Eqs. 9-10) and `W_n` of the step before; the `melt` leg's `z0` stays 0.1; `u_star` below the `melt` leg's; the melting point and the budget |
| `rough_restart` | the `rough` leg with a checkpoint at step 5, restart to step 10 | last 2D plotfile equal to the `rough` leg's (`fcompare`) |
| `rough_restart_off` | the `rough` leg to step 5, then restarted without `seb_snow_roughness` | `z0` is the blend at step 4 and 0.1 in every plotfile from the restart on: the checkpoint holds `z0`, and the restart puts the snow-free value back |
| `rough_two_level` | the `rough` leg with the second level of `two_level` | Eqs. 9-10 on the cells of the finest data along x; the last plotfile has level 1 |
| `ageing` | `seb_snow_ageing_enable = true`, `seb_snow_initial_density_kg_m3 = 200`, `seb_snow_thermal_swe_kg_m2 = 70` | every step and cell, with the snow, the density and the snow albedo of the plotfile one step earlier: the budget and the sublimation as in `melt`; the density increment `(300 - rho_n)(1 - exp(-0.24 dt / 86400))` (Eq. 13); `seb_t_sfc` above 273.16 K with snow on the ground, where the `melt` leg is at 273.16 K; the albedo increment `(0.50 - alpha_n)(1 - exp(-0.24 dt / 86400))` (Eq. 19); the step's melt `(m / L_f)(T_s - T_00) / (1 - m / C)` with `m = min(p_nc / C_n, C)` (Eqs. 14-17 and 24); `seb_sw_net` and `seb_albedo` with the snow albedo of the column (Eq. 8); `seb_ground_heat_flux` = `C (2 pi / tau) (seb_t_sfc - seb_t_deep)` with the heat capacity `C` of the surface with its snow (Eq. 16) |
| `ageing_restart` | the `ageing` leg with a checkpoint at step 5, restart to step 10 | last 2D plotfile equal to the `ageing` leg's (`fcompare`): the density and the albedo are checkpointed (no snow falls in this deck, so the snowfall since the last refresh is zero here; the unit test `StateCarriesDensityAndAlbedoThroughStepAlbedoAndRestart` restarts a non-zero value) |
| `ageing_step_warning` | two steps of the `ageing` leg with `seb_restore_timescale_s = 5` | the warning that the step is above the estimated stable step of the balance under new snow is printed once; the `ageing` leg does not print it |
| `ageing_veg` | the `veg` leg with the three inputs of `ageing`, `seb_vegetation_fraction = 0.6` and `seb_deep_prognostic_enable = true` (the deep reservoir; the canopy legs need it) | the checks of `ageing` with the vegetation fraction of the plotfile (`seb_veg_fraction`, which must be between 0 and 1) in `C`; the shortwave check is left to `seb_albedo` |
| `canopy` | the `ageing_veg` leg with `seb_snow_canopy_masking = true` (grassland, `Z0MVT` = 0.12 m; the deep soil starts at the deck's 300 K, a stress case) | every step and cell, with the snow, the density and `T_deep` of the plotfile one step earlier: the budget; `seb_t_deep` relaxed toward the new `T_s` by `1 - exp(-dt / tau)` (NP89 Eq. 6); as a precondition, the apparent vegetation fraction formed by the checker, `veg = veg_0 (1 - h / (h + 5 z_0))`, `h = W_n / rho_n` (Eqs. 20-21), lies away from 0 and from `veg_0`; `seb_albedo` = `(1 - veg)(1 - p_ng) alpha_g + (1 - veg) p_ng alpha_n + veg alpha_g` (Eq. 22), away from Eq. 8; `seb_ground_heat_flux` with `C` of Eq. 16 and `veg`; the melt of Eqs. 23-24 with `T_n = (1 - veg) T_s* + veg T_deep` (`T_deep` at the start of the step), in its branch: `T_s = 273.16 K` and `a (T_n - T_00) >= C (T_s* - T_00)` where the heat of the surface caps it, the closed form otherwise; the leg starts uncapped (the skin starts at 299 K) and needs at least one capped cell-step |
| `canopy_cold` | the `canopy` leg with the deep soil starting at `seb_t_deep_default = 273.16` | the checks of `canopy`, with every step in the closed form of Eqs. 23-24 and `T_n` away from `T_s*` |
| `canopy_restart` | the `canopy_cold` leg with a checkpoint at step 5, restart to step 10 | last 2D plotfile equal to the `canopy_cold` leg's (`fcompare`): the apparent fraction is formed again from the snow and the surface layer's field |
| `ageing_two_level` | the `ageing` leg with the second level of `two_level` | the density, the albedo, the snow and `seb_t_sfc` on every cell of the finest data equal the `ageing` leg's; the density is above that of the start; the last plotfile has level 1 |
| `two_level` | a second level over the middle half of x after step 5 | the melting point and the budget on every cell of the finest data; the snow and the melt total there equal the `melt` leg's; the last plotfile has level 1 |

Equation numbers are those of Douville et al. (1995). `p_ng = W_n / (W_n + W_crn)` uses the
snow at the start of the step, `alpha_t = alpha_g + (alpha_n - alpha_g) p_ng`.

The start-up checks of the snow inputs have one abort test each
(`TwoStream_SEBSnowAbort*` in `Tests/CTestList.cmake`).

The checker prints the old-vs-new table of the roughness: `z0`, `u_star` and the melt total
of the `melt` leg (roughness unchanged by snow) beside the `rough` leg's. It prints a second
table for the ageing: the surface temperature and the melt total of the `melt` leg beside the
`ageing` leg's, with the snow density and the snow albedo. A third and a fourth table, for
the canopy legs, put the surface temperature, the melt total and the albedo of the
`ageing_veg` leg beside those of `canopy` and `canopy_cold` (`ageing_veg` and `canopy` share
one list of inputs apart from the switch; `canopy_cold` also starts the deep soil at 273.16 K).

In the ageing checks `p_nc = min(1, W_n / W_1)`, `1 / C_n = sqrt(lambda_n c_n tau / pi) / 2`
with `lambda_n = 2.22 (rho_n / 1000)^1.88` and `c_n = 2106 rho_n` (the specific heat of ice of
Boone et al. 2000, Table 1), and `C = C_s + (1 - veg) p_nc (1 / C_n - C_s)`.

The land-use map of `erf.most.roughness_type_land = vegetation_table` under the snow needs a
NetCDF build and an initial file; the unit test
`ForceRestoreSnow.StateRoughnessBlendsLandColumnsAndLeavesWaterMarkers` covers the blend
on a field with different roughness per column and with water columns.

Frozen precipitation reaching the snow layer is covered by the unit tests
(`ForceRestoreSnow*` in `Tests/Unit/Radiation/ERF_GTestForceRestoreSnow.cpp`); this deck's
Kessler scheme makes none. The same holds for the parts of the ageing that need snowfall or a
surface below freezing: the density of a pack that takes new snow, the albedo refresh after
10 kg/m^2 of snowfall, and the slow albedo decrease of Eq. 18 are covered by the unit tests
`ForceRestoreSnowAgeing*`. The canopy masking with a land-use map, a nearly buried canopy
(5000 kg/m^2 on a 0.06 m canopy), a surface below 273.16 K over a warm deep soil and the
snow on bare ground are covered by `ForceRestoreSnowCanopy*` and `SEBTypeMaps*` (the
roughness length of each column's category). No leg runs the canopy masking on two levels.

## CTest

`TwoStream_SEBSnow` (labels `regression`, `radiation`), and the abort tests
`TwoStream_SEBSnowAbort*`.

## Reference

Douville, H., J.-F. Royer, and J.-F. Mahfouf, 1995: A new snow parameterization for the
Meteo-France climate model. Part I: validation in stand-alone experiments. *Climate
Dynamics*, 12, 21-35.

Boone, A., V. Masson, T. Meyers, and J. Noilhan, 2000: The influence of the inclusion of soil
freezing on simulations by a soil-vegetation-atmosphere transfer scheme. *Journal of Applied
Meteorology*, 39, 1544-1569 (Table 1: the specific heat and the density of ice).
