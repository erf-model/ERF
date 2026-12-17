# TwoStream_SEBSoilC1

## Purpose

Checks C1 of the force-restore surface soil water formed from the soil and the surface water
(`erf.radiation.seb_moisture_c1_from_soil`, `SEBMoistureC1` in
`Source/LandSurfaceModel/ForceRestore/ERF_SimplifiedSEB.H`). Without the input the surface
water loses the whole latent heat flux with C1 = 1. With it, it follows Noilhan and Planton
(1989), Eq. 11,

    dq_s/dt = C1 (P - E_g) / (rho_w d_s) - (q_s - q_deep) / tau_q,

with E_g the evaporation from the bare soil; the transpiration does not enter it (the paper
takes it from the root zone, Eq. 12: here the deep reservoir). Each land column takes
their Eq. 19,

    C1 = C1sat (d_s / 0.1 m) (w_sat / w)^(b/2 + 1),   w = min(w_sat, max(w_wilt, q_s)),

with C1sat of their Table 2 for the soil texture of its Noah-MP category and Noah-MP's
porosity w_sat, wilting point w_wilt and exponent b. The C1 term is integrated over the step
for the step's flux: the evaporation from the bare soil (the surface layer's bare-soil share
s of the latent heat, `seb_ground_evaporation_share`), and the rain and snow water the
force-restore hydrology adds, up to the porosity of the column's soil.

The column is the one of `TwoStream_SEBSurfaceLayerFluxes`: 4 x 4 x 16 cells, Kessler
microphysics, a fixed sun and surface-layer fluxes, over a loam (Noah-MP soil category 6).
The surface water starts at 0.20, where C1 = 3.30.

## Files

| File | Role |
|---|---|
| `TwoStream_SEBSoilC1.i` | The deck: loam, surface water 0.20, the input on. |
| `../TwoStream_SEBLeafAreaDate/TwoStream_SEBLeafAreaDate.i` | The deck of the `veg_on` / `veg_off` pair: loam under grassland (Noah-MP land-use category 10), with the balance's moisture in the surface layer. |
| `input_sounding` | The sounding of `TwoStream_SEBSurfaceLayerFluxes`. |
| `check_two_stream_seb_soil_c1.py` | Reads the 2D plotfiles with `Exec/Tools/erf_plotfile.py` and checks them per column against its own copy of Eq. 19, of Table 2 and of the Noah-MP soil rows (BB, MAXSMC, REFSMC, WLTSMC). It integrates the C1 term with RK4 in 4000 steps, not with the closed form the code uses. |
| `../../RunTwoStreamSEBSoilC1.cmake` | Runs the legs, the `fcompare` comparison and the checker. |

## Data and acknowledgements

No downloaded data. The soil rows of each category are those of Noah-MP's `NoahmpTable.TBL`
(Submodules/Noah-MP, with the Noah-MP model; thanks to its developers at NCAR), copied into
the checker so it does not read the table ERF reads. The `map` leg builds its wrfinput file
with `Tests/test_files/WRFInput_SEBTypeMaps/make_wrfinput.py`; no WRF output is
redistributed.

C1sat and Eq. 19 are those of Noilhan, J. and S. Planton, 1989: A simple parameterization
of land surface processes for meteorological models. Mon. Wea. Rev., 117, 536-549.

## How to run

With CTest, from a build directory configured with `-DERF_ENABLE_TESTS=ON` and
`-DERF_ENABLE_FCOMPARE=ON`, after building `erf_exec` and `fcompare`:

```bash
ctest -R TwoStream_SEBSoilC1 --output-on-failure
```

By hand, the deck runs as it is (the `on` leg):

```bash
mpiexec -n 1 ./erf_exec TwoStream_SEBSoilC1.i max_step=10
```

## Expected Results

| Leg | Inputs changed from the deck | Check |
|---|---|---|
| `on` | none, 10 steps | every plotfile and column: `seb_moisture_c1` = C1(`seb_q_sfc`) to 1e-12; q_s changes over the run, and C1 differs from 1 by more than 10 % (3.30 at the start) |
| `off` | the input off, 1 step | `seb_moisture_c1` = 1 |
| `on` / `off` | step 1 of each, from the same state | with R = dt (q_s0 - q_deep) / tau_q, the `off` leg's water of the step x = q_s1(off) - q_s0 + R and its evaporation x_e = -LE dt / (L_v rho_w d_s), and A(q, y) the RK4 solution of dq/dy = C1(q): q_mid = A(q_s0, s x_e) + (1 - s) x_e - R and q_s1(on) = A(q_mid, x - x_e) to 1e-8 of the change in every column, with s = 1 (no canopy) |
| `melt_on` / `melt_off` | the same pair under 1 kg/m^2 of snow, which melts out in the step, with `seb_precipitation_source = microphysics` | the same relation, with at least 5e-3 of water in the step (the melt water through the hydrology) |
| `veg_on` / `veg_off` | the same pair on the grassland deck, 1 step | the same relation with s read from `seb_ground_evaporation_share` of the `veg_on` leg, which must lie in (0.05, 0.99): C1 takes the bare-soil part only, and the transpiration (1 - s) does not leave the surface layer |
| `veg_melt_on` / `veg_melt_off` | the `veg` pair under the melt legs' snow, 1 step | the same relation, where the snow's sublimation (`seb_snow_sublimation_total` of the `veg_melt_on` leg) returns to the surface layer at s only: the balance took only s E from q_s, and the leg without the input returns all of it |
| `restart` | checkpoint at step 5, restart to step 10 | last 2D plotfile equal to the `on` leg's (`fcompare`) |
| `veg_run` / `veg_restart` | the grassland deck with the input, 10 steps straight and restarted from the checkpoint of step 5 | the other 10 2D plotfiles of the restart leg equal to the straight run's (`fcompare`); in the one written at the restart, q_s, q_deep and C1 bit for bit, and the share -999 in every column (it is not part of the checkpoint) where the straight run's is below 1 (`same`); its `seb_lh` is the default there, since the latent heat is not part of the checkpoint either |
| `two_level` | a level 1 over the middle half of x, made after step 5, regridded every step, no subcycling | the `on` checks on level 0 and level 1 |
| `map` | the `WRFInput_SEBTypeMaps` deck with `seb_soil_type_from_file` and the input, 1 step | each land column (LANDMASK 1) takes C1 of its ISLTYP, 1 for a category without a Table 2 texture, the input category's for a category that is not usable; a water column holds -999; the log's count of land columns that keep C1 = 1 is the file's. Run only with NetCDF and Python's netCDF4 |
| `qmax_loam` / `qmax_silt` / `qmax_silt_loam` | the `map` deck with Kessler rain (`seb_precipitation_source = microphysics`) and `seb_prognostic_q_max = 0.45`, on a loam map (`make_wrfinput.py --uniform`, porosity 0.439), with one silt column (`--land-soil 5`, 0.484, no Table 2 texture) and with one silt-loam column (`--land-soil 4`, 0.476), 1 step | the first two run; the third stops at start-up, naming 0.476 and category 4: the cap must reach the porosity of each category with C1 that holds land columns. Run only with NetCDF and Python's netCDF4 |

In the `on` / `off` pair the relation holds to round-off, in the melt pair to about 5e-15,
and in the vegetated pair (s = 0.944) to about 2e-9. The map leg covers 18 soil categories, 11 of them in Table 2.

The abort tests `TwoStream_SEBSoilC1Abort*` check the start-up messages: the input without
`seb_prognostic_enable`, without `seb_soil_type`, with a category that has no texture in
Table 2 (5), with `seb_soil_freezing_enable`, and with a land-surface model (SLM).

## CTest

`TwoStream_SEBSoilC1` (labels `regression;radiation`) and the five
`TwoStream_SEBSoilC1Abort*` tests, in `Tests/CTestList.cmake`.
