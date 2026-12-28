# TwoStream_SEBAlbedo

## Purpose

Checks the two inputs that make the snow-free albedo of the force-restore ground vary
(`Source/LandSurfaceModel/ForceRestore/ERF_SEBSurfaceAlbedo.H`):

- `erf.radiation.seb_albedo_saturated`: the bare soil darkens with the water theta of its
  surface layer (Noah-MP's soil albedo),

      a_soil = min(a_sat + max(0.11 - 0.40 theta, 0), a_dry);

- `erf.radiation.seb_albedo_sun_angle`: the direct beam takes an albedo that depends on the
  cosine mu of the solar zenith angle (Yang et al. 2008, Eq. 14),

      a_direct = a_diffuse 2.14 / (1 + 1.48 mu).

The column is the one of `TwoStream_SEBSoilHeatCapacity`: 4 x 4 x 16 cells, Kessler
microphysics, a fixed sun (mu = 0.5) and surface-layer fluxes, over a loam. The dry albedo is
0.25 and the saturated one 0.15. The surface soil starts at 0.02 and is restored toward a deep
soil of 0.43 with a time scale of 5 s, so within ten steps the albedo goes from the dry value,
along the linear part, to the saturated one.

## Files

| File | Role |
|---|---|
| `TwoStream_SEBAlbedo.i` | The deck, with both inputs. |
| `input_sounding` | The sounding of `TwoStream_SEBSoilHeatCapacity`. |
| `check_two_stream_seb_albedo.py` | Reads the 2D plotfiles with `Exec/Tools/erf_plotfile.py` and checks them per column against its own copy of the formulas. |
| `../../RunTwoStreamSEBAlbedo.cmake` | Runs the legs, the `fcompare` comparisons and the checker. |

## Data and acknowledgements

No downloaded data, and none is redistributed. The formulas are those of

- Yang, F., K. Mitchell, Y.-T. Hou, Y. Dai, X. Zeng, Z. Wang and X.-Z. Liang, 2008: Dependence
  of land surface albedo on solar zenith angle: Observations and model parameterization. J.
  Appl. Meteor. Climatol., 47, 2963-2982, doi:10.1175/2008JAMC1843.1. Their fit uses
  measurements of the ARM and SURFRAD networks; thanks to the authors and to both networks.
- He, C., and coauthors, 2023: The community Noah-MP land surface modeling system technical
  description version 5.0. NCAR/TN-575+STR, Eqs. 3.6.53-3.6.54; thanks to the Noah-MP
  developers at NCAR.

## How to run

With CTest and Python, from a build directory configured with `-DERF_ENABLE_MPI=ON`,
`-DERF_ENABLE_TESTS=ON` and `-DERF_ENABLE_FCOMPARE=ON`, after building `erf_exec` and `fcompare`:

```bash
ctest -R TwoStream_SEBAlbedo --output-on-failure
```

By hand, the deck runs as it is (the `wet` leg):

```bash
mpiexec -n 1 ./erf_exec TwoStream_SEBAlbedo.i max_step=10
```

## Expected Results

| Leg | Inputs changed from the deck | Check |
|---|---|---|
| `off` | both inputs left out, 3 steps | `seb_albedo` is `surface_albedo_sw` and `seb_albedo_dir` holds -999 |
| `wet` | none, 10 steps | both albedos are the formulas' at the soil water of the plotfile before, to 1e-12; the dry, linear and saturated parts all occur; `seb_sw_net` / (1 - direct albedo) equals the shortwave down of the `off` leg (no scattering: all of it is beam) |
| `restart` | checkpoint at step 5, restart to step 10 | last 2D plotfile equal to the `wet` leg's (`fcompare`) |
| `calendar` | the sun of 1 April, 15 UTC, at 40 N, 105 W, 1 step | mu read back from the two albedos is that of a separate solar formula (mean sun, no equation of time, as in ERF) to 0.003 |
| `two_level` | a level 1 over the middle half of x, made after step 5, regridded every step | the `wet` checks on both levels |
| `veg_off`, `veg` | the `TwoStream_SEBLeafAreaDate` deck (75 % cropland grass) without and with both inputs | the vegetated fraction keeps 0.25; the canopy resistance, which reads the shortwave down, is that without the inputs to 0.1 % |
| `veg_diffuse`, `veg_restart` | `veg` with scattering, straight and across a restart at step 5 | last 2D plotfile equal (`fcompare`) |
| `nest` | the `TwoStream_PrognosticSEBShallowNestSurfaceLayer` deck with both inputs and scattering | level 0's albedos are the formulas'; albedos, soil water and net shortwave of the nest's columns are those of level 0 |

The abort tests `TwoStream_SEBAlbedoAbort*` check the start-up messages: without the
force-restore ground, without
`seb_prognostic_enable`, without `seb_use_radiation_fluxes`, with `surface_albedo_sw_diffuse`,
a saturated albedo not in [0, `surface_albedo_sw`), with `seb_albedo_from_file`, without the
shortwave, the sun's angle with an albedo above 1/2.14, the sun's angle alone without its balance,
the sun's angle with `erf.slope_rad` (on the `TwoStream_SEBTerrainShading` deck),
and the notes for a soil without water and for a dry albedo more than 0.11 above the
saturated one, which is not reached.

## CTest

`TwoStream_SEBAlbedo` (labels `regression;radiation`) and the fourteen `TwoStream_SEBAlbedoAbort*`
tests, in `Tests/CTestList.cmake`.
