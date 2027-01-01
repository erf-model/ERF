# TwoStream_SEBTerrainShading

## Purpose

Checks the terrain's shadow and the slope (`erf.topo_shading`, `erf.slope_rad`) on the
two-stream force-restore ground (`erf.radiation.seb_enable` with no land-surface model).
The correction is `TopographicShading` (`Source/Radiation/ERF_TopographicShading.cpp`), which
already shades the ground of SLM and Noah-MP. It gives each column a direct factor F: 0 in the
terrain's shadow, else the cosine of the sun's incidence on the slope over the flat cosine
with `erf.slope_rad`, else 1. The force-restore ground takes it after the sweep:

    sw_net = sw_net(flat) + (F - 1) (1 - a_dir) S_dir,

with S_dir the beam that reaches the column's ground and a_dir its direct albedo. The diffuse
shortwave, the longwave and the sweep itself (its heating and upward fluxes) do not change. With
RRTMGP as the ground's radiation, the ground holds the correction's corrected shortwave down in
place of RRTMGP's.

The terrain is a ridge along y, 100 m high with an e-folding half-width of 150 m
(`make_terrain.py`), on 16 x 4 x 16 cells. The sun is fixed in the east, 69.5 degrees from the
zenith. Its elevation's tangent, 0.37, is below the ridge's steepest slope, 0.57, so the steep
part of the west slope faces away from the sun, and the ridge shades the ground west of it.
The east slope faces the sun, with F up to 2.09; 12 of the 64 columns are in shadow. The
direct albedo is 0.3 and the diffuse albedo 0.1, so the check tells the two apart.

## Files

| File | Role |
|---|---|
| `TwoStream_SEBTerrainShading.i` | The deck, without the two inputs (the `off` leg). |
| `RRTMGP_SEBTerrainShading.i` | The same deck with RRTMGP (its AMReX backend) as the ground's radiation. |
| `terrain.txt` | The ridge in ERF's text terrain format, written by `make_terrain.py`. |
| `buildings.txt` | A 30 m wall of immersed buildings along y between x = 650 and 700 m (heights above z = 0), for the `bld` legs, written by `make_terrain.py`. |
| `make_terrain.py` | Writes `terrain.txt` and `buildings.txt`. |
| `input_sounding` | The sounding of `TwoStream_SEBSoilC1`. |
| `check_two_stream_seb_terrain_shading.py` | Reads the 2D plotfiles with `Exec/Tools/erf_plotfile.py` and checks the relation above per column. |
| `../../RunTwoStreamSEBTerrainShading.cmake` | Runs the legs, the `fcompare` comparison and the checker. |

## Data and acknowledgements

No downloaded data. The terrain is analytic. The RRTMGP legs read the RRTMGP tables of the
RRTMGP submodule (Submodules/RRTMGP, from E3SM-Project/rte-rrtmgp; thanks to its developers);
the runner links them and nothing is copied into this folder.

## How to run

With CTest, from a build directory configured with `-DERF_ENABLE_TESTS=ON` and
`-DERF_ENABLE_FCOMPARE=ON`, after building `erf_exec` and `fcompare`:

```bash
ctest -R TwoStream_SEBTerrainShading --output-on-failure
```

By hand, with `terrain.txt` and `input_sounding` in the run directory:

```bash
mpiexec -n 1 ./erf_exec TwoStream_SEBTerrainShading.i erf.topo_shading=true erf.slope_rad=true
```

## Expected Results

| Leg | Inputs changed from the deck | Check |
|---|---|---|
| `on` / `off` | `on`: both inputs; `off`: none; 1 step each | in every column, `seb_sw_net(on) - seb_sw_net(off)` = `(1 - seb_albedo) (surface_sw_flux_dn - unshaded_sw_flux_dn)` to 1e-9 W/m^2, with `seb_albedo` the direct albedo; F equal to the ridge's closed form to 1e-4 in every column, and the column at x = 175 m, which faces the sun, in the cast shadow; some columns with F = 0 and some with F > 1.05 |
| `slope` / `off` | `slope`: `erf.slope_rad` alone | the same relation; F = `terrain_incidence` / 0.35 and the closed form without shadow in every column, below 0.95 in some and above 1.05 in others |
| `bld_on` / `bld_off` | the pair with the buildings of `buildings.txt` in both legs (`erf.ibseb.two_stream_buildings`) | under the buildings (`seb_surface_heat_capacity` = -999, where the balance does not run: a footprint or water, and the deck has none) the net shortwave is 0 in both legs; in their shadow (`ibseb_ground_shadow`) it does not change, whatever F, with some shadowed columns on the slope facing the sun (F > 1.05); elsewhere the pair's relation |
| `lev_on` / `lev_off` | the pair with a level 1 over x in [200, 600] m, the whole depth, subcycled | the relation on the 128 columns of level 1 |
| `run` / `restart` | both inputs, 4 steps straight and restarted from the checkpoint of step 2 | last 2D plotfile equal to the straight run's (`fcompare`) |
| `rrtmgp_held` / `rrtmgp_restart` | the RRTMGP deck with both inputs and RRTMGP every third step, 4 steps straight and restarted from the checkpoint of step 3 | `seb_sw_down` = `surface_sw_flux_dn` in each plotfile (held between calls); last 2D plotfile equal (`fcompare`) |
| `rrtmgp_on` / `rrtmgp_off` | `RRTMGP_SEBTerrainShading.i` (RRTMGP every step), with and without both inputs, 1 step; only in NetCDF builds with RRTMGP's tables | `seb_sw_down(on)` = `surface_sw_flux_dn`, `seb_sw_down(off)` = `unshaded_sw_flux_dn`, and `seb_sw_net` = `(1 - seb_albedo) seb_sw_down` in both, to 1e-9 W/m^2; a shadow and a factor above 1.05 |

In the TwoStream pairs the relation holds to 6e-14 W/m^2, and in the RRTMGP legs exactly.
With `erf.slope_rad` alone the factor runs from 0 (slopes facing away from the sun) to 2.09.
ERF samples each terrain node 1 mm inside the file's interval, which moves the factor of
the two columns beside the crest by 2e-5 from the closed form; hence the 1e-4.

The `bld` legs cover the building cover and the correction together. The wall covers 4
columns (one x position, all four y). The immersed-boundary shadow covers 24 others: the 4
columns just west of the wall, on the slope facing the sun (F = 1.57), and 20 on the ridge's
west side, which the immersed-boundary balance also marks as shaded (F = 0 in the terrain's
shadow, 0.72 beside it). The deck's sky scatters no light (the single-scattering albedo is 0
by default), so the ground takes no diffuse shortwave and a shadowed column takes 0, as a
footprint does; the checker tells the footprints apart by their heat capacity, which is -999
where the balance does not run (a footprint or water; the deck has no water). In the shadow the beam goes once: removing it for the building's shadow and then
adding (F - 1) times it as well moves the net shortwave of those columns by up to 250 W/m^2,
which the check catches.

A restart between two RRTMGP calls calls RRTMGP at its first step, because the
correction's raw forcing is not in the checkpoint (as with a land model); the restart
leg therefore restarts from a checkpoint whose next step calls RRTMGP.

The relation is checked against the correction's own diagnostics (`surface_sw_flux_dn`,
`unshaded_sw_flux_dn`), so it tests that the ground takes the factor the plotfile shows. The
factor itself is the same code as for SLM and Noah-MP, with its own tests.

The abort tests check the start-up messages: `erf.if_building_shading` with the force-restore
ground (`TwoStream_SEBTerrainShadingAbortBuildings`; immersed buildings shade that ground through
`erf.ibseb.two_stream_buildings`), the inputs with
`erf.radiation.seb_use_radiation_fluxes = false` (`TwoStream_SEBTerrainShadingAbortNoRadiationFluxes`),
the inputs with `erf.radiation.sw_enabled = false` (`TwoStream_SEBTerrainShadingAbortNoShortwave`),
and a nest on the ground that stops below the domain top, refused when the level is made
(`TwoStream_SEBTerrainShadingAbortShallowNest`).

## CTest

`TwoStream_SEBTerrainShading` (labels `regression;radiation`) and the four
`TwoStream_SEBTerrainShadingAbort*` tests, in `Tests/CTestList.cmake`.
