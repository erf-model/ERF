# WRFInput_SEBSurfaceMaps

## Purpose

Without a land model the two-stream radiation and its force-restore surface energy balance
used one shortwave albedo (`erf.radiation.surface_albedo_sw`) and one longwave emissivity
(`erf.radiation.surface_emissivity_lw`) for the ground of every column. A wrfinput file
carries both per column, and ERF already holds them (`WRFInput_SurfaceFields`).

- With `erf.radiation.seb_albedo_from_file = true` the ground of a column takes the file's
  `ALBBCK` (the snow-free albedo), or `ALBEDO` when the file has no `ALBBCK`.
- With `erf.radiation.seb_emissivity_from_file = true` it takes the file's `EMISS`.

Land and water columns alike. Both defaults are `false`, and then every column holds the
two inputs as before.

This case checks the two fields column by column against the file, at the start, after a
step, on a second level, after a regrid and after a restart. It checks the absorbed
shortwave and longwave of the step against closed forms. It checks that the run stops, with
a message that names the input, when the file cannot give the field.

## Files

| File | Role |
| --- | --- |
| `WRFInput_SEBSurfaceMaps.i` | One level, 12 x 8 x 8 cells in two boxes, `max_step = 1`, two-stream radiation with `seb_prognostic_enable` and `seb_use_radiation_fluxes`, a fixed sun (cosine of the zenith angle 0.5), the default optics of the layers (they do not scatter), `surface_albedo_sw = 0.75`, `surface_emissivity_lw = 0.5`, both inputs on; writes `seb_albedo`, `seb_emissivity`, `seb_sw_net`, `seb_lw_net` and `seb_t_sfc` to the 2D plotfiles `plt2d00000` and `plt2d00001` |
| `make_wrfinput.py` | Writes `wrfinput_d01` and `wrflowinp_d01`; `--no-albbck`, `--no-albedo` and `--no-emiss` leave a field out; `--bad FIELD VALUE` puts the value in the column (8, 5); `--uniform` writes one albedo and one emissivity for every column; `--nest` also writes `wrfinput_d02` and `wrflowinp_d02` for a second level, `--nest-no-emiss` leaves `EMISS` out of that file, and `--nest-albedo-only` writes its albedo as `ALBEDO` with no `ALBBCK` |
| `check_maps.py` | Compares `seb_albedo` and `seb_emissivity` of every column of a plotfile with the formulas in `make_wrfinput.py`; checks the closed forms of the absorbed fluxes; compares two plotfiles; looks for a message in a log |

## Data and acknowledgements

None is downloaded and none is redistributed. `make_wrfinput.py` writes the files, with
`i`, `j` the column indices from zero:

- `ALBBCK = 0.125 + 0.03125 i + 0.015625 j`, so 0.125 to 0.578125.
- `ALBEDO = ALBBCK + 0.0625`, so a column shows which of the two it holds.
- `EMISS = 0.875 + 0.0078125 i - 0.00390625 j`, so 0.84765625 to 0.9609375.
- `LANDMASK = 0` (water) where `i >= 6` and `j <= 2`: 18 of the 96 columns, in both boxes of
  the deck (the boxes meet between `i = 7` and `i = 8`).
- With `--nest`, `wrfinput_d02` covers the level 0 columns 2..5 x 2..5 with 8 x 8 columns
  refined by 2. Its `ALBBCK = 0.5 + 0.015625 I + 0.0078125 J` and
  `EMISS = 0.75 + 0.00390625 I + 0.001953125 J`, with `I`, `J` the fine column indices of
  the whole domain (4..11), so they differ from the level 0 fields everywhere.
- With `--uniform`, `ALBBCK = ALBEDO = 0.25` and `EMISS = 0.9375` in every column, all land.

Every value is exact in single precision. The deck's inputs 0.75 and 0.5 are values the
fields never take.

## How to run

Needs ERF built with NetCDF, and Python with `netCDF4` and `numpy`. `check_maps.py` reads
the plotfiles with `Exec/Tools/erf_plotfile.py`.

```bash
python3 make_wrfinput.py
./erf_exec WRFInput_SEBSurfaceMaps.i > run.log
python3 check_maps.py file plt2d00000 --log run.log --count 96
python3 check_maps.py file plt2d00001
python3 check_maps.py fluxes plt2d00001
```

## Expected Results

The log holds one line per level and input:

```
ERF::init_seb_surface_maps: level 0: erf.radiation.seb_albedo_from_file = true: the ground of 96 column(s), land and water, takes the ALBBCK of the initial file (0.125 to 0.578125) in place of erf.radiation.surface_albedo_sw = 0.75.
ERF::init_seb_surface_maps: level 0: erf.radiation.seb_emissivity_from_file = true: the ground of 96 column(s), land and water, takes the EMISS of the initial file (0.84765625 to 0.9609375) in place of erf.radiation.surface_emissivity_lw = 0.5.
```

| Column | `seb_albedo` | `seb_emissivity` |
| --- | --- | --- |
| any, for example (0, 0), (8, 1), (8, 5), (11, 7) | `ALBBCK`: 0.125, 0.390625, 0.453125, 0.578125 | `EMISS`: 0.875, 0.93359375, 0.91796875, 0.93359375 |
| any, with `--no-albbck` | `ALBBCK + 0.0625` | as above |
| any, with both inputs `false` | 0.75 | 0.5 |

The check of the two fields is exact: no tolerance. They hold the same values at step 0 and
at step 1.

**Closed forms.** The land columns share the atmosphere and the first skin temperature
(`erf.rad_t_sfc = 300` K), and the default optics of the layers do not scatter, so the shortwave and the
longwave that reach the ground are the same in every land column. Then

- `seb_sw_net / (1 - seb_albedo)` is one value, the shortwave that reaches the ground, and
- `seb_lw_net / seb_emissivity` is one value, the downward longwave minus `sigma T_s^4`,

over the 78 land columns. `check_maps.py fluxes` requires each to be one value to a relative
1e-12, the first above 100 W/m^2 and the second below -5 W/m^2. The water columns are left
out: their surface temperature is the file's sea surface temperature.

**The map against the input.** `WRFInput_SEBSurfaceMaps_UniformAsInputs` runs two steps
twice on the `--uniform` file: once with the two inputs on and the deck's 0.75 and 0.5, and
once with them off and `surface_albedo_sw = 0.25`, `surface_emissivity_lw = 0.9375`. The
five fields of the two runs are the same bit for bit.

With a second level, refined by 2 and without a file of its own, a fine column holds the
value of the level 0 column it lies in, also after a regrid made or moved the level, and
also when the level's boxes do not span the column, so that it takes its radiation from
level 0 and never sweeps. The log
line of the level says "of the level below". With a second level that reads `wrfinput_d02`,
a fine column holds that file's fields and level 0 keeps its own under the nest: the fields
are not averaged down.

A restart reads the fields from the checkpoint (`WRFSfc_ALBBCK`, `WRFSfc_EMISS`) and not
from the file; the log line says "of the checkpoint". The plotfiles of the restarted run and
of the run that was not interrupted are the same bit for bit.

With `erf.radiation.seb_use_radiation_fluxes = false` the two fields still hold the file's
values, and the log holds a NOTE: the balance then takes its net fluxes from the
`seb_*_flux_default` inputs, so the fields act on the sweep only.

With one `ALBBCK` of 1.5 and `ALBEDO` in the file, the reader drops `ALBBCK` and the albedo
is `ALBEDO`.

**With the snow layer** (`erf.radiation.seb_snow_enable = true`) the snow albedo is blended
onto the file's `ALBBCK` of each land column in every sweep, as it is onto the input:
`(1 - p) ALBBCK + p alpha_n` with `p = W_n / (W_n + W_crn)`. `WRFInput_SEBSurfaceMaps_Snow`
starts with `W_n = 30` kg/m^2, `W_crn = 10` kg/m^2 and `alpha_n = 0.7`, so `p = 0.75` in the
first sweep: column (0, 0) holds 0.125 at step 0 and 0.55625 at step 1. A water column
keeps `ALBBCK`. The check allows a relative 1e-14 for the blend. A file without `ALBBCK`
stops the run: `ALBEDO` may already hold the snow of the file's time.

The run stops at start-up, with the message below, when

| Case | Message holds |
| --- | --- |
| the file has no `ALBBCK` and no `ALBEDO`, or `ALBBCK` has a value of 1.5 and there is no `ALBEDO`, or there is no file | `erf.radiation.seb_albedo_from_file = true: the initial file gave level 0 no usable ALBBCK or ALBEDO` |
| the file has no `EMISS`, or `EMISS` has a value of -0.5 | `erf.radiation.seb_emissivity_from_file = true: the initial file gave level 0 no usable EMISS` |
| the nest's file has no `EMISS` | `erf.radiation.seb_emissivity_from_file = true: the initial file gave level 1 no usable EMISS` |
| the input is set for the first time on a restart, and the checkpoint has no `EMISS` | `erf.radiation.seb_emissivity_from_file = true: the checkpoint holds for level 0 no usable EMISS` |
| the snow layer is on and the file has no `ALBBCK` | `erf.radiation.seb_snow_enable = true: the initial file gave level 0 no usable ALBBCK, the snow-free albedo the snow albedo is blended onto` |
| `erf.radiation.surface_albedo_sw_diffuse` is given | `erf.radiation.surface_albedo_sw_diffuse cannot be given with erf.radiation.seb_albedo_from_file = true` |
| the radiation model is not `TwoStream` | `needs erf.radiation_model = TwoStream` |
| `seb_prognostic_enable` is `false` | `needs erf.radiation.seb_prognostic_enable = true` |

Not covered here:

- The stop with a land-surface, urban or surface model: those need soil fields this file
  does not have.
- A wrfout file written by WRF. The fields are generated here.

## CTest

| Test | What differs | Check |
| --- | --- | --- |
| `WRFInput_SEBSurfaceMaps` | the deck | both fields at steps 0 and 1, the log's 96 columns, the closed forms |
| `WRFInput_SEBSurfaceMaps_Off` | both inputs `false` | every column holds 0.75 and 0.5; no log line |
| `WRFInput_SEBSurfaceMaps_AlbedoOnly` | no `EMISS` in the file, emissivity input `false` | albedo from the file, emissivity 0.5 |
| `WRFInput_SEBSurfaceMaps_EmissivityOnly` | no albedo in the file, albedo input `false` | emissivity from the file, albedo 0.75 |
| `WRFInput_SEBSurfaceMaps_NoALBBCK` | no `ALBBCK` in the file | albedo is `ALBEDO`; the log names it |
| `WRFInput_SEBSurfaceMaps_UniformAsInputs` | uniform file; second run with the values as inputs | the two runs are the same bit for bit after two steps |
| `WRFInput_SEBSurfaceMaps_TaggedLevel` | a second level without a file | level 1 holds the level 0 column's values; 96 and 64 columns |
| `WRFInput_SEBSurfaceMaps_Regrid` | the level is made after step 1 and moved after step 2 | level 1 at steps 2 and 3 |
| `WRFInput_SEBSurfaceMaps_PartialDepthRegrid` | as `_Regrid`, with boxes 300 m deep in the 800 m domain | level 1 at steps 2 and 3 |
| `WRFInput_SEBSurfaceMaps_Nested` | a second level with `wrfinput_d02` | level 1 holds that file's fields |
| `WRFInput_SEBSurfaceMaps_Nested_MixedAlbedo` | the nest's file holds `ALBEDO` and no `ALBBCK` | level 1 holds that file's fields; the log warns that the levels hold different kinds, and the log of `_Nested` has no such warning |
| `WRFInput_SEBSurfaceMaps_FluxDefaults` | `seb_use_radiation_fluxes = false` | both fields at steps 0 and 1; the NOTE |
| `WRFInput_SEBSurfaceMaps_ALBBCKOutside` | one `ALBBCK` of 1.5, `ALBEDO` in the file | albedo is `ALBEDO` |
| `WRFInput_SEBSurfaceMaps_Restart` | checkpoint after step 1, restart | same plotfile at step 2; the log names the checkpoint |
| `WRFInput_SEBSurfaceMaps_Snow` | the snow layer with 30 kg/m^2 of snow | the file's albedo at step 0, the blend on land and the file's on water at step 1 |
| `WRFInput_SEBSurfaceMaps_Snow_NoALBBCK` | the snow layer, no `ALBBCK` in the file | the run stops with the message |
| `WRFInput_SEBSurfaceMaps_NoAlbedo`, `_AlbedoOutside`, `_NoFile` | no usable albedo | the run stops with the message |
| `WRFInput_SEBSurfaceMaps_NoEMISS`, `_EmissivityOutside`, `_Nested_NoEMISS`, `_Restart_NoEMISS` | no usable `EMISS`: level 0, the nest's file, the checkpoint | the run stops with the message |
| `WRFInput_SEBSurfaceMaps_DiffuseAlbedo` | a diffuse albedo is given | the run stops with the message |
| `WRFInput_SEBSurfaceMaps_NotTwoStream`, `_NotPrognostic`, `_EmissivityNotPrognostic` | another radiation model; the balance not prognostic | the run stops with the message |
| `WRFInput_SEBSurfaceMaps_MPI`, `_Nested_MPI`, `_Regrid_MPI`, `_Restart_MPI` | 4, 3, 3 and 3 ranks | as the serial tests |

```bash
ctest -R WRFInput_SEBSurfaceMaps
```
