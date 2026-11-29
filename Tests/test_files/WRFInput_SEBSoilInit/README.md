# WRFInput_SEBSoilInit

## Purpose

The two-stream force-restore surface energy balance holds two soil water contents per land
column [m3/m3]: `q_s`, the mean of the top `erf.radiation.seb_moisture_layer_depth_m` of
soil, and `q_deep`, which `q_s` restores toward. Every column started at the two values
`erf.radiation.seb_q_sfc_default` and `seb_q_deep_default`. A wrfinput file carries `SMOIS`,
the water content of each soil layer per column, and `DZS`, the layer thicknesses, and ERF
already reads both.

With `erf.radiation.seb_init_soil_moisture_from_file = true` a land column starts from the
file: `q_s` is the mean of `SMOIS` over the top `seb_moisture_layer_depth_m` (`d1`) and
`q_deep` the mean over the top `seb_deep_layer_depth_m` (`d2`), each layer weighted by the
part of it inside the depth. A water column keeps the defaults: the balance does not run
there. `q_deep` is then kept per column: ERF no longer resets it before each step, a level
without a file takes it from its parent, and the checkpoint holds it (`TwoStream_QDeep`).
The default is `false`, and then every column starts at the defaults as before.

This case checks both fields, column by column, against means the check script works out
on its own: at the start, after two steps, on a second level, and after a restart. It also
checks each condition that stops the run.

## Files

| File | Role |
| --- | --- |
| `WRFInput_SEBSoilInit.i` | One level, 12 x 8 x 8 cells in two boxes, `max_step = 0`, two-stream radiation with `seb_prognostic_enable`, `seb_q_sfc_default = 0.75`, `seb_q_deep_default = 0.875`, `seb_moisture_restore_timescale_s = 4096`, the input on; writes `seb_q_sfc` and `seb_q_deep` to the 2D plotfile `plt2d00000` |
| `make_wrfinput.py` | Writes `wrfinput_d01` and `wrflowinp_d01`; `--all-land` leaves out the water; `--land N VALUE` puts the value in layer `N` of the land column (8, 5) and `--land-west N VALUE` in the land column (2, 5) of the other box; `--water VALUE` puts it in every layer of the water column (8, 1); `--dzs A B C D` sets the layer thicknesses; `--omit NAME ...` leaves variables out; `--tmn` adds `TMN` = 285 K; `--nest` also writes `wrfinput_d02` and `wrflowinp_d02` for a second level |
| `check_soil.py` | Compares `seb_q_sfc` and `seb_q_deep` of every column of the plotfile with the layer means of the formulas in `make_wrfinput.py`; also compares two plotfiles and looks for a message in a log |

## Data and acknowledgements

None is downloaded and none is redistributed. `make_wrfinput.py` writes the files:

- `DZS = 0.125, 0.25, 0.625, 1` [m], top layer first: 2 m of soil in four layers.
- `SMOIS = 0.0625 + 0.015625 n^2 + 0.00390625 i + 0.0078125 j` [m3/m3], with `n` the layer
  from zero at the top and `i`, `j` the column indices from zero: 0.0625 to 0.30078125. It
  is not linear in the layer, so a mean with wrong weights does not give the right value.
  Every number is a sum of powers of two, so the means are exact.
- `LANDMASK = 0` (water) where `i >= 6` and `j <= 2`: 18 of the 96 columns, in both boxes
  of the deck (the boxes meet between `i = 7` and `i = 8`). The other 78 are land.
- With `--nest`, `wrfinput_d02` covers the level 0 columns 2..5 x 2..5 with 8 x 8 columns
  refined by 2. Its `SMOIS = 0.25 + 0.0078125 n^2 + 0.001953125 I + 0.00390625 J`, with
  `I`, `J` the fine column indices of the whole domain (4..11), so it differs from the
  level 0 field everywhere. Its `LANDMASK = 0` in the fine columns (10, 5) and (11, 5): 62
  of the 64 are land.

The defaults 0.75 and 0.875 are values the means never take, so a column shows which of the
two it holds.

## How to run

Needs ERF built with NetCDF, and Python with `netCDF4` and `numpy`. `check_soil.py` reads
the plotfile with `Exec/Tools/erf_plotfile.py`.

```bash
python3 make_wrfinput.py
./erf_exec WRFInput_SEBSoilInit.i max_step=2 > run.log
python3 check_soil.py file plt2d00000 --log run.log --count 78
python3 check_soil.py file plt2d00002 --steps 2
```

## Expected Results

The log holds one line per level that took its file's values:

```
ERF::init_seb_soil_moisture_from_file: level 0: the soil water of 78 land column(s) is the mean of the initial file's SMOIS over the top 0.1 m for q_s (0.0625 to 0.16015625 m3/m3) and over the top 1 m for q_deep (0.10546875 to 0.203125 m3/m3); water columns keep erf.radiation.seb_q_sfc_default = 0.75 and seb_q_deep_default = 0.875. q_deep holds its value in each column; q_s relaxes toward it.
```

With the deck's depths (`d1` = 0.1 m, inside the top layer; `d2` = 1 m, the bottom of the
third layer) the weights are 1, 0, 0, 0 for `q_s` and 0.125, 0.25, 0.625, 0 for `q_deep`,
so `q_deep` is 2.75 x 0.015625 = 0.04296875 above the top layer's value.

| Column | `seb_q_sfc` at step 0 | `seb_q_deep` at step 0 and step 2 |
| --- | --- | --- |
| land, for example (0, 0), (5, 2), (8, 5), (11, 7) | `0.0625 + 0.00390625 i + 0.0078125 j`: 0.0625, 0.09765625, 0.1328125, 0.16015625 | `seb_q_sfc + 0.04296875`: 0.10546875, 0.140625, 0.17578125, 0.203125 |
| water, `i >= 6` and `j <= 2` | 0.75 | 0.875 |
| any column with the input `false` | 0.75 | 0.875 |

The check at step 0 is exact: no tolerance.

The deck has no latent heat flux, so each step is
`q_s <- q_s - (dt / tau_q) (q_s - q_deep)` with `dt` = 1 s and `tau_q` = 4096 s. After two
steps a land column's `q_s` has moved 0.04296875 x (1 - (1 - 1/4096)^2) = 2.098e-5 toward
its own `q_deep`, and `q_deep` has not changed. A run that reset `q_deep` to 0.875 would
move `q_s` by about 4e-4 instead. The check repeats the update with a relative tolerance of
1e-13 and fails if the expected `q_s` did not move.

Other depths (`WRFInput_SEBSoilInit_Depths`, `_WholeSoil`): `d1` = 0.25 m gives the weights
0.5, 0.5, 0, 0; `d2` = 0.5 m gives 0.25, 0.5, 0.25, 0; `d2` = 2 m gives 0.0625, 0.125,
0.3125, 0.5. `_InexactLayers` uses the thicknesses 0.1, 0.3, 0.6 and 1 m, which single
precision does not hold exactly, with a relative tolerance of 1e-6.

With a second level, refined by 2 and without a file of its own, the fine level is filled
from level 0 by the interpolation ERF already used. For this field, linear in the column
indices, that gives the same formulas at the fine column centers away from the domain
faces. With a second level that reads `wrfinput_d02`, a fine land column holds the means of
that file, and the two fine water columns keep what the fill from level 0 gave them. The
log then holds a second line, for level 1, with 62 land columns. After two steps
(`_Nested_AveragedDown`) a level 0 column under the nest holds the mean of the `q_deep` of
its fine land columns, and level 1 still holds the means of its file. With a regrid after
the first step (`_TaggedLevel_Regrid`) the re-made fine level holds the same `q_deep`.

A restart reads both fields from the checkpoint and not from the file; the plotfile of the
restarted run is the same as that of the run it continues, bit for bit. A restart with the
input from a checkpoint of a run without it holds `q_deep` = 0.875 in every column, which
is what that run used, with a NOTE. A restart without the input from a checkpoint of a run
with it holds 0.875 again, with a NOTE that `TwoStream_QDeep` is not read.
`_Nested_Restart` restarts two levels, `_Restart_WithTDeep` also sets
`seb_init_t_deep_from_file`, and `_RestartAddsReservoir` turns the deep reservoir on only
in the restart: its `q_deep` is then the checkpoint's field, and the NOTE about the missing
`TwoStream_TDeep` names only the deep temperature.

With `erf.radiation.seb_deep_prognostic_enable = true` (`_Reservoir`) the file's `q_deep`
is the first value of the deep reservoir. Without rain or evaporation the reservoir keeps
it, so the same table holds. `_AtPorosity` puts 0.439 in the top layer of one land column
with `seb_soil_porosity = 0.439`: the file's single-precision value is a relative 2.4e-8
above the double, inside the allowance of 1e-6, and the column starts at the porosity.

The run stops, with the input named, when:

| Test | Condition | The message holds |
| --- | --- | --- |
| `_NoSMOIS`, `_NoFile`, `_FlagOnWater` | the file has no `SMOIS`, there is no file, or a value (also on water) is outside the reader's range 0 to 1 | `the initial file of level 0 gave no usable SMOIS` |
| `_NoDZS` | the file has no `DZS` | `gave no usable DZS` |
| `_TooShallow` | `d2` = 2.5 m, below the 2 m of soil | `2.000000 m in all) must each be finite and > 0 and together reach erf.radiation.seb_deep_layer_depth_m = 2.500000 m` |
| `_AboveRange` | the top layer of one land column is 0.5 and `seb_prognostic_q_max` = 0.25 | `on 1 land column(s) over the top 0.100000 m and on 0 over the top 1.000000 m; the largest such mean is 0.500000 m3/m3` |
| `_BelowRange` | `seb_prognostic_q_min` = 0.09375 | `on 18 land column(s) over the top 0.100000 m and on 0 over the top 1.000000 m` |
| `_AbovePorosity` | the top layer of one land column is 0.625 and `seb_soil_porosity` = 0.5 | `min(erf.radiation.seb_prognostic_q_max, the porosity)] = [0.000000, 0.500000]`, `the largest such mean is 0.625000 m3/m3` and the note that the porosity is one value for the domain |
| `_NotTwoStream` | `erf.radiation_model = None` | `needs erf.radiation_model = TwoStream` |
| `_NotPrognostic` | `seb_prognostic_enable = false` | `needs erf.radiation.seb_prognostic_enable = true` |
| `_DepthNotUsed` | `seb_deep_layer_depth_m` given with neither the input nor the deep reservoir | `is used only with` |
| `_DepthNotDeeper` | `d2` = `d1` | `must be deeper than seb_moisture_layer_depth_m` |

`_RangeRaised` is the `_AboveRange` file with the default range: it runs, and the column
holds 0.5.

Not covered here:

- A metgrid file. ERF keeps `SMOIS` and `DZS` for the balance only from a wrfinput file.
- The stop with a land-surface, urban or surface model: those need fields this file does
  not have.
- Rain and evaporation after the start. `TwoStream_SEBSoilMoisture` and the hydrology tests
  cover the update; here only the restoring term acts.
- A single-precision build: the checks after two steps use a relative tolerance of 1e-13,
  which holds in double precision only.

## CTest

`WRFInput_SEBSoilInit` and the tests named above (prefix `WRFInput_SEBSoilInit`), and with
MPI `WRFInput_SEBSoilInit_MPI` (4 ranks), `_AboveRange_MPI` (2 ranks, one refused column on
each, the larger mean on the second), `_Nested_MPI`, `_Nested_AveragedDown_MPI` and
`_Restart_MPI` (3 ranks each). They need Python with
`netCDF4` and `numpy` and are skipped without it. The unit tests `SEBSoilInit.*`
(`Tests/Unit/Radiation/ERF_GTestSEBSoilInit.cpp`) cover the layer weights, the copy and
the checkpoint without a file.
