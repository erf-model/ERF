# WRFInput_SEBTypeMaps

## Purpose

With the moisture coupling of the two-stream force-restore balance
(`erf.radiation.seb_surface_layer_uses_moisture = true`) the surface's moisture used the
parameters of one Noah-MP soil category (`erf.radiation.seb_soil_type`) and one land-use
category (`erf.radiation.seb_vegetation_type`) in every column. A wrfinput file carries both
categories per column (`ISLTYP`, `IVGTYP`), and ERF already holds them.

- With `erf.radiation.seb_soil_type_from_file = true` a land column takes the WLTSMC, REFSMC,
  MAXSMC, BB and SATPSI of its own `ISLTYP` in the soil-water factor, the bare-soil
  resistance and the pore-air humidity.
- With `erf.radiation.seb_vegetation_type_from_file = true` it takes the RS, RSMAX, RGL, TOPT
  and HS of its own `IVGTYP` in the canopy resistance; categories 13, 15, 16, 17 and 20
  (LAI 0 all year in the table) give it no vegetation.

Both defaults are `false`, and then every column holds the deck's categories as before.

This case recomputes every column of the six moisture fields from Noah-MP's tables, at the
start, after a step, on a second level, after a regrid and after a restart. It checks that a
file of the deck's categories gives the run without the inputs bit for bit. It checks that
the run stops, with a message that names the input, when the inputs cannot be used.

## Files

| File | Role |
| --- | --- |
| `WRFInput_SEBTypeMaps.i` | One level, 12 x 8 x 8 cells in two boxes, `max_step = 1`, the MRF boundary layer over a surface layer (`erf.most.surf_moist = 0.01`, which the balance replaces over land), two-stream radiation with the prognostic force-restore balance coupled to the surface layer (`seb_surface_layer_uses_skin`, `seb_surface_layer_uses_moisture`), water content 0.18, `seb_soil_type = 6`, `seb_vegetation_type = 10`, `seb_vegetation_fraction = 0.75`, `seb_leaf_area_index = 2`, both inputs on; writes the six moisture fields and `seb_q_sfc`, `seb_t_sfc`, `seb_sw_net`, `seb_albedo`, `seb_lh` to the 2D plotfiles `plt2d00000` and `plt2d00001` |
| `make_wrfinput.py` | Writes `wrfinput_d01` and `wrflowinp_d01`; `--uniform` writes the deck's categories on all land; `--all-land C` writes no water and category C in every column; `--land-soil C` and `--land-veg C` put category C in the land column (8, 5); `--mminlu NAME` sets `MMINLU` (`""` leaves it out); `--nest` also writes `wrfinput_d02` and `wrflowinp_d02` for a second level |
| `check_types.py` | Holds its own copy of the STAS and MODIS table rows; recomputes the six fields of every land column of a plotfile from the column's water content, skin temperature and shortwave; checks the start-up report against the file's categories; compares two plotfiles; looks for a message in a log |

## Data and acknowledgements

None is downloaded and none is redistributed. The soil and land-use parameters are those
of the Noah-MP tables that ERF already holds (`ERF_NoahMPSoilTable.H`: the STAS soils and the MODIS land uses).
`make_wrfinput.py` writes the files, with `i`, `j` the column indices from zero:

- `ISLTYP = LAND_SOIL[(i + 5 j) mod 18]` on land, `LAND_SOIL` the 18 STAS categories other
  than 14 (water), so every usable soil appears.
- `IVGTYP = 1 + (3 i + j) mod 20` on land, so every MODIS category appears, the bare 13, 15,
  16, 17 and 20 included.
- `LANDMASK = 0` (water) where `i >= 6` and `j <= 2`: 18 of the 96 columns, in both boxes of
  the deck, with `ISLTYP = 14` and `IVGTYP = 17` there.
- `MMINLU = "MODIFIED_IGBP_MODIS_NOAH"`, and the date of the deck's `start_datetime`.
- With `--nest`, `wrfinput_d02` covers the level 0 columns 2..5 x 2..5 with 8 x 8 land
  columns refined by 2, with `ISLTYP = LAND_SOIL[(I + 2 J) mod 18]` and
  `IVGTYP = 1 + (I + 3 J) mod 20`, `I`, `J` the fine column indices of the whole domain
  (4..11), so they differ from the level 0 categories.

## How to run

Needs ERF built with NetCDF, and Python with `netCDF4` and `numpy`. `check_types.py` reads
the plotfiles with `Exec/Tools/erf_plotfile.py`.

```bash
python3 make_wrfinput.py
./erf_exec WRFInput_SEBTypeMaps.i > run.log
python3 check_types.py file plt2d00000 --log run.log
python3 check_types.py file plt2d00001 --params-only
```

## Expected Results

The log holds one report per level and input, which lists how many land columns hold each
category:

```
ERF::init_seb_type_maps: level 0: erf.radiation.seb_soil_type_from_file = true: the land
    columns take the soil category of the initial file (category: columns 1: 5, 2: 4, 3: 5, 4:
    5, 5: 5, 6: 6, 7: 4, 8: 5, 9: 5, 10: 4, 11: 5, 12: 3, 13: 4, 15: 4, 16: 3, 17: 4, 18: 3,
    19: 4) in place of erf.radiation.seb_soil_type = 6 for their surface moisture; the water
    columns, the hydrology, the heat capacity and the roughness keep seb_soil_type.
ERF::init_seb_type_maps: level 0: erf.radiation.seb_vegetation_type_from_file = true: the land
    columns take the land-use category of the initial file (category: columns 1: 3, 2: 3, 3: 3,
    4: 3, 5: 4, 6: 4, 7: 4, 8: 5, 9: 4, 10: 4, 11: 5, 12: 4, 13: 4, 14: 5, 15: 4, 16: 4, 17: 5,
    18: 4, 19: 3, 20: 3) in place of erf.radiation.seb_vegetation_type = 10 for their canopy;
    20 of them have no vegetation (13, 15, 16, 17, 20) and are bare ground.
    erf.radiation.seb_vegetation_fraction = 0.75 and seb_leaf_area_index = 2 stay one value for
    the vegetated columns; the roughness keeps seb_vegetation_type unless
    erf.most.roughness_type_land = vegetation_table.
```

**Per column.** `check_types.py file` recomputes, for each land column, the soil-water
factor, the vegetated fraction, the canopy resistance, the bare-soil resistance, the
pore-air humidity and the canopy's HS from the column's categories, its `seb_q_sfc`, its
`seb_t_sfc` and its shortwave `seb_sw_net / (1 - seb_albedo)`, to a relative 1e-12. It
requires at least 10 soil and 15 land-use categories among the land columns, so that a
run that falls back to one category fails. In the step-0 plotfile the fields are formed
from the plotted state; after a step the skin and the water content have moved on, so
`--params-only` checks only the fields set by the categories alone (`seb_veg_fraction` and
`seb_canopy_hs`). A column of land use 13, 15, 16, 17 or 20 has `seb_veg_fraction = 0`, as
`seb_vegetation_type` treats them: their LAI and SAI are 0 in every month of the table. A water column (`LANDMASK = 0`)
keeps the deck's categories, whatever the file holds there.

`check_types.py` holds its own copy of the table rows, so it checks the tables and the rules
of the categories independently of ERF. Its formulas repeat those of `ERF_SimplifiedSEB.H`
term by term; the unit tests of the one-category balance pin those.

**The map against the input.** `WRFInput_SEBTypeMaps_UniformAsInputs` runs two steps twice
on the `--uniform` file: once with the inputs on, once with them off. The plotfiles of the
two runs are the same bit for bit (`same --uniform`: the file holds one pair of categories,
so the check that the categories show is left out).

With a second level, refined by 2 and without a file of its own, a fine column holds the
categories of the level 0 column it lies in, also after a regrid made or moved the level.
With a second level that reads `wrfinput_d02`, a fine column holds that file's categories.

A restart reads the categories from the checkpoint and not from the file; the log says
"of the checkpoint". The plotfiles of the restarted run and of the run that was not
interrupted are the same bit for bit.

The run stops at start-up, with the message below, when

| Case | Message holds |
| --- | --- |
| the moisture coupling is off | `erf.radiation.seb_soil_type_from_file = true needs erf.radiation.seb_surface_layer_uses_moisture = true` |
| `seb_soil_type` is not given | `erf.radiation.seb_soil_type_from_file = true needs erf.radiation.seb_soil_type` |
| `seb_vegetation_type` is not given | `erf.radiation.seb_vegetation_type_from_file = true needs erf.radiation.seb_vegetation_type` |
| a land column has soil 14 (water) | `whose soil category from the initial file is not a Noah-MP STAS category`, `category: columns 14: 1` |
| a land column has soil 0 | `1 column(s) outside 1-19` |
| a land column has land use 21 | `whose land-use category from the initial file is not a Noah-MP MODIS category (1-20)` |
| `MMINLU = "USGS"` | `numbers its land uses in the categories of MMINLU = "USGS"` |
| a land-surface model is on | `erf.radiation.seb_soil_type_from_file = true cannot be used with a land-surface` |
| the radiation model is not `TwoStream` | `needs erf.radiation_model = TwoStream` |

A file without `MMINLU` runs: its categories are taken as MODIS ones.

**The land roughness per column.** With `erf.most.roughness_type_land = vegetation_table`
the surface layer's z0 of a land column takes the roughness of its land-use category:

- a category with vegetation: `seb_vegetation_fraction * Z0MVT + (1 - seb_vegetation_fraction) * Z0SOIL`,
  the rule of the one domain roughness;
- urban (13) and barren tundra (20), without vegetation but with `Z0MVT > 0`: `Z0MVT`;
- snow and ice (15), barren (16) and water (17), with `Z0MVT = 0`: `Z0SOIL = 0.002 m`.

A water column keeps the sea roughness. The deck adds `z0` to the 2D plotfile, and
`check_types.py roughness` recomputes every land column from its own copy of `Z0MVT`. With
`--water Z0` it also checks the water columns: the legs set
`erf.most.roughness_type_sea = constant`, so they hold `erf.most.z0`, which the map then
needs: `0.75 * 0.12 + 0.25 * 0.002 = 0.0905 m`, the one value of the deck's soil and
vegetation, or 0.0002 m. It requires at least 15 distinct land values, so
that a run that falls back to one value fails. The map is checked at the start and after a
step, on a tagged level, after a regrid, on a nested level, after a restart, and on 4 ranks
with the grid split in z. A restart from a checkpoint of one land roughness with the map
turned on gives the map over land. The log reports the range:

```
ERF::init_seb_roughness_map: level 0: erf.most.roughness_type_land = vegetation_table: the
    land columns take the roughness of their land-use category (Noah-MP Z0MVT and Z0SOIL,
    seb_vegetation_fraction = 0.75): 0.002 m to 1 m; the water columns keep the sea roughness.
```

| Case | Message holds |
| --- | --- |
| with `erf.most.z0` and a sea roughness other than `constant` | `erf.most.roughness_type_land = vegetation_table cannot be used with erf.most.z0 unless erf.most.roughness_type_sea = constant` |
| with a constant sea roughness and no `erf.most.z0` | `erf.most.roughness_type_land = vegetation_table with erf.most.roughness_type_sea = constant needs erf.most.z0` |
| with `erf.most.use_sfc_fluxes` | `erf.most.roughness_type_land = vegetation_table cannot be used with erf.most.use_sfc_fluxes` |
| with `erf.most.roughness_file_name` | `erf.most.roughness_type_land = vegetation_table cannot be used with erf.most.roughness_file_name` |
| without the land-use map | `erf.most.roughness_type_land = vegetation_table needs erf.radiation_model = TwoStream and erf.radiation.seb_vegetation_type_from_file = true` |
| an unknown value | `Undefined MOST roughness type for land: forest (constant or vegetation_table)` |

Not covered here:

- The stop for `erf.init_type` other than `WRFInput`: the deck reads its state from the file.
- A wrfinput file written by WPS. The categories are generated here.

## CTest

| Test | What differs | Check |
| --- | --- | --- |
| `WRFInput_SEBTypeMaps` | the deck | the six fields at step 0, the categories' fields at step 1, the report |
| `WRFInput_SEBTypeMaps_Off` | both inputs `false` | every column holds the deck's categories; no report |
| `WRFInput_SEBTypeMaps_SoilOnly` | vegetation input `false` | soil from the file, land use 10 |
| `WRFInput_SEBTypeMaps_VegetationOnly` | soil input `false` | land use from the file, soil 6 |
| `WRFInput_SEBTypeMaps_UniformAsInputs` | uniform file; second run without the inputs | the two runs are the same bit for bit after two steps |
| `WRFInput_SEBTypeMaps_TaggedLevel` | a second level without a file | level 1 holds the level 0 column's categories |
| `WRFInput_SEBTypeMaps_Regrid` | the level is made after step 1 and moved after step 2 | level 1 at steps 2 and 3 |
| `WRFInput_SEBTypeMaps_Nested` | a second level with `wrfinput_d02` | level 1 holds that file's categories |
| `WRFInput_SEBTypeMaps_Restart` | checkpoint after step 1, restart | same plotfile at step 2; the log names the checkpoint |
| `WRFInput_SEBTypeMaps_NoMMINLU` | no `MMINLU` in the file | as the deck at step 0 |
| `WRFInput_SEBTypeMaps_NoMoisture`, `_NoSoilType`, `_NoVegetationType` | an input the categories need is missing | the run stops with the message |
| `WRFInput_SEBTypeMaps_WaterSoilOnLand`, `_UnknownSoil`, `_UnknownLandUse`, `_USGS` | the file's categories cannot be used | the run stops with the message |
| `WRFInput_SEBTypeMaps_LandSurfaceModel`, `_NotTwoStream` | a land-surface model; another radiation model | the run stops with the message |
| `WRFInput_SEBTypeMaps_Roughness` | `vegetation_table`, constant sea roughness | z0 of every column at steps 0 and 1; the report |
| `WRFInput_SEBTypeMaps_RoughnessOff` | constant sea roughness only | every column holds 0.0905 m; no report |
| `WRFInput_SEBTypeMaps_RoughnessTaggedLevel`, `_RoughnessRegrid`, `_RoughnessNested` | a second level, as above | z0 on both levels |
| `WRFInput_SEBTypeMaps_RoughnessRestart` | checkpoint after step 1, restart | z0 at step 2 of both runs |
| `WRFInput_SEBTypeMaps_RoughnessUniform` | `--all-land 13` (z0 = 1 m in every column), two levels made and moved by regrids; a second run with `erf.most.z0=1.0` | `z0`, `u_star`, `t_star`, `Olen` at steps 0 and 3 and the velocities and `theta` at step 3 equal the second run's, bit for bit: the map is set before the first fluxes, and in the ghost columns at the coarse/fine boundary |
| `WRFInput_SEBTypeMaps_RoughnessWaterZ0` | `vegetation_table`, constant sea roughness, `erf.most.z0=0.0002`, two levels moved by regrids | the water columns hold 0.0002 m and the land columns the map, on both levels at steps 2 and 3 |
| `WRFInput_SEBTypeMaps_RoughnessRestartOn` | a checkpoint without the map, restarted with it | the map over land after the restart; one value before |
| `WRFInput_SEBTypeMaps_RoughnessBelowZref` | `--all-land 10`, `seb_vegetation_type = 1` (one roughness 0.818 m), `erf.most.zref = 0.5` | the run goes on: every column holds the map's 0.0905 m, below z_ref, and the report gives 0.818 m |
| `WRFInput_SEBTypeMaps_RoughnessWithZ0`, `_RoughnessSeaNoZ0`, `_RoughnessSfcFluxes`, `_RoughnessWithFile`, `_RoughnessNoTypes`, `_RoughnessUnknown` | an input the map cannot be used with, or a missing one | the run stops with the message |
| `WRFInput_SEBTypeMaps_MPI`, `_Nested_MPI`, `_Restart_MPI` | 4, 3 and 3 ranks | as the serial tests |
| `WRFInput_SEBTypeMaps_Roughness_MPI`, `_RoughnessRegrid_MPI` | 4 ranks (grid split in z), 3 ranks | as the serial tests |

```bash
ctest -R WRFInput_SEBTypeMaps
```
