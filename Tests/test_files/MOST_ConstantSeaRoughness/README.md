# MOST_ConstantSeaRoughness

## Purpose

`erf.most.roughness_type_sea = constant` was read and accepted, but the surface layer's sea
fluxes had branches only for `charnock`, `modified_charnock`, `donelan` and `wave_coupled`.
Every `moeng` or `rotate` run without EB terrain that set `constant` stopped at the first
step with `Unknown value for rough_type_sea`, all-land runs included: the sea branches run
whether or not the domain has a water column. The value has been parsed since commit 4361ac731c
(2025-06-05).

With the fix a water column keeps `erf.most.z0` and takes the fluxes of the land formulas,
for each of the three surface temperature branches: a prescribed heat flux, a prescribed
surface temperature and no flux (adiabatic).

This case runs one all-water deck (`erf.is_land = 0`) and the same deck over land
(`erf.is_land = 1`). With a constant roughness and a dry atmosphere the two must agree bit
for bit (with moisture a water column's surface humidity is the saturation value at the sea
surface temperature, so they would not). A fourth leg
runs the same water deck with `charnock`, where z0 moves off `erf.most.z0`: it shows that the
deck's columns are water, so the other legs go through the sea branches.

## Files

| File | Role |
| --- | --- |
| `MOST_ConstantSeaRoughness.i` | One level, 4 x 4 x 51 cells, periodic in x and y, `max_step = 3`, a dry sounding, MYNN 2.5 over a Moeng surface layer with `erf.most.z0 = 0.1`, `erf.most.zref = 10`, `erf.is_land = 0` and `erf.most.roughness_type_sea = constant`; writes `density`, the velocity and `theta` to `plt00003` and `z0`, `u_star`, `t_star` to `plt2d00003` |
| `input_sounding` | The sounding of `ABL_MOST_IMP_DIFF_TKE` with the water vapor set to zero |
| `check_sea_roughness.py` | Checks that every column's z0 equals a value (or, with `--not`, that none does); compares two plotfiles bit for bit |

## Data and acknowledgements

None is downloaded and none is redistributed. The sounding is that of the existing
`Tests/test_files/ABL_MOST_IMP_DIFF_TKE` case, made dry.

## How to run

`check_sea_roughness.py` reads the plotfiles with `Exec/Tools/erf_plotfile.py` (standard
library only).

```bash
./erf_exec MOST_ConstantSeaRoughness.i erf.most.surf_temp_flux=0.1 erf.is_land=0 erf.plot_file_1=pltS erf.plot2d_file_1=plt2dS
./erf_exec MOST_ConstantSeaRoughness.i erf.most.surf_temp_flux=0.1 erf.is_land=1 erf.plot_file_1=pltL erf.plot2d_file_1=plt2dL
python3 check_sea_roughness.py z0 plt2dS00003 --z0 0.1
python3 check_sea_roughness.py same pltS00003 pltL00003
python3 check_sea_roughness.py same plt2dS00003 plt2dL00003
```

## Expected Results

- Every column holds `z0 = 0.1` and a positive `u_star`.
- The water and land runs agree bit for bit in both plotfiles, for each branch.
- With `charnock` no column holds `z0 = 0.1`.
- Before the fix the water run stops at the first step with `Unknown value for
  rough_type_sea`.

## CTest

| Test | Options | Checks |
| --- | --- | --- |
| `MOST_ConstantSeaRoughness_HeatFlux` | `erf.most.surf_temp_flux=0.1` | z0 = 0.1; water = land, bit for bit |
| `MOST_ConstantSeaRoughness_SurfaceTemperature` | `erf.most.pot_surf_temp=300.0 erf.most.surf_heating_rate=36.0` | z0 = 0.1; water = land, bit for bit |
| `MOST_ConstantSeaRoughness_Adiabatic` | none | z0 = 0.1; water = land, bit for bit |
| `MOST_ConstantSeaRoughness_Charnock` | `erf.most.roughness_type_sea=charnock erf.most.surf_temp_flux=0.1` (water run only) | no column holds z0 = 0.1 |

Each leg was checked against a mutant: removing the `constant` branch (the code before the
fix) stops the water run, and replacing the heat-flux or surface-temperature branch with the
adiabatic one makes the water and land runs differ.
