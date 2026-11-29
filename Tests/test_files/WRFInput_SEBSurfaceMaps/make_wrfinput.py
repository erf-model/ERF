#!/usr/bin/env python3
"""Write a small wrfinput file whose albedo and emissivity vary from column to column.

The state is at rest and uniform. With i, j the column indices from zero:

  ALBBCK = 0.125 + 0.03125 i + 0.015625 j      (the snow-free albedo)
  ALBEDO = ALBBCK + 0.0625                     (the albedo of the file's time)
  EMISS  = 0.875 + 0.0078125 i - 0.00390625 j

and LANDMASK is 0 (water) where i >= 6 and j <= 2, a block that lies in both boxes of the
deck. Every value is exact in single precision. check_maps.py imports the same formulas.

  --no-albbck          leave ALBBCK out of the files
  --no-albedo          leave ALBEDO out of the files
  --no-emiss           leave EMISS out of the files
  --bad FIELD VALUE    FIELD (ALBBCK, ALBEDO or EMISS) of the column (8, 5) is VALUE
  --uniform            ALBBCK = 0.25 and EMISS = 0.9375 in every column, and no water
  --nest               also write wrfinput_d02 and wrflowinp_d02: 8 x 8 columns refined by 2
                       over the level 0 columns 2..5 x 2..5, with
                       ALBBCK = 0.5 + 0.015625 I + 0.0078125 J and
                       EMISS = 0.75 + 0.00390625 I + 0.001953125 J (I, J the fine column
                       indices of the whole domain, 4..11)
"""

import argparse

import netCDF4 as nc
import numpy as np

DATE = "2026-01-01_00:00:00"
NX, NY, NZ = 12, 8, 8
GRAV = 9.81
ALBEDO_INPUT = 0.75       # erf.radiation.surface_albedo_sw of the deck
EMISSIVITY_INPUT = 0.5    # erf.radiation.surface_emissivity_lw of the deck
UNIFORM_ALBEDO = 0.25
UNIFORM_EMISSIVITY = 0.9375
# The snow layer's defaults: erf.radiation.seb_snow_albedo and
# erf.radiation.seb_snow_critical_swe_kg_m2 [kg/m^2]
SNOW_ALBEDO = 0.7
SNOW_CRITICAL_SWE = 10.0
BAD_COLUMN = (8, 5)       # (i, j): the first column of the deck's second box


def albbck(i, j):
    return 0.125 + 0.03125 * i + 0.015625 * j


def albedo(i, j):
    return albbck(i, j) + 0.0625


def emiss(i, j):
    return 0.875 + 0.0078125 * i - 0.00390625 * j


def is_water(i, j):
    return i >= 6 and j <= 2


# The nest of --nest: level 0 columns NEST_LO..NEST_LO+3 in x and y, refined by NEST_RATIO
NEST_LO, NEST_RATIO, NEST_N = 2, 2, 8


def nest_albbck(i, j):
    return 0.5 + 0.015625 * i + 0.0078125 * j


def nest_emiss(i, j):
    return 0.75 + 0.00390625 * i + 0.001953125 * j


def write_file(path, nx, ny, ratio, parent_start, dx, landmask, maps):
    """maps: {name: (ny, nx) array}; a name left out is not written."""
    with nc.Dataset(path, "w", format="NETCDF4_CLASSIC") as ds:
        for name, size in (
            ("Time", 1), ("DateStrLen", len(DATE)),
            ("west_east", nx), ("west_east_stag", nx + 1),
            ("south_north", ny), ("south_north_stag", ny + 1),
            ("bottom_top", NZ), ("bottom_top_stag", NZ + 1),
        ):
            ds.createDimension(name, size)
        for name, value in (
            ("WEST-EAST_GRID_DIMENSION", nx + 1),
            ("SOUTH-NORTH_GRID_DIMENSION", ny + 1),
            ("BOTTOM-TOP_GRID_DIMENSION", NZ + 1),
            ("I_PARENT_START", parent_start + 1), ("J_PARENT_START", parent_start + 1),
            ("PARENT_GRID_RATIO", ratio), ("USE_THETA_M", 0),
        ):
            ds.setncattr(name, np.int32(value))
        ds.setncattr("DX", np.float32(dx))
        ds.setncattr("DY", np.float32(dx))
        ds.setncattr("START_DATE", DATE)
        ds.setncattr("SIMULATION_START_DATE", DATE)

        xy = ("Time", "south_north", "west_east")
        xyz = ("Time", "bottom_top", "south_north", "west_east")
        zface = ("Time", "bottom_top_stag", "south_north", "west_east")

        def put(name, dims, data, dtype="f4"):
            var = ds.createVariable(name, dtype, dims)
            var[:] = np.broadcast_to(data, var.shape)

        put("Times", ("Time", "DateStrLen"), np.array(list(DATE), dtype="S1"), "S1")
        put("ALT", xyz, 1.0)
        put("THM", xyz, 0.0)
        put("U", ("Time", "bottom_top", "south_north", "west_east_stag"), 0.0)
        put("V", ("Time", "bottom_top", "south_north_stag", "west_east"), 0.0)
        put("W", zface, 0.0)
        put("PH", zface, 0.0)
        put("PHB", zface, (GRAV * 100.0 * np.arange(NZ + 1, dtype=np.float32))[None, :, None, None])
        put("PB", xyz, 100000.0)
        put("P", xyz, 0.0)
        for name, value in (("PSFC", 100000.0), ("MUB", 10000.0), ("MAPFAC_M", 1.0),
                            ("SST", 285.0), ("TSK", 290.0)):
            put(name, xy, value)
        for name, data in maps.items():
            put(name, xy, data[None, ...])
        put("LANDMASK", xy, landmask[None, ...])
        put("MAPFAC_U", ("Time", "south_north", "west_east_stag"), 1.0)
        put("MAPFAC_V", ("Time", "south_north_stag", "west_east"), 1.0)
        put("C1H", ("Time", "bottom_top"), 1.0)
        put("C2H", ("Time", "bottom_top"), 0.0)
        put("RDNW", ("Time", "bottom_top"), 1.0 / NZ)
        put("XLAT", xy, 30.0)
        put("XLONG", xy, -100.0)
        put("IVGTYP", xy, 16, "i4")
        put("ISLTYP", xy, 14, "i4")


def write_low_file(path, nx, ny):
    """The lower boundary file: one time, a uniform sea surface temperature."""
    with nc.Dataset(path, "w", format="NETCDF4_CLASSIC") as ds:
        ds.createDimension("Time", 1)
        ds.createDimension("DateStrLen", len(DATE))
        ds.createDimension("south_north", ny)
        ds.createDimension("west_east", nx)
        ds.createVariable("Times", "S1", ("Time", "DateStrLen"))[:] = np.array(list(DATE), dtype="S1")
        ds.createVariable("SST", "f4", ("Time", "south_north", "west_east"))[:] = 285.0


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--no-albbck", action="store_true")
    parser.add_argument("--no-albedo", action="store_true")
    parser.add_argument("--no-emiss", action="store_true")
    parser.add_argument("--bad", nargs=2, action="append", default=[], metavar=("FIELD", "VALUE"))
    parser.add_argument("--uniform", action="store_true")
    parser.add_argument("--nest", action="store_true")
    parser.add_argument("--nest-no-emiss", action="store_true")
    parser.add_argument("--nest-albedo-only", action="store_true")
    args = parser.parse_args()

    i = np.arange(NX, dtype=np.float64)[None, :] + np.zeros((NY, 1))
    j = np.arange(NY, dtype=np.float64)[:, None] + np.zeros((1, NX))
    landmask = np.ones((NY, NX))
    if args.uniform:
        maps = {"ALBBCK": np.full((NY, NX), UNIFORM_ALBEDO), "ALBEDO": np.full((NY, NX), UNIFORM_ALBEDO),
                "EMISS": np.full((NY, NX), UNIFORM_EMISSIVITY)}
    else:
        landmask[(i >= 6) & (j <= 2)] = 0.0
        maps = {"ALBBCK": albbck(i, j), "ALBEDO": albedo(i, j), "EMISS": emiss(i, j)}
    for name, value in args.bad:
        maps[name][BAD_COLUMN[1], BAD_COLUMN[0]] = float(value)
    for name, drop in (("ALBBCK", args.no_albbck), ("ALBEDO", args.no_albedo), ("EMISS", args.no_emiss)):
        if drop:
            del maps[name]
    write_file("wrfinput_d01", NX, NY, 1, 0, 1000.0, landmask, maps)
    write_low_file("wrflowinp_d01", NX, NY)

    if args.nest:
        fi = NEST_RATIO * NEST_LO + np.arange(NEST_N, dtype=np.float64)[None, :] + np.zeros((NEST_N, 1))
        fj = NEST_RATIO * NEST_LO + np.arange(NEST_N, dtype=np.float64)[:, None] + np.zeros((1, NEST_N))
        fine = {"ALBBCK": nest_albbck(fi, fj), "EMISS": nest_emiss(fi, fj)}
        if args.nest_no_emiss:
            del fine["EMISS"]
        if args.nest_albedo_only:
            # The same numbers under the other name: the nest then holds ALBEDO and no ALBBCK
            fine["ALBEDO"] = fine.pop("ALBBCK")
        write_file("wrfinput_d02", NEST_N, NEST_N, NEST_RATIO, NEST_LO, 1000.0 / NEST_RATIO,
                   np.ones((NEST_N, NEST_N)), fine)
        write_low_file("wrflowinp_d02", NEST_N, NEST_N)


if __name__ == "__main__":
    main()
