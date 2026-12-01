#!/usr/bin/env python3
"""Write a small wrfinput file whose soil and land-use categories vary from column to column.

The state is at rest and uniform. With i, j the column indices from zero, a land column has

  ISLTYP = LAND_SOIL[(i + 5 j) mod 18]     (the 18 STAS categories other than 14, water)
  IVGTYP = 1 + (3 i + j) mod 20            (every MODIS category, 15, 16 and 17 included)

and LANDMASK is 0 (water) where i >= 6 and j <= 2, a block that lies in both boxes of the
deck, with ISLTYP = 14 and IVGTYP = 17 there. MMINLU is "MODIFIED_IGBP_MODIS_NOAH".
check_types.py imports the same formulas.

  --uniform            ISLTYP = 6 and IVGTYP = 10, the deck's seb_soil_type and
                       seb_vegetation_type, in every land column
  --all-land C         no water: LANDMASK 1 and IVGTYP = C in every column (ISLTYP as
                       for land above)
  --land-soil C        ISLTYP of the land column (8, 5) is C
  --land-veg C         IVGTYP of the land column (8, 5) is C
  --mminlu NAME        MMINLU is NAME ("" leaves the attribute out)
  --nest               also write wrfinput_d02 and wrflowinp_d02: 8 x 8 columns refined by 2
                       over the level 0 columns 2..5 x 2..5, all land, with
                       ISLTYP = LAND_SOIL[(I + 2 J) mod 18] and IVGTYP = 1 + (I + 3 J) mod 20
                       (I, J the fine column indices of the whole domain, 4..11)
"""

import argparse

import netCDF4 as nc
import numpy as np

DATE = "2026-07-01_18:00:00"  # the deck's start_datetime
NX, NY, NZ = 12, 8, 8
GRAV = 9.81
LAND_SOIL = [c for c in range(1, 20) if c != 14]
SOIL_INPUT = 6            # erf.radiation.seb_soil_type of the deck (loam)
VEG_INPUT = 10            # erf.radiation.seb_vegetation_type of the deck (grasslands)
WATER_SOIL, WATER_VEG = 14, 17
BAD_COLUMN = (8, 5)       # (i, j): the first column of the deck's second box
MODIS = "MODIFIED_IGBP_MODIS_NOAH"

# The nest of --nest: level 0 columns NEST_LO..NEST_LO+3 in x and y, refined by NEST_RATIO
NEST_LO, NEST_RATIO, NEST_N = 2, 2, 8


def is_water(i, j):
    return i >= 6 and j <= 2


def soil(i, j):
    return WATER_SOIL if is_water(i, j) else LAND_SOIL[(i + 5 * j) % 18]


def veg(i, j):
    return WATER_VEG if is_water(i, j) else 1 + (3 * i + j) % 20


def nest_soil(i, j):
    return LAND_SOIL[(i + 2 * j) % 18]


def nest_veg(i, j):
    return 1 + (i + 3 * j) % 20


def write_file(path, nx, ny, ratio, parent_start, dx, landmask, isltyp, ivgtyp, mminlu):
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
        if mminlu:
            ds.setncattr("MMINLU", mminlu)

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
        put("LANDMASK", xy, landmask[None, ...])
        put("MAPFAC_U", ("Time", "south_north", "west_east_stag"), 1.0)
        put("MAPFAC_V", ("Time", "south_north_stag", "west_east"), 1.0)
        put("C1H", ("Time", "bottom_top"), 1.0)
        put("C2H", ("Time", "bottom_top"), 0.0)
        put("RDNW", ("Time", "bottom_top"), 1.0 / NZ)
        put("XLAT", xy, 30.0)
        put("XLONG", xy, -100.0)
        put("ISLTYP", xy, isltyp[None, ...], "i4")
        put("IVGTYP", xy, ivgtyp[None, ...], "i4")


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
    parser.add_argument("--uniform", action="store_true")
    parser.add_argument("--all-land", type=int)
    parser.add_argument("--land-soil", type=int)
    parser.add_argument("--land-veg", type=int)
    parser.add_argument("--mminlu", default=MODIS)
    parser.add_argument("--nest", action="store_true")
    args = parser.parse_args()

    landmask = np.array([[0.0 if is_water(i, j) else 1.0 for i in range(NX)] for j in range(NY)])
    if args.uniform:
        isltyp = np.array([[WATER_SOIL if is_water(i, j) else SOIL_INPUT for i in range(NX)] for j in range(NY)])
        ivgtyp = np.array([[WATER_VEG if is_water(i, j) else VEG_INPUT for i in range(NX)] for j in range(NY)])
    else:
        isltyp = np.array([[soil(i, j) for i in range(NX)] for j in range(NY)])
        ivgtyp = np.array([[veg(i, j) for i in range(NX)] for j in range(NY)])
    if args.all_land is not None:
        landmask = np.ones((NY, NX))
        isltyp = np.array([[LAND_SOIL[(i + 5 * j) % 18] for i in range(NX)] for j in range(NY)])
        ivgtyp = np.full((NY, NX), args.all_land)
    if args.land_soil is not None:
        isltyp[BAD_COLUMN[1], BAD_COLUMN[0]] = args.land_soil
    if args.land_veg is not None:
        ivgtyp[BAD_COLUMN[1], BAD_COLUMN[0]] = args.land_veg
    write_file("wrfinput_d01", NX, NY, 1, 0, 1000.0, landmask, isltyp, ivgtyp, args.mminlu)
    write_low_file("wrflowinp_d01", NX, NY)

    if args.nest:
        lo = NEST_RATIO * NEST_LO
        fine_soil = np.array([[nest_soil(lo + a, lo + b) for a in range(NEST_N)] for b in range(NEST_N)])
        fine_veg = np.array([[nest_veg(lo + a, lo + b) for a in range(NEST_N)] for b in range(NEST_N)])
        write_file("wrfinput_d02", NEST_N, NEST_N, NEST_RATIO, NEST_LO, 1000.0 / NEST_RATIO,
                   np.ones((NEST_N, NEST_N)), fine_soil, fine_veg, args.mminlu)
        write_low_file("wrflowinp_d02", NEST_N, NEST_N)


if __name__ == "__main__":
    main()
