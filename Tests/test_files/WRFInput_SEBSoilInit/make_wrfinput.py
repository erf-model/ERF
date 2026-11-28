#!/usr/bin/env python3
"""Write a small wrfinput file whose soil moisture SMOIS varies with the layer and the column.

The state is at rest and uniform. The file has four soil layers with the thicknesses
DZS = 0.125, 0.25, 0.625 and 1 m (2 m in all) and

    SMOIS = 0.0625 + 0.015625 n^2 + 0.00390625 i + 0.0078125 j   [m3/m3]

(n the layer from zero at the top, i, j the column indices from zero). LANDMASK is 0 (water)
where i >= 6 and j <= 2, a block that lies in both boxes of the deck. Every number is a
sum of powers of two, so the layer means are exact. check_soil.py imports the formulas.

  --all-land              no water column
  --land N VALUE          SMOIS of layer N of the land column (8, 5) is VALUE
  --land-west N VALUE     SMOIS of layer N of the land column (2, 5), in the other box
  --water VALUE           SMOIS of every layer of the water column (8, 1) is VALUE
  --dzs A B C D           the layer thicknesses [m] in place of 0.125 0.25 0.625 1
  --omit NAME [NAME ...]  leave these variables (SMOIS, DZS, ZS) out of the files
  --tmn                   also write the deep soil temperature TMN, 285 K in every column
  --nest                  also write wrfinput_d02 and wrflowinp_d02: 8 x 8 columns refined by
                          2 over the level 0 columns 2..5 x 2..5, with
                          SMOIS = 0.25 + 0.0078125 n^2 + 0.001953125 I + 0.00390625 J
                          (I, J the fine column indices of the whole domain, 4..11) and
                          water in the fine columns (10, 5) and (11, 5)
"""

import argparse

import netCDF4 as nc
import numpy as np

DATE = "2026-01-01_00:00:00"
NX, NY, NZ, NSOIL = 12, 8, 8, 4
GRAV = 9.81
Q_SFC_DEFAULT = 0.75     # erf.radiation.seb_q_sfc_default of the deck
Q_DEEP_DEFAULT = 0.875   # erf.radiation.seb_q_deep_default of the deck
DZS = (0.125, 0.25, 0.625, 1.0)  # layer thicknesses [m], top first
LAND_COLUMN = (8, 5)     # (i, j): the first column of the deck's second box
WEST_LAND_COLUMN = (2, 5)  # a land column of the deck's first box
WATER_COLUMN = (8, 1)


def smois(n, i, j):
    """The soil moisture of the file [m3/m3] in layer n of column (i, j)."""
    return 0.0625 + 0.015625 * n * n + 0.00390625 * i + 0.0078125 * j


def is_water(i, j, all_land=False):
    return (not all_land) and i >= 6 and j <= 2


# The nest of --nest: level 0 columns NEST_LO..NEST_LO+3 in x and y, refined by NEST_RATIO
NEST_LO, NEST_RATIO, NEST_N = 2, 2, 8


def nest_smois(n, i, j):
    """The soil moisture of wrfinput_d02 in layer n of the fine column (i, j) of the whole domain."""
    return 0.25 + 0.0078125 * n * n + 0.001953125 * i + 0.00390625 * j


def nest_is_water(i, j):
    return j == 5 and i >= 10


def write_file(path, nx, ny, ratio, parent_start, dx, landmask, moisture, dzs, omit, tmn=False):
    """moisture: (NSOIL, ny, nx); landmask: (ny, nx)."""
    with nc.Dataset(path, "w", format="NETCDF4_CLASSIC") as ds:
        for name, size in (
            ("Time", 1), ("DateStrLen", len(DATE)),
            ("west_east", nx), ("west_east_stag", nx + 1),
            ("south_north", ny), ("south_north_stag", ny + 1),
            ("bottom_top", NZ), ("bottom_top_stag", NZ + 1),
            ("soil_layers_stag", NSOIL),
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
            if name in omit:
                return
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
        if tmn:
            put("TMN", xy, 285.0)
        put("SMOIS", ("Time", "soil_layers_stag", "south_north", "west_east"), moisture[None, ...])
        dz = np.array(dzs, dtype=np.float64)
        put("DZS", ("Time", "soil_layers_stag"), dz[None, :])
        put("ZS", ("Time", "soil_layers_stag"), (np.cumsum(dz) - 0.5 * dz)[None, :])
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
    parser.add_argument("--all-land", action="store_true")
    parser.add_argument("--land", nargs=2, action="append", default=[], metavar=("N", "VALUE"))
    parser.add_argument("--land-west", nargs=2, action="append", default=[], metavar=("N", "VALUE"))
    parser.add_argument("--water", type=float, default=None)
    parser.add_argument("--dzs", nargs=NSOIL, type=float, default=list(DZS))
    parser.add_argument("--omit", nargs="*", default=[])
    parser.add_argument("--tmn", action="store_true")
    parser.add_argument("--nest", action="store_true")
    args = parser.parse_args()

    n = np.arange(NSOIL, dtype=np.float64)[:, None, None]
    i = np.arange(NX, dtype=np.float64)[None, :] + np.zeros((NY, 1))
    j = np.arange(NY, dtype=np.float64)[:, None] + np.zeros((1, NX))
    moisture = smois(n, i[None, ...], j[None, ...])
    landmask = np.ones((NY, NX))
    if not args.all_land:
        landmask[(i >= 6) & (j <= 2)] = 0.0
    for column, edits in ((LAND_COLUMN, args.land), (WEST_LAND_COLUMN, args.land_west)):
        for layer, value in edits:
            moisture[int(layer), column[1], column[0]] = float(value)
    if args.water is not None:
        moisture[:, WATER_COLUMN[1], WATER_COLUMN[0]] = args.water

    write_file("wrfinput_d01", NX, NY, 1, 0, 1000.0, landmask, moisture, args.dzs, args.omit, args.tmn)

    if args.nest:
        fi = NEST_RATIO * NEST_LO + np.arange(NEST_N, dtype=np.float64)[None, :] + np.zeros((NEST_N, 1))
        fj = NEST_RATIO * NEST_LO + np.arange(NEST_N, dtype=np.float64)[:, None] + np.zeros((1, NEST_N))
        fine_mask = np.ones((NEST_N, NEST_N))
        fine_mask[(fj == 5) & (fi >= 10)] = 0.0
        write_file("wrfinput_d02", NEST_N, NEST_N, NEST_RATIO, NEST_LO, 1000.0 / NEST_RATIO,
                   fine_mask, nest_smois(n, fi[None, ...], fj[None, ...]), args.dzs, args.omit, args.tmn)

    write_low_file("wrflowinp_d01", NX, NY)
    if args.nest:
        write_low_file("wrflowinp_d02", NEST_N, NEST_N)


if __name__ == "__main__":
    main()
