#!/usr/bin/env python3
"""Write the wrfinput files of WRFInput_DelayedNest: three levels whose nests start late.

A 16 x 16 x 8 grid of 1 km cells, flat, at rest under a top at 800 m, with theta = 300 K plus
a 0.5 K bump centered at (9 km, 7 km), and qv = 0.005. The bump is placed by physical
position, so every file holds the same field where they overlap.

  wrfinput_d01       level 0, starts at 12:00:00
  wrfinput_d02       level 1: 12 x 12 cells of 500 m over level-0 columns 6..11, 4..9
                     (level-1 cells 12..23, 8..19), starts 2 s later
  wrfinput_d03       level 2: 8 x 8 cells of 250 m starting 4 d02 cells in (level-1 cells
                     16..19, 12..15; level-2 cells 32..39, 24..31), starts 4 s later
  wrfinput_d03_same  the same d03, starting with d02 (2 s later)
  wrfinput_d03_edge  d03 starting 2 d02 cells in (level-1 cells 14..17, 10..13), 4 s later:
                     closer to d02's corner than the proper-nesting buffer allows
  wrfinput_slm_d0N   d01, d02 and d03 with the land and soil fields SLM reads: grassland
                     (IVGTYP 10) on loam (ISLTYP 6), four Noah soil layers. Each file has its
                     own soil temperature, moisture and vegetation fraction (SLM_LAND), so
                     that a nest which took its land state from its parent would show
"""

import netCDF4 as nc
import numpy as np

NZ = 8
DX = 1000.0
ZTOP = 800.0
GRAV = 9.81
BUMP_X, BUMP_Y, BUMP_R, BUMP_DT = 9000.0, 7000.0, 2000.0, 0.5
SOIL_DZ = (0.1, 0.3, 0.6, 1.0)  # the four Noah soil layers of real.exe [m]

# The land state of each SLM file: DZS [m], TSLB [K] and SMOIS [m3/m3] from the top soil
# layer down, and VEGFRA [%]. check_delayed_nest.py reads the same table.
SLM_LAND = {
    "d01": {"DZS": SOIL_DZ, "TSLB": (290.0, 289.0, 288.0, 287.0), "SMOIS": (0.25, 0.26, 0.27, 0.28), "VEGFRA": 38.0},
    "d02": {"DZS": (0.12, 0.32, 0.62, 1.02), "TSLB": (292.0, 291.0, 290.0, 289.0), "SMOIS": (0.20, 0.21, 0.22, 0.23), "VEGFRA": 55.0},
    "d03": {"DZS": SOIL_DZ, "TSLB": (294.0, 293.0, 292.0, 291.0), "SMOIS": (0.15, 0.16, 0.17, 0.18), "VEGFRA": 70.0},
}


def write_input(path, date, nx, ny, dx, ratio, parent_start, origin, slm=None):
    """Write a wrfinput file of nx x ny cells of dx whose lower-left corner is at origin [m];
    with slm, one entry of SLM_LAND, also the land and soil fields SLM reads."""
    with nc.Dataset(path, "w", format="NETCDF4_CLASSIC") as ds:
        for name, size in (
            ("Time", 1), ("DateStrLen", len(date)),
            ("west_east", nx), ("west_east_stag", nx + 1),
            ("south_north", ny), ("south_north_stag", ny + 1),
            ("bottom_top", NZ), ("bottom_top_stag", NZ + 1),
        ):
            ds.createDimension(name, size)
        if slm:
            ds.createDimension("soil_layers_stag", len(SOIL_DZ))
        for name, value in (
            ("WEST-EAST_GRID_DIMENSION", nx + 1),
            ("SOUTH-NORTH_GRID_DIMENSION", ny + 1),
            ("BOTTOM-TOP_GRID_DIMENSION", NZ + 1),
            ("I_PARENT_START", parent_start[0] + 1), ("J_PARENT_START", parent_start[1] + 1),
            ("PARENT_GRID_RATIO", ratio), ("USE_THETA_M", 0),
        ):
            ds.setncattr(name, np.int32(value))
        ds.setncattr("DX", np.float32(dx))
        ds.setncattr("DY", np.float32(dx))
        ds.setncattr("START_DATE", date)
        ds.setncattr("SIMULATION_START_DATE", date)

        xy = ("Time", "south_north", "west_east")
        xyz = ("Time", "bottom_top", "south_north", "west_east")
        zface = ("Time", "bottom_top_stag", "south_north", "west_east")

        def put(name, dims, data, dtype="f4"):
            var = ds.createVariable(name, dtype, dims)
            var[:] = np.broadcast_to(data, var.shape)

        x = origin[0] + (np.arange(nx) + 0.5) * dx
        y = origin[1] + (np.arange(ny) + 0.5) * dx
        r2 = ((x[None, :] - BUMP_X)**2 + (y[:, None] - BUMP_Y)**2) / BUMP_R**2
        bump = BUMP_DT * np.exp(-r2)

        put("Times", ("Time", "DateStrLen"), np.array(list(date), dtype="S1"), "S1")
        put("ALT", xyz, 1.0)
        put("THM", xyz, bump[None, None, :, :])
        put("U", ("Time", "bottom_top", "south_north", "west_east_stag"), 0.0)
        put("V", ("Time", "bottom_top", "south_north_stag", "west_east"), 0.0)
        put("W", zface, 0.0)
        put("PH", zface, 0.0)
        height = ZTOP * np.arange(NZ + 1, dtype=np.float64)[:, None, None] / NZ
        put("PHB", zface, GRAV * height[None, :, :, :])
        put("QVAPOR", xyz, 0.005)
        put("PB", xyz, 100000.0)
        put("P", xyz, 0.0)
        for name, value in (
            ("PSFC", 100000.0), ("MUB", 10000.0),
            ("MAPFAC_M", 1.0), ("SST", 290.0), ("TSK", 290.0), ("LANDMASK", 1.0),
        ):
            put(name, xy, value)
        put("MAPFAC_U", ("Time", "south_north", "west_east_stag"), 1.0)
        put("MAPFAC_V", ("Time", "south_north_stag", "west_east"), 1.0)
        put("C1H", ("Time", "bottom_top"), 1.0)
        put("C2H", ("Time", "bottom_top"), 0.0)
        put("RDNW", ("Time", "bottom_top"), 1.0 / NZ)
        put("XLAT", xy, 40.0)
        put("XLONG", xy, -105.0)
        if not slm:
            put("IVGTYP", xy, 16, "i4")
            put("ISLTYP", xy, 14, "i4")
            return
        put("IVGTYP", xy, 10, "i4")
        put("ISLTYP", xy, 6, "i4")
        soil = ("Time", "soil_layers_stag")
        dz = np.array(slm["DZS"])
        put("DZS", soil, dz[None, :])
        put("ZS", soil, (np.cumsum(dz) - dz / 2)[None, :])
        soil_xy = ("Time", "soil_layers_stag", "south_north", "west_east")
        put("TSLB", soil_xy, np.array(slm["TSLB"])[None, :, None, None])
        put("SMOIS", soil_xy, np.array(slm["SMOIS"])[None, :, None, None])
        put("SH2O", soil_xy, np.array(slm["SMOIS"])[None, :, None, None])
        for name, value in (("LAI", 2.0), ("VEGFRA", slm["VEGFRA"]), ("SHDMIN", 20.0),
                            ("SHDMAX", 80.0), ("TMN", 286.0)):
            put(name, xy, value)


def d03(path, date, start_in_d02, slm=None):
    """d03: 8 x 8 cells of 250 m, starting start_in_d02 d02 cells into d02."""
    origin = (6 * DX + start_in_d02[0] * DX / 2, 4 * DX + start_in_d02[1] * DX / 2)
    write_input(path, date, 8, 8, DX / 4, 2, start_in_d02, origin, slm)


if __name__ == "__main__":
    for prefix, slm in (("wrfinput", False), ("wrfinput_slm", True)):
        land = {d: SLM_LAND[d] if slm else None for d in SLM_LAND}
        write_input(prefix + "_d01", "2026-06-21_12:00:00", 16, 16, DX, 1, (0, 0), (0.0, 0.0),
                    land["d01"])
        write_input(prefix + "_d02", "2026-06-21_12:00:02", 12, 12, DX / 2, 2, (6, 4),
                    (6 * DX, 4 * DX), land["d02"])
        d03(prefix + "_d03", "2026-06-21_12:00:04", (4, 4), land["d03"])
    d03("wrfinput_d03_same", "2026-06-21_12:00:02", (4, 4))
    d03("wrfinput_d03_edge", "2026-06-21_12:00:04", (2, 2))
