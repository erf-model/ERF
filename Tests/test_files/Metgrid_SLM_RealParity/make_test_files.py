#!/usr/bin/env python3
"""Make this test's files from a GFS met_em pair and the wrfinput real.exe made from them.

Usage: make_test_files.py <met_em 00 UTC> <met_em 03 UTC> <wrfinput_d01> <output dir>

The source files are 100 x 100 points at 25 km for 2026-05-13; real.exe is WRF v4.7.1
(sf_surface_physics = 4, num_soil_layers = 4, namelist defaults; see ERF issue #5514).
This copies a 32 x 32 window of them: 63% land, a coastline, a lake, 13 points whose soil
category real.exe changes to match the land mask, and soil data whose terrain (SOILHGT)
differs from HGT_M by up to a few hundred metres.  real.exe's processing of the land
fields is column by column, so its fields cut to the window are what it would make from
the cut met_em file.  Only the land fields are kept from wrfinput.  This is not run by
the test; it records how its files were made.
"""
import sys
import numpy as np
from netCDF4 import Dataset

J0, I0, N = 20, 62, 32

# real.exe's land fields kept as the reference
LAND_FIELDS = ["LANDMASK", "XLAND", "IVGTYP", "ISLTYP", "TSK", "TMN", "TSLB", "SMOIS",
               "VEGFRA", "LAI", "SHDMIN", "SHDMAX", "SNOW", "SNOWC", "SEAICE"]


def window(dims):
    """The slices of the window for a variable with the given dimensions."""
    sl = []
    for d in dims:
        stag = 1 if d.endswith("_stag") else 0
        if d.startswith("west_east"):
            sl.append(slice(I0, I0 + N + stag))
        elif d.startswith("south_north"):
            sl.append(slice(J0, J0 + N + stag))
        else:
            sl.append(slice(None))
    return tuple(sl)


def cut(src, dst, names=None):
    with Dataset(src) as s, Dataset(dst, "w", format=s.data_model) as d:
        for name, dim in s.dimensions.items():
            size = len(dim)
            if name in ("west_east", "south_north"):
                size = N
            elif name in ("west_east_stag", "south_north_stag"):
                size = N + 1
            d.createDimension(name, None if dim.isunlimited() else size)
        attrs = {a: s.getncattr(a) for a in s.ncattrs()}
        for a in ("WEST-EAST_GRID_DIMENSION", "SOUTH-NORTH_GRID_DIMENSION"):
            if a in attrs:
                attrs[a] = np.int32(N + 1)
        if "corner_lats" in attrs:
            # The corners of the window, for the mass, u, v and corner points, in the order
            # metgrid gives them: lower left, upper left, upper right, lower right
            for key, base in (("corner_lats", "XLAT"), ("corner_lons", "XLONG")):
                c = list(attrs[key])
                for k, suf, nj, ni in ((0, "_M", N, N), (4, "_U", N, N + 1),
                                       (8, "_V", N + 1, N), (12, "_C", N + 1, N + 1)):
                    v = s[base + suf][0]
                    c[k + 0] = v[J0, I0]
                    c[k + 1] = v[J0 + nj - 1, I0]
                    c[k + 2] = v[J0 + nj - 1, I0 + ni - 1]
                    c[k + 3] = v[J0, I0 + ni - 1]
                attrs[key] = np.array(c, dtype=np.float32)
        d.setncatts(attrs)
        for name, var in s.variables.items():
            if names is not None and name not in names and name != "Times":
                continue
            out = d.createVariable(name, var.dtype, var.dimensions, zlib=True, complevel=4)
            out.setncatts({a: var.getncattr(a) for a in var.ncattrs()})
            out[:] = var[window(var.dimensions)]


def main(argv):
    if len(argv) != 5:
        print(__doc__)
        return 2
    met0, met3, wrfinput, out = argv[1:]
    cut(met0, out + "/met_em.d01.2026-05-13_00_00_00.nc")
    cut(met3, out + "/met_em.d01.2026-05-13_03_00_00.nc")
    cut(wrfinput, out + "/real_land_reference.nc", LAND_FIELDS)
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
