"""Make two copies of the MetGrid test's met_em files: bottom_up/ as they are (levels above
the surface level written bottom-up, as metgrid writes pressure-level input) and top_down/
with those levels reversed, as metgrid writes model-level input such as HRRR's native
levels. ERF must give the same answer from both.

    python flip_met_em.py <directory with the met_em files>
"""
import glob
import os
import shutil
import sys

import netCDF4
import numpy as np

src = sys.argv[1]
files = sorted(glob.glob(os.path.join(src, "met_em.d01.*.nc")))
if not files:
    sys.exit("no met_em.d01.*.nc files in " + src)
for d in ("bottom_up", "top_down"):
    os.makedirs(d, exist_ok=True)
for f in files:
    name = os.path.basename(f)
    shutil.copyfile(f, os.path.join("bottom_up", name))
    out = os.path.join("top_down", name)
    shutil.copyfile(f, out)
    with netCDF4.Dataset(out, "r+") as ds:
        nflip = 0
        for var in ds.variables.values():
            if "num_metgrid_levels" not in var.dimensions:
                continue
            ax = var.dimensions.index("num_metgrid_levels")
            a = np.asarray(var[:])
            above = [slice(None)] * a.ndim
            above[ax] = slice(1, None)
            a[tuple(above)] = np.flip(a[tuple(above)], axis=ax)  # level 0 is the surface
            var[:] = a
            nflip += 1
        ght = np.asarray(ds["GHT"][0, :, 0, 0])
        if nflip == 0 or not ght[1] > ght[-1]:
            sys.exit("top_down/%s: levels not reversed" % name)
    print("top_down/%s: %d level variables reversed" % (name, nflip))
