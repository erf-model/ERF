#!/usr/bin/env python3
"""Checks of a constant sea roughness (erf.most.roughness_type_sea = constant).

  check_sea_roughness.py z0 PLT2D --z0 Z0 [--not]
        Every column of level 0 holds z0 == Z0 exactly (or, with --not, no column does),
        and u_star is finite and positive in every column.
  check_sea_roughness.py same PLT_A PLT_B
        The two plotfiles hold the same fields, bit for bit, on level 0.
"""

import argparse
import math
import os
import sys

_here = os.path.dirname(os.path.abspath(__file__))
for d in (_here, os.path.join(_here, "..", "..", "..", "Exec", "Tools"), os.environ.get("ERF_TOOLS", "")):
    if d:
        sys.path.insert(0, d)
import erf_plotfile  # noqa: E402


def cells(plotfile, field):
    hdr, data = erf_plotfile.read_fields(plotfile, [field])
    lo, hi = hdr["domains"][0]
    arr = data[field]
    for i in range(hi[0] - lo[0] + 1):
        for j in range(hi[1] - lo[1] + 1):
            for k in range(hi[2] - lo[2] + 1):
                yield (i, j, k), arr[i][j][k]


def names(plotfile):
    with open(os.path.join(plotfile, "Header")) as fh:
        fh.readline()
        n = int(fh.readline())
        return [fh.readline().strip() for _ in range(n)]


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("mode", choices=["z0", "same"])
    p.add_argument("args", nargs="+")
    p.add_argument("--z0", type=float)
    p.add_argument("--not", dest="negate", action="store_true")
    a = p.parse_args()

    errors = []
    if a.mode == "z0":
        if a.z0 is None:
            p.error("z0 needs --z0")
        n = 0
        for (i, j, _), got in cells(a.args[0], "z0"):
            n += 1
            if a.negate and got == a.z0:
                errors.append(f"column ({i}, {j}): z0 = {got!r}, expected a value other than {a.z0!r}")
            if not a.negate and got != a.z0:
                errors.append(f"column ({i}, {j}): z0 = {got!r}, expected {a.z0!r}")
        for (i, j, _), us in cells(a.args[0], "u_star"):
            if not (math.isfinite(us) and us > 0):
                errors.append(f"column ({i}, {j}): u_star = {us!r}, expected finite and > 0")
        summary = f"{a.args[0]}: {n} columns"
    else:
        fa, fb = a.args[0], a.args[1]
        fields = names(fa)
        if fields != names(fb):
            errors.append(f"{fa} and {fb} hold different fields")
        ndiff = 0
        for f in fields:
            for (ca, va), (_, vb) in zip(cells(fa, f), cells(fb, f)):
                if va != vb:
                    ndiff += 1
                    if len(errors) < 20:
                        errors.append(f"{f} at {ca}: {va!r} != {vb!r}")
        summary = f"{fa} vs {fb}: {ndiff} cells differ in {', '.join(fields)}"

    if errors:
        print("FAIL:", summary)
        for e in errors[:20]:
            print("  " + e)
        return 1
    print("PASS:", summary)
    return 0


if __name__ == "__main__":
    sys.exit(main())
