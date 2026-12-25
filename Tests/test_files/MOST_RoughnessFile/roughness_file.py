#!/usr/bin/env python3
"""The roughness file of MOST_RoughnessFile.i, and the check of the z0 read from it.

  roughness_file.py write FILE [--digits N] [--reverse] [--move DX]
        One row "x y z0" per grid node, a different z0 in every column. --digits rounds
        the coordinates to N decimals (default: all digits of a double), --reverse lists
        the nodes backwards, --move displaces one interior node by DX meters.
  roughness_file.py check PLT2D
        Every column holds its own z0, and u_star is finite and positive.
"""

import argparse
import math
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

LO, HI, N = (160000.005, 170000.005), (162000.005, 171000.005), (18, 9)
MOVED = (7, 4)


def z0(i, j):
    return 0.01 + 0.001 * (i + (N[0] + 1) * j)


def write(a):
    dx = [(HI[d] - LO[d]) / N[d] for d in (0, 1)]
    rows = []
    for j in range(N[1] + 1):
        for i in range(N[0] + 1):
            x, y = LO[0] + i * dx[0], LO[1] + j * dx[1]
            if (i, j) == MOVED:
                x += a.move
            if a.digits is None:
                rows.append(f"{x!r} {y!r} {z0(i, j):.6f}\n")
            else:
                rows.append(f"{x:.{a.digits}f} {y:.{a.digits}f} {z0(i, j):.6f}\n")
    with open(a.path, "w") as fh:
        fh.writelines(reversed(rows) if a.reverse else rows)
    return 0


def check(a):
    import erf_plotfile
    _, data = erf_plotfile.read_fields(a.path, ["z0", "u_star"])
    errors = []
    for i in range(N[0]):
        for j in range(N[1]):
            got, us = data["z0"][i][j][0], data["u_star"][i][j][0]
            if not math.isclose(got, z0(i, j), rel_tol=1e-6):
                errors.append(f"column ({i}, {j}): z0 = {got!r}, expected {z0(i, j):.6f}")
            if not (math.isfinite(us) and us > 0):
                errors.append(f"column ({i}, {j}): u_star = {us!r}, expected finite and > 0")
    print("FAIL:" if errors else "PASS:", f"{a.path}: {N[0] * N[1]} columns, {len(errors)} errors")
    for e in errors[:20]:
        print("  " + e)
    return 1 if errors else 0


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("mode", choices=["write", "check"])
    p.add_argument("path")
    p.add_argument("--digits", type=int)
    p.add_argument("--reverse", action="store_true")
    p.add_argument("--move", type=float, default=0.0)
    a = p.parse_args()
    return write(a) if a.mode == "write" else check(a)


if __name__ == "__main__":
    sys.exit(main())
