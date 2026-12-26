#!/usr/bin/env python3
"""The roughness file of MOST_RoughnessFile.i, and the check of the z0 read from it.

  roughness_file.py write FILE [--digits N | --single] [--reverse] [--node CHANGE]
        One row "x y z0" per grid node, a different z0 in every column. --digits rounds
        the coordinates to N decimals and --single to single precision (default: all digits
        of a double), --reverse lists the nodes backwards. --node spoils one interior node,
        on line 84: "x+DX" displaces it by DX meters, "zero" gives it z0 = 0, "comment"
        replaces it with text.
  roughness_file.py check PLT2D
        Every column holds its own z0, and u_star is finite and positive.
"""

import argparse
import math
import os
import struct
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

INPUTS = "MOST_RoughnessFile.i"
NODE = (7, 4)


def read_inputs(key):
    """The first two values of a key in the inputs file."""
    with open(INPUTS) as fh:
        for line in fh:
            name, _, value = line.split("#")[0].partition("=")
            if name.strip() == key:
                return [float(v) for v in value.split()[:2]]
    sys.exit(f"{INPUTS} has no {key}")


LO, HI = read_inputs("geometry.prob_lo"), read_inputs("geometry.prob_hi")
N = [int(n) for n in read_inputs("amr.n_cell")]


def z0(i, j):
    return 0.01 + 0.001 * (i + (N[0] + 1) * j)


def write(a):
    dx = [(HI[d] - LO[d]) / N[d] for d in (0, 1)]
    rows = []
    for j in range(N[1] + 1):
        for i in range(N[0] + 1):
            x, y = LO[0] + i * dx[0], LO[1] + j * dx[1]
            z = f"{z0(i, j):.6f}"
            if (i, j) == NODE and a.node:
                if a.node == "comment":
                    rows.append("# a comment\n")
                    continue
                if a.node == "zero":
                    z = "0.0"
                else:
                    x += float(a.node[len("x+"):])
            if a.single:
                x, y = struct.unpack("ff", struct.pack("ff", x, y))
            if a.digits is None:
                rows.append(f"{x!r} {y!r} {z}\n")
            else:
                rows.append(f"{x:.{a.digits}f} {y:.{a.digits}f} {z}\n")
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
    p.add_argument("--single", action="store_true")
    p.add_argument("--node")
    a = p.parse_args()
    return write(a) if a.mode == "write" else check(a)


if __name__ == "__main__":
    sys.exit(main())
