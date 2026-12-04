#!/usr/bin/env python3
"""Compare the balance's soil water in a 2D plotfile with the layer means of make_wrfinput.py.

The fields are seb_q_sfc (q_s) and seb_q_deep (q_deep). On land with the input, q_s starts
at the mean of the file's SMOIS over the top --d1 meters and q_deep is the mean over the top
--d2 meters; on water they are the deck's defaults. This script works the means out on its
own from the layer thicknesses: it does not read ERF's weights.

  check_soil.py file PLT [--all-land] [--d1 M] [--d2 M] [--dzs A B C D]
                         [--land N VALUE] [--steps N --dt S --tau S]
        level 0 holds the layer means on land and the defaults on water. With --steps, q_s
        is the value after N steps of q_s <- q_s - (dt / tau) (q_s - q_deep), the balance's
        update without a latent heat flux, and must differ from its first value.
        --defaults QS QDEEP gives the deck's defaults when a test changes them, and --tol a
        relative tolerance for layer thicknesses that single precision does not hold
  check_soil.py default PLT [--deep-only]
                                  every column holds the defaults (with --deep-only only
                                  seb_q_deep is compared)
  check_soil.py tagged PLT        an all-land file with a second level, refined by 2,
                                  without a file: level 1 holds the same linear field at
                                  its own column centers
  check_soil.py nested PLT        a wrfinput_d02 for level 1: a level 1 land column holds
                                  the means of wrfinput_d02, a level 1 water column what
                                  level 0 gave it
        With --averaged (a plotfile after a step, two-way coupling) only seb_q_deep is
        compared: level 1 as above, and a level 0 column under the nest holds the mean of
        its level 1 land columns
  check_soil.py same PLT_A PLT_B  the two plotfiles hold the same two fields, bit for bit
  check_soil.py log LOG TEXT [--absent]    LOG holds TEXT (or does not, with --absent)

The plotfile modes also take --log LOG --count N: the log must report N land columns set
by ERF::init_seb_soil_moisture_from_file, once per level that took its file's values.
"""

import argparse
import os
import re
import sys

_here = os.path.dirname(os.path.abspath(__file__))
for d in (_here, os.path.join(_here, "..", "..", "..", "Exec", "Tools"), os.environ.get("ERF_TOOLS", "")):
    if d:
        sys.path.insert(0, d)
import erf_plotfile  # noqa: E402

from make_wrfinput import (DZS, LAND_COLUMN, NEST_LO, NEST_N, NEST_RATIO, NSOIL, NX, NY,  # noqa: E402
                           Q_DEEP_DEFAULT, Q_SFC_DEFAULT, is_water, nest_is_water, nest_smois, smois)

FIELDS = ("seb_q_sfc", "seb_q_deep")
REPORT = re.compile(r"ERF::init_seb_soil_moisture_from_file: level (\d+): the soil water of (\d+) "
                    r"land column\(s\) is the mean of the initial file's SMOIS")


def weights(dzs, depth):
    """The share of each layer in the top `depth` meters: overlap / sum of the overlaps."""
    out, top = [], 0.0
    for dz in dzs:
        out.append(max(0.0, min(top + dz, depth) - top))
        top += dz
    total = sum(out)
    return [o / total for o in out]


def mean(profile, w):
    return sum(w[n] * profile(n) for n in range(NSOIL))


def read(plotfile, level=0):
    hdr, data = erf_plotfile.read_fields(plotfile, list(FIELDS), level=level)
    lo, hi = hdr["domains"][level]
    return lo, hi, data


def compare(plotfile, expected, level=0, boxes=None, tol=0.0, deep_only=False):
    """expected(i, j) -> (q_s, q_deep) for the columns of the level (all, or those in boxes)."""
    lo, hi, got = read(plotfile, level)
    errors = []
    count = 0
    for i in range(lo[0], hi[0] + 1):
        for j in range(lo[1], hi[1] + 1):
            if boxes is not None and not any(b[0][0] <= i <= b[1][0] and b[0][1] <= j <= b[1][1]
                                             for b in boxes):
                continue
            count += 1
            for name, want in zip(FIELDS, expected(i, j)):
                if deep_only and name != "seb_q_deep":
                    continue
                have = got[name][i - lo[0]][j - lo[1]][0]
                if not abs(have - want) <= tol * abs(want):
                    errors.append(f"level {level} column ({i}, {j}) {name}: {have!r}, expected {want!r}")
    return count, errors


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("mode", choices=("file", "default", "tagged", "nested", "same", "log"))
    parser.add_argument("args", nargs="+")
    parser.add_argument("--all-land", action="store_true")
    parser.add_argument("--absent", action="store_true")
    parser.add_argument("--d1", type=float, default=0.1)
    parser.add_argument("--d2", type=float, default=1.0)
    parser.add_argument("--dzs", nargs=NSOIL, type=float, default=list(DZS))
    parser.add_argument("--land", nargs=2, action="append", default=[], metavar=("N", "VALUE"))
    parser.add_argument("--steps", type=int, default=0)
    parser.add_argument("--dt", type=float, default=1.0)
    parser.add_argument("--tau", type=float, default=4096.0)
    parser.add_argument("--tol", type=float, default=0.0)
    parser.add_argument("--defaults", nargs=2, type=float, default=[Q_SFC_DEFAULT, Q_DEEP_DEFAULT])
    parser.add_argument("--deep-only", action="store_true")
    parser.add_argument("--averaged", action="store_true")
    parser.add_argument("--log")
    parser.add_argument("--count", type=int, action="append", default=[])
    a = parser.parse_args()
    w1, w2 = weights(a.dzs, a.d1), weights(a.dzs, a.d2)
    edits = {int(n): float(v) for n, v in a.land}
    deep_only = a.deep_only or a.averaged
    defaults = tuple(a.defaults)

    def file_means(i, j):
        def profile(n):
            return edits[n] if (i, j) == LAND_COLUMN and n in edits else smois(n, i, j)
        return mean(profile, w1), mean(profile, w2)

    def nest_means(i, j):
        return (mean(lambda n: nest_smois(n, i, j), w1), mean(lambda n: nest_smois(n, i, j), w2))

    errors = []
    if a.mode == "log":
        log_path, text = a.args
        found = text in open(log_path).read()
        if found == a.absent:
            errors.append(f"{log_path}: '{text}' " + ("is present" if found else "is not present"))
    elif a.mode == "same":
        finest = erf_plotfile.finest_level(a.args[0])
        if finest != erf_plotfile.finest_level(a.args[1]):
            errors.append("the two plotfiles do not have the same levels")
            finest = -1
        for level in range(finest + 1):
            la, ha, da = read(a.args[0], level)
            lb, hb, db = read(a.args[1], level)
            if (la, ha) != (lb, hb):
                errors.append(f"level {level}: the two plotfiles are not on the same domain")
            for name in FIELDS:
                if da[name] != db[name]:
                    errors.append(f"level {level}: {a.args[0]} and {a.args[1]} hold different {name}")
        print(f"{finest + 1} level(s) compared")
    else:
        plotfile = a.args[0]
        tol = a.tol
        if a.mode == "default":
            def expected(i, j):
                return defaults
        else:
            all_land = a.all_land or a.mode == "tagged"
            moved = [0]

            def nest_value(i, j):
                # The two water columns of the nest lie over the level 0 land column (5, 2)
                # and keep the value the fill from level 0 gave them, without a slope.
                if nest_is_water(i, j):
                    return file_means(i // NEST_RATIO, j // NEST_RATIO)
                return nest_means(i, j)

            def expected(i, j):
                if is_water(i, j, all_land):
                    return defaults
                if a.averaged and NEST_LO <= i < NEST_LO + NEST_N // NEST_RATIO \
                        and NEST_LO <= j < NEST_LO + NEST_N // NEST_RATIO:
                    # The average is over the fine land columns; every level 0 column
                    # under this nest has at least two
                    fine = [nest_means(fi, fj)[1]
                            for fi in range(NEST_RATIO * i, NEST_RATIO * (i + 1))
                            for fj in range(NEST_RATIO * j, NEST_RATIO * (j + 1))
                            if not nest_is_water(fi, fj)]
                    return 0.0, sum(fine) / len(fine)
                q_s, q_deep = file_means(i, j)
                first = q_s
                for _ in range(a.steps):
                    q_s = q_s + a.dt * (-((1.0 / a.tau) * (q_s - q_deep)))
                moved[0] += q_s != first
                return q_s, q_deep

            # The steps repeat ERF's update, but not its order of operations to the bit
            # (double precision; a single-precision build needs --tol near 1e-6), nor the
            # order of the sum of an average over fine columns
            tol = max(tol, 1.0e-13 if (a.steps > 0 or a.averaged) else 0.0)
        count, errors = compare(plotfile, expected, tol=tol, deep_only=deep_only)
        if count != NX * NY:
            errors.append(f"level 0 has {count} columns, expected {NX * NY}")
        if a.mode == "file" and a.steps > 0 and moved[0] == 0:
            errors.append("the expected q_s did not move in the steps: the check shows nothing")
        if a.mode in ("nested", "tagged"):
            if erf_plotfile.finest_level(plotfile) != 1:
                errors.append("the plotfile has no level 1")
            elif a.mode == "nested":
                boxes = erf_plotfile.level_boxes(plotfile, 1)
                n1, e1 = compare(plotfile, nest_value, level=1, boxes=boxes, deep_only=deep_only)
                errors += e1
                lo = NEST_RATIO * NEST_LO
                covered = all(any(b[0][0] <= i <= b[1][0] and b[0][1] <= j <= b[1][1] for b in boxes)
                              for i in range(lo, lo + NEST_N) for j in range(lo, lo + NEST_N))
                if n1 != NEST_N * NEST_N or not covered:
                    errors.append(f"level 1 has {n1} columns, expected the {NEST_N * NEST_N} of wrfinput_d02")
            else:
                # Refined by 2: the fine column I has its center at the level 0 coordinate
                # (I + 0.5) / 2 - 0.5, and the interpolation with slopes is exact for a
                # field linear in i and j away from the domain faces. Bit for bit because
                # every term is a sum of powers of two.
                boxes = erf_plotfile.level_boxes(plotfile, 1)
                n1, e1 = compare(plotfile, lambda i, j: file_means((i + 0.5) / 2 - 0.5, (j + 0.5) / 2 - 0.5),
                                 level=1, boxes=boxes, deep_only=deep_only)
                errors += e1
                if n1 == 0:
                    errors.append("level 1 has no column")
                print(f"level 1: {n1} columns checked")

    if a.log:
        counts = [int(m.group(2)) for m in REPORT.finditer(open(a.log).read())]
        if counts != a.count:
            errors.append(f"{a.log}: land columns set per level {counts}, expected {a.count}")

    for e in errors[:20]:
        print("FAIL:", e)
    if errors:
        sys.exit(1)
    print("PASS")


if __name__ == "__main__":
    main()
