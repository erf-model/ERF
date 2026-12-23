#!/usr/bin/env python3
"""Compare the ground's albedo and emissivity in a 2D plotfile with make_wrfinput.py.

  check_maps.py file PLT [--albedo ALBBCK|ALBEDO|input] [--emissivity EMISS|input]
                                    every column of level 0, land and water, holds the
                                    file's field, or with "input" the deck's value
                                    with --snow SWE the albedo of a land column is the
                                    file's ALBBCK with the snow albedo blended onto it,
                                    (1 - p) ALBBCK + p 0.7 with p = SWE / (SWE + 10), to a
                                    relative 1e-14; a water column holds the file's ALBBCK
  check_maps.py tagged PLT          a second level, refined by 2, without a file: level 0
                                    as in "file", and a level 1 column holds the value of
                                    the level 0 column under it
  check_maps.py nested PLT          a wrfinput_d02 for level 1: level 0 as in "file", and a
                                    level 1 column holds the fields of wrfinput_d02; --min-boxes N
                                    also checks the level-1 Cell_H layout has at least N boxes
  check_maps.py fluxes PLT          closed forms on the land columns of level 0, which share
                                    the sky and the first skin temperature:
                                    seb_sw_net / (1 - seb_albedo) is one value, and
                                    seb_lw_net / seb_emissivity is one value
  check_maps.py same PLT_A PLT_B    the two plotfiles hold the same five fields, bit for
                                    bit, on every level; with --uniform PLT_A must also
                                    hold the albedo 0.25 and the emissivity 0.9375 of
                                    make_wrfinput.py --uniform, and a lit ground
  check_maps.py log LOG TEXT [--absent]    LOG holds TEXT (or does not, with --absent)
  check_maps.py layout LOG LEVEL BOXES     LOG reports at least BOXES in LEVEL's startup BoxArray
  check_maps.py layout-self-test            exercise layout parsing, including a false-positive log

The plotfile modes also take --log LOG --count N (once per level): the log must report N
columns per level for each input that is on (ERF::init_seb_surface_maps).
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

import make_wrfinput as mw  # noqa: E402
from make_wrfinput import NEST_LO, NEST_N, NEST_RATIO, NX, NY  # noqa: E402

VARS = ["seb_albedo", "seb_emissivity", "seb_sw_net", "seb_lw_net", "seb_t_sfc"]
ALBEDO = {"ALBBCK": mw.albbck, "ALBEDO": mw.albedo, "input": lambda i, j: mw.ALBEDO_INPUT}
EMISSIVITY = {"EMISS": mw.emiss, "input": lambda i, j: mw.EMISSIVITY_INPUT}
REPORT = re.compile(r"ERF::init_seb_surface_maps: level (\d+): (erf\.radiation\.seb_\w+_from_file) = true: "
                    r"the ground of (\d+) column\(s\), land and water, takes the (\w+) of")
LAYOUT_REPORT = re.compile(r"BA FROM SCRATCH AT LEVEL (\d+) \(BoxArray maxbox\((\d+)\)")


def layout_box_count(text, level):
    """Return the BoxArray count printed for a level, or None when it was not reported."""
    for match in LAYOUT_REPORT.finditer(text):
        if int(match.group(1)) == level:
            return int(match.group(2))
    return None


def fields(plotfile, level=0):
    hdr, data = erf_plotfile.read_fields(plotfile, VARS, level=level)
    lo, hi = hdr["domains"][level]
    return lo, hi, data


def compare(plotfile, name, expected, level=0, boxes=None, rel=0.0):
    """expected(i, j) for the columns of the level (all, or those in boxes)."""
    lo, hi, data = fields(plotfile, level)
    errors = []
    n = 0
    for i in range(lo[0], hi[0] + 1):
        for j in range(lo[1], hi[1] + 1):
            if boxes is not None and not any(b[0][0] <= i <= b[1][0] and b[0][1] <= j <= b[1][1]
                                             for b in boxes):
                continue
            n += 1
            want = expected(i, j)
            have = data[name][i - lo[0]][j - lo[1]][0]
            if not abs(have - want) <= rel * abs(want):
                errors.append(f"level {level} column ({i}, {j}): {name} = {have!r}, expected {want!r}")
    return n, errors


def one_value(values, what, rel):
    lo, hi = min(values), max(values)
    if not (hi - lo) <= rel * max(abs(lo), abs(hi)):
        return [f"{what} is not one value over the land columns: {lo!r} to {hi!r}"]
    return []


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("mode", choices=("file", "tagged", "nested", "fluxes", "same", "log", "layout",
                                           "layout-self-test"))
    parser.add_argument("args", nargs="*")
    parser.add_argument("--albedo", choices=sorted(ALBEDO), default="ALBBCK")
    parser.add_argument("--emissivity", choices=sorted(EMISSIVITY), default="EMISS")
    parser.add_argument("--nest-albedo", choices=("ALBBCK", "ALBEDO"),
                        help="the field the log names for level 1 (default: that of level 0)")
    parser.add_argument("--uniform", action="store_true")
    parser.add_argument("--absent", action="store_true")
    parser.add_argument("--snow", type=float)
    parser.add_argument("--min-boxes", type=int,
                        help="smallest level-1 Cell_H box count accepted in nested mode")
    parser.add_argument("--log")
    parser.add_argument("--count", type=int, action="append", default=[])
    a = parser.parse_args()

    errors = []
    if a.mode == "log":
        log_path, text = a.args
        found = text in open(log_path).read()
        if found == a.absent:
            errors.append(f"{log_path}: '{text}' " + ("is present" if found else "is not present"))
    elif a.mode == "layout":
        log_path, level, want = a.args
        level, want = int(level), int(want)
        boxes = layout_box_count(open(log_path).read(), level)
        if boxes is None:
            errors.append(f"{log_path}: no level {level} BoxArray maxbox report")
        elif boxes < want:
            errors.append(f"{log_path}: level {level} has {boxes} boxes, expected at least {want}")
    elif a.mode == "layout-self-test":
        good = "BA FROM SCRATCH AT LEVEL 1 (BoxArray maxbox(3)\n"
        deceptive = good.replace("maxbox(3)", "maxbox(1)") + "(( unrelated ))\n(( unrelated ))\n"
        if layout_box_count(good, 1) != 3:
            errors.append("layout parser did not accept a maxbox(3) report")
        deceptive_count = layout_box_count(deceptive, 1)
        if deceptive_count != 1:
            errors.append("layout parser accepted unrelated box text after maxbox(1)")
        else:
            print("self-test rejection: level 1 has 1 boxes, expected at least 3")
    elif a.mode == "same":
        finest = erf_plotfile.finest_level(a.args[0])
        if finest != erf_plotfile.finest_level(a.args[1]):
            errors.append("the two plotfiles do not have the same levels")
            finest = -1
        for level in range(finest + 1):
            la, ha, da = fields(a.args[0], level)
            lb, hb, db = fields(a.args[1], level)
            if (la, ha) != (lb, hb):
                errors.append(f"level {level}: the two plotfiles are not on the same domain")
                continue
            for name in VARS:
                if da[name] != db[name]:
                    errors.append(f"level {level}: {a.args[0]} and {a.args[1]} hold different {name}")
            if level == 0:
                flat = {name: [v[0] for row in da[name] for v in row] for name in VARS}
                if all(v == mw.ALBEDO_INPUT for v in flat["seb_albedo"]):
                    errors.append("both plotfiles hold the deck's albedo everywhere: the comparison shows nothing")
                if a.uniform:
                    if set(flat["seb_albedo"]) != {mw.UNIFORM_ALBEDO}:
                        errors.append(f"seb_albedo is not {mw.UNIFORM_ALBEDO} everywhere")
                    if set(flat["seb_emissivity"]) != {mw.UNIFORM_EMISSIVITY}:
                        errors.append(f"seb_emissivity is not {mw.UNIFORM_EMISSIVITY} everywhere")
                    if not min(flat["seb_sw_net"]) > 100.0:
                        errors.append("the ground is not lit: the albedo shows nothing")
                    if not max(flat["seb_lw_net"]) < -5.0:
                        errors.append("the ground does not lose longwave: the emissivity shows nothing")
        print(f"{finest + 1} level(s) compared")
    elif a.mode == "fluxes":
        lo, hi, data = fields(a.args[0])
        sw, lw = [], []
        for i in range(NX):
            for j in range(NY):
                if mw.is_water(i, j):
                    continue
                alb = data["seb_albedo"][i][j][0]
                eps = data["seb_emissivity"][i][j][0]
                if alb != mw.albbck(i, j) or eps != mw.emiss(i, j):
                    errors.append(f"column ({i}, {j}) does not hold the file's albedo and emissivity")
                sw.append(data["seb_sw_net"][i][j][0] / (1.0 - alb))
                lw.append(data["seb_lw_net"][i][j][0] / eps)
        if not min(sw) > 100.0:
            errors.append(f"the ground is not lit: SW_down = {min(sw)!r} W/m^2")
        if not max(lw) < -5.0:
            errors.append(f"the ground does not lose longwave: LW_down - sigma T^4 = {max(lw)!r} W/m^2")
        errors += one_value(sw, "seb_sw_net / (1 - seb_albedo)", 1.0e-12)
        errors += one_value(lw, "seb_lw_net / seb_emissivity", 1.0e-12)
        print(f"{len(sw)} land columns: SW_down = {sw[0]!r}, LW_down - sigma T^4 = {lw[0]!r} W/m^2")
    else:
        plotfile = a.args[0]
        if a.snow is None:
            n, errors = compare(plotfile, "seb_albedo", ALBEDO[a.albedo])
        else:
            p = a.snow / (a.snow + mw.SNOW_CRITICAL_SWE)

            def with_snow(i, j):
                ground = ALBEDO[a.albedo](i, j)
                return ground if mw.is_water(i, j) else (1.0 - p) * ground + p * mw.SNOW_ALBEDO
            n, errors = compare(plotfile, "seb_albedo", with_snow, rel=1.0e-14)
            differ = sum(1 for i in range(NX) for j in range(NY) if with_snow(i, j) != ALBEDO[a.albedo](i, j))
            if differ != NX * NY - sum(1 for i in range(NX) for j in range(NY) if mw.is_water(i, j)):
                errors.append("the snow does not change the albedo of every land column: the check shows nothing")
        errors += compare(plotfile, "seb_emissivity", EMISSIVITY[a.emissivity])[1]
        if n != NX * NY:
            errors.append(f"level 0 has {n} columns, expected {NX * NY}")
        if a.mode in ("tagged", "nested"):
            if erf_plotfile.finest_level(plotfile) != 1:
                errors.append("the plotfile has no level 1")
            else:
                boxes = erf_plotfile.level_boxes(plotfile, 1)
                if a.min_boxes is not None and len(boxes) < a.min_boxes:
                    errors.append(f"level 1 Cell_H has {len(boxes)} boxes, expected at least {a.min_boxes}")
                if a.mode == "tagged":
                    # No file: the value of the level 0 column under the fine column
                    alb = lambda i, j: ALBEDO[a.albedo](i // 2, j // 2)  # noqa: E731
                    eps = lambda i, j: EMISSIVITY[a.emissivity](i // 2, j // 2)  # noqa: E731
                else:
                    alb, eps = mw.nest_albbck, mw.nest_emiss
                n1, e1 = compare(plotfile, "seb_albedo", alb, level=1, boxes=boxes)
                errors += e1 + compare(plotfile, "seb_emissivity", eps, level=1, boxes=boxes)[1]
                if n1 == 0:
                    errors.append("level 1 has no column")
                if a.mode == "nested":
                    lo = NEST_RATIO * NEST_LO
                    covered = all(any(b[0][0] <= i <= b[1][0] and b[0][1] <= j <= b[1][1] for b in boxes)
                                  for i in range(lo, lo + NEST_N) for j in range(lo, lo + NEST_N))
                    if n1 != NEST_N * NEST_N or not covered:
                        errors.append(f"level 1 has {n1} columns, expected the {NEST_N * NEST_N} of wrfinput_d02")
                print(f"level 1: {n1} columns checked")

    if a.log:
        text = open(a.log).read()
        want_fields = [f for f, on in ((a.albedo, a.albedo != "input"), (a.emissivity, a.emissivity != "input")) if on]
        got = [(int(m.group(1)), m.group(4), int(m.group(3))) for m in REPORT.finditer(text)]
        want = [(lev, a.nest_albedo if lev > 0 and f == a.albedo and a.nest_albedo else f, c)
                for lev, c in enumerate(a.count) for f in want_fields]
        if got != want:
            errors.append(f"{a.log}: (level, field, columns) reported {got}, expected {want}")

    for e in errors[:20]:
        print("FAIL:", e)
    if errors:
        sys.exit(1)
    print("PASS")


if __name__ == "__main__":
    main()
