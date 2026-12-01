#!/usr/bin/env python3
"""Recompute the moisture of every column in a 2D plotfile from Noah-MP's tables.

  check_types.py file PLT [--soil file|input] [--veg file|input] [--params-only]
                        [--level1 tagged|nested]
        Every column of level 0 holds the moisture fields of the one-category formulas for
        its own soil and land-use category (make_wrfinput.py), or with "input" for the
        deck's category (6, loam; 10, grasslands). A water column (LANDMASK 0) keeps the
        deck's categories; a land column whose soil category is water (14) takes the deck's
        soil; a land-use category without vegetation (13, 15, 16, 17, 20) gives no canopy: no
        vegetated fraction, a canopy resistance of 1e6 s/m and HS = 0.
        The formulas are evaluated at the column's own seb_q_sfc, seb_t_sfc and
        shortwave seb_sw_net / (1 - seb_albedo), to a relative 1e-12.
        --params-only checks only the fields that depend on the categories alone
        (seb_veg_fraction, seb_canopy_hs): for a plotfile after a step, whose water content,
        skin and shortwave have moved on since the moisture was formed.
        --level1 tagged: a level 1 column takes the categories of the level 0 column under
        it; nested: those of wrfinput_d02 (all land).
  check_types.py same PLT_A PLT_B [--uniform] [--fields F1,F2,...]
        The two plotfiles hold the same fields, bit for bit, on every level, and level 0
        holds more than one seb_canopy_hs (the categories show); --uniform, for a file of one
        pair of categories, leaves that out. --fields compares those fields instead (and
        leaves out the seb_canopy_hs check).
  check_types.py roughness PLT [--z0 Z0] [--water Z0] [--level1 tagged|nested]
        Every land column of the z0 field holds the roughness of its land-use category with
        erf.most.roughness_type_land = vegetation_table (or, with --z0, the one value Z0):
        F_VEG * Z0MVT + (1 - F_VEG) * Z0SOIL for a category with vegetation; Z0MVT for one
        without vegetation whose Z0MVT > 0 (13, 20); Z0SOIL = 0.002 m for 15, 16 and 17.
        With --water, every water column holds Z0 (a constant sea roughness).
  check_types.py log LOG TEXT [--absent]
        LOG holds TEXT (or does not, with --absent).

The plotfile modes also take --log LOG: the start-up report of each input that is on
(ERF::init_seb_type_maps) must list, for level 0, the land columns of each category of the
file.

The tables are Noah-MP's NoahmpTable.TBL: the STAS soil parameters and the modified IGBP
MODIS land-use parameters, transcribed here independently of ERF's headers. The formulas
of expected() repeat those of ERF_SimplifiedSEB.H term by term: the check is independent
for the tables and the rules of the categories, not for the formulas, which the unit tests
of the one-category balance pin.
"""

import argparse
import math
import os
import re
import sys
from collections import Counter

_here = os.path.dirname(os.path.abspath(__file__))
for d in (_here, os.path.join(_here, "..", "..", "..", "Exec", "Tools"), os.environ.get("ERF_TOOLS", "")):
    if d:
        sys.path.insert(0, d)
import erf_plotfile  # noqa: E402

import make_wrfinput as mw  # noqa: E402

VARS = ["seb_soil_factor", "seb_veg_fraction", "seb_canopy_resistance", "seb_soil_resistance",
        "seb_ground_rh", "seb_canopy_hs", "seb_q_sfc", "seb_t_sfc", "seb_sw_net", "seb_albedo",
        "seb_lh"]

# STAS: category -> (BB, MAXSMC, REFSMC, SATPSI, WLTSMC)
SOIL = {
    1: (2.79, 0.339, 0.192, 0.069, 0.010), 2: (4.26, 0.421, 0.283, 0.036, 0.028),
    3: (4.74, 0.434, 0.312, 0.141, 0.047), 4: (5.33, 0.476, 0.360, 0.759, 0.084),
    5: (3.86, 0.484, 0.347, 0.955, 0.061), 6: (5.25, 0.439, 0.329, 0.355, 0.066),
    7: (6.77, 0.404, 0.315, 0.135, 0.069), 8: (8.72, 0.464, 0.387, 0.617, 0.120),
    9: (8.17, 0.465, 0.382, 0.263, 0.103), 10: (10.73, 0.406, 0.338, 0.098, 0.100),
    11: (10.39, 0.468, 0.404, 0.324, 0.126), 12: (11.55, 0.468, 0.412, 0.468, 0.138),
    13: (5.25, 0.439, 0.329, 0.355, 0.066), 14: (0.0, 1.0, 0.0, 0.0, 0.0),
    15: (2.79, 0.200, 0.170, 0.069, 0.006), 16: (4.26, 0.421, 0.283, 0.036, 0.028),
    17: (11.55, 0.468, 0.454, 0.468, 0.030), 18: (2.79, 0.200, 0.170, 0.069, 0.006),
    19: (2.79, 0.339, 0.192, 0.069, 0.010),
}
# MODIS: category -> (RS, RGL, HS, TOPT, RSMAX, Z0MVT)
VEG = {
    1: (125.0, 30.0, 47.35, 298.0, 5000.0, 1.09), 2: (150.0, 30.0, 41.69, 298.0, 5000.0, 1.10),
    3: (150.0, 30.0, 47.35, 298.0, 5000.0, 0.85), 4: (100.0, 30.0, 54.53, 298.0, 5000.0, 0.80),
    5: (125.0, 30.0, 51.93, 298.0, 5000.0, 0.80), 6: (300.0, 100.0, 42.00, 298.0, 5000.0, 0.20),
    7: (170.0, 100.0, 39.18, 298.0, 5000.0, 0.06), 8: (300.0, 100.0, 42.00, 298.0, 5000.0, 0.60),
    9: (70.0, 65.0, 54.53, 298.0, 5000.0, 0.50), 10: (40.0, 100.0, 36.35, 298.0, 5000.0, 0.12),
    11: (70.0, 65.0, 55.97, 298.0, 5000.0, 0.30), 12: (40.0, 100.0, 36.25, 298.0, 5000.0, 0.15),
    13: (200.0, 999.0, 999.0, 298.0, 5000.0, 1.00), 14: (40.0, 100.0, 36.25, 298.0, 5000.0, 0.14),
    15: (999.0, 999.0, 999.0, 298.0, 5000.0, 0.00), 16: (999.0, 999.0, 999.0, 298.0, 5000.0, 0.00),
    17: (100.0, 30.0, 51.75, 298.0, 5000.0, 0.00), 18: (150.0, 100.0, 42.00, 298.0, 5000.0, 0.30),
    19: (150.0, 100.0, 42.00, 298.0, 5000.0, 0.20), 20: (200.0, 100.0, 42.00, 298.0, 5000.0, 0.03),
}
# MODIS categories whose LAI_JAN ... LAI_DEC and SAI_JAN ... SAI_DEC are 0 in every month:
# Noah-MP treats them as bare ground. Urban (13) and barren tundra (20) have Z0MVT > 0.
NO_LEAF_AREA = {13, 15, 16, 17, 20}
F_VEG, LAI, D1, P_RES = 0.75, 2.0, 0.1, 5.0   # the deck's fraction and LAI; Noah-MP's layer and exponent
NO_FLUX = 1.0e6
REPORT = re.compile(r"ERF::init_seb_type_maps: level (\d+): erf\.radiation\.seb_(soil|vegetation)_type_from_file"
                    r" = true: .*?\(category: columns ([0-9:, ]*)\)")


def usable(sc):
    return sc in SOIL and SOIL[sc][2] > SOIL[sc][4]


def expected(sc, vc, q, t, sw_down):
    """The moisture fields of a column of soil category sc and land-use category vc."""
    bb, smax, fc, psat, wilt = SOIL[sc]
    rs, rgl, hs, topt, rsmax, _z0 = VEG[vc] if vc else (0, 0, 0, 0, 0, 0.0)
    vegetated = bool(vc) and vc not in NO_LEAF_AREA
    beta = min(1.0, max(0.0, (q - wilt) / (fc - wilt)))
    out = {"seb_soil_factor": beta, "seb_veg_fraction": F_VEG if vegetated else 0.0,
           "seb_canopy_hs": hs if vegetated else 0.0}
    if vegetated:
        f = 0.55 * 2.0 * max(0.0, sw_down) / (rgl * LAI)
        f_sw = max(1.0e-4, (f + rs / rsmax) / (1.0 + f))
        f_t = max(1.0e-4, 1.0 - 0.0016 * (topt - t) ** 2)
        out["seb_canopy_resistance"] = min(NO_FLUX, rs / (LAI * f_sw * f_t * max(1.0e-6, beta)))
    else:
        out["seb_canopy_resistance"] = NO_FLUX
    dry = 1.0 - min(1.0, q / smax)
    d_dry = D1 * (math.exp(dry ** P_RES) - 1.0) / (2.71828 - 1.0)
    diff = 2.2e-5 * smax * smax * (1.0 - wilt / smax) ** (2.0 + 3.0 / bb)
    out["seb_soil_resistance"] = min(NO_FLUX, d_dry / diff)
    psi = -psat * (max(0.01, q) / smax) ** (-bb)
    out["seb_ground_rh"] = math.exp(psi * 9.80616 / (461.269 * t))
    return out


Z0SOIL = 0.002   # Noah-MP's bare-soil roughness length (Z0SOIL) [m]


def column_roughness(vc):
    """The land roughness of a column of land-use category vc (vegetation_table)."""
    z0mvt = VEG[vc][5]
    if vc not in NO_LEAF_AREA:
        return F_VEG * z0mvt + (1.0 - F_VEG) * Z0SOIL
    return z0mvt if z0mvt > 0.0 else Z0SOIL


def check_roughness(plotfile, level, z0_const, water_z0, veg_of, water_of):
    hdr, data = erf_plotfile.read_fields(plotfile, ["z0"], level=level)
    lo, hi = hdr["domains"][level]
    boxes = erf_plotfile.level_boxes(plotfile, level) if level > 0 else None
    errors, n, values = [], 0, set()
    for i in range(lo[0], hi[0] + 1):
        for j in range(lo[1], hi[1] + 1):
            if boxes is not None and not any(b[0][0] <= i <= b[1][0] and b[0][1] <= j <= b[1][1] for b in boxes):
                continue
            n += 1
            got = data["z0"][i - lo[0]][j - lo[1]][0]
            if water_of(i, j):
                if water_z0 is None:
                    continue
                want = water_z0
            else:
                want = z0_const if z0_const is not None else column_roughness(veg_of(i, j))
                values.add(want)
            if not abs(got - want) <= 1.0e-14 * abs(want):
                errors.append(f"level {level} column ({i}, {j}): z0 = {got!r}, expected {want!r}")
    return n, values, errors


def column_categories(i, j, soil_from, veg_from, soil_of, veg_of, water_of):
    if water_of(i, j):
        return mw.SOIL_INPUT, mw.VEG_INPUT
    sc = soil_of(i, j) if soil_from == "file" else mw.SOIL_INPUT
    if not usable(sc):
        sc = mw.SOIL_INPUT
    vc = veg_of(i, j) if veg_from == "file" else mw.VEG_INPUT
    return sc, vc


def check_level(plotfile, level, soil_from, veg_from, params_only, soil_of, veg_of, water_of):
    hdr, data = erf_plotfile.read_fields(plotfile, VARS, level=level)
    lo, hi = hdr["domains"][level]
    boxes = erf_plotfile.level_boxes(plotfile, level) if level > 0 else None
    names = ["seb_veg_fraction", "seb_canopy_hs"] if params_only else \
        ["seb_soil_factor", "seb_veg_fraction", "seb_canopy_resistance", "seb_soil_resistance",
         "seb_ground_rh", "seb_canopy_hs"]
    errors, n, cats = [], 0, set()
    for i in range(lo[0], hi[0] + 1):
        for j in range(lo[1], hi[1] + 1):
            if boxes is not None and not any(b[0][0] <= i <= b[1][0] and b[0][1] <= j <= b[1][1] for b in boxes):
                continue
            n += 1
            v = {k: data[k][i - lo[0]][j - lo[1]][0] for k in VARS}
            sc, vc = column_categories(i, j, soil_from, veg_from, soil_of, veg_of, water_of)
            cats.add((sc, vc))
            want = expected(sc, vc, v["seb_q_sfc"], v["seb_t_sfc"], v["seb_sw_net"] / (1.0 - v["seb_albedo"]))
            for k in names:
                if not abs(v[k] - want[k]) <= 1.0e-12 * max(1.0, abs(want[k])):
                    errors.append(f"level {level} column ({i}, {j}), soil {sc}, land use {vc}: "
                                  f"{k} = {v[k]!r}, expected {want[k]!r}")
    return n, cats, errors


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("mode", choices=("file", "same", "log", "roughness"))
    parser.add_argument("args", nargs="+")
    parser.add_argument("--soil", choices=("file", "input"), default="file")
    parser.add_argument("--veg", choices=("file", "input"), default="file")
    parser.add_argument("--params-only", action="store_true")
    parser.add_argument("--level1", choices=("tagged", "nested"))
    parser.add_argument("--absent", action="store_true")
    parser.add_argument("--uniform", action="store_true")
    parser.add_argument("--log")
    parser.add_argument("--z0", type=float)
    parser.add_argument("--water", type=float)
    parser.add_argument("--fields")
    a = parser.parse_args()

    errors = []
    if a.mode == "log":
        log_path, text = a.args
        found = text in open(log_path).read()
        if found == a.absent:
            errors.append(f"{log_path}: '{text}' " + ("is present" if found else "is not present"))
    elif a.mode == "roughness":
        plotfile = a.args[0]
        n, values, errors = check_roughness(plotfile, 0, a.z0, a.water, mw.veg, mw.is_water)
        if n != mw.NX * mw.NY:
            errors.append(f"level 0 has {n} columns, expected {mw.NX * mw.NY}")
        # The check must see the table: the roughness of most land-use categories
        if a.z0 is None and len(values) < 15:
            errors.append(f"only {len(values)} land roughness values on level 0: the check shows little")
        print(f"level 0: {n} columns, {len(values)} land roughness values")
        if a.level1:
            if erf_plotfile.finest_level(plotfile) != 1:
                errors.append("the plotfile has no level 1")
            else:
                if a.level1 == "tagged":
                    veg_of = lambda i, j: mw.veg(i // 2, j // 2)  # noqa: E731
                    water_of = lambda i, j: mw.is_water(i // 2, j // 2)  # noqa: E731
                else:
                    veg_of, water_of = mw.nest_veg, (lambda i, j: False)
                n1, values1, e1 = check_roughness(plotfile, 1, a.z0, a.water, veg_of, water_of)
                errors += e1
                if n1 == 0:
                    errors.append("level 1 has no column")
                print(f"level 1: {n1} columns, {len(values1)} land roughness values")
    elif a.mode == "same":
        finest = erf_plotfile.finest_level(a.args[0])
        if finest != erf_plotfile.finest_level(a.args[1]):
            errors.append("the two plotfiles do not have the same levels")
            finest = -1
        fields = a.fields.split(",") if a.fields else VARS
        for level in range(finest + 1):
            _, da = erf_plotfile.read_fields(a.args[0], fields, level=level)
            _, db = erf_plotfile.read_fields(a.args[1], fields, level=level)
            for name in fields:
                if da[name] != db[name]:
                    errors.append(f"level {level}: {a.args[0]} and {a.args[1]} hold different {name}")
            if level == 0 and not a.fields and not a.uniform and len({v[0] for row in da["seb_canopy_hs"] for v in row}) < 2:
                errors.append("seb_canopy_hs takes one value: the comparison does not see the categories")
        print(f"{finest + 1} level(s) compared")
    else:
        plotfile = a.args[0]
        n, cats, errors = check_level(plotfile, 0, a.soil, a.veg, a.params_only, mw.soil, mw.veg, mw.is_water)
        if n != mw.NX * mw.NY:
            errors.append(f"level 0 has {n} columns, expected {mw.NX * mw.NY}")
        # The check must see the categories: several soils, bare and vegetated columns
        if a.soil == "file" and len({c[0] for c in cats}) < 10:
            errors.append(f"only {len({c[0] for c in cats})} soil categories on level 0: the check shows little")
        if a.veg == "file" and len({c[1] for c in cats}) < 15:
            errors.append(f"only {len({c[1] for c in cats})} land-use categories on level 0: the check shows little")
        print(f"level 0: {n} columns, {len(cats)} pairs of categories")
        if a.level1:
            if erf_plotfile.finest_level(plotfile) != 1:
                errors.append("the plotfile has no level 1")
            else:
                if a.level1 == "tagged":
                    soil_of = lambda i, j: mw.soil(i // 2, j // 2)  # noqa: E731
                    veg_of = lambda i, j: mw.veg(i // 2, j // 2)  # noqa: E731
                    water_of = lambda i, j: mw.is_water(i // 2, j // 2)  # noqa: E731
                else:
                    soil_of, veg_of = mw.nest_soil, mw.nest_veg
                    water_of = lambda i, j: False  # noqa: E731
                n1, cats1, e1 = check_level(plotfile, 1, a.soil, a.veg, a.params_only, soil_of, veg_of,
                                            water_of)
                errors += e1
                if n1 == 0:
                    errors.append("level 1 has no column")
                if a.level1 == "nested" and n1 != mw.NEST_N * mw.NEST_N:
                    errors.append(f"level 1 has {n1} columns, expected the {mw.NEST_N * mw.NEST_N} of wrfinput_d02")
                print(f"level 1: {n1} columns, {len(cats1)} pairs of categories")

    if a.log:
        text = open(a.log).read()
        got = {(int(m.group(1)), m.group(2)): m.group(3) for m in REPORT.finditer(text)}
        land = [(i, j) for i in range(mw.NX) for j in range(mw.NY) if not mw.is_water(i, j)]
        for kind, on, of in (("soil", a.soil == "file", mw.soil), ("vegetation", a.veg == "file", mw.veg)):
            if not on:
                if (0, kind) in got:
                    errors.append(f"{a.log}: a {kind} report for an input that is off")
                continue
            counts = Counter(of(i, j) for i, j in land)
            want = ", ".join(f"{c}: {counts[c]}" for c in sorted(counts))
            if got.get((0, kind)) != want:
                errors.append(f"{a.log}: level 0 {kind} categories reported {got.get((0, kind))!r}, expected {want!r}")

    for e in errors[:20]:
        print("FAIL:", e)
    if errors:
        sys.exit(1)
    print("PASS")


if __name__ == "__main__":
    main()
