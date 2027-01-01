#!/usr/bin/env python3
"""Checks of erf.radiation.seb_heat_capacity_from_soil_water (see README.md).

The surface heat capacity of a land column is 1 / C_G of Noilhan and Planton (1989),
Eq. (9),

    C_s = 1 / C_G = sqrt(lambda c tau / pi) / 2,

with Noah-MP's unfrozen soil heat capacity c and conductivity lambda (Johansen's form,
SoilThermalPropertyMod) at the column's deep water q_deep, held in [0, porosity]. This
script holds its own copy of the Noah-MP soil rows it needs (MAXSMC, QTZ, REFSMC, WLTSMC of
NoahmpTable.TBL) and its own copy of the formulas, and checks the plotfiles against them:

  water  every column of every plotfile: seb_surface_heat_capacity is C_s of the column's
         q_deep; and at every step n >= 1 the heat capacity the balance used, given back by
         the restoring heat flux of the step,
             C_used = (seb_ground_heat_flux_n - G_0) / ((2 pi / tau) (T_s - T_deep)_{n-1}),
         is seb_surface_heat_capacity of plotfile n - 1 (the deep water at the start of the
         step). The deep water must move, and C_used must differ from the capacity at
         seb_q_sfc_default (the value before this input) by more than 1 %.
  fixed  without the input: seb_surface_heat_capacity and C_used are the one capacity of
         the soil at seb_q_sfc_default at every step.
  map    with erf.radiation.seb_soil_type_from_file: a land column (LANDMASK 1) takes the
         porosity and quartz of its ISLTYP (an unusable category those of the input
         category), and a water column, which the balance does not update, holds -999; checked as in water at step 1, for at least 10 categories.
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

# NoahmpTable.TBL, &noahmp_soil_stas_parameters, categories 1-19.
MAXSMC = [0.339, 0.421, 0.434, 0.476, 0.484, 0.439, 0.404, 0.464, 0.465, 0.406, 0.468, 0.468,
          0.439, 1.000, 0.200, 0.421, 0.468, 0.200, 0.339]
QTZ = [0.920, 0.820, 0.600, 0.250, 0.100, 0.400, 0.600, 0.100, 0.350, 0.520, 0.100, 0.250,
       0.050, 0.600, 0.070, 0.250, 0.600, 0.520, 0.920]
REFSMC = [0.192, 0.283, 0.312, 0.360, 0.347, 0.329, 0.315, 0.387, 0.382, 0.338, 0.404, 0.412,
          0.329, 0.000, 0.170, 0.283, 0.454, 0.170, 0.192]
WLTSMC = [0.010, 0.028, 0.047, 0.084, 0.061, 0.066, 0.069, 0.120, 0.103, 0.100, 0.126, 0.138,
          0.066, 0.000, 0.006, 0.028, 0.030, 0.006, 0.010]
CSOIL = 2.0e6      # CSOIL_DATA [J/m3/K]
C_WATER = 4.188e6  # ConstHeatCapacWater [J/m3/K]
C_AIR = 1004.64    # ConstHeatCapacAir, applied per unit volume as Noah-MP does

FIELDS = ["seb_t_sfc", "seb_t_deep", "seb_q_sfc", "seb_q_deep", "seb_ground_heat_flux",
          "seb_surface_heat_capacity"]


def usable(cat):
    return 1 <= cat <= 19 and REFSMC[cat - 1] > WLTSMC[cat - 1]


def heat_capacity(theta, cat, tau):
    """1 / C_G, Noilhan and Planton (1989) Eq. (9), with Noah-MP's soil properties."""
    sat = MAXSMC[cat - 1]
    q = QTZ[cat - 1]
    th = min(sat, max(0.0, theta))
    c = th * C_WATER + (1.0 - sat) * CSOIL + max(0.0, sat - th) * C_AIR
    lam_solid = 7.7 ** q * 2.0 ** (1.0 - q)
    lam_sat = lam_solid ** (1.0 - sat) * 0.57 ** sat
    gamma = (1.0 - sat) * 2700.0
    lam_dry = (0.135 * gamma + 64.7) / (2700.0 - 0.947 * gamma)
    ratio = th / sat
    kersten = math.log10(ratio) + 1.0 if ratio > 0.1 else 0.0
    lam = kersten * (lam_sat - lam_dry) + lam_dry
    c_g = 2.0 * math.sqrt(math.pi / (lam * c * tau))
    return 1.0 / c_g


def plotfile(d, n):
    return os.path.join(d, "plt2d%05d" % n)


def read(d, n, level=0):
    """The columns of one level of plotfile n (on a refined level, those of its grids);
    empty when the plotfile has no such level."""
    pf = plotfile(d, n)
    if erf_plotfile.finest_level(pf) < level:
        return {}
    hdr, data = erf_plotfile.read_fields(pf, FIELDS, level=level)
    lo, hi = hdr["domains"][level]
    boxes = erf_plotfile.level_boxes(pf, level) if level > 0 else None
    cols = {}
    for i in range(lo[0], hi[0] + 1):
        for j in range(lo[1], hi[1] + 1):
            if boxes is not None and not any(b[0][0] <= i <= b[1][0] and b[0][1] <= j <= b[1][1]
                                             for b in boxes):
                continue
            cols[(i, j)] = {f: data[f][i - lo[0]][j - lo[1]][0] for f in FIELDS}
    return cols


def close(a, b, rel):
    return abs(a - b) <= rel * max(abs(a), abs(b))


def check_used(prev, cur, tau, g0, errors, where):
    """C_s the balance used in the step from prev to cur, given back by its restoring flux."""
    dt_sd = prev["seb_t_sfc"] - prev["seb_t_deep"]
    if abs(dt_sd) < 0.1:
        errors.append(f"{where}: T_s - T_deep = {dt_sd} is too small to give back C_s")
        return None
    used = (cur["seb_ground_heat_flux"] - g0) / (2.0 * math.pi / tau * dt_sd)
    if not close(used, prev["seb_surface_heat_capacity"], 1.0e-9):
        errors.append(f"{where}: the balance used C_s = {used!r}, but the deep water at the start "
                      f"of the step gives {prev['seb_surface_heat_capacity']!r}")
    return used


def check_level_steps(a, level, errors):
    """The heat capacity field of every column of one level, and the capacity each step
    used where the level held the column at the start of the step. Returns the plotfiles'
    columns and the number of steps checked for the capacity used."""
    steps = [read(a.dir, n, level) for n in range(a.steps + 1)]
    for n, cols in enumerate(steps):
        for ij, v in cols.items():
            want = heat_capacity(v["seb_q_deep"], a.cat, a.tau)
            if not close(v["seb_surface_heat_capacity"], want, 1.0e-12):
                errors.append(f"level {level} step {n} column {ij}: seb_surface_heat_capacity = "
                              f"{v['seb_surface_heat_capacity']!r}, C_s(q_deep = "
                              f"{v['seb_q_deep']!r}) = {want!r}")
    n_used = 0
    for n in range(1, a.steps + 1):
        for ij in steps[n]:
            if ij in steps[n - 1]:
                check_used(steps[n - 1][ij], steps[n][ij], a.tau, a.grdflx0, errors,
                           f"level {level} step {n} column {ij}")
                n_used += 1
    return steps, n_used


def check_water(a, errors):
    steps, _ = check_level_steps(a, 0, errors)
    used1 = None
    ij0 = next(iter(steps[0]))
    if len(steps) > 1:
        dt_sd = steps[0][ij0]["seb_t_sfc"] - steps[0][ij0]["seb_t_deep"]
        used1 = (steps[1][ij0]["seb_ground_heat_flux"] - a.grdflx0) / (2.0 * math.pi / a.tau * dt_sd)
    if a.levels > 1:
        fine, n_used = check_level_steps(a, 1, errors)
        n_cols = sum(len(c) for c in fine)
        if n_cols == 0 or n_used == 0:
            errors.append(f"level 1: {n_cols} column-plotfiles, {n_used} steps of the capacity "
                          "used checked; the leg needs both")
        print(f"water level 1: {n_cols} column-plotfiles, {n_used} column-steps of the capacity used")
    # Not vacuous: the deep water moves, and the capacity is not the one value of before.
    ij = next(iter(steps[0]))
    q0, qn = steps[0][ij]["seb_q_deep"], steps[-1][ij]["seb_q_deep"]
    c0, cn = (steps[0][ij]["seb_surface_heat_capacity"], steps[-1][ij]["seb_surface_heat_capacity"])
    if not abs(qn - q0) > 1.0e-7 or not abs(cn - c0) > 1.0e-9 * c0:
        errors.append(f"the deep water or the heat capacity did not move: q_deep {q0!r} -> {qn!r}, "
                      f"C_s {c0!r} -> {cn!r}")
    fixed = heat_capacity(a.q_sfc0, a.cat, a.tau)
    if used1 is not None and not abs(used1 - fixed) > 0.01 * fixed:
        errors.append(f"C_s at step 1 ({used1!r}) is within 1 % of the capacity at "
                      f"seb_q_sfc_default ({fixed!r}): the test does not tell the two apart")
    print(f"water: {len(steps[0])} columns x {a.steps} steps; q_deep {q0:.9f} -> {qn:.9f}; "
          f"C_s {c0:.6f} -> {cn:.6f} J/m^2/K (at seb_q_sfc_default: {fixed:.6f})")


def check_fixed(a, errors):
    fixed = heat_capacity(a.q_sfc0, a.cat, a.tau)
    steps = [read(a.dir, n) for n in range(a.steps + 1)]
    for n, cols in enumerate(steps):
        for ij, v in cols.items():
            if not close(v["seb_surface_heat_capacity"], fixed, 1.0e-12):
                errors.append(f"fixed step {n} column {ij}: seb_surface_heat_capacity = "
                              f"{v['seb_surface_heat_capacity']!r}, expected {fixed!r}")
            if n >= 1:
                check_used(steps[n - 1][ij], v, a.tau, a.grdflx0, errors, f"fixed step {n} column {ij}")
    print(f"fixed: C_s = {fixed:.6f} J/m^2/K at every step")


def check_map(a, errors):
    import netCDF4  # only this check needs it
    with netCDF4.Dataset(a.wrfinput) as nc:
        isltyp = nc.variables["ISLTYP"][0, :, :]
        landmask = nc.variables["LANDMASK"][0, :, :]
    s0, s1 = read(a.dir, 0), read(a.dir, 1)
    cats, n_land = set(), 0
    for (i, j), v in s0.items():
        land = landmask[j, i] >= 0.5
        cat = int(isltyp[j, i]) if land else a.cat
        if not usable(cat):
            cat = a.cat
        for n, vv in ((0, v), (1, s1[(i, j)])):
            # The balance does not update a water column: the output holds -999 there.
            want = heat_capacity(vv["seb_q_deep"], cat, a.tau) if land else -999.0
            if not close(vv["seb_surface_heat_capacity"], want, 1.0e-12):
                errors.append(f"map step {n} column ({i}, {j}), soil {cat}: seb_surface_heat_capacity = "
                              f"{vv['seb_surface_heat_capacity']!r}, expected {want!r}")
        if land:
            n_land += 1
            cats.add(cat)
            check_used(v, s1[(i, j)], a.tau, a.grdflx0, errors, f"map step 1 column ({i}, {j})")
    if len(cats) < 10:
        errors.append(f"map: only {len(cats)} soil categories on land; the check needs at least 10")
    print(f"map: {n_land} land columns of {len(s0)}, {len(cats)} soil categories")


def main():
    p = argparse.ArgumentParser()
    p.add_argument("mode", choices=("water", "fixed", "map"))
    p.add_argument("--dir", required=True)
    p.add_argument("--steps", type=int, default=1)
    p.add_argument("--tau", type=float, default=86400.0)
    p.add_argument("--cat", type=int, default=6, help="erf.radiation.seb_soil_type")
    p.add_argument("--q-sfc0", type=float, default=0.30, help="erf.radiation.seb_q_sfc_default")
    p.add_argument("--grdflx0", type=float, default=0.0, help="erf.radiation.seb_grdflx_default")
    p.add_argument("--wrfinput", help="the wrfinput file of the map leg")
    p.add_argument("--levels", type=int, default=1, help="water: check level 1 as well with 2")
    a = p.parse_args()
    errors = []
    {"water": check_water, "fixed": check_fixed, "map": check_map}[a.mode](a, errors)
    for e in errors[:20]:
        print("FAIL:", e)
    if errors:
        print(f"{len(errors)} failure(s)")
        return 1
    print("PASS")
    return 0


if __name__ == "__main__":
    sys.exit(main())
