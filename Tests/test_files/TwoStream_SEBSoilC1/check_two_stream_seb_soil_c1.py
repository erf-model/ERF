#!/usr/bin/env python3
"""Checks of erf.radiation.seb_moisture_c1_from_soil (see README.md).

The force-restore surface soil water is

    dq_s/dt = C1 (P - E) / (rho_w d_s) - (q_s - q_deep) / tau_q,

and with the input C1 of a land column is Noilhan and Planton (1989), Eq. (19),

    C1 = C1sat (d_s / 0.1 m) (w_sat / w)^(b/2 + 1),   w = min(w_sat, max(w_wilt, q_s)),

with C1sat of their Table 2 for the column's soil texture, and the porosity w_sat, wilting
point w_wilt and exponent b of the Noah-MP category. This script holds its own copy of
Table 2 and of the Noah-MP soil rows it needs (BB, MAXSMC, REFSMC, WLTSMC of
NoahmpTable.TBL), and checks the plotfiles against them:

  c1    every column of every plotfile: seb_moisture_c1 is C1 of the column's q_s (the
        value the next step takes). q_s must move, and C1 must differ from 1 by more than
        10 %.
  off   without the input: seb_moisture_c1 is 1 everywhere.
  pair  one step from the same state with and without the input. With R = dt (q_s0 -
        q_deep) / tau_q, the leg without the input gives the water of the step with C1 = 1,
        x = q_s1(off) - q_s0 + R, and its evaporation part x_e = -LE dt / (L_v rho_w d_s)
        (seb_lh of that leg); with the input the bare-soil share s of the evaporation
        (seb_ground_evaporation_share, 1 without a canopy) enters the surface layer by
        dq/dt = C1(q) F / (rho_w d_s) over the step, then the rain and the snow's water
        x - x_e do (the hydrology); the transpiration (1 - s) x_e does not enter the
        surface layer (NP89 Eq. 11):
            q_mid = A(q_s0, s x_e) - R,   q_s1(on) = A(q_mid, x - x_e),
        where A(q, y) integrates dq/dy = C1(q) from y = 0 (RK4 in 4000 steps, not the
        closed form the code uses), in every column.
  map   with erf.radiation.seb_soil_type_from_file: a land column (LANDMASK 1) takes C1 of
        its ISLTYP, 1 when that category has no texture in Table 2, and the input category's
        when it is not usable; a water column holds -999. The log's count of land columns
        that keep C1 = 1 must be the file's.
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

# NoahmpTable.TBL, &noahmp_soil_stas_parameters, categories 1-19.
BB = [2.790, 4.260, 4.740, 5.330, 3.860, 5.250, 6.770, 8.720, 8.170, 10.730, 10.390, 11.550,
      5.250, 0.000, 2.790, 4.260, 11.550, 2.790, 2.790]
MAXSMC = [0.339, 0.421, 0.434, 0.476, 0.484, 0.439, 0.404, 0.464, 0.465, 0.406, 0.468, 0.468,
          0.439, 1.000, 0.200, 0.421, 0.468, 0.200, 0.339]
REFSMC = [0.192, 0.283, 0.312, 0.360, 0.347, 0.329, 0.315, 0.387, 0.382, 0.338, 0.404, 0.412,
          0.329, 0.000, 0.170, 0.283, 0.454, 0.170, 0.192]
WLTSMC = [0.010, 0.028, 0.047, 0.084, 0.061, 0.066, 0.069, 0.120, 0.103, 0.100, 0.126, 0.138,
          0.066, 0.000, 0.006, 0.028, 0.030, 0.006, 0.010]
# Noilhan and Planton (1989), Table 2: C1sat of the USDA textures, by Noah-MP category.
C1SAT = {1: 0.082, 2: 0.098, 3: 0.132, 4: 0.153, 6: 0.191, 7: 0.213, 8: 0.385, 9: 0.227,
         10: 0.421, 11: 0.375, 12: 0.342}

FIELDS = ["seb_t_sfc", "seb_q_sfc", "seb_q_deep", "seb_lh", "seb_moisture_c1"]
L_V = 2.5e6     # ERF_Constants.H L_v [J/kg]
RHO_W = 1000.0  # ERF_MicrophysicsConstants.H rhor [kg/m^3]


def usable(cat):
    return 1 <= cat <= 19 and REFSMC[cat - 1] > WLTSMC[cat - 1]


def c1(q, cat, d_s):
    """Noilhan and Planton (1989), Eq. (19); 1 for a texture not in Table 2."""
    if cat not in C1SAT:
        return 1.0
    w_sat, w_wilt, b = MAXSMC[cat - 1], WLTSMC[cat - 1], BB[cat - 1]
    w = min(w_sat, max(w_wilt, q))
    return C1SAT[cat] * (d_s / 0.1) * (w_sat / w) ** (b / 2.0 + 1.0)


def advance(q, y, cat, d_s, steps=4000):
    """q after dq/dy = C1(q) over y (RK4), the exact C1 term of a step of water y."""
    h = y / steps
    for _ in range(steps):
        k1 = c1(q, cat, d_s)
        k2 = c1(q + h * k1 / 2, cat, d_s)
        k3 = c1(q + h * k2 / 2, cat, d_s)
        k4 = c1(q + h * k3, cat, d_s)
        q += h * (k1 + 2 * k2 + 2 * k3 + k4) / 6
    return q


def plotfile(d, n):
    return os.path.join(d, "plt2d%05d" % n)


def read(d, n, level=0, extra=()):
    """The columns of one level of plotfile n; empty when the plotfile has no such level."""
    pf = plotfile(d, n)
    if erf_plotfile.finest_level(pf) < level:
        return {}
    fields = FIELDS + list(extra)
    hdr, data = erf_plotfile.read_fields(pf, fields, level=level)
    lo, hi = hdr["domains"][level]
    boxes = erf_plotfile.level_boxes(pf, level) if level > 0 else None
    cols = {}
    for i in range(lo[0], hi[0] + 1):
        for j in range(lo[1], hi[1] + 1):
            if boxes is not None and not any(b[0][0] <= i <= b[1][0] and b[0][1] <= j <= b[1][1]
                                             for b in boxes):
                continue
            cols[(i, j)] = {f: data[f][i - lo[0]][j - lo[1]][0] for f in fields}
    return cols


def close(a, b, rel):
    return abs(a - b) <= rel * max(abs(a), abs(b))


def check_c1(a, errors):
    for level in range(a.levels):
        n_cols = 0
        for n in range(a.steps + 1):
            for ij, v in read(a.dir, n, level).items():
                want = c1(v["seb_q_sfc"], a.cat, a.d_s)
                n_cols += 1
                if not close(v["seb_moisture_c1"], want, 1.0e-12):
                    errors.append(f"level {level} step {n} column {ij}: seb_moisture_c1 = "
                                  f"{v['seb_moisture_c1']!r}, C1(q_s = {v['seb_q_sfc']!r}) = {want!r}")
        if level > 0 and n_cols == 0:
            errors.append(f"level {level}: no columns in any plotfile")
    s0, sn = read(a.dir, 0), read(a.dir, a.steps)
    ij = next(iter(s0))
    q0, qn = s0[ij]["seb_q_sfc"], sn[ij]["seb_q_sfc"]
    c0 = s0[ij]["seb_moisture_c1"]
    if not abs(qn - q0) > 1.0e-9:
        errors.append(f"q_s did not move: {q0!r} -> {qn!r}")
    if not abs(c0 - 1.0) > 0.1:
        errors.append(f"C1 = {c0!r} is within 10 % of 1: the test does not tell the two apart")
    print(f"c1: {n_cols} column-plotfiles on {a.levels} level(s); q_s {q0:.12f} -> {qn:.12f}; "
          f"C1 {c0:.9f} -> {sn[ij]['seb_moisture_c1']:.9f}")


def check_off(a, errors):
    for n in range(a.steps + 1):
        for ij, v in read(a.dir, n).items():
            if v["seb_moisture_c1"] != 1.0:
                errors.append(f"off step {n} column {ij}: seb_moisture_c1 = {v['seb_moisture_c1']!r}")
    print("off: C1 = 1 at every step")


def check_pair(a, errors):
    extra = ("seb_ground_evaporation_share",) if a.share else ()
    if a.sublimation:
        extra += ("seb_snow_sublimation_total",)
    on0, on1 = read(a.on, 0), read(a.on, 1, extra=extra)
    off0, off1 = read(a.off, 0), read(a.off, 1)
    worst, n, shares, subs = 0.0, 0, [], []
    for ij, v0 in on0.items():
        if v0["seb_q_sfc"] != off0[ij]["seb_q_sfc"] or v0["seb_q_deep"] != off0[ij]["seb_q_deep"]:
            errors.append(f"pair column {ij}: the two legs do not start from the same state")
            continue
        q0, qd = v0["seb_q_sfc"], v0["seb_q_deep"]
        r = a.dt * (q0 - qd) / a.tau_q
        x = off1[ij]["seb_q_sfc"] - q0 + r
        x_e = -off1[ij]["seb_lh"] * a.dt / (L_V * RHO_W * a.d_s)
        s = on1[ij]["seb_ground_evaporation_share"] if a.share else 1.0
        shares.append(s)
        # The snow's sublimation is part of E: the leg without the input takes all of E from
        # q_s and returns all of the sublimation; with it, q_s lost s E and gets back s times
        # the sublimation (the rest enters the deep reservoir only).
        x_sub = (on1[ij]["seb_snow_sublimation_total"] / (RHO_W * a.d_s)
                 if a.sublimation else 0.0)
        subs.append(x_sub)
        q_mid = advance(q0, s * x_e, a.cat, a.d_s) - r
        x_in = x - x_e - (1.0 - s) * x_sub
        want = advance(q_mid, x_in, a.cat, a.d_s) if abs(x_in) > 0.0 else q_mid
        if a.sublimation:
            # The rule that returned all of the sublimation must give a q_s this check tells
            # apart from want, by far more than its tolerance, in every column.
            full = advance(q_mid, x - x_e, a.cat, a.d_s)
            if not abs(full - want) > 100.0 * a.rel * abs(want - q0):
                errors.append(f"pair column {ij}: the sublimation's share ({x_sub!r} as q_s, "
                              f"s = {s!r}) is too small to test its return")
        got = on1[ij]["seb_q_sfc"]
        if not abs(x) > a.min_water:
            errors.append(f"pair column {ij}: the water of the step ({x!r}) is not above "
                          f"{a.min_water!r}")
            continue
        err = abs((got - q0) - (want - q0)) / abs(want - q0)
        worst = max(worst, err)
        n += 1
        if err > a.rel:
            errors.append(f"pair column {ij}: q_s1 = {got!r} with the input, {want!r} from the "
                          f"leg without it (relative error of the change {err:.3e})")
    if a.share and not (0.05 < min(shares) and max(shares) < 0.99):
        errors.append(f"pair: the bare-soil shares {min(shares)!r} ... {max(shares)!r} do not "
                      "test the split")
    if a.sublimation:
        print(f"pair: sublimation as q_s {min(subs):.6e} ... {max(subs):.6e}")
    ij = next(iter(on0))
    print(f"pair: {n} columns; C1(q_s0) = {c1(on0[ij]['seb_q_sfc'], a.cat, a.d_s):.9f}; water of the "
          f"step without the input {off1[ij]['seb_q_sfc'] - on0[ij]['seb_q_sfc']:.6e}; share "
          f"{min(shares):.4f} ... {max(shares):.4f}; worst relative error {worst:.3e}")


def check_map(a, errors):
    import netCDF4  # only this check needs it
    with netCDF4.Dataset(a.wrfinput) as nc:
        isltyp = nc.variables["ISLTYP"][0, :, :]
        landmask = nc.variables["LANDMASK"][0, :, :]
    cats, n_land, n_keep = set(), 0, 0
    for n in (0, 1):
        for (i, j), v in read(a.dir, n).items():
            land = landmask[j, i] >= 0.5
            cat = int(isltyp[j, i])
            if not land:
                want = -999.0
            elif not usable(cat):
                want = c1(v["seb_q_sfc"], a.cat, a.d_s)
            else:
                want = c1(v["seb_q_sfc"], cat, a.d_s)
            if not close(v["seb_moisture_c1"], want, 1.0e-12):
                errors.append(f"map step {n} column ({i}, {j}), soil {cat}: seb_moisture_c1 = "
                              f"{v['seb_moisture_c1']!r}, expected {want!r}")
            if n == 0 and land:
                n_land += 1
                cats.add(cat)
                if usable(cat) and cat not in C1SAT:
                    n_keep += 1
    with open(a.log) as f:
        m = re.search(r"seb_moisture_c1_from_soil: (\d+) land columns of level 0", f.read())
    logged = int(m.group(1)) if m else 0
    if logged != n_keep:
        errors.append(f"map: the log counts {logged} land columns that keep C1 = 1, the file {n_keep}")
    with_tex = len([c for c in cats if c in C1SAT])
    if with_tex < 5 or n_keep == 0:
        errors.append(f"map: {with_tex} categories with a Table 2 texture and {n_keep} columns "
                      "without one; the check needs at least 5 and 1")
    print(f"map: {n_land} land columns, {len(cats)} soil categories ({with_tex} in Table 2), "
          f"{n_keep} columns keep C1 = 1")


def check_same(a, errors):
    """Plotfile a.first of a straight run (--on) and of a run restarted there (--off): the
    2D plotfile a restart writes before its first step. q_s, q_deep and C1 are equal bit for
    bit. The share is not part of the checkpoint: the restart writes -999 in every column,
    while the straight run holds the share of its last step (below 1 on a canopy). The
    restart's seb_lh is the default there (the latent heat is not part of the checkpoint),
    so it is not compared."""
    fields = ("seb_q_sfc", "seb_q_deep", "seb_moisture_c1")
    share = "seb_ground_evaporation_share"
    x, y = read(a.on, a.first, extra=(share,)), read(a.off, a.first, extra=(share,))
    if not x or set(x) != set(y):
        errors.append(f"same: plotfile {a.first} has no columns, or not the same in both runs")
        return
    for ij, v in x.items():
        for f in fields:
            if v[f] != y[ij][f]:
                errors.append(f"same column {ij}: {f} = {v[f]!r} and {y[ij][f]!r}")
        if y[ij][share] != -999.0:
            errors.append(f"same column {ij}: the restart's share is {y[ij][share]!r}, not -999")
    s = [v[share] for v in x.values()]
    if not max(s) < 0.99:
        errors.append(f"same: the straight run's share {max(s)!r} is not below 1, so -999 at "
                      "the restart does not show that the share was dropped")
    print(f"same: plotfile {a.first}, {len(x)} columns; straight run's share "
          f"{min(s):.4f} ... {max(s):.4f}, the restart's -999")


def main():
    p = argparse.ArgumentParser()
    p.add_argument("mode", choices=("c1", "off", "pair", "map", "same"))
    p.add_argument("--first", type=int, default=0, help="same: the plotfile to compare")
    p.add_argument("--dir")
    p.add_argument("--on", help="pair: the leg with the input")
    p.add_argument("--off", help="pair: the leg without it")
    p.add_argument("--steps", type=int, default=1)
    p.add_argument("--levels", type=int, default=1)
    p.add_argument("--cat", type=int, default=6, help="erf.radiation.seb_soil_type")
    p.add_argument("--d-s", type=float, default=0.1, help="erf.radiation.seb_moisture_layer_depth_m")
    p.add_argument("--tau-q", type=float, default=86400.0,
                   help="erf.radiation.seb_moisture_restore_timescale_s")
    p.add_argument("--dt", type=float, default=1.0, help="erf.fixed_dt")
    p.add_argument("--rel", type=float, default=1.0e-8, help="pair: relative tolerance")
    p.add_argument("--share", action="store_true",
                   help="pair: read the bare-soil share (a canopy) from the leg with the input")
    p.add_argument("--sublimation", action="store_true",
                   help="pair: the legs have snow; q_s gets back the share of its sublimation")
    p.add_argument("--min-water", type=float, default=1.0e-9,
                   help="pair: the least |q_s1 - q_s0 + R| without the input (m^3/m^3)")
    p.add_argument("--wrfinput", help="map: the wrfinput file")
    p.add_argument("--log", help="map: the run's log")
    a = p.parse_args()
    errors = []
    {"c1": check_c1, "off": check_off, "pair": check_pair, "map": check_map,
     "same": check_same}[a.mode](a, errors)
    for e in errors[:20]:
        print("FAIL:", e)
    if errors:
        print(f"{len(errors)} failure(s)")
        return 1
    print("PASS")
    return 0


if __name__ == "__main__":
    sys.exit(main())
