#!/usr/bin/env python3
"""Checks of erf.radiation.seb_albedo_saturated and seb_albedo_sun_angle (see README.md).

The bare soil's albedo is Noah-MP's (NCAR/TN-575+STR, Eqs. 3.6.53-3.6.54),

    a_soil = min(a_sat + max(0.11 - 0.40 theta, 0), a_dry),

with theta the water of the surface layer at the start of the step (seb_q_sfc of the plotfile
before); with the vegetated fraction f the ground's is f a_dry + (1 - f) a_soil. The direct
beam's is the ground's times 2.14 / (1 + 1.48 mu) (Yang et al. 2008, Eq. 14). This script
holds its own copy of both.

  wet       both albedos of every column and step; the run must pass the dry cap, the linear
            part and the saturated value. With --off, the shortwave that came down, read back
            from seb_sw_net with the direct albedo, is that of the run without the inputs read
            back with its one albedo (the deck has no scattering: all of it is beam).
  off       the one albedo of the input, and no seb_albedo_dir.
  calendar  mu read back from the two albedos is the sun's at the deck's date and place, from
            a separate low-accuracy solar formula (to 0.003).
  nest      level 0's albedos are the formulas'; a nest on the ground: its albedos and net shortwave are the coarse level's.
  veg       wet, and the canopy resistance is that of the run without the inputs: the same
            light comes down.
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

FIELDS = ["seb_albedo", "seb_albedo_dir", "seb_q_sfc", "seb_sw_net"]


def read(d, n, level=0, fields=None):
    """The columns of one level of plotfile n; empty when the plotfile has no such level."""
    fields = fields or FIELDS
    pf = os.path.join(d, "plt2d%05d" % n)
    if erf_plotfile.finest_level(pf) < level:
        return {}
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


def soil_albedo(theta, a):
    return min(a.sat + max(0.11 - 0.40 * theta, 0.0), a.dry)


def ratio(mu):
    return 2.14 / (1.0 + 1.48 * mu)


def near(x, y, tol):
    return abs(x - y) <= tol


def check_wet(a, errors, fveg=0.0):
    branches = {"dry": 0, "linear": 0, "saturated": 0}
    for level in range(a.levels):
        n_checked = 0
        steps = [read(a.dir, n, level) for n in range(a.steps + 1)]
        for n in range(1, a.steps + 1):
            for ij, v in steps[n].items():
                if ij not in steps[n - 1]:
                    continue
                theta = steps[n - 1][ij]["seb_q_sfc"]
                soil = soil_albedo(theta, a)
                branches["dry" if soil == a.dry else "saturated" if soil == a.sat else "linear"] += 1
                want = fveg * a.dry + (1.0 - fveg) * soil
                where = f"level {level} step {n} column {ij} (theta {theta!r})"
                if not near(v["seb_albedo"], want, 1.0e-12):
                    errors.append(f"{where}: seb_albedo {v['seb_albedo']!r}, expected {want!r}")
                if not near(v["seb_albedo_dir"], want * ratio(a.mu), 1.0e-12):
                    errors.append(f"{where}: seb_albedo_dir {v['seb_albedo_dir']!r}, expected "
                                  f"{want * ratio(a.mu)!r}")
                n_checked += 1
        if n_checked == 0:
            errors.append(f"level {level}: no column checked")
        print(f"level {level}: {n_checked} column-steps")
    if a.branches and min(branches.values()) == 0:
        errors.append(f"the run does not pass all three parts of the soil's albedo: {branches}")
    print(f"soil albedo: {branches}")
    if a.off:
        for n in range(1, a.off_steps + 1):
            on, off = read(a.dir, n), read(a.off, n)
            for ij in on:
                down_on = on[ij]["seb_sw_net"] / (1.0 - on[ij]["seb_albedo_dir"])
                down_off = off[ij]["seb_sw_net"] / (1.0 - a.dry)
                if not (down_off > 100.0 and near(down_on, down_off, 1.0e-9 * down_off)):
                    errors.append(f"step {n} column {ij}: the shortwave down read back is "
                                  f"{down_on!r}, without the inputs {down_off!r}")


def check_off(a, errors):
    for n in range(1, a.steps + 1):
        for ij, v in read(a.dir, n).items():
            if v["seb_albedo"] != a.dry or v["seb_albedo_dir"] != -999.0:
                errors.append(f"step {n} column {ij}: seb_albedo {v['seb_albedo']!r}, "
                              f"seb_albedo_dir {v['seb_albedo_dir']!r}")


def cos_zenith(day, hour, lat, lon):
    """The declination as a short Fourier series (Spencer 1971), and the hour angle of the mean
    sun: ERF's solar geometry has no equation of time (about 4 minutes on 1 April)."""
    g = 2.0 * math.pi * (day - 1 + hour / 24.0) / 365.0
    decl = (0.006918 - 0.399912 * math.cos(g) + 0.070257 * math.sin(g) - 0.006758 * math.cos(2 * g)
            + 0.000907 * math.sin(2 * g) - 0.002697 * math.cos(3 * g) + 0.00148 * math.sin(3 * g))
    ha = math.radians(15.0 * (hour - 12.0) + lon)
    la = math.radians(lat)
    return math.sin(la) * math.sin(decl) + math.cos(la) * math.cos(decl) * math.cos(ha)


def check_calendar(a, errors):
    want = cos_zenith(a.day, a.hour, a.lat, a.lon)
    v = next(iter(read(a.dir, 1).values()))
    mu = (2.14 * v["seb_albedo"] / v["seb_albedo_dir"] - 1.0) / 1.48
    if not near(mu, want, 0.003):
        errors.append(f"mu read back is {mu!r}, the sun's {want!r}")
    print(f"calendar: mu {mu:.5f}, solar formula {want:.5f}")


def check_nest(a, errors):
    for n in range(1, a.steps + 1):
        crse, fine = read(a.dir, n), read(a.dir, n, 1)
        if not fine:
            errors.append(f"step {n}: no level 1")
            continue
        ref = crse[max(crse)]  # the last column, which the nest does not cover
        before = read(a.dir, n - 1)[max(crse)]
        want = soil_albedo(before["seb_q_sfc"], a)
        if not (near(ref["seb_albedo"], want, 1.0e-12) and want < a.dry):
            errors.append(f"step {n}: level 0's albedo {ref['seb_albedo']!r}, expected {want!r}")
        if not near(ref["seb_albedo_dir"], ref["seb_albedo"] * ratio(a.mu), 1.0e-12):
            errors.append(f"step {n}: level 0's direct albedo is not the formula's")
        for ij, v in fine.items():
            for f in FIELDS:
                if not near(v[f], ref[f], 1.0e-9 * abs(ref[f])):
                    errors.append(f"step {n} nest column {ij}: {f} {v[f]!r}, level 0 {ref[f]!r}")
    print(f"nest: {len(fine)} columns")


def check_veg(a, errors):
    check_wet(a, errors, a.fveg)
    f = ["seb_canopy_resistance", "seb_albedo", "seb_albedo_dir"]
    for n in range(2, a.off_steps + 1):
        on, off = read(a.dir, n, 0, f), read(a.veg_off, n, 0, f)
        for ij in on:
            r_on, r_off = on[ij][f[0]], off[ij][f[0]]
            # The skins of the two runs differ by about 1e-3 K after a step.
            if not near(r_on, r_off, 1.0e-3 * r_off):
                errors.append(f"step {n} column {ij}: canopy resistance {r_on!r}, without the "
                              f"inputs {r_off!r}")
    print(f"veg: canopy resistance {r_on:.4f} s/m, without the inputs {r_off:.4f} s/m")


def main():
    p = argparse.ArgumentParser()
    p.add_argument("mode", choices=["wet", "off", "calendar", "nest", "veg"])
    p.add_argument("--dir", required=True)
    p.add_argument("--off")
    p.add_argument("--veg-off")
    p.add_argument("--off-steps", type=int, default=3)
    p.add_argument("--steps", type=int, default=10)
    p.add_argument("--levels", type=int, default=1)
    p.add_argument("--branches", action="store_true")
    p.add_argument("--dry", type=float, default=0.25)
    p.add_argument("--sat", type=float, default=0.15)
    p.add_argument("--mu", type=float, default=0.5)
    p.add_argument("--fveg", type=float, default=0.75)
    p.add_argument("--day", type=int, default=91)     # 1 April
    p.add_argument("--hour", type=float, default=15.0)
    p.add_argument("--lat", type=float, default=40.0)
    p.add_argument("--lon", type=float, default=-105.0)
    a = p.parse_args()
    errors = []
    {"wet": check_wet, "off": check_off, "calendar": check_calendar, "nest": check_nest,
     "veg": check_veg}[a.mode](a, errors)
    for e in errors[:20]:
        print("FAIL", e)
    print(f"{a.mode}: {'FAILED, %d errors' % len(errors) if errors else 'passed'}")
    return 1 if errors else 0


if __name__ == "__main__":
    sys.exit(main())
