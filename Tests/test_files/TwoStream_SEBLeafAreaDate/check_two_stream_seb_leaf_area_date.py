#!/usr/bin/env python3
"""Checks of erf.radiation.seb_leaf_area_index_follows_date (see README.md).

With the input, the leaf area index of the balance is Noah-MP's monthly table value of the
land-use category interpolated to the model date, start_datetime plus the level's time,
as Noah-MP interpolates it (PhenologyMainMod): with the day of the year d (0 at 1 January
00:00, fractions of a day kept, whole seconds) and the days of the year n,

    T = 12 d / n,  m1 = int(T + 0.5),  m2 = m1 + 1,  w1 = (m1 + 0.5) - T,
    LAI = w1 LAI(m1) + (1 - w1) LAI(m2),

with months 0 and 13 wrapping to December and January, and in the southern hemisphere
(rad_cons_lat < 0) the months moved by half a year (d + n/2, wrapped). This script holds its
own copy of the LAI_<MON> row it needs (NoahmpTable.TBL, &noahmp_modis_parameters) and of
the formula, and checks the plotfiles against them:

  date   every column of every level of every plotfile n: seb_leaf_area_index is LAI at
         start + n dt, the value the next step takes; the value must move over the run.
  same   two legs' plotfile N agree, bit for bit, in the fields that the balance forms
         (seb_canopy_resistance, seb_lh, seb_t_sfc, seb_q_sfc).
  differ two legs' plotfile N differ in seb_canopy_resistance by more than 10 % in every
         column.
"""

import argparse
import calendar
import datetime
import os
import sys

_here = os.path.dirname(os.path.abspath(__file__))
for d in (_here, os.path.join(_here, "..", "..", "..", "Exec", "Tools"), os.environ.get("ERF_TOOLS", "")):
    if d:
        sys.path.insert(0, d)
import erf_plotfile  # noqa: E402

# NoahmpTable.TBL, &noahmp_modis_parameters, LAI_JAN ... LAI_DEC of each category used here.
LAI = {10: [0.4, 0.5, 0.6, 0.7, 1.2, 3.0, 3.5, 1.5, 0.7, 0.6, 0.5, 0.4]}

FIELDS = ["seb_leaf_area_index", "seb_canopy_resistance", "seb_lh", "seb_t_sfc", "seb_q_sfc"]
PHYSICS = FIELDS[1:]


def lai_at(cat, epoch, southern):
    """The table value at the epoch time (UTC), whole seconds."""
    t = datetime.datetime(1970, 1, 1) + datetime.timedelta(seconds=int(epoch // 1))
    n = 366 if calendar.isleap(t.year) else 365
    day = (t.timetuple().tm_yday - 1) + (t.hour * 3600 + t.minute * 60 + t.second) / 86400.0
    if southern:
        day = (day + n / 2.0) % n
    month = 12.0 * day / n
    m1 = int(month + 0.5)
    m2 = m1 + 1
    w1 = (m1 + 0.5) - month
    v = LAI[cat]

    def at(m):
        return v[(m - 1) % 12]
    return w1 * at(m1) + (1.0 - w1) * at(m2)


def epoch_of(date):
    return calendar.timegm(datetime.datetime.strptime(date, "%Y-%m-%d %H:%M:%S").timetuple())


def plotfile(d, n):
    return os.path.join(d, "plt2d%05d" % n)


def read(d, n, level=0):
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


def check_date(a, errors):
    t0 = epoch_of(a.start)
    n_cols = [0] * a.levels
    for level in range(a.levels):
        for n in range(a.first, a.steps + 1):
            want = lai_at(a.cat, t0 + n * a.dt, a.lat < 0.0)
            for ij, v in read(a.dir, n, level).items():
                n_cols[level] += 1
                if abs(v["seb_leaf_area_index"] - want) > 1.0e-13 * want:
                    errors.append(f"level {level} step {n} column {ij}: seb_leaf_area_index = "
                                  f"{v['seb_leaf_area_index']!r}, the table at start + {n} dt = {want!r}")
    for level, c in enumerate(n_cols):
        if c == 0:
            errors.append(f"level {level}: no columns in any plotfile")
    first = lai_at(a.cat, t0 + a.first * a.dt, a.lat < 0.0)
    last = lai_at(a.cat, t0 + a.steps * a.dt, a.lat < 0.0)
    if not abs(last - first) > 1.0e-12:
        errors.append(f"the table value does not move over the run ({first!r} -> {last!r})")
    print(f"date: {sum(n_cols)} column-plotfiles on {a.levels} level(s); LAI {first:.15f} -> {last:.15f}")


def check_same(a, errors):
    x, y = read(a.dir, a.steps), read(a.other, a.steps)
    for ij, v in x.items():
        for f in PHYSICS:
            if v[f] != y[ij][f]:
                errors.append(f"same column {ij}: {f} = {v[f]!r} and {y[ij][f]!r}")
    print(f"same: {len(x)} columns, {len(PHYSICS)} fields bit for bit")


def check_differ(a, errors):
    x, y = read(a.dir, a.steps), read(a.other, a.steps)
    lo = min(abs(v["seb_canopy_resistance"] / y[ij]["seb_canopy_resistance"] - 1.0) for ij, v in x.items())
    if not lo > 0.1:
        errors.append(f"differ: the canopy resistances of the two legs differ by only {lo:.3e}")
    print(f"differ: canopy resistance differs by at least {100 * lo:.1f} %")


def main():
    p = argparse.ArgumentParser()
    p.add_argument("mode", choices=("date", "same", "differ", "lai"))
    p.add_argument("--dir")
    p.add_argument("--other")
    p.add_argument("--steps", type=int, default=1)
    p.add_argument("--first", type=int, default=0, help="date: the first plotfile")
    p.add_argument("--levels", type=int, default=1)
    p.add_argument("--start", default="2026-04-01 00:00:00", help="start_datetime")
    p.add_argument("--dt", type=float, default=1.0, help="erf.fixed_dt")
    p.add_argument("--cat", type=int, default=10, help="erf.radiation.seb_vegetation_type")
    p.add_argument("--lat", type=float, default=39.80986, help="erf.rad_cons_lat")
    a = p.parse_args()
    if a.mode == "lai":
        # The table value at start + steps dt, for a deck (printed to round-trip).
        print(repr(lai_at(a.cat, epoch_of(a.start) + a.steps * a.dt, a.lat < 0.0)))
        return 0
    errors = []
    {"date": check_date, "same": check_same, "differ": check_differ}[a.mode](a, errors)
    for e in errors[:20]:
        print("FAIL:", e)
    if errors:
        print(f"{len(errors)} failure(s)")
        return 1
    print("PASS")
    return 0


if __name__ == "__main__":
    sys.exit(main())
