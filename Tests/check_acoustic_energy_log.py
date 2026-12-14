#!/usr/bin/env python3
"""Check erf.acoustic_energy_data_log against plotfiles and a growth bound.

Usage: check_acoustic_energy_log.py <log> <plotfile>:<row> [<plotfile>:<row> ...]
                                    [--tol T] [--growth-tol G]
                                    [--expect-pot0 E] [--expect-tol R]

ERF writes the volume integral of the linear acoustic energy density

    e_a = p'^2 / (2 rho_0 c_0^2) + rho_0 |u'|^2 / 2,   c_0^2 = gamma p_0 / rho_0,

with p' = p - p_0 from the base state and u' = u (erf.acoustic_energy_ref_vel = 0).
For each plotfile:row pair this script computes Ea_pot and Ea_kin from the plotfile's
pressure, pres_hse, dens_hse, cell-centered velocities and detJ on a single-level mesh
with unit map factors, and compares them with data row <row> of the log (1 = the first;
-1 = the last), which carries 6 significant digits. It then requires that Ea_tot never
exceeds (1 + G) Ea_tot(0), and, with --expect-pot0, that Ea_pot(0) is within the
relative tolerance R of E (e.g. the analytical integral of the initial pulse).
Exit status 0 on pass, 1 on a failure.
"""

import argparse
import math
import os
import sys

_here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(_here, "..", "Exec", "Tools"))
import erf_plotfile  # noqa: E402

GAMMA = 1.4  # ERF_Constants.H: Cp_d / (Cp_d - R_d) for dry air


def read_log(path):
    rows = []
    with open(path) as fh:
        for ln in fh:
            if ln.strip() and not ln.lstrip().startswith("#"):
                rows.append([float(v) for v in ln.split()])
    return rows


def plotfile_energy(plotfile):
    names = ["pressure", "pres_hse", "dens_hse", "x_velocity", "y_velocity", "z_velocity", "detJ"]
    hdr, d = erf_plotfile.read_fields(plotfile, names)
    lo, hi = hdr["domains"][0]
    dx = hdr["dx"]
    dv = dx[0] * dx[1] * dx[2]
    pot = kin = 0.0
    for i in range(hi[0] - lo[0] + 1):
        for j in range(hi[1] - lo[1] + 1):
            for k in range(hi[2] - lo[2] + 1):
                p0 = d["pres_hse"][i][j][k]
                r0 = d["dens_hse"][i][j][k]
                pp = d["pressure"][i][j][k] - p0
                u2 = (d["x_velocity"][i][j][k] ** 2 + d["y_velocity"][i][j][k] ** 2
                      + d["z_velocity"][i][j][k] ** 2)
                w = d["detJ"][i][j][k] * dv
                pot += 0.5 * pp * pp / (GAMMA * p0) * w
                kin += 0.5 * r0 * u2 * w
    return pot, kin


def main(argv):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("log")
    ap.add_argument("pairs", nargs="+", metavar="plotfile:row")
    ap.add_argument("--tol", type=float, default=5e-6)
    ap.add_argument("--growth-tol", type=float, default=0.01)
    ap.add_argument("--expect-pot0", type=float)
    ap.add_argument("--expect-tol", type=float, default=0.05)
    a = ap.parse_args(argv)

    rows = read_log(a.log)
    # time Ea_pot Ea_kin Ea_tot, then P_heat, p_mean and dps_dt, which this check does not use
    if not rows or any(len(r) < 4 for r in rows):
        print("FAIL: %s has no data rows, or a row with fewer than 4 columns" % a.log)
        return 1
    ok = True

    for pair in a.pairs:
        plotfile, row = pair.rsplit(":", 1)
        row = int(row)
        t, lpot, lkin, ltot = rows[row - 1 if row > 0 else row][:4]
        pot, kin = plotfile_energy(plotfile)
        for name, logged, ref in (("Ea_pot", lpot, pot), ("Ea_kin", lkin, kin)):
            rel = abs(logged - ref) / abs(ref) if ref != 0.0 else abs(logged)
            good = ref > 0.0 and rel <= a.tol
            ok &= good
            print("%s t = %g  %s  log %.6e  plotfile %.6e  rel %.2e  %s"
                  % (os.path.basename(plotfile), t, name, logged, ref, rel, "ok" if good else "FAIL"))
        rel = abs(ltot - (lpot + lkin)) / ltot
        if rel > a.tol:
            ok = False
            print("FAIL: Ea_tot %.6e != Ea_pot + Ea_kin %.6e" % (ltot, lpot + lkin))

    e0 = rows[0][3]
    emax = max(r[3] for r in rows)
    finite = all(math.isfinite(v) for r in rows for v in r)
    good = finite and e0 > 0.0 and emax <= (1.0 + a.growth_tol) * e0
    ok &= good
    print("Ea_tot(0) = %.6e, max Ea_tot / Ea_tot(0) = %.6f over %d rows (t = %g)  %s"
          % (e0, emax / e0, len(rows), rows[-1][0], "ok" if good else "FAIL"))

    if a.expect_pot0 is not None:
        rel = abs(rows[0][1] - a.expect_pot0) / a.expect_pot0
        good = rel <= a.expect_tol
        ok &= good
        print("Ea_pot(0) = %.6e, expected %.6e, rel %.2e  %s"
              % (rows[0][1], a.expect_pot0, rel, "ok" if good else "FAIL"))

    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
