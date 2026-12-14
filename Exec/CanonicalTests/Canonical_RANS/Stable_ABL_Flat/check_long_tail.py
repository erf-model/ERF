#!/usr/bin/env python3
"""Check the long-tail stable mixing of the k-eqn closure on the stable flat case.

Usage: check_long_tail.py --lambda LAMBDA [--rtol RTOL] <plotfile without> <plotfile with>

RTOL (default 1e-9) is the relative tolerance of the cell-by-cell pin of Kmv
and Khv; a single-precision build passes 1e-5 (round-off is about 3e-7 there).

The first run has erf.rans_long_tail_length = 0, the second LAMBDA (m). In
every cell the closure stores rho nu_t (Kmv) and rho nu_t' (Khv; the case runs
with erf.rans_consistent_diffusivities), the length l, the stability
functions cmu and cmu', the dissipation, and, with the mixing on, the N^2 and
strain magnitude S it used (lt_N2, lt_shear). All come from the same kernel at
the start of the last step. The k the closure saw is recovered from the
dissipation, diss = rho Cmu0^3 k^1.5 / l. With z the wall distance, the
long-tail diffusivities written out again from the published form
(IFS documentation Part IV, Cy50r1, Eqs. 3.55 and 3.57; b = 5, d = 1),

    1/l_lt = 1/(kappa z) + 1/LAMBDA,  Ri = N^2 / S^2,
    K_m = l_lt^2 S / (1 + 2 b Ri / sqrt(1 + d Ri)),
    K_h = l_lt^2 S / (1 + 2 b Ri sqrt(1 + d Ri))      (0 unless N^2 > 0, S > 0),

pin the stored fields cell by cell to round-off:

    Kmv = rho max(cmu  sqrt(k) l, K_m),   Khv = rho max(cmu' sqrt(k) l, K_h).

Without the mixing the same relations hold with K_m = K_h = 0, and lt_N2 and
lt_shear are 0. lt_N2 and lt_shear are also compared with g / theta_ref
dtheta/dz and |dU/dz| from the plotted end-of-step profiles (5 %; the
closure saw the start-of-step state, 1.8 % away at most), so a
diagnostic that stores the wrong quantity fails.

The test runs from input_sounding_shear, which adds a shear of 0.02 1/s to the
stratified layer above 100 m (Ri about 0.9), where the closure's k is near its
floor. Guards against a vacuous pass: all fields finite, the mixing raising
nu_t and nu_t' by more than 5 % and to more than 0.01 m^2/s in at least 10 cells
each, and the two runs different.
"""

import math
import os
import sys

_here = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [_here, os.path.join(_here, ".."), os.path.join(_here, "..", "..", "..", "Tools")]
import erf_plotfile  # noqa: E402
import rans_checks as rc  # noqa: E402

FIELDS = ["density", "x_velocity", "y_velocity", "theta", "Kmv", "Khv", "Lturb", "diss",
          "cmu", "cmu_prime", "walldist", "lt_N2", "lt_shear"]
KAPPA = 0.41
GRAV = 9.81
THETA_REF = 265.0   # erf.theta_ref of inputs_stable
B, D = 5.0, 1.0
K_MIN = 0.01        # m^2/s: an activity guard well above a nu_t of a k at its floor


def long_tail(lam, z, n2, s):
    if not (lam > 0 and n2 > 0 and s > 0 and z > 0):
        return 0.0, 0.0
    ri = n2 / (s * s)
    l = 1.0 / (1.0 / (KAPPA * z) + 1.0 / lam)
    q = math.sqrt(1.0 + D * ri)
    return l * l * s / (1.0 + 2.0 * B * ri / q), l * l * s / (1.0 + 2.0 * B * ri * q)


def main(argv):
    lam = None
    rtol = 1e-9
    args = []
    it = iter(argv)
    for a in it:
        if a == "--lambda":
            try:
                lam = float(next(it))
            except (StopIteration, ValueError):
                print(__doc__)
                return 2
        elif a == "--rtol":
            try:
                rtol = float(next(it))
            except (StopIteration, ValueError):
                print(__doc__)
                return 2
        else:
            args.append(a)
    if lam is None or not lam > 0 or not 0 < rtol < 1e-3 or len(args) != 2:
        print(__doc__)
        return 2

    rep = rc.Report()
    runs = {}
    for label, plt, lam_run in zip(("off", "on"), args, (0.0, lam)):
        hdr, f = erf_plotfile.read_fields(plt, FIELDS)
        nx, ny, nz = [hdr["hi"][d] - hdr["lo"][d] + 1 for d in range(3)]
        dz = hdr["dx"][2]
        cells = [(i, j, k) for i in range(nx) for j in range(ny) for k in range(nz)]
        err_m, err_h, finite = 0.0, 0.0, True
        n_m, n_h = 0, 0
        err_n2, err_s, n_cmp = 0.0, 0.0, 0
        max_diag = 0.0
        for (i, j, k) in cells:
            finite = finite and all(math.isfinite(f[fl][i][j][k]) for fl in FIELDS)
            rho = f["density"][i][j][k]
            lt = f["Lturb"][i][j][k]
            sqrt_k = (f["diss"][i][j][k] * lt / (rho * rc.CMU0 ** 3)) ** (1.0 / 3.0)
            nut = f["cmu"][i][j][k] * sqrt_k * lt
            nutp = f["cmu_prime"][i][j][k] * sqrt_k * lt
            n2, s = f["lt_N2"][i][j][k], f["lt_shear"][i][j][k]
            km, kh = long_tail(lam_run, f["walldist"][i][j][k], n2, s)
            kmv, khv = rho * max(nut, km), rho * max(nutp, kh)
            err_m = max(err_m, abs(f["Kmv"][i][j][k] - kmv) / max(abs(kmv), 1e-300))
            err_h = max(err_h, abs(f["Khv"][i][j][k] - khv) / max(abs(khv), 1e-300))
            n_m += km > 1.05 * nut and km > K_MIN
            n_h += kh > 1.05 * nutp and kh > K_MIN
            max_diag = max(max_diag, abs(n2), abs(s))
            # the diagnostics against the plotted profiles, away from the bottom and top
            if lam_run > 0 and 2 <= k <= nz - 3:
                th = f["theta"][i][j]
                n2_plot = GRAV / THETA_REF * (th[k + 1] - th[k - 1]) / (2.0 * dz)
                du = (f["x_velocity"][i][j][k + 1] - f["x_velocity"][i][j][k - 1]) / (2.0 * dz)
                dv = (f["y_velocity"][i][j][k + 1] - f["y_velocity"][i][j][k - 1]) / (2.0 * dz)
                s_plot = math.hypot(du, dv)
                if n2_plot > 1e-5 and s_plot > 1e-3 and km > K_MIN:
                    err_n2 = max(err_n2, abs(n2 - n2_plot) / n2_plot)
                    err_s = max(err_s, abs(s - s_plot) / s_plot)
                    n_cmp += 1
        rep.check("[%s] all fields finite" % label, 1.0 if finite else 0.0, 1.0, 0.0)
        rep.check("[%s] max rel err Kmv vs rho max(nu_t, K_m)" % label, err_m, 0.0, rtol, "max")
        rep.check("[%s] max rel err Khv vs rho max(nu_t', K_h)" % label, err_h, 0.0, rtol, "max")
        if lam_run > 0:
            rep.check("[on] cells with K_m > 1.05 nu_t, > 0.01", float(n_m), 10.0, 0.0, "min")
            rep.check("[on] cells with K_h > 1.05 nu_t', > 0.01", float(n_h), 10.0, 0.0, "min")
            rep.check("[on] cells compared with the profiles", float(n_cmp), 10.0, 0.0, "min")
            rep.check("[on] max rel err lt_N2 vs g/theta_ref dtheta/dz", err_n2, 0.0, 0.05, "max")
            rep.check("[on] max rel err lt_shear vs |dU/dz|", err_s, 0.0, 0.05, "max")
            print("[on] long tail raises nu_t in %d and nu_t' in %d of %d cells" % (n_m, n_h, len(cells)))
        else:
            rep.check("[off] max |lt_N2|, |lt_shear| (off writes 0)", max_diag, 0.0, 0.0, "max")
        runs[label] = (cells, f)

    cells, fa = runs["off"]
    _, fb = runs["on"]
    dkmv = max(abs(fa["Kmv"][i][j][k] - fb["Kmv"][i][j][k]) for (i, j, k) in cells)
    rep.check("max |Kmv_off - Kmv_on| > 0 [kg/m/s]", dkmv, 1e-300, 0.0, "min")

    rep.dump()
    return 1 if rep.failed else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
