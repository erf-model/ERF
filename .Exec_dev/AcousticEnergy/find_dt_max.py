#!/usr/bin/env python3
"""
Find, for each terrain slope s_x, the maximum fixed time step dt that keeps the
volume-integrated acoustic energy of the inputs_ridge problem from growing (or
the run from crashing) when the acoustic substepping is turned off
(erf.timestepping_type = RK3_NoSubstepping), so dt is limited by the explicit
acoustic CFL condition. Every run sets erf.initial_dz = --initial-dz (10.0 by
default) on the command line.

For every s_x the search starts at --dt-guess, steps up (if stable) or down (if
unstable) by a factor that doubles in log space each step to bracket the
stability boundary, then bisects the bracket geometrically until the relative
width is below --rtol. Stability is assumed to be monotonic in dt.

A run is UNSTABLE if any of the following holds:
  * ERF exits with a nonzero code or the log stops before stop_time (crash),
  * the acoustic energy becomes non-finite,
  * the energy exceeds --kill-factor * E(t=0) (the run is killed early), or
  * the exponential growth rate sigma of E fitted over the last --fit-frac of
    the run (fit_acoustic_energy.fit_log_energy) exceeds --sigma-tol AND the
    energy over that window rises above (1 + --growth-tol) * E(t=0). The second
    condition keeps a bounded oscillation of E (pulse reflecting off the
    terrain), whose fit window can land on an upswing, from counting as growth.

Each run lives in runs_dt/sx_<s_x>/dt_<dt>/ and its verdict is cached in
result.json there, so rerunning the script resumes instead of recomputing.
Results go to dt_max.csv and the plot (s_x vs dt_max, with the analytical
limit dt = C / (c_0 sqrt((1/dx + s_x/dz)^2 + (1/dz)^2)) for C = 1 and 0.7) to
dt_max.png.

Usage:
    python find_dt_max.py [--sx 0.1 0.2 ... 0.8] [--rtol 0.01] [--jobs 4]
                          [--np 1] [--stop-time T] [--dt-guess DT] [--plot-only]
"""
import argparse
import csv
import json
import math
import shlex
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np

from find_beta_s_min import (PLOT_STYLE, check_exe, default_exe, first_energy, last_energy,
                             stop_time_from_inputs)
from fit_acoustic_energy import fit_log_energy, read_log

HERE = Path(__file__).resolve().parent
LOGNAME = "acoustic_energy.log"


def parse_args():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--sx", type=float, nargs="+",
                        default=[round(0.1 * i, 1) for i in range(1, 9)],
                        help="terrain slopes to test (default: 0.1 ... 0.8)")
    parser.add_argument("--exe", default=default_exe(), help="default: ERF/Exec/ERF3d.*.ex")
    parser.add_argument("--inputs", default=str(HERE / "inputs_ridge"))
    parser.add_argument("--rundir", default=str(HERE / "runs_dt"))
    parser.add_argument("--np", type=int, default=1, help="MPI ranks per run")
    parser.add_argument("--mpirun", default="mpirun",
                        help="MPI launcher ('' to run the executable directly)")
    parser.add_argument("--jobs", type=int, default=1,
                        help="number of s_x searches run concurrently")
    parser.add_argument("--stop-time", type=float, default=None,
                        help="override stop_time from the inputs file")
    parser.add_argument("--extra", default="",
                        help="extra ParmParse overrides passed to every run")
    parser.add_argument("--dt-guess", type=float, default=0.0285,
                        help="first dt tried for every s_x")
    parser.add_argument("--dt-lo", type=float, default=1.0e-4, help="smallest dt tried")
    parser.add_argument("--dt-hi", type=float, default=1.0, help="largest dt tried")
    parser.add_argument("--factor", type=float, default=1.25,
                        help="initial bracketing factor in dt (squares each step)")
    parser.add_argument("--rtol", type=float, default=0.01,
                        help="stop bisecting when dt_unstable/dt_max - 1 is below this")
    parser.add_argument("--sigma-tol", type=float, default=0.0,
                        help="largest fitted growth rate [1/s] still counted as stable")
    parser.add_argument("--growth-tol", type=float, default=0.01,
                        help="a positive sigma only counts as unstable once E exceeds "
                             "(1 + growth_tol) * E(t=0) in the fit window")
    parser.add_argument("--fit-frac", type=float, default=0.5,
                        help="fit sigma over this trailing fraction of the run")
    parser.add_argument("--kill-factor", type=float, default=10.0,
                        help="kill a run once E exceeds this multiple of E(t=0)")
    parser.add_argument("--initial-dz", type=float, default=10.0,
                        help="erf.initial_dz [m] passed to every run")
    parser.add_argument("--dx", type=float, default=100.0,
                        help="horizontal spacing [m] for the analytical dt limit")
    parser.add_argument("--c0", type=float, default=math.sqrt(1.4 * 287.0 * 280.0),
                        help="sound speed [m/s] for the analytical dt limit and Courant number")
    parser.add_argument("--csv", default=str(HERE / "dt_max.csv"))
    parser.add_argument("--plot", default=str(HERE / "dt_max.png"))
    parser.add_argument("--plot-only", action="store_true",
                        help="only replot the existing --csv")
    parser.add_argument("--show", action="store_true", help="show the plot interactively")
    return parser.parse_args()


def run_case(args, s_x, dt, stop_time):
    """Run ERF at (s_x, dt) without substepping and return a verdict dict (cached in result.json)."""
    rundir = Path(args.rundir) / f"sx_{s_x:.3f}" / f"dt_{dt:.6f}"
    result_file = rundir / "result.json"
    if result_file.exists():
        return json.loads(result_file.read_text())

    rundir.mkdir(parents=True, exist_ok=True)
    logfile = rundir / LOGNAME
    logfile.unlink(missing_ok=True)

    cmd = shlex.split(args.mpirun) + ["-n", str(args.np)] if args.mpirun else []
    cmd += [args.exe, args.inputs,
            f"prob.ridge_slope={s_x}", f"erf.fixed_dt={dt}", f"erf.initial_dz={args.initial_dz}",
            "erf.timestepping_type=RK3_NoSubstepping",
            f"erf.acoustic_energy_data_log={LOGNAME}",
            f"stop_time={stop_time}"] + shlex.split(args.extra)

    t0 = time.time()
    killed = False
    with open(rundir / "run.out", "w") as out:
        proc = subprocess.Popen(cmd, cwd=rundir, stdout=out, stderr=subprocess.STDOUT)
        E0 = None
        while proc.poll() is None:
            time.sleep(2.0)
            if E0 is None and logfile.exists():
                E0 = first_energy(logfile)
            last = last_energy(logfile)
            if E0 and last and (not math.isfinite(last[1]) or last[1] > args.kill_factor * E0):
                proc.terminate()
                try:
                    proc.wait(timeout=30)
                except subprocess.TimeoutExpired:
                    proc.kill()
                killed = True
                break
        returncode = proc.wait()

    res = {"s_x": s_x, "dt": dt, "returncode": returncode,
           "wall_time": time.time() - t0, "sigma": None, "t_end": None}
    if killed:
        res.update(stable=False, reason=f"E > {args.kill_factor:g} E(0), killed")
    elif not logfile.exists():
        # ERF died before writing a single step: almost always a setup error, not an
        # instability, so stop instead of letting the search walk down to dt_lo
        abort = [l for l in (rundir / "run.out").read_text().splitlines() if "Abort" in l]
        raise RuntimeError(f"{rundir}: no {LOGNAME} (return code {returncode})"
                           + (f": {abort[0].strip()}" if abort else f"; see {rundir / 'run.out'}"))
    else:
        data = read_log(logfile)
        t, E = data[:, 0], data[:, 3]
        res["t_end"] = float(t[-1]) if len(t) else None
        if not np.all(np.isfinite(E)):
            res.update(stable=False, reason="non-finite energy")
        elif returncode != 0 or len(t) < 3 or t[-1] < stop_time - 1.5 * dt:
            res.update(stable=False, reason=f"crash (return code {returncode})")
        else:
            mask = (t >= t[-1] - args.fit_frac * (t[-1] - t[0])) & (E > 0.0)
            sigma = fit_log_energy(t[mask], E[mask])[0]
            growth = float(np.max(E[mask]) / E[0])
            res["sigma"] = float(sigma)
            res["stable"] = bool(sigma <= args.sigma_tol or growth <= 1.0 + args.growth_tol)
            res["reason"] = f"sigma = {sigma:.3e} 1/s, max E/E(0) = {growth:.4f}"

    result_file.write_text(json.dumps(res, indent=2))
    print(f"  s_x = {s_x:.3f}  dt = {dt:.6f}  ->  "
          f"{'stable  ' if res['stable'] else 'UNSTABLE'}  ({res['reason']}, "
          f"{res['wall_time']:.0f} s)", flush=True)
    return res


def find_dt_max(args, s_x, stop_time):
    """Bracket and bisect (geometrically) the stability boundary in dt for one slope."""
    def stable(dt):
        return run_case(args, s_x, round(dt, 6), stop_time)["stable"]

    lo, hi = args.dt_lo, args.dt_hi   # lo: largest stable, hi: smallest unstable
    factor = args.factor
    dt = min(max(args.dt_guess, lo), hi)
    if stable(dt):
        lo = dt
        while lo < args.dt_hi:
            dt = min(lo * factor, args.dt_hi)
            if stable(dt):
                lo = dt
                factor *= factor
            else:
                hi = dt
                break
        else:
            # stable all the way up: dt_hi is only a lower bound
            return {"s_x": s_x, "dt_max": lo, "dt_unstable": math.nan,
                    "note": "stable at dt_hi"}
    else:
        hi = dt
        while hi > args.dt_lo:
            dt = max(hi / factor, args.dt_lo)
            if stable(dt):
                lo = dt
                break
            hi = dt
            factor *= factor
        else:
            return {"s_x": s_x, "dt_max": math.nan, "dt_unstable": hi,
                    "note": "unstable at dt_lo"}

    while hi / lo - 1.0 > args.rtol:
        mid = math.sqrt(lo * hi)
        if stable(mid):
            lo = mid
        else:
            hi = mid
    return {"s_x": s_x, "dt_max": round(lo, 6), "dt_unstable": round(hi, 6), "note": ""}


def write_csv(filename, results, c0, dz):
    with open(filename, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["s_x", "dt_max", "dt_unstable", "courant", "note"])
        for r in sorted(results, key=lambda r: r["s_x"]):
            w.writerow([r["s_x"], r["dt_max"], r["dt_unstable"],
                        c0 * r["dt_max"] / dz, r["note"]])


def read_csv(filename):
    with open(filename) as f:
        return [{"s_x": float(r["s_x"]), "dt_max": float(r["dt_max"]),
                 "dt_unstable": float(r["dt_unstable"]), "note": r["note"]}
                for r in csv.DictReader(f)]


def make_plot(results, filename, show, c0, dx, dz):
    import matplotlib
    if not show:
        matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    plt.rcParams.update(PLOT_STYLE)

    fig, ax = plt.subplots(figsize=(8, 7))
    s = np.linspace(0.0, 1.25, 200)

    # Analytical result, shading the region between C = 1.0 and C = 0.7
    tmp = np.sqrt((1.0 / dx + s / dz)**2 + (1.0 / dz)**2)
    for C, ls in ((1.0, "-"), (0.7, "--")):
        ax.plot(s, C / (c0 * tmp), color="0.3", ls=ls, lw=1.5,
                label=r"Eq. (27): $C =$ " + f"{C:.2f}")
    ax.fill_between(s, 1.0 / (c0 * tmp), 0.7 / (c0 * tmp), color="red", alpha=0.2)

    res = sorted(results, key=lambda r: r["s_x"])
    sx = np.array([r["s_x"] for r in res])
    dtmax = np.array([r["dt_max"] for r in res])
    dtunst = np.array([r["dt_unstable"] for r in res])
    # vertical bar from the largest stable to the smallest unstable dt
    yerr_hi = np.where(np.isfinite(dtunst), dtunst - dtmax, 0.0)
    ax.errorbar(sx, dtmax, yerr=[np.zeros_like(yerr_hi), yerr_hi], fmt="o", color="C3",
                ms=7, mfc="none", capsize=3, label=r"$\Delta t_{\rm max}$")

    ax.set_ylabel(r"$\Delta t_{\rm max}$")
    ax.set_xlabel(r"$\sigma$")
    ax.set_ylim(0.01, 0.03)
    ax.set_xlim(0.0, 1.0)
    ax.set_xticks(np.arange(0.0, 1.25, 0.25))
    ax.grid(True, color="gray", linestyle=":", linewidth=0.5, alpha=0.7)
    ax.legend(frameon=False, loc="lower left")
    fig.tight_layout()
    fig.savefig(filename, dpi=300)
    print(f"Wrote {filename}")
    if show:
        plt.show()


def main():
    args = parse_args()
    dz = args.initial_dz
    if args.plot_only:
        make_plot(read_csv(args.csv), args.plot, args.show, args.c0, args.dx, dz)
        return

    args.exe = check_exe(args.exe)
    args.inputs = str(Path(args.inputs).resolve())
    stop_time = args.stop_time or stop_time_from_inputs(args.inputs)
    print(f"initial_dz = {dz:g} m, stop_time = {stop_time:g} s, s_x = {args.sx}, "
          f"rtol = {args.rtol}", flush=True)

    with ThreadPoolExecutor(max_workers=args.jobs) as pool:
        results = list(pool.map(lambda sx: find_dt_max(args, sx, stop_time), args.sx))

    print("\n   s_x     dt_max     (smallest unstable)   c0 dt/dz")
    for r in results:
        print(f"  {r['s_x']:.3f}   {r['dt_max']:.6f}    ({r['dt_unstable']:.6f})"
              f"          {args.c0 * r['dt_max'] / dz:.4f}  {r['note']}")
    write_csv(args.csv, results, args.c0, dz)
    print(f"Wrote {args.csv}")
    make_plot(results, args.plot, args.show, args.c0, args.dx, dz)


if __name__ == "__main__":
    sys.exit(main())
