#!/usr/bin/env python3
"""
Find, for each terrain slope s_x, the minimum vertical off-centering beta_s that
keeps the volume-integrated acoustic energy of the inputs_ridge problem from
growing (or the run from crashing), with acoustic substepping on
(erf.timestepping_type = RK3_ImplicitSubstep, erf.fixed_dt = --dt).

Two regimes are supported (--regime), which set erf.initial_dz on the command
line and pick the theory curve used for the first guess and the plot:
  * meso: erf.initial_dz = 1.0,  large z theory  beta_s = s_x^2
  * les:  erf.initial_dz = 10.0, small z theory  beta_s = s_x^2 / (s_x^2 + 2)

For every s_x the search starts at the theoretical limit of the regime, steps
down (if stable) or up (if unstable) to bracket the stability boundary, then
bisects the bracket to --tol. Stability is assumed to be monotonic in beta_s.

A run is UNSTABLE if any of the following holds:
  * ERF exits with a nonzero code or the log stops before stop_time (crash),
  * the acoustic energy becomes non-finite,
  * the energy exceeds --kill-factor * E(t=0) (the run is killed early), or
  * the exponential growth rate sigma of E fitted over the last --fit-frac of
    the run (fit_acoustic_energy.fit_log_energy) exceeds --sigma-tol.

Each run lives in runs_<regime>/sx_<s_x>/beta_<beta_s>/ and its verdict is
cached in result.json there, so rerunning the script resumes instead of
recomputing. Results go to beta_s_min_<regime>.csv and the plot (s_x vs
beta_2 = (1 + beta_s)/2, with the theory curve) to beta_s_min_<regime>.png.

Usage:
    python find_beta_s_min.py --regime {meso,les} [--sx 0.1 0.2 ... 0.8]
                              [--tol 0.01] [--jobs 4] [--np 1] [--stop-time T]
                              [--plot-only]
"""
import argparse
import csv
import json
import math
import os
import shlex
import shutil
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np

from fit_acoustic_energy import fit_log_energy, read_log

HERE = Path(__file__).resolve().parent
LOGNAME = "acoustic_energy.log"


def default_exe():
    """The ERF executable built in ERF/Exec (any build flavor), if there is one"""
    exes = sorted((HERE.parents[1] / "Exec").glob("ERF3d.*.ex"))
    return str(exes[0]) if exes else None


def check_exe(exe):
    if exe is None or not Path(exe).is_file():
        raise SystemExit(f"ERF executable not found ({exe}); build it in ERF/Exec or pass --exe")
    return str(Path(exe).resolve())

# erf.initial_dz used for each regime
INITIAL_DZ = {"meso": 1.0, "les": 10.0}

# shared matplotlib style for the stability plots (also used by find_dt_max.py and
# plot_beta_s_min.py). Text is rendered with LaTeX when a latex binary is on the PATH,
# and with matplotlib's mathtext in Computer Modern otherwise (cmr10 has no bold face).
_USETEX = shutil.which("latex") is not None
PLOT_STYLE = {
    "text.usetex": _USETEX,
    "mathtext.fontset": "cm",
    "font.family": "serif",
    "font.serif": ["Computer Modern Roman", "cmr10", "DejaVu Serif"],
    "axes.formatter.use_mathtext": True,
    "font.size": 26,
    "font.weight": "bold" if _USETEX else "normal",
    "lines.linewidth": 2,
    "lines.markeredgewidth": 2.0,
    "lines.markersize": 10,
    "axes.titlesize": 30,
    "axes.labelsize": 30,
    "axes.linewidth": 2.5,
    "xtick.major.width": 1.5,
    "xtick.minor.width": 1.0,
    "ytick.major.width": 1.5,
    "ytick.minor.width": 1.0,
    "legend.fontsize": 18,
    "legend.title_fontsize": 18,
}


def beta_theory(regime, s_x):
    """Theoretical minimum beta_s: large z (meso) or small z (les) limit."""
    return s_x**2 if regime == "meso" else s_x**2 / (s_x**2 + 2.0)


def parse_args():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--regime", choices=sorted(INITIAL_DZ), required=True,
                        help="meso (erf.initial_dz = 1) or les (erf.initial_dz = 10)")
    parser.add_argument("--sx", type=float, nargs="+",
                        default=[round(0.1 * i, 1) for i in range(1, 9)],
                        help="terrain slopes to test (default: 0.1 ... 0.8)")
    parser.add_argument("--exe", default=default_exe(), help="default: ERF/Exec/ERF3d.*.ex")
    parser.add_argument("--inputs", default=str(HERE / "inputs_ridge"))
    parser.add_argument("--rundir", default=None, help="default: runs_<regime>")
    parser.add_argument("--initial-dz", type=float, default=None,
                        help="erf.initial_dz passed to every run "
                             "(default: 1.0 for meso, 10.0 for les)")
    parser.add_argument("--dt", type=float, default=0.63,
                        help="erf.fixed_dt passed to every run (with substepping)")
    parser.add_argument("--np", type=int, default=1, help="MPI ranks per run")
    parser.add_argument("--mpirun", default="mpirun",
                        help="MPI launcher ('' to run the executable directly)")
    parser.add_argument("--jobs", type=int, default=1,
                        help="number of s_x searches run concurrently")
    parser.add_argument("--stop-time", type=float, default=None,
                        help="override stop_time from the inputs file")
    parser.add_argument("--extra", default="",
                        help="extra ParmParse overrides passed to every run")
    parser.add_argument("--beta-lo", type=float, default=0.0, help="smallest beta_s tried")
    parser.add_argument("--beta-hi", type=float, default=1.0, help="largest beta_s tried")
    parser.add_argument("--step", type=float, default=0.05,
                        help="initial bracketing step in beta_s (doubles each step)")
    parser.add_argument("--tol", type=float, default=0.01,
                        help="stop bisecting when the bracket is narrower than this")
    parser.add_argument("--sigma-tol", type=float, default=0.0,
                        help="largest fitted growth rate [1/s] still counted as stable")
    parser.add_argument("--fit-frac", type=float, default=0.5,
                        help="fit sigma over this trailing fraction of the run")
    parser.add_argument("--kill-factor", type=float, default=10.0,
                        help="kill a run once E exceeds this multiple of E(t=0)")
    parser.add_argument("--csv", default=None, help="default: beta_s_min_<regime>.csv")
    parser.add_argument("--plot", default=None, help="default: beta_s_min_<regime>.png")
    parser.add_argument("--plot-only", action="store_true",
                        help="only replot the existing --csv")
    parser.add_argument("--show", action="store_true", help="show the plot interactively")
    args = parser.parse_args()
    args.rundir = args.rundir or str(HERE / f"runs_{args.regime}")
    args.initial_dz = args.initial_dz or INITIAL_DZ[args.regime]
    args.csv = args.csv or str(HERE / f"beta_s_min_{args.regime}.csv")
    args.plot = args.plot or str(HERE / f"beta_s_min_{args.regime}.png")
    return args


def stop_time_from_inputs(inputs):
    for line in Path(inputs).read_text().splitlines():
        key, _, val = line.split("#")[0].partition("=")
        if key.strip() == "stop_time":
            return float(val)
    raise SystemExit(f"stop_time not found in {inputs}; pass --stop-time")


def last_energy(logfile):
    """(time, E_tot) of the last complete line of the log, or None."""
    try:
        lines = logfile.read_text().splitlines()
    except FileNotFoundError:
        return None
    for line in reversed(lines[:-1] if lines and not lines[-1] else lines):
        if line.strip() and not line.lstrip().startswith("#"):
            try:
                vals = [float(v) for v in line.split()]
            except ValueError:
                return (math.nan, math.nan)
            if len(vals) == 4:
                return vals[0], vals[3]
    return None


def first_energy(logfile):
    for line in logfile.read_text().splitlines():
        if line.strip() and not line.lstrip().startswith("#"):
            vals = line.split()
            if len(vals) == 4:
                return float(vals[3])
    return None


def run_case(args, s_x, beta_s, stop_time):
    """Run ERF at (s_x, beta_s) and return a verdict dict (cached in result.json)."""
    rundir = Path(args.rundir) / f"sx_{s_x:.3f}" / f"beta_{beta_s:.5f}"
    result_file = rundir / "result.json"
    if result_file.exists():
        return json.loads(result_file.read_text())

    rundir.mkdir(parents=True, exist_ok=True)
    logfile = rundir / LOGNAME
    logfile.unlink(missing_ok=True)

    cmd = shlex.split(args.mpirun) + ["-n", str(args.np)] if args.mpirun else []
    cmd += [args.exe, args.inputs,
            f"prob.ridge_slope={s_x}", f"erf.beta_s={beta_s}",
            f"erf.initial_dz={args.initial_dz}",
            "erf.timestepping_type=RK3_ImplicitSubstep", f"erf.fixed_dt={args.dt}",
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

    res = {"s_x": s_x, "beta_s": beta_s, "returncode": returncode,
           "wall_time": time.time() - t0, "sigma": None, "t_end": None}
    if killed:
        res.update(stable=False, reason=f"E > {args.kill_factor:g} E(0), killed")
    elif not logfile.exists():
        res.update(stable=False, reason="no acoustic energy log")
    else:
        data = read_log(logfile)
        t, E = data[:, 0], data[:, 3]
        res["t_end"] = float(t[-1]) if len(t) else None
        dt = np.min(np.diff(t)) if len(t) > 1 else 0.0
        if not np.all(np.isfinite(E)):
            res.update(stable=False, reason="non-finite energy")
        elif returncode != 0 or len(t) < 3 or t[-1] < stop_time - 1.5 * dt:
            res.update(stable=False, reason=f"crash (return code {returncode})")
        else:
            mask = (t >= t[-1] - args.fit_frac * (t[-1] - t[0])) & (E > 0.0)
            sigma = fit_log_energy(t[mask], E[mask])[0]
            res["sigma"] = float(sigma)
            res["stable"] = bool(sigma <= args.sigma_tol)
            res["reason"] = f"sigma = {sigma:.3e} 1/s"

    result_file.write_text(json.dumps(res, indent=2))
    print(f"  s_x = {s_x:.3f}  beta_s = {beta_s:.5f}  ->  "
          f"{'stable  ' if res['stable'] else 'UNSTABLE'}  ({res['reason']}, "
          f"{res['wall_time']:.0f} s)", flush=True)
    return res


def find_beta_s_min(args, s_x, stop_time):
    """Bracket and bisect the stability boundary in beta_s for one slope."""
    def stable(b):
        return run_case(args, s_x, round(b, 5), stop_time)["stable"]

    lo, hi = args.beta_lo, args.beta_hi   # lo: largest unstable, hi: smallest stable
    guess = min(max(beta_theory(args.regime, s_x), lo), hi)
    step = args.step
    b = guess
    if stable(b):
        hi = b
        while hi > args.beta_lo:
            b = max(hi - step, args.beta_lo)
            if stable(b):
                hi = b
                step *= 2.0
            else:
                lo = b
                break
        else:
            # stable all the way down: beta_lo is only an upper bound
            return {"s_x": s_x, "beta_s_min": hi, "beta_s_unstable": math.nan,
                    "note": "stable at beta_lo"}
    else:
        lo = b
        while lo < args.beta_hi:
            b = min(lo + step, args.beta_hi)
            if stable(b):
                hi = b
                break
            lo = b
            step *= 2.0
        else:
            return {"s_x": s_x, "beta_s_min": math.nan, "beta_s_unstable": lo,
                    "note": "unstable at beta_hi"}

    while hi - lo > args.tol:
        mid = 0.5 * (lo + hi)
        if stable(mid):
            hi = mid
        else:
            lo = mid
    return {"s_x": s_x, "beta_s_min": round(hi, 5), "beta_s_unstable": round(lo, 5), "note": ""}


def write_csv(filename, results):
    with open(filename, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["s_x", "beta_s_min", "beta_s_unstable", "beta_2", "s_x^2", "note"])
        for r in sorted(results, key=lambda r: r["s_x"]):
            w.writerow([r["s_x"], r["beta_s_min"], r["beta_s_unstable"],
                        0.5 * (1.0 + r["beta_s_min"]), r["s_x"]**2, r["note"]])


def read_csv(filename):
    with open(filename) as f:
        return [{"s_x": float(r["s_x"]), "beta_s_min": float(r["beta_s_min"]),
                 "beta_s_unstable": float(r["beta_s_unstable"]), "note": r["note"]}
                for r in csv.DictReader(f)]


def make_plot(results, filename, show, regime, dz):
    import matplotlib
    if not show:
        matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    plt.rcParams.update(PLOT_STYLE)

    res = sorted(results, key=lambda r: r["s_x"])
    sx = np.array([r["s_x"] for r in res])
    bmin = np.array([r["beta_s_min"] for r in res])
    bunst = np.array([r["beta_s_unstable"] for r in res])
    beta2 = 0.5 * (1.0 + bmin)
    # horizontal bar from the largest unstable to the smallest stable beta_2
    xerr_lo = np.where(np.isfinite(bunst), beta2 - 0.5 * (1.0 + bunst), 0.0)

    fig, ax = plt.subplots(figsize=(8, 7))
    s = np.linspace(0.0, 1.25, 200)
    if regime == "meso":
        # Large z theory
        ax.plot(0.5 * (1.0 + beta_theory(regime, s)), s, color="0.3", ls="-", lw=1.5,
                label=r"Eq (40): $\beta = \sigma^2$")
        fmt, color = "o", "C3"
    else:
        # Small z theory
        ax.plot(0.5 * (1.0 + beta_theory(regime, s)), s, color="0.3", ls="--", lw=1.5,
                label=r"Eq. (39): $\beta = \frac{\sigma^{2}}{\sigma^{2} + 2}$")
        fmt, color = "s", "C0"
    ax.errorbar(beta2, sx, xerr=[xerr_lo, np.zeros_like(xerr_lo)], fmt=fmt, color=color,
                ms=7, mfc="none", capsize=3, label=rf"ERF: $\Delta z_{{0}} = {dz:g}$")

    ax.set_xlabel(r"$\beta_2 = \frac{1}{2}(1 + \beta)$")
    ax.set_ylabel(r"$\sigma$")
    ax.set_xlim(0.48, 1.0)
    ax.set_ylim(0.0, 1.0)
    ax.set_xticks([0.5, 0.6, 0.7, 0.8, 0.9, 1.0])
    ax.set_yticks([0.0, 0.25, 0.5, 0.75, 1.0])
    ax.grid(True, color="gray", linestyle=":", linewidth=0.5, alpha=0.7)
    ax.legend(frameon=False, loc="lower right")
    fig.tight_layout()
    fig.savefig(filename, dpi=300)
    print(f"Wrote {filename}")
    if show:
        plt.show()


def main():
    args = parse_args()
    if args.plot_only:
        make_plot(read_csv(args.csv), args.plot, args.show, args.regime, args.initial_dz)
        return

    args.exe = check_exe(args.exe)
    args.inputs = str(Path(args.inputs).resolve())
    stop_time = args.stop_time or stop_time_from_inputs(args.inputs)
    print(f"regime = {args.regime}, initial_dz = {args.initial_dz:g} m, "
          f"stop_time = {stop_time:g} s, s_x = {args.sx}, tol = {args.tol}", flush=True)

    with ThreadPoolExecutor(max_workers=args.jobs) as pool:
        results = list(pool.map(lambda sx: find_beta_s_min(args, sx, stop_time), args.sx))

    print("\n   s_x   beta_s_min   (largest unstable)   theory")
    for r in results:
        print(f"  {r['s_x']:.3f}   {r['beta_s_min']:.5f}      ({r['beta_s_unstable']:.5f})"
              f"          {beta_theory(args.regime, r['s_x']):.4f}  {r['note']}")
    write_csv(args.csv, results)
    print(f"Wrote {args.csv}")
    make_plot(results, args.plot, args.show, args.regime, args.initial_dz)


if __name__ == "__main__":
    sys.exit(main())
