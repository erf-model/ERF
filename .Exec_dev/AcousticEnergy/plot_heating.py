#!/usr/bin/env python3
"""
Compare ERF runs of inputs_heating against the exact linear solution (exact_heating.py).

Writes two figures:
  <prefix>_energy.png   Ea' = Ea_tot - V p_mean^2 / (2 rho_0 c_0^2) vs time, and its error
  <prefix>_fields.png   p' - p_mean at the last common plotfile time, exact and errors

Usage:
  python plot_heating.py --inputs inputs_heating --set heat_period=0 heat_ramp_time=10 \
      --run "per substep=run_substep" --run "after step=run_after" \
      [--ref "dt=0.01, no substepping=run_ref"] [--prefix heating] [--title "..."]
Each run directory holds acoustic_energy.log and plotfiles (with pert_pres). A run may set its
line style as --run "LABEL=DIR|COLOR|LINESTYLE"; --no-fields skips the field figure.
"""

import argparse
import glob
import os

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from exact_heating import ExactHeating

COLORS = {"exact": "#222222", "ref": "#2ca02c"}
CYCLE  = ["#1f77b4", "#d62728", "#9467bd", "#ff7f0e", "#8c564b", "#17becf"]


def parse_run(spec, n):
    """LABEL=DIR[|COLOR|LINESTYLE] -> (label, dir, color, linestyle)."""
    lbl, rest = spec.rsplit("=", 1) if "|" not in spec else spec.split("|")[0].rsplit("=", 1)
    extra = spec.split("|")[1:]
    color = extra[0] if len(extra) > 0 else CYCLE[n % len(CYCLE)]
    ls    = extra[1] if len(extra) > 1 else "-"
    return lbl, rest, color, ls


def demeaned_energy(sol, log):
    d = np.loadtxt(log, comments="#", ndmin=2)
    V = sol.Lx * sol.Ly * sol.H
    return d[:, 0], d[:, 3] - V * d[:, 5]**2 / (2 * sol.rho0 * sol.c2)


def last_plotfile(rundir):
    plts = sorted(p for p in glob.glob(os.path.join(rundir, "plt*")) if os.path.isdir(p))
    return plts[-1]


def read_pert_pres(plt, sol):
    import yt
    yt.set_log_level(50)
    ds = yt.load(plt)
    cg = ds.covering_grid(0, ds.domain_left_edge, ds.domain_dimensions)
    pp = np.asarray(cg["boxlib", "pert_pres"]).mean(axis=1)   # uniform in y
    return float(ds.current_time), pp


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--inputs", default="inputs_heating")
    ap.add_argument("--set", nargs="*", default=[], metavar="KEY=VAL")
    ap.add_argument("--run", action="append", default=[], metavar="LABEL=DIR")
    ap.add_argument("--ref", default=None, metavar="LABEL=DIR")
    ap.add_argument("--prefix", default="heating")
    ap.add_argument("--title", default="", help="appended to the figure titles")
    ap.add_argument("--no-fields", action="store_true", help="only write the energy figure")
    args = ap.parse_args()

    over = {k: float(v) for k, v in (s.split("=") for s in args.set)}
    sol = ExactHeating.from_inputs(args.inputs, **over)
    runs = [parse_run(r, n) for n, r in enumerate(args.run)]
    ref = args.ref.rsplit("=", 1) if args.ref else None

    # ---------------- energy ----------------
    data = {lbl: demeaned_energy(sol, os.path.join(d, "acoustic_energy.log")) for lbl, d, _, _ in runs}
    if ref:
        data[ref[0]] = demeaned_energy(sol, os.path.join(ref[1], "acoustic_energy.log"))
    tmax = max(t[-1] for t, _ in data.values())
    te = np.linspace(0., tmax, 601)
    _, Ep, Ek, _ = sol.energy(te)
    Ee = Ep + Ek

    fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(8, 7), sharex=True,
                                   gridspec_kw={"height_ratios": [3, 2]})
    ax1.plot(te, Ee / 1e6, color=COLORS["exact"], lw=2.2, label="exact (linear)")
    for lbl, _, color, ls in runs:
        t, E = data[lbl]
        ax1.plot(t, E / 1e6, color=color, ls=ls, lw=1.3, label=lbl)
        ax2.plot(t, (E - np.interp(t, te, Ee)) / 1e6, color=color, ls=ls, lw=1.3, label=lbl)
    if ref:
        t, E = data[ref[0]]
        ax1.plot(t, E / 1e6, color=COLORS["ref"], lw=1.0, ls="--", label=ref[0])
        ax2.plot(t, (E - np.interp(t, te, Ee)) / 1e6, color=COLORS["ref"], lw=1.0, ls="--", label=ref[0])
    if sol.ramp_time > 0:
        for ax in (ax1, ax2):
            ax.axvspan(sol.t_on, sol.t_on + sol.ramp_time, color="0.92", zorder=0)
    ax1.set_ylabel("Ea' [MJ]")
    ax1.set_title("Acoustic energy, domain-mean pressure removed" + (f"\n{args.title}" if args.title else ""))
    ax1.legend(frameon=False, fontsize=9)
    ax2.axhline(0, color="0.6", lw=0.8)
    ax2.set_ylabel("Ea' - exact [MJ]")
    ax2.set_xlabel("time [s]")
    for ax in (ax1, ax2):
        ax.spines[["top", "right"]].set_visible(False)
    fig.tight_layout()
    fig.savefig(f"{args.prefix}_energy.png", dpi=150)
    print(f"wrote {args.prefix}_energy.png")

    if args.no_fields:
        return

    # ---------------- fields ----------------
    fields = []
    for lbl, d in [(r[0], r[1]) for r in runs] + ([ref] if ref else []):
        t, pp = read_pert_pres(last_plotfile(d), sol)
        fields.append((lbl, t, pp - pp.mean()))
    t_f = fields[0][1]
    pe = sol.pressure(t_f)
    pe = pe - pe.mean()

    ext = [sol.lo[0] / 1e3, sol.hi[0] / 1e3, sol.lo[2] / 1e3, sol.hi[2] / 1e3]
    n = 1 + len(fields)
    fig, axs = plt.subplots(1, n, figsize=(3.6 * n, 3.6), sharey=True, constrained_layout=True)
    vmax = np.abs(pe).max()
    im = axs[0].imshow(pe.T, origin="lower", extent=ext, cmap="RdBu_r", vmin=-vmax, vmax=vmax, aspect="auto")
    axs[0].set_title(f"exact p' [Pa], t = {t_f:.1f} s", fontsize=10)
    fig.colorbar(im, ax=axs[0], shrink=0.85)
    errs = [f - pe for _, _, f in fields]
    emax = max(np.abs(e).max() for e in errs)
    for ax, (lbl, t, _), e in zip(axs[1:], fields, errs):
        im = ax.imshow(e.T, origin="lower", extent=ext, cmap="PuOr_r", vmin=-emax, vmax=emax, aspect="auto")
        rms = np.sqrt(np.mean(e**2))
        ax.set_title(f"{lbl} - exact\nrms {rms:.2f} Pa (t = {t:.1f} s)", fontsize=10)
    fig.colorbar(im, ax=axs[1:], shrink=0.85, label="Pa")
    if args.title:
        fig.suptitle(args.title)
    for ax in axs:
        ax.set_xlabel("x [km]")
    axs[0].set_ylabel("z [km]")
    fig.savefig(f"{args.prefix}_fields.png", dpi=150)
    print(f"wrote {args.prefix}_fields.png")


if __name__ == "__main__":
    main()
