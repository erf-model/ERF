import argparse
import csv
import json
import math
import os
import shlex
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import matplotlib
import matplotlib.pyplot as plt

import numpy as np

HERE = Path(__file__).resolve().parent

plt.rcParams.update({
    "text.usetex": True,
    "figure.figsize": (6,4.8),
    "font.family": "serif",
    "font.serif": ["Computer Modern Roman"],
    "font.size": 26,
    "font.weight": "bold",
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
    "legend.title_fontsize": 18
})

plt.close('all')

def parse_args():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--csv_meso", default=str(HERE / "beta_s_min_meso.csv"))
    parser.add_argument("--csv_les", default=str(HERE / "beta_s_min_les.csv"))
    parser.add_argument("--plot", default=str(HERE / "beta_s_comp.png"))
    parser.add_argument("--show", action="store_true", help="show the plot interactively")
    return parser.parse_args()

def read_csv(filename):
    with open(filename) as f:
        return [{"s_x": float(r["s_x"]), "beta_s_min": float(r["beta_s_min"]),
                 "beta_s_unstable": float(r["beta_s_unstable"]), "note": r["note"]}
                for r in csv.DictReader(f)]

def make_plot(results_meso, results_les, filename, show):

    fig, ax = plt.subplots(figsize=(6, 5))
    s = np.linspace(0.0, 1.0, 200)

    # Small z theory
    ax.plot(0.5 * (1.0 + s**2/(s**2 + 2.0)), s, color="0.3", ls='--', lw=1.5,
            label=r"Eq. (39): $\beta = \frac{\sigma^{2}}{\sigma^{2} + 2}$")

    # Large z theory
    ax.plot(0.5 * (1.0 + s**2), s, color="0.3", ls='-', lw=1.5,
            label=r"Eq (40): $\beta = \sigma^2$")

    # Get the meso scale results and plot
    res = sorted(results_meso, key=lambda r: r["s_x"])
    sx = np.array([r["s_x"] for r in res])
    bmin = np.array([r["beta_s_min"] for r in res])
    bunst = np.array([r["beta_s_unstable"] for r in res])
    beta2 = 0.5 * (1.0 + bmin)
    xerr_lo = np.where(np.isfinite(bunst), beta2 - 0.5 * (1.0 + bunst), 0.0)
    ax.errorbar(beta2, sx, xerr=[xerr_lo, np.zeros_like(xerr_lo)], fmt="o", color="C3",
                ms=7, capsize=3, label=r"ERF: $\Delta z_{min} = 1$")

    # Get the meso scale results and plot
    res = sorted(results_les, key=lambda r: r["s_x"])
    sx = np.array([r["s_x"] for r in res])
    bmin = np.array([r["beta_s_min"] for r in res])
    bunst = np.array([r["beta_s_unstable"] for r in res])
    beta2 = 0.5 * (1.0 + bmin)
    xerr_lo = np.where(np.isfinite(bunst), beta2 - 0.5 * (1.0 + bunst), 0.0)
    ax.errorbar(beta2, sx, xerr=[xerr_lo, np.zeros_like(xerr_lo)], fmt="s", color="C0",
                ms=7, capsize=3, label=r"ERF: $\Delta z_{min} = 10$")

    ax.set_xlabel(r"$\beta_2 = \frac{1}{2}(1 + \beta_s)$")
    ax.set_ylabel(r"$\sigma$")
    ax.set_xlim(0.48, 1.0)
    ax.set_ylim(0.0, s[-1])
    ax.grid(alpha=0.3)
    ax.legend(frameon=False, loc="upper left")
    fig.tight_layout()
    fig.savefig(filename, dpi=300)
    print(f"Wrote {filename}")
    if show:
        plt.show()

def main():
    args = parse_args()
    results_meso = read_csv(args.csv_meso)
    results_les  = read_csv(args.csv_les)

    make_plot(results_meso, results_les, args.plot, args.show)


if __name__ == "__main__":
    sys.exit(main())
