#!/usr/bin/env python3
"""Check the water on the leaves of the two-stream force-restore surface.

The runs are the TwoStream_SEBCanopyWater deck (erf.radiation.seb_canopy_interception,
ERF_ForceRestoreCanopyWater.H) with the 2D plotfile written every step. The expected values
are the equations of Noilhan and Planton (1989, "NP89"), Sec. 5 and 6, evaluated from the
run's own inputs and plotfiles. README.md lists the legs.

Every leg with the reservoir, every step n >= 1 and cell:

1. the reservoir's budget (NP89 Eq. 23),
     W_r(n) - W_r(n-1) = d(intercepted) + d(dew) - d(evaporation) - d(drip),
   with d() the change of the running total over the step;
2. 0 <= W_r <= W_rmax = capacity veg LAI (Eq. 24);
3. the wet fraction handed to the surface layer for step n is that of the water at the
   start of the step, (W_r(n-1) / W_rmax)^(2/3) (Eq. 32);
4. the rain on the leaves is the vegetated fraction of the rain,
     d(intercepted) = veg d(seb_rain_total),
   and seb_rain_total is the change of the scheme's own accumulation (the rain above the
   leaves);
5. no total decreases, and a step has dew or evaporation, not both;
and at the last step
6. the water of the column and the leaves together closes,
     rho_w d_2 (q_deep(N) - q_deep(0)) + W_r(N) - W_r(0)
       = rain - sum(E dt) - drainage - runoff + deficit,  E = LE / L_v.

evap (0.1 kg/m^2 on the leaves, dry sounding): the leaves dry (W_r falls every step); the
soil water loses E less the leaves' part, with no rain and no drip,
     q_s(n) = q_s(n-1) - (LE(n) dt / L_v - d(evaporation)) / (rho_w d_s)
              - dt (q_s(n-1) - q_deep(n-1)) / tau_q;
and at every step LE is at least 1.5 times the off leg's (the wet part of the leaves
evaporates at the potential rate, Eqs. 29-30).

evap_c1 (the evap leg with C1 of the surface water from the soil): from step 2 the
surface water loses C1 times the bare soil's share of the whole vapor flux (Eq. 11).

wet (veg = 1, leaves full): at step 1 the wet fraction is 1 and all of LE is the leaves'
(h_v = 1, Eq. 29): d(evaporation) = LE(1) dt / L_v.

dew (veg = 1, a skin below the air's dew point): LE < 0 every step and all of it is dew on
the leaves (NP89: h_v = 1 for a downward flux), d(dew) = -LE(n) dt / L_v; the soil water
takes none of it, q_s(n) = q_s(n-1) - dt (q_s(n-1) - q_deep(n-1)) / tau_q, while in the
dew_off leg (no reservoir) it rises; and at every step the dew is at least 10 % larger than the
dew_off leg's, which passes the stomata.

rain (a sounding saturated below 400 m, and a capacity small enough for the rain of the
leg, a few grams per square meter): rain reaches the leaves, they fill to W_rmax and drip.

two_level: checks 1-6 on every cell of the finest data, and the last plotfile has level 1.
"""

import argparse
import glob
import os
import subprocess
import sys

L_V = 2.5e6       # latent heat of vaporization [J/kg] (ERF_Constants.H)
RHO_W = 1000.0    # density of water [kg/m^3] (rhor, ERF_MicrophysicsConstants.H)

TOTALS = ('seb_canopy_intercepted_total', 'seb_canopy_dew_total',
          'seb_canopy_evaporation_total', 'seb_canopy_drip_total')


class CheckError(Exception):
    """A condition that fails the check (reported as FAIL, not as a traceback)."""


def cell_points(fextract, plotfile, variable, out_path):
    """(x, value) of every cell on the x slice, from the finest data covering it."""
    cmd = [fextract, '-d', '0', '-v', variable, '-e', '-s', out_path, plotfile]
    proc = subprocess.run(cmd, capture_output=True, text=True)
    if proc.returncode != 0:
        raise CheckError(f"amrex_fextract failed on {plotfile} {variable} "
                         f"(exit {proc.returncode}): {proc.stdout}{proc.stderr}")
    values = []
    with open(out_path) as handle:
        for line in handle:
            fields = line.split()
            if fields and not fields[0].startswith('#'):
                values.append((float(fields[0]), float(fields[1])))
    if not values:
        raise CheckError(f"{plotfile}: no {variable} cells on the slice")
    return values


def on_cells(points, xs):
    """The value of POINTS at each x of XS: the cell center nearest x (the coarse cell that
    contains x where the plotfile is coarser than XS)."""
    return [min(points, key=lambda p: abs(p[0] - x))[1] for x in xs]


def plotfiles(run_dir, steps):
    files = sorted(glob.glob(os.path.join(run_dir, 'plt2d*')))
    files = [f for f in files if os.path.isdir(f)]
    if len(files) != steps + 1:
        raise CheckError(f"{run_dir}: expected {steps + 1} 2D plotfiles (steps 0..{steps}), "
                         f"found {len(files)}")
    return files


def finest_level(plotfile):
    with open(os.path.join(plotfile, 'Header')) as handle:
        lines = handle.read().split('\n')
    nvars = int(lines[1])
    return int(lines[2 + nvars + 2])  # after the names: dimension, time, finest level


def close(a, b, rtol, atol, what):
    if not abs(a - b) <= atol + rtol * max(abs(a), abs(b)):
        raise CheckError(f"{what}: {a!r} vs {b!r} (difference {a - b:.3e})")


class Run:
    """The 2D plotfiles of one leg, read on the cells of its last plotfile."""

    def __init__(self, fextract, run_dir, steps):
        self.dir = run_dir
        self.steps = steps
        self.fextract = fextract
        self.files = plotfiles(run_dir, steps)
        self.tmp = os.path.join(run_dir, 'fextract.tmp')
        self.xs = [x for x, _ in cell_points(fextract, self.files[-1], 'seb_lh', self.tmp)]
        self.cache = {}

    def get(self, n, variable):
        """VARIABLE of plotfile N on the cells of the last plotfile."""
        key = (n, variable)
        if key not in self.cache:
            self.cache[key] = on_cells(
                cell_points(self.fextract, self.files[n], variable, self.tmp), self.xs)
        return self.cache[key]

    @property
    def cells(self):
        return range(len(self.xs))


def check_reservoir(run, label, args, veg, w_max):
    """Checks 1-6 of the module comment. Returns the per-cell sum of E dt."""
    evap_sum = [0.0] * len(run.xs)
    for n in range(1, run.steps + 1):
        w, w_old = run.get(n, 'seb_canopy_water'), run.get(n - 1, 'seb_canopy_water')
        d = {t: [a - b for a, b in zip(run.get(n, t), run.get(n - 1, t))] for t in TOTALS}
        d_rain = [a - b for a, b in zip(run.get(n, 'seb_rain_total'),
                                        run.get(n - 1, 'seb_rain_total'))]
        d_acc = [a - b for a, b in zip(run.get(n, 'precip_total_accum'),
                                       run.get(n - 1, 'precip_total_accum'))]
        wet = run.get(n, 'seb_wet_leaf_fraction')
        lh = run.get(n, 'seb_lh')
        for c in run.cells:
            where = f"{label}: step {n}, cell {c}"
            inter, dew, evap, drip = (d[t][c] for t in TOTALS)
            close(w[c] - w_old[c], inter + dew - evap - drip, 0.0, 1e-13,
                  f"{where}: reservoir budget (Eq. 23)")
            if not -1e-15 <= w[c] <= w_max * (1.0 + 1e-13):
                raise CheckError(f"{where}: W_r = {w[c]!r} outside [0, {w_max}] (Eq. 24)")
            ratio = min(1.0, max(0.0, w_old[c] / w_max))
            close(wet[c], ratio ** (2.0 / 3.0), 1e-11, 1e-13, f"{where}: wet fraction (Eq. 32)")
            close(inter, veg * d_rain[c], 1e-9, 1e-14, f"{where}: rain on the leaves")
            close(d_rain[c], d_acc[c], 1e-9, 1e-14, f"{where}: seb_rain_total")
            for name, value in zip(TOTALS, (inter, dew, evap, drip)):
                if value < -1e-15:
                    raise CheckError(f"{where}: {name} decreased by {-value!r}")
            if dew > 1e-15 and evap > 1e-15:
                raise CheckError(f"{where}: dew {dew!r} and evaporation {evap!r} in one step")
            evap_sum[c] += args.dt * lh[c] / L_V
    last = run.steps
    for c in run.cells:
        soil = RHO_W * args.d2 * (run.get(last, 'seb_q_deep')[c] - run.get(0, 'seb_q_deep')[c])
        leaves = run.get(last, 'seb_canopy_water')[c] - run.get(0, 'seb_canopy_water')[c]
        rhs = (run.get(last, 'seb_rain_total')[c] - evap_sum[c]
               - run.get(last, 'seb_drainage_total')[c] - run.get(last, 'seb_runoff_total')[c]
               + run.get(last, 'seb_deficit_total')[c])
        close(soil + leaves, rhs, 1e-9, 1e-11, f"{label}: water of the column and the leaves, cell {c}")
    return evap_sum


def soil_water_step(run, n, c, args, from_soil):
    """q_s after step N from the plotfiles, for a step without rain or drip, in which the
    soil gave FROM_SOIL [kg/m^2] of vapor."""
    q_old = run.get(n - 1, 'seb_q_sfc')[c]
    return (q_old - from_soil / (RHO_W * args.d_s)
            - args.dt * (q_old - run.get(n - 1, 'seb_q_deep')[c]) / args.tau_q)


def check_evap(args):
    veg, w_max = args.veg, args.capacity * args.veg * args.lai
    run = Run(args.fextract, args.evap_dir, args.steps)
    off = Run(args.fextract, args.off_dir, args.steps)
    check_reservoir(run, 'evap', args, veg, w_max)
    for c in run.cells:
        close(run.get(0, 'seb_canopy_water')[c], args.evap_w0, 1e-14, 0.0,
              f"evap: W_r at step 0, cell {c}")
    for n in range(1, run.steps + 1):
        for c in run.cells:
            where = f"evap: step {n}, cell {c}"
            w, w_old = run.get(n, 'seb_canopy_water')[c], run.get(n - 1, 'seb_canopy_water')[c]
            if not w < w_old:
                raise CheckError(f"{where}: the leaves did not dry ({w_old!r} -> {w!r})")
            evap = (run.get(n, 'seb_canopy_evaporation_total')[c]
                    - run.get(n - 1, 'seb_canopy_evaporation_total')[c])
            e_dt = args.dt * run.get(n, 'seb_lh')[c] / L_V
            if not 0.0 < evap < e_dt:
                raise CheckError(f"{where}: the leaves gave {evap!r} of E dt = {e_dt!r}")
            close(run.get(n, 'seb_q_sfc')[c], soil_water_step(run, n, c, args, e_dt - evap),
                  1e-13, 0.0, f"{where}: the soil water loses E - E_r")
    for n in range(1, run.steps + 1):
        for c in run.cells:
            if not run.get(n, 'seb_lh')[c] > off.get(n, 'seb_lh')[c] * 1.5:
                raise CheckError(f"evap: LE at step {n} ({run.get(n, 'seb_lh')[c]!r}) is not 1.5 "
                                 f"times the off leg's ({off.get(n, 'seb_lh')[c]!r}), cell {c}")
    w_last = run.get(run.steps, 'seb_canopy_water')[0]
    print(f"PASS evap: {run.steps} steps, W_r {args.evap_w0} -> {w_last:.6f} kg/m^2, LE at step 2 "
          f"{run.get(2, 'seb_lh')[0]:.2f} W/m^2 against {off.get(2, 'seb_lh')[0]:.2f} with dry leaves")


def check_evap_c1(args):
    """With C1 from the soil (NP89 Eq. 11) the surface water loses C1 times the bare soil's
    share of the whole vapor flux E. The leaves' part is not taken out of E first: the
    share already leaves it out."""
    run = Run(args.fextract, args.evap_c1_dir, args.steps)
    worst = 0.0
    for n in range(2, run.steps + 1):
        for c in run.cells:
            q_old, q_new = run.get(n - 1, 'seb_q_sfc')[c], run.get(n, 'seb_q_sfc')[c]
            restore = args.dt * (q_old - run.get(n - 1, 'seb_q_deep')[c]) / args.tau_q
            lost = -(q_new - q_old + restore)
            e_dt = args.dt * run.get(n, 'seb_lh')[c] / L_V
            evap = (run.get(n, 'seb_canopy_evaporation_total')[c]
                    - run.get(n - 1, 'seb_canopy_evaporation_total')[c])
            if not evap > 0.3 * e_dt:
                raise CheckError(f"evap_c1: step {n}, cell {c}: the leaves give {evap!r} of "
                                 f"{e_dt!r} kg/m^2, too little for the check to tell")
            c1 = run.get(n - 1, 'seb_moisture_c1')[c]
            share = run.get(n, 'seb_ground_evaporation_share')[c]
            want = c1 * share * e_dt / (RHO_W * args.d_s)
            if not (want > 0.0 and abs(lost / want - 1.0) < 0.1):
                raise CheckError(f"evap_c1: step {n}, cell {c}: the surface water lost {lost!r}, "
                                 f"not C1 share E dt / (rho_w d_s) = {want!r} within 10 %")
            worst = max(worst, abs(lost / want - 1.0))
    print(f"PASS evap_c1: {run.steps} steps, the surface water loses C1 times the soil's share "
          f"of the whole flux (within {worst:.1e})")


def check_wet(args):
    w_max = args.capacity * 1.0 * args.lai
    run = Run(args.fextract, args.wet_dir, args.steps)
    check_reservoir(run, 'wet', args, 1.0, w_max)
    for c in run.cells:
        close(run.get(1, 'seb_wet_leaf_fraction')[c], 1.0, 0.0, 0.0,
              f"wet: wet fraction at step 1, cell {c}")
        evap = run.get(1, 'seb_canopy_evaporation_total')[c]
        e_dt = args.dt * run.get(1, 'seb_lh')[c] / L_V
        if not e_dt > 0.0:
            raise CheckError(f"wet: LE at step 1 is not upward, cell {c}")
        close(evap, e_dt, 1e-5, 0.0, f"wet: all of E at step 1 from the leaves (Eq. 29), cell {c}")
    print(f"PASS wet: full leaves give all of E at step 1 "
          f"({run.get(1, 'seb_canopy_evaporation_total')[0]:.6e} kg/m^2)")


def check_dew(args):
    w_max = args.dew_capacity * 1.0 * args.lai
    run = Run(args.fextract, args.dew_dir, args.steps)
    off = Run(args.fextract, args.dew_off_dir, args.steps)
    # Without the reservoir its six outputs are the missing value.
    for name in ('seb_canopy_water', 'seb_wet_leaf_fraction') + TOTALS:
        for n in (0, off.steps):
            for c in off.cells:
                if off.get(n, name)[c] != -999.0:
                    raise CheckError(f"dew_off: {name} = {off.get(n, name)[c]!r} at step {n}, "
                                     f"cell {c}, not -999")
    check_reservoir(run, 'dew', args, 1.0, w_max)
    for n in range(1, run.steps + 1):
        for c in run.cells:
            where = f"dew: step {n}, cell {c}"
            lh = run.get(n, 'seb_lh')[c]
            if not lh < 0.0:
                raise CheckError(f"{where}: LE = {lh!r} is not downward")
            dew = (run.get(n, 'seb_canopy_dew_total')[c] - run.get(n - 1, 'seb_canopy_dew_total')[c])
            close(dew, -args.dt * lh / L_V, 1e-5, 0.0, f"{where}: all of the dew on the leaves")
            # The leaves' share is regularized by a relative 1e-6 (ground_share_of_fluxes).
            close(run.get(n, 'seb_q_sfc')[c], soil_water_step(run, n, c, args, 0.0),
                  0.0, 2e-6 * dew / (RHO_W * args.d_s) + 1e-15,
                  f"{where}: the soil water takes none of the dew")
            if not off.get(n, 'seb_q_sfc')[c] > off.get(n - 1, 'seb_q_sfc')[c]:
                raise CheckError(f"{where}: without the reservoir the soil water did not rise")
    for n in range(1, run.steps + 1):
        for c in run.cells:
            a, b = run.get(n, 'seb_lh')[c], off.get(n, 'seb_lh')[c]
            if not (b < 0.0 and a < 1.1 * b):
                raise CheckError(f"dew: LE at step {n} ({a!r}) is not 10 % below the dew_off "
                                 f"leg's ({b!r}), cell {c}")
    print(f"PASS dew: {run.steps} steps, dew {run.get(run.steps, 'seb_canopy_dew_total')[0]:.6e} "
          f"kg/m^2 on the leaves, LE at step 2 {run.get(2, 'seb_lh')[0]:.2f} W/m^2 against "
          f"{off.get(2, 'seb_lh')[0]:.2f} through the stomata")


def check_rain(args, run_dir=None, label='rain'):
    veg, w_max = args.veg, args.rain_capacity * args.veg * args.lai
    run = Run(args.fextract, run_dir or args.rain_dir, args.rain_steps)
    check_reservoir(run, label, args, veg, w_max)
    last = run.steps
    # The step of the restart leg's checkpoint and of the new level: the leaves hold water
    # below their capacity and the totals are not zero, so both legs carry a state.
    half = last // 2
    for c in run.cells:
        w_half = run.get(half, 'seb_canopy_water')[c]
        if not 0.05 * w_max < w_half < 0.95 * w_max:
            raise CheckError(f"{label}: W_r = {w_half!r} at step {half} is not inside "
                             f"(0, {w_max}), cell {c}")
        if not run.get(half, 'seb_canopy_intercepted_total')[c] > 0.0:
            raise CheckError(f"{label}: no rain on the leaves by step {half}, cell {c}")
    for c in run.cells:
        if not run.get(last, 'seb_canopy_intercepted_total')[c] > 0.0:
            raise CheckError(f"{label}: no rain reached the leaves in {last} steps, cell {c}")
        close(run.get(last, 'seb_canopy_water')[c], w_max, 1e-12, 0.0,
              f"{label}: the leaves are full at the end, cell {c}")
        if not run.get(last, 'seb_canopy_drip_total')[c] > 0.0:
            raise CheckError(f"{label}: full leaves did not drip, cell {c}")
    extra = ''
    if label.startswith('two_level'):
        if finest_level(run.files[-1]) != 1:
            raise CheckError(f"{label}: {run.files[-1]} has no level 1")
        extra = f', {len(run.xs)} cells on the finest data'
    print(f"PASS {label}: {last} steps, rain {run.get(last, 'seb_rain_total')[0]:.6e}, on the "
          f"leaves {run.get(last, 'seb_canopy_intercepted_total')[0]:.6e}, dew "
          f"{run.get(last, 'seb_canopy_dew_total')[0]:.6e}, drip "
          f"{run.get(last, 'seb_canopy_drip_total')[0]:.6e} kg/m^2; the budgets close per cell"
          + extra)


def check_restart_new(args):
    """A checkpoint without the reservoir, restarted with it: the leaves start from the input
    at the checkpoint's step and the totals from zero."""
    tmp = os.path.join(args.restart_new_dir, 'fextract.tmp')
    step = args.steps // 2 + 1   # the first step after the restart
    first = os.path.join(args.restart_new_dir, f'plt2d{step:05d}')
    if not os.path.isdir(first):
        raise CheckError(f"restart_new: no {first}")
    w = [v for _, v in cell_points(args.fextract, first, 'seb_canopy_water', tmp)]
    evap = [v for _, v in cell_points(args.fextract, first, 'seb_canopy_evaporation_total', tmp)]
    for c, (a, b) in enumerate(zip(w, evap)):
        if not 0.0 < b < 1.0e-3:
            raise CheckError(f"restart_new: evaporation total {b!r} at step {step}, cell {c}")
        close(a, args.evap_w0 - b, 1e-12, 0.0, f"restart_new: W_r one step after the restart, cell {c}")
    print(f"PASS restart_new: the leaves start from {args.evap_w0} kg/m^2 at the restart")


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('--fextract', required=True)
    parser.add_argument('--off-dir', required=True)
    parser.add_argument('--evap-dir', required=True)
    parser.add_argument('--wet-dir', required=True)
    parser.add_argument('--dew-dir', required=True)
    parser.add_argument('--dew-off-dir', required=True)
    parser.add_argument('--rain-dir', required=True)
    parser.add_argument('--rain-bb-dir', required=True)
    parser.add_argument('--rain-c1-dir', required=True)
    parser.add_argument('--evap-c1-dir', required=True)
    parser.add_argument('--two-level-dir', required=True)
    parser.add_argument('--steps', type=int, required=True)
    parser.add_argument('--rain-steps', type=int, required=True)
    parser.add_argument('--dt', type=float, required=True)
    parser.add_argument('--veg', type=float, required=True, help='seb_vegetation_fraction')
    parser.add_argument('--lai', type=float, required=True, help='seb_leaf_area_index')
    parser.add_argument('--capacity', type=float, required=True,
                        help='seb_canopy_water_capacity_kg_m2')
    parser.add_argument('--dew-capacity', type=float, required=True,
                        help='seb_canopy_water_capacity_kg_m2 of the dew leg')
    parser.add_argument('--restart-new-dir', required=True)
    parser.add_argument('--rain-capacity', type=float, required=True,
                        help='seb_canopy_water_capacity_kg_m2 of the rain legs')
    parser.add_argument('--evap-w0', type=float, required=True,
                        help='seb_canopy_water_initial_kg_m2 of the evap leg')
    parser.add_argument('--d-s', type=float, required=True, help='seb_moisture_layer_depth_m')
    parser.add_argument('--d2', type=float, required=True, help='seb_deep_layer_depth_m')
    parser.add_argument('--tau-q', type=float, required=True,
                        help='seb_moisture_restore_timescale_s')
    args = parser.parse_args()
    failed = False
    checks = (check_evap, check_evap_c1, check_wet, check_dew, check_restart_new, check_rain,
              lambda a: check_rain(a, a.rain_bb_dir, 'rain_bb'),
              lambda a: check_rain(a, a.rain_c1_dir, 'rain_c1'),
              lambda a: check_rain(a, a.two_level_dir, 'two_level'))
    for check in checks:
        try:
            check(args)
        except CheckError as err:
            print(f"FAIL {err}")
            failed = True
    return 1 if failed else 0


if __name__ == '__main__':
    sys.exit(main())
