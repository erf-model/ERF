#!/usr/bin/env python3
"""Check the snow's own vapor flux of the two-stream force-restore surface
(erf.radiation.seb_snow_direct_sublimation).

The runs are the TwoStream_SEBSnowSublimation deck with the 2D plotfile written every step
(Tests/RunTwoStreamSEBSnowSublimation.cmake). The deck is a snowpack on a closed canopy over
a soil at its wilting point: the column without snow gives no vapor (no transpiration, no
bare soil), so with the input every vapor flux is the snow's, E = E_n. Every check is made
per cell; n is the step, LE the latent heat flux seb_lh, W_n the snow water equivalent.

direct (the deck), every step n >= 1:

1. the snow budget closes (Douville et al. 1995, Eq. 6):
     W_n(n) - W_n(0) = snowfall - sublimation - melt, with no melt (the skin is below 273.16 K);
2. the flux is upward and the snow takes it, but for the part of a canopy whose resistance
   is 1e6 s/m (CANOPY_PART below):
     0 <= dt LE(n) / L_v - (sublimation(n) - sublimation(n-1)) <= 2e-3 dt LE(n) / L_v;
3. the soil column loses the vapor flux less the snow's part, here the canopy's small part:
     rho_w d_2 (q_deep(n) - q_deep(n-1)) = -(dt LE(n) / L_v - (sublimation(n) - sublimation(n-1))).

old (the deck with the input false): the sublimation is the part p_ng of the column's
evaporation, which is zero here. Its total after the last step is below 1e-3 of the direct
leg's (the old against the new), and the direct leg's is above 1e-6 kg/m^2 per step.

limit (W_n(0) = W_crn = 1e-6 kg/m^2, so p_n = 0.5 and the potential rate over one step is
above the snow there is): the first step takes the snow there is, to 1e-3 below it
(LIMIT_SHORTFALL below), with dt LE(1) / L_v at most 2e-2 above the sublimation; later steps
take the rest and have no other vapor flux than the canopy's small part, and the total at the
last step is W_n(0) to 1e-9 with no snow left.

frost (the moist sounding, 8 g/kg, above saturation at the skin): the flux is downward at
the potential rate in every step, LE(n) < -1 W/m^2; the snow takes none of it (sublimation
total 0, W_n unchanged) and the soil column takes all of it (check 3 with no sublimation).

wet (vegetation fraction 0.6 and a soil at 0.25, so the snow-free part gives vapor too):
checks 1 and 3, and the snow takes less than the whole flux and more than nothing in every
step: 0 < sublimation(n) - sublimation(n-1) < dt LE(n) / L_v.

masking (the deck with the snow density and seb_snow_canopy_masking; the snow depth is
30 / 200 = 0.15 m and Z0MVT of grassland 0.12 m): the snow lies on the part of the column the
canopy leaves open, p_n = (1 - veg) p_ng with veg = 1 - p_nv and p_nv = h / (h + 5 z0) = 0.2
(Douville et al. 1995, Eqs. 20-21). The first step's sublimation over the direct leg's is
p_nv within 10 % (the stability of the surface layer and the bare soil the canopy leaves
open differ between the two), and check 1 holds.

two_level (the direct leg on two levels, the second made half-way): checks 1 and 2 on every
cell of the finest data at the last step, and the snow equals the direct leg's.

The restart leg is compared with fcompare by the CMake script.
"""

import argparse
import glob
import os
import subprocess
import sys

L_V = 2.5e6       # latent heat of vaporization [J/kg] (ERF_Constants.H)
RHO_W = 1000.0    # density of water [kg/m^3]
T_00 = 273.16     # melting point [K]
# A canopy that does not transpire has the resistance no_flux_resistance = 1e6 s/m
# (ERF_SurfaceMoisture.H), not an infinite one, so it gives the part
# (1 - p_n) r_a / (p_n (r_a + 1e6)) of the snow's flux: below 2e-3 for p_n = 0.75 and an
# aerodynamic resistance up to 6000 s/m. In the limit leg the snow's flux is held to the
# snow there is while the canopy's is not, so the part is larger: below 2e-2.
CANOPY_PART = 2.0e-3
LIMIT_CANOPY_PART = 2.0e-2
# The surface layer bounds the snow's flux with the air density of the start of the step; the
# latent heat flux the snow step takes its share of is formed with the density of the last
# stage. The first step of the limit leg can therefore take this relative part less than the
# snow there is; later steps take the rest.
LIMIT_SHORTFALL = 1.0e-3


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


def close(a, b, rtol, atol, what):
    if not abs(a - b) <= atol + rtol * max(abs(a), abs(b)):
        raise CheckError(f"{what}: {a!r} vs {b!r} (difference {a - b:.3e})")


def finest_level(plotfile):
    with open(os.path.join(plotfile, 'Header')) as handle:
        lines = handle.read().split('\n')
    nvars = int(lines[1])
    return int(lines[2 + nvars + 2])  # after the names: dimension, time, finest level


class Run:
    """The plotfiles of one leg, read on the cells of its last plotfile."""

    def __init__(self, args, name):
        self.name = name
        run_dir = os.path.join(args.work_dir, name)
        self.files = sorted(f for f in glob.glob(os.path.join(run_dir, 'plt2d*'))
                            if os.path.isdir(f))
        if len(self.files) != args.steps + 1:
            raise CheckError(f"{run_dir}: expected {args.steps + 1} 2D plotfiles, "
                             f"found {len(self.files)}")
        self.fextract = args.fextract
        self.tmp = os.path.join(run_dir, 'fextract.tmp')
        self.xs = [x for x, _ in cell_points(self.fextract, self.files[-1], 'seb_t_sfc', self.tmp)]

    def get(self, n, variable):
        points = cell_points(self.fextract, self.files[n], variable, self.tmp)
        return [min(points, key=lambda p: abs(p[0] - x))[1] for x in self.xs]

    def step(self, n):
        names = ('seb_snow_swe', 'seb_snowfall_total', 'seb_snow_sublimation_total',
                 'seb_snow_melt_total', 'seb_lh', 'seb_t_sfc', 'seb_q_deep')
        return {v: self.get(n, v) for v in names}


def check_budget(run, now, start, n, c):
    close(now['seb_snow_swe'][c] - start['seb_snow_swe'][c],
          now['seb_snowfall_total'][c] - now['seb_snow_sublimation_total'][c]
          - now['seb_snow_melt_total'][c], 1e-12, 1e-11,
          f"{run.name}: snow budget at step {n}, cell {c}")
    if now['seb_snow_melt_total'][c] != 0.0 or not now['seb_t_sfc'][c] < T_00:
        raise CheckError(f"{run.name}: melt {now['seb_snow_melt_total'][c]} at T_s = "
                         f"{now['seb_t_sfc'][c]} K in step {n}, cell {c}; the leg assumes none")


def check_column(args, run, now, before, n, c):
    """Check 3: the soil column loses the vapor flux less the snow's part."""
    e_dt = args.dt * now['seb_lh'][c] / L_V
    sub = now['seb_snow_sublimation_total'][c] - before['seb_snow_sublimation_total'][c]
    soil = RHO_W * args.d2 * (now['seb_q_deep'][c] - before['seb_q_deep'][c])
    # q_deep is near 0.05 to 0.25: its change over a step carries a round-off of
    # 1000 d_2 * 2.2e-16 * q, about 5e-14 kg/m^2.
    close(soil, -(e_dt - sub), 1e-6, 2e-13,
          f"{run.name}: soil column water of step {n}, cell {c} against the vapor flux "
          "less the snow's part")


def check_whole_flux(label, sub, e_dt, n, c, rtol=None):
    """Check 2: the snow takes the vapor flux E dt but for the canopy's part."""
    rtol = CANOPY_PART if rtol is None else rtol
    if not sub <= e_dt * (1.0 + 1e-9) or not e_dt - sub <= rtol * e_dt:
        raise CheckError(f"{label}: sublimation {sub!r} of step {n}, cell {c} against "
                         f"dt LE / L_v = {e_dt!r}: not within {rtol} below it")


def walk(args, name, per_step):
    run = Run(args, name)
    start = run.step(0)
    before = start
    for n in range(1, args.steps + 1):
        now = run.step(n)
        for c in range(len(run.xs)):
            per_step(run, now, before, start, n, c)
        before = now
    return run, start, before


def check_direct(args):
    def per_step(run, now, before, start, n, c):
        check_budget(run, now, start, n, c)
        sub = now['seb_snow_sublimation_total'][c] - before['seb_snow_sublimation_total'][c]
        if not (now['seb_lh'][c] > 0.0 and sub > 1e-6 * args.dt):
            raise CheckError(f"direct: LE = {now['seb_lh'][c]}, sublimation {sub} in step {n}, "
                             f"cell {c}; expected an upward flux above 1e-6 kg/m^2/s")
        check_whole_flux('direct', sub, args.dt * now['seb_lh'][c] / L_V, n, c)
        check_column(args, run, now, before, n, c)
    run, start, last = walk(args, 'direct', per_step)
    old = Run(args, 'old')
    old_sub = old.get(args.steps, 'seb_snow_sublimation_total')
    old_lh = old.get(args.steps, 'seb_lh')
    for c in range(len(run.xs)):
        new_sub = last['seb_snow_sublimation_total'][c]
        if not abs(old_sub[c]) <= 1e-3 * new_sub:
            raise CheckError(f"old: sublimation {old_sub[c]} kg/m^2 at cell {c} is not below "
                             f"1e-3 of the direct leg's {new_sub}")
    print(f"PASS direct: {args.steps} steps, sublimation {max(last['seb_snow_sublimation_total']):.6e} "
          f"kg/m^2, dt LE / L_v per step and cell to 2e-3 (LE {max(last['seb_lh']):.3f} W/m^2); "
          f"old: {max(old_sub):.3e} kg/m^2 (LE {max(old_lh):.3e} W/m^2)")


def check_limit(args):
    run = Run(args, 'limit')
    start, one = run.step(0), run.step(1)
    w0 = args.limit_swe0
    for c in range(len(run.xs)):
        close(start['seb_snow_swe'][c], w0, 1e-12, 0.0, f"limit: W_n(0), cell {c}")
        sub = one['seb_snow_sublimation_total'][c]
        if not w0 * (1.0 - LIMIT_SHORTFALL) <= sub <= w0 * (1.0 + 1e-12):
            raise CheckError(f"limit: sublimation {sub!r} of step 1, cell {c} against the "
                             f"snow there was, {w0}: not within {LIMIT_SHORTFALL} below it")
        check_whole_flux('limit', sub, args.dt * one['seb_lh'][c] / L_V, 1, c,
                         rtol=LIMIT_CANOPY_PART)
        close(one['seb_snow_swe'][c], w0 - sub, 1e-9, 1e-9 * w0, f"limit: W_n(1), cell {c}")
    for n in range(2, args.steps + 1):
        now = run.step(n)
        for c in range(len(run.xs)):
            if abs(now['seb_lh'][c]) > 2.0 * LIMIT_CANOPY_PART * L_V * w0 / args.dt or \
                    now['seb_snow_sublimation_total'][c] > w0 * (1.0 + 1e-12):
                raise CheckError(f"limit: LE = {now['seb_lh'][c]} W/m^2, sublimation total "
                                 f"{now['seb_snow_sublimation_total'][c]} at step {n}, cell {c}, "
                                 "after the snow has gone")
    last = run.step(args.steps)
    for c in range(len(run.xs)):
        close(last['seb_snow_sublimation_total'][c], w0, 1e-9, 0.0,
              f"limit: sublimation total at the last step, cell {c}, against the snow there was")
        if not 0.0 <= last['seb_snow_swe'][c] <= 1e-9 * w0:
            raise CheckError(f"limit: snow {last['seb_snow_swe'][c]} left at the last step, cell {c}")
    print(f"PASS limit: step 1 takes {max(one['seb_snow_sublimation_total']):.9e} of the {w0} "
          f"kg/m^2 there is (LE {max(one['seb_lh']):.6f} W/m^2), the rest by the last step")


def check_frost(args):
    def per_step(run, now, before, start, n, c):
        check_budget(run, now, start, n, c)
        if not now['seb_lh'][c] < -1.0:
            raise CheckError(f"frost: LE = {now['seb_lh'][c]} W/m^2 in step {n}, cell {c}; "
                             "expected a downward flux below -1 W/m^2")
        if now['seb_snow_sublimation_total'][c] != 0.0 or \
                now['seb_snow_swe'][c] != start['seb_snow_swe'][c]:
            raise CheckError(f"frost: sublimation {now['seb_snow_sublimation_total'][c]}, snow "
                             f"{now['seb_snow_swe'][c]} in step {n}, cell {c}; the snow takes "
                             "no downward flux")
        check_column(args, run, now, before, n, c)
    _, _, last = walk(args, 'frost', per_step)
    old_lh = Run(args, 'frost_old').get(args.steps, 'seb_lh')
    print(f"PASS frost: LE {min(last['seb_lh']):.3f} W/m^2 on the snow, all of it to the soil "
          f"column (without the input: {min(old_lh):.3e} W/m^2)")


def check_wet(args):
    def per_step(run, now, before, start, n, c):
        check_budget(run, now, start, n, c)
        sub = now['seb_snow_sublimation_total'][c] - before['seb_snow_sublimation_total'][c]
        e_dt = args.dt * now['seb_lh'][c] / L_V
        if not 0.0 < sub < e_dt * (1.0 - 1e-3):
            raise CheckError(f"wet: sublimation {sub} of step {n}, cell {c} is not between 0 "
                             f"and the whole flux {e_dt}")
        check_column(args, run, now, before, n, c)
    _, _, last = walk(args, 'wet', per_step)
    print(f"PASS wet: the snow takes part of the flux, sublimation "
          f"{max(last['seb_snow_sublimation_total']):.6e} kg/m^2; the soil column loses the rest")


def check_masking(args):
    def per_step(run, now, before, start, n, c):
        check_budget(run, now, start, n, c)
    run, _, _ = walk(args, 'masking', per_step)
    masked = run.get(1, 'seb_snow_sublimation_total')
    direct = Run(args, 'direct').get(1, 'seb_snow_sublimation_total')
    h = args.swe0 / args.rho0
    p_nv = h / (h + 5.0 * args.canopy_z0)
    for c in range(len(run.xs)):
        ratio = masked[c] / direct[c]
        if not 0.9 * p_nv <= ratio <= 1.1 * p_nv:
            raise CheckError(f"masking: the first step's sublimation is {ratio} of the direct "
                             f"leg's at cell {c}; expected p_nv = {p_nv} within 10 %")
    print(f"PASS masking: first-step sublimation {max(masked):.6e} kg/m^2, "
          f"{max(masked) / max(direct):.4f} of the direct leg's (p_nv = {p_nv:.4f})")


def check_two_level(args):
    run = Run(args, 'two_level')
    last = args.steps
    if finest_level(run.files[last]) != 1:
        raise CheckError(f"two_level: {run.files[last]} has no level 1")
    start, before, now = run.step(0), run.step(last - 1), run.step(last)
    swe_one = Run(args, 'direct').get(last, 'seb_snow_swe')[0]
    for c in range(len(run.xs)):
        check_budget(run, now, start, last, c)
        sub = now['seb_snow_sublimation_total'][c] - before['seb_snow_sublimation_total'][c]
        if not sub > 1e-6 * args.dt:
            raise CheckError(f"two_level: sublimation {sub} in the last step, cell {c}")
        check_whole_flux('two_level', sub, args.dt * now['seb_lh'][c] / L_V, last, c)
        close(now['seb_snow_swe'][c], swe_one, 1e-9, 0.0,
              f"two_level: seb_snow_swe at step {last}, cell {c}, against the direct leg")
    print(f"PASS two_level: {len(run.xs)} cells on the finest data, the snow takes the flux")


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('--fextract', required=True)
    parser.add_argument('--work-dir', required=True, help='directory holding one folder per leg')
    parser.add_argument('--steps', type=int, required=True)
    parser.add_argument('--dt', type=float, required=True)
    parser.add_argument('--swe0', type=float, required=True, help='seb_snow_initial_swe_kg_m2')
    parser.add_argument('--limit-swe0', type=float, required=True,
                        help='seb_snow_initial_swe_kg_m2 of the limit leg')
    parser.add_argument('--d2', type=float, required=True, help='seb_deep_layer_depth_m')
    parser.add_argument('--rho0', type=float, required=True,
                        help='seb_snow_initial_density_kg_m3 of the masking leg')
    parser.add_argument('--canopy-z0', type=float, required=True,
                        help='Z0MVT of the land-use category [m]')
    args = parser.parse_args()
    try:
        check_direct(args)
        check_limit(args)
        check_frost(args)
        check_wet(args)
        check_masking(args)
        check_two_level(args)
    except CheckError as err:
        print(f"FAIL {err}")
        return 1
    return 0


if __name__ == '__main__':
    sys.exit(main())
