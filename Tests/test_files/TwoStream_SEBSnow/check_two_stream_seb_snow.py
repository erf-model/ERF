#!/usr/bin/env python3
"""Check the force-restore snow layer of the two-stream surface energy balance.

The runs are the TwoStream_SEBSnow deck with the 2D plotfile written every step
(Tests/RunTwoStreamSEBSnow.cmake). The closed forms are those of Douville, Royer and Mahfouf
(1995, Climate Dynamics 12, 21-35; "DRM95"), Sec. 2.1. Every check is made per cell.

melt (a 50 kg/m^2 snowpack under a warm sky; it does not melt away), every step n >= 1:

1. the surface is at the melting point, T_s(n) = 273.16 K (DRM95 Eq. 12 and Sec. 2.1);
2. the snow budget closes (DRM95 Eq. 6): W_n(n) - W_n(0) = snowfall - sublimation - melt, with
   the running totals from the plotfile, and the snow has melted in every step;
3. the step's sublimation is the covered fraction of the evaporation (DRM95 Eq. 7):
     sublimation(n) - sublimation(n-1) = dt max(LE(n), 0) / L_v * W_n(n-1) / (W_n(n-1) + W_crn);
4. the absorbed shortwave is that of the albedo with snow (DRM95 Eq. 8),
     SW_net(n) = SW_net_bare(n) (1 - alpha_t) / (1 - alpha_g),
     alpha_t = alpha_g + (alpha_n - alpha_g) W_n(n-1) / (W_n(n-1) + W_crn),
   against the bare leg (the same deck without snow), whose downwelling flux is the same.

full_melt (a 1 kg/m^2 snowpack with the snow albedo set to the ground's, so the first step's
balance is the bare leg's), at step 1:

5. all the snow is gone, and melt + sublimation = 1 kg/m^2;
6. the surface is colder than the bare leg's by the heat of the melt (DRM95 Eq. 12) and by
   the latent heat of fusion of the sublimated snow (L_s = L_v + L_f; the balance's LE has
   taken L_v),
     T_s_bare(1) - T_s(1) = L_f (melt + sublimation) / C_s,
   with a sublimation above zero, and still above the melting point;
7. the soil has the snow's water: q_s(1) - q_s_bare(1) = (melt + sublimation) / (rho_w d_s).

ground heat flux (the bare, melt and full_melt legs), every cell:

8. the seb_ground_heat_flux output is the heat the last update conducted into the deep soil
   (positive into the ground), from the T_s and T_deep that update started from, which are
   those of the plotfile one step earlier,
     G(n) = C_s (2 pi / tau) (T_s(n-1) - T_deep(n-1)),   n >= 1,
   it is zero at step 0 (no update yet), and it is not one value over the bare leg's steps
   (T_s moves there).

two_level (the melt leg with a second level made half-way through): checks 1 and 2 on every
cell of the finest data at the last step, the snow and the melt total there equal the melt
leg's (the new level is filled from the coarse one), and the last plotfile has level 1.

veg (the melt leg under vegetation, erf.radiation.seb_vegetation_type): checks 1 to 4. The
snow-free albedo of the column is the one albedo the balance holds, so check 4 is DRM95
Eq. 8 with the snow over the canopy. The latent heat flux may point down there (the skin is
at the melting point); the sublimation of check 3 is then zero.

rough (the melt leg with erf.radiation.seb_snow_roughness), every step n:

8. the surface layer's roughness length is that of the snow at the start of the step
   (DRM95 Eqs. 9-10),
     z0(n) = (1 - p_nz0) z_0 + p_nz0 z_0n,
     p_nz0 = W_n(n-1) / (W_n(n-1) + W_crn + 0.408 g z_0)     (W_n(0) at n = 0),
   and the melt leg's is z_0 at every step;
9. the friction velocity is below the melt leg's from step 1 (a smoother surface).

rough_two_level: check 8 on the cells of the finest data along x at the last step, with
level 1.

rough_restart_off: the rough leg to half-way, then restarted without the snow roughness: z0
is the blend before the restart and z_0 in every plotfile after it (a checkpoint holds z0).
"""

import argparse
import glob
import math
import os
import subprocess
import sys

L_V = 2.5e6       # latent heat of vaporization [J/kg] (ERF_Constants.H)
L_F = 3.337e5     # latent heat of fusion [J/kg] (lat_ice, ERF_MicrophysicsConstants.H)
RHO_W = 1000.0    # density of water [kg/m^3]
T_00 = 273.16     # melting point of DRM95 Eq. (12) [K]
BETA = 0.408      # empirical factor of DRM95 Eq. (10) [kg s^2/m^4]
GRAV = 9.81       # acceleration of gravity [m/s^2] (CONST_GRAV, ERF_Constants.H)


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
    files = sorted(f for f in glob.glob(os.path.join(run_dir, 'plt2d*')) if os.path.isdir(f))
    if len(files) != steps + 1:
        raise CheckError(f"{run_dir}: expected {steps + 1} 2D plotfiles (steps 0..{steps}), "
                         f"found {len(files)}")
    return files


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

    def __init__(self, args, run_dir, steps):
        self.args = args
        self.files = plotfiles(run_dir, steps)
        self.tmp = os.path.join(run_dir, 'fextract.tmp')
        self.xs = [x for x, _ in cell_points(args.fextract, self.files[-1], 'seb_t_sfc', self.tmp)]

    def get(self, n, variable):
        return on_cells(cell_points(self.args.fextract, self.files[n], variable, self.tmp), self.xs)


def fraction(w, w_crn):
    return w / (w + w_crn) if w > 0.0 else 0.0


def check_budget(run, n, w0, label):
    swe, fall, sub, melt = (run.get(n, v) for v in
                            ('seb_snow_swe', 'seb_snowfall_total',
                             'seb_snow_sublimation_total', 'seb_snow_melt_total'))
    for c in range(len(swe)):
        close(swe[c] - w0[c], fall[c] - sub[c] - melt[c], 1e-12, 1e-11,
              f"{label}: snow budget at step {n}, cell {c} (DRM95 Eq. 6)")
    return swe, fall, sub, melt


def check_melt(args, run_dir=None, label='melt', upward=True):
    """Checks 1 to 4 on the leg in RUN_DIR. With UPWARD the latent heat flux must point up
    in every step, so that check 3 is not made on zeros."""
    run = Run(args, run_dir or args.melt_dir, args.steps)
    bare = Run(args, args.bare_dir, args.steps)
    w0 = run.get(0, 'seb_snow_swe')
    for c, w in enumerate(w0):
        close(w, args.swe0, 1e-14, 0.0, f"{label}: seb_snow_swe at step 0, cell {c}")
    w_prev, sub_prev, melt_prev = w0, [0.0] * len(w0), [0.0] * len(w0)
    for n in range(1, args.steps + 1):
        swe, _, sub, melt = check_budget(run, n, w0, label)
        ts, lh, sw = (run.get(n, v) for v in ('seb_t_sfc', 'seb_lh', 'seb_sw_net'))
        sw_bare = bare.get(n, 'seb_sw_net')
        for c in range(len(swe)):
            if not swe[c] > 0.0:
                raise CheckError(f"{label}: the snow melted away at step {n}, cell {c}; the "
                                 "checks below assume it stays")
            close(ts[c], T_00, 1e-13, 0.0, f"{label}: T_s at step {n}, cell {c} (DRM95 Eq. 12)")
            if not melt[c] > melt_prev[c]:
                raise CheckError(f"{label}: no melt in step {n}, cell {c} "
                                 f"({melt_prev[c]} -> {melt[c]})")
            p_ng = fraction(w_prev[c], args.w_crn)
            if upward and not (lh[c] > 0.0 and sub[c] > sub_prev[c]):
                raise CheckError(f"{label}: no sublimation in step {n}, cell {c} (LE = {lh[c]}); "
                                 "the check below needs an upward flux")
            close(sub[c] - sub_prev[c], args.dt * max(lh[c], 0.0) / L_V * p_ng, 1e-7, 1e-13,
                  f"{label}: sublimation of step {n}, cell {c} (DRM95 Eq. 7)")
            alpha_t = args.albedo_ground + (args.albedo_snow - args.albedo_ground) * p_ng
            if not sw_bare[c] > 1.0:
                raise CheckError(f"{label}: the bare leg absorbs no shortwave at step {n}")
            close(sw[c], sw_bare[c] * (1.0 - alpha_t) / (1.0 - args.albedo_ground), 1e-9, 0.0,
                  f"{label}: absorbed shortwave at step {n}, cell {c} (DRM95 Eq. 8)")
        w_prev, sub_prev, melt_prev = swe, sub, melt
    print(f"PASS {label}: {args.steps} steps at {T_00} K, snow {args.swe0} -> {min(w_prev):.6f} "
          f"kg/m^2, melt {max(melt_prev):.6e}, sublimation {max(sub_prev):.6e} kg/m^2; budget, "
          "sublimation and albedo per cell")


def check_full_melt(args):
    run = Run(args, args.full_melt_dir, args.steps)
    bare = Run(args, args.bare_dir, args.steps)
    w0 = run.get(0, 'seb_snow_swe')
    swe, _, sub, melt = check_budget(run, 1, w0, 'full_melt')
    ts, qs = run.get(1, 'seb_t_sfc'), run.get(1, 'seb_q_sfc')
    ts_bare, qs_bare = bare.get(1, 'seb_t_sfc'), bare.get(1, 'seb_q_sfc')
    for c in range(len(swe)):
        close(w0[c], args.full_melt_swe0, 1e-14, 0.0, f"full_melt: seb_snow_swe at step 0, cell {c}")
        if swe[c] != 0.0:
            raise CheckError(f"full_melt: {swe[c]} kg/m^2 of snow left after step 1, cell {c}")
        close(melt[c] + sub[c], args.full_melt_swe0, 1e-12, 0.0,
              f"full_melt: melt + sublimation, cell {c}")
        # The heat of sublimation must stand well clear of the tolerance below (1e-9 of
        # about 16.7 K), or the check could not tell it from none.
        if not L_F * sub[c] / args.c_s > 1.0e-6:
            raise CheckError(f"full_melt: sublimation {sub[c]} kg/m^2 in step 1, cell {c}, "
                             "cools the surface by less than 1e-6 K; the check of the heat "
                             "of sublimation needs more")
        close(ts_bare[c] - ts[c], L_F * (melt[c] + sub[c]) / args.c_s, 1e-9, 0.0,
              f"full_melt: cooling by the melt and the sublimation, cell {c} (DRM95 Eq. 12, "
              "L_f for each)")
        if not ts[c] > T_00:
            raise CheckError(f"full_melt: T_s {ts[c]} not above the melting point with no snow "
                             f"left, cell {c}")
        close(qs[c] - qs_bare[c], (melt[c] + sub[c]) / (RHO_W * args.d_s), 1e-9, 0.0,
              f"full_melt: snow water in the soil, cell {c}")
    print(f"PASS full_melt: {args.full_melt_swe0} kg/m^2 melted in one step, the surface "
          f"{max(ts_bare) - max(ts):.6f} K colder than bare ground (L_f (melt + sublimation) / "
          f"C_s, sublimation {max(sub):.6e} kg/m^2), the soil "
          "holds the water")


def check_ground_heat_flux(args):
    scale = args.c_s * 2.0 * math.pi / args.tau
    seen = {}
    for label, directory in (('bare', args.bare_dir), ('melt', args.melt_dir),
                             ('full_melt', args.full_melt_dir)):
        run = Run(args, directory, args.steps)
        values = []
        ts_prev = td_prev = None
        for n in range(0, args.steps + 1):
            g, ts, td = (run.get(n, v) for v in ('seb_ground_heat_flux', 'seb_t_sfc', 'seb_t_deep'))
            for c in range(len(g)):
                if n == 0:
                    if g[c] != 0.0:
                        raise CheckError(f"ground heat flux: {label} leg, {g[c]} W/m^2 at "
                                         f"step 0, cell {c}, before any update")
                    continue
                close(g[c], scale * (ts_prev[c] - td_prev[c]), 1e-9, 1e-9,
                      f"ground heat flux: {label} leg, step {n}, cell {c}")
            if n > 0:
                values.extend(g)
            ts_prev, td_prev = ts, td
        seen[label] = (min(values), max(values))
    lo, hi = seen['bare']
    if not hi - lo > 1.0e-3:
        raise CheckError(f"ground heat flux: the bare leg's values span {lo} to {hi} W/m^2; "
                         "the check needs a surface temperature that moves")
    print("PASS ground heat flux: C_s (2 pi / tau) (T_s - T_deep) of the step before, per "
          "cell and step; W/m^2 "
          + ", ".join(f"{k} {v[0]:.4f} to {v[1]:.4f}" for k, v in seen.items()))


def check_two_level(args):
    run = Run(args, args.two_level_dir, args.steps)
    last = args.steps
    if finest_level(run.files[last]) != 1:
        raise CheckError(f"two_level: {run.files[last]} has no level 1")
    w0 = run.get(0, 'seb_snow_swe')
    swe, _, _, melt = check_budget(run, last, w0, 'two_level')
    ts = run.get(last, 'seb_t_sfc')
    # The column is the melt leg's and the flow is uniform in x and y, so a level made
    # half-way must carry the melt leg's snow and totals (filled from the coarse level), not
    # the snow of the start.
    one = Run(args, args.melt_dir, args.steps)
    swe_one = one.get(last, 'seb_snow_swe')[0]
    melt_one = one.get(last, 'seb_snow_melt_total')[0]
    for c in range(len(swe)):
        if not (swe[c] > 0.0 and melt[c] > 0.0):
            raise CheckError(f"two_level: snow {swe[c]}, melt {melt[c]} at cell {c}")
        close(ts[c], T_00, 1e-13, 0.0, f"two_level: T_s at step {last}, cell {c}")
        close(swe[c], swe_one, 1e-6, 0.0,
              f"two_level: seb_snow_swe at step {last}, cell {c}, against the melt leg")
        close(melt[c], melt_one, 1e-6, 0.0,
              f"two_level: seb_snow_melt_total at step {last}, cell {c}, against the melt leg")
    print(f"PASS two_level: {len(swe)} cells on the finest data at {T_00} K, the budget "
          "closes per cell")


def check_veg(args):
    check_melt(args, args.veg_dir, 'veg', upward=False)


def snow_roughness(z0, w, args):
    """DRM95 Eqs. (9)-(10)."""
    p = w / (w + args.w_crn + BETA * GRAV * z0) if w > 0.0 else 0.0
    return (1.0 - p) * z0 + p * args.z0n


def check_rough(args):
    run = Run(args, args.rough_dir, args.steps)
    melt = Run(args, args.melt_dir, args.steps)
    w_prev = run.get(0, 'seb_snow_swe')
    rows = []
    for n in range(0, args.steps + 1):
        z0, ust = run.get(n, 'z0'), run.get(n, 'u_star')
        z0_old, ust_old = melt.get(n, 'z0'), melt.get(n, 'u_star')
        for c in range(len(z0)):
            expected = snow_roughness(args.z0, w_prev[c], args)
            if not args.z0n < expected < args.z0:
                raise CheckError(f"rough: the expected z0 {expected} at step {n} is not between "
                                 "the snow's and the snow-free one; the check would be vacuous")
            close(z0[c], expected, 1e-12, 0.0,
                  f"rough: z0 at step {n}, cell {c} (DRM95 Eqs. 9-10)")
            close(z0_old[c], args.z0, 1e-14, 0.0,
                  f"melt: z0 at step {n}, cell {c} (no snow roughness: erf.most.z0)")
            if n >= 1 and not 0.0 < ust[c] < ust_old[c]:
                raise CheckError(f"rough: u_star {ust[c]} not below the melt leg's {ust_old[c]} "
                                 f"at step {n}, cell {c}")
        rows.append((n, z0_old[0], z0[0], ust_old[0], ust[0]))
        w_prev = run.get(n, 'seb_snow_swe')
    print("rough: old (erf.radiation.seb_snow_roughness = false) against new (true), cell 0")
    print("  step   z0 old [m]   z0 new [m]   u* old [m/s]   u* new [m/s]")
    for n, a, b, c, d in rows:
        print(f"  {n:4d}   {a:10.6f}   {b:10.6f}   {c:12.6f}   {d:12.6f}")
    print(f"PASS rough: z0 follows the snow in {args.steps + 1} plotfiles; u_star is below "
          "the melt leg's from step 1")


def check_rough_two_level(args):
    run = Run(args, args.rough_two_level_dir, args.steps)
    last = args.steps
    if finest_level(run.files[last]) != 1:
        raise CheckError(f"rough_two_level: {run.files[last]} has no level 1")
    w_prev = run.get(last - 1, 'seb_snow_swe')
    z0 = run.get(last, 'z0')
    for c in range(len(z0)):
        close(z0[c], snow_roughness(args.z0, w_prev[c], args), 1e-6, 0.0,
              f"rough_two_level: z0 at step {last}, cell {c} (DRM95 Eqs. 9-10)")
        if not args.z0n < z0[c] < args.z0:
            raise CheckError(f"rough_two_level: z0 {z0[c]} at cell {c} is not between the "
                             f"snow's {args.z0n} and the snow-free {args.z0}")
    print(f"PASS rough_two_level: z0 follows the snow on {len(z0)} cells of the finest data")


def check_rough_restart_off(args):
    run = Run(args, args.rough_restart_off_dir, args.steps)
    half = args.steps // 2
    w_prev = run.get(half - 2, 'seb_snow_swe')
    z0 = run.get(half - 1, 'z0')
    for c in range(len(z0)):
        close(z0[c], snow_roughness(args.z0, w_prev[c], args), 1e-12, 0.0,
              f"rough_restart_off: z0 at step {half - 1}, cell {c}, before the restart")
        if not z0[c] < args.z0:
            raise CheckError(f"rough_restart_off: z0 {z0[c]} before the restart is not below "
                             f"the snow-free {args.z0}; the check after it would show nothing")
    for n in range(half, args.steps + 1):
        z0 = run.get(n, 'z0')
        for c in range(len(z0)):
            close(z0[c], args.z0, 1e-14, 0.0,
                  f"rough_restart_off: z0 at step {n}, cell {c}, after the restart without "
                  "the snow roughness")
    print(f"PASS rough_restart_off: z0 is the snow-free {args.z0} m in the "
          f"{args.steps - half + 1} plotfiles after a restart without the snow roughness")


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('--fextract', required=True)
    parser.add_argument('--melt-dir', required=True)
    parser.add_argument('--bare-dir', required=True)
    parser.add_argument('--full-melt-dir', required=True)
    parser.add_argument('--two-level-dir', required=True)
    parser.add_argument('--veg-dir', required=True)
    parser.add_argument('--rough-dir', required=True)
    parser.add_argument('--rough-two-level-dir', required=True)
    parser.add_argument('--rough-restart-off-dir', required=True)
    parser.add_argument('--z0', type=float, required=True, help='erf.most.z0')
    parser.add_argument('--z0n', type=float, required=True, help='seb_snow_roughness_length_m')
    parser.add_argument('--steps', type=int, required=True)
    parser.add_argument('--dt', type=float, required=True)
    parser.add_argument('--swe0', type=float, required=True, help='initial SWE of melt [kg/m^2]')
    parser.add_argument('--full-melt-swe0', type=float, required=True)
    parser.add_argument('--w-crn', type=float, required=True, help='seb_snow_critical_swe_kg_m2')
    parser.add_argument('--albedo-snow', type=float, required=True, help='seb_snow_albedo')
    parser.add_argument('--albedo-ground', type=float, required=True, help='surface_albedo_sw')
    parser.add_argument('--c-s', type=float, required=True, help='seb_surface_heat_capacity')
    parser.add_argument('--d-s', type=float, required=True, help='seb_moisture_layer_depth_m')
    parser.add_argument('--tau', type=float, required=True, help='seb_restore_timescale_s')
    args = parser.parse_args()
    checks = [check_melt, check_full_melt, check_ground_heat_flux, check_two_level, check_veg,
              check_rough, check_rough_two_level, check_rough_restart_off]
    failed = False
    for check in checks:
        try:
            check(args)
        except CheckError as err:
            print(f"FAIL {err}")
            failed = True
    return 1 if failed else 0


if __name__ == '__main__':
    sys.exit(main())
