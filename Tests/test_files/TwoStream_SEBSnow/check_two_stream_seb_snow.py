#!/usr/bin/env python3
"""Check the force-restore snow layer of the two-stream surface energy balance.

The runs are the TwoStream_SEBSnow deck with the 2D plotfile written every step
(Tests/RunTwoStreamSEBSnow.cmake). The closed forms are those of Douville, Royer and Mahfouf
(1995, Climate Dynamics 12, 21-35; "DRM95"), Sec. 2.1, and Sec. 2.2 for the ageing legs. Every
check is made per cell.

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

ageing (the melt leg with erf.radiation.seb_snow_ageing_enable, DRM95 Sec. 2.2, the snow
starting at 200 kg/m^3), every step n >= 1, with W, rho and alpha_n the snow water
equivalent, the snow density and the snow albedo of the plotfile one step earlier:

10. checks 2 and 3 (the budget; the sublimation with the cover fraction p_ng of Eq. 7);
11. the density follows DRM95 Eq. 13, rho(n) = (rho - 300) exp(-0.24 dt / 86400) + 300;
12. the surface is above the melting point with snow on the ground, so the albedo follows
    the melting branch, DRM95 Eq. 19 (a decrease):
      alpha_n(n) = (alpha_n - 0.50) exp(-0.24 dt / 86400) + 0.50;
13. the melt is DRM95 Eq. 24 without vegetation. With p_nc = min(1, W / W_1) (Eq. 17),
    1 / C_n = sqrt(lambda_n c_n tau / pi) / 2 (Eqs. 14-15, c_n = 2106 rho) and the heat
    capacity of the surface C = C_s + (1 - veg) p_nc (1 / C_n - C_s) (Eq. 16), the step
    leaves T_s(n) - T_00 = (T_s* - T_00) (1 - m / C), m = min(p_nc / C_n, C), so
      melt(n) - melt(n-1) = (m / L_f) (T_s(n) - T_00) / (1 - m / C);
14. the absorbed shortwave is that of DRM95 Eq. 8 with alpha_n in place of the constant
    snow albedo, and the seb_albedo output is that albedo with the snow of the same step;
15. the ground heat flux output uses the heat capacity of the surface with its snow,
      G(n) = C (2 pi / tau) (T_s(n-1) - T_deep(n-1)),
    which differs from the value with C_s by more than the tolerance;
16. the balance itself uses that heat capacity: in the first step, which starts from the
    state of the melt leg and takes its fluxes, the heat given to the surface,
      C (T* - T_s(0)) + dt G,
    equals that of the melt leg with C_s, with T* the temperature before the snow took its
    heat (from T_s(1), the melt and the sublimation of each leg).
The old (melt leg) and the new surface temperature and melt are printed side by side.

ageing_veg (the veg leg with the ageing and a canopy over 0.6 of the column): checks 10 to 15 with the vegetation fraction of
the plotfile (seb_veg_fraction), which must be between 0 and 1.

ageing_two_level (the ageing leg with a second level made half-way through): the density,
the albedo, the snow and the surface temperature on every cell of the finest data at the
last step equal the ageing leg's, and the last plotfile has level 1.

canopy and canopy_cold (the ageing_veg leg with erf.radiation.seb_snow_canopy_masking, DRM95
Eqs. 20-23, and the deep reservoir; T_deep starts at 300 K in canopy and at 273.16 K in
canopy_cold), every step n >= 1, with W, rho, alpha_n and T_p = T_deep of the plotfile one
step earlier, veg_0 = seb_veg_fraction and z_0 the Z0MVT of the land-use category:

17. precondition, not an output check: the apparent vegetation fraction formed here,
    veg = veg_0 (1 - p_nv), p_nv = h / (h + 5 z_0) with h = W / rho (Eqs. 20-21), lies away
    from 0 and from veg_0, so that checks 18-20 can tell veg from 0 and from veg_0; and
    T_deep relaxes toward the new T_s by (1 - exp(-dt / tau)) (NP89 Eq. 6);
18. the seb_albedo output is DRM95 Eq. 22 with one snow-free albedo alpha_g:
      alpha_t = (1 - veg)(1 - p_ng) alpha_g + (1 - veg) p_ng alpha_n + veg alpha_g;
19. the ground heat flux output uses C of Eq. 16 with veg (check 15 with veg);
20. the melt follows Eqs. 23-24 with the heat of the melt at most C (T_s* - T_00). With
    a = p_nc / C_n and T_p the deep temperature at the start of the step, the step leaves T_s = T_s* - L_f melt / C and
    either
      uncapped:  L_f melt = a ((1 - veg) T_s* + veg T_p - T_00), so
                 L_f melt = a ((1 - veg) T_s + veg T_p - T_00) / (1 - a (1 - veg) / C),
      capped:    T_s = T_00 and a (T_n - T_00) >= C (T_s* - T_00),
    the branch taken from T_s. canopy (T_p near 300 K, a stress case) starts uncapped (the
    skin starts at 299 K) and must take the capped branch in at least one cell-step;
    canopy_cold must be uncapped at every step, with T_n away from T_s*. In the capped branch
    T_s* is inferred from the melt, so only the inequality is checked there; the unit test
    ForceRestoreSnowCanopy pins one capped melt.
The old (ageing_veg) and the new surface temperature and melt are printed side by side.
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
# DRM95 Sec. 2.2, and the specific heat of ice of Boone et al. (2000, Table 1).
TAU_1 = 86400.0   # time unit of the ageing rates [s]
TAU_F = 0.24      # exponential rate of DRM95 Eqs. (13) and (19)
RHO_MAX = 300.0   # density of old snow [kg/m^3], DRM95 Eq. (13)
ALPHA_MIN = 0.50  # albedo of old snow, DRM95 Eq. (19)
C_ICE = 2106.0    # specific heat of ice [J/kg/K]
LAMBDA_ICE = 2.22 # conductivity of ice [W/m/K], DRM95 Eq. (14)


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
                    # Before any update the restoring term is not known (it is not
                    # checkpointed): the field holds the missing value.
                    if g[c] != -999.0:
                        raise CheckError(f"ground heat flux: {label} leg, {g[c]} W/m^2 at "
                                         f"step 0, cell {c}, before any update (want -999)")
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


def snow_inertia(rho, tau):
    """1 / C_n of DRM95 Eq. (15) [J/m^2/K], with Eq. (14) and c_n = c_i rho_n / rho_i."""
    conductivity = LAMBDA_ICE * (rho / RHO_W) ** 1.88
    return 0.5 * math.sqrt(conductivity * C_ICE * rho * tau / math.pi)


def check_ageing(args, run_dir=None, label='ageing', vegetated=False):
    """Checks 10 to 15 on the leg in RUN_DIR, and 16 without vegetation."""
    run = Run(args, run_dir or args.ageing_dir, args.steps)
    old = Run(args, args.veg_dir if vegetated else args.melt_dir, args.steps)
    bare = Run(args, args.bare_dir, args.steps)
    decay = math.exp(-TAU_F * args.dt / TAU_1)
    scale = 2.0 * math.pi / args.tau
    w0 = run.get(0, 'seb_snow_swe')
    prev = {v: run.get(0, v) for v in ('seb_snow_swe', 'seb_snow_density', 'seb_snow_albedo',
                                       'seb_t_sfc', 'seb_t_deep', 'seb_snow_melt_total',
                                       'seb_snow_sublimation_total')}
    for c in range(len(w0)):
        close(w0[c], args.swe0, 1e-14, 0.0, f"{label}: seb_snow_swe at step 0, cell {c}")
        close(prev['seb_snow_density'][c], args.rho0, 1e-14, 0.0,
              f"{label}: seb_snow_density at step 0, cell {c}")
        close(prev['seb_snow_albedo'][c], args.albedo_snow, 1e-14, 0.0,
              f"{label}: seb_snow_albedo at step 0, cell {c}")
    rows = []
    g_span = 0.0
    for n in range(1, args.steps + 1):
        check_budget(run, n, w0, label)
        now = {v: run.get(n, v) for v in prev}
        lh, sw, g, alb = (run.get(n, v) for v in ('seb_lh', 'seb_sw_net', 'seb_ground_heat_flux',
                                                  'seb_albedo'))
        veg = run.get(n, 'seb_veg_fraction') if vegetated else [0.0] * len(w0)
        sw_bare = bare.get(n, 'seb_sw_net')
        ts_old = old.get(n, 'seb_t_sfc')
        for c in range(len(w0)):
            w, rho, alpha = (prev[v][c] for v in ('seb_snow_swe', 'seb_snow_density',
                                                  'seb_snow_albedo'))
            ts = now['seb_t_sfc'][c]
            if not now['seb_snow_swe'][c] > 0.0:
                raise CheckError(f"{label}: the snow melted away at step {n}, cell {c}")
            if vegetated and not 0.0 < veg[c] < 1.0:
                raise CheckError(f"{label}: vegetation fraction {veg[c]} at step {n}, cell {c}; "
                                 "the leg needs a partial canopy")
            # 10: the sublimation with p_ng.
            p_ng = fraction(w, args.w_crn)
            sub = now['seb_snow_sublimation_total'][c] - prev['seb_snow_sublimation_total'][c]
            close(sub, args.dt * max(lh[c], 0.0) / L_V * p_ng, 1e-7, 1e-13,
                  f"{label}: sublimation of step {n}, cell {c} (DRM95 Eq. 7)")
            # 11: density. The increment is checked, not the value, which it barely moves.
            close(now['seb_snow_density'][c] - rho, (RHO_MAX - rho) * (1.0 - decay), 1e-6, 0.0,
                  f"{label}: density increment of step {n}, cell {c} (DRM95 Eq. 13)")
            # 12: above the melting point with snow left, and the melting branch of the albedo.
            if not ts > T_00 + 1.0e-4:
                raise CheckError(f"{label}: T_s {ts} at step {n}, cell {c}, is not above the "
                                 "melting point; the leg must show a surface that Eq. 12 "
                                 "would hold at 273.16 K")
            close(ts_old[c], T_00, 1e-13, 0.0,
                  f"{label}: T_s of the leg without the ageing at step {n}, cell {c}")
            close(now['seb_snow_albedo'][c] - alpha, (ALPHA_MIN - alpha) * (1.0 - decay), 1e-6,
                  0.0, f"{label}: albedo increment of step {n}, cell {c} (DRM95 Eq. 19)")
            # 13: the melt.
            p_nc = min(1.0, w / args.w_1)
            c_n = snow_inertia(rho, args.tau)
            cap = args.c_s + (1.0 - veg[c]) * p_nc * (c_n - args.c_s)
            m = min(p_nc * c_n, cap)
            if not (0.05 < m / cap < 0.95 and abs(cap - args.c_s) > 1.0e-3 * args.c_s):
                raise CheckError(f"{label}: step {n}, cell {c}: m / C = {m / cap}, C = {cap}; "
                                 "the melt and heat capacity checks need both away from "
                                 "their limits")
            melt = now['seb_snow_melt_total'][c] - prev['seb_snow_melt_total'][c]
            close(melt, m / L_F * (ts - T_00) / (1.0 - m / cap), 1e-8, 0.0,
                  f"{label}: melt of step {n}, cell {c} (DRM95 Eqs. 14-17 and 24)")
            # 14: the albedo of the column and the shortwave it absorbs.
            alpha_t = args.albedo_ground + (alpha - args.albedo_ground) * p_ng
            if not vegetated:
                close(sw[c], sw_bare[c] * (1.0 - alpha_t) / (1.0 - args.albedo_ground), 1e-9, 0.0,
                      f"{label}: absorbed shortwave at step {n}, cell {c} (DRM95 Eq. 8 with "
                      "the snow albedo of the column)")
            close(alb[c], alpha_t, 1e-12, 0.0, f"{label}: seb_albedo at step {n}, cell {c}")
            # 15: the ground heat flux with the heat capacity of the surface with snow.
            diff = prev['seb_t_sfc'][c] - prev['seb_t_deep'][c]
            close(g[c], cap * scale * diff, 1e-9, 1e-9,
                  f"{label}: ground heat flux at step {n}, cell {c} (DRM95 Eq. 16)")
            g_span = max(g_span, abs((cap - args.c_s) * scale * diff))
            # 16: the balance itself with that heat capacity. The first step of this leg and
            # of the leg without the ageing start from one state and take the same fluxes, so
            # the heat the balance gave the surface is the same: C (T* - T_s + dt G / C) of
            # this leg equals C_s (T* - T_s + dt G / C_s) of the other, with T* the
            # temperature before the snow took its heat (from the melt and the sublimation).
            if n == 1 and not vegetated:
                t_star = T_00 + (ts - T_00) / (1.0 - m / cap) + L_F * sub / cap
                melt_old = old.get(1, 'seb_snow_melt_total')[c]
                sub_old = old.get(1, 'seb_snow_sublimation_total')[c]
                t_star_old = T_00 + L_F * (melt_old + sub_old) / args.c_s
                t0 = prev['seb_t_sfc'][c]
                heat = cap * (t_star - t0 + args.dt * scale * diff)
                heat_old = args.c_s * (t_star_old - t0 + args.dt * scale * diff)
                if not abs(heat_old) * abs(1.0 - args.c_s / cap) > 1.0e-3 * abs(heat_old) > 0.0:
                    raise CheckError(f"{label}: heat {heat_old} J/m^2 and C / C_s = "
                                     f"{cap / args.c_s} in step 1; check 16 could not tell the "
                                     "balance with C from that with C_s")
                close(heat, heat_old, 1e-6, 0.0,
                      f"{label}: heat the balance gave the surface in step 1, cell {c} "
                      "(the balance with the heat capacity of DRM95 Eq. 16)")
        rows.append((n, ts_old[0], now['seb_t_sfc'][0], old.get(n, 'seb_snow_melt_total')[0],
                     now['seb_snow_melt_total'][0], now['seb_snow_density'][0],
                     now['seb_snow_albedo'][0]))
        prev = now
    if not g_span > 1.0e-3:
        raise CheckError(f"{label}: the ground heat flux with C differs from that with C_s by "
                         f"at most {g_span} W/m^2; check 15 could not tell them apart")
    print(f"{label}: old (erf.radiation.seb_snow_ageing_enable = false) against new (true), cell 0")
    print("  step   T_s old [K]   T_s new [K]   melt old [kg/m2]   melt new [kg/m2]   "
          "rho_n [kg/m3]   alpha_n")
    for n, a, b, c, d, e, f in rows:
        print(f"  {n:4d}   {a:11.6f}   {b:11.6f}   {c:16.6f}   {d:16.6f}   {e:13.7f}   {f:.9f}")
    print(f"PASS {label}: density, albedo, melt, shortwave and ground heat flux per cell over "
          f"{args.steps} steps; T_s above {T_00} K with snow on the ground")


def check_ageing_veg(args):
    check_ageing(args, args.ageing_veg_dir, 'ageing_veg', vegetated=True)


def check_canopy(args, run_dir, label, t_deep_start, need_capped):
    """Checks 17 to 20 on the leg in RUN_DIR."""
    run = Run(args, run_dir, args.steps)
    old = Run(args, args.ageing_veg_dir, args.steps)
    scale = 2.0 * math.pi / args.tau
    w0 = run.get(0, 'seb_snow_swe')
    prev = {v: run.get(0, v) for v in ('seb_snow_swe', 'seb_snow_density', 'seb_snow_albedo',
                                       'seb_t_sfc', 'seb_t_deep', 'seb_snow_melt_total')}
    relax = 1.0 - math.exp(-args.dt / args.tau)
    for c in range(len(w0)):
        close(prev['seb_t_deep'][c], t_deep_start, 1e-14, 0.0,
              f"{label}: seb_t_deep at step 0, cell {c}")
    rows = []
    n_capped = 0
    for n in range(1, args.steps + 1):
        check_budget(run, n, w0, label)
        now = {v: run.get(n, v) for v in prev}
        g, alb, veg_0 = (run.get(n, v) for v in ('seb_ground_heat_flux', 'seb_albedo',
                                                 'seb_veg_fraction'))
        for c in range(len(w0)):
            w, rho, alpha = (prev[v][c] for v in ('seb_snow_swe', 'seb_snow_density',
                                                  'seb_snow_albedo'))
            # T_p of Eq. 23 is the deep temperature at the start of the step: the snow step
            # runs before the reservoir relaxes T_deep toward the new T_s (NP89 Eq. 6).
            ts, t_p = now['seb_t_sfc'][c], prev['seb_t_deep'][c]
            if not now['seb_snow_swe'][c] > 0.0:
                raise CheckError(f"{label}: the snow melted away at step {n}, cell {c}")
            close(now['seb_t_deep'][c], t_p + (ts - t_p) * relax, 1e-13, 0.0,
                  f"{label}: seb_t_deep at step {n}, cell {c} (NP89 Eq. 6)")
            # 17 (precondition): the leg's snow partly buries the canopy.
            h = w / rho
            veg = veg_0[c] * (1.0 - h / (h + 5.0 * args.canopy_z0))
            # Away from 0 also keeps the uncapped melt of check 20 well posed: its
            # denominator 1 - a (1 - veg) / C goes to 0 as veg -> 0 with p_nc = 1.
            if not 0.05 < veg < 0.95 * veg_0[c]:
                raise CheckError(f"{label}: apparent vegetation fraction {veg} (veg_0 = "
                                 f"{veg_0[c]}) at step {n}, cell {c}; the leg needs a canopy "
                                 "that the snow partly buries")
            # 18: the albedo.
            p_ng = fraction(w, args.w_crn)
            a_g = args.albedo_ground
            alpha_t = (1.0 - veg) * (1.0 - p_ng) * a_g + (1.0 - veg) * p_ng * alpha + veg * a_g
            alpha_8 = a_g + (alpha - a_g) * p_ng
            if not abs(alpha_t - alpha_8) > 1.0e-3:
                raise CheckError(f"{label}: Eq. 22 and Eq. 8 give {alpha_t} and {alpha_8} at step "
                                 f"{n}, cell {c}; check 18 could not tell them apart")
            close(alb[c], alpha_t, 1e-12, 0.0, f"{label}: seb_albedo at step {n}, cell {c} (DRM95 Eq. 22)")
            # 19: the ground heat flux with C of Eq. 16 and the apparent fraction.
            p_nc = min(1.0, w / args.w_1)
            c_n = snow_inertia(rho, args.tau)
            cap = args.c_s + (1.0 - veg) * p_nc * (c_n - args.c_s)
            cap_0 = args.c_s + (1.0 - veg_0[c]) * p_nc * (c_n - args.c_s)
            diff = prev['seb_t_sfc'][c] - prev['seb_t_deep'][c]
            if not abs((cap - cap_0) * scale * diff) > 1.0e-6:
                raise CheckError(f"{label}: C with veg and with veg_0 give the same ground heat "
                                 f"flux at step {n}, cell {c}; check 19 could not tell them apart")
            close(g[c], cap * scale * diff, 1e-9, 1e-9,
                  f"{label}: ground heat flux at step {n}, cell {c} (DRM95 Eq. 16 with Eq. 21)")
            # 20: the melt.
            melt = now['seb_snow_melt_total'][c] - prev['seb_snow_melt_total'][c]
            a = p_nc * c_n
            t_star = ts + L_F * melt / cap
            t_n = (1.0 - veg) * t_star + veg * t_p
            if not melt > 0.0:
                raise CheckError(f"{label}: no melt at step {n}, cell {c}")
            capped = abs(ts - T_00) <= 1e-12 * T_00
            if capped and not need_capped:
                raise CheckError(f"{label}: T_s = T_00 at step {n}, cell {c}; the leg needs the "
                                 "uncapped branch")
            if capped:
                n_capped += 1
                # Rounding of T_n - T_00 and of C (T_s* - T_00), which come from T_s = T_00.
                if not a * (t_n - T_00) >= cap * (t_star - T_00) * (1.0 - 1e-9):
                    raise CheckError(f"{label}: step {n}, cell {c}: a (T_n - T_00) = "
                                     f"{a * (t_n - T_00)} is below C (T_s* - T_00) = "
                                     f"{cap * (t_star - T_00)}, yet T_s is T_00")
            else:
                expected = a * ((1.0 - veg) * ts + veg * t_p - T_00) / (L_F * (1.0 - a * (1.0 - veg) / cap))
                close(melt, expected, 1e-8, 0.0,
                      f"{label}: melt of step {n}, cell {c} (DRM95 Eqs. 23-24)")
                if not a * (t_n - T_00) < cap * (t_star - T_00):
                    raise CheckError(f"{label}: step {n}, cell {c}: T_s = {ts} is above T_00 "
                                     "but the melt of Eq. 24 exceeds the heat of the surface")
                # T_n must differ from T_s* by more than the tolerance of the melt.
                if not abs(t_n - t_star) * a > 1.0e-6 * L_F * melt:
                    raise CheckError(f"{label}: T_n = T_s* at step {n}, cell {c}; check 20 "
                                     "could not tell Eq. 23 from Eq. 24 without vegetation")
        rows.append((n, old.get(n, 'seb_t_sfc')[0], now['seb_t_sfc'][0],
                     old.get(n, 'seb_snow_melt_total')[0], now['seb_snow_melt_total'][0],
                     old.get(n, 'seb_albedo')[0], alb[0]))
        prev = now
    if need_capped and n_capped == 0:
        raise CheckError(f"{label}: no step took the capped branch; the leg needs a warm deep "
                         "soil that makes T_n above T_s*")
    print(f"{label}: old (erf.radiation.seb_snow_canopy_masking = false, ageing_veg) against new "
          "(true), cell 0")
    print("  step   T_s old [K]   T_s new [K]   melt old [kg/m2]   melt new [kg/m2]   "
          "albedo old   albedo new")
    for n, a_, b, c_, d, e, f in rows:
        print(f"  {n:4d}   {a_:11.6f}   {b:11.6f}   {c_:16.6f}   {d:16.6f}   {e:10.6f}   {f:10.6f}")
    print(f"PASS {label}: apparent vegetation, albedo, ground heat flux and melt per cell over "
          f"{args.steps} steps; {n_capped} cell-steps capped at the heat of the surface, the "
          "others set by the snow temperature of Eq. 23")


def check_canopy_warm(args):
    # 300 K: erf.radiation.seb_t_deep_default of TwoStream_SEBSnow.i, the start of T_deep.
    check_canopy(args, args.canopy_dir, 'canopy', 300.0, need_capped=True)


def check_canopy_cold(args):
    check_canopy(args, args.canopy_cold_dir, 'canopy_cold', args.canopy_t_deep, need_capped=False)


def check_ageing_two_level(args):
    run = Run(args, args.ageing_two_level_dir, args.steps)
    one = Run(args, args.ageing_dir, args.steps)
    last = args.steps
    if finest_level(run.files[last]) != 1:
        raise CheckError(f"ageing_two_level: {run.files[last]} has no level 1")
    w0 = run.get(0, 'seb_snow_swe')
    check_budget(run, last, w0, 'ageing_two_level')
    # The density and the albedo do not depend on the flow, which the second level changes
    # at round-off and the melt follows; a level filled from the inputs instead of the
    # coarse level would leave them 7e-6 and 4e-6 (relative) away.
    for variable, rtol in (('seb_snow_density', 1e-10), ('seb_snow_albedo', 1e-10),
                           ('seb_snow_swe', 1e-6), ('seb_t_sfc', 1e-6)):
        values, ref = run.get(last, variable), one.get(last, variable)[0]
        for c in range(len(values)):
            close(values[c], ref, rtol, 0.0,
                  f"ageing_two_level: {variable} at step {last}, cell {c}, against the ageing leg")
    rho = run.get(last, 'seb_snow_density')
    print(f"PASS ageing_two_level: density, albedo, snow and T_s on {len(rho)} cells of the "
          "finest data equal the ageing leg's")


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
    parser.add_argument('--ageing-dir', required=True)
    parser.add_argument('--ageing-veg-dir', required=True)
    parser.add_argument('--ageing-two-level-dir', required=True)
    parser.add_argument('--canopy-dir', required=True)
    parser.add_argument('--canopy-cold-dir', required=True)
    parser.add_argument('--canopy-z0', type=float, required=True,
                        help='Z0MVT of the land-use category of the canopy legs [m]')
    parser.add_argument('--canopy-t-deep', type=float, required=True,
                        help='seb_t_deep_default of canopy_cold, the start of T_deep [K]')
    parser.add_argument('--rho0', type=float, required=True, help='seb_snow_initial_density_kg_m3')
    parser.add_argument('--w-1', type=float, required=True, help='seb_snow_thermal_swe_kg_m2')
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
              check_rough, check_rough_two_level, check_rough_restart_off,
              check_ageing, check_ageing_veg, check_ageing_two_level,
              check_canopy_warm, check_canopy_cold]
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
