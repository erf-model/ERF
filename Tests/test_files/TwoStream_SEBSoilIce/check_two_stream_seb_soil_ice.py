#!/usr/bin/env python3
"""Check the force-restore soil ice of the two-stream surface energy balance.

The runs are the TwoStream_SEBSoilIce deck with the 2D plotfile written every step
(Tests/RunTwoStreamSEBSoilIce.cmake). The closed forms are those of Boone, Masson, Meyers
and Noilhan (2000, J. Appl. Meteor. 39, 1544-1569; "B00"), Sec. 3a. Every check is made per
cell. A layer's phase change over one step dt, from the temperature T, liquid water w and
ice w_f it starts the step with, is

    freeze (T < T_f):  m = min[ C_s (T_f - T) (1 - exp(-r dt)) / L_f,
                                rho_w d (w - w_min) (1 - exp(-(1 - p_ng) dt / tau_i)) ],
                       r = (1 - p_ng) K_s eps_f / (tau_i C_I C_s),  eps_f = (w - w_min) / w_sat,
    melt   (T > T_f):  m = -min[ C_s (T - T_f) (1 - exp(-r dt)) / L_f,
                                 rho_w d w_f (1 - exp(-(1 - p_ng) dt / tau_i)) ],
                       r = (1 - p_ng) K_s eps_m / (tau_i C_I C_s),  eps_m = w_f / (w_sat - w_min),

which is B00 Eqs. (8)-(12)
integrated over the step with eps held; for r dt << 1 and dt << tau_i it is B00's rate times
dt. 1 / C_I = (1/2) sqrt(lambda_i c_i rho_i tau / pi) (B00 Eq. B3, Table 1).

A pair of legs, one without the soil ice ("off") and one with it ("on"), starts from the same
state, so the off leg's T_s and q_s after step 1 are what the on leg's soil ice started
from. For each pair:

1. step 1, surface layer (B00 Eqs. 9, 1, 4, 6): the frozen (melted) mass is the closed form
   m_s above from the off leg's T_s(1) and q_s(1), with d = d_s; then
     T_s(1) = T_s_off(1) + L_f m_s / C_T,   q_s(1) = q_s_off(1) - m_s / (rho_w d_s),
     w_sf(1) = w_sf(0) + m_s / (rho_w d_s),
   with C_T = C_s except in snow_heat_freeze (below), also in the rate of m_s;
   and T_s(1) is on the same side of T_f as T_s_off(1);
2. every step n, deep layer (B00 Eqs. 10, 13-15, 7): the mass of the step is the closed form
   m_p from T_deep, q_deep and w_pf of the plotfile one step earlier, with d = d_2 - d_s,
   K_s = 1, and no freezing where z_f = d_2 w_pf / (w_pf + q_deep) is at or beyond
   z_fmax = 4 C_s / c_g; w_pf(n) - w_pf(n-1) = m_p / (rho_w (d_2 - d_s));
3. step 1, deep layer (B00 Eqs. 2, 5): q_deep(1) = q_deep_off(1) - m_p / (rho_w d_2), and
     T_deep(1) - T_deep_off(1) = (L_f m_p / C_s) e + (T_s(1) - T_s_off(1)) (1 - e),
   e = exp(-dt / tau) (the deep temperature then relaxes toward T_s);
4. every step: each layer's ice is what the running totals say froze less what melted,
     rho_w d_s (w_sf(n) - w_sf(0)) = freeze_sfc - melt_sfc,
     rho_w (d_2 - d_s) (w_pf(n) - w_pf(0)) = freeze_deep - melt_deep,
   and the totals of the direction the leg does not go stay zero.

Legs:

freeze (against cold_off): checks 1-4, both layers freezing in every step.
deep_limit: the freeze deck with deep ice beyond z_fmax at the start: checks 2 and 4, the
  surface freezes in every step and the deep layer never (B00 Eq. 13).
melt (against warm_off): checks 1-4, both layers melting in every step.
snow_freeze (against snow_off): checks 1-4 with p_ng = W_n / (W_n + W_crn) of the snow at
  the start of the step, before its snow update (B00 Eq. 8 with the snow layer's cover
  fraction; erf-model/ERF#5636), between 0 and 1.
  The off leg's q_s(1) holds the water the hydrology took from the snow after the soil ice
  (its sublimation and melt), so check 1 starts from q_s_off(1) less that water.
snow_melt (against snow_melt_off): checks 1-4 as melt, under a pack of --swe-melt that melts
  out in step 1 (checked on the off leg); step 1 takes p_ng of that pack, the later steps
  none. With p_ng of the snow after the snow update the step-1 rates would be 1 + W_n / W_crn
  times too large.
snow_heat_freeze (against snow_heat_off; seb_snow_ageing_enable): checks 1-4 as snow_freeze,
  with the surface layer's rate and latent heat taken with the heat capacity of the surface
  with snow (B00 Eq. 1; Douville et al. 1995, Eqs. 14-17, bare ground),
    C_T = C_s + p_nc (1 / C_n - C_s),  p_nc = min(1, W_n / W_1),
  1 / C_n = sqrt(lambda_n c_n tau / pi) / 2,  lambda_n = 2.22 (rho_n / rho_w)^1.88,
  c_n = 2106 rho_n, from W_n and rho_n of the plotfile at step 0 (the balance forms it from
  the snow at the start of the step); the deep layer keeps C_s (B00 Eq. 2). C_T must differ
  from C_s by more than 1 %.
veg_freeze (against veg_off): checks 1-4 with K_s = (1 - veg / 5) (1 - LAI / 30) below 1 in
  the surface layer (B00 Eq. 11) and the soil type's porosity.
veg_ice0: the veg_freeze leg with surface ice at the start. The soil-water factor of the
  surface moisture at step 1 is that of the pores the ice leaves (B00 Eqs. 16-17),
     F = clamp((q_s - R w_wilt) / (R (w_fc - w_wilt)), 0, 1),  R = (w_sat - w_sf) / w_sat,
  with q_s and w_sf of the plotfile at step 0, and it is above the veg_off leg's.
drain (against drain_off; gravitational drainage, deep ice at the start, deep soil at T_f):
  the column's water content is below the field capacity w_fc, so the drain_off leg does not
  drain; it is above the field capacity of the pores the ice leaves (B00 Eq. 17a),
     w_fc* = w_fc (w_sat - w_pf (d_2 - d_s) / d_2) / w_sat,
  (the ice of the layer d_2 - d_s per depth of the column d_2, of which q_deep is the mean),
  so the drain leg does, in every step, by the hydrology's relaxation toward w_fc*,
     drainage(n) - drainage(n-1) = rho_w d_2 k (q_deep(n) - w_fc*) / (1 - k),
     k = 1 - exp(-C_3 dt / 86400 s),  C_3 = seb_drainage_c3_m / d_2,
  and the deep ice does not change (it is beyond z_fmax).
two_level (the freeze leg with a second level made half-way through): check 4 on every cell
  of the finest data at the last step, the ice there the freeze leg's to 1e-5 (the new
  level is filled from the coarse one), and the last plotfile has level 1.
"""

import argparse
import glob
import math
import os
import subprocess
import sys

L_F = 3.337e5     # latent heat of fusion [J/kg] (lat_ice, ERF_MicrophysicsConstants.H)
RHO_W = 1000.0    # density of water [kg/m^3]
T_F = 273.16      # triple point temperature of B00 Eqs. (9)-(10) [K]
W_MIN = 0.01      # minimum liquid water content of B00 Sec. 3a [m^3/m^3]
TAU_I = 3300.0    # time scale of the phase change, B00 Sec. 3a [s]
K_2, K_3 = 5.0, 30.0                             # B00 Eq. (11)
C_I, RHO_I, LAMBDA_I = 2106.0, 900.0, 2.22       # ice, B00 Table 1 [J/kg/K, kg/m^3, W/m/K]
# Volumetric heat capacities of water, soil solids and air [J/m^3/K] of the soil's heat
# capacity c_g (Noah-MP's CWAT, CSOIL and CPAIR; seb_soil_heat_capacity).
C_WATER, C_SOIL, C_AIR = 4.188e6, 2.0e6, 1004.64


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

    def __init__(self, args, name):
        self.args = args
        run_dir = os.path.join(args.work_dir, name)
        self.files = plotfiles(run_dir, args.steps)
        self.tmp = os.path.join(run_dir, 'fextract.tmp')
        self.xs = [x for x, _ in cell_points(args.fextract, self.files[-1], 'seb_t_sfc', self.tmp)]
        self.cache = {}

    def get(self, n, variable):
        key = (n, variable)
        if key not in self.cache:
            self.cache[key] = on_cells(
                cell_points(self.args.fextract, self.files[n], variable, self.tmp), self.xs)
        return self.cache[key]


def ice_inertia(tau):
    """1 / C_I of B00 Eq. (B3) [J/m^2/K]."""
    return 0.5 * math.sqrt(LAMBDA_I * C_I * RHO_I * tau / math.pi)


def phase_change(args, t, w_liq, w_ice, d_ice, w_sat, k_s, snow_free, may_freeze, c=None):
    """Mass frozen (> 0) or melted (< 0) in one layer over one step [kg/m^2]; C is the
    layer's heat capacity, C_T of the surface or C_s (the default) of the deep layer."""
    c = args.c_s if c is None else c
    by_time = -math.expm1(-snow_free * args.dt / TAU_I)
    if t < T_F and may_freeze:
        eps = min(1.0, max(0.0, (w_liq - W_MIN) / w_sat))
        rate = snow_free * k_s * eps * ice_inertia(args.tau) / (TAU_I * c)
        by_heat = c * (T_F - t) * -math.expm1(-rate * args.dt) / L_F
        by_water = by_time * RHO_W * d_ice * max(0.0, w_liq - W_MIN)
        by_room = RHO_W * d_ice * max(0.0, w_sat - W_MIN - w_ice)
        return min(by_heat, by_water, by_room)
    if t > T_F and w_ice > 0.0:
        eps = min(1.0, max(0.0, w_ice / (w_sat - W_MIN)))
        rate = snow_free * k_s * eps * ice_inertia(args.tau) / (TAU_I * c)
        by_heat = c * (t - T_F) * -math.expm1(-rate * args.dt) / L_F
        by_ice = by_time * RHO_W * d_ice * w_ice
        return -min(by_heat, by_ice)
    return 0.0


def max_ice_depth(args, q_deep, w_sat):
    """z_fmax of B00 Eq. (14) with 1 / C_G = C_s [m]."""
    theta = min(max(q_deep, 0.0), w_sat)
    c_g = theta * C_WATER + (1.0 - w_sat) * C_SOIL + (w_sat - theta) * C_AIR
    return 4.0 * args.c_s / c_g


def snow_heat_capacity(args, w_n, rho_n):
    """C_T of the surface with snow on bare ground [J/m^2/K], Douville et al. (1995) Eqs. 14-17
    with one C_s for the soil: C_s + p_nc (1 / C_n - C_s), p_nc = min(1, W_n / W_1)."""
    if not w_n > 0.0:
        return args.c_s
    p_nc = min(1.0, w_n / args.w_1)
    lam_n = LAMBDA_I * (rho_n / RHO_W) ** 1.88
    c_n = C_I * rho_n
    inv_c_n = 0.5 * math.sqrt(lam_n * c_n * args.tau / math.pi)
    return args.c_s + p_nc * (inv_c_n - args.c_s)


def snow_free_fraction(args, run, n, snow):
    """1 - p_ng of step n, from the snow at its start (the plotfile of step n - 1)."""
    if not snow:
        return [1.0] * len(run.xs)
    return [1.0 - (w / (w + args.w_crn) if w > 0.0 else 0.0)
            for w in run.get(n - 1, 'seb_snow_swe')]


def totals(run, n):
    return [run.get(n, v) for v in ('seb_soil_freeze_sfc_total', 'seb_soil_melt_sfc_total',
                                    'seb_soil_freeze_deep_total', 'seb_soil_melt_deep_total')]


def check_budgets(args, run, label, steps=None):
    """Check 4 at each step of STEPS (default: all)."""
    w_sf0, w_pf0 = run.get(0, 'seb_soil_ice_sfc'), run.get(0, 'seb_soil_ice_deep')
    for n in (steps if steps is not None else range(0, args.steps + 1)):
        fs, ms, fd, md = totals(run, n)
        w_sf, w_pf = run.get(n, 'seb_soil_ice_sfc'), run.get(n, 'seb_soil_ice_deep')
        for c in range(len(w_sf)):
            close(RHO_W * args.d_s * (w_sf[c] - w_sf0[c]), fs[c] - ms[c], 1e-10, 1e-13,
                  f"{label}: surface ice budget at step {n}, cell {c} (B00 Eq. 6)")
            close(RHO_W * (args.d_2 - args.d_s) * (w_pf[c] - w_pf0[c]), fd[c] - md[c], 1e-10, 1e-13,
                  f"{label}: deep ice budget at step {n}, cell {c} (B00 Eq. 7)")
            if n == 0 and (fs[c] != 0.0 or ms[c] != 0.0 or fd[c] != 0.0 or md[c] != 0.0):
                raise CheckError(f"{label}: a running total is not zero at step 0, cell {c}")


def check_direction(args, run, label, surface, deep):
    """SURFACE and DEEP are 'freeze', 'melt' or 'none': the direction's total grows in every
    step and the others stay zero."""
    names = ('surface freeze', 'surface melt', 'deep freeze', 'deep melt')
    grows = (surface == 'freeze', surface == 'melt', deep == 'freeze', deep == 'melt')
    prev = totals(run, 0)
    for n in range(1, args.steps + 1):
        now = totals(run, n)
        for k in range(4):
            for c in range(len(run.xs)):
                if grows[k] and not now[k][c] > prev[k][c]:
                    raise CheckError(f"{label}: no {names[k]} in step {n}, cell {c} "
                                     f"({prev[k][c]} -> {now[k][c]})")
                if not grows[k] and now[k][c] != 0.0:
                    raise CheckError(f"{label}: {names[k]} total {now[k][c]} at step {n}, "
                                     f"cell {c}; expected none")
        prev = now


def check_deep_steps(args, run, label, w_sat, snow):
    """Check 2. Returns the deep mass of step 1 per cell."""
    first = None
    for n in range(1, args.steps + 1):
        t_d, q_d, w_pf0 = (run.get(n - 1, v) for v in ('seb_t_deep', 'seb_q_deep',
                                                        'seb_soil_ice_deep'))
        w_pf = run.get(n, 'seb_soil_ice_deep')
        snow_free = snow_free_fraction(args, run, n, snow)
        before, now = totals(run, n - 1), totals(run, n)
        masses = []
        for c in range(len(w_pf)):
            z_f = args.d_2 * w_pf0[c] / (w_pf0[c] + q_d[c]) if w_pf0[c] > 0.0 else 0.0
            may_freeze = z_f < max_ice_depth(args, q_d[c], w_sat)
            m_p = phase_change(args, t_d[c], q_d[c], w_pf0[c], args.d_2 - args.d_s, w_sat,
                               1.0, snow_free[c], may_freeze)
            moved = (now[2][c] - before[2][c]) - (now[3][c] - before[3][c])
            close(moved, m_p, 1e-8, 1e-15,
                  f"{label}: deep mass of step {n}, cell {c} (B00 Eq. 10)")
            close(w_pf[c] - w_pf0[c], m_p / (RHO_W * (args.d_2 - args.d_s)), 1e-8, 1e-16,
                  f"{label}: change of the deep ice in step {n}, cell {c} (B00 Eq. 7)")
            masses.append(m_p)
        if first is None:
            first = masses
    return first


def check_pair(args, off_name, on_name, w_sat, snow=False, canopy=False, surface='freeze',
               deep='freeze', snow_heat=False):
    off, on = Run(args, off_name), Run(args, on_name)
    label = on_name
    check_budgets(args, on, label)
    check_direction(args, on, label, surface, deep)
    m_p = check_deep_steps(args, on, label, w_sat, snow)

    # Check 1.
    t_star, q_off = off.get(1, 'seb_t_sfc'), off.get(1, 'seb_q_sfc')
    q_star = list(q_off)
    if snow:
        # The balance takes the whole evaporation from q_s, and the hydrology, after the
        # soil ice, gives q_s back the part the snow supplied (its sublimation) with the
        # melt water. The soil ice starts from q_s without that water.
        given = [a + b for a, b in zip(off.get(1, 'seb_snow_sublimation_total'),
                                       off.get(1, 'seb_snow_melt_total'))]
        q_star = [q - g / (RHO_W * args.d_s) for q, g in zip(q_off, given)]
    snow_free = snow_free_fraction(args, off, 1, snow)
    veg = on.get(1, 'seb_veg_fraction') if canopy else [0.0] * len(on.xs)
    w_sf0, w_sf = on.get(0, 'seb_soil_ice_sfc'), on.get(1, 'seb_soil_ice_sfc')
    t_s, q_s = on.get(1, 'seb_t_sfc'), on.get(1, 'seb_q_sfc')
    fs, ms, _, _ = totals(on, 1)
    t_d, q_d = on.get(1, 'seb_t_deep'), on.get(1, 'seb_q_deep')
    t_d_off, q_d_off = off.get(1, 'seb_t_deep'), off.get(1, 'seb_q_deep')
    decay = math.exp(-args.dt / args.tau)
    # C_T of the surface layer: the balance's, from the snow at the start of step 1.
    if snow_heat:
        c_t = [snow_heat_capacity(args, w, r) for w, r in
               zip(off.get(0, 'seb_snow_swe'), off.get(0, 'seb_snow_density'))]
        for c, v in enumerate(c_t):
            if not abs(v - args.c_s) > 0.01 * args.c_s:
                raise CheckError(f"{label}: C_T {v} at cell {c} is within 1 % of C_s; the "
                                 "check would not show which one the soil ice uses")
    else:
        c_t = [args.c_s] * len(on.xs)
    m_s_all = []
    for c in range(len(on.xs)):
        k_s = (1.0 - veg[c] / K_2) * (1.0 - (args.lai if canopy else 0.0) / K_3)
        if canopy and not 0.0 < k_s < 1.0:
            raise CheckError(f"{label}: canopy factor {k_s} at cell {c} is not between 0 and 1 "
                             f"(vegetation fraction {veg[c]}); the check would not show it")
        if snow and not 0.0 < snow_free[c] < 1.0:
            raise CheckError(f"{label}: snow-free fraction {snow_free[c]} at cell {c} is not "
                             "between 0 and 1; the check would not show it")
        m_s = phase_change(args, t_star[c], q_star[c], w_sf0[c], args.d_s, w_sat, k_s,
                           snow_free[c], True, c_t[c])
        if (surface == 'freeze' and not m_s > 0.0) or (surface == 'melt' and not m_s < 0.0):
            raise CheckError(f"{label}: the closed form gives no surface {surface} at cell {c} "
                             f"(T_s = {t_star[c]}, q_s = {q_star[c]}, w_sf = {w_sf0[c]})")
        close(fs[c] - ms[c], m_s, 1e-8, 1e-15,
              f"{label}: surface mass of step 1, cell {c} (B00 Eq. 9)")
        close(w_sf[c] - w_sf0[c], m_s / (RHO_W * args.d_s), 1e-8, 1e-16,
              f"{label}: change of the surface ice in step 1, cell {c} (B00 Eq. 6)")
        close(q_s[c] - q_off[c], -m_s / (RHO_W * args.d_s), 1e-8, 1e-15,
              f"{label}: change of q_s in step 1, cell {c} (B00 Eq. 4)")
        close(t_s[c] - t_star[c], L_F * m_s / c_t[c], 1e-8, 1e-11,
              f"{label}: latent heat in T_s at step 1, cell {c} (B00 Eq. 1)")
        if (t_star[c] - T_F) * (t_s[c] - T_F) < 0.0:
            raise CheckError(f"{label}: T_s crossed T_f in step 1, cell {c} "
                             f"({t_star[c]} -> {t_s[c]})")
        # Check 3.
        close(q_d[c] - q_d_off[c], -m_p[c] / (RHO_W * args.d_2), 1e-8, 1e-15,
              f"{label}: change of q_deep in step 1, cell {c} (B00 Eq. 5)")
        close(t_d[c] - t_d_off[c],
              L_F * m_p[c] / args.c_s * decay + (t_s[c] - t_star[c]) * (1.0 - decay), 1e-8, 1e-11,
              f"{label}: latent heat in T_deep at step 1, cell {c} (B00 Eq. 2)")
        m_s_all.append(m_s)
    extra = ''
    if snow:
        extra = f", snow-free fraction {min(snow_free):.4f}"
    if snow_heat:
        extra += f", C_T {c_t[0]:.6g} J/m^2/K"
    if canopy:
        extra = f", canopy factor {(1.0 - veg[0] / K_2) * (1.0 - args.lai / K_3):.4f}"
    print(f"PASS {label}: step 1 surface {m_s_all[0]:+.6e} kg/m^2 (T_s {t_star[0]:.4f} -> "
          f"{t_s[0]:.4f} K), deep {m_p[0]:+.6e} kg/m^2{extra}; rates, latent heat and both "
          f"layers' water per cell, budgets over {args.steps} steps")


def check_freeze(args):
    check_pair(args, 'cold_off', 'freeze', args.w_sat)


def check_deep_limit(args):
    run = Run(args, 'deep_limit')
    w_pf, q_d = run.get(0, 'seb_soil_ice_deep'), run.get(0, 'seb_q_deep')
    for c in range(len(w_pf)):
        close(w_pf[c], args.limit_ice_deep, 1e-14, 0.0,
              f"deep_limit: seb_soil_ice_deep at step 0, cell {c}")
        z_f = args.d_2 * w_pf[c] / (w_pf[c] + q_d[c])
        if not z_f > max_ice_depth(args, q_d[c], args.w_sat):
            raise CheckError(f"deep_limit: the ice depth {z_f} m is not beyond the limit "
                             f"{max_ice_depth(args, q_d[c], args.w_sat)} m; the leg shows nothing")
    check_budgets(args, run, 'deep_limit')
    check_direction(args, run, 'deep_limit', 'freeze', 'none')
    check_deep_steps(args, run, 'deep_limit', args.w_sat, False)
    t_d = run.get(0, 'seb_t_deep')
    if not max(t_d) < T_F:
        raise CheckError(f"deep_limit: the deep soil ({max(t_d)} K) is not below T_f")
    w_last = run.get(args.steps, 'seb_soil_ice_deep')
    for c in range(len(w_last)):
        if w_last[c] != w_pf[c]:
            raise CheckError(f"deep_limit: the deep ice changed at cell {c}: {w_pf[c]} -> {w_last[c]}")
    z_f = args.d_2 * w_pf[0] / (w_pf[0] + q_d[0])
    print(f"PASS deep_limit: no deep freezing in {args.steps} steps at {t_d[0]} K with the ice "
          f"at {z_f:.4f} m, beyond the limit {max_ice_depth(args, q_d[0], args.w_sat):.4f} m; "
          "the surface freezes")


def check_melt(args):
    run = Run(args, 'melt')
    for c, (a, b) in enumerate(zip(run.get(0, 'seb_soil_ice_sfc'), run.get(0, 'seb_soil_ice_deep'))):
        close(a, args.melt_ice_sfc, 1e-14, 0.0, f"melt: seb_soil_ice_sfc at step 0, cell {c}")
        close(b, args.melt_ice_deep, 1e-14, 0.0, f"melt: seb_soil_ice_deep at step 0, cell {c}")
    check_pair(args, 'warm_off', 'melt', args.w_sat, surface='melt', deep='melt')


def check_snow(args):
    off = Run(args, 'snow_off')
    for c, w in enumerate(off.get(0, 'seb_snow_swe')):
        close(w, args.swe0, 1e-14, 0.0, f"snow_off: seb_snow_swe at step 0, cell {c}")
    for c, f in enumerate(snow_free_fraction(args, off, 1, True)):
        close(f, args.w_crn / (args.swe0 + args.w_crn), 1e-14, 0.0,
              f"snow_off: snow-free fraction at step 1, cell {c}")
    check_pair(args, 'snow_off', 'snow_freeze', args.w_sat, snow=True)


def check_snow_melt(args):
    off = Run(args, 'snow_melt_off')
    for c, (w0, w1) in enumerate(zip(off.get(0, 'seb_snow_swe'), off.get(1, 'seb_snow_swe'))):
        close(w0, args.swe_melt, 1e-14, 0.0, f"snow_melt_off: seb_snow_swe at step 0, cell {c}")
        # The pack must melt out in step 1, else the leg cannot tell the snow at the start
        # of the step from the snow after its snow update.
        if w1 != 0.0:
            raise CheckError(f"snow_melt_off: {w1} kg/m^2 of snow left after step 1 at cell {c}; "
                             "the pack must melt out in the first step")
    # Check 1 takes the melt water back out of q_s(1): none of it may have run off.
    for c, r in enumerate(off.get(1, 'seb_runoff_total')):
        if r != 0.0:
            raise CheckError(f"snow_melt_off: runoff {r} kg/m^2 in step 1 at cell {c}; check 1 "
                             "assumes the melt water stays in q_s")
    check_pair(args, 'snow_melt_off', 'snow_melt', args.w_sat, snow=True, surface='melt',
               deep='melt')


def check_snow_heat(args):
    off = Run(args, 'snow_heat_off')
    for c, r in enumerate(off.get(0, 'seb_snow_density')):
        close(r, args.rho_n0, 1e-14, 0.0, f"snow_heat_off: seb_snow_density at step 0, cell {c}")
    check_pair(args, 'snow_heat_off', 'snow_heat_freeze', args.w_sat, snow=True, snow_heat=True)


def check_veg(args):
    check_pair(args, 'veg_off', 'veg_freeze', args.veg_w_sat, canopy=True)


def check_veg_ice0(args):
    run, off = Run(args, 'veg_ice0'), Run(args, 'veg_off')
    q_s, w_sf = run.get(0, 'seb_q_sfc'), run.get(0, 'seb_soil_ice_sfc')
    factor, factor_off = run.get(1, 'seb_soil_factor'), off.get(1, 'seb_soil_factor')
    for c in range(len(q_s)):
        close(w_sf[c], args.veg_ice_sfc, 1e-14, 0.0,
              f"veg_ice0: seb_soil_ice_sfc at step 0, cell {c}")
        ratio = (args.veg_w_sat - w_sf[c]) / args.veg_w_sat
        expected = (q_s[c] - ratio * args.veg_w_wilt) / (ratio * (args.veg_w_fc - args.veg_w_wilt))
        if not 0.0 < expected < 1.0:
            raise CheckError(f"veg_ice0: the expected soil-water factor {expected} is clamped; "
                             "the check would not show the ice")
        close(factor[c], expected, 1e-12, 0.0,
              f"veg_ice0: seb_soil_factor at step 1, cell {c} (B00 Eq. 17)")
        without = (q_s[c] - args.veg_w_wilt) / (args.veg_w_fc - args.veg_w_wilt)
        close(factor_off[c], without, 1e-12, 0.0,
              f"veg_off: seb_soil_factor at step 1, cell {c}")
        if not factor[c] > factor_off[c]:
            raise CheckError(f"veg_ice0: the soil-water factor {factor[c]} is not above the "
                             f"one without ice {factor_off[c]}, cell {c}")
    check_budgets(args, run, 'veg_ice0')
    print(f"PASS veg_ice0: soil-water factor {factor[0]:.6f} with surface ice "
          f"{args.veg_ice_sfc} against {factor_off[0]:.6f} without (B00 Eq. 17)")


def check_drain(args):
    run, off = Run(args, 'drain'), Run(args, 'drain_off')
    k = -math.expm1(-(args.c3_m / args.d_2) * args.dt / 86400.0)
    prev = run.get(0, 'seb_drainage_total')
    step_1 = None
    for n in range(1, args.steps + 1):
        now, q_d, w_pf = (run.get(n, v) for v in ('seb_drainage_total', 'seb_q_deep',
                                                    'seb_soil_ice_deep'))
        none = off.get(n, 'seb_drainage_total')
        q_off = off.get(n, 'seb_q_deep')
        for c in range(len(now)):
            close(w_pf[c], args.drain_ice_deep, 1e-14, 0.0,
                  f"drain: seb_soil_ice_deep at step {n}, cell {c}")
            w_fc = args.w_fc * (args.w_sat - w_pf[c] * (args.d_2 - args.d_s) / args.d_2) / args.w_sat
            if not w_fc < q_d[c] < args.w_fc:
                raise CheckError(f"drain: q_deep {q_d[c]} at step {n}, cell {c} is not between "
                                 f"the field capacity with ice {w_fc} and without {args.w_fc}")
            if none[c] != 0.0 or not q_off[c] < args.w_fc:
                raise CheckError(f"drain_off: drainage {none[c]} at step {n}, cell {c} with "
                                 f"q_deep {q_off[c]}; expected none")
            expected = RHO_W * args.d_2 * k * (q_d[c] - w_fc) / (1.0 - k)
            close(now[c] - prev[c], expected, 1e-8, 1e-15,
                  f"drain: drainage of step {n}, cell {c} (B00 Eq. 17a)")
            if not now[c] > prev[c]:
                raise CheckError(f"drain: no drainage in step {n}, cell {c}")
        if step_1 is None:
            step_1 = now[0]
        prev = now
    print(f"PASS drain: {step_1:.6e} kg/m^2 drained in step 1 toward the field capacity "
          f"{args.w_fc * (args.w_sat - args.drain_ice_deep * (args.d_2 - args.d_s) / args.d_2) / args.w_sat:.4f} of the pores the "
          f"ice leaves; none without ice (field capacity {args.w_fc})")


def check_two_level(args):
    run, one = Run(args, 'two_level'), Run(args, 'freeze')
    last = args.steps
    if finest_level(run.files[last]) != 1:
        raise CheckError(f"two_level: {run.files[last]} has no level 1")
    if finest_level(run.files[0]) != 0:
        raise CheckError("two_level: level 1 exists at step 0; the leg must make it later")
    check_budgets(args, run, 'two_level', steps=[last])
    if not len(run.xs) > len(one.xs):
        raise CheckError(f"two_level: {len(run.xs)} cells along x, no more than the one-level "
                         f"leg's {len(one.xs)}")
    for name in ('seb_soil_ice_sfc', 'seb_soil_ice_deep', 'seb_soil_freeze_sfc_total',
                 'seb_soil_freeze_deep_total'):
        fine, ref = run.get(last, name), one.get(last, name)
        for c in range(len(fine)):
            if not fine[c] > 0.0:
                raise CheckError(f"two_level: {name} is {fine[c]} at cell {c}")
            # To 1e-5: the new level has its own surface fluxes, which move T_s a little.
            close(fine[c], ref[0], 1e-5, 0.0,
                  f"two_level: {name} at step {last}, cell {c}, against the freeze leg's")
    print(f"PASS two_level: budgets and the freeze leg's ice on {len(run.xs)} cells of the "
          "finest data, with level 1")


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('--fextract', required=True)
    parser.add_argument('--work-dir', required=True, help='directory holding one folder per leg')
    parser.add_argument('--steps', type=int, required=True)
    parser.add_argument('--dt', type=float, required=True)
    parser.add_argument('--w-sat', type=float, required=True, help='seb_soil_porosity')
    parser.add_argument('--c-s', type=float, required=True, help='seb_surface_heat_capacity')
    parser.add_argument('--d-s', type=float, required=True, help='seb_moisture_layer_depth_m')
    parser.add_argument('--d-2', type=float, required=True, help='seb_deep_layer_depth_m')
    parser.add_argument('--tau', type=float, required=True, help='seb_restore_timescale_s')
    parser.add_argument('--limit-ice-deep', type=float, required=True)
    parser.add_argument('--melt-ice-sfc', type=float, required=True)
    parser.add_argument('--melt-ice-deep', type=float, required=True)
    parser.add_argument('--swe0', type=float, required=True, help='initial SWE of the snow legs')
    parser.add_argument('--swe-melt', type=float, required=True,
                        help='initial SWE of the snow_melt legs, which melts out in step 1')
    parser.add_argument('--w-crn', type=float, required=True, help='seb_snow_critical_swe_kg_m2')
    parser.add_argument('--rho-n0', type=float, required=True,
                        help='snow density at the start of the snow_heat legs')
    parser.add_argument('--w-1', type=float, required=True, help='seb_snow_thermal_swe_kg_m2')
    parser.add_argument('--lai', type=float, required=True, help='seb_leaf_area_index')
    parser.add_argument('--veg-w-sat', type=float, required=True, help="the soil type's porosity")
    parser.add_argument('--veg-w-fc', type=float, required=True)
    parser.add_argument('--veg-w-wilt', type=float, required=True)
    parser.add_argument('--veg-ice-sfc', type=float, required=True)
    parser.add_argument('--drain-ice-deep', type=float, required=True)
    parser.add_argument('--w-fc', type=float, required=True, help='seb_soil_moisture_fc')
    parser.add_argument('--c3-m', type=float, required=True, help='seb_drainage_c3_m')
    args = parser.parse_args()
    checks = [check_freeze, check_deep_limit, check_melt, check_snow, check_snow_melt, check_snow_heat, check_veg,
              check_veg_ice0, check_drain, check_two_level]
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
