#!/usr/bin/env python3
"""Check the RRTMGP_SEBHeldDown legs (Tests/RunRRTMGPSEBHeldDown.cmake).

RRTMGP drives the force-restore ground and runs every third step (erf.rad_freq_in_steps = 3):
its calls are at its steps 0, 3 and 6, and it writes its fluxes then (erf.rad_write_fluxes,
plt_rad_lev0_NNNNN). The 2D plotfile sfcN is written after step N, whose radiation ran at
RRTMGP's step N - 1. Per column of each leg, and each N = 1..7:

  held    seb_sw_down(N), seb_lw_down(N) are RRTMGP's SW and LW down at the ground of its
          last call r = 3 floor((N - 1) / 3), unchanged until the next call;
  net     seb_sw_net(N) = (1 - alpha) seb_sw_down(N)
          seb_lw_net(N) = eps (seb_lw_down(N) - sigma T_s(N - 1)^4)
          with alpha, eps of sfcN and T_s(N - 1) the skin before step N (sfc of N - 1):
          the net longwave follows the skin between RRTMGP calls;
  rrtmgp  at a call (N - 1 = r), RRTMGP's own fluxes at the ground: its upwelling
          shortwave is alpha times its downwelling (it took the ground's albedo), and its
          upwelling longwave is that of a grey surface at the ground's skin with its
          emissivity, to the accuracy of RRTMGP's band-integrated Planck source.

Then: the skin moves, and the net longwave changes between two RRTMGP calls (the checks
above would otherwise pass on constants; on snow, the skin is held at the melting point
instead); the restart leg ran no RRTMGP call at its first
step (the held values came from the checkpoint) and read them without a note.

Standard library only.
"""

import math
import os
import re
import struct
import sys

SIGMA = 5.670374419e-8
FREQ = 3
STEPS = 7
ALBEDO = 0.2
EMISSIVITY = 0.9
T_MELT = 273.16


def read_plotfile(path):
    """(names, [boxes per level]) with each box (lo, (ni, nj, nk), {name: flat values})."""
    with open(os.path.join(path, "Header")) as f:
        lines = f.read().split("\n")
    nvar = int(lines[1])
    names = lines[2:2 + nvar]
    p = 2 + nvar + 2
    finest = int(lines[p])
    levels = []
    for lev in range(finest + 1):
        boxes = []
        with open(os.path.join(path, f"Level_{lev}", "Cell_H")) as f:
            ch = f.read()
        for name, off in re.findall(r"FabOnDisk: (\S+) (\d+)", ch):
            with open(os.path.join(path, f"Level_{lev}", name), "rb") as f:
                f.seek(int(off))
                head = b""
                while not head.endswith(b"\n"):
                    head += f.read(1)
                m = re.search(rb"\(\((-?\d+),(-?\d+),(-?\d+)\) \((-?\d+),(-?\d+),(-?\d+)\) \(\d+,\d+,\d+\)\) (\d+)", head)
                lo = [int(m.group(k)) for k in (1, 2, 3)]
                hi = [int(m.group(k)) for k in (4, 5, 6)]
                nc = int(m.group(7))
                n = [hi[d] - lo[d] + 1 for d in range(3)]
                little = b"(8 7 6 5 4 3 2 1)" in head or b"(4 3 2 1)" in head
                size = 8 if b"(8 7 6 5 4 3 2 1)" in head or b"(1 2 3 4 5 6 7 8)" in head else 4
                count = n[0] * n[1] * n[2]
                fmt = ("<" if little else ">") + ("d" if size == 8 else "f") * count
                data = {}
                for c in range(nc):
                    data[names[c]] = struct.unpack(fmt, f.read(size * count))
                boxes.append((lo, n, data))
        levels.append(boxes)
    return names, levels


def ground(path, name, k=None):
    """{(i, j): value} of field name: a 2D plotfile's slab, or the cells at height k."""
    _, levels = read_plotfile(path)
    out = {}
    for lo, n, data in levels[0]:
        vals = data[name]
        for kk in range(n[2]):
            if k is not None and lo[2] + kk != k:
                continue
            for j in range(n[1]):
                for i in range(n[0]):
                    out[(lo[0] + i, lo[1] + j)] = vals[(kk * n[1] + j) * n[0] + i]
    return out


class Checks:
    def __init__(self):
        self.failed = 0

    def __call__(self, name, ok, detail):
        print(("PASS " if ok else "FAIL ") + name + ": " + detail)
        if not ok:
            self.failed += 1


def worst(a, b, scale=None):
    """Largest |a - b| over the columns, relative to |b| when scale is None."""
    w = 0.0
    for key, ref in b.items():
        d = abs(a[key] - ref)
        if scale is None:
            d /= max(abs(ref), 1e-300)
        w = max(w, d)
    return w


def check_leg(run, leg, check, snow=False):
    d = os.path.join(run, leg)
    sfc = {n: os.path.join(d, f"sfc{n:05d}") for n in range(STEPS + 1)}
    t_s = {n: ground(sfc[n], "seb_t_sfc") for n in range(STEPS + 1)}
    lw_net_by_step = {}
    for n in range(1, STEPS + 1):
        r = FREQ * ((n - 1) // FREQ)
        rad = os.path.join(d, f"plt_rad_lev0_{r:05d}")
        sw_dn_r = ground(rad, "sw_flux_dn", k=0)
        lw_dn_r = ground(rad, "lw_flux_dn", k=0)
        sw_down = ground(sfc[n], "seb_sw_down")
        lw_down = ground(sfc[n], "seb_lw_down")
        check(f"{leg} held sw_down step {n}", worst(sw_down, sw_dn_r) == 0.0,
              f"equals RRTMGP's SW down of its step {r}; worst rel diff {worst(sw_down, sw_dn_r):.3e}")
        check(f"{leg} held lw_down step {n}", worst(lw_down, lw_dn_r) == 0.0,
              f"equals RRTMGP's LW down of its step {r}; worst rel diff {worst(lw_down, lw_dn_r):.3e}")

        alb = ground(sfc[n], "seb_albedo")
        eps = ground(sfc[n], "seb_emissivity")
        if snow:
            # The snow-covered albedo: well above the bare ground's
            check(f"{leg} albedo with snow step {n}",
                  all(v > ALBEDO + 0.1 for v in alb.values()),
                  f"smallest albedo {min(alb.values()):.4f} above {ALBEDO} + 0.1")
        else:
            check(f"{leg} albedo and emissivity step {n}",
                  all(abs(v - ALBEDO) < 1e-15 for v in alb.values()) and
                  all(abs(v - EMISSIVITY) < 1e-15 for v in eps.values()),
                  f"the deck's {ALBEDO} and {EMISSIVITY}")
        sw_net = ground(sfc[n], "seb_sw_net")
        lw_net = ground(sfc[n], "seb_lw_net")
        sw_ref = {c: (1.0 - alb[c]) * sw_down[c] for c in sw_down}
        lw_ref = {c: eps[c] * (lw_down[c] - SIGMA * t_s[n - 1][c] ** 4) for c in lw_down}
        check(f"{leg} sw_net step {n}", worst(sw_net, sw_ref) < 1e-13,
              f"(1 - alpha) SW_dn; worst rel diff {worst(sw_net, sw_ref):.3e}")
        check(f"{leg} lw_net step {n}", worst(lw_net, lw_ref, scale=1.0) < 1e-9,
              f"eps (LW_dn - sigma T_s(step {n - 1})^4); worst diff {worst(lw_net, lw_ref, scale=1.0):.3e} W/m^2")
        lw_net_by_step[n] = lw_net

        if n - 1 == r:
            sw_up_r = ground(rad, "sw_flux_up", k=0)
            lw_up_r = ground(rad, "lw_flux_up", k=0)
            sw_up_ref = {c: alb[c] * sw_dn_r[c] for c in sw_dn_r}
            check(f"{leg} RRTMGP albedo at its step {r}", worst(sw_up_r, sw_up_ref) < 1e-10,
                  f"RRTMGP's SW up = alpha SW_dn at the ground; worst rel diff {worst(sw_up_r, sw_up_ref):.3e}")
            # The grey surface's longwave up, eps sigma T_s^4 + (1 - eps) LW_dn, against
            # RRTMGP's: the same to within its band-integrated Planck source. RRTMGP's
            # defaults (T_s = erf.rad_t_sfc, eps = 0.98) would differ by several W/m^2.
            # The tolerance is 1e-3 of the emitted part: RRTMGP's bands end at 3250 cm^-1,
            # which leaves out 1.3e-4 of sigma T^4 at 300 K and 3.9e-4 at 330 K. RRTMGP's
            # defaults, or erf.rad_t_sfc where the skin has moved by a kelvin or more,
            # differ by several W/m^2.
            lw_up_ref = {c: eps[c] * SIGMA * t_s[n - 1][c] ** 4 + (1.0 - eps[c]) * lw_dn_r[c]
                         for c in lw_dn_r}
            w = max(abs(lw_up_r[c] - lw_up_ref[c]) / (eps[c] * SIGMA * t_s[n - 1][c] ** 4)
                    for c in lw_up_ref)
            check(f"{leg} RRTMGP skin and emissivity at its step {r}", w < 1e-3,
                  f"RRTMGP's LW up against eps sigma T_s^4 + (1 - eps) LW_dn; worst diff "
                  f"{w:.3e} of the emitted longwave")

    # Far enough that erf.rad_t_sfc in RRTMGP's place would fail the longwave check above
    dt_s = min(abs(t_s[FREQ][c] - t_s[0][c]) for c in t_s[0])
    check(f"{leg} skin moves", dt_s > 1.0, f"smallest |T_s(3) - T_s(0)| = {dt_s:.3e} K")
    if snow:
        # The melting snow holds the skin at the triple point after the first step, so the
        # net longwave does not change between calls; check the hold instead.
        w = max(abs(v - T_MELT) for n in range(1, STEPS + 1) for v in t_s[n].values())
        check(f"{leg} skin held at the melting point", w < 1e-9,
              f"largest |T_s - {T_MELT}| over steps 1..{STEPS} = {w:.3e} K")
    else:
        d_lw = worst(lw_net_by_step[3], lw_net_by_step[2], scale=1.0)
        check(f"{leg} net longwave between calls", d_lw > 1e-6,
              f"largest |LW_net(3) - LW_net(2)| = {d_lw:.3e} W/m^2 with the same held LW_dn")


def main():
    run = sys.argv[1] if len(sys.argv) > 1 else "."
    check = Checks()
    for leg in ("coupled", "wall"):
        check_leg(run, leg, check)
    check_leg(run, "snow", check, snow=True)

    restart = os.path.join(run, "restart")
    with open(os.path.join(restart, "restart.log")) as f:
        log = f.read()
    check("restart read the held values", "has no RRTMGP_Land_Down" not in log,
          "no note of a missing RRTMGP_Land_Down")
    check("restart made no RRTMGP call at step 4",
          not os.path.isdir(os.path.join(restart, "plt_rad_lev0_00004")),
          "no plt_rad_lev0_00004 in the restart leg")
    print(f"{check.failed} check(s) failed" if check.failed else "all checks passed")
    return 1 if check.failed else 0


if __name__ == "__main__":
    sys.exit(main())
