#!/usr/bin/env python3
"""Checker of TwoStream_SEBTerrainShading (see the README).

pair: the legs with (--on) and without (--off) the topographic inputs, after one step. The
      sweep and the state of step 1 are the same in both, so in every column

          seb_sw_net(on) - seb_sw_net(off) = (1 - seb_albedo) (surface_sw_flux_dn - unshaded_sw_flux_dn)

      the absorbed share of the change of the direct shortwave down that the correction
      writes, (F - 1) times the beam. --shadow: some columns are in the terrain's shadow
      (F = 0) and some face the sun (F > 1); --no-shadow: none is in shadow, and F is the
      incidence over the flat cosine (erf.slope_rad alone), below 1 in some columns and
      above it in others. Each column's factor is also the ridge's closed form to 1e-4
      (closed_form), and with --shadow the column at x = 175 m, which faces the sun, is in
      the cast shadow.

buildings: the pair with the immersed buildings of buildings.txt in both legs: on their
      footprint (seb_surface_heat_capacity = -999 in both legs, where the balance does not
      run: a footprint or water; the deck has no water) the net shortwave is 0 in
      both, in their shadow alone it does not change, whatever the terrain factor (the beam
      goes once), with some shadowed columns on the slope facing the sun (F > 1.05), and
      elsewhere the pair's relation holds.

held: one leg with RRTMGP every third step: in each of its --steps plotfiles,
      seb_sw_down = surface_sw_flux_dn (both held between RRTMGP calls).

pair --level 1: the pair on a refined level (the relation only; the closed form is level 0's).

rrtmgp: the same pair with RRTMGP (RRTMGP_SEBTerrainShading.i). The ground holds the
      corrected shortwave down: seb_sw_down(on) = surface_sw_flux_dn and
      seb_sw_down(off) = unshaded_sw_flux_dn in every column, with
      seb_sw_net = (1 - seb_albedo) seb_sw_down in both; some columns in the terrain's
      shadow and some with a factor above 1.05.
"""

import argparse
import math
import os
import sys

_here = os.path.dirname(os.path.abspath(__file__))
for d in (_here, os.path.join(_here, "..", "..", "..", "Exec", "Tools"), os.environ.get("ERF_TOOLS", "")):
    if d:
        sys.path.insert(0, d)
import erf_plotfile  # noqa: E402
import make_terrain  # noqa: E402

COS_ZENITH = 0.35   # the deck's erf.fixed_solar_zenith_angle
DX, NX = 50.0, 16   # the deck's cells along x (the sun is in +x, the east)


def closed_form(shading):
    """The direct factor of each column i along x, from the ridge's formula.

    As ERF forms it: the column's height is the mean of its two nodes (the ridge is the same
    along y), its slope the central difference of those heights (periodic), the incidence on
    the unit normal, I = max(0, (mu - h_x sin z) / sqrt(1 + h_x^2)), and, with shading, 0
    where the heights interpolated along the ray toward the sun rise above it within
    erf.shadlen (2000 m).
    """
    hc = [0.5 * (make_terrain.height(DX * i) + make_terrain.height(DX * (i + 1))) for i in range(NX)]
    sin_z = math.sqrt(1.0 - COS_ZENITH ** 2)
    out = []
    for i in range(NX):
        hx = (hc[(i + 1) % NX] - hc[(i - 1) % NX]) / (2.0 * DX)
        f = max(0.0, (COS_ZENITH - hx * sin_z) / math.sqrt(1.0 + hx * hx)) / COS_ZENITH
        if shading:
            r = 0.05
            while r * DX <= 2000.0:
                x = i + r
                k = math.floor(x)
                w = x - k
                ground = (1.0 - w) * hc[k % NX] + w * hc[(k + 1) % NX]
                if ground > hc[i] + r * DX * COS_ZENITH / sin_z:
                    f = 0.0
                    break
                r += 0.05
        out.append(f)
    return out


def columns(d, n, fields, level=0):
    """The named 2D fields of plotfile n in d, per column (i, j) of the level's grids."""
    pf = os.path.join(d, "plt2d%05d" % n)
    hdr, data = erf_plotfile.read_fields(pf, list(fields), level=level)
    lo = hdr["domains"][level][0]
    out = {}
    for blo, bhi in erf_plotfile.level_boxes(pf, level):
        for i in range(blo[0], bhi[0] + 1):
            for j in range(blo[1], bhi[1] + 1):
                out[(i, j)] = {f: data[f][i - lo[0]][j - lo[1]][0] for f in fields}
    return out


def check_pair(a, errors):
    base = ("seb_sw_net", "seb_albedo")
    topo = ("topographic_shadow", "surface_direct_factor", "terrain_incidence",
            "unshaded_sw_flux_dn", "surface_sw_flux_dn")
    on, off = columns(a.on, 1, base + topo, a.level), columns(a.off, 1, base, a.level)
    if not on or set(on) != set(off):
        errors.append(f"pair: level {a.level} has {len(on)} columns with the inputs and "
                      f"{len(off)} without, on different grids")
        return
    worst, shadowed, factors = 0.0, 0, []
    for ij, v in on.items():
        w = off[ij]
        if v["seb_albedo"] != w["seb_albedo"]:
            errors.append(f"column {ij}: the albedos differ, {v['seb_albedo']!r} and {w['seb_albedo']!r}")
            continue
        want = (1.0 - v["seb_albedo"]) * (v["surface_sw_flux_dn"] - v["unshaded_sw_flux_dn"])
        got = v["seb_sw_net"] - w["seb_sw_net"]
        err = abs(got - want)
        worst = max(worst, err)
        if err > a.tol:
            errors.append(f"column {ij}: net shortwave changed by {got!r} W/m^2, the correction "
                          f"by {want!r} (factor {v['surface_direct_factor']!r})")
        f = v["surface_direct_factor"]
        factors.append(f)
        shadowed += v["topographic_shadow"] > 0.5
        if not a.shadow:
            want_f = v["terrain_incidence"] / COS_ZENITH
            if abs(f - want_f) > 1.0e-12 * max(1.0, abs(want_f)):
                errors.append(f"column {ij}: factor {f!r}, incidence over the flat cosine {want_f!r}")
    # ERF samples each terrain node 1 mm inside the file's interval (ProblemBase's custom
    # terrain reader), which moves the factor beside the crest by 2e-5.
    want_f, flat_f = closed_form(a.shadow), closed_form(False)
    # On a refined level the ray also crosses the coarse level's heights: the closed form is
    # level 0's only.
    for (i, j), v in (on.items() if a.level == 0 else ()):
        f = v["surface_direct_factor"]
        if abs(f - want_f[i]) > 1.0e-4 * max(1.0, want_f[i]):
            errors.append(f"column {(i, j)}: factor {f!r}, the ridge's closed form {want_f[i]!r}")
        # A cast shadow on ground that faces the sun must be flagged as one.
        if a.shadow and flat_f[i] > 0.0 and (v["topographic_shadow"] > 0.5) != (want_f[i] == 0.0):
            errors.append(f"column {(i, j)}: shadow flag {v['topographic_shadow']!r}, the closed "
                          f"form's factor {want_f[i]!r} (unshaded {flat_f[i]!r})")
    lo, hi = min(factors), max(factors)
    if a.shadow:
        if shadowed == 0 or not lo == 0.0 or not hi > 1.05:
            errors.append(f"pair: {shadowed} columns in the shadow, factors {lo!r} ... {hi!r}: the "
                          "test needs a shadow (0) and a slope facing the sun (> 1.05)")
    else:
        if not (lo < 0.95 and hi > 1.05):
            errors.append(f"pair: factors {lo!r} ... {hi!r}: the test needs slopes on both sides of 1")
    print(f"pair (level {a.level}): {len(on)} columns, {shadowed} in the terrain's shadow; direct factor "
          f"{lo:.6f} ... {hi:.6f}; worst difference {worst:.3e} W/m^2")


def check_rrtmgp(a, errors):
    base = ("seb_sw_net", "seb_sw_down", "seb_albedo")
    topo = ("topographic_shadow", "surface_direct_factor", "unshaded_sw_flux_dn", "surface_sw_flux_dn")
    on, off = columns(a.on, 1, base + topo), columns(a.off, 1, base)
    worst, shadowed, factors = 0.0, 0, []

    def close(x, y, what, ij):
        nonlocal worst
        err = abs(x - y)
        worst = max(worst, err)
        if err > a.tol:
            errors.append(f"column {ij}: {what}: {x!r} and {y!r}")

    for ij, v in on.items():
        w = off[ij]
        close(v["seb_sw_down"], v["surface_sw_flux_dn"], "seb_sw_down(on), surface_sw_flux_dn", ij)
        close(w["seb_sw_down"], v["unshaded_sw_flux_dn"], "seb_sw_down(off), unshaded_sw_flux_dn", ij)
        for leg, x in (("on", v), ("off", w)):
            close(x["seb_sw_net"], (1.0 - x["seb_albedo"]) * x["seb_sw_down"], f"seb_sw_net({leg})", ij)
        factors.append(v["surface_direct_factor"])
        shadowed += v["topographic_shadow"] > 0.5
    lo, hi = min(factors), max(factors)
    if shadowed == 0 or not lo == 0.0 or not hi > 1.05:
        errors.append(f"rrtmgp: {shadowed} columns in the shadow, factors {lo!r} ... {hi!r}: the "
                      "test needs a shadow (0) and a slope facing the sun (> 1.05)")
    print(f"rrtmgp: {len(on)} columns, {shadowed} in the terrain's shadow; direct factor "
          f"{lo:.6f} ... {hi:.6f}; worst difference {worst:.3e} W/m^2")


def check_buildings(a, errors):
    """Both legs with the immersed buildings of buildings.txt (erf.ibseb.two_stream_buildings).
    Under a building (its footprint: seb_surface_heat_capacity is -999 where the balance does not
    run, a footprint or water, and the deck has no water) the net shortwave
    is 0 in both legs, whatever the terrain factor. In the shadow on the ground
    (ibseb_ground_shadow) the beam is gone in both legs, so the net shortwave does not change,
    whatever the terrain factor: the beam goes once. Elsewhere the relation of pair holds.
    The deck's sky scatters nothing, so a shadowed column also takes 0: the footprint is told
    apart by the heat capacity, not by the shortwave."""
    base = ("seb_sw_net", "seb_albedo", "ibseb_ground_shadow", "seb_surface_heat_capacity")
    topo = ("surface_direct_factor", "unshaded_sw_flux_dn", "surface_sw_flux_dn")
    on, off = columns(a.on, 1, base + topo), columns(a.off, 1, base)
    worst, under, shaded_on_slope, shaded_facing_sun, footprint, footprint_on_slope = 0.0, 0, 0, 0, 0, 0
    for ij, v in on.items():
        w = off[ij]
        got = v["seb_sw_net"] - w["seb_sw_net"]
        on_foot = v["seb_surface_heat_capacity"] == -999.0
        if on_foot != (w["seb_surface_heat_capacity"] == -999.0):
            errors.append(f"column {ij}: a footprint in one leg only")
            continue
        if on_foot:
            footprint += 1
            footprint_on_slope += abs(v["surface_direct_factor"] - 1.0) > 0.05
            if v["seb_sw_net"] != 0.0 or w["seb_sw_net"] != 0.0:
                errors.append(f"column {ij}: a footprint takes {v['seb_sw_net']!r} and "
                              f"{w['seb_sw_net']!r} W/m^2 of shortwave, expected 0")
            continue
        if v["ibseb_ground_shadow"] > 0.5:
            under += 1
            shaded_on_slope += abs(v["surface_direct_factor"] - 1.0) > 0.05
            # Lit by the terrain correction, beyond the terrain's shadow: only a building
            # shades it.
            shaded_facing_sun += v["surface_direct_factor"] > 1.05
            want = 0.0
        else:
            want = (1.0 - v["seb_albedo"]) * (v["surface_sw_flux_dn"] - v["unshaded_sw_flux_dn"])
        err = abs(got - want)
        worst = max(worst, err)
        if err > a.tol:
            errors.append(f"column {ij}: net shortwave changed by {got!r} W/m^2, expected {want!r} "
                          f"(building shadow {v['ibseb_ground_shadow']!r}, factor "
                          f"{v['surface_direct_factor']!r})")
    if footprint_on_slope == 0:
        errors.append(f"buildings: {footprint} columns under the buildings, none where the "
                      "terrain factor differs from 1: the test needs some")
    if shaded_facing_sun == 0:
        errors.append(f"buildings: {under} columns only in the shadow, none on the slope facing "
                      "the sun (factor above 1.05): the test needs some")
    print(f"buildings: {len(on)} columns, {footprint} under the buildings ({footprint_on_slope} "
          f"where the terrain factor is not 1), {under} only in their shadow ({shaded_on_slope} "
          f"where it is not 1, {shaded_facing_sun} on the slope facing the sun); worst difference "
          f"{worst:.3e} W/m^2")


def check_held(a, errors):
    """RRTMGP every few steps: in every plotfile the ground holds the corrected shortwave
    down of the last RRTMGP call (the correction's diagnostic is held as well)."""
    worst = 0.0
    for n in range(1, a.steps + 1):
        for ij, v in columns(a.on, n, ("seb_sw_down", "surface_sw_flux_dn", "unshaded_sw_flux_dn")).items():
            err = abs(v["seb_sw_down"] - v["surface_sw_flux_dn"])
            worst = max(worst, err)
            if err > a.tol:
                errors.append(f"step {n}, column {ij}: seb_sw_down {v['seb_sw_down']!r}, "
                              f"surface_sw_flux_dn {v['surface_sw_flux_dn']!r}")
    print(f"held: {a.steps} plotfiles; worst difference {worst:.3e} W/m^2")


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("mode", choices=["pair", "rrtmgp", "held", "buildings"])
    p.add_argument("--on", required=True)
    p.add_argument("--off")
    p.add_argument("--level", type=int, default=0)
    p.add_argument("--steps", type=int, default=1)
    g = p.add_mutually_exclusive_group(required=False)
    g.add_argument("--shadow", dest="shadow", action="store_true")
    g.add_argument("--no-shadow", dest="shadow", action="store_false")
    p.set_defaults(shadow=None)
    p.add_argument("--tol", type=float, default=1.0e-9, help="W/m^2")
    a = p.parse_args()
    errors = []
    if a.mode == "pair":
        if a.shadow is None:
            p.error("pair needs --shadow or --no-shadow")
        check_pair(a, errors)
    elif a.mode == "rrtmgp":
        check_rrtmgp(a, errors)
    elif a.mode == "buildings":
        check_buildings(a, errors)
    else:
        check_held(a, errors)
    for e in errors:
        print("FAIL:", e)
    sys.exit(1 if errors else 0)


if __name__ == "__main__":
    main()
