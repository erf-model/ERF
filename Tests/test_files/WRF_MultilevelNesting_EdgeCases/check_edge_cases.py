#!/usr/bin/env python3
"""Verify plotfile extents, analytical vertical/terrain identities, multi-parent
global placement, narrow-gap box containment, and delayed coincident activation
for WRF_MultilevelNesting_EdgeCases.
"""

import argparse
from pathlib import Path
import sys
import netCDF4 as nc
import numpy as np


Z_TOP = 6000.0


def read_level_cubes(plotfile, level, reader_dir):
    sys.path.insert(0, str(reader_dir))
    from erf_plotfile import _read_cell_h, _read_fab  # noqa: E402

    header = (plotfile / "Header").read_text().splitlines()
    ncomp_hdr = int(header[1])
    names = header[2 : 2 + ncomp_hdr]
    lev_dir = plotfile / f"Level_{level}"
    if not lev_dir.exists():
        raise AssertionError(f"{plotfile}: missing Level_{level}")
    ncomp, _, boxes, fabs = _read_cell_h(str(lev_dir))
    entries = []
    for (lo, hi), (fname, offset) in zip(boxes, fabs):
        flo, fhi, data = _read_fab(str(lev_dir / fname), offset, ncomp)
        arr = np.asarray(data, dtype=np.float64)
        if not np.all(np.isfinite(arr)):
            raise AssertionError(f"{plotfile} Level_{level} box {lo}..{hi}: non-finite values")
        nx, ny, nz = [fhi[d] - flo[d] + 1 for d in range(3)]
        cube = arr.reshape((ncomp, nz, ny, nx))
        entries.append((lo, hi, flo, fhi, cube))
    return names, entries


def check_vertical_extents(run_dir, reader_dir, expected_k_ranges, plotfile_name="plt00001"):
    pf = run_dir / plotfile_name
    for lev, (eklo, ekhi) in enumerate(expected_k_ranges):
        names, entries = read_level_cubes(pf, lev, reader_dir)
        klo = min(lo[2] for lo, _, _, _, _ in entries)
        khi = max(hi[2] for _, hi, _, _, _ in entries)
        if (klo, khi) != (eklo, ekhi):
            raise AssertionError(
                f"{pf} Level_{lev}: k extent ({klo}..{khi}) != expected ({eklo}..{ekhi})"
            )
        idx_z = names.index("z_phys")
        for lo, hi, flo, _, cube in entries:
            z_box = cube[
                idx_z,
                lo[2] - flo[2] : hi[2] - flo[2] + 1,
                lo[1] - flo[1] : hi[1] - flo[1] + 1,
                lo[0] - flo[0] : hi[0] - flo[0] + 1,
            ]
            dz = np.diff(z_box, axis=0)
            if dz.size > 0 and np.min(dz) <= 0.0:
                raise AssertionError(
                    f"{pf} Level_{lev} box {lo}..{hi}: non-positive dz min={np.min(dz)}"
                )
            # Top cell center must stay strictly below Z_TOP and bottom above 0
            if np.min(z_box) <= 0.0 or np.max(z_box) >= Z_TOP:
                raise AssertionError(
                    f"{pf} Level_{lev} box {lo}..{hi}: z_phys out of (0, {Z_TOP}): "
                    f"[{np.min(z_box)}, {np.max(z_box)}]"
                )
    # Analytical check on Level 2 cell-center z_phys spacing for uniform-slope full column
    if len(expected_k_ranges) == 3 and expected_k_ranges[2][0] == 0:
        names, entries = read_level_cubes(pf, 2, reader_dir)
        idx_z = names.index("z_phys")
        nz2 = expected_k_ranges[2][1] - expected_k_ranges[2][0] + 1
        # Check mean vertical spacing matches (Z_TOP - z_sfc_mean) / nz2
        lo, hi, flo, _, cube = entries[0]
        z_col = cube[idx_z, lo[2] - flo[2] : hi[2] - flo[2] + 1, 0, 0]
        # Linear vertical coordinate in uniform-fraction wrfinput -> monotone & close to uniform dz
        dz = np.diff(z_col)
        expected_dz = (Z_TOP - 120.0) / nz2
        if abs(float(np.mean(dz)) - expected_dz) > 15.0:
            raise AssertionError(
                f"{pf} Level_2: mean dz={np.mean(dz):.2f} m far from expected ~{expected_dz:.2f} m"
            )
    print(f"vertical check ({run_dir.name}): PASSED k-extents={expected_k_ranges}")


def check_multiparent(run_dir, reader_dir, expected_l2_footprints, expected_lnd_files):
    pf = run_dir / "plt00002"
    names, entries = read_level_cubes(pf, 2, reader_dir)
    idx_theta = names.index("theta")
    found = {}
    for lo, hi, flo, _, cube in entries:
        matched = None
        for label, (x0, y0, x1, y1) in expected_l2_footprints.items():
            if lo[0] >= x0 and hi[0] <= x1 and lo[1] >= y0 and hi[1] <= y1:
                matched = label
                break
        if matched is None:
            raise AssertionError(f"{pf} Level_2 box {lo}..{hi} outside expected footprints {expected_l2_footprints}")
        th_k0 = cube[
            idx_theta,
            0 - flo[2],
            lo[1] - flo[1] : hi[1] - flo[1] + 1,
            lo[0] - flo[0] : hi[0] - flo[0] + 1,
        ]
        found.setdefault(matched, []).append(float(np.mean(th_k0)))

    if set(found.keys()) != set(expected_l2_footprints.keys()):
        raise AssertionError(f"{pf} Level_2: missing expected children: found={list(found.keys())}")

    if "d04" in found and "d05" in found:
        th4 = float(np.mean(found["d04"]))
        th5 = float(np.mean(found["d05"]))
        if th5 - th4 < 12.0:
            raise AssertionError(f"{pf} Level_2: d04/d05 theta not distinct ({th4:.2f} vs {th5:.2f} K)")

    lnd0 = run_dir / "lnd00000"
    for fname, (ex_nx, ex_ny, ex_tsk, ex_smois) in expected_lnd_files.items():
        p = lnd0 / fname
        if not p.exists():
            raise AssertionError(f"Missing land file {p}")
        with nc.Dataset(p) as ds:
            nx, ny = len(ds.dimensions["NX"]), len(ds.dimensions["NY"])
            if (nx, ny) != (ex_nx, ex_ny):
                raise AssertionError(f"{p}: dims ({nx},{ny}) != ({ex_nx},{ex_ny})")
            tsk = float(np.mean(ds.variables["TSK"][:]))
            smois = float(np.mean(ds.variables["SMOIS"][:]))
            if abs(tsk - ex_tsk) > 0.1 or abs(smois - ex_smois) > 0.01:
                raise AssertionError(
                    f"{p}: TSK={tsk:.2f} (exp {ex_tsk}), SMOIS={smois:.3f} (exp {ex_smois})"
                )
    print(f"multiparent check ({run_dir.name}): PASSED footprints={list(found.keys())}")


def check_narrow_gap(run_dir, reader_dir):
    pf = run_dir / "plt00002"
    names, entries = read_level_cubes(pf, 1, reader_dir)
    idx_theta = names.index("theta")
    # d02: (2..13, 2..13), gap: (14..15, 2..13), d03: (16..27, 2..13)
    nest_cells = {0: 0, 1: 0}
    nest_theta = {0: [], 1: []}
    for lo, hi, flo, _, cube in entries:
        in0 = (lo[0] >= 2 and hi[0] <= 13 and lo[1] >= 2 and hi[1] <= 13)
        in1 = (lo[0] >= 16 and hi[0] <= 27 and lo[1] >= 2 and hi[1] <= 13)
        if not (in0 ^ in1):
            raise AssertionError(
                f"{pf} Level_1 box {lo}..{hi} spans gap (14..15) or lies outside d02/d03!"
            )
        nid = 0 if in0 else 1
        nest_cells[nid] += (hi[0] - lo[0] + 1) * (hi[1] - lo[1] + 1) * (hi[2] - lo[2] + 1)
        nest_theta[nid].append(float(np.mean(cube[idx_theta, 0 - flo[2], :, :])))

    for nid in (0, 1):
        if nest_cells[nid] != 12 * 12 * 12:
            raise AssertionError(f"{pf} Level_1 nest {nid}: cell count {nest_cells[nid]} != 1728")
    th0, th1 = float(np.mean(nest_theta[0])), float(np.mean(nest_theta[1]))
    if th1 - th0 < 8.0:
        raise AssertionError(f"{pf} Level_1 narrow gap theta not distinct ({th0:.2f} vs {th1:.2f})")

    with nc.Dataset(run_dir / "lnd00000" / "Level_1_0.nc") as d0, nc.Dataset(
        run_dir / "lnd00000" / "Level_1_1.nc"
    ) as d1:
        s0 = float(np.mean(d0.variables["SMOIS"][:]))
        s1 = float(np.mean(d1.variables["SMOIS"][:]))
        if abs(s0 - 0.32) > 0.01 or abs(s1 - 0.16) > 0.01:
            raise AssertionError(f"{run_dir}: narrow gap SMOIS mismatch ({s0:.3f}, {s1:.3f})")
    print(f"narrow_gap check ({run_dir.name}): PASSED boxes={len(entries)}, theta=({th0:.2f}, {th1:.2f} K)")


def check_delayed_coincident(run_dir, reader_dir):
    # At step 0 (t=0) level 1 must NOT exist yet; by step 4 (t=20s) level 1 MUST exist with both nests.
    if (run_dir / "plt00000" / "Level_1").exists():
        raise AssertionError(f"{run_dir}/plt00000 should not have Level_1 before t=10 s")
    pf = run_dir / "plt00004"
    names, entries = read_level_cubes(pf, 1, reader_dir)
    idx_theta = names.index("theta")
    nest_cells = {0: 0, 1: 0}
    nest_theta = {0: [], 1: []}
    for lo, hi, flo, _, cube in entries:
        in0 = (lo[0] >= 2 and hi[0] <= 13 and lo[1] >= 2 and hi[1] <= 13)
        in1 = (lo[0] >= 18 and hi[0] <= 29 and lo[1] >= 18 and hi[1] <= 29)
        if not (in0 ^ in1):
            raise AssertionError(f"{pf} Level_1 box {lo}..{hi} outside delayed sibling nests")
        nid = 0 if in0 else 1
        nest_cells[nid] += (hi[0] - lo[0] + 1) * (hi[1] - lo[1] + 1) * (hi[2] - lo[2] + 1)
        nest_theta[nid].append(float(np.mean(cube[idx_theta, 0 - flo[2], :, :])))
    for nid in (0, 1):
        if nest_cells[nid] != 12 * 12 * 12:
            raise AssertionError(f"{pf} Level_1 delayed nest {nid}: cell count {nest_cells[nid]} != 1728")
    for fname in ("Level_0.nc", "Level_1_0.nc", "Level_1_1.nc"):
        if not (run_dir / "lnd00000" / fname).exists():
            raise AssertionError(f"{run_dir}/lnd00000/{fname} missing after delayed coincident activation")
    print(f"delayed_coincident check ({run_dir.name}): PASSED (L1 activated cleanly at t=10 s)")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case", required=True, choices=[
        "vert_2x2", "vert_2x1", "vert_1x2", "vert_1x1", "vert_cropped_2x2",
        "multiparent_both", "multiparent_both_reordered",
        "multiparent_single_under_second", "two_children_one_parent",
        "narrow_gap", "delayed_coincident",
    ])
    parser.add_argument("--run-dir", type=Path, required=True)
    parser.add_argument("--reader-dir", type=Path, required=True)
    args = parser.parse_args()

    if args.case == "vert_2x2":
        check_vertical_extents(args.run_dir, args.reader_dir, [(0, 11), (0, 23), (0, 47)])
    elif args.case == "vert_2x1":
        check_vertical_extents(args.run_dir, args.reader_dir, [(0, 11), (0, 23), (0, 23)])
    elif args.case == "vert_1x2":
        check_vertical_extents(args.run_dir, args.reader_dir, [(0, 11), (0, 11), (0, 23)])
    elif args.case == "vert_1x1":
        check_vertical_extents(args.run_dir, args.reader_dir, [(0, 11), (0, 11), (0, 11)])
    elif args.case == "vert_cropped_2x2":
        check_vertical_extents(args.run_dir, args.reader_dir, [(0, 11), (0, 23), (4, 19)])
    elif args.case == "multiparent_both":
        check_multiparent(
            args.run_dir, args.reader_dir,
            {"d04": (8, 8, 15, 15), "d05": (40, 40, 47, 47)},
            {"Level_2_0.nc": (8, 8, 288.0, 0.35), "Level_2_1.nc": (8, 8, 309.0, 0.14)},
        )
    elif args.case == "multiparent_both_reordered":
        check_multiparent(
            args.run_dir, args.reader_dir,
            {"d04": (8, 8, 15, 15), "d05": (40, 40, 47, 47)},
            {"Level_2_0.nc": (8, 8, 309.0, 0.14), "Level_2_1.nc": (8, 8, 288.0, 0.35)},
        )
    elif args.case == "multiparent_single_under_second":
        check_multiparent(
            args.run_dir, args.reader_dir,
            {"d05": (40, 40, 47, 47)},
            {"Level_2.nc": (8, 8, 309.0, 0.14)},
        )
    elif args.case == "two_children_one_parent":
        check_multiparent(
            args.run_dir, args.reader_dir,
            {"d04": (8, 8, 15, 15), "d04b": (18, 18, 21, 21)},
            {"Level_2_0.nc": (8, 8, 288.0, 0.35), "Level_2_1.nc": (4, 4, 293.0, 0.26)},
        )
    elif args.case == "narrow_gap":
        check_narrow_gap(args.run_dir, args.reader_dir)
    elif args.case == "delayed_coincident":
        check_delayed_coincident(args.run_dir, args.reader_dir)


if __name__ == "__main__":
    main()
