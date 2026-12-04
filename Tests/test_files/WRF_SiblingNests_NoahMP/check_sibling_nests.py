#!/usr/bin/env python3
"""Verify cold-start, checkpoint/restart parity, and per-nest state isolation
for two disjoint sibling WRF nests on AMR level 1 with ERF + Noah-MP.
"""

import argparse
from pathlib import Path
import sys
import netCDF4 as nc
import numpy as np


Z_TOP = 6000.0
NZ = 12

NEST_SPECS = {
    0: {
        "name": "d02",
        "nx": 12,
        "ny": 12,
        "lo": (2, 2),
        "hi": (13, 13),
        "h0": 105.0,
        "hx": 2.0,
        "hy": 1.0,
        "tsk": 290.0,
        "tslb": np.array([289.0, 287.5, 286.0, 284.5], dtype=np.float64),
        "smois": 0.32,
        "vegfra": 75.0,
    },
    1: {
        "name": "d03",
        "nx": 12,
        "ny": 12,
        "lo": (18, 18),
        "hi": (29, 29),
        "h0": 320.0,
        "hx": 3.0,
        "hy": 2.0,
        "tsk": 306.0,
        "tslb": np.array([304.0, 301.0, 298.5, 296.5], dtype=np.float64),
        "smois": 0.16,
        "vegfra": 5.0,
    },
}


def check_all_vars_finite(ds, label):
    for vname, var in ds.variables.items():
        arr = np.asarray(var[:])
        if np.issubdtype(arr.dtype, np.floating) and not np.all(np.isfinite(arr)):
            raise AssertionError(f"{label}: variable {vname} contains non-finite values")


def check_lnd_file(path, expected_nx, expected_ny, spec=None):
    if not path.exists():
        raise AssertionError(f"Expected land file missing: {path}")
    with nc.Dataset(path) as ds:
        nx = len(ds.dimensions["NX"])
        ny = len(ds.dimensions["NY"])
        if (nx, ny) != (expected_nx, expected_ny):
            raise AssertionError(
                f"{path}: dims (NX={nx}, NY={ny}) != expected ({expected_nx}, {expected_ny})"
            )
        check_all_vars_finite(ds, str(path))

        if spec is not None:
            # NetCDF dims are (NY, NX) for 2D and (NY, NSOIL, NX) for 3D in C order
            ii = np.arange(expected_nx, dtype=np.float64)[None, :] + 0.5
            jj = np.arange(expected_ny, dtype=np.float64)[:, None] + 0.5
            expected_hgt = spec["h0"] + spec["hx"] * ii + spec["hy"] * jj
            terrain = np.asarray(ds.variables["TERRAIN"][:], dtype=np.float64)
            err_hgt = np.max(np.abs(terrain - expected_hgt))
            if err_hgt > 1.0e-3:
                raise AssertionError(
                    f"{path}: TERRAIN max abs err {err_hgt:.6g} m > 1e-3 m "
                    f"(min={terrain.min():.3f}, max={terrain.max():.3f})"
                )

            tsk = np.asarray(ds.variables["TSK"][:], dtype=np.float64)
            if np.max(np.abs(tsk - spec["tsk"])) > 1.0e-3:
                raise AssertionError(
                    f"{path}: TSK in [{tsk.min():.4f}, {tsk.max():.4f}] != expected {spec['tsk']}"
                )

            tslb = np.asarray(ds.variables["TSLB"][:], dtype=np.float64)  # (NY, NSOIL, NX)
            expected_tslb = spec["tslb"][None, :, None]
            if np.max(np.abs(tslb - expected_tslb)) > 1.0e-2:
                raise AssertionError(
                    f"{path}: TSLB max abs err {np.max(np.abs(tslb - expected_tslb)):.6g} K > 1e-2 K"
                )

            smois = np.asarray(ds.variables["SMOIS"][:], dtype=np.float64)
            if np.max(np.abs(smois - spec["smois"])) > 1.0e-3:
                raise AssertionError(
                    f"{path}: SMOIS in [{smois.min():.4f}, {smois.max():.4f}] != expected {spec['smois']}"
                )

            vegfra = np.asarray(ds.variables["VEGFRA"][:], dtype=np.float64)
            if np.max(np.abs(vegfra - spec["vegfra"])) > 1.0e-2:
                raise AssertionError(
                    f"{path}: VEGFRA in [{vegfra.min():.4f}, {vegfra.max():.4f}] != expected {spec['vegfra']}"
                )


def parse_manifest(rst_dir):
    manifest_path = rst_dir / "Manifest"
    if not manifest_path.exists():
        raise AssertionError(f"Missing Noah-MP restart Manifest: {manifest_path}")
    lines = [ln.strip() for ln in manifest_path.read_text().splitlines() if ln.strip()]
    if not lines or lines[0] != "NOAHMP_RESTART_MANIFEST_V1":
        raise AssertionError(f"Bad Manifest header in {manifest_path}: {lines[:1]}")
    entries = {}
    for ln in lines[2:]:
        parts = ln.split()
        if parts[0] != "NEST" or len(parts) != 16:
            raise AssertionError(f"Malformed Manifest row in {manifest_path}: {ln}")
        lev = int(parts[1])
        slot = int(parts[2])
        fname = parts[3]
        fp = (int(parts[4]), int(parts[5]), int(parts[6]), int(parts[7]))
        nx, ny = int(parts[8]), int(parts[9])
        grid_id = int(parts[10])
        ancestry = parts[11]
        entries[(lev, fp)] = {
            "level": lev,
            "slot": slot,
            "file": fname,
            "fp": fp,
            "nx": nx,
            "ny": ny,
            "grid_id": grid_id,
            "ancestry": ancestry,
        }
    return entries


def check_restart_dir_valid(rst_dir, reordered=False):
    if (rst_dir / "Level_1.nc").exists():
        raise AssertionError(f"{rst_dir}/Level_1.nc should not exist for sibling nests")
    manifest = parse_manifest(rst_dir)
    expected_entries = {
        (0, (0, 0, 15, 15)): (16, 16, 1, "1"),
        (1, (2, 2, 13, 13)): (12, 12, 2, "1->2"),
        (1, (18, 18, 29, 29)): (12, 12, 3, "1->3"),
    }
    if set(manifest.keys()) != set(expected_entries.keys()):
        raise AssertionError(
            f"{rst_dir}/Manifest keys {sorted(manifest.keys())} != {sorted(expected_entries.keys())}"
        )
    for key, (ex_nx, ex_ny, ex_gid, ex_anc) in expected_entries.items():
        ent = manifest[key]
        if (ent["nx"], ent["ny"], ent["grid_id"], ent["ancestry"]) != (ex_nx, ex_ny, ex_gid, ex_anc):
            raise AssertionError(f"{rst_dir}/Manifest entry mismatch for {key}: {ent}")
        p = rst_dir / ent["file"]
        if not p.exists():
            raise AssertionError(f"Expected Noah-MP restart file missing: {p}")
        with nc.Dataset(p) as ds:
            nx = len(ds.dimensions["NX"])
            ny = len(ds.dimensions["NY"])
            if (nx, ny) != (ex_nx, ex_ny):
                raise AssertionError(
                    f"{p}: dims (NX={nx}, NY={ny}) != expected ({ex_nx}, {ex_ny})"
                )
            check_all_vars_finite(ds, str(p))

    d02_file = manifest[(1, (2, 2, 13, 13))]["file"]
    d03_file = manifest[(1, (18, 18, 29, 29))]["file"]
    if reordered:
        if d03_file != "Level_1_0.nc" or d02_file != "Level_1_1.nc":
            raise AssertionError(
                f"{rst_dir}: expected reordered files d03->Level_1_0.nc, d02->Level_1_1.nc; "
                f"got d03->{d03_file}, d02->{d02_file}"
            )

    with nc.Dataset(rst_dir / d02_file) as ds0, nc.Dataset(rst_dir / d03_file) as ds1:
        tsk0 = float(np.mean(ds0.variables["TSK"][:]))
        tsk1 = float(np.mean(ds1.variables["TSK"][:]))
        smois0 = float(np.mean(ds0.variables["SMOIS"][:]))
        smois1 = float(np.mean(ds1.variables["SMOIS"][:]))
        if tsk1 - tsk0 < 5.0:
            raise AssertionError(
                f"{rst_dir}: sibling nest TSK not distinct (d02={tsk0:.3f} K, d03={tsk1:.3f} K)"
            )
        if abs(smois0 - 0.32) > 0.03 or abs(smois1 - 0.16) > 0.03:
            raise AssertionError(
                f"{rst_dir}: per-footprint SMOIS mismatch (d02={smois0:.4f} vs ~0.32, "
                f"d03={smois1:.4f} vs ~0.16)"
            )
    return manifest


def check_plotfile(plotfile, reader_dir, avg_faces):
    sys.path.insert(0, str(reader_dir))
    from erf_plotfile import _read_cell_h, _read_fab  # noqa: E402

    header = (plotfile / "Header").read_text().splitlines()
    ncomp_hdr = int(header[1])
    names = header[2 : 2 + ncomp_hdr]
    for req in ("theta", "z_phys", "density", "temp"):
        if req not in names:
            raise AssertionError(f"{plotfile}: missing variable '{req}' in {names}")
    idx_theta = names.index("theta")
    idx_zphys = names.index("z_phys")

    # Level 0 check
    lev0_dir = plotfile / "Level_0"
    ncomp0, _, boxes0, fabs0 = _read_cell_h(str(lev0_dir))
    if len(boxes0) < 2:
        raise AssertionError(f"{plotfile} Level_0: expected >= 2 boxes, got {len(boxes0)}")
    l0_cells = 0
    for (lo, hi), (filename, offset) in zip(boxes0, fabs0):
        flo, fhi, data = _read_fab(str(lev0_dir / filename), offset, ncomp0)
        arr = np.asarray(data, dtype=np.float64)
        if not np.all(np.isfinite(arr)):
            raise AssertionError(f"{plotfile} Level_0 box {lo}..{hi}: non-finite values")
        l0_cells += (hi[0] - lo[0] + 1) * (hi[1] - lo[1] + 1) * (hi[2] - lo[2] + 1)
    if l0_cells != 16 * 16 * NZ:
        raise AssertionError(f"{plotfile} Level_0: cell count {l0_cells} != {16 * 16 * NZ}")

    # Level 1 check: both disjoint sibling nests with multiple boxes each
    lev1_dir = plotfile / "Level_1"
    ncomp1, _, boxes1, fabs1 = _read_cell_h(str(lev1_dir))
    nest_boxes = {0: 0, 1: 0}
    nest_cells = {0: 0, 1: 0}
    nest_theta_k0 = {0: [], 1: []}
    nest_z_err_max = {0: 0.0, 1: 0.0}

    # When avg_grid_faces_to_nodes = false, ERF builds level 1's shared 1D
    # zlevels_stag from the mean wrfinput column depth across both nests
    # (mean z_sfc = 0.5*(123 + 350) = 236.5 m -> dz0 = (Z_TOP - 236.5)/NZ),
    # then applies BTF: z(k=1) = z_sfc + dz0 * (1 - z_sfc / Z_TOP).
    # When avg_grid_faces_to_nodes = true, z_phys_nd averages each file's own
    # PHB/g z-faces directly, so dz0_eff = Z_TOP / NZ (with boundary clamping).
    dz0_btf = (Z_TOP - 236.5) / NZ
    z_tol = 3.0 if avg_faces else 0.05

    for (lo, hi), (filename, offset) in zip(boxes1, fabs1):
        matched = None
        for nid, spec in NEST_SPECS.items():
            nlo, nhi = spec["lo"], spec["hi"]
            if lo[0] >= nlo[0] and hi[0] <= nhi[0] and lo[1] >= nlo[1] and hi[1] <= nhi[1]:
                matched = nid
                break
        if matched is None:
            raise AssertionError(
                f"{plotfile} Level_1 box {lo}..{hi} does not lie inside either sibling nest"
            )
        nest_boxes[matched] += 1
        spec = NEST_SPECS[matched]
        nlo = spec["lo"]

        flo, fhi, data = _read_fab(str(lev1_dir / filename), offset, ncomp1)
        arr = np.asarray(data, dtype=np.float64)
        if not np.all(np.isfinite(arr)):
            raise AssertionError(
                f"{plotfile} Level_1 nest {matched} box {lo}..{hi}: non-finite values"
            )
        nx, ny, nz = [fhi[d] - flo[d] + 1 for d in range(3)]
        cube = arr.reshape((ncomp1, nz, ny, nx))

        for k in range(lo[2], hi[2] + 1):
            for j in range(lo[1], hi[1] + 1):
                for i in range(lo[0], hi[0] + 1):
                    nest_cells[matched] += 1
                    if k == 0:
                        li = i - nlo[0]
                        lj = j - nlo[1]
                        z_sfc = spec["h0"] + spec["hx"] * (li + 0.5) + spec["hy"] * (lj + 0.5)
                        if avg_faces:
                            z_cc_expected = z_sfc + 0.5 * (Z_TOP - z_sfc) / NZ
                        else:
                            z_cc_expected = z_sfc + 0.5 * dz0_btf * (1.0 - z_sfc / Z_TOP)
                        z_actual = cube[idx_zphys, k - flo[2], j - flo[1], i - flo[0]]
                        nest_z_err_max[matched] = max(
                            nest_z_err_max[matched], abs(z_actual - z_cc_expected)
                        )
                        nest_theta_k0[matched].append(
                            cube[idx_theta, k - flo[2], j - flo[1], i - flo[0]]
                        )

    for nid, spec in NEST_SPECS.items():
        if nest_boxes[nid] < 2:
            raise AssertionError(
                f"{plotfile} Level_1 nest {nid} ({spec['name']}): expected >= 2 boxes, got {nest_boxes[nid]}"
            )
        expected_cells = spec["nx"] * spec["ny"] * NZ
        if nest_cells[nid] != expected_cells:
            raise AssertionError(
                f"{plotfile} Level_1 nest {nid}: cell count {nest_cells[nid]} != {expected_cells}"
            )
        if nest_z_err_max[nid] > z_tol:
            raise AssertionError(
                f"{plotfile} Level_1 nest {nid}: max |z_phys(k=0) - analytic| = "
                f"{nest_z_err_max[nid]:.4f} m > {z_tol} m"
            )

    theta0 = float(np.mean(nest_theta_k0[0]))
    theta1 = float(np.mean(nest_theta_k0[1]))
    if theta1 - theta0 < 8.0:
        raise AssertionError(
            f"{plotfile} Level_1: k=0 theta not distinct across nests "
            f"(nest0={theta0:.3f} K, nest1={theta1:.3f} K)"
        )
    print(
        f"plt00004 OK: L0 boxes={len(boxes0)}, L1 boxes=(nest0:{nest_boxes[0]}, nest1:{nest_boxes[1]}), "
        f"z_phys(k=0) max err=({nest_z_err_max[0]:.4g} m, {nest_z_err_max[1]:.4g} m), "
        f"theta(k=0) mean=({theta0:.2f} K, {theta1:.2f} K)"
    )


def check_cold(run_dir, reader_dir, avg_faces, reordered=False):
    log_text = (run_dir / "simulation.log").read_text()
    expected_log = "Noah-MP at level 1: initializing 2 sibling WRF nests from erf.nc_init_file_1"
    if expected_log not in log_text:
        raise AssertionError(f"simulation.log missing expected line: '{expected_log}'")

    lnd0 = run_dir / "lnd00000"
    if (lnd0 / "Level_1.nc").exists():
        raise AssertionError("lnd00000/Level_1.nc should not exist when sibling nests are active")
    check_lnd_file(lnd0 / "Level_0.nc", 16, 16)
    spec_slot0 = NEST_SPECS[1] if reordered else NEST_SPECS[0]
    spec_slot1 = NEST_SPECS[0] if reordered else NEST_SPECS[1]
    check_lnd_file(lnd0 / "Level_1_0.nc", 12, 12, spec_slot0)
    check_lnd_file(lnd0 / "Level_1_1.nc", 12, 12, spec_slot1)

    check_restart_dir_valid(run_dir / "chk00002" / "noahmp_restart", reordered=reordered)
    check_restart_dir_valid(run_dir / "chk00004" / "noahmp_restart", reordered=reordered)
    check_plotfile(run_dir / "plt00004", reader_dir, avg_faces)
    print(f"cold leg (avg_grid_faces_to_nodes={avg_faces}, reordered={reordered}) PASSED")


def compare_restart_checkpoints(cold_rst, rest_rst, tol, reordered=False):
    m_cold = check_restart_dir_valid(cold_rst, reordered=False)
    m_rest = check_restart_dir_valid(rest_rst, reordered=reordered)

    max_diff_all = 0.0
    for key in sorted(m_cold.keys()):
        f_cold = m_cold[key]["file"]
        f_rest = m_rest[key]["file"]
        p_cold = cold_rst / f_cold
        p_rest = rest_rst / f_rest
        with nc.Dataset(p_cold) as d0, nc.Dataset(p_rest) as d1:
            if set(d0.variables.keys()) != set(d1.variables.keys()):
                raise AssertionError(f"{key}: variable sets differ between {f_cold} and {f_rest}")
            for vname in sorted(d0.variables.keys()):
                a0 = np.asarray(d0.variables[vname][:])
                a1 = np.asarray(d1.variables[vname][:])
                if a0.shape != a1.shape:
                    raise AssertionError(f"{key}:{vname}: shape mismatch {a0.shape} vs {a1.shape}")
                diff = float(np.max(np.abs(a0.astype(np.float64) - a1.astype(np.float64))))
                max_diff_all = max(max_diff_all, diff)
                if diff > tol:
                    raise AssertionError(
                        f"{key} ({f_cold} vs {f_rest}):{vname}: max abs diff = {diff:.6e} > {tol:.6e}"
                    )
    return max_diff_all


def check_restart(cold_dir, restart_dir, tol, reordered=False):
    log_text = (restart_dir / "simulation.log").read_text()
    for expected in (
        "Restored full NoahMP prognostic state from chk00002/noahmp_restart/Level_0.nc at level 0",
        "Restored full NoahMP prognostic state from 2 sibling nest files (",
        ") by nest identity at level 1",
    ):
        if expected not in log_text:
            raise AssertionError(f"restart simulation.log missing expected line: '{expected}'")
    if reordered and "(Level_1_1.nc, Level_1_0.nc) by nest identity at level 1" not in log_text:
        raise AssertionError(
            "reordered restart did not map current nests to (Level_1_1.nc, Level_1_0.nc) by identity"
        )

    max_diff_all = compare_restart_checkpoints(
        cold_dir / "chk00004" / "noahmp_restart",
        restart_dir / "chk00004" / "noahmp_restart",
        tol,
        reordered=reordered,
    )
    print(
        f"restart Noah-MP checkpoint parity (reordered={reordered}) PASSED "
        f"(max abs diff across all vars = {max_diff_all:.3e})"
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mode", required=True, choices=["cold", "restart", "compare_chk"])
    parser.add_argument("--run-dir", type=Path, required=True)
    parser.add_argument("--cold-dir", type=Path)
    parser.add_argument("--reader-dir", type=Path)
    parser.add_argument("--avg-faces", action="store_true")
    parser.add_argument("--reordered", action="store_true")
    parser.add_argument("--tol", type=float, default=1.0e-12)
    args = parser.parse_args()

    if args.mode == "cold":
        if args.reader_dir is None:
            raise SystemExit("--reader-dir is required for --mode cold")
        check_cold(args.run_dir, args.reader_dir, args.avg_faces, reordered=args.reordered)
    elif args.mode == "compare_chk":
        if args.cold_dir is None:
            raise SystemExit("--cold-dir is required for --mode compare_chk")
        diff = compare_restart_checkpoints(
            args.cold_dir / "chk00004" / "noahmp_restart",
            args.run_dir / "chk00004" / "noahmp_restart",
            args.tol,
            reordered=args.reordered,
        )
        print(f"checkpoint footprint parity (reordered={args.reordered}) PASSED (max abs diff = {diff:.3e})")
    else:
        if args.cold_dir is None:
            raise SystemExit("--cold-dir is required for --mode restart")
        check_restart(args.cold_dir, args.run_dir, args.tol, reordered=args.reordered)


if __name__ == "__main__":
    main()
