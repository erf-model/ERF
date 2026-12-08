#!/usr/bin/env python3
"""
Dense reference test for the matrix-free EnKF-SRF (SquallLine2D), initial state.

    python3 -I dense_reference_test.py --inputs-file FILE [--case-dir DIR] [--out-dir DIR]

Steps
  1. read the N forecast members (DA_Cycle_0/member_XX/plotfiles/plt00000)
  2. xbar, X' = X - xbar
  3. Y' = H X'  (H = select theta), observations on ROI + stride
  4. A = Y'Y'^T/(N-1) + R, K = X'Y'^T/(N-1) A^-1, x_a = xbar + K d
  5. write updated mean plotfile, and (dense - matrix-free) difference plotfile

AMReX plotfiles are read/written with a small numpy-only reader (single level).
"""
import argparse, glob, math, os, re
import numpy as np

VARNAMES_ENS = ["density", "theta", "x_velocity", "y_velocity",
                "z_velocity", "qv", "qc", "qrain"]
THETA = 1                      # index of theta in VARNAMES_ENS (as in Apply_H)
R_DIAG_THETA = 1.0             # compute_R_diag_vals: R[0] = 1.0 (variance)

# ---- da.* inputs, set from --inputs-file by read_da_inputs() ----------------
ROI_LO = ROI_HI = STRIDE = None


def read_da_inputs(path):
    """Parse da.obs_roi_lo/hi and da.roi_stride_{x,y,z} from an ERF inputs file."""
    global ROI_LO, ROI_HI, STRIDE
    kv = {}
    with open(path) as f:
        for line in f:
            line = line.split("#", 1)[0].strip()
            if "=" in line:
                k, v = line.split("=", 1)
                kv[k.strip()] = v.split()
    def vec(key):
        if key not in kv or len(kv[key]) != 3:
            raise SystemExit("%s: missing or malformed '%s'" % (path, key))
        return tuple(float(v) for v in kv[key])
    ROI_LO = vec("da.obs_roi_lo")
    ROI_HI = vec("da.obs_roi_hi")
    STRIDE = tuple(int(kv.get("da.roi_stride_" + c, ["1"])[0]) for c in "xyz")
    print("ROI_LO", ROI_LO, "ROI_HI", ROI_HI, "STRIDE", STRIDE)

# ------------------------------- plotfile I/O --------------------------------
class PlotFile:
    """Single-level AMReX plotfile held as one array data[c, k, j, i]."""
    def __init__(self, path=None):
        if path is not None:
            self.read(path)

    def read(self, path, level=0):
        self.path = path
        with open(os.path.join(path, "Header")) as f:
            L = f.read().split("\n")
        nvar = int(L[1])
        self.varnames = L[2:2 + nvar]
        p = 2 + nvar
        self.dim = int(L[p]); self.time = float(L[p + 1])
        self.plo = [float(v) for v in L[p + 3].split()]
        self.phi = [float(v) for v in L[p + 4].split()]
        dom = re.findall(r"\((-?\d+),(-?\d+),(-?\d+)\)", L[p + 6])
        lo = [int(v) for v in dom[0]]; hi = [int(v) for v in dom[1]]
        self.dom_lo, self.dom_hi = lo, hi
        self.n = [hi[d] - lo[d] + 1 for d in range(3)]
        self.dx = [(self.phi[d] - self.plo[d]) / self.n[d] for d in range(3)]
        self.header_lines = L
        self.header_nvar_line = 1

        ldir = os.path.join(path, "Level_%d" % level)
        with open(os.path.join(ldir, "Cell_H")) as f:
            H = f.read()
        boxes = re.findall(r"\(\((\d+),(\d+),(\d+)\) \((\d+),(\d+),(\d+)\) \(\d+,\d+,\d+\)\)", H)
        self.boxes = [tuple(int(v) for v in b) for b in boxes]
        fabs = re.findall(r"FabOnDisk: (\S+) (\d+)", H)
        assert len(fabs) == len(self.boxes)
        self.data = np.zeros((nvar, self.n[2], self.n[1], self.n[0]))
        for (fname, off), b in zip(fabs, self.boxes):
            with open(os.path.join(ldir, fname), "rb") as f:
                f.seek(int(off))
                hdr = f.readline().decode()
                bits = int(re.match(r"FAB \(\((\d+), \((\d+)", hdr).group(2))
                order = re.search(r"\),\((\d+), \(([\d ]+)\)\)\)", hdr).group(2).split()
                little = order[0] == "8" or order[0] == "4"
                dt = np.dtype(("<" if little else ">") + ("f8" if bits == 64 else "f4"))
                nx, ny, nz = b[3]-b[0]+1, b[4]-b[1]+1, b[5]-b[2]+1
                arr = np.fromfile(f, dtype=dt, count=nx*ny*nz*nvar)
            arr = arr.reshape(nvar, nz, ny, nx)
            self.data[:, b[2]:b[5]+1, b[1]:b[4]+1, b[0]:b[3]+1] = arr
        return self

    def get(self, names):
        return np.stack([self.data[self.varnames.index(v)] for v in names])


def read_plotfile_vars(path, names):
    return PlotFile(path).get(names)          # (nvar, nk, nj, ni)


def write_plotfile(path, data, names, template):
    """Write data[c,k,j,i] (float64) as a plotfile with the grid of `template`."""
    nv = len(names)
    assert data.shape[0] == nv
    ldir = os.path.join(path, "Level_0")
    os.makedirs(ldir, exist_ok=True)
    # Header: copy template header, replacing the variable list
    L = list(template.header_lines)
    old_nv = int(L[1])
    L = [L[0], str(nv)] + names + L[2 + old_nv:]
    with open(os.path.join(path, "Header"), "w") as f:
        f.write("\n".join(L))
    fabdesc = "FAB ((8, (64 11 52 0 1 12 0 1023)),(8, (8 7 6 5 4 3 2 1)))"
    nb = len(template.boxes)
    mins, maxs = [], []
    for ib, b in enumerate(template.boxes):
        sub = np.ascontiguousarray(data[:, b[2]:b[5]+1, b[1]:b[4]+1, b[0]:b[3]+1])
        mins.append(sub.reshape(nv, -1).min(axis=1)); maxs.append(sub.reshape(nv, -1).max(axis=1))
        with open(os.path.join(ldir, "Cell_D_%05d" % ib), "wb") as f:
            f.write(("%s((%d,%d,%d) (%d,%d,%d) (0,0,0)) %d\n" % ((fabdesc,) + b + (nv,))).encode())
            f.write(sub.astype("<f8").tobytes())
    with open(os.path.join(ldir, "Cell_H"), "w") as f:
        f.write("1\n1\n%d\n0\n(%d 0\n" % (nv, nb))
        for b in template.boxes:
            f.write("((%d,%d,%d) (%d,%d,%d) (0,0,0))\n" % b)
        f.write(")\n%d\n" % nb)
        for ib in range(nb):
            f.write("FabOnDisk: Cell_D_%05d 0\n" % ib)
        for tag, arr in (("min", mins), ("max", maxs)):
            f.write("\n%d,%d\n" % (nb, nv))
            for r in arr:
                f.write("".join("%.17e," % v for v in r) + "\n")


# ------------------------------ DA ingredients -------------------------------
def apply_H(x):
    """Observation operator: theta. x[..., c, k, j, i] -> y[k, j, i] (one obs field)."""
    return x[..., THETA, :, :, :]


def get_obs_indices(pf):
    """Observed cell indices (i, j, k), as ObsMask in ERF_DA_EnKFSRF_Utils.cpp."""
    idx = []
    for d in range(3):
        lo = math.ceil((ROI_LO[d] - pf.plo[d]) / pf.dx[d] - 0.5)
        hi = math.floor((ROI_HI[d] - pf.plo[d]) / pf.dx[d] - 0.5)
        lo = max(lo, pf.dom_lo[d]); hi = min(hi, pf.dom_hi[d])
        idx.append(np.arange(lo, hi + 1, STRIDE[d]))      # stride from box lower corner
    return idx


def obs_selector(idx):
    I, J, K = np.meshgrid(idx[0], idx[1], idx[2], indexing="ij")
    return K.ravel(), J.ravel(), I.ravel()                # fancy index into [k, j, i]


def main():
    ap = argparse.ArgumentParser()
    here = os.path.dirname(os.path.abspath(__file__))
    ap.add_argument("--inputs-file", required=True,
                    help="ERF inputs file with da.obs_roi_lo/hi and da.roi_stride_x/y/z")
    ap.add_argument("--case-dir", default=os.path.dirname(here))
    ap.add_argument("--out-dir", default=here)
    ap.add_argument("--da-iter", type=int, default=0)
    ap.add_argument("--fcst-plt", default="plt00000")
    ap.add_argument("--obs-plt", default="plt03600")
    a = ap.parse_args()
    read_da_inputs(a.inputs_file)

    cyc = os.path.join(a.case_dir, "DA_Cycle_%d" % a.da_iter)
    mdirs = sorted(glob.glob(os.path.join(cyc, "member_[0-9]*")))
    N = len(mdirs)
    print("members:", N)

    # --- forecast ensemble: X (n x N)
    tmpl = None; Xs = []
    for md in mdirs:
        pf = PlotFile(os.path.join(md, "plotfiles", a.fcst_plt))
        if tmpl is None:
            tmpl = pf
        Xs.append(pf.get(VARNAMES_ENS))
    X = np.stack(Xs, axis=-1)                      # (nc, nk, nj, ni, N)
    shape = X.shape[:-1]
    del Xs
    xbar = X.mean(axis=-1)
    Xp = X - xbar[..., None]                       # X'
    del X
    nc = shape[0]
    n = int(np.prod(shape))

    # --- observations
    sel = obs_selector(get_obs_indices(tmpl))
    m = sel[0].size
    print("observed cells m = %d (n = %d)" % (m, n))
    obs = PlotFile(os.path.join(a.case_dir, "Observations", a.obs_plt))
    y_obs = apply_H(obs.get(VARNAMES_ENS))[sel]    # (m,)

    # --- Y' = H X'   (m x N), d = y_obs - mean(H X)
    Yp = apply_H(np.moveaxis(Xp, -1, 0))[(slice(None),) + sel].T     # (m, N)
    Hxbar = apply_H(xbar)[sel]
    d = y_obs - Hxbar
    Rdiag = np.full(m, R_DIAG_THETA)
    print("|d| rms = %.6g,  rms spread of Y' = %.6g" %
          (np.sqrt(np.mean(d**2)), np.sqrt(np.sum(Yp**2) / ((N - 1) * m))))

    # --- A, K, x_a   (K applied in row-chunks so the n x m matrix is never stored at once)
    A = Yp @ Yp.T / (N - 1) + np.diag(Rdiag)       # m x m
    Ainv = np.linalg.inv(A)
    Xp_flat = Xp.reshape(n, N)
    G = Yp.T @ Ainv / (N - 1)                      # N x m;  K = X' G
    Kd = np.empty(n)
    chunk = 100000
    for s in range(0, n, chunk):
        K_chunk = Xp_flat[s:s+chunk] @ G           # rows of K
        Kd[s:s+chunk] = K_chunk @ d
    xa = xbar + Kd.reshape(shape)

    # --- cross-check: ensemble-space (matrix-free) form
    S = np.eye(N) + Yp.T @ (Yp / Rdiag[:, None]) / (N - 1)
    alpha = np.linalg.solve(S, Yp.T @ (d / Rdiag)) / (N - 1)
    xa_S = xbar + (Xp_flat @ alpha).reshape(shape)
    print("max|xa(A-form) - xa(S-form)| = %.3e" % np.abs(xa - xa_S).max())
    print("eigenvalues of S:", np.array2string(np.linalg.eigvalsh(S), precision=6))

    # --- write dense updated mean
    out_xa = os.path.join(a.out_dir, "plt_xf_bar_updated_dense")
    write_plotfile(out_xa, xa, VARNAMES_ENS, tmpl)
    print("wrote", out_xa)

    # --- compare with matrix-free
    mf_path = os.path.join(cyc, "plt_xf_bar_updated")
    xa_mf = PlotFile(mf_path).get(VARNAMES_ENS)
    diff = xa - xa_mf
    print("%-12s %12s %12s %12s" % ("var", "max|diff|", "field max value", "rel"))
    for c, v in enumerate(VARNAMES_ENS):
        field_max = np.abs(xa_mf[c]).max()
        mx = np.abs(diff[c]).max()
        print("%-12s %12.4e %12.4e %12.4e" % (v, mx, field_max, mx / field_max if field_max > 0 else 0.0))
    out_diff = os.path.join(a.out_dir, "plt_xf_bar_updated_diff")
    write_plotfile(out_diff, diff, VARNAMES_ENS, tmpl)
    print("wrote", out_diff, "(dense - matrix-free)")


if __name__ == "__main__":
    main()
