#!/usr/bin/env python3
"""Check SLM's initial land state from met_em files against real.exe's (ERF issue #5514).

Usage: check_metgrid_slm_real_parity.py <plt_lsm plotfile> <2D plotfile> <reference.nc>
                                        [--tol_t T] [--tol_lai L] [--tol_w W]

The reference holds the land fields real.exe wrote to wrfinput from the same met_em file
(Tests/test_files/Metgrid_SLM_RealParity/make_test_files.py).  ERF builds the same fields
from the met_em file itself, and they must agree to real.exe's single precision:

  - ERF's land mask (2D plotfile variable landmask) is real.exe's LANDMASK, everywhere;
  - over land, SLM's soil temperature (tsoil, top layer k = -1) is TSLB, its surface
    temperature (tsurf) TSK, its land use (vegtype) IVGTYP, its soil type (soiltype)
    ISLTYP, and its leaf area index (lai) LAI;
  - over land, SLM's soil moisture (wsoil) is SMOIS divided by the porosity of the soil
    type, so wsoil / SMOIS must be one number for each soil type.

Exit status 0 on pass, 1 on a mismatch.
"""

import argparse
import os
import sys

import numpy as np
from netCDF4 import Dataset

_here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(_here, "..", "Exec", "Tools"))
import erf_plotfile  # noqa: E402


def read(plotfile, names):
    """The named fields at level 0 as arrays indexed [k, j, i], k = 0 the top layer."""
    _, data = erf_plotfile.read_fields(plotfile, names, level=0)
    return {n: np.array(data[n], dtype=float).transpose(2, 1, 0)[::-1] for n in names}


def main(argv):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("plt_lsm")
    ap.add_argument("plt2d")
    ap.add_argument("reference")
    ap.add_argument("--tol_t", type=float, default=1.0e-3, help="K")
    ap.add_argument("--tol_lai", type=float, default=1.0e-5)
    ap.add_argument("--tol_w", type=float, default=1.0e-5, help="relative spread")
    a = ap.parse_args(argv)

    with Dataset(a.reference) as ref:
        r = {n: np.array(ref[n][0], dtype=float) for n in
             ("LANDMASK", "TSLB", "SMOIS", "TSK", "IVGTYP", "ISLTYP", "LAI")}
    land = r["LANDMASK"] > 0.5
    lsm = read(a.plt_lsm, ["tsoil", "wsoil", "tsurf", "vegtype", "soiltype", "lai"])
    mask = read(a.plt2d, ["landmask"])["landmask"][0]

    failures = []

    def check(what, diff, tol):
        worst = float(np.max(diff)) if diff.size else 0.0
        print("%-40s max |diff| %.3g (tol %.3g)" % (what, worst, tol))
        if not worst <= tol:
            failures.append(what)

    if mask.shape != land.shape:
        print("FAIL the plotfile is %s, the reference %s" % (mask.shape, land.shape))
        return 1
    check("landmask vs LANDMASK (all points)", np.abs(mask - r["LANDMASK"]), 0.0)

    nsoil = r["TSLB"].shape[0]
    for k in range(nsoil):
        check("tsoil layer %d vs TSLB (land)" % k, np.abs(lsm["tsoil"][k] - r["TSLB"][k])[land], a.tol_t)
    check("tsurf vs TSK (land)", np.abs(lsm["tsurf"][0] - r["TSK"])[land], a.tol_t)
    check("vegtype vs IVGTYP (land)", np.abs(lsm["vegtype"][0] - r["IVGTYP"])[land], 0.0)
    check("soiltype vs ISLTYP (land)", np.abs(lsm["soiltype"][0] - r["ISLTYP"])[land], 0.0)
    check("lai vs LAI (land)", np.abs(lsm["lai"][0] - r["LAI"])[land], a.tol_lai)

    # wsoil = SMOIS / porosity, the porosity that of the soil type
    for st in sorted(set(r["ISLTYP"][land].astype(int))):
        pts = land & (r["ISLTYP"] == st)
        ratio = np.concatenate([lsm["wsoil"][k][pts] / r["SMOIS"][k][pts] for k in range(nsoil)])
        spread = (ratio.max() - ratio.min()) / ratio.mean()
        check("wsoil/SMOIS spread, soil type %d" % st, np.array([spread]), a.tol_w)

    print("land points: %d of %d" % (land.sum(), land.size))
    if failures:
        print("FAIL: " + "; ".join(failures))
        return 1
    print("PASS")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
