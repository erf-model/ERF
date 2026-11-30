"""Column-by-column check of the surface pressure the flood engine was handed.

With flood.example.surface_pressure = 1 the example engine keeps the last
step's FloodForcing::surface_pressure_k0 on the flood grid, and the ERF
plotfile carries it, averaged back onto the columns, as
flood_surface_pressure at k = 0. Every flood cell under a column holds the
same value, so the average is that value, and it must equal ERF's own
surf_pres of the 2D plotfile written at the same step, exactly.

    python3 check_pressure.py --plt plt00120 --plt2d plt2d00120 \
        --flood plt_flood_00000 [--level 1] [--min-spread 1.0]

Only the columns under the flood grid are compared; --flood is any of the
engine's own plotfiles, read for the flood region's extent.

--rtol is the largest |difference| / surf_pres allowed (default 0, exact). On a
finer level with erf.coupling_type = TwoWay the average-down after the step
multiplies the fine state by detJ / (m_x m_y) and later by the separately
rounded reciprocal, in place, which moves it by
a few units in the last place after the engine was handed the pressure; that
case uses a round-off tolerance.

--min-spread [Pa] is the least difference between the highest and lowest
surface pressure over the columns, so that a column read in place of another
cannot pass. Uses Exec/Tools/erf_plotfile.py, which the CTest copies next to
this script.
"""

import argparse
import sys

import erf_plotfile as pf


def surface(plotfile, field, level):
    """field at k = 0 on one level, as data[i][j] over the level's domain."""
    hdr, data = pf.read_fields(plotfile, [field], level=level)
    return hdr, [[col[0] for col in row] for row in data[field]]


def flood_columns(plt_hdr, level, flood_plotfile):
    """The range of columns of the level that the flood grid covers."""
    fhdr = pf._read_header(flood_plotfile)
    lo, hi = plt_hdr["domains"][level]
    dx = (plt_hdr["prob_hi"][0] - plt_hdr["prob_lo"][0]) / (hi[0] - lo[0] + 1)
    dy = (plt_hdr["prob_hi"][1] - plt_hdr["prob_lo"][1]) / (hi[1] - lo[1] + 1)
    i0 = int(round((fhdr["prob_lo"][0] - plt_hdr["prob_lo"][0]) / dx))
    i1 = int(round((fhdr["prob_hi"][0] - plt_hdr["prob_lo"][0]) / dx))
    j0 = int(round((fhdr["prob_lo"][1] - plt_hdr["prob_lo"][1]) / dy))
    j1 = int(round((fhdr["prob_hi"][1] - plt_hdr["prob_lo"][1]) / dy))
    return range(i0, i1), range(j0, j1)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--plt", required=True, help="the ERF plotfile with flood_surface_pressure")
    ap.add_argument("--plt2d", required=True, help="the 2D plotfile with surf_pres, same step")
    ap.add_argument("--flood", required=True, help="one of the engine's own plotfiles")
    ap.add_argument("--level", type=int, default=0, help="the flood grid's AMR level")
    ap.add_argument("--min-spread", type=float, default=0.1)
    ap.add_argument("--rtol", type=float, default=0.0)
    a = ap.parse_args()

    phdr, flood = surface(a.plt, "flood_surface_pressure", a.level)
    _, erf = surface(a.plt2d, "surf_pres", a.level)
    if len(flood) != len(erf) or len(flood[0]) != len(erf[0]):
        print("FAIL: the two plotfiles have different columns")
        return 1
    irange, jrange = flood_columns(phdr, a.level, a.flood)

    worst, n, vals = 0.0, 0, []
    for i in irange:
        for j in jrange:
            f, e = flood[i][j], erf[i][j]
            if e <= 0.0:
                print("FAIL: surf_pres %g in column (%d, %d)" % (e, i, j))
                return 1
            vals.append(e)
            n += 1
            if abs(f - e) / e > worst:
                worst, wi, wj = abs(f - e) / e, i, j
    spread = max(vals) - min(vals)
    print("%d columns (%d..%d, %d..%d), surf_pres %.10g .. %.10g Pa (spread %.4g Pa), worst |difference| / surf_pres %.3g"
          % (n, irange[0], irange[-1], jrange[0], jrange[-1], min(vals), max(vals), spread, worst))
    if spread < a.min_spread:
        print("FAIL: the pressure varies by less than %g Pa over the columns" % a.min_spread)
        return 1
    if worst > a.rtol:
        print("FAIL: flood_surface_pressure differs from surf_pres by more than rtol %g at column (%d, %d)" % (a.rtol, wi, wj))
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
