#!/usr/bin/env python3
"""Check the legs of WRFInput_DelayedNest (see README.md).

Each leg ran in its own directory under run_dir and wrote a plotfile every step:

  noregrid  erf.regrid_int unset: d02 must appear on the step that starts at t = 2 s and d03
            on the one that starts at t = 4 s, each on the boxes of its file
  regrid1   erf.regrid_int = 1, the old way to catch a nest that starts late: the same
            plotfiles, byte for byte
  restart   restarted from the noregrid checkpoint at step 3, when d02 exists and d03 does
            not yet: the same plotfiles as noregrid, byte for byte
  restart2  restarted from step 2, at the end of the step before d02 starts, so the
            checkpoint has neither nest: the same plotfiles as noregrid, byte for byte
  restart4  restarted from step 4, at the end of the step before d03 starts, so the
            checkpoint has d02 and not d03: the same plotfiles as noregrid, byte for byte
  same      d03 starts with d02: both appear on the step that starts at t = 2 s
  dt02      steps of 0.2 s, whose sum after ten is 1.9999999999999998 s: d02 and d03
            must still appear on the steps that start at 2 s and 4 s
  slm       with SLM, whose nests read their land state from their own files: d02 and d03
            must appear as in noregrid, and on the step each appears its soil temperature,
            soil wetness and vegetation fraction must be those of its own file, which differ
            from d01's (make_wrfinput.SLM_LAND), not its parent's
  slm_twostream
            a vertically refined, shallow delayed d02 with SLM and TwoStream: its DZS must
            be its own file's values, which differ from the configured d01 defaults
"""

import argparse
import filecmp
import math
from pathlib import Path
import sys

# Level boxes of the files, in ERF's global indices: (lo, hi) of i, j, k
D02 = ((12, 8, 0), (23, 19, 7))
D03 = ((32, 24, 0), (39, 31, 7))


def plotfiles(leg):
    return sorted(p for p in leg.glob("plt?????") if (p / "Header").exists())


def plot_time(plotfile):
    """The time of a plotfile: in its Header after the version, nvars, the names, spacedim."""
    lines = (plotfile / "Header").read_text().splitlines()
    return float(lines[int(lines[1]) + 3])


def levels(plotfile):
    return len(list(plotfile.glob("Level_*")))


def check_boxes(plotfile, level, expected, read_cell_h):
    """The boxes of a level must cover exactly the expected box."""
    _, _, boxes, _ = read_cell_h(str(plotfile / f"Level_{level}"))
    lo = tuple(min(b[0][d] for b in boxes) for d in range(3))
    hi = tuple(max(b[1][d] for b in boxes) for d in range(3))
    cells = sum((b[1][0] - b[0][0] + 1) * (b[1][1] - b[0][1] + 1) * (b[1][2] - b[0][2] + 1)
                for b in boxes)
    volume = (hi[0] - lo[0] + 1) * (hi[1] - lo[1] + 1) * (hi[2] - lo[2] + 1)
    if (lo, hi) != expected or cells != volume:
        raise AssertionError(f"{plotfile}: level {level} covers {lo}..{hi} with {cells} cells,"
                             f" expected exactly {expected[0]}..{expected[1]}")


def check_timing(leg, starts, read_cell_h):
    """A plotfile is written at the end of a step, so level L (L = 1, 2) is there exactly when
    the step that ended in it started at or after starts[L-1]: when the previous plotfile's
    time has reached it."""
    plts = plotfiles(leg)
    if len(plts) < 9:
        raise AssertionError(f"{leg}: {len(plts)} plotfiles, expected 9")
    for prev, plt in zip(plts, plts[1:]):
        step_start = plot_time(prev)
        expected = 1 + sum(1 for s in starts if step_start >= s - 1.0e-9)
        if levels(plt) != expected:
            raise AssertionError(f"{plt}: {levels(plt)} levels after the step from t = "
                                 f"{step_start}, expected {expected} (nests start at {starts} s)")
        if expected >= 2:
            check_boxes(plt, 1, D02, read_cell_h)
        if expected >= 3:
            check_boxes(plt, 2, D03, read_cell_h)
    if levels(plts[0]) != 1:
        raise AssertionError(f"{plts[0]}: the initial plotfile has nests already")
    print(f"{leg.name}: d02 and d03 appear at {starts} s on the boxes of their files")


def check_slm_land(leg, read_fields):
    """On the step each nest appears, its land state is that of its own file. The land
    plotfiles hold tsoil, wsoil and veg_frac on the soil layers k = -4 .. -1 (index 0 .. 3).
    The bottom layer changes little in one step of 1 s, and the vegetation fraction not at
    all; the wetness is SMOIS over the porosity, the same loam everywhere, so it is compared
    as a ratio to level 0's."""
    from make_wrfinput import SLM_LAND  # noqa: E402 (beside this script)
    lsm = sorted(p for p in leg.glob("plt_lsm_?????") if (p / "Header").exists())
    if not lsm:
        raise AssertionError(f"{leg}: no SLM plotfiles (plt_lsm_*)")
    fields = ["tsoil", "wsoil", "veg_frac"]
    for level, name, box in ((1, "d02", D02), (2, "d03", D03)):
        first = next((p for p in lsm if levels(p) > level), None)
        if first is None:
            raise AssertionError(f"{leg}: no SLM plotfile has level {level}")
        own = read_fields(str(first), fields, level)[1]
        base = read_fields(str(first), fields, 0)[1]
        want = SLM_LAND[name]
        d01 = SLM_LAND["d01"]
        (ilo, jlo, _), (ihi, jhi, _) = box
        for i in range(ilo, ihi + 1):
            for j in range(jlo, jhi + 1):
                t = own["tsoil"][i][j][0]
                v = own["veg_frac"][i][j][3]
                w = own["wsoil"][i][j][0] / base["wsoil"][0][0][0]
                if abs(t - want["TSLB"][3]) > 0.05:
                    raise AssertionError(f"{first}: {name} bottom soil temperature {t} at "
                                         f"({i},{j}), its file has {want['TSLB'][3]}")
                if abs(v - 0.01 * want["VEGFRA"]) > 1.0e-6:
                    raise AssertionError(f"{first}: {name} vegetation fraction {v} at ({i},{j}),"
                                         f" its file has {0.01 * want['VEGFRA']}")
                if abs(w - want["SMOIS"][3] / d01["SMOIS"][3]) > 1.0e-3:
                    raise AssertionError(f"{first}: {name} bottom wetness is {w} of d01's at "
                                         f"({i},{j}); the files give "
                                         f"{want['SMOIS'][3] / d01['SMOIS'][3]}")
        print(f"{leg.name}: {name} holds the land state of its own file on {first.name}")


def require_finite_close(got, want, tolerance, description):
    """Reject both wrong values and non-finite values from an SLM plotfile."""
    if not math.isfinite(got) or abs(got - want) > tolerance:
        raise AssertionError(f"{description} is {got}, expected {want} within {tolerance}")


def check_slm_twostream_land(leg, read_fields):
    """The shallow, vertically refined delayed d02 must retain the soil state from its own
    file. DZS and ZS are exact initialization data; the first ground solve can slightly change
    TSLB and SMOIS, so those use their physically insignificant one-step tolerances."""
    from make_wrfinput import SLM_LAND  # noqa: E402 (beside this script)
    lsm = sorted(p for p in leg.glob("plt_lsm_?????") if (p / "Header").exists())
    first = next((p for p in lsm if levels(p) > 1), None)
    if first is None:
        raise AssertionError(f"{leg}: no SLM plotfile has delayed level 1")
    fields = ["soil_thickness", "node_z", "tsoil", "wsoil", "veg_frac",
              "vegtype", "soiltype"]
    own = read_fields(str(first), fields, 1)[1]
    base = read_fields(str(first), fields, 0)[1]
    want = SLM_LAND["d02"]
    d01 = SLM_LAND["d01"]
    want_zs = tuple(sum(want["DZS"][:layer]) + 0.5 * want["DZS"][layer]
                    for layer in range(len(want["DZS"])))
    (ilo, jlo, _), (ihi, jhi, _) = D02
    for i in range(ilo, ihi + 1):
        for j in range(jlo, jhi + 1):
            for layer, source_layer in enumerate(reversed(range(len(want["DZS"])))):
                prefix = f"{first}: d02 at ({i},{j}), layer {layer}"
                # WRFInput stores the generated values as float32; allow that
                # representation error while still rejecting d01's 0.1/0.3/...
                # allocation defaults.
                require_finite_close(own["soil_thickness"][i][j][layer],
                                     want["DZS"][source_layer], 1.0e-6,
                                     prefix + " soil thickness")
                require_finite_close(own["node_z"][i][j][layer], want_zs[source_layer],
                                     1.0e-6, prefix + " node depth")
                require_finite_close(own["tsoil"][i][j][layer],
                                     want["TSLB"][source_layer], 0.05,
                                     prefix + " soil temperature")
                # SLM stores SMOIS divided by porosity. The d01 and d02 cells use the
                # same loam, so their ratio removes that conversion.
                got_wetness = own["wsoil"][i][j][layer] / base["wsoil"][0][0][layer]
                want_wetness = want["SMOIS"][source_layer] / d01["SMOIS"][source_layer]
                require_finite_close(got_wetness, want_wetness, 1.0e-3,
                                     prefix + " soil wetness relative to d01")
            require_finite_close(own["veg_frac"][i][j][3], 0.01 * want["VEGFRA"],
                                 1.0e-6, f"{first}: d02 vegetation fraction at ({i},{j})")
            require_finite_close(own["vegtype"][i][j][3], 10.0, 0.0,
                                 f"{first}: d02 vegetation type at ({i},{j})")
            require_finite_close(own["soiltype"][i][j][3], 6.0, 0.0,
                                 f"{first}: d02 soil type at ({i},{j})")
    print(f"{leg.name}: delayed d02 retains its file's DZS, ZS, TSLB, SMOIS and land types "
          f"on {first.name}")


def self_test():
    """Exercise every comparison band without a plotfile reader."""
    bad_values = (
        (math.nan, 0.12, 1.0e-6, "non-finite DZS"),
        (0.10, 0.12, 1.0e-6, "d01 DZS allocation default"),
        (290.0, 289.0, 0.05, "TSLB"),
        (0.20, 0.23, 1.0e-3, "SMOIS ratio"),
        (0.54, 0.55, 1.0e-6, "vegetation fraction"),
        (9.0, 10.0, 0.0, "vegetation type"),
    )
    for got, want, tolerance, field in bad_values:
        try:
            require_finite_close(got, want, tolerance, f"checker self-test {field}")
        except AssertionError as err:
            print(f"self-test rejected bad value: {err}")
        else:
            raise AssertionError("checker self-test accepted a bad value")


def same_files(a, b, names):
    """Compare the plotfiles of two legs byte for byte (job_info holds wall-clock data)."""
    compared = 0
    for name in names:
        pa, pb = a / name, b / name
        if not pb.exists():
            raise AssertionError(f"{pb} is missing")
        files = sorted(f.relative_to(pa) for f in pa.rglob("*") if f.is_file()
                       and f.name != "job_info")
        for f in files:
            if not filecmp.cmp(pa / f, pb / f, shallow=False):
                raise AssertionError(f"{a.name} and {b.name} differ in {name}/{f}")
            compared += 1
    return compared


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--self-test", action="store_true")
    parser.add_argument("run_dir", nargs="?", type=Path)
    parser.add_argument("plotfile_reader", nargs="?", type=Path)
    args = parser.parse_args()
    if args.self_test:
        self_test()
        return
    if args.run_dir is None or args.plotfile_reader is None:
        parser.error("run_dir and plotfile_reader are required unless --self-test is given")
    sys.path.insert(0, str(args.plotfile_reader))
    from erf_plotfile import _read_cell_h, read_fields  # noqa: E402

    noregrid = args.run_dir / "noregrid"
    check_timing(noregrid, (2.0, 4.0), _read_cell_h)
    check_timing(args.run_dir / "same", (2.0, 2.0), _read_cell_h)
    check_timing(args.run_dir / "dt02", (2.0, 4.0), _read_cell_h)
    check_timing(args.run_dir / "slm", (2.0, 4.0), _read_cell_h)
    check_slm_land(args.run_dir / "slm", read_fields)
    check_slm_twostream_land(args.run_dir / "slm_twostream", read_fields)

    names = [p.name for p in plotfiles(noregrid)]
    n = same_files(noregrid, args.run_dir / "regrid1", names)
    print(f"regrid1: {n} plotfile files equal to noregrid, byte for byte")

    for leg in ("restart", "restart2", "restart4"):
        restarted = [p.name for p in plotfiles(args.run_dir / leg)]
        if not restarted or max(restarted) != max(names):
            raise AssertionError(f"{leg} wrote {restarted}, expected up to {max(names)}")
        n = same_files(noregrid, args.run_dir / leg, restarted)
        print(f"{leg}: {n} plotfile files equal to noregrid, byte for byte")


if __name__ == "__main__":
    try:
        main()
    except AssertionError as err:
        print(f"FAILED: {err}")
        sys.exit(1)
