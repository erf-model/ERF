#!/usr/bin/env python3
"""Check the wrfbdy invariant that erf.check_wrfbdy_invariant prints.

For each side (xlo, xhi, ylo, yhi) and field (u, v, theta, qv, rho), ERF prints the largest
relative difference between the decoupled, interpolated boundary data at the first boundary
time and the initial state:

  wrfbdy invariant xlo u: max |bdy - init| = ... (rel ...)

  check_invariant.py LOG            every line present, every value within its tolerance
  check_invariant.py LOG --fail F   a control for a known-wrong input: field F must be out
                                    of tolerance on at least one side; the fields not named
                                    are reported but not judged
  check_invariant.py LOG --log TEXT TEXT must also appear in the log
  check_invariant.py LOG --outside  some boundary points must lie outside the WRF column
                                    (the "wrfbdy: N of M boundary cells" line, N > 0), so
                                    that the end policy there is judged too

The tolerances: the winds and qv agree to the float precision of the files (both remaps
interpolate qv itself); theta and the density agree less closely because the initial state
is remapped as rho theta and rho, and the boundary data as theta and rho.
"""

import argparse
import re
import sys

SIDES = ("xlo", "xhi", "ylo", "yhi")
TOLERANCES = {"u": 1.0e-5, "v": 1.0e-5, "theta": 1.0e-4, "qv": 1.0e-5, "rho": 1.0e-4}
LINE = re.compile(r"wrfbdy invariant (\w+) (\w+): max \|bdy - init\| = (\S+) \(rel (\S+)\)")
OUTSIDE = re.compile(r"wrfbdy: (\S+) of (\S+) boundary cells")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("log")
    parser.add_argument("--fail", action="append", default=[], choices=sorted(TOLERANCES))
    parser.add_argument("--log", dest="texts", action="append", default=[])
    parser.add_argument("--outside", action="store_true")
    args = parser.parse_args()

    with open(args.log) as f:
        text = f.read()
    rel = {}
    for side, field, _, value in LINE.findall(text):
        rel[(side, field)] = float(value)

    ok = True
    for field, tol in TOLERANCES.items():
        values = []
        for side in SIDES:
            if (side, field) not in rel:
                print(f"FAIL: no invariant line for {side} {field}")
                ok = False
                continue
            values.append(rel[(side, field)])
        if not values:
            continue
        worst = max(values)
        if field in args.fail:
            status = "ok (out of tolerance, as expected)" if worst > tol else "FAIL (expected out of tolerance)"
            ok = ok and worst > tol
        elif args.fail:
            status = "(not judged)"
        else:
            status = "ok" if worst <= tol else "FAIL"
            ok = ok and worst <= tol
        print(f"{field:6s} max rel {worst:.3e}  tol {tol:.1e}  {status}")

    if args.outside:
        m = OUTSIDE.search(text)
        if not m:
            print(f"FAIL: no count of the boundary cells outside the WRF column in {args.log}")
            ok = False
        else:
            n_out, n_all = float(m.group(1)), float(m.group(2))
            print(f"outside the WRF column: {n_out:.0f} of {n_all:.0f} boundary cells")
            if n_out <= 0:
                print("FAIL: no boundary cell lies outside the WRF column, so the end policy is not tested")
                ok = False

    for t in args.texts:
        if t not in text:
            print(f"FAIL: '{t}' not in {args.log}")
            ok = False
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
