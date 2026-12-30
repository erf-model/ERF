#!/usr/bin/env python3
"""Check the moisture tags (erf.moisture_tags) of a plotfile against their water species.

Usage: check_moisture_tags.py <plotfile> --species qv qc --tags a b
                              [--accum rain_accum ...] [--complete] [--nonzero a b] [--zero c] [--tol T]

For every level of the plotfile, every listed water species q (plotted as qv, qc, qrain
for qr, qsnow for qs, qgraup for qg, ...) and every listed tag t (plotted as tr_<q>_<t>), each cell must have

    0 <= tr_<q>_<t> <= q

and, with --complete (the tags label all the water: the initial water, everything that comes
in, every source), the tags of a species must add up to it:

    sum_t tr_<q>_<t> = q

both to --tol relative to the largest of the listed species on the level (round-off in the
transfers between species scales with the largest of them). A q below zero counts as zero there
(the refluxing at a coarse/fine boundary can leave one slightly negative until the next
step clips it; its tags are zero). The tags named with --nonzero must
reach at least 1e-3 of that largest species somewhere, so that a test cannot pass by carrying
nothing; those named with --zero must stay below --tol of it everywhere (a tag whose source
is not there).

Each surface precipitation accumulation named with --accum (rain_accum, snow_accum,
graupel_accum, precip_accum) is checked the same way against the tag sets' shares of it,
tr_<accum>_<t>, to --tol relative to the largest of the listed accumulations on the level,
and one of them must be nonzero on level 0, so that some precipitation has reached the
ground.
Exit status 0 on pass, 1 on a failure.
"""

import argparse
import os
import sys

_here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(_here, "..", "Exec", "Tools"))
import erf_plotfile  # noqa: E402


# Water species whose plot variable has another name than the one in the tag names
PLOT_NAME = {"qr": "qrain", "qs": "qsnow", "qg": "qgraup"}


def cells(field):
    for plane in field:
        for col in plane:
            for v in col:
                yield v


def check(lev, q, field, level_max, args):
    """Check the tags of one quantity on one level; its largest magnitude, or False on a failure."""
    qv, tags = field
    qmax = max(abs(v) for v in qv)
    if qmax == 0.0:
        print("level %d: %s is zero everywhere; nothing to check" % (lev, q))
        return qmax
    tol = args.tol * level_max

    worst_lo = worst_hi = worst_sum = 0.0
    for c, qc in enumerate(qv):
        qc = max(qc, 0.0)
        s = 0.0
        for t in tags:
            worst_lo = max(worst_lo, -t[c])
            worst_hi = max(worst_hi, t[c] - qc)
            s += t[c]
        if args.complete:
            worst_sum = max(worst_sum, abs(s - qc))

    line = "level %d %s (max %.6e): below 0 by %.3e, above %s by %.3e" % (
        lev, q, qmax, worst_lo, q, worst_hi)
    if args.complete:
        line += ", sum of tags off by %.3e" % worst_sum
    print(line)
    if worst_lo > tol or worst_hi > tol or (args.complete and worst_sum > tol):
        print("  FAIL: beyond the tolerance %.3e" % tol)
        return False
    return qmax


def main(argv):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("plotfile")
    ap.add_argument("--species", nargs="+", required=True)
    ap.add_argument("--tags", nargs="+", required=True)
    ap.add_argument("--accum", nargs="*", default=[])
    ap.add_argument("--complete", action="store_true")
    ap.add_argument("--nonzero", nargs="*", default=[])
    ap.add_argument("--zero", nargs="*", default=[])
    ap.add_argument("--tol", type=float, default=1e-12)
    args = ap.parse_args(argv)

    ok = True
    reached = {t: 0.0 for t in args.tags}
    for lev in range(erf_plotfile.finest_level(args.plotfile) + 1):
        fields = {}
        for q in args.species:
            names = ["tr_%s_%s" % (q, t) for t in args.tags]
            qname = PLOT_NAME.get(q, q)
            _, data = erf_plotfile.read_fields(args.plotfile, [qname] + names, level=lev)
            fields[q] = (list(cells(data[qname])), [list(cells(data[n])) for n in names])
        level_max = max(max(abs(v) for v in fields[q][0]) for q in args.species)
        for q in args.species:
            qmax = check(lev, q, fields[q], level_max, args)
            if qmax is False:
                ok = False
            if qmax:
                for t, vals in zip(args.tags, fields[q][1]):
                    reached[t] = max(reached[t], max(vals) / level_max)

        if args.accum:
            accums = {}
            for a in args.accum:
                names = ["tr_%s_%s" % (a, t) for t in args.tags]
                _, data = erf_plotfile.read_fields(args.plotfile, [a] + names, level=lev)
                accums[a] = (list(cells(data[a])), [list(cells(data[n])) for n in names])
            accum_max = max(max(abs(v) for v in accums[a][0]) for a in args.accum)
            if lev == 0 and accum_max == 0.0:
                print("  FAIL: no precipitation (%s) has reached the ground" % " ".join(args.accum))
                ok = False
            for a in args.accum:
                if check(lev, a, accums[a], accum_max, args) is False:
                    ok = False
                if accum_max:
                    for t, vals in zip(args.tags, accums[a][1]):
                        print("  tag %s has up to %.3e of the largest accumulation" % (t, max(vals) / accum_max))

    for t in args.nonzero:
        print("tag %s reaches %.3e of the largest water species" % (t, reached[t]))
        if reached[t] < 1e-3:
            print("  FAIL: tag %s carries (almost) nothing" % t)
            ok = False

    for t in args.zero:
        print("tag %s reaches %.3e of the largest water species" % (t, reached[t]))
        if reached[t] > args.tol:
            print("  FAIL: tag %s should carry nothing" % t)
            ok = False

    print("PASS" if ok else "FAIL")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
