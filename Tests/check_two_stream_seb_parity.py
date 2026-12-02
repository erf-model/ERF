#!/usr/bin/env python3
"""Check that the two-stream prognostic surface state is averaged down.

ERF gives every level its own force-restore surface temperature, and that
temperature is the longwave boundary condition for the column sweep, so the
levels have to agree about the ground they share.  After the finer levels
advance, ERF averages t_sfc and q_sfc down onto the coarse level.

That average-down establishes an exact relation: a coarse cell covered by the
fine level holds the mean of the fine cells above it.  This script asserts that
relation, which makes the tolerance a round-off tolerance rather than a
physical one -- the check separates a correct run (agreement to ~1e-13 K) from
one with no average-down (disagreement at the discretization error, some 1e-4 K
here) by many orders of magnitude, and it does so from the first output rather
than waiting for the levels to drift apart.

Comparing domain means would NOT work: average_down is mean-preserving, so the
coarse and fine means agree whether or not the transfer ever runs.

With --created-from the script checks the other transfer instead: the one that
gives a fine level created mid-run its starting surface.  ERF interpolates it
from the parent (ERF::fill_seb_from_coarse), so the new level carries on from
the surface the coarse level had reached.  Without that it would start from the
erf.rad_t_sfc scalar, and the average-down would then drag the coarse surface
under it back there too.  See check_created_from for the assertion.

With --regridded-from it checks the transfer when a regrid MOVES an existing fine
level (ERF::RemakeLevel): cells the new grids keep must carry on from the fine
surface, and cells they add must start from the parent.  See check_regridded_from.

With --nest-like-uncovered it checks a shallow nest (no box spans z): its skin
runs on the parent's downwelling fluxes and must follow the coarse skin where no
fine level covers it.  See check_nest_like_uncovered.

With --skin-to-surface-layer PREV (run after the check above it is given with) it
checks the two-way coupling with the zlo surface layer
(erf.radiation.seb_surface_layer_uses_skin): the surface layer's t_surf on every
fine cell and every uncovered coarse cell must be the skin PREV holds, as a
potential temperature.  See check_skin_to_surface_layer.

The surface field in the companion test case varies in x only, so a single
1-d slice from amrex_fextract carries the whole field.  Nothing here assumes
otherwise, but a case with y-structure would need the full field instead.
"""

import argparse
import subprocess
import sys

P0 = 1.0e5          # reference pressure [Pa], ERF's p_0
RD = 287.0          # gas constant of dry air [J/kg/K], ERF's R_d
CP = 1004.5         # specific heat of dry air [J/kg/K], ERF's Cp_d


def parse_slice(path):
    """Read an amrex_fextract slice file into (coords, values)."""
    coords, values = [], []
    with open(path) as handle:
        for line in handle:
            line = line.strip()
            if not line or line.startswith('#'):
                continue
            fields = line.split()
            if len(fields) < 2:
                raise ValueError(f"{path}: expected 'x value', got {line!r}")
            coords.append(float(fields[0]))
            values.append(float(fields[1]))
    if not values:
        raise ValueError(f"{path}: no data rows")
    return coords, values


def extract(fextract, plotfile, variable, level, out_path, direction=0):
    """Run amrex_fextract for a single level and return its slice."""
    cmd = [fextract, '-d', str(direction), '-v', variable,
           '-c', str(level), '-f', str(level),
           '-e', '-s', out_path, plotfile]
    proc = subprocess.run(cmd, capture_output=True, text=True)
    if proc.returncode != 0:
        raise RuntimeError(
            f"amrex_fextract failed for level {level} (exit {proc.returncode})\n"
            f"  command: {' '.join(cmd)}\n{proc.stdout}{proc.stderr}")
    return parse_slice(out_path)


def finest_level(plotfile):
    """Return the finest level recorded in a native plotfile's Header."""
    with open(f'{plotfile}/Header') as handle:
        lines = [line.strip() for line in handle]
    # version, ncomp, ncomp variable names, ndim, time, finest level
    ncomp = int(lines[1])
    return int(lines[2 + ncomp + 2])


def check_created_from(args, fine, ratio):
    """Assert that a fine level created mid-run started from its parent's surface.

    Takes three 2-d plotfiles written while only the coarse level existed: the
    initial one, and the last two before the fine level was created (PREV, BEFORE).
    --plotfile is the first one written after the creation, one step past BEFORE.

    Between creation and that output the new level advances one step, so it holds
    its starting surface plus one step's change.  The coarse surface drifts steadily,
    so one step past BEFORE the parent's surface is BEFORE + (BEFORE - PREV), and a
    level that started from the parent must average to that over each coarse cell.
    What separates the two transfers is how far BEFORE sits from the initial surface:
    a level built from the scalar lands that far away instead.  So the tolerance is a
    fraction of one step's change, and the check refuses to run unless the drift at
    creation is several tolerances wide.
    """
    names = args.created_from.split(',')
    if len(names) != 3:
        print(f'ERROR: --created-from takes INITIAL,PREV,BEFORE; got {args.created_from!r}',
              file=sys.stderr)
        return 2
    # The whole point is a level that did NOT exist yet. If it was already there, the
    # check below is comparing a level with its own history, not testing its creation.
    for name in names:
        if finest_level(name) != args.coarse_level:
            print(f'ERROR: {name} already holds levels above {args.coarse_level}. '
                  f'The fine level must be created after these outputs, or its '
                  f'creation is not what is being tested.', file=sys.stderr)
            return 2
    try:
        initial, prev, before = (
            extract(args.fextract, name, args.var, args.coarse_level,
                    f'{args.scratch_prefix}_created{n}.txt')[1]
            for n, name in enumerate(names))
    except (OSError, RuntimeError, ValueError) as exc:
        print(f'ERROR: {exc}', file=sys.stderr)
        return 2

    step = max(abs(b - p) for b, p in zip(before, prev))
    tol = args.created_tol_frac * step
    # A level built from the scalar would start at the initial surface, so it misses
    # by the drift BEFORE has accumulated since then.
    drift = min(abs(b - i) for b, i in zip(before, initial))
    print(f'{args.var}: level {args.fine_level} created after {names[2]}')
    print(f'  largest one-step change on level {args.coarse_level}: {step:.6e}')
    print(f'  smallest drift from {names[0]}           : {drift:.6e}')
    print(f'  tolerance ({args.created_tol_frac} of one step)       : {tol:.6e}')
    if step <= 0.0 or drift <= 4.0 * tol:
        print(f'ERROR: the coarse surface had drifted only {drift:.3e} from its initial '
              f'value when the level was created, against a tolerance of {tol:.3e}. A '
              f'level started from the scalar would pass too. Create the level later, '
              f'or drive the surface harder -- not a looser tolerance.', file=sys.stderr)
        return 2

    worst = 0.0
    worst_i = 0
    for i, (b_val, p_val) in enumerate(zip(before, prev)):
        expected = 2.0 * b_val - p_val
        got = sum(fine[i * ratio:(i + 1) * ratio]) / float(ratio)
        err = abs(got - expected)
        if err > worst:
            worst, worst_i = err, i
    print(f'  worst |mean(fine) - extrapolated parent|: {worst:.6e} at i = {worst_i}')

    if worst > tol:
        print(f'FAIL: level {args.fine_level} did not start from the surface level '
              f'{args.coarse_level} had reached when it was created. The new level was '
              f'filled with something else (the erf.rad_t_sfc scalar, if the transfer '
              f'is missing).', file=sys.stderr)
        return 1
    print('PASS: the new level started from its parent\'s surface.')
    return 0


def check_regridded_from(args):
    """Assert that a regrid which moved the fine grids kept the fine surface state.

    Takes the same three 2-d plotfiles as --created-from (INITIAL, PREV, BEFORE), but
    here the fine level already exists in PREV and BEFORE, on the old grids, and
    --plotfile is the first output after a regrid that put it on different grids.
    ERF::RemakeLevel interpolates the new level from its parent and then copies the
    retained fine values on top, so:

    - a coarse block still covered by the fine level must carry on from where the fine
      level was: its mean AND each fine cell's deviation from that mean extrapolate one
      step past BEFORE. The two are checked apart because they fail apart. Losing the
      whole restore resets the mean to erf.rad_t_sfc. Losing only the copy keeps the
      mean (the interpolation is conservative) and replaces the sub-coarse structure
      with the interpolator's slopes -- visible only in the deviations.
    - a coarse block the fine level newly covers must start from the parent, as in
      --created-from: its mean extrapolates the coarse surface one step past BEFORE.

    Tolerances: a quarter of the coarse surface's largest one-step change for the
    means, and --regrid-dev-frac of the largest deviation at BEFORE for the deviations.
    The fine cells are matched by coordinate along a 1-d x slice, so like the rest of
    this script it assumes the surface varies in x only.
    """
    names = args.regridded_from.split(',')
    if len(names) != 3:
        print(f'ERROR: --regridded-from takes INITIAL,PREV,BEFORE; got {args.regridded_from!r}',
              file=sys.stderr)
        return 2
    initial_name, prev_name, before_name = names
    for name in (prev_name, before_name, args.plotfile):
        if finest_level(name) < args.fine_level:
            print(f'ERROR: {name} holds no level {args.fine_level}; the fine level must '
                  f'exist before and after the regrid.', file=sys.stderr)
            return 2

    def slice_at(name, level, tag):
        coords, values = extract(args.fextract, name, args.var, level,
                                 f'{args.scratch_prefix}_regrid_{tag}.txt')
        return {round(x, 6): v for x, v in zip(coords, values)}

    try:
        c_init = slice_at(initial_name, args.coarse_level, 'c0')
        c_prev = slice_at(prev_name, args.coarse_level, 'c1')
        c_before = slice_at(before_name, args.coarse_level, 'c2')
        f_prev = slice_at(prev_name, args.fine_level, 'f1')
        f_before = slice_at(before_name, args.fine_level, 'f2')
        f_after = slice_at(args.plotfile, args.fine_level, 'f3')
    except (OSError, RuntimeError, ValueError) as exc:
        print(f'ERROR: {exc}', file=sys.stderr)
        return 2

    old_cells = set(f_before)
    new_cells = set(f_after)
    retained = old_cells & new_cells
    added = new_cells - old_cells
    if set(f_prev) != old_cells:
        print(f'ERROR: the fine grids differ between {prev_name} and {before_name}; both '
              f'must be written on the grids the regrid replaces.', file=sys.stderr)
        return 2
    if new_cells == old_cells:
        print(f'ERROR: the fine level covers the same cells in {before_name} and '
              f'{args.plotfile}. The grids never changed, so RemakeLevel never ran and '
              f'there is nothing to test.', file=sys.stderr)
        return 2
    if not retained or not added:
        print(f'ERROR: the regrid must keep some fine cells and add others '
              f'({len(retained)} kept, {len(added)} added); each is a separate transfer.',
              file=sys.stderr)
        return 2

    # Group fine cells under the coarse cell that contains them.
    xc = sorted(c_before)
    dxc = xc[1] - xc[0]
    x0 = xc[0] - 0.5 * dxc

    def block_of(x):
        return round(xc[0] + dxc * int((x - x0) // dxc), 6)

    def blocks(cells):
        out = {}
        for x in cells:
            out.setdefault(block_of(x), []).append(x)
        return out

    ratio = args.ref_ratio ** (args.fine_level - args.coarse_level)
    kept_blocks = blocks(retained)
    added_blocks = blocks(added)
    for label, blk in (('kept', kept_blocks), ('added', added_blocks)):
        for xb, xs in blk.items():
            if len(xs) != ratio:
                print(f'ERROR: the coarse cell at x = {xb} is only partly {label} by the '
                      f'regrid ({len(xs)} of {ratio} fine cells); set the blocking factor '
                      f'so the fine grids follow coarse cells.', file=sys.stderr)
                return 2

    step = max(abs(c_before[x] - c_prev[x]) for x in c_before)
    tol_mean = args.created_tol_frac * step
    drift = min(abs(c_before[x] - c_init[x]) for x in c_before)

    def mean(field, xs):
        return sum(field[x] for x in xs) / float(len(xs))

    dev_before = {x: f_before[x] - mean(f_before, xs)
                  for xs in kept_blocks.values() for x in xs}
    structure = max(abs(v) for v in dev_before.values())
    tol_dev = args.regrid_dev_frac * structure

    print(f'{args.var}: level {args.fine_level} regridded after {before_name}: '
          f'{len(retained)} cells kept, {len(added)} added, '
          f'{len(old_cells - new_cells)} dropped')
    print(f'  largest one-step change on level {args.coarse_level}: {step:.6e}')
    print(f'  smallest drift from {initial_name}: {drift:.6e}')
    print(f'  largest sub-coarse deviation kept: {structure:.6e}')
    print(f'  tolerance, block means       : {tol_mean:.6e}')
    print(f'  tolerance, deviations        : {tol_dev:.6e}')
    if step <= 0.0 or drift <= 4.0 * tol_mean:
        print(f'ERROR: the surface had drifted only {drift:.3e} from its initial value, '
              f'against a tolerance of {tol_mean:.3e}; a level reset to the scalar would '
              f'pass. Regrid later, or drive the surface harder.', file=sys.stderr)
        return 2
    # Losing only the copy is visible only through the sub-coarse structure it drops.
    # With none to drop, that failure would pass.
    if structure <= 0.01 * step:
        print(f'ERROR: the kept fine cells deviate from their coarse-block means by at '
              f'most {structure:.3e}, too little for a restore that dropped them to be '
              f'told apart. Give the surface more sub-coarse structure (terrain).',
              file=sys.stderr)
        return 2

    failures = []
    worst_mean = max(abs(mean(f_after, xs) - (2.0 * mean(f_before, xs) - mean(f_prev, xs)))
                     for xs in kept_blocks.values())
    worst_dev = 0.0
    for xs in kept_blocks.values():
        m_after, m_before, m_prev = (mean(f, xs) for f in (f_after, f_before, f_prev))
        for x in xs:
            expected = 2.0 * (f_before[x] - m_before) - (f_prev[x] - m_prev)
            worst_dev = max(worst_dev, abs((f_after[x] - m_after) - expected))
    worst_added = max(abs(mean(f_after, xs) - (2.0 * c_before[xb] - c_prev[xb]))
                      for xb, xs in added_blocks.items())
    print(f'  kept blocks,  worst |mean - extrapolated|     : {worst_mean:.6e}')
    print(f'  kept cells,   worst |deviation - extrapolated|: {worst_dev:.6e}')
    print(f'  added blocks, worst |mean - extrapolated parent|: {worst_added:.6e}')
    if worst_mean > tol_mean:
        failures.append('the kept fine cells did not carry on from the surface they had '
                        'reached (the regrid reset them; the retain/restore in '
                        'RemakeLevel is missing)')
    if worst_dev > tol_dev:
        failures.append('the kept fine cells lost their sub-coarse structure (they were '
                        're-interpolated from the parent instead of copied from the '
                        'retained fine field)')
    if worst_added > tol_mean:
        failures.append('the newly covered fine cells did not start from the parent '
                        '(RemakeLevel did not interpolate them from the coarse level)')
    for msg in failures:
        print(f'FAIL: {msg}.', file=sys.stderr)
    if failures:
        return 1
    print('PASS: the regrid kept the fine surface and started the added cells from the parent.')
    return 0


def check_nest_like_uncovered(args):
    """Assert a shallow nest's skin follows the uncovered coarse skin.

    A shallow nest does not sweep. Its surface energy balance runs on the parent's
    downwelling fluxes at the ground, with its own albedo, emissivity and skin
    temperature. In a horizontally uniform case that gives the nest the skin the
    coarse level computes where nothing covers it, which the sweep drives directly.

    Asserts, on a 1-d x slice:
    - the uncovered coarse cells moved away from --nest-like-uncovered (the
      initial erf.rad_t_sfc), so the comparison is not between two constants;
    - every fine cell matches the mean of the uncovered coarse cells to
      --nest-tol-frac of that change;
    - every covered coarse cell equals the mean of its fine cells on the slice to
      --tol (the average-down ran). The fine skin differs from the uncovered one
      only by the time splitting of the subcycled nest, so this is a round-off
      test, which a coarse level that kept its own skin under the nest misses
      by that splitting difference.

    Subcycling the nest in time moves its skin by much less than the 1 % default;
    a frozen nest misses by the whole change, and a nest that absorbs the
    shortwave without its albedo misses by about 40 % of it.
    """
    initial = args.nest_like_uncovered
    try:
        xc, coarse = extract(args.fextract, args.plotfile, args.var,
                             args.coarse_level, f'{args.scratch_prefix}_nest_c.txt')
        xf, fine = extract(args.fextract, args.plotfile, args.var,
                           args.fine_level, f'{args.scratch_prefix}_nest_f.txt')
    except (OSError, RuntimeError, ValueError) as exc:
        print(f'ERROR: {exc}', file=sys.stderr)
        return 2
    if len(xc) < 2:
        print('ERROR: the coarse slice has fewer than two cells.', file=sys.stderr)
        return 2
    dxc = xc[1] - xc[0]
    x0 = xc[0] - 0.5 * dxc
    covered = {int((x - x0) // dxc) for x in xf}
    uncovered = [v for i, v in enumerate(coarse) if i not in covered]
    if not fine or not uncovered:
        print(f'ERROR: level {args.fine_level} must cover part of the slice, not none or '
              f'all of it ({len(fine)} fine cells, {len(uncovered)} uncovered coarse '
              f'cells).', file=sys.stderr)
        return 2
    ref = sum(uncovered) / float(len(uncovered))
    children = {}
    for x, v in zip(xf, fine):
        children.setdefault(int((x - x0) // dxc), []).append(v)
    avg_miss = max(abs(coarse[i] - sum(vs) / float(len(vs))) for i, vs in children.items())
    change = abs(ref - initial)
    tol = args.nest_tol_frac * change
    worst = max(abs(v - ref) for v in fine)
    print(f'{args.var}: {len(fine)} cells on level {args.fine_level}, '
          f'{len(uncovered)} uncovered cells on level {args.coarse_level}')
    print(f'  uncovered mean            : {ref!r} (change from {initial}: {change:.6e})')
    print(f'  worst |fine - uncovered|  : {worst:.6e}')
    print(f'  tolerance                 : {tol:.6e}')
    print(f'  worst |covered - mean(fine)| : {avg_miss:.6e} (tolerance {args.tol:.1e})')
    if change <= args.tol:
        print(f'ERROR: the uncovered coarse skin moved only {change:.3e} from {initial}; '
              f'the comparison would be between two constants. Drive the surface harder.',
              file=sys.stderr)
        return 2
    if worst > tol:
        print(f'FAIL: the level-{args.fine_level} skin does not follow the uncovered '
              f'level-{args.coarse_level} skin. The nest surface energy balance did not '
              f'run, or did not use the same net fluxes.', file=sys.stderr)
        return 1
    if avg_miss > args.tol:
        print(f'FAIL: a level-{args.coarse_level} cell under level {args.fine_level} is not '
              f'the mean of its fine cells: the nest skin was not averaged down.',
              file=sys.stderr)
        return 1
    print('PASS: the shallow nest skin follows the uncovered coarse skin and is averaged '
          'down.')
    return 0


def check_skin_to_surface_layer(args):
    """Assert the zlo surface layer takes its surface temperature from the skin.

    With erf.radiation.seb_surface_layer_uses_skin = true, ERF::set_surface_layer_skin
    hands each level's skin temperature to the surface layer before update_fluxes,
    and the surface layer converts it to a potential temperature with the surface
    pressure. So the t_surf that --plotfile holds is the skin that the output one step
    before (--skin-to-surface-layer PREV) holds:

        t_surf(n) = T_s(n-1) (p0 / p_sfc(n-1))^(R_d / c_p)

    Asserted, to --theta-rtol relative, on every cell of --fine-level and on every
    --coarse-level cell the fine level does not cover, along a 1-d x slice. Both
    groups must be non-empty. The fine level must exist in PREV: a level created in
    between has no skin from the step before. A regrid between the two outputs is not
    detected, so the deck must keep the fine grids fixed (no erf.regrid_int).

    A level whose surface layer keeps its own temperature holds erf.most.pot_surf_temp
    (--most-surf-temp) instead. The check refuses to run (exit 2) unless the skin as a
    potential temperature sits at least 10 tolerances away from that value on every
    compared cell, so that case always fails.

    Needs the 2-d outputs t_surf, seb_t_sfc and surf_pres, and no subcycling of the
    fine level (erf.dt_ref_ratio = 1): with substeps the fine t_surf at an output comes
    from the skin of the last substep, which no output holds.
    """
    prev = args.skin_to_surface_layer
    if finest_level(prev) < args.fine_level or finest_level(args.plotfile) < args.fine_level:
        print(f'ERROR: {prev} and {args.plotfile} must both hold level {args.fine_level}.',
              file=sys.stderr)
        return 2

    def slice_at(name, var, level, tag):
        coords, values = extract(args.fextract, name, var, level,
                                 f'{args.scratch_prefix}_sl_{tag}.txt')
        return {round(x, 6): v for x, v in zip(coords, values)}

    try:
        fields = {}
        for level in (args.coarse_level, args.fine_level):
            fields[level] = (slice_at(args.plotfile, 't_surf', level, f't{level}'),
                             slice_at(prev, args.var, level, f's{level}'),
                             slice_at(prev, 'surf_pres', level, f'p{level}'))
    except (OSError, RuntimeError, ValueError) as exc:
        print(f'ERROR: {exc}', file=sys.stderr)
        return 2

    # Coarse cells under the fine level: their t_surf is the coarse surface layer's,
    # which reads the averaged-down skin, so they are left to the average-down check.
    xc = sorted(fields[args.coarse_level][0])
    if len(xc) < 2:
        print('ERROR: the coarse slice has fewer than two cells.', file=sys.stderr)
        return 2
    dxc = xc[1] - xc[0]
    x0 = xc[0] - 0.5 * dxc
    covered = {int((x - x0) // dxc) for x in fields[args.fine_level][0]}
    cells = {args.fine_level: sorted(fields[args.fine_level][0]),
             args.coarse_level: [x for x in xc if int((x - x0) // dxc) not in covered]}

    kappa = RD / CP
    failures = []
    for level in (args.fine_level, args.coarse_level):
        t_surf, t_skin, p_sfc = fields[level]
        xs = [x for x in cells[level] if x in t_skin and x in p_sfc]
        if not xs or len(xs) != len(cells[level]):
            print(f'ERROR: level {level}: {len(cells[level])} cells to compare, of which '
                  f'{len(xs)} have a skin and surface pressure in {prev}.', file=sys.stderr)
            return 2
        worst = 0.0
        margin = float('inf')
        for x in xs:
            theta = t_skin[x] * (P0 / p_sfc[x]) ** kappa
            worst = max(worst, abs(t_surf[x] - theta) / theta)
            margin = min(margin, abs(theta - args.most_surf_temp) / theta)
        label = 'uncovered cells' if level == args.coarse_level else 'cells'
        print(f't_surf on level {level}, {len(xs)} {label}:')
        print(f'  worst |t_surf - T_s(prev) (p0/p_sfc)^kappa| / theta : {worst:.6e}')
        print(f'  smallest |theta - most.pot_surf_temp| / theta       : {margin:.6e}')
        print(f'  tolerance                                           : {args.theta_rtol:.1e}')
        if margin <= 10.0 * args.theta_rtol:
            print(f'ERROR: on level {level} the skin as a potential temperature comes within '
                  f'{margin:.3e} of erf.most.pot_surf_temp = {args.most_surf_temp}; a surface '
                  f'layer that kept its own temperature would pass. Start the skin farther '
                  f'from it.', file=sys.stderr)
            return 2
        if worst > args.theta_rtol:
            failures.append(level)
    for level in failures:
        print(f'FAIL: the level-{level} surface layer does not take its surface temperature '
              f'from the level-{level} skin of the step before (it keeps its own, or reads '
              f'another level\'s).', file=sys.stderr)
    if failures:
        return 1
    print('PASS: the surface layer takes the skin of the step before on the fine level and '
          'on the uncovered coarse cells.')
    return 0


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('--plotfile', required=True,
                        help='2-d plotfile holding the surface state')
    parser.add_argument('--fextract', required=True,
                        help='path to the amrex_fextract executable')
    parser.add_argument('--var', default='seb_t_sfc',
                        help='variable to check (default: seb_t_sfc)')
    parser.add_argument('--coarse-level', type=int, default=0)
    parser.add_argument('--fine-level', type=int, default=1)
    parser.add_argument('--ref-ratio', type=int, default=2,
                        help='refinement ratio in the slice direction')
    parser.add_argument('--tol', type=float, default=1.0e-8,
                        help='absolute tolerance; a round-off bound, not a '
                             'physical one (default: 1e-8)')
    parser.add_argument('--scratch-prefix', default='seb_parity_slice',
                        help='prefix for the slice files this writes')
    parser.add_argument('--nest-like-uncovered', type=float, default=None, metavar='T0',
                        help='instead of comparing levels, assert a shallow fine level '
                             'that covers part of the slice holds the skin of the '
                             'uncovered coarse cells, which moved away from T0 (the '
                             'initial erf.rad_t_sfc). For horizontally uniform cases.')
    parser.add_argument('--nest-tol-frac', type=float, default=0.01,
                        help='tolerance for --nest-like-uncovered, as a fraction of the '
                             'uncovered skin change from T0 (default: 0.01)')
    parser.add_argument('--created-from', default=None, metavar='INITIAL,PREV,BEFORE',
                        help='instead of comparing levels, assert the fine level in '
                             '--plotfile, created one step after BEFORE, started from the '
                             'coarse surface rather than the erf.rad_t_sfc scalar. The '
                             'three 2-d plotfiles hold the coarse level only.')
    parser.add_argument('--created-tol-frac', type=float, default=0.25,
                        help='tolerance for --created-from, as a fraction of the '
                             'largest one-step change of the coarse surface (default: 0.25)')
    parser.add_argument('--regridded-from', default=None, metavar='INITIAL,PREV,BEFORE',
                        help='instead of comparing levels, assert a regrid that moved the '
                             'fine grids, after BEFORE, kept the fine surface state and '
                             'started the newly covered cells from the coarse surface. '
                             'PREV and BEFORE hold the fine level on the old grids; '
                             '--created-tol-frac sets the tolerance on block means.')
    parser.add_argument('--regrid-dev-frac', type=float, default=0.1,
                        help='tolerance for --regridded-from on each kept fine cell\'s '
                             'deviation from its coarse-block mean, as a fraction of the '
                             'largest such deviation at BEFORE (default: 0.1)')
    parser.add_argument('--skin-to-surface-layer', default=None, metavar='PREV',
                        help='also assert the surface layer\'s t_surf in --plotfile is the '
                             'skin of the 2-d plotfile PREV, written one step before, as '
                             'a potential temperature, on the fine level and the uncovered '
                             'coarse cells. Runs after --nest-like-uncovered, if given.')
    parser.add_argument('--theta-rtol', type=float, default=None,
                        help='relative tolerance of --skin-to-surface-layer (default: 1e-6)')
    parser.add_argument('--most-surf-temp', type=float, default=None,
                        help='erf.most.pot_surf_temp of the deck [K], the t_surf of an '
                             'uncoupled surface layer; required with '
                             '--skin-to-surface-layer')
    args = parser.parse_args()

    if args.ref_ratio < 2:
        parser.error('--ref-ratio must be at least 2')
    if args.fine_level <= args.coarse_level:
        parser.error('--fine-level must be above --coarse-level')
    if args.tol <= 0.0:
        parser.error('--tol must be positive')
    if sum(a is not None for a in (args.created_from, args.regridded_from,
                                   args.nest_like_uncovered)) > 1:
        parser.error('--created-from, --regridded-from and --nest-like-uncovered are '
                     'separate checks')
    if not 0.0 < args.nest_tol_frac < 1.0:
        parser.error('--nest-tol-frac must lie strictly between 0 and 1')
    if not 0.0 < args.created_tol_frac < 1.0:
        parser.error('--created-tol-frac must lie strictly between 0 and 1')
    if not 0.0 < args.regrid_dev_frac < 1.0:
        parser.error('--regrid-dev-frac must lie strictly between 0 and 1')
    if args.skin_to_surface_layer is None:
        if args.theta_rtol is not None or args.most_surf_temp is not None:
            parser.error('--theta-rtol and --most-surf-temp are used only with '
                         '--skin-to-surface-layer')
    else:
        if args.theta_rtol is None:
            args.theta_rtol = 1.0e-6
        if not 0.0 < args.theta_rtol < 1.0e-2:
            parser.error('--theta-rtol must lie strictly between 0 and 1e-2')
        if args.most_surf_temp is None:
            parser.error('--skin-to-surface-layer needs --most-surf-temp '
                         '(the deck\'s erf.most.pot_surf_temp)')
        if not args.most_surf_temp > 0.0:
            parser.error('--most-surf-temp must be a positive temperature [K]')
    if args.skin_to_surface_layer is not None and (args.created_from is not None or
                                                   args.regridded_from is not None):
        parser.error('--skin-to-surface-layer combines with --nest-like-uncovered only')

    # The fine level covers only part of the domain here, so this check does its own
    # extraction rather than the whole-domain slices below.
    if args.regridded_from is not None:
        return check_regridded_from(args)
    if args.nest_like_uncovered is not None:
        status = check_nest_like_uncovered(args)
        if args.skin_to_surface_layer is None:
            return status
        # Both run, so a failure of one does not hide the result of the other. A check
        # that could not run (2) outranks a failure (1).
        statuses = (status, check_skin_to_surface_layer(args))
        return 2 if 2 in statuses else max(statuses)
    if args.skin_to_surface_layer is not None:
        return check_skin_to_surface_layer(args)

    try:
        _, coarse = extract(args.fextract, args.plotfile, args.var,
                            args.coarse_level, f'{args.scratch_prefix}_c.txt')
        _, fine = extract(args.fextract, args.plotfile, args.var,
                          args.fine_level, f'{args.scratch_prefix}_f.txt')
    except (OSError, RuntimeError, ValueError) as exc:
        print(f'ERROR: {exc}', file=sys.stderr)
        return 2

    ratio = args.ref_ratio ** (args.fine_level - args.coarse_level)
    if len(fine) != ratio * len(coarse):
        print(f'ERROR: level {args.fine_level} has {len(fine)} points but level '
              f'{args.coarse_level} has {len(coarse)}; expected a factor of '
              f'{ratio}. The fine level must cover the whole domain for this '
              f'check to be meaningful.', file=sys.stderr)
        return 2

    if args.created_from is not None:
        return check_created_from(args, fine, ratio)

    # A field that never leaves its initial value would satisfy the invariant
    # trivially, so refuse to report success on one.
    spread = max(fine) - min(fine)
    if spread <= args.tol:
        print(f'ERROR: {args.var} varies by only {spread:.3e} across level '
              f'{args.fine_level}, at or below the tolerance {args.tol:.3e}. '
              f'The field is uniform, so the check would pass on any transfer '
              f'-- and prove nothing. Fix the case, not the tolerance.',
              file=sys.stderr)
        return 2

    worst = 0.0
    worst_i = 0
    for i, c_val in enumerate(coarse):
        block = fine[i * ratio:(i + 1) * ratio]
        expected = sum(block) / float(ratio)
        err = abs(c_val - expected)
        if err > worst:
            worst, worst_i = err, i

    print(f'{args.var}: {len(coarse)} coarse cells vs level {args.fine_level}, '
          f'ref_ratio {ratio}')
    print(f'  field spread on the fine level : {spread:.6e}')
    print(f'  worst |coarse - mean(fine)|    : {worst:.6e} at i = {worst_i}')
    print(f'  tolerance                      : {args.tol:.6e}')

    if worst > args.tol:
        print(f'FAIL: level {args.coarse_level} does not hold the average of '
              f'level {args.fine_level}. The prognostic surface state was not '
              f'averaged down, so the levels disagree about the ground they '
              f'share.', file=sys.stderr)
        return 1

    print('PASS: the coarse surface state is the average of the fine one.')
    return 0


if __name__ == '__main__':
    sys.exit(main())
