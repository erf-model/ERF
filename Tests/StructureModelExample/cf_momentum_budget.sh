#!/bin/sh
# The composite momentum budget across coarse/fine faces on the example structure model: one
# point pushes on still air with F = 50 N along x from a refined level 1 (ratio 2, two-way
# coupling).  Under two-way coupling on a flat mesh the fine level advances the momentum on its
# x- and y- coarse/fine faces itself, with the composite pressure gradient (ERF_CFFineMomentum.cpp).
#
# usage: cf_momentum_budget.sh "<mpi launcher>" <erf_exec> <fvolumesum> <fcompare> <rel_tol>
#                              ["<more inputs>" <steps>]
#
# The run goes to t = 4 s in <steps> steps of level 0 (16 by default, with the deck's dt), with
# <more inputs> added (for instance another time integrator on each level and the dt it needs).
#
# Run from a directory that holds inputs_structure_example. For a patch whose coarse/fine faces
# are normal to the force (x 4-11) and for a cube (x, y, z 4-11) it checks
#   1. that the composite integral of x_velocity at t = 4 s is F t / rho_0 = 200 m^4/s to rel_tol
#      relative: the pressure of each cell pushes on its faces with equal and opposite impulses,
#      also across the coarse/fine faces, where the gradient is the adjoint of the composite
#      divergence and the fine faces apply the coarse pressure outside them as the coarse level
#      applied it in its substeps (ERF::cf_fine_momentum_targets);
#   2. that a restart from the mid-run checkpoint gives the same final plotfile, bit for bit.
# With a level without acoustic substeps the fine faces apply, on their last RK stage, the coarse
# pressure as that level applied it (ERF::cf_fine_momentum_gradp).
set -e
MPI=$1
EXE=$2
FVS=$3
FCMP=$4
TOL=$5
MORE=${6:-}
STEPS=${7:-16}
HALF=$((STEPS / 2))
PLT=$(printf "plt%05d" "$STEPS")
CHK=$(printf "chk%05d" "$HALF")

COMMON="max_step=$STEPS erf.plot_int_1=$STEPS structure.example.epsilon=25 amr.max_level=1 erf.dt_ref_ratio=2"
COMMON="$COMMON erf.coupling_type=TwoWay structure.example.level=1 erf.refinement_indicators=box1"
COMMON="$COMMON erf.box1.max_level=1 amrex.call_addr2line=0 $MORE"

run () {  # the launcher is quoted for the shell (it may hold a path with spaces)
    eval "$MPI \"\$EXE\" $*"
}

one_case () {  # name, low and high corner of the patch in level-0 cells
    name=$1
    box="erf.box1.in_box_lo_indices_crse=$2 erf.box1.in_box_hi_indices_crse=$3"
    rm -rf "$name"
    mkdir -p "$name/rst"
    cd "$name"
    run ../inputs_structure_example $COMMON $box erf.check_int=$HALF > run.log 2>&1
    integral=$("$FVS" -v x_velocity "$PLT" | awk '/integral of x_velocity/ { print $NF }')
    awk -v n="$name" -v b="$integral" -v tol="$TOL" 'BEGIN {
        e = 200.0; d = b - e; if (d < 0) { d = -d }
        printf "%s: integral of x_velocity = %s, relative error = %.3e (tolerance %s)\n", n, b, (b - e) / e, tol
        exit !(d < tol * e) }'
    cd rst
    run ../../inputs_structure_example $COMMON $box erf.check_int=-1 erf.restart=../$CHK > ../restart.log 2>&1
    cd ..
    "$FCMP" -r 0 --abs_tol 0 "$PLT" "rst/$PLT"
    cd ..
}

one_case normal "4 0 0" "11 15 15"
one_case cube   "4 4 4" "11 11 11"
