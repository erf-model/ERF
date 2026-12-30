#!/bin/sh
# The radiation view of the structure coupling (StructureStep::radiation) on the example
# structure model, which prints each step the horizontal means of the fluxes it is handed.
#
# usage: radiation_view.sh "<mpi launcher>" <erf_exec>
#
# Run from a directory that holds inputs_structure_example. The deck's still box is run with the
# two-stream radiation, the sun fixed at a zenith angle of 60 degrees (cosine 0.5) and a total
# solar irradiance of 1361 W/m2, so the shortwave down through the top of the model is
# 1361 x 0.5 = 680.5 W/m2 whatever the air below does. Each of the deck's 16 layers has a
# shortwave optical depth of 0.00625 (the model's default is an optical depth per layer, the
# same in every layer) and, with the default single-scattering albedo of 0, the air does not
# scatter, so the shortwave down at the ground is the beam's,
# 680.5 exp(-16 x 0.00625 / 0.5) = 557.1462775 W/m2. It checks
#   1. a run of 4 steps: no radiation line on the first step (ERF's radiation call follows the
#      model's advance, so there are no fluxes yet), one on each of the 3 steps after it, each
#      with 680.5 W/m2 at the top and 557.1462775 W/m2 at the ground to 1e-6 relative, and a
#      longwave down at the ground above 0;
#   2. a restart from the checkpoint of step 2: no line on its first step (the fluxes are not
#      in the checkpoint), and on its second the line of the uninterrupted run, digit for digit;
#   3. the same run with erf.radiation.sw_enabled = false: the view marks the shortwave as not
#      computed (the example then prints -1 for it), and the longwave stays;
#   4. the same run with erf.radiation_model = Simple, which fills no component fluxes, and
#      without a radiation model: no line.
set -e
MPI=$1
EXE=$2
RAD="erf.radiation_model=TwoStream erf.radiation.sw_enabled=true erf.radiation.lw_enabled=true erf.radiation.tau_per_layer=0.00625 erf.radiation.tau_lw_per_layer=1.0 erf.fixed_solar_zenith_angle=0.5 erf.fixed_total_solar_irradiance=1361.0 erf.rad_t_sfc=300.0"
COMMON="max_step=4 erf.plot_int_1=-1 erf.check_int=2 amrex.call_addr2line=0"

check () {   # <log> <lines expected> <first time expected>
    awk -v want="$2" -v first="$3" -v log_name="$1" '
        /^structure example radiation:/ {
            n++
            for (i = 1; i <= NF; i++) { if ($i == "=") { v[$(i-1)] = $(i+1) } }
            if (n == 1 && (v["t"] - first > 1e-9 || first - v["t"] > 1e-9)) { printf "%s: the first radiation line is at t = %s, not %s\n", log_name, v["t"], first; bad = 1 }
            top = v["sw_down_top"]; sfc = v["sw_down_ground"]; lw = v["lw_down_ground"]
            if (top < 680.5 * (1 - 1e-6) || top > 680.5 * (1 + 1e-6)) { printf "%s: sw_down_top = %s at t = %s, not 680.5\n", log_name, top, v["t"]; bad = 1 }
            if (sfc < 557.1462775 * (1 - 1e-6) || sfc > 557.1462775 * (1 + 1e-6)) { printf "%s: sw_down_ground = %s at t = %s, not 557.1462775\n", log_name, sfc, v["t"]; bad = 1 }
            if (!(lw > 0)) { printf "%s: lw_down_ground = %s at t = %s, not above 0\n", log_name, lw, v["t"]; bad = 1 }
        }
        END {
            if (n + 0 != want) { printf "%s: %d radiation line(s), not %d\n", log_name, n, want; bad = 1 }
            exit bad
        }' "$1"
}

run () {     # <log> <inputs...>: the launcher may hold quoted words, so it goes through eval
    log=$1; shift
    eval "$MPI \"\$EXE\" inputs_structure_example $*" > "$log" 2>&1
}

rm -rf chk0* plt0* rst
run run.log $COMMON $RAD
check run.log 3 0.25
mkdir -p rst
run restart.log $COMMON $RAD erf.restart=chk00002 erf.check_file=rst/chk
check restart.log 1 0.75
if [ "$(grep '^structure example radiation: t = 0.75 ' run.log)" != "$(grep '^structure example radiation:' restart.log)" ]; then
    echo "the restart's radiation line differs from the uninterrupted run's at t = 0.75"; exit 1
fi
# the two-stream model without its shortwave: the view says so (the example prints -1), the longwave stays
run nosw.log $COMMON $RAD erf.radiation.sw_enabled=false erf.check_int=-1
if [ "$(grep -c '^structure example radiation: .* sw_down_top = -1 sw_down_ground = -1 lw_down_ground = [1-9]' nosw.log)" != 3 ]; then
    echo "nosw.log: with erf.radiation.sw_enabled = false the view must mark the shortwave as not computed on its 3 lines"; exit 1
fi
run simple.log $COMMON erf.radiation_model=Simple erf.check_int=-1
check simple.log 0 0
run none.log $COMMON erf.check_int=-1
check none.log 0 0
grep "^structure example radiation:" run.log | tail -1
echo "radiation view: passed"
