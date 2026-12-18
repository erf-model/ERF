#!/bin/bash
# Checks run inside an erf-portable or erf-portable-arm image. build_erf_container.sh runs it after the build; run it yourself with
#   <engine> run --rm <image> /opt/erf/check/check_image.sh
# For every executable present in /opt/erf/bin:
#  1. every library it links is found (ldd; libcuda.so.1, the NVIDIA driver library, comes from the GPU runtime);
#  2. --validate-input accepts the regression deck in /opt/erf/check/inputs (erf_cuda: only with ERF_CHECK_GPU=1);
#  3. erf_full and erf_min: a 2-step run on 1 rank and on 4, each writing a plotfile with its job_info, and fcompare finds the two equal;
#  4. erf_cuda: built for sm_80 only (/pins/cuobjdump.txt); with ERF_CHECK_GPU=1, on a GPU node, also a 2-step run on 1 rank;
#  5. the physics variant (build_erf_container.sh --physics), if present: its recorded configuration has FFT and particles on;
#     erf_full_physics links FFTW, and erf_cuda_physics links cuFFT and is built for sm_80 only; with the decks mounted (ERF_CHECK_DECKS,
#     below), erf_full_physics runs one step of the FFT deck and of the particle deck, the particle run writing its particles into the
#     plotfile, and with ERF_CHECK_GPU=1 erf_cuda_physics runs the same two decks;
#  6. no case data in the image: no NetCDF, GRIB, wrfinput, wrfbdy or met_em file and no plotfile under /opt or /pins.
# The physics decks are not in the image (it carries no case data): build_erf_container.sh mounts them from the ERF source and sets
# ERF_CHECK_DECKS to their directory (inputs_fft, inputs_particles). Without it the physics runs are skipped, and say so.
# Prints CHECK PASS or CHECK FAIL last; exit 0 only on PASS.
#
# check_image.sh --variant-check FILE.cmake [--context DIR]..., outside an image: reads a physics feature cache, following its include()s
# in order, as cmake -C does (the first CACHE set of a name wins, unless a later one has FORCE or is INTERNAL, which implies FORCE),
# and prints VARIANT PASS if
# ERF_ENABLE_FFT and ERF_ENABLE_PARTICLES are both ON and no data file (as in 6) is in the cache's directory or a --context directory
# (what a build copies into an image); otherwise VARIANT FAIL naming each setting or file, exit 1. A line it cannot read also fails,
# among them a value cmake would expand (${...}), a quoted value or a list.
set -u

data_files() {  # dir...: print every NetCDF, GRIB, wrfinput, wrfbdy or met_em file, and every plotfile directory, under the dirs
  find "$@" -type f \( -iname '*.nc' -o -iname '*.nc4' -o -iname '*.grib' -o -iname '*.grib2' -o -iname '*.grb' -o -iname '*.grb2' \
    -o -name 'wrfinput*' -o -name 'wrfbdy*' -o -name 'met_em*' \) -print 2>/dev/null
  find "$@" -type f -name Header -print 2>/dev/null | while IFS= read -r h; do [ -d "$(dirname "$h")/Level_0" ] && dirname "$h"; done
}

variant_check() {  # file
  declare -A val=()
  local bad_lines=0
  read_cache() {  # file
    local f=$1 line name rest dir; dir=$(dirname "$f")
    [ -f "$f" ] || { echo "VARIANT FAIL: $f not found"; bad_lines=1; return; }
    while IFS= read -r line || [ -n "$line" ]; do
      line=${line%%#*}; line=$(echo "$line" | sed 's/^[[:space:]]*//; s/[[:space:]]*$//')
      [ -z "$line" ] && continue
      if [[ $line =~ ^include\(\$\{CMAKE_CURRENT_LIST_DIR\}/([A-Za-z0-9_.-]+\.cmake)\)$ ]]; then
        read_cache "$dir/${BASH_REMATCH[1]}"
      elif [[ $line =~ ^set\(([A-Za-z0-9_]+)[[:space:]]+([A-Za-z0-9_.+/-]+)[[:space:]]+CACHE[[:space:]]+([A-Z]+)[[:space:]]+\"[^\"]*\"([[:space:]]+FORCE)?\)$ ]]; then
        name=${BASH_REMATCH[1]}
        # a CACHE INTERNAL entry implies FORCE: it overwrites an earlier value as FORCE does
        if [ -n "${BASH_REMATCH[4]}" ] || [ "${BASH_REMATCH[3]}" = INTERNAL ] || [ -z "${val[$name]+x}" ]; then val[$name]=${BASH_REMATCH[2]}; fi
      else
        echo "VARIANT FAIL: cannot read this line of $f: $line"; bad_lines=1
      fi
    done < "$f"
  }
  read_cache "$1"
  local cache=$1 v ok=$bad_lines file dirs=("$(dirname "$1")")
  shift
  while [ $# -gt 0 ]; do
    case $1 in
      --context) [ -d "${2:-}" ] || { echo "VARIANT FAIL: --context ${2:-} is not a directory"; return 1; }; dirs+=("$2"); shift 2 ;;
      *) echo "VARIANT FAIL: unknown argument $1"; return 1 ;;
    esac
  done
  while IFS= read -r file; do
    [ -n "$file" ] && { echo "VARIANT FAIL: data file $file (an image carries no case data)"; ok=1; }
  done < <(data_files "${dirs[@]}")
  for v in ERF_ENABLE_FFT ERF_ENABLE_PARTICLES; do
    case "${val[$v]:-unset}" in
      [Oo][Nn]|[Tt][Rr][Uu][Ee]|1|[Yy][Ee][Ss]|[Yy]) echo "$v ON" ;;
      *) echo "VARIANT FAIL: $v is ${val[$v]:-unset} in $cache (as cmake -C reads it)"; ok=1 ;;
    esac
  done
  [ $ok -eq 0 ] && echo "VARIANT PASS $cache"
  return $ok
}
if [ "${1:-}" = --variant-check ]; then shift; variant_check "${1:?--variant-check FILE.cmake}" "${@:2}"; exit $?; fi

bin=/opt/erf/bin; deck=/opt/erf/check/inputs; fcomp=$bin/fcompare
work=$(mktemp -d); cd "$work" || exit 1
fail=0
step() { echo "== $*"; }
bad() { echo "FAIL: $*"; fail=1; }

step "build"; cat /pins/commits.txt; for f in /pins/erf_*.build.txt; do echo "-- $f"; grep -E '^(executable|ERF_ENABLE_(CUDA|RRTMGP|NOAHMP|HDF5|NETCDF|FFT|PARTICLES)|AMReX_CUDA_ARCH) ' "$f"; done
exes=$(cd $bin && ls erf_full erf_min erf_cuda erf_full_physics erf_cuda_physics 2>/dev/null)
[ -n "$exes" ] || bad "no erf_* executable in $bin"
step "libraries"
for e in $exes fcompare; do
  [ -x "$bin/$e" ] || { bad "$bin/$e missing"; continue; }
  if ldd "$bin/$e" | grep 'not found' | grep -v 'libcuda\.so\.1 '; then bad "$e has a library that is not found"; else echo "$e: all found"; fi
done

validate() {  # exe
  "$bin/$1" --validate-input "$deck" --format=json > "validate_$1.json" 2>&1; local rc=$?
  if [ $rc -ne 0 ] || ! grep -q '"status":"passed"' "validate_$1.json"; then bad "$1 --validate-input exit $rc"; tail -5 "validate_$1.json"; else echo "$1: passed"; fi
}
run() {  # exe name ranks
  local exe=$1 name=$2 np=$3 launch=()
  [ "$np" -gt 1 ] && launch=(mpirun -np "$np")
  "${launch[@]}" "$bin/$exe" "$deck" max_step=2 erf.plot_int_1=2 erf.plot_file_1="$name/plt" erf.check_int=-1 amr.v=0 erf.v=0 > "$name.log" 2>&1
  local rc=$?
  if [ $rc -ne 0 ]; then bad "$name exit $rc"; tail -5 "$name.log"; return 1; fi
  grep -q 'Coarse STEP 2 ends' "$name.log" || { bad "$name did not reach step 2"; return 1; }
  [ -f "$name/plt00002/job_info" ] || { bad "$name wrote no plotfile with a job_info"; return 1; }
  echo "$name: exit 0, plotfile $name/plt00002"
}
decks=${ERF_CHECK_DECKS:-}
physics_config() {  # exe
  local p=/pins/$1.build.txt
  if grep -qx 'ERF_ENABLE_FFT ON' "$p" && grep -qx 'ERF_ENABLE_PARTICLES ON' "$p"; then echo "$1: FFT and particles on"; else bad "$1 was not configured with FFT and particles ($p)"; fi
}
run_one() {  # exe name deck: one step, writing a plotfile
  local exe=$1 name=$2
  "$bin/$exe" "$3" max_step=1 erf.plot_int_1=1 erf.plot_file_1="$name/plt" erf.check_int=-1 amr.v=0 erf.v=0 > "$name.log" 2>&1
  local rc=$?
  if [ $rc -ne 0 ]; then bad "$name exit $rc"; tail -5 "$name.log"; return 1; fi
  grep -q 'Coarse STEP 1 ends' "$name.log" || { bad "$name did not reach step 1"; return 1; }
  [ -f "$name/plt00001/job_info" ] || { bad "$name wrote no plotfile with a job_info"; return 1; }
  echo "$name: exit 0, plotfile $name/plt00001"
}
physics_runs() {  # exe prefix
  if [ -z "$decks" ] || [ ! -f "$decks/inputs_fft" ] || [ ! -f "$decks/inputs_particles" ]; then
    echo "SKIP: $1 FFT and particle runs (mount the decks and set ERF_CHECK_DECKS; build_erf_container.sh does)"; return
  fi
  run_one "$1" "${2}_fft" "$decks/inputs_fft"
  if run_one "$1" "${2}_particles" "$decks/inputs_particles"; then
    [ -f "${2}_particles/plt00001/tracer_particles/Header" ] && echo "$1: particles in the plotfile" || bad "$1 wrote no particles into its plotfile (plt00001/tracer_particles)"
  fi
}

for e in $exes; do
  step "$e"
  case $e in
    erf_cuda)
      if grep -q 'sm_80' /pins/cuobjdump.txt && ! grep -v 'sm_80' /pins/cuobjdump.txt | grep -q '\.cubin'; then echo "erf_cuda: sm_80 only"; else bad "erf_cuda is not sm_80 only"; fi
      # erf_cuda links the NVIDIA driver library, so it starts only where a GPU runtime supplies it.
      if [ "${ERF_CHECK_GPU:-0}" = 1 ]; then validate erf_cuda; run erf_cuda gpu_np1 1; else echo "SKIP: erf_cuda validate and run (set ERF_CHECK_GPU=1 on a GPU node)"; fi ;;
    erf_full_physics)
      physics_config "$e"
      if ldd "$bin/$e" | grep -q libfftw3; then echo "$e: links FFTW"; else bad "$e does not link FFTW"; fi
      validate "$e"
      physics_runs "$e" "$e" ;;
    erf_cuda_physics)
      physics_config "$e"
      if ldd "$bin/$e" | grep -q libcufft; then echo "$e: links cuFFT"; else bad "$e does not link cuFFT"; fi
      if grep -q 'sm_80' /pins/cuobjdump_physics.txt && ! grep -v 'sm_80' /pins/cuobjdump_physics.txt | grep -q '\.cubin'; then echo "$e: sm_80 only"; else bad "$e is not sm_80 only"; fi
      if [ "${ERF_CHECK_GPU:-0}" = 1 ]; then validate "$e"; physics_runs "$e" gpu_physics; else echo "SKIP: $e validate and runs (set ERF_CHECK_GPU=1 on a GPU node)"; fi ;;
    *)
      validate "$e"
      r1=0; r4=0
      run "$e" "${e}_np1" 1 || r1=1
      run "$e" "${e}_np4" 4 || r4=1
      if [ $r1 -eq 0 ] && [ $r4 -eq 0 ]; then
        # -a: the 4-rank run splits the domain into more boxes, so the BoxArrays differ while covering the same domain.
        if "$fcomp" -a "${e}_np1/plt00002" "${e}_np4/plt00002" > "fcompare_$e.txt" 2>&1; then echo "$e: 1 and 4 ranks equal"; else bad "$e: the 1-rank and 4-rank plotfiles differ"; tail -8 "fcompare_$e.txt"; fi
      fi ;;
  esac
done

step "no case data"
found=$(data_files /opt /pins)
if [ -n "$found" ]; then bad "case data in the image:"; echo "$found"; else echo "no data files under /opt or /pins"; fi

cd / && rm -rf "$work"
[ $fail -eq 0 ] && echo "CHECK PASS" || echo "CHECK FAIL"
exit $fail
