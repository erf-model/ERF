#!/bin/bash
# Checks run inside an erf-portable or erf-portable-arm image. build_erf_container.sh runs it after the build; run it yourself with
#   <engine> run --rm <image> /opt/erf/check/check_image.sh
# For every executable present in /opt/erf/bin:
#  1. every library it links is found (ldd; libcuda.so.1, the NVIDIA driver library, comes from the GPU runtime);
#  2. --validate-input accepts the regression deck in /opt/erf/check/inputs (erf_cuda: only with ERF_CHECK_GPU=1);
#  3. erf_full and erf_min: a 2-step run on 1 rank and on 4, each writing a plotfile with its job_info, and fcompare finds the two equal;
#  4. erf_cuda: built for sm_80 only (/pins/cuobjdump.txt); with ERF_CHECK_GPU=1, on a GPU node, also a 2-step run on 1 rank.
# Prints CHECK PASS or CHECK FAIL last; exit 0 only on PASS.
set -u
bin=/opt/erf/bin; deck=/opt/erf/check/inputs; fcomp=$bin/fcompare
work=$(mktemp -d); cd "$work" || exit 1
fail=0
step() { echo "== $*"; }
bad() { echo "FAIL: $*"; fail=1; }

step "build"; cat /pins/commits.txt; for f in /pins/erf_*.build.txt; do echo "-- $f"; grep -E '^(executable|ERF_ENABLE_(CUDA|RRTMGP|NOAHMP|HDF5|NETCDF|FFT)|AMReX_CUDA_ARCH) ' "$f"; done
exes=$(cd $bin && ls erf_full erf_min erf_cuda 2>/dev/null)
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

for e in $exes; do
  step "$e"
  case $e in
    erf_cuda)
      if grep -q 'sm_80' /pins/cuobjdump.txt && ! grep -v 'sm_80' /pins/cuobjdump.txt | grep -q '\.cubin'; then echo "erf_cuda: sm_80 only"; else bad "erf_cuda is not sm_80 only"; fi
      # erf_cuda links the NVIDIA driver library, so it starts only where a GPU runtime supplies it.
      if [ "${ERF_CHECK_GPU:-0}" = 1 ]; then validate erf_cuda; run erf_cuda gpu_np1 1; else echo "SKIP: erf_cuda validate and run (set ERF_CHECK_GPU=1 on a GPU node)"; fi ;;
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

cd / && rm -rf "$work"
[ $fail -eq 0 ] && echo "CHECK PASS" || echo "CHECK FAIL"
exit $fail
