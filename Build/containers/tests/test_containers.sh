#!/bin/bash
# Offline checks of the erf-portable physics variant (FFT and Lagrangian particles). No image is built and nothing is fetched; needs bash
# and cmake.   bash Build/containers/tests/test_containers.sh
# 1. each physics feature cache, in the cache stack build_erf_portable.sh uses, gives its base executable's settings with FFT and particles ON
#    and nothing else changed; the base caches are unchanged;
# 2. build_erf_container.sh with no --physics gives the same build command as before; --physics adds PHYSICS=1 and a -physics tag;
# 3. check_image.sh --variant-check refuses a cache without FFT or particles (as cmake reads it: the first CACHE set of a name wins);
# 4. the image recipe and check carry the variant's own checks (its recorded configuration, cuFFT, the FFT library, the particle output);
# 5. the run templates take the executable from ERF_EXE, default erf_cuda;
# 6. no case data goes into an image: --variant-check refuses data files (NetCDF, GRIB, wrfinput/wrfbdy, met_em, plotfiles) beside the
#    cache or in a --context directory, build_erf_container.sh --physics runs it on its own directory before anything else, the recipe
#    copies no inputs deck in for the variant, and check_image.sh screens the image for the same files;
# 7. the physics builds come before the erf_cuda build removes the source, erf_cuda_physics's sm_80 check is in the recipe, the checks
#    mount the physics decks from an absolute context path (also for a relative CONTEXT_DIR), and the variant check refuses a later
#    FORCE, a later CACHE INTERNAL (which implies FORCE) and a line it cannot read.
# Prints TESTS PASS or TESTS FAIL last.
set -u
here=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
cm=$here/cmake
tmp=$(mktemp -d); trap 'rm -rf "$tmp"' EXIT
fail=0
ok() { echo "ok   $*"; }
bad() { echo "FAIL $*"; fail=1; }

# The cache entries cmake keeps for a stack of -C files, NAME:TYPE=VALUE, sorted (an empty project, so nothing is compiled).
entries() {
  local d; d=$(mktemp -d -p "$tmp") a=()
  for f in "$@"; do a+=(-C "$f"); done
  printf 'cmake_minimum_required(VERSION 3.20)\nproject(cache_probe NONE)\n' > "$d/CMakeLists.txt"
  cmake -S "$d" -B "$d/b" "${a[@]}" > "$d/log" 2>&1 || { cat "$d/log"; return 1; }
  cmake -LA -N "$d/b" | grep -E '^[A-Za-z_][A-Za-z0-9_]*:' | grep -vE '^CMAKE_(CACHEFILE_DIR|HOME_DIRECTORY|PROJECT_NAME|INSTALL_PREFIX)' | sort
}

# 1. The caches. The base files as merged (sha256); the variant adds files and changes none.
declare -A BASE_SHA=(
  [erf_portable_full]=1b2325122440bb7239e4d084bf3cc0c00d9f74cd861591a87c6174a711e16420
  [erf_portable_gpu_features]=10ea7cec0aed52d22e24ac5e35a012c737cbbb686a0db074b1bbd671b0e0ac56
  [erf_common]=06329c862a892efd0fdd10852c776eaa5e938c138fadc95d15478c54b2f694d9
  [erf-portable-cpu]=d81c3628d369519508bd741eeebde5e11fbad3d18a8db07fed7021a449ec979c
  [erf-portable-cuda-sm80]=5cabc520d8f1d56a57d41a23623c9d3b053df94eda1ebe834f6494e05cdb7364)
for f in "${!BASE_SHA[@]}"; do
  [ "$(sha256sum "$cm/$f.cmake" | cut -d' ' -f1)" = "${BASE_SHA[$f]}" ] || bad "$f.cmake changed"
done
ok "the base caches checked against their merged sha256"
# base feature file, physics feature file, and the rest of the stack the image uses for that executable
stack_full="erf_portable_toolchain_mpich erf_portable_fcompare erf_common erf-portable-cpu"
stack_gpu="erf_portable_toolchain_mpich erf_portable_gpu_arch erf_common erf-portable-cuda-sm80"
for pair in "erf_portable_full erf_portable_full_physics full" "erf_portable_gpu_features erf_portable_gpu_physics gpu"; do
  set -- $pair; base=$1 phys=$2; rest=stack_$3
  if [ ! -f "$cm/$phys.cmake" ]; then bad "$phys.cmake missing"; continue; fi
  files_b=("$cm/$base.cmake"); files_p=("$cm/$phys.cmake")
  for f in ${!rest}; do files_b+=("$cm/$f.cmake"); files_p+=("$cm/$f.cmake"); done
  b=$(entries "${files_b[@]}") || { bad "$base stack does not configure"; continue; }
  p=$(entries "${files_p[@]}") || { bad "$phys stack does not configure"; continue; }
  grep -qxF 'ERF_ENABLE_FFT:BOOL=ON' <<< "$p" && grep -qxF 'ERF_ENABLE_PARTICLES:BOOL=ON' <<< "$p" && ok "$phys: FFT and particles ON" \
    || bad "$phys: FFT or particles not ON"
  changed=$(comm -3 <(grep -vE '^ERF_ENABLE_(FFT|PARTICLES):' <<< "$b") <(grep -vE '^ERF_ENABLE_(FFT|PARTICLES):' <<< "$p"))
  [ -z "$changed" ] && ok "$phys: every other setting is $base's" || { bad "$phys differs from $base beyond FFT and particles:"; echo "$changed"; }
  extra=$(grep -oE '^[[:space:]]*set\([A-Za-z0-9_]+' "$cm/$phys.cmake" | sed 's/.*set(//' | grep -vxE 'ERF_ENABLE_(FFT|PARTICLES)')
  [ -z "$extra" ] && ok "$phys sets only FFT and particles" || bad "$phys also sets: $extra"
  grep -qxF "include(\${CMAKE_CURRENT_LIST_DIR}/$base.cmake)" "$cm/$phys.cmake" && ok "$phys includes $base" || bad "$phys does not include $base.cmake"
done

# 2. The build command, printed by --dry-run before anything is fetched or built.
c=0123456789abcdef0123456789abcdef01234567
q() { printf '%q ' "$@"; }
ctx=$tmp/ctx
want=$(q docker build -f "$ctx/Containerfile.erf-portable" --build-arg ERF_COMMIT="$c" --build-arg ERF_SRC_SHA256='<erf-src.tar.gz sha256>' \
         --build-arg JOBS=8 -t "erf-portable:${c:0:8}" "$ctx")
got=$(CONTEXT_DIR=$ctx bash "$here/build_erf_container.sh" --dry-run --target erf-portable --erf "$c" --engine docker 2>/dev/null | grep '^BUILD ' | cut -c7-)
[ "$got" = "$want" ] && ok "the default build command is unchanged" || { bad "default build command"; echo " want $want"; echo " got  $got"; }
want=$(q docker build -f "$ctx/Containerfile.erf-portable" --build-arg ERF_COMMIT="$c" --build-arg ERF_SRC_SHA256='<erf-src.tar.gz sha256>' \
         --build-arg JOBS=8 --build-arg PHYSICS=1 -t "erf-portable:${c:0:8}-physics" "$ctx")
got=$(CONTEXT_DIR=$ctx bash "$here/build_erf_container.sh" --dry-run --physics --target erf-portable --erf "$c" --engine docker 2>/dev/null | grep '^BUILD ' | cut -c7-)
[ "$got" = "$want" ] && ok "--physics: PHYSICS=1 and the -physics tag" || { bad "--physics build command"; echo " want $want"; echo " got  $got"; }
rel=$(cd "$tmp" && CONTEXT_DIR=relctx bash "$here/build_erf_container.sh" --dry-run --physics --target erf-portable --erf "$c" --engine docker 2>/dev/null \
  | grep '^BUILD ')
grep -qF -- "-f $(q "$tmp/relctx/Containerfile.erf-portable")" <<< "$rel" && ok "a relative CONTEXT_DIR is made absolute" \
  || { bad "a relative CONTEXT_DIR is not made absolute"; echo " got  $rel"; }
CONTEXT_DIR=$ctx bash "$here/build_erf_container.sh" --dry-run --physics --target erf-portable-arm --erf "$c" --engine docker > "$tmp/arm.out" 2>&1
[ $? -eq 2 ] && grep -q 'physics' "$tmp/arm.out" && ok "--physics is refused for erf-portable-arm" || bad "--physics not refused for erf-portable-arm"

# 3. The variant check, held to cmake's own reading of each planted cache.
cp "$cm"/*.cmake "$tmp/"
sed 's/^set(ERF_ENABLE_RRTMGP ON /set(ERF_ENABLE_PARTICLES OFF CACHE BOOL "")\nset(ERF_ENABLE_RRTMGP ON /' "$cm/erf_portable_gpu_features.cmake" > "$tmp/gpu_particles_off.cmake"
printf 'set(ERF_ENABLE_FFT OFF CACHE BOOL "")\nset(ERF_ENABLE_PARTICLES ON CACHE BOOL "")\ninclude(${CMAKE_CURRENT_LIST_DIR}/erf_portable_full.cmake)\n' > "$tmp/no_fft.cmake"
printf 'include(${CMAKE_CURRENT_LIST_DIR}/erf_portable_full.cmake)\n' > "$tmp/no_particles.cmake"
printf 'include(${CMAKE_CURRENT_LIST_DIR}/gpu_particles_off.cmake)\nset(ERF_ENABLE_FFT ON CACHE BOOL "")\nset(ERF_ENABLE_PARTICLES ON CACHE BOOL "")\n' > "$tmp/shadowed.cmake"
for f in no_fft:ERF_ENABLE_FFT no_particles:ERF_ENABLE_PARTICLES shadowed:ERF_ENABLE_PARTICLES; do
  name=${f%%:*} var=${f#*:}
  e=$(entries "$tmp/$name.cmake" "$tmp/erf_common.cmake")
  grep -qxF "$var:BOOL=ON" <<< "$e" && { bad "plant $name has $var ON to cmake"; continue; }
  bash "$here/check_image.sh" --variant-check "$tmp/$name.cmake" > "$tmp/$name.out" 2>&1
  [ $? -eq 1 ] && grep -q 'VARIANT FAIL' "$tmp/$name.out" && grep -q "$var" "$tmp/$name.out" && ok "the variant check refuses $name, naming $var" \
    || { bad "the variant check does not refuse $name by name"; cat "$tmp/$name.out"; }
done
for phys in erf_portable_full_physics erf_portable_gpu_physics; do
  [ -f "$cm/$phys.cmake" ] || { bad "$phys.cmake missing"; continue; }
  bash "$here/check_image.sh" --variant-check "$cm/$phys.cmake" > "$tmp/$phys.out" 2>&1 && grep -q 'VARIANT PASS' "$tmp/$phys.out" \
    && ok "the variant check passes $phys" || { bad "the variant check refuses $phys"; cat "$tmp/$phys.out"; }
done

# 4. The variant's checks in the recipe and in check_image.sh (text pins: they act only in a built image).
rec=$here/Containerfile.erf-portable chk=$here/check_image.sh
pin() {  # file fixed-string what
  grep -qF -- "$2" "$1" && ok "$3" || bad "$3 (missing: $2)"
}
pin "$rec" "grep -qx 'ERF_ENABLE_FFT ON' /pins/erf_full_physics.build.txt" "the recipe checks erf_full_physics's recorded FFT"
pin "$rec" "grep -qx 'ERF_ENABLE_PARTICLES ON' /pins/erf_full_physics.build.txt" "the recipe checks erf_full_physics's recorded particles"
pin "$rec" "grep -qx 'ERF_ENABLE_FFT ON' /pins/erf_cuda_physics.build.txt" "the recipe checks erf_cuda_physics's recorded FFT"
pin "$rec" "grep -qx 'ERF_ENABLE_PARTICLES ON' /pins/erf_cuda_physics.build.txt" "the recipe checks erf_cuda_physics's recorded particles"
pin "$rec" "libcufft-13-0" "the runtime stage installs cuFFT for the variant"
pin "$chk" "grep -q libcufft" "check_image requires cuFFT in erf_cuda_physics's ldd"
pin "$chk" "grep -q libfftw3" "check_image requires FFTW in erf_full_physics's ldd"
pin "$chk" "_particles/plt00001/tracer_particles/Header\" ]" "check_image requires the particle output"
grep -E '^RUN .*libcufft' "$rec" | grep -q 'PHYSICS' && ok "cuFFT is installed only for the variant" || bad "cuFFT is not tied to PHYSICS"

# 5. The run templates.
for t in perlmutter/run_erf_portable.sbatch polaris/run_erf_portable.pbs polaris/run_erf_portable_hostmpi.pbs; do
  f=$here/$t
  grep -qxF 'ERF_EXE=${ERF_EXE:-erf_cuda}' "$f" && ! grep -q '/opt/erf/bin/erf_cuda\b' "$f" && grep -q '/opt/erf/bin/$ERF_EXE\|/opt/erf/bin/"$ERF_EXE"' "$f" \
    && ok "$t takes ERF_EXE (default erf_cuda)" || bad "$t does not take the executable from ERF_EXE"
done

# 6. No case data in an image.
data_plant() {  # dir name: put one data file (or a plotfile directory) named name into dir
  case $2 in
    plt*) mkdir -p "$1/$2/Level_0"; echo x > "$1/$2/Header"; echo x > "$1/$2/Level_0/Cell_H" ;;
    *) echo x > "$1/$2" ;;
  esac
}
for name in case.nc wind.grib2 wind.grb wrfinput_d01 wrfbdy_d01 met_em.d01.2020-01-01_00:00:00.nc plt00010; do
  d=$(mktemp -d -p "$tmp"); cp "$cm"/*.cmake "$d/"; data_plant "$d" "$name"
  bash "$here/check_image.sh" --variant-check "$d/erf_portable_full_physics.cmake" > "$d.out" 2>&1
  [ $? -eq 1 ] && grep -q 'VARIANT FAIL' "$d.out" && grep -qF "$name" "$d.out" && ok "the variant check refuses the data file $name" \
    || { bad "the variant check does not refuse the data file $name"; cat "$d.out"; }
done
d=$(mktemp -d -p "$tmp"); cp "$cm"/*.cmake "$d/"; ctxd=$(mktemp -d -p "$tmp")
bash "$here/check_image.sh" --variant-check "$d/erf_portable_full_physics.cmake" --context "$ctxd" > "$d.out" 2>&1 \
  && grep -q 'VARIANT PASS' "$d.out" && ok "the variant check passes a clean --context" || { bad "the variant check refuses a clean --context"; cat "$d.out"; }
mkdir -p "$ctxd/sub"; data_plant "$ctxd/sub" obs.nc
bash "$here/check_image.sh" --variant-check "$d/erf_portable_full_physics.cmake" --context "$ctxd" > "$d.out" 2>&1
[ $? -eq 1 ] && grep -q 'VARIANT FAIL' "$d.out" && grep -qF 'sub/obs.nc' "$d.out" && ok "the variant check refuses a data file in --context" \
  || { bad "the variant check does not refuse a data file in --context"; cat "$d.out"; }
cdir=$tmp/containers_copy; cp -r "$here" "$cdir"; data_plant "$cdir" forcing.nc
CONTEXT_DIR=$ctx bash "$cdir/build_erf_container.sh" --dry-run --physics --target erf-portable --erf "$c" --engine docker > "$tmp/dd.out" 2>&1
rc=$?
[ $rc -ne 0 ] && grep -q 'VARIANT FAIL' "$tmp/dd.out" && grep -qF 'forcing.nc' "$tmp/dd.out" && ! grep -q '^BUILD ' "$tmp/dd.out" \
  && ok "build_erf_container.sh --physics stops on a data file in its directory" || { bad "build_erf_container.sh --physics builds with a data file beside it"; cat "$tmp/dd.out"; }
grep -qE 'inputs_fft|inputs_over_flat|/opt/erf/check/physics' "$rec" && bad "the recipe copies a physics inputs deck into the image" \
  || ok "the recipe copies no physics inputs deck into the image"
pin "$chk" "data_files /opt /pins" "check_image screens the image for data files"

# 7. Order in the recipe, the decks mount, FORCE and unreadable lines.
first_line() { grep -nF -- "$2" "$1" | head -n 1 | cut -d: -f1; }
n_rm=$(first_line "$rec" 'rm -rf /src')
n_fp=$(first_line "$rec" '/containers/scripts/build_erf_portable.sh erf-portable-cpu /opt/erf/bin/erf_full_physics')
n_cp=$(first_line "$rec" '/containers/scripts/build_erf_portable.sh erf-portable-cuda-sm80 /opt/erf/bin/erf_cuda_physics')
if [ -n "$n_rm" ] && [ -n "$n_fp" ] && [ -n "$n_cp" ] && [ "$n_fp" -lt "$n_rm" ] && [ "$n_cp" -lt "$n_rm" ]; then
  ok "the physics builds come before the source is removed (lines $n_fp, $n_cp < $n_rm)"
else bad "the physics builds are not before the source is removed (full ${n_fp:-none}, cuda ${n_cp:-none}, rm -rf /src ${n_rm:-none})"; fi
pin "$rec" "cuobjdump --list-elf /opt/erf/bin/erf_cuda_physics | tee /pins/cuobjdump_physics.txt | grep -q 'sm_80'" "the recipe checks erf_cuda_physics is sm_80"
pin "$rec" "! grep -v 'sm_80' /pins/cuobjdump_physics.txt | grep -q '\\.cubin'" "the recipe checks erf_cuda_physics has no other cubin"
bld=$here/build_erf_container.sh
pin "$bld" 'mounts=(-v "$ctx/check-decks":/check-decks:ro -e ERF_CHECK_DECKS=/check-decks)' "the checks mount the physics decks"
pin "$bld" '"$engine" run --rm "${mounts[@]}" "$tag"' "the check run uses the mounts"
pin "$bld" 'DensityCurrent/inputs_fft" "$ctx/check-decks/inputs_fft"' "the FFT deck is copied for the mount"
pin "$bld" 'ParticleTests/inputs_over_flat" "$ctx/check-decks/inputs_particles"' "the particle deck is copied for the mount"
# Each plant in its own directory: the variant check also screens the cache's directory for data files.
fd=$(mktemp -d -p "$tmp"); cp "$cm"/*.cmake "$fd/"
printf 'set(ERF_ENABLE_FFT ON CACHE BOOL "")\nset(ERF_ENABLE_PARTICLES ON CACHE BOOL "")\ninclude(${CMAKE_CURRENT_LIST_DIR}/erf_portable_full.cmake)\nset(ERF_ENABLE_PARTICLES OFF CACHE BOOL "" FORCE)\n' > "$fd/forced.cmake"
e=$(entries "$fd/forced.cmake" "$fd/erf_common.cmake")
if grep -qxF 'ERF_ENABLE_PARTICLES:BOOL=ON' <<< "$e"; then bad "plant forced has particles ON to cmake"
else
  bash "$here/check_image.sh" --variant-check "$fd/forced.cmake" > "$tmp/forced.out" 2>&1
  [ $? -eq 1 ] && grep -q 'VARIANT FAIL.*ERF_ENABLE_PARTICLES' "$tmp/forced.out" && ok "the variant check refuses a later FORCE OFF" \
    || { bad "the variant check does not refuse a later FORCE OFF"; cat "$tmp/forced.out"; }
fi
id=$(mktemp -d -p "$tmp"); cp "$cm"/*.cmake "$id/"
printf 'set(ERF_ENABLE_FFT ON CACHE BOOL "")\nset(ERF_ENABLE_PARTICLES ON CACHE BOOL "")\ninclude(${CMAKE_CURRENT_LIST_DIR}/erf_portable_full.cmake)\nset(ERF_ENABLE_PARTICLES OFF CACHE INTERNAL "")\n' > "$id/internal.cmake"
e=$(entries "$id/internal.cmake" "$id/erf_common.cmake")
if grep -qxF 'ERF_ENABLE_PARTICLES:BOOL=ON' <<< "$e"; then bad "plant internal has particles ON to cmake"
else
  bash "$here/check_image.sh" --variant-check "$id/internal.cmake" > "$tmp/internal.out" 2>&1
  [ $? -eq 1 ] && grep -q 'VARIANT FAIL.*ERF_ENABLE_PARTICLES' "$tmp/internal.out" && ok "the variant check refuses a later CACHE INTERNAL OFF" \
    || { bad "the variant check does not refuse a later CACHE INTERNAL OFF"; cat "$tmp/internal.out"; }
fi
ud=$(mktemp -d -p "$tmp"); cp "$cm"/*.cmake "$ud/"
printf 'set(ERF_ENABLE_FFT ON CACHE BOOL "")\nset(ERF_ENABLE_PARTICLES ${X} CACHE BOOL "")\ninclude(${CMAKE_CURRENT_LIST_DIR}/erf_portable_full.cmake)\n' > "$ud/unreadable.cmake"
bash "$here/check_image.sh" --variant-check "$ud/unreadable.cmake" > "$tmp/unreadable.out" 2>&1
[ $? -eq 1 ] && grep -q 'VARIANT FAIL: cannot read' "$tmp/unreadable.out" && ok "the variant check refuses a line it cannot read" \
  || { bad "the variant check does not refuse a line it cannot read"; cat "$tmp/unreadable.out"; }

[ $fail -eq 0 ] && echo "TESTS PASS" || echo "TESTS FAIL"
exit $fail
