#!/bin/bash
# One ERF executable of an erf-portable image, from the source tree unpacked in $SRC_TREE (default /src/erf), all submodules included.
# Nothing in the source is changed. Feature flags come from cache files only, in this order (the first value set wins):
#   cmake/$FEATURES.cmake, cmake/$TOOLCHAIN.cmake (if set), each cmake/<name>.cmake in $EXTRA_CACHE, cmake/erf_common.cmake, cmake/TARGET.cmake
# Usage: build_erf_portable.sh TARGET EXE_OUT [FCOMPARE_OUT]
#   FEATURES (required) names the feature cache; JOBS sets build parallelism; PINS_OUT, if set, records the build configuration there.
set -euo pipefail
target=${1:?TARGET}; exe=${2:?EXE_OUT}; fcmp=${3:-}
features=${FEATURES:?FEATURES}; jobs=${JOBS:-4}
here=${CONTAINERS:-/containers}; deps=${DEPS:-/opt/deps}; work=${WORK:-/tmp/erf-build}
tree=${SRC_TREE:-/src/erf}
caches=(-C "$here/cmake/$features.cmake")
[ -n "${TOOLCHAIN:-}" ] && caches+=(-C "$here/cmake/$TOOLCHAIN.cmake")
for f in ${EXTRA_CACHE:-}; do caches+=(-C "$here/cmake/$f.cmake"); done
caches+=(-C "$here/cmake/erf_common.cmake" -C "$here/cmake/$target.cmake")
cmake -S "$tree" -B "$work/build" "${caches[@]}" \
  -DGIT_EXECUTABLE=/usr/bin/git -DNETCDF_DIR="${NETCDF_DIR:-$deps}" -DCMAKE_PREFIX_PATH="${CMAKE_PREFIX_PATH:-$deps}"
cmake --build "$work/build" -j"$jobs" --target erf_exec
install -D "$work/build/Exec/erf_exec" "$exe"
if [ -n "$fcmp" ]; then
  cmake --build "$work/build" -j"$jobs" --target fcompare
  f=$(find "$work/build" -type f -name amrex_fcompare -perm -u+x | head -n 1)
  [ -n "$f" ] || { echo "FCOMPARE_NOT_BUILT under $work/build"; exit 3; }
  install -D "$f" "$fcmp"
fi
if [ -n "${PINS_OUT:-}" ]; then bash "$here/scripts/record_build_config.sh" "$work/build" "$PINS_OUT" "$(basename "$exe")"; fi
rm -rf "$work"
