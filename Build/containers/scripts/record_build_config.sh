#!/bin/bash
# Record what one executable was configured with, for /pins: every ERF_ENABLE_* and the precision, the Kokkos version, and the CUDA lambda
# and relocatable-device-code settings of Kokkos and AMReX ("unset" in a CPU build). Usage: record_build_config.sh BUILD_DIR OUT_FILE NAME
set -uo pipefail
build=${1:?BUILD_DIR}; out=${2:?OUT_FILE}; name=${3:?NAME}
cache="$build/CMakeCache.txt"
version=$(find "$build" -name KokkosCore_config.h 2>/dev/null | head -n 1 | xargs -r grep -h '^#define KOKKOS_VERSION ' | head -n 1 | awk '{print $3}')
{
  echo "executable $name"
  grep -hE '^(ERF_ENABLE_[A-Z0-9_]+|ERF_PRECISION|AMReX_CUDA_ARCH):' "$cache" | sed 's/:[A-Z]*=/ /' | sort
  echo "KOKKOS_VERSION ${version:-unset}"
  for key in Kokkos_ENABLE_CUDA_LAMBDA Kokkos_ENABLE_CUDA_RELOCATABLE_DEVICE_CODE AMReX_GPU_RDC; do
    value=$(grep -h "^${key}:" "$cache" 2>/dev/null | head -n 1 | sed 's/^[^=]*=//')
    echo "$key ${value:-unset}"
  done
} > "$out"
