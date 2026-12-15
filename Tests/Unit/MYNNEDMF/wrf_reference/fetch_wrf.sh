#!/bin/bash
# Download the WRF v4.6.1 MYNN sources the harness compiles (not kept in the ERF repository).
set -euo pipefail
dir="$(cd "$(dirname "$0")" && pwd)/wrf-v4.6.1"
mkdir -p "$dir"
base=https://raw.githubusercontent.com/wrf-model/WRF/v4.6.1/phys
for f in module_bl_mynn.F module_bl_mynn_common.F; do
    curl -sfL -o "$dir/$f" "$base/$f"
done
echo "WRF v4.6.1 MYNN sources in $dir"
