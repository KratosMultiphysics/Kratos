#!/usr/bin/env bash
# SPIR-V is a build intermediate only. The executable links directly to Metal.
set -euo pipefail
out="${1:?supply a build directory}"
mkdir -p "$out"
out="$(cd "$out" && pwd)"
cd "$(dirname "$0")"
root="$(cd ../../../.. && pwd)"
SHADERS_ONLY=1 PRECISIONS=32 bash configure.sh "$out"
python3 metal_kernels.py "$out/spv32" "$out/metal"
if [[ -f geometry.json && ! geometry.json -ef "$out/geometry.json" ]]; then
    cp geometry.json "$out/"
elif [[ ! -s "$out/geometry.json" ]]; then
    bash export_geometry.sh "$out"
fi
xcrun clang++ -std=c++17 -O3 -DNDEBUG -DFEM_METAL -fobjc-arc -x objective-c++ \
    -I"$PWD/vendor" -I"$root/external_libraries" main.cc -o "$out/fem_metal" \
    -framework Foundation -framework Metal
