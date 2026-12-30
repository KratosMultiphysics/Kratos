#!/usr/bin/env bash
# Run from this directory after building Kratos on macOS.
# bash export_geometry.sh /absolute/path/to/output
set -euo pipefail
out="${1:?output directory required}"
mkdir -p "$out"
out="$(cd "$out" && pwd)"
cd "$(dirname "$0")"
root="$(cd ../../../.. && pwd)"
lib="${KRATOS_LIBS:-$root/bin/local-soil/libs}"
prefix="$(brew --prefix)"
build_exporter() {
local name="$1"
shift
"${CXX:-$prefix/opt/llvm/bin/clang++}" -std=c++20 -O2 -ffp-contract=off \
  -isysroot "$(xcrun --show-sdk-path)" -Wno-deprecated-declarations \
  -DNDEBUG -DBOOST_UBLAS_MOVE_SEMANTICS -DEIGEN_MPL2_ONLY -D_USE_MATH_DEFINES \
  -DKRATOS_SMP_OPENMP -DKRATOS_PYTHON -Xclang -fopenmp \
  -I"$root/kratos" -I"$root/applications/GeoMechanicsApplication" \
  -I"$root/applications/StructuralMechanicsApplication" \
  -isystem "$root/external_libraries" -isystem "$prefix/opt/boost@1.92/include" \
  -isystem "$prefix/opt/eigen/include/eigen3" -isystem "$prefix/opt/libomp/include" \
  "$name.cc" -o "$out/$name" -L"$lib" -Wl,-rpath,"$lib" \
  "$@" -lKratosCore -L"$prefix/opt/libomp/lib" -lomp
}
if [[ "${2:-}" == hardening ]]; then
    build_exporter export_hardening -lKratosGeoMechanicsCore
    exit 0
fi
build_exporter export_geometry
"$out/export_geometry" "$out/geometry.json"
