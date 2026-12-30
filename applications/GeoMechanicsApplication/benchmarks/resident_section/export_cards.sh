#!/usr/bin/env bash
# Run from this directory after building Kratos with GeoMechanics on macOS.
# bash export_cards.sh /absolute/path/to/output
set -euo pipefail
cd "$(dirname "$0")"
out="${1:?output directory required}"
mkdir -p "$out"
root="$(cd ../../../.. && pwd)"
lib="${KRATOS_LIBS:-$root/bin/local-soil/libs}"
prefix="$(brew --prefix)"
"${CXX:-$prefix/opt/llvm/bin/clang++}" -std=c++20 -O2 -ffp-contract=off \
  -isysroot "$(xcrun --show-sdk-path)" -Wno-deprecated-declarations \
  -DNDEBUG -DBOOST_UBLAS_MOVE_SEMANTICS -DEIGEN_MPL2_ONLY -D_USE_MATH_DEFINES \
  -DKRATOS_SMP_OPENMP -DKRATOS_PYTHON -Xclang -fopenmp \
  -I"$root/applications/GeoMechanicsApplication" -I"$root/kratos" \
  -I"$root/applications/StructuralMechanicsApplication" \
  -isystem "$root/external_libraries" -isystem "$prefix/opt/boost@1.92/include" \
  -isystem "$prefix/opt/eigen/include/eigen3" -isystem "$prefix/opt/libomp/include" \
  export_cards.cc -o "$out/export_cards" -L"$lib" -Wl,-rpath,"$lib" \
  -lKratosGeoMechanicsCore -lKratosCore -L"$prefix/opt/libomp/lib" -lomp
"$out/export_cards" > "$out/section-cards.in"
cmp cards.in "$out/section-cards.in"
