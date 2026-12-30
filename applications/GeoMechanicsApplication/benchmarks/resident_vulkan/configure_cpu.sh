#!/usr/bin/env bash
# Build the independent max-threads CPU comparison programs. Run configure.sh
# first or supply an output directory containing the same geometry.json.
# CPU_ARCH selects another target, such as x86-64-v3 for a portable binary.
set -euo pipefail
out="${1:?supply a build directory}"
mkdir -p "$out"
out="$(cd "$out" && pwd)"
cd "$(dirname "$0")"
root="$(cd ../../../.. && pwd)"
if [[ ! -f "$out/geometry.json" && -f geometry.json ]]; then
    cp geometry.json "$out/"
fi
test -s "$out/geometry.json" || { echo "Expected $out/geometry.json" >&2; exit 1; }
if [[ "$(uname -s)" == Darwin ]]; then
    home="$(brew --prefix)"
    cxx="${CXX:-$home/opt/llvm/bin/clang++}"
    flags=(-isysroot "$(xcrun --show-sdk-path)" -I"$home/include" -I"$home/opt/libomp/include" -L"$home/opt/libomp/lib")
    libraries=(-framework Accelerate)
else
    cxx="${CXX:-c++}"
    flags=()
    libraries=()
fi
for bits in 32 64; do
    dir="$out/cpu$bits"
    mkdir -p "$dir"
    cp "$out/geometry.json" "$dir/geometry.json"
    python3 cpu_kernels.py "$bits" > "$dir/cpu_kernels.inc"
    "$cxx" -std=c++20 -O3 -DNDEBUG -march="${CPU_ARCH:-native}" -fopenmp -ffp-contract=off \
        -D"FP$bits" -I"$dir" -I"$PWD/vendor" -I"$root/external_libraries" \
        "${flags[@]}" cpu_main.cc -o "$dir/fem_cpu" "${libraries[@]}"
done
