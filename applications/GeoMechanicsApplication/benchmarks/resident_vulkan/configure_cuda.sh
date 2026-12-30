#!/usr/bin/env bash
# Native CUDA kernels and a C++ host, no Vulkan runtime or CPU solver.
set -euo pipefail
out="${1:?supply a build directory}"
mkdir -p "$out"
out="$(cd "$out" && pwd)"
cd "$(dirname "$0")"
root="$(cd ../../../.. && pwd)"
if [[ -f geometry.json && ! geometry.json -ef "$out/geometry.json" ]]; then
    cp geometry.json "$out/"
fi
test -s "$out/geometry.json" || { echo "Expected geometry.json in the source or build directory" >&2; exit 1; }
nvcc="${NVCC:-nvcc}"
cuda="${CUDA_HOME:-$(dirname "$(dirname "$(readlink -f "$(command -v "$nvcc")")")")}"
flags=(-std=c++20 -O3 -DNDEBUG --fmad=false --expt-relaxed-constexpr -arch="${CUDA_ARCH:-native}" -I"$PWD" -I"$PWD/vendor")
pids=()
for bits in 32 64; do
    (
        python3 cuda_kernels.py "$bits" > "$out/fem$bits.cu"
        "$nvcc" "${flags[@]}" -c "$out/fem$bits.cu" -o "$out/fem$bits.o"
    ) &
    pids+=("$!")
done
"$nvcc" "${flags[@]}" -c cuda_condition.cu -o "$out/cuda_condition.o" &
pids+=("$!")
"${CXX:-c++}" -O3 -std=c++17 -DNDEBUG -DFEM_CUDA -I"$cuda/include" -I"$PWD/vendor" \
    -I"$root/external_libraries" -c main.cc -o "$out/host_cuda.o" &
pids+=("$!")
rc=0
for pid in "${pids[@]}"; do wait "$pid" || rc=1; done
if [[ $rc != 0 ]]; then exit "$rc"; fi
"$nvcc" -arch="${CUDA_ARCH:-native}" "$out/host_cuda.o" "$out/fem32.o" "$out/fem64.o" "$out/cuda_condition.o" -o "$out/fem_cuda"
