#!/bin/bash
set -eu
cd "$(dirname "$0")"
out="${1:?pass an output directory}"
mkdir -p "$out"
target=${2:-cpu}
case "$target" in
  cpu)
    if [[ "$(uname)" = Darwin ]]; then
      compiler="${CXX:-$(brew --prefix llvm)/bin/clang++}"
      flags=(-isysroot "$(xcrun --show-sdk-path)" "-L$(brew --prefix libomp)/lib" "-I$(brew --prefix libomp)/include")
    else
      compiler="${CXX:-g++}"
      flags=()
    fi
    "$compiler" -std=c++17 -O3 -fopenmp "${flags[@]}" main.cc -o "$out/cpu32" &
    pid=$!
    "$compiler" -std=c++17 -O3 -fopenmp "${flags[@]}" -DFP64 main.cc -o "$out/cpu64"
    wait "$pid"
    ;;
  metal)
    /usr/bin/clang++ -x objective-c++ -DMETAL_HOST -std=c++17 -O3 -fobjc-arc -framework Metal -framework Foundation main.cc -o "$out/metal32"
    ;;
  cuda|cuda-graph|cuda-fused|cuda-ordered)
    mode=()
    if [[ "$target" != cuda ]]; then mode+=(-DRESIDENT_GRAPH); fi
    if [[ "$target" == cuda-fused || "$target" == cuda-ordered ]]; then mode+=(-DWARP_DOTS); fi
    if [[ "$target" == cuda-ordered ]]; then mode+=(-DCOALESCED_TANGENT); fi
    nvcc "${mode[@]}" -x cu -std=c++17 -O3 --threads 0 -arch="${CUDA_ARCH:-native}" main.cc -o "$out/cuda32" &
    pid=$!
    nvcc "${mode[@]}" -x cu -std=c++17 -O3 --threads 0 -arch="${CUDA_ARCH:-native}" -DFP64 main.cc -o "$out/cuda64"
    wait "$pid"
    ;;
  *) echo "Expected cpu, metal, cuda, cuda-graph, cuda-fused or cuda-ordered" >&2; exit 2;;
esac
