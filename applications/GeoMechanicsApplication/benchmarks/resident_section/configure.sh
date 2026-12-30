#!/bin/bash
set -eu
cd "$(dirname "$0")"
out="${1:?output directory required}"
mkdir -p "$out"
kind="${2:-cpu}"
if [[ "$kind" == cpu ]]; then
    compiler="${CXX:-g++}"
    flags=(-std=c++17 -O3 -ffp-contract=off -DNDEBUG -fopenmp)
    if [[ "$(uname)" == Darwin ]]; then
        compiler="${CXX:-$(brew --prefix llvm)/bin/clang++}"
        flags+=(-isysroot "$(xcrun --show-sdk-path)" "-I$(brew --prefix eigen)/include/eigen3"
                "-I$(brew --prefix libomp)/include" "-L$(brew --prefix libomp)/lib")
    else
        flags+=(-I/usr/include/eigen3)
    fi
    libs=(-lm)
elif [[ "$kind" == cuda || "$kind" == cuda-graph ]]; then
    compiler=nvcc
    flags=(-x cu -std=c++17 -O3 --threads 0 -arch="${CUDA_ARCH:-native}" "-I${CUDSS_ROOT:?set CUDSS_ROOT}/include")
    if [[ "$kind" == cuda-graph ]]; then
        flags+=(-DRESIDENT_GRAPH)
        kind=cuda
    fi
    libs=("-L$CUDSS_ROOT/lib" "-Xlinker" "-rpath=$CUDSS_ROOT/lib" -Xlinker=-l:libcudss.so.0)
else
    exit 2
fi
"$compiler" "${flags[@]}" main.cc "${libs[@]}" -o "$out/${kind}64" &
pid=$!
"$compiler" "${flags[@]}" -DSG_FP32 main.cc "${libs[@]}" -o "$out/${kind}32"
wait "$pid"
