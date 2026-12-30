#!/usr/bin/env bash
set -euo pipefail
out="${1:?supply a build directory}"
mkdir -p "$out"
out="$(cd "$out" && pwd)"
cd "$(dirname "$0")"
root="$(cd ../../../.. && pwd)"
if [[ "$(uname -s)" == Darwin ]]; then
    home="$(brew --prefix)"
    export CPLUS_INCLUDE_PATH="$home/include${CPLUS_INCLUDE_PATH:+:$CPLUS_INCLUDE_PATH}"
    export LIBRARY_PATH="$home/lib${LIBRARY_PATH:+:$LIBRARY_PATH}"
fi
compile() {
    local name="$1" file="$2" define
    define="$(echo "$name" | tr '[:lower:]' '[:upper:]')"
    for bits in ${PRECISIONS:-32 64}; do
        if [[ "$name" == shuffle && "$bits" == 64 ]]; then continue; fi
        local target="$out/spv$bits/$name.spv"
        mkdir -p "$out/spv$bits"
        glslangValidator -V --target-env vulkan1.1 -I. -Ishaders -D"FP$bits" -D"KERNEL_$define" \
            "shaders/$file.comp" -o "$target" --quiet
        spirv-val --target-env vulkan1.1 "$target"
    done
}
for kernel in scale zero scatter merge pivot right trailing residual forward back update; do
    compile "$kernel" direct
done
compile shuffle direct
compile tile tile
compile tiny tiny
for kernel in kinit project_k second_k minimize_k update_k search_k reduce_k; do compile "$kernel" krylov; done
compile quadrature initialize
compile average initialize
compile elastic elastic
compile hardening hardening
compile cam cam
compile soft soft
compile assembly assembly
compile coupled assembly
for kernel in prediction storage commit_step; do compile "$kernel" prepare; done
for kernel in decide capture advance; do compile "$kernel" control; done
if [[ ${SHADERS_ONLY:-0} == 0 ]]; then
    "${CXX:-c++}" -std=c++17 -O3 -I"$PWD/vendor" -I"$root/external_libraries" main.cc -o "$out/fem" -lvulkan
    if [[ -f geometry.json && ! geometry.json -ef "$out/geometry.json" ]]; then
        cp geometry.json "$out/geometry.json"
    elif [[ ! -s "$out/geometry.json" ]]; then
        if [[ "$(uname -s)" == Darwin && -f export_geometry.sh ]]; then
            bash export_geometry.sh "$out"
        else
            echo "Copy geometry.json from export_geometry or the standalone kit into $out." >&2
            exit 1
        fi
    fi
fi
