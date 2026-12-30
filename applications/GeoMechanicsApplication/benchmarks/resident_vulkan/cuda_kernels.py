"""Emit native CUDA entry points from the same numeric sources as OpenMP.

Use the C preprocessor to specialize each shader. Workgroup buffers become
CUDA shared arrays. Per-invocation state becomes fields of a thread-local
object, including the Hardening Soil material constants.
"""

import re
import subprocess
import sys

from cpu_kernels import KERNELS, emit

STAGES = {
    **KERNELS,
    "assembly": "assembly",
    "tile": "tile",
    "tiny": "tiny",
    **dict.fromkeys(
        [
            "scale",
            "zero",
            "scatter",
            "merge",
            "pivot",
            "shuffle",
            "right",
            "trailing",
            "residual",
            "forward",
            "back",
            "update",
        ],
        "direct",
    ),
}


def preprocess(path, bits, key):
    return subprocess.check_output(
        ["cc", "-E", "-P", "-x", "c", f"-DFP{bits}", f"-DKERNEL_{key.upper()}", "-"],
        input=emit(path, bits, cuda=True),
        text=True,
    )


def methods(code):
    code = re.sub(r"^const int ", "static constexpr int ", code, flags=re.MULTILINE)
    code = re.sub(r"^([A-Za-z]\w* \w+\()", r"__device__ \1", code, flags=re.MULTILINE)
    code = code.replace("barrier();", "__syncthreads();").replace("precise R ", "R ")
    code = code.replace("gl_LocalInvocationID.", "threadIdx.")
    code = code.replace("gl_WorkGroupID.", "blockIdx.")
    code = code.replace("gl_SubgroupInvocationID", "threadIdx.x")
    for axis in "xy":
        code = code.replace(
            f"gl_GlobalInvocationID.{axis}",
            f"(blockIdx.{axis} * blockDim.{axis} + threadIdx.{axis})",
        )
    if "gl_" in code:
        raise ValueError("Untranslated shader built-in")
    return code


def stage(name, file, bits):
    code = preprocess(file + ".comp", bits, name)
    (layout,) = re.findall(r"^layout\((.+?)\)\s*in;", code, re.MULTILINE)
    sizes = dict(re.findall(r"local_size_(\w)\s*=\s*(\d+)", layout))
    shape = ", ".join(sizes.get(axis, "1") for axis in "xyz")
    code = re.sub(r"^layout\(.*?\)\s*in;", "", code, flags=re.MULTILINE)
    shared = re.findall(r"^shared (.+?);", code, re.MULTILINE)
    code = re.sub(r"^shared .+?;", "", code, flags=re.MULTILINE)
    fields = ""
    init = ""
    if shared:
        for entry in shared:
            for var in re.findall(r"(\w+)\[", entry):
                code = re.sub(rf"(?<![.\w]){var}\b", f"scratch.{var}", code)
        print(f"struct Shared_{name} {{")
        for entry in shared:
            print(f"    {entry};")
        print("};")
        fields = f"    Shared_{name}& scratch;"
        init = ", scratch"
    print(f"struct Op_{name} : Context {{")
    print(fields)
    print(methods(code))
    print("};")
    print(f"__global__ void launch_{name}(int* graph, R* v, R* a, Push pc) {{")
    if shared:
        print(f"    __shared__ Shared_{name} scratch;")
    print("    const auto& layout = *reinterpret_cast<const Layout*>(graph);")
    print("    Context context{layout, graph + sizeof(Layout)/sizeof(int), v, a, pc};")
    print(f"    Op_{name} op{{context{init}}};")
    print("    op.run();\n}")
    return f'    if (name == "{name}") return {{reinterpret_cast<void*>(launch_{name}), dim3({shape})}};'


def generate(bits):
    if bits not in (32, 64):
        raise ValueError("Invalid precision")
    print(f"#define FP{bits} 1")
    print('#include "cuda_dispatch.h"\n#include "kernel_types.h"')
    print(f"namespace Resident::Cuda{bits} {{")
    print("using namespace Numerics;")
    print('#include "cuda_panel.inc"')
    print(
        """
struct Context {
    const Layout& m;
    int* ids;
    R* v;
    R* a;
    Push pc;
    __device__ int index1() { return blockIdx.x * blockDim.x + threadIdx.x; }
    __device__ bool finite_number(R x) { return ::isfinite(x); }
    __device__ R sq(R x) { return x*x; }
    __device__ void atomicOr(int& dest, int x) { ::atomicOr(&dest,x); }
    __device__ void atomicMax(int& dest, int x) { ::atomicMax(&dest,x); }
"""
    )
    print(methods(preprocess("fem.glsl", bits, "fem")))
    print("};")
    calls = [stage(name, file, bits) for name, file in STAGES.items()]
    print("CudaKernel find(const std::string& name) {")
    print("\n".join(calls))
    print('    throw std::runtime_error("Unknown CUDA kernel " + name);\n}\n}')


if __name__ == "__main__":
    generate(int(sys.argv[1]))
