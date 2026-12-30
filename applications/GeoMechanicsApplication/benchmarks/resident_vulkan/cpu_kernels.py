"""Emit CPU-compatible C++ from the numerical GLSL functions at build time.

Keep the shader source authoritative. The only substitutions below cover syntax,
scalar literal types, GLSL storage qualifiers and invocation-local globals.
"""

import re
import sys
from pathlib import Path

SHADERS = Path(__file__).resolve().parent / "shaders"
KERNELS = {
    "quadrature": "initialize",
    "average": "initialize",
    "prediction": "prepare",
    "storage": "prepare",
    "commit_step": "prepare",
    "elastic": "elastic",
    "cam": "cam",
    "soft": "soft",
    "hardening": "hardening",
    "coupled": "assembly",
    "decide": "control",
    "capture": "control",
    "advance": "control",
    "kinit": "krylov",
    "project_k": "krylov",
    "second_k": "krylov",
    "minimize_k": "krylov",
    "update_k": "krylov",
    "search_k": "krylov",
    "reduce_k": "krylov",
}


def emit(path, bits, *, cuda=False):
    lines = []
    for line in (SHADERS / path).read_text().splitlines():
        if cuda and line.startswith("layout("):
            lines.append(line)
            continue
        if line.startswith(
            (
                "#version",
                "#extension",
                "layout(",
                '#include "common.glsl"',
                '#include "fem.glsl"',
            )
        ):
            continue
        if line.startswith("#include"):
            lines.append(emit(line.split('"')[1], bits, cuda=cuda))
            continue
        if not cuda and line.startswith("R nu, floor_pressure,"):
            line = "thread_local " + line
        line = re.sub(r"\b(?:inout|out) (\w+) (\w+)\[(\d+)\]", r"\1 (&\2)[\3]", line)
        line = re.sub(r"\b(?:inout|out) (\w+) (\w+)", r"\1& \2", line)
        line = re.sub(r"\.(yzw|yzx|zxy|xyz)\b", r".\1()", line)
        line = line.replace("void main()", "void run()")
        if not cuda:
            line = line.removeprefix("shared ")
        line = line.replace("LF;", ";").replace("LF)", ")")
        line = re.sub(r"(?<=\d)LF\b", "", line)
        if bits == 32:
            line = re.sub(
                r"(?<![\w.])((?:\d+\.\d*|\.\d+)(?:[eE][-+]?\d+)?|\d+[eE][-+]?\d+)\b",
                r"\1f",
                line,
            )
        lines.append(line)
    return "\n".join(lines) + "\n"


def main():
    bits = int(sys.argv[1])
    if bits not in (32, 64):
        raise ValueError("Precision must be 32 or 64")
    print("#define CPU_REFERENCE 1")
    print(emit("fem.glsl", bits))
    for entry, shader in KERNELS.items():
        key = "KERNEL_" + entry.upper()
        print(f"#define {key} 1\nnamespace {entry} {{")
        print(emit(shader + ".comp", bits))
        print(f"}}\n#undef {key}\n#undef J")


if __name__ == "__main__":
    main()
