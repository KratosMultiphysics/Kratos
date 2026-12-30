"""Translate the validated FP32 compute stages into native Metal source."""

import json
import subprocess
import sys
from pathlib import Path


def translate(source, target):
    target.mkdir(exist_ok=True, parents=True)
    sizes = []
    for shader in sorted(source.glob("*.spv")):
        name = shader.stem

        def cross(*args, shader=shader):
            return subprocess.check_output(["spirv-cross", shader, *args], text=True)

        meta = json.loads(cross("--reflect"))
        (entry,) = meta["entryPoints"]
        sizes.append(" ".join(map(str, [name, *entry["workgroup_size"]])))
        code = cross(
            "--msl",
            "--msl-version",
            "24000",
            "--msl-decoration-binding",
            "--rename-entry-point",
            "main",
            "fem_" + name,
            "comp",
        )
        # Metal has one binding space for buffers and push parameters. Keep
        # the graph, workspace and factors in slots 0..2 and reserve 3 for pc.
        if "constant Parameters& pc [[" in code:
            binding = "constant Parameters& pc [[buffer(0)]]"
            if code.count(binding) != 1:
                raise ValueError(f"Unexpected push parameter binding in {name}")
            code = code.replace(binding, "constant Parameters& pc [[buffer(3)]]")
        (target / (name + ".metal")).write_text(code)
    if not sizes:
        raise ValueError("No FP32 compute stages to translate")
    (target / "threads.txt").write_text("\n".join(sizes) + "\n")


if __name__ == "__main__":
    translate(Path(sys.argv[1]), Path(sys.argv[2]))
