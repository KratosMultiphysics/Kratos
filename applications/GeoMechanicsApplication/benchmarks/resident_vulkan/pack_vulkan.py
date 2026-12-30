"""Build a local, self-contained Vulkan source and benchmark archive."""

import argparse
import hashlib
import zipfile
from pathlib import Path

from checks import CASES


def pack(folder, archive):
    source = Path(__file__).resolve().parent
    kratos = source.parents[3]
    json_lib = kratos / "external_libraries" / "json"
    files = {
        "vendor/json/json.hpp": json_lib / "json.hpp",
        "licenses/Kratos.txt": kratos / "kratos" / "license.txt",
        "licenses/GeoMechanics.txt": source.parents[1] / "license.txt",
        "geometry.json": folder / "geometry.json",
        "fine/sgfine.json": folder / "fine" / "sgfine.json",
    }
    for name in (
        "main.cc",
        "results.h",
        "cpu_direct.h",
        "cpu_krylov.h",
        "cpu_kernels.h",
        "kernel_types.h",
        "cpu_kernels.py",
        "cpu_main.cc",
        "configure_cpu.sh",
        "configure.sh",
        "matrix.h",
        "model.h",
        "dissection.h",
        "device.h",
        "configure_metal.sh",
        "metal_device.h",
        "metal_kernels.py",
        "configure_cuda.sh",
        "cuda_dispatch.h",
        "cuda_device.h",
        "cuda_kernels.py",
        "cuda_panel.inc",
        "cuda_condition.cu",
        "vulkan_device.h",
        "layout.inc",
        "patch.json",
        "checks.py",
        "run_suite.py",
        "kratos_io.py",
        "README.md",
    ):
        files[name] = source / name
    for path in (source / "shaders").iterdir():
        if path.suffix in (".glsl", ".comp"):
            files["shaders/" + path.name] = path
    for tag in CASES:
        for name in ("inputs", "targets"):
            key = f"{name}/{tag}.json"
            files[key] = folder / key
    for name in ("n10", "n12", "hs1", "n9-medium", "n9-fine", "n9-strict"):
        key = f"controls/{name}.json"
        files[key] = folder / key
    license_text = (
        (json_lib / "README.md")
        .read_text()
        .split("## License\n", 1)[1]
        .split("## ", 1)[0]
    )
    license_text = "\n".join(
        s for s in license_text.splitlines() if not s.startswith("<img")
    )
    content = {k: v.read_bytes() for k, v in files.items()}
    content["licenses/JSON.md"] = license_text.strip().encode() + b"\n"
    digest = "".join(
        f"{hashlib.sha256(b).hexdigest()}  {k}\n" for k, b in sorted(content.items())
    )
    content["SHA256SUMS"] = digest.encode()
    archive.parent.mkdir(exist_ok=True, parents=True)
    with zipfile.ZipFile(
        archive, "w", compression=zipfile.ZIP_DEFLATED, compresslevel=9
    ) as bundle:
        for k, b in sorted(content.items()):
            entry = zipfile.ZipInfo("kratos-vulkan/" + k)
            entry.external_attr = 0o100644 << 16
            bundle.writestr(
                entry, b, compress_type=zipfile.ZIP_DEFLATED, compresslevel=9
            )
    with zipfile.ZipFile(archive) as bundle:
        if bundle.testzip() is not None:
            raise RuntimeError("Invalid source archive")
    print(f"Packed {len(CASES)} cases and {len(content)} files in {archive}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    parser.add_argument("archive", type=Path)
    args = parser.parse_args()
    pack(args.folder.resolve(), args.archive.resolve())
