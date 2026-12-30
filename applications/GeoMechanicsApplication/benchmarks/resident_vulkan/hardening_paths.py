"""Generate 3D HS and HS-Small reversal paths from calibrated material inputs."""

import argparse
import json
import subprocess
from pathlib import Path

from cases import X, Y, Z

LAWS = {"HS3": "HardeningSoil", "HSS3": "HardeningSoilSmallStrain"}


def increments():
    # Compression, unloading, reloading, then changing shear directions.
    levels = [0.0, 2.0e-5, 6.0e-5, 4.0e-5, 3.0e-5, 5.0e-5, 1.0e-4, 3.0e-4]
    axial = [[0, 0, a - b, 0, 0, 0] for a, b in zip(levels, levels[1:])]
    return axial + [
        [0.0, 0.0, 0.0, 1.0e-5, 0.0, 0.0],
        [-3.0e-6, 1.0e-6, 0.0, 8.0e-6, 3.0e-6, -4.0e-6],
        [1.0e-6, 0.0, -6.0e-6, -1.0e-5, -4.0e-6, 2.0e-6],
    ]


def model(card, path):
    # Each disjoint cube holds a prefix of the path. A single terminal
    # read then checks every history entry without reading each increment.
    nodes, conn, blocks = [], [], []
    fields = [X, Y, Z]
    stages = [
        {
            "name": f"step {i + 1}",
            "rebuild": False,
            "prescribed": [],
            "min_increment": 1.0,
        }
        for i in range(len(path))
    ]
    for index in range(len(path)):
        cell = []
        for x, y, z in [
            (0, 0, 0),
            (1, 0, 0),
            (1, 1, 0),
            (0, 1, 0),
            (0, 0, 1),
            (1, 0, 1),
            (1, 1, 1),
            (0, 1, 1),
        ]:
            i = len(nodes) + 1
            nodes.append([i, x + 2 * index, y, z])
            cell.append(i)
            for j, (xx, yy, zz, yz, xz, xy) in enumerate(path):
                u = [
                    x * xx + (y * xy + z * xz) / 2,
                    y * yy + (x * xy + z * yz) / 2,
                    z * zz + (x * xz + y * yz) / 2,
                ]
                stages[j]["prescribed"].extend(
                    [i, k, a if j <= index else 0.0] for k, a in zip(fields, u)
                )
        conn.append(cell)
    blocks.append(
        {
            "material": "soil",
            "vertical": 100,
            "geometry": "Hexahedra3D8",
            "connectivity": conn,
        }
    )
    return {
        "dimension": 3,
        "nodes": nodes,
        "fields": fields,
        "blocks": blocks,
        "materials": {"soil": card},
        "stages": stages,
        "write_points": True,
        "write_fields": False,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    parser.add_argument("--reference", action="store_true")
    parser.add_argument(
        "--loads", action="store_true", help="Also build Kratos load-controlled cases"
    )
    args = parser.parse_args()
    d = args.folder.resolve()
    baseline = (
        Path(__file__).resolve().parents[2]
        / "tests"
        / "test_element_lab"
        / "hardening_soil"
    )
    path = increments()
    (d / "hs").mkdir(exist_ok=True)
    (d / "inputs").mkdir(exist_ok=True)
    (d / "targets").mkdir(exist_ok=True)
    for tag, name in LAWS.items():
        source = baseline / f"MaterialParameters{name}_3d.json"
        cmd = [str(d / "export_hardening"), str(source), "1"]
        if args.reference:
            spec = d / "hs" / "history.json"
            spec.write_text(json.dumps({"vertical": 100, "strain_increments": path}))
            subprocess.run(
                cmd + [str(d / "targets" / f"{tag}.json"), str(spec)], check=True
            )
        else:
            card = d / "hs" / f"{name}.json"
            subprocess.run(cmd + [str(card)], check=True)
            case = model(json.loads(card.read_text()), path)
            (d / "inputs" / f"{tag}.json").write_text(
                json.dumps(case, separators=(",", ":")) + "\n"
            )
            if args.loads:
                from specimens import specimen

                for dim in (2, 3):
                    source = baseline / f"MaterialParameters{name}_{dim}d.json"
                    card = d / "hs" / f"{name}{dim}.json"
                    subprocess.run(
                        [str(d / "export_hardening"), str(source), "1", str(card)],
                        check=True,
                    )
                    for sealed in (False, True):
                        law = tag[:-1]
                        case = specimen(law, dim, json.loads(card.read_text()), sealed)
                        suffix = "sealed" if sealed else "load"
                        (d / "inputs" / f"{law}{dim}-{suffix}.json").write_text(
                            json.dumps(case, separators=(",", ":")) + "\n"
                        )


if __name__ == "__main__":
    main()
