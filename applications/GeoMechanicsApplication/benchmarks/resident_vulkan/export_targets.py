"""Collect independent CPU outputs for offline validation, separate from the solve."""

import argparse
import csv
import json
import math
from pathlib import Path

import numpy as np

from checks import SMALL


def read_rows(path):
    with path.open() as f:
        return list(csv.DictReader(f))


def write(path, values):
    path.write_text(json.dumps(values, allow_nan=False, separators=(",", ":")) + "\n")


def area_iv(folder, law):
    soft = law.startswith("S")
    name = f"P1_{law}_base"
    root = folder / "fields" if soft else folder
    rows = read_rows(root / (name + ".csv"))
    dates = [float(r["day"]) for r in rows]
    result = {
        "days": dates,
        "settlement_m": [float(r["s0" if soft else "settlement"]) for r in rows],
        "peak_kPa": [float(r["umax"]) for r in rows],
    }
    if soft:
        with np.load(root / (name + ".npz")) as data:
            height = data["z"].tolist()
            area = math.pi * float(data["x"][-1]) ** 2
            if not np.allclose(data["history"][:, 0], dates, rtol=1.0e-10, atol=1.0e-9):
                raise ValueError("Mismatched Area IV time grid")
            # Frames have component, depth and radius indices. Pore pressure
            # is compression-positive in this reference file.
            profiles = [
                [j, frame[1, :, 0].tolist(), frame[2, :, 0].tolist()]
                for j, frame in enumerate(data["frames"])
            ]
        result["outflow_m3"] = area * float(rows[-1]["out"])
    else:
        profile = read_rows(root / (name + "_profile.csv"))
        height = sorted({float(r["z"]) for r in profile})
        profiles = []
        for day in sorted({float(r["day"]) for r in profile}):
            sample = sorted(
                [r for r in profile if float(r["day"]) == day],
                key=lambda r: float(r["z"]),
            )
            if [float(r["z"]) for r in sample] != height:
                raise ValueError("Incomplete Area IV profile")
            profiles.append(
                [
                    dates.index(day),
                    [float(r["s"]) for r in sample],
                    [float(r["u"]) for r in sample],
                ]
            )
        result["outflow_m3"] = float(rows[-1]["outflow"])
    result.update(depth=height, profiles=profiles)
    return result


def export(folder):
    parent = folder.parent
    targets = folder / "targets"
    targets.mkdir(exist_ok=True)
    for tag in SMALL:
        ref = json.loads((folder / "reference" / f"{tag}-1.json").read_text())
        write(
            targets / f"{tag}.json", {k: ref[k] for k in ("stress", "state", "nodes")}
        )
    for law in ("SS", "SSC", "CC", "MCC"):
        write(targets / f"P1-{law}.json", area_iv(folder / "cpu-field", law))
    for tag in ("n9", "g10", "g12"):
        path = (
            parent / "kratos-single.csv"
            if tag == "n9"
            else parent / "diagnostic" / "graded" / f"n{tag[1:]}-outer8-kratos.csv"
        )
        write(
            targets / f"{tag}.json",
            [[float(r["settlement_mm"]), float(r["load_kN"])] for r in read_rows(path)],
        )
    for n in (1, 2, 3, 4, 5, 6, 8):
        source = parent / "sg" / "anchor"
        wall = read_rows(source / f"reference-{n}.csv")
        forces = read_rows(source / f"reference-{n}-stages.csv")
        if {r["instrument"] for r in wall} != {"I69", "I70"}:
            raise ValueError("Unknown instrument")
        data = {
            "wall": [
                [
                    int(r["stage"]),
                    int(r["instrument"] == "I70"),
                    float(r["depth_m"]),
                    float(r["inward_mm"]),
                    float(r["down_mm"]),
                ]
                for r in wall
            ],
            "struts": [[float(r[f"s{i}_kNm"]) for i in range(1, 5)] for r in forces],
        }
        write(targets / f"sg{n}.json", data)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    export(parser.parse_args().folder.resolve())
