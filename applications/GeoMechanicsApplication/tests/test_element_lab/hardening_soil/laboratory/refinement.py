"""Compare two nested pressure and strain histories without interpolating stresses."""
import argparse
import csv
from collections import defaultdict
from math import isfinite
from pathlib import Path


def read(path):
    curves = defaultdict(list)
    with path.open(encoding="utf-8", newline="") as stream:
        for row in csv.DictReader(stream):
            r, v = float(row["radial_kpa"]), float(row["vertical_kpa"])
            values = [v - r, float(row["volume_pct"]), float(row["excess_kpa"]),
                      float(row["axial_pct"]), r, v, float(row["gamma"]), float(row["pc_kpa"])]
            if not all(isfinite(value) for value in values):
                raise ValueError(f"Nonfinite value in {path}")
            curves[row["case"], row["series"]].append(values)
    return curves


def refinement(coarse, fine, output):
    lower, upper = read(coarse), read(fine)
    if set(lower) != set(upper):
        raise ValueError("Mismatched histories")
    with output.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(["case", "series", "quantity", "coarse", "fine", "scale",
                         "max_difference", "percent_of_scale", "coarse_index"])
        for key, controls in lower.items():
            path = upper[key]
            n, m = len(controls) - 1, len(path) - 1
            if not n or m < n or m % n:
                raise ValueError(f"Non-nested grids {key} ({n}, {m})")
            fields = ["q_kpa", "volume_pct", "excess_kpa", "axial_pct", "radial_kpa",
                      "vertical_kpa", "gamma", "pc_kpa"]
            for i, name in enumerate(fields):
                scale = max(abs(row[i]) for row in path)
                changes = [abs(x[i] - y[i]) for x, y in zip(controls, path[::m // n])]
                change = max(changes)
                if not scale and change:
                    raise ValueError(f"Nonzero difference at zero reference scale for {key} {name}")
                writer.writerow([*key, name, n, m, scale, change,
                                 100.0 * change / scale if scale else 0.0, changes.index(change)])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("coarse", type=Path)
    parser.add_argument("fine", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    refinement(args.coarse, args.fine, args.output)
