"""Screen a North footing and optionally rerun it independently in Kratos FP64."""

import argparse
import csv
import math
import os
import subprocess
from pathlib import Path
from time import perf_counter

from prepare import export_case, north


def read_curve(path):
    curve = {}
    with path.open() as stream:
        for row in csv.DictReader(stream):
            x = round(float(row["settlement_mm"]), 6)
            load = float(row["load_kN"])
            if not math.isfinite(x) or not math.isfinite(load) or x in curve:
                raise ValueError(f"Invalid or repeated station in {path}")
            curve[x] = load
    if list(curve) != sorted(curve) or any(x < 0 or x > 25 for x in curve):
        raise ValueError(f"Invalid settlement sequence in {path}")
    # Cutbacks may add intermediate points to this half-millimetre schedule.
    if any(i / 2 not in curve for i in range(51)):
        raise RuntimeError(f"Incomplete 25 mm load path in {path}")
    return curve


def compare(path, curve, expected):
    stations = sorted(curve.keys() & expected.keys())
    errors = [1000 * (curve[x] - expected[x]) for x in stations]
    with path.open("w", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(["settlement_mm", "benchmark_kN", "kratos_kN", "difference_N"])
        for x, error in zip(stations, errors):
            writer.writerow([x, curve[x], expected[x], error])
    print(
        f"{path.name} covers {len(stations)} common stations. "
        f"Maximum difference {max(map(abs, errors)):.4f} N, "
        f"endpoint {(curve[25] - expected[25]) * 1000:+.4f} N.",
        flush=True,
    )
    if curve.keys() != expected.keys():
        print(
            f"Different load histories. Benchmark-only positions in mm "
            f"{sorted(curve.keys() - expected.keys())}. "
            f"Kratos-only positions in mm {sorted(expected.keys() - curve.keys())}.",
            flush=True,
        )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "solver", type=Path, help="Path to a built benchmark executable"
    )
    parser.add_argument("output", type=Path, help="Directory for this run")
    parser.add_argument("--divisions", type=int, default=9)
    parser.add_argument(
        "--validate",
        action="store_true",
        help="Run a fresh Kratos solve after screening",
    )
    parser.add_argument(
        "--threads", type=int, default=2, help="CPU threads for the Kratos reference"
    )
    args = parser.parse_args()
    if args.divisions < 1 or args.threads < 1:
        parser.error("The division and thread counts must be positive")

    output = args.output.resolve()
    output.mkdir(parents=True, exist_ok=True)
    mesh = output / "north.in"
    start = perf_counter()
    export_case(mesh, args.divisions, 24.0, 24.0, 1.0, None, False)
    print(f"Export took {perf_counter() - start:.3f} s", flush=True)

    def run_solver(curve, *checkpoints):
        subprocess.run(
            [args.solver.resolve(), mesh, curve, "25", "0.5", *checkpoints],
            check=True,
            env={**os.environ, "FOOTING_SRC": str(Path(__file__).resolve().parent)},
        )
        return read_curve(curve)

    screen = run_solver(output / "screen.csv")
    if not args.validate:
        return

    # Only geometry, material settings and target displacements are shared.
    # Kratos recreates all states, including the preloading stages.
    reference = output / "kratos.csv"
    start = perf_counter()
    north.run_footing(
        args.divisions, 24.0, 24.0, 0.5, 25.0, threads=args.threads, output=reference
    )
    print(f"Kratos FP64 took {perf_counter() - start:.3f} s", flush=True)
    expected = read_curve(reference)
    compare(output / "comparison.csv", screen, expected)

    # A reference cutback changes the loading history. Keep the independent
    # screen and use only the extra displacements for a separate comparison.
    extra = sorted(expected.keys() - screen.keys())
    if extra:
        stations = output / "stations.txt"
        stations.write_text("".join(f"{x}\n" for x in extra))
        print(f"Replaying with {len(extra)} additional reference stations", flush=True)
        replay = run_solver(output / "replay.csv", stations)
        compare(output / "replay-comparison.csv", replay, expected)


if __name__ == "__main__":
    main()
