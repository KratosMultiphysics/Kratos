"""Replay laboratory protocols and write compression-positive integration point results."""

import argparse
import csv
from pathlib import Path

import KratosMultiphysics as Kratos

from hardening_soil_lab import INPUTS, run_oedometer, run_triaxial


def read_fixture(name, source):
    with (INPUTS / "fixtures" / f"{name}.csv").open(encoding="utf-8", newline="") as stream:
        return [row for row in csv.DictReader(stream) if row["source"] == source]


def _refine(points, substeps):
    """Interpolate controls in acquisition order, retaining duplicate reversals."""
    for start, end in zip(points, points[1:]):
        for i in range(1, substeps + 1):
            yield tuple(a + (b - a) * i / substeps for a, b in zip(start, end))


def _oedometer(name, levels, branches, substeps, dimension):
    pressures = [p for p, in _refine([(p,) for p in levels], substeps)]
    path = run_oedometer(name, pressures, initial=levels[0], dimension=dimension)
    for i, row in enumerate(path):
        row["branch"] = branches[(i + substeps - 1) // substeps]
    return path


def hostun_oedometer(substeps, dimension=2):
    # Resolve the switch of minimum principal stress during elastic unloading.
    cross = (0.4408070965292531 - 0.25) * 200 / 0.75
    loading = [25., 50., 75., 100., 125., 150., 175., 200.]
    unloading = [175., 150., 125., 100., 75., cross, 50., 25.]
    levels = loading + unloading + unloading[-2::-1] + [200.]
    branches = ["load"] * len(loading) + ["unload"] * len(unloading) + ["reload"] * len(unloading)
    return _oedometer("Hostun", levels, branches, substeps, dimension)


def oe9(source, substeps, dimension=2):
    rows = read_fixture("karlsruhe_oedometer", source)
    levels = [float(row["vertical_kpa"]) for row in rows]
    branches = [row["branch"] for row in rows]
    return _oedometer("Karlsruhe", levels, branches, substeps, dimension)


def hostun_undrained(cell, substeps, bulk_factor=1.0, dimension=2):
    controls = [(cell, i * 0.001 / substeps) for i in range(1, 200 * substeps + 1)]
    return run_triaxial("Hostun", cell, controls, dimension=dimension, sealed=True,
                        bulk_factor=bulk_factor)


def hostun_drained(substeps, dimension=2):
    # Unload after 16.3% axial shortening as in Fig. 6.
    peak = 163 * substeps
    controls = [(300., i * 0.001 / substeps) for i in range(1, peak + 1)]
    controls.extend((300., 0.163 - i * 0.0062 / (6 * substeps)) for i in range(1, 6 * substeps + 1))
    path = run_triaxial("Hostun", 300., controls, dimension=dimension)
    for row in path[peak + 1:]:
        row["branch"] = "unload"
    return path


def karlsruhe_triaxial(name, substeps, recorded, dimension=2):
    rows = read_fixture("karlsruhe_triaxial", name)
    nominal = {"TMD12": 100., "TMD13": 200., "TMD14": 300.}[name]
    points = [(float(row["radial_kpa"]) if recorded else nominal, float(row["axial_pct"]) / 100)
              for row in rows]
    initial_q = float(rows[0]["q_kpa"]) if recorded else 0.0
    controls = list(_refine(points, substeps))
    return run_triaxial("Karlsruhe", points[0][0], controls,
                        initial_q=initial_q, dimension=dimension)


def texas_triaxial(cell, substeps, dimension=2):
    controls = [(cell, i * 0.001 / substeps) for i in range(1, 160 * substeps + 1)]
    return run_triaxial("Texas", cell, controls, dimension=dimension)


def histories(substeps, dimension, texas=False):
    if texas:
        for cell in (34.5, 138, 345):
            yield f"texas_{cell}", "Kratos", texas_triaxial(cell, substeps, dimension)
        return
    yield "hostun_oedometer", "Kratos", hostun_oedometer(substeps, dimension)
    yield "hostun_drained", "Kratos", hostun_drained(substeps, dimension)
    for cell in (300, 600):
        for label, factor in (("Kratos", 1.0), ("Stiff fluid and grains", 1000.0)):
            path = hostun_undrained(cell, substeps, factor, dimension)
            yield f"hostun_undrained_{cell}", label, path
    for name in ("TMD12", "TMD13", "TMD14"):
        for recorded, label in ((False, "Nominal cell"), (True, "Measured cell")):
            yield name.lower(), label, karlsruhe_triaxial(name, substeps, recorded, dimension)
    for source, case in (("OE9", "oe9"), ("PLAXIS", "oe9_plaxis")):
        yield case, "Kratos", oe9(source, substeps, dimension)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("--substeps", type=int, default=8,
                        help="Increments per 0.1%% or pressure interval")
    parser.add_argument("--dimension", type=int, choices=(2, 3), default=2)
    parser.add_argument("--texas", action="store_true", help="Run the North footing sand tests")
    args = parser.parse_args()
    if args.substeps < 1:
        parser.error("--substeps must be positive")
    Kratos.Logger.GetDefaultOutput().SetSeverity(Kratos.Logger.Severity.WARNING)
    with args.output.open("w", newline="", encoding="utf-8") as stream:
        writer = None
        for case, series, path in histories(args.substeps, args.dimension, args.texas):
            if writer is None:
                fields = ["case", "series", "branch"] + [key for key in path[0] if key != "branch"]
                writer = csv.DictWriter(stream, fieldnames=fields, lineterminator="\n")
                writer.writeheader()
            for row in path:
                writer.writerow({"case": case, "series": series, "branch": "load", **row})


if __name__ == "__main__":
    main()
