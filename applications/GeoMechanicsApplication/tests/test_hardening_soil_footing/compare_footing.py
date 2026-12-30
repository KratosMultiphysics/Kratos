"""Compare incremental quarter-model reactions with the 30-minute North envelope."""

import argparse
import csv
from math import isclose, isfinite, sqrt
from sys import float_info
from pathlib import Path


def read(path):
    with path.open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream))


def load_at(curve, settlement):
    """Interpolate on the monotone displacement grid without extrapolating."""
    for (x0, y0), (x1, y1) in zip(curve, curve[1:]):
        # The final time is computed by dividing by the step, then
        # converted back to settlement. Allow roundoff in these operations.
        if isclose(settlement, x1, rel_tol=4 * float_info.epsilon):
            return y1
        if x0 <= settlement <= x1:
            return y0 + (y1 - y0) * (settlement - x0) / (x1 - x0)
    return None


def simulation(path):
    rows = read(path)
    curve = [(float(r["settlement_mm"]), float(r["load_kN"])) for r in rows]
    residuals = [abs(float(r["imbalance_kN"])) for r in rows]
    if len(curve) < 2 or curve[0] != (0.0, 0.0):
        raise ValueError(f"Missing settlement datum or positive increment in {path}")
    if not all(isfinite(x) and isfinite(y) for x, y in curve) or not all(map(isfinite, residuals)):
        raise ValueError(f"Nonfinite reaction data in {path}")
    if any(a[0] >= b[0] for a, b in zip(curve, curve[1:])):
        raise ValueError(f"Settlement must increase in {path}")
    return curve, max(residuals)


def summarize(name, curve, residual, fields, baseline, details, metrics):
    errors = []
    errors_to_25 = []
    for source, settlement, observed in fields:
        value = load_at(curve, settlement)
        error = percentage = None
        if value is not None:
            error = value - observed
            percentage = 100 * error / observed
            if source == "figure":
                errors.append(error)
                if settlement <= 25.0:
                    errors_to_25.append(error)
        details.writerow([name, source, settlement, observed, value, error, percentage])

    load_25 = load_at(curve, 25.0)
    change = None
    if residual is not None and baseline and load_25 is not None:
        change = 100 * (load_25 / baseline - 1)

    def rmse(values):
        return sqrt(sum(d * d for d in values) / len(values)) if values else None

    metrics.writerow([name, *curve[-1], load_25, load_at(curve, 150.0), change, residual,
                      len(errors), rmse(errors), len(errors_to_25), rmse(errors_to_25)])


def plot(curve, published, fields, output):
    import matplotlib.pyplot as plt  # Optional, only for --plot

    fig, axes = plt.subplots(1, 2, figsize=(10, 4.4))
    data = [(0., 0.)] + [(x, y) for source, x, y in fields if source == "figure"]
    anchors = [(x, y) for source, x, y in fields if source == "table"]
    for ax, end, top in zip(axes, (26, 155), (5600, 11000)):
        ax.plot(*zip(*data), "o-", color="#364652", lw=1, ms=4, label="FHWA · Fig. 4.12")
        ax.plot(*zip(*anchors), "s", color="#364652", mfc="white", ms=7, label="FHWA · Table 5.5")
        ax.plot(*zip(*published), "--", color="#bc5907", label="PLAXIS · axisymmetric HS")
        ax.plot(*zip(*curve), color="#00746b", lw=2, label="Kratos · 3D square")
        ax.set(xlabel="Settlement (mm)", ylabel="Applied load (kN)", xlim=(0, end), ylim=(0, top))
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
        ax.grid(axis="y", color="#dee5ec", lw=0.6)
        ax.set_axisbelow(True)
    axes[0].set_title("North footing · working range", loc="left", size=11)
    axes[1].set_title("Full measured envelope", loc="left", size=11)
    fig.legend(*axes[0].get_legend_handles_labels(), loc="lower center",
               ncol=4, frameon=False, fontsize=9)
    fig.tight_layout(rect=(0, 0.09, 1, 1))
    fig.savefig(output / "north_footing.png", dpi=180)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("curves", type=Path, nargs="+",
                        help="First file is the numerical baseline for changes and plotting")
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--plot", action="store_true")
    args = parser.parse_args()
    folder = Path(__file__).resolve().parent
    fields = [(r["source"], float(r["settlement_mm"]), float(r["load_kN"]))
              for r in read(folder / "texas_footing.csv")]
    published = [(float(r["settlement_mm"]), float(r["plaxis_kN"]))
                 for r in read(folder / "texas_axisymmetric.csv")]
    cases = {p.stem: simulation(p) for p in args.curves}
    if len(cases) != len(args.curves):
        parser.error("Use distinct names for the input curves")
    if "axisymmetric" in cases:
        parser.error("The name axisymmetric is reserved for the published curve")
    curve, _ = next(iter(cases.values()))
    baseline = load_at(curve, 25.0)
    args.output.mkdir(parents=True, exist_ok=True)
    with (args.output / "field_differences.csv").open("w", newline="", encoding="utf-8") as d, \
            (args.output / "field_metrics.csv").open("w", newline="", encoding="utf-8") as m:
        details = csv.writer(d, lineterminator="\n")
        metrics = csv.writer(m, lineterminator="\n")
        details.writerow(["case", "source", "settlement_mm", "measured_kN", "load_kN",
                          "difference_kN", "error_pct"])
        metrics.writerow(["case", "last_mm", "last_kN", "load_25_kN", "load_150_kN",
                          "change_25_pct", "max_imbalance_kN", "figure_points", "rmse_kN",
                          "figure_points_to_25", "rmse_to_25_kN"])
        summarize("axisymmetric", published, None, fields, baseline, details, metrics)
        for name, (points, residual) in cases.items():
            summarize(name, points, residual, fields, baseline, details, metrics)
    if args.plot:
        plot(curve, published, fields, args.output)


if __name__ == "__main__":
    main()
