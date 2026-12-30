"""Compare Hardening Soil paths with laboratory and published numerical data."""

import argparse
import csv
from collections import defaultdict
from math import isclose, isfinite, sqrt
from pathlib import Path


def rows(path):
    with path.open(newline="", encoding="utf-8") as stream:
        yield from csv.DictReader(stream)


def interpolate(points, x):
    """Use first arrival at the control value, including on nonmonotone q paths."""
    x0, y0 = points[0]
    if isclose(x, x0, abs_tol=1e-9):
        return y0
    for x1, y1 in points:
        if isclose(x, x1, abs_tol=1e-9):
            return y1
        if min(x0, x1) < x < max(x0, x1):
            return y0 + (y1 - y0) * (x - x0) / (x1 - x0)
        x0, y0 = x1, y1
    return None


def observations(folder):
    curves = defaultdict(list)

    for name in ("hostun_oedometer", "karlsruhe_oedometer"):
        for row in rows(folder / f"{name}.csv"):
            source = row["source"]
            case = {"OE9": "oe9", "PLAXIS": "oe9_plaxis"}.get(source, name)
            key = case, row["branch"], "axial_pct", source
            curves[key].append((float(row["vertical_kpa"]), float(row["axial_pct"])))

    for row in rows(folder / "hostun_drained.csv"):
        strain, ratio = float(row["axial_pct"]), float(row["stress_ratio"])
        for quantity, value in (("stress_ratio", ratio), ("q_kpa", 300 * (ratio - 1)),
                                ("volume_pct", float(row["volume_pct"]))):
            curves["hostun_drained", "load", quantity, row["source"]].append((strain, value))

    for row in rows(folder / "hostun_drained_unload.csv"):
        key = "hostun_drained", "unload", "unload_pct", row["source"]
        curves[key].append((float(row["q_kpa"]), float(row["axial_pct"])))

    for name in ("hostun_undrained", "hostun_effective_path"):
        for row in rows(folder / f"{name}.csv"):
            case = "hostun_undrained_" + row["cell_kpa"]
            if name == "hostun_effective_path":
                values = [("p_kpa", "q_kpa")]
            else:
                values = [("stress_ratio", "axial_pct"), ("pressure_ratio", "axial_pct")]
                key = case, "load", "excess_kpa", row["source"]
                excess = float(row["cell_kpa"]) * float(row["pressure_ratio"])
                curves[key].append((float(row["axial_pct"]), excess))
            for quantity, control in values:
                key = case, "load", quantity, row["source"]
                curves[key].append((float(row[control]), float(row[quantity])))

    for row in rows(folder / "karlsruhe_triaxial.csv"):
        source = row["source"]
        case = "tmd13" if source == "PLAXIS" else source.lower()
        for quantity in ("q_kpa", "volume_pct"):
            point = float(row["axial_pct"]), float(row[quantity])
            curves[case, "load", quantity, source].append(point)

    if (folder / "texas_triaxial.csv").is_file():
        for row in rows(folder / "texas_triaxial.csv"):
            case = "texas_" + row["cell_kPa"]
            for source, column in (("experiment", "measured_q_kPa"), ("PLAXIS", "plaxis_q_kPa")):
                point = float(row["axial_percent"]), float(row[column])
                curves[case, "load", "q_kpa", source].append(point)
    return curves


def predictions(path):
    curves = defaultdict(list)
    for row in rows(path):
        case, branch, series = row["case"], row["branch"], row["series"]
        strain, vertical = float(row["axial_pct"]), float(row["vertical_kpa"])
        if case in ("oe9", "oe9_plaxis", "hostun_oedometer"):
            key = case, branch, "axial_pct", series
            previous = {"unload": "load", "reload": "unload"}.get(branch)
            if previous and not curves[key]:
                end = curves[case, previous, "axial_pct", series][-1]
                if not isclose(end[0], vertical, abs_tol=1e-9):
                    curves[key].append(end)
            curves[key].append((vertical, strain))
            continue

        radial = float(row["radial_kpa"])
        q = vertical - radial
        if case == "hostun_drained" and branch == "unload":
            key = case, branch, "unload_pct", series
            if not curves[key]:
                end_strain, end_q = curves[case, "load", "q_kpa", series][-1]
                curves[key].append((end_q, end_strain))
            curves[key].append((q, strain))
            continue
        if case.startswith("hostun_undrained"):
            cell = float(case.rsplit("_", 1)[1])
            excess = float(row["excess_kpa"])
            curves[case, branch, "excess_kpa", series].append((strain, excess))
            curves[case, branch, "pressure_ratio", series].append((strain, excess / cell))
            curves[case, branch, "p_kpa", series].append((q, radial + q / 3))
        else:
            curves[case, branch, "q_kpa", series].append((strain, q))
            if not case.startswith("texas"):
                volume = float(row["volume_pct"])
                curves[case, branch, "volume_pct", series].append((strain, volume))
        if case.startswith("hostun"):
            curves[case, branch, "stress_ratio", series].append((strain, vertical / radial))
    return curves


def align_datums(curves):
    offsets = {}
    for (case, branch, quantity, label), points in curves.items():
        if branch not in ("load", "unload", "reload") or not label:
            raise ValueError(f"Invalid branch or series in {case}")
        if not all(isfinite(x) and isfinite(y) for x, y in points):
            raise ValueError(f"Non-finite {quantity} in {case}, {label}")
        if case == "hostun_oedometer" and branch == "load":
            offsets[label] = interpolate(points, 25)
            if offsets[label] is None:
                raise ValueError(f"{label} omits the 25 kPa datum")
    for (case, _, _, label), points in curves.items():
        if case == "hostun_oedometer":
            points[:] = [(x, y - offsets[label]) for x, y in points]


def errors_at(points, path):
    """Yield only controls covered by both the reference and predicted paths."""
    for x, y in points:
        value = interpolate(path, x)
        if y is not None and value is not None:
            yield x, y, value, value - y


def first_peak(points):
    """Return the start of a plateau within numerical roundoff."""
    maximum = max(y for _, y in points)
    return next((x, y) for x, y in points if isclose(y, maximum, abs_tol=1.e-9))


def compare(observed, predicted, output):
    with (output / "differences.csv").open("w", newline="") as details, \
            (output / "metrics.csv").open("w", newline="") as summary:
        differences = csv.writer(details)
        metrics = csv.writer(summary)
        fields = ["case", "series", "branch", "source", "quantity", "control", "samples"]
        differences.writerow(fields + ["x", "reference", "prediction", "difference"])
        metrics.writerow(fields + ["n", "total", "x_min", "x_max", "bias", "rmse",
                                   "reference_peak_x", "reference_peak", "prediction_peak_x",
                                   "prediction_peak"])
        for (case, branch, quantity, series), path in predicted.items():
            control = {"p_kpa": "q_kpa", "unload_pct": "q_kpa",
                       "axial_pct": "vertical_kpa"}.get(quantity, "axial_pct")
            for key, reference in observed.items():
                if key[:3] != (case, branch, quantity):
                    continue
                groups = {"curve": reference}
                if case.startswith(("tmd", "oe9")):
                    levels = (0.5, 1, 2, 5, 10) if case.startswith("tmd") else (100, 200, 300)
                    groups["levels"] = [(x, interpolate(reference, x)) for x in levels]
                for group, points in groups.items():
                    prefix = [case, series, branch, key[3], quantity, control, group]
                    errors, controls = [], []
                    for x, y, value, error in errors_at(points, path):
                        errors.append(error)
                        controls.append(x)
                        differences.writerow(prefix + [x, y, value, error])
                    count = len(errors)
                    stats = [""] * 4
                    if count:
                        rmse = sqrt(sum(e * e for e in errors) / count)
                        stats = [min(controls), max(controls), sum(errors) / count, rmse]
                    peaks = [first_peak(p) for p in (reference, path)]
                    metrics.writerow(prefix + [count, len(points), *stats,
                                               *peaks[0], *peaks[1]])


def plot(observed, predicted, output):
    import matplotlib.pyplot as plt  # Optional, only for --plot

    labels = {"unload_pct": "Axial compression (%)", "excess_kpa": "Excess pressure (kPa)",
              "axial_pct": "Axial compression (%)", "vertical_kpa": "Vertical stress (kPa)",
              "volume_pct": "Volumetric compression (%)", "q_kpa": "Deviator stress (kPa)",
              "stress_ratio": "Effective stress ratio σ′₁ / σ′₃",
              "pressure_ratio": "Excess pressure ratio Δu / σc",
              "p_kpa": "Mean effective stress (kPa)"}
    titles = {"hostun_drained": "Hostun · drained at 300 kPa",
              "hostun_oedometer": "Hostun · oedometer from 25 kPa",
              "hostun_undrained_300": "Hostun · undrained at 300 kPa",
              "hostun_undrained_600": "Hostun · undrained at 600 kPa",
              "oe9": "OE9 · 407–0–407 kPa",
              "oe9_plaxis": "OE9 · PLAXIS · 400–50 kPa",
              "tmd12": "TMD12 · holdout at 100 kPa",
              "tmd13": "TMD13 · calibration at 200 kPa",
              "tmd14": "TMD14 · holdout at 300 kPa"}
    studies = {"hostun_drained": ["hostun_drained", "hostun_oedometer"],
               "hostun_undrained": ["hostun_undrained_300", "hostun_undrained_600"],
               "karlsruhe_triaxial": ["tmd12", "tmd13", "tmd14"],
               "karlsruhe_oedometer": ["oe9", "oe9_plaxis"],
               "texas_triaxial": ["texas_34.5", "texas_138", "texas_345"]}
    present = {key[0] for key in predicted}
    for study, cases in studies.items():
        panels = list(dict.fromkeys(
            (case, q) for case in cases if case in present
            for name, _, q, _ in observed if name == case and q not in ("excess_kpa", "unload_pct")
        ))
        if study == "karlsruhe_triaxial":
            panels.sort(key=lambda panel: panel[1])
        if not panels:
            continue
        cols = 2 if len(panels) == 4 else min(3, len(panels))
        height = (len(panels) + cols - 1) // cols
        fig, axes = plt.subplots(height, cols, figsize=(4.3 * cols, 3.2 * height + 0.8),
                                 squeeze=False)
        handles, series = {}, {}
        for ax in axes.flat[len(panels):]:
            ax.set_visible(False)
        for ax, (case, quantity) in zip(axes.flat, panels):
            for curves in (observed, predicted):
                for (name, branch, q, label), points in curves.items():
                    unload = q == "unload_pct" and quantity == "q_kpa"
                    if name != case or (q != quantity and not unload):
                        continue
                    x, y = zip(*points)
                    if quantity == "p_kpa" or unload:
                        x, y = y, x
                    if curves is observed:
                        marker, label = {"paper": ("s", "Schanz et al."),
                                         "PLAXIS": ("s", "PLAXIS"),
                                         "experiment_b": ("^", "Measured B")}.get(
                                             label, ("o", "Measured"))
                        color = "#cf6200" if marker == "s" else "#233449"
                        line, = ax.plot(x, y, marker, ms=4, mfc="none", color=color,
                                        markevery=5 if len(x) > 100 else 1)
                    else:
                        n = series.setdefault(label, len(series))
                        line, = ax.plot(x, y, ("-", "--", "-.", ":")[n % 4], lw=1.7,
                                        color=("#007f84", "#7842a8", "#b12455", "#54850c")[n % 4])
                    handles[label] = line
            horizontal = {"p_kpa": "p_kpa", "axial_pct": "vertical_kpa"}
            ax.set(xlabel=labels[horizontal.get(quantity, "axial_pct")],
                   ylabel=labels["q_kpa" if quantity == "p_kpa" else quantity])
            title = titles.get(case, f"Texas · drained at {case.split('_')[-1]} kPa")
            ax.set_title(title, fontsize=10, loc="left", weight="bold")
            ax.spines["top"].set_visible(False)
            ax.spines["right"].set_visible(False)
            ax.grid(alpha=0.18)
        fig.legend(handles.values(), handles.keys(), loc="lower center",
                   ncol=min(len(handles), cols + 1), frameon=False, fontsize=9)
        fig.tight_layout(rect=(0, 0.8 / fig.get_figheight(), 1, 1))
        fig.savefig(output / f"{study}.png", dpi=160, bbox_inches="tight")
        plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("predictions", type=Path)
    parser.add_argument("--fixtures", type=Path, default=Path(__file__).parent / "fixtures")
    parser.add_argument("--output", type=Path, default=Path("report"))
    parser.add_argument("--plot", action="store_true")
    args = parser.parse_args()
    predicted = predictions(args.predictions)
    observed = observations(args.fixtures)
    if not predicted or not {k[0] for k in predicted} <= {k[0] for k in observed}:
        parser.error("No predictions or an unknown case in the input")
    for curves in (observed, predicted):
        align_datums(curves)
    args.output.mkdir(exist_ok=True, parents=True)
    compare(observed, predicted, args.output)
    if args.plot:
        plot(observed, predicted, args.output)


if __name__ == "__main__":
    main()
