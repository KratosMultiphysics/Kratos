"""Section 7.2 of arXiv:2609.27348 with the Kratos proximal trust-region algorithm (P0 control analogue).

Writes a Table-1-style summary (CSV and Markdown), a Figure-1-style plot of the desired state, the
computed state and the control on the finest mesh, and the convergence history of U_tau.

    python3 run_semilinear_tv_benchmark.py [--meshes 16 32 64 128 256] [--model custom|lbfgs] [--output results]
"""
import argparse
import os

import numpy
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.tri as mtri

import KratosMultiphysics as Kratos
from test_proximal_trust_region_semilinear_benchmark import RunSemilinearBenchmark


def PlotFields(result: dict, file_name: str) -> None:
    x, y = result["coordinates"][:, 0], result["coordinates"][:, 1]
    triangulation = mtri.Triangulation(x, y, result["connectivity"])
    desired = numpy.sin(2.0 * numpy.pi * x) * numpy.sin(2.0 * numpy.pi * y)
    control_limit = float(numpy.max(numpy.abs(result["control"])))

    figure, axes = plt.subplots(1, 3, figsize=(15.0, 4.4), constrained_layout=True)
    panels = [("Desired state $u_d$", desired, "gouraud", (-1.0, 1.0)),
              ("State $u_h$", result["state"], "gouraud", (-1.0, 1.0))]
    for axis, (title, values, shading, limits) in zip(axes[:2], panels):
        image = axis.tripcolor(triangulation, values, shading=shading, cmap="RdBu_r", vmin=limits[0], vmax=limits[1])
        figure.colorbar(image, ax=axis, shrink=0.9)
        axis.set_title(title)
    image = axes[2].tripcolor(triangulation, facecolors=result["control"], cmap="RdBu_r", vmin=-control_limit, vmax=control_limit)
    figure.colorbar(image, ax=axes[2], shrink=0.9)
    axes[2].set_title("Control $z_h$ (element-wise)")
    for axis in axes:
        axis.set_aspect("equal")
        axis.set_xlabel("$x_1$")
        axis.set_ylabel("$x_2$")
        axis.set_xlim(0.0, 1.0)
        axis.set_ylim(0.0, 1.0)
    figure.suptitle(f"Semilinear TV control, n = {result['n']} ({result['control_dofs']} control dofs), $U_\\tau$ = {result['stationarity_bound']:.2e}")
    figure.savefig(file_name, dpi=150)
    plt.close(figure)


def PlotConvergence(results: 'list[dict]', file_name: str, tolerance: float) -> None:
    figure, axis = plt.subplots(figsize=(6.0, 4.2), constrained_layout=True)
    for result in results:
        history = result["stationarity_history"]
        axis.semilogy(range(len(history)), history, marker="o", label=f"n = {result['n']}")
    axis.axhline(tolerance, color="k", linestyle="--", linewidth=1.0, label=r"$\varepsilon$")
    axis.set_xlabel("accepted iterate k")
    axis.set_ylabel(r"$U_\tau(w^k)$")
    axis.set_title("Stationarity certificate under mesh refinement")
    axis.legend()
    figure.savefig(file_name, dpi=150)
    plt.close(figure)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--meshes", type=int, nargs="+", default=[16, 32, 64, 128, 256])
    parser.add_argument("--model", default="custom", choices=["custom", "lbfgs", "zero"])
    parser.add_argument("--output", default="results")
    parser.add_argument("--max-iter", type=int, default=500)
    arguments = parser.parse_args()

    Kratos.Logger.GetDefaultOutput().SetSeverity(Kratos.Logger.Severity.WARNING)
    os.makedirs(arguments.output, exist_ok=True)
    columns = ["n", "control_dofs", "accepted", "outer_trials", "dual", "model_dual", "newton", "time", "stationarity_bound"]
    headers = ["n", "Control dofs", "Accepted", "Outer trials", "Dual", "Model IP", "State Newton", "Time (s)", "U_tau"]

    results = []
    for n in arguments.meshes:
        result = RunSemilinearBenchmark(n, model=arguments.model, max_iter=arguments.max_iter)
        results.append(result)
        print(" | ".join(f"{h} = {result[c]:.3e}" if c in ["time", "stationarity_bound"] else f"{h} = {result[c]}" for h, c in zip(headers, columns)), flush=True)

    prefix = os.path.join(arguments.output, f"semilinear_tv_{arguments.model}")
    with open(prefix + "_table.csv", "w") as csv_file:
        csv_file.write(",".join(columns) + "\n")
        for result in results:
            csv_file.write(",".join(str(result[c]) for c in columns) + "\n")
    with open(prefix + "_table.md", "w") as md_file:
        md_file.write("| " + " | ".join(headers) + " |\n|" + "---|" * len(headers) + "\n")
        for result in results:
            md_file.write("| " + " | ".join(f"{result[c]:.2f}" if c == "time" else (f"{result[c]:.2e}" if c == "stationarity_bound" else str(result[c])) for c in columns) + " |\n")
    PlotFields(results[-1], prefix + f"_fields_n{results[-1]['n']}.png")
    PlotConvergence(results, prefix + "_convergence.png", 1e-6)
    print(f"Written {prefix}_table.csv/.md, {prefix}_fields_n{results[-1]['n']}.png and {prefix}_convergence.png")
