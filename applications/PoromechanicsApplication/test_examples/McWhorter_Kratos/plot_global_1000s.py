#!/usr/bin/env python3
"""
Generate Grafic_Validacio_Global_1000s.png for the McWhorter 1D benchmark
using Kratos_100elem_full_snapshots.csv and PorousLab_100elem_full_snapshots.csv.
- English titles and axis labels with clean mathtext (no stray '$')
- No overall figure suptitle and no summary text boxes
- Legends placed cleanly outside the plotted curves
"""

import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D


def main():
    case_dir = os.path.dirname(os.path.abspath(__file__))
    kratos_csv = os.path.join(case_dir, "Kratos_100elem_full_snapshots.csv")
    porous_csv = os.path.join(case_dir, "PorousLab_100elem_full_snapshots.csv")

    df_kratos = pd.read_csv(kratos_csv)
    df_porous = pd.read_csv(porous_csv)

    plt.style.use(
        "seaborn-v0_8-whitegrid"
        if "seaborn-v0_8-whitegrid" in plt.style.available
        else "default"
    )
    plt.rcParams["font.sans-serif"] = ["DejaVu Sans", "Helvetica", "Arial"]
    plt.rcParams["axes.edgecolor"] = "#cccccc"
    plt.rcParams["axes.linewidth"] = 0.9

    times = [25, 100, 500, 1000]
    colors_time = {
        25: "#008080",
        100: "#0055d4",
        500: "#8a2be2",
        1000: "#d91438",
    }

    fig, axes = plt.subplots(2, 2, figsize=(15, 11.2), dpi=300)
    ax_pl, ax_pg = axes[0, 0], axes[0, 1]
    ax_sl, ax_err = axes[1, 0], axes[1, 1]

    # (a) Liquid pressure Pl(x)
    for t in times:
        c = colors_time[t]
        dp = df_porous[df_porous["Temps"] == t].sort_values("X")
        dk = df_kratos[df_kratos["Temps"] == t].sort_values("X")
        ax_pl.plot(dp["X"], dp["Pl"] / 1000.0, "--", color=c, lw=2.2, alpha=0.88)
        ax_pl.plot(
            dk["X"], dk["Pl"] / 1000.0, "-", color=c, lw=1.7,
            markevery=8, marker="o", markersize=5.0,
            markerfacecolor="white", markeredgewidth=1.4,
        )
    ax_pl.set_title(r"(a) Liquid Pressure Profile $P_l(x)$", fontsize=12.5, fontweight="bold", pad=10)
    ax_pl.set_xlabel(r"Position $x$ [m]", fontsize=11, fontweight="semibold")
    ax_pl.set_ylabel(r"Liquid Pressure $P_l$ [kPa]", fontsize=11, fontweight="semibold")
    ax_pl.set_xlim(0.0, 2.6)
    ax_pl.grid(True, linestyle=":", alpha=0.6)

    # (b) Gas pressure Pg(x)
    for t in times:
        c = colors_time[t]
        dp = df_porous[df_porous["Temps"] == t].sort_values("X")
        dk = df_kratos[df_kratos["Temps"] == t].sort_values("X")
        ax_pg.plot(dp["X"], dp["Pg"] / 1000.0, "--", color=c, lw=2.2, alpha=0.88)
        ax_pg.plot(
            dk["X"], dk["Pg"] / 1000.0, "-", color=c, lw=1.7,
            markevery=8, marker="s", markersize=5.0,
            markerfacecolor="white", markeredgewidth=1.4,
        )
    ax_pg.set_title(r"(b) Gas Pressure Profile $P_g(x)$", fontsize=12.5, fontweight="bold", pad=10)
    ax_pg.set_xlabel(r"Position $x$ [m]", fontsize=11, fontweight="semibold")
    ax_pg.set_ylabel(r"Gas Pressure $P_g$ [kPa]", fontsize=11, fontweight="semibold")
    ax_pg.set_xlim(0.0, 2.6)
    ax_pg.grid(True, linestyle=":", alpha=0.6)

    # (c) Liquid saturation Sl(x)
    for t in times:
        c = colors_time[t]
        dp = df_porous[df_porous["Temps"] == t].sort_values("X")
        dk = df_kratos[df_kratos["Temps"] == t].sort_values("X")
        ax_sl.plot(dp["X"], dp["Sl"], "--", color=c, lw=2.2, alpha=0.88)
        ax_sl.plot(
            dk["X"], dk["Sl"], "-", color=c, lw=1.7,
            markevery=8, marker="^", markersize=5.2,
            markerfacecolor="white", markeredgewidth=1.4,
        )
    ax_sl.set_title(r"(c) Imbibition Front: Liquid Saturation $S_l(x)$", fontsize=12.5, fontweight="bold", pad=10)
    ax_sl.set_xlabel(r"Position $x$ [m]", fontsize=11, fontweight="semibold")
    ax_sl.set_ylabel(r"Liquid Saturation $S_l$ [-]", fontsize=11, fontweight="semibold")
    ax_sl.set_xlim(0.0, 2.6)
    ax_sl.set_ylim(0.0, 0.85)
    ax_sl.grid(True, linestyle=":", alpha=0.6)

    # (d) Absolute spatial discrepancy |P_Kratos - P_PorousLab|
    for t in times:
        c = colors_time[t]
        dp = df_porous[df_porous["Temps"] == t].sort_values("X")
        dk = df_kratos[df_kratos["Temps"] == t].sort_values("X")
        err_pl = np.abs(dk["Pl"].values - dp["Pl"].values)
        err_pg = np.abs(dk["Pg"].values - dp["Pg"].values)
        ax_err.plot(
            dk["X"], err_pl, "-", color=c, lw=1.8,
            label=rf"$|\Delta P_l|$ ($t = {t}\ \mathrm{{s}}$)",
        )
        if t in (25, 1000):
            ax_err.plot(
                dk["X"], err_pg, ":", color=c, lw=1.8,
                label=rf"$|\Delta P_g|$ ($t = {t}\ \mathrm{{s}}$)",
            )
    ax_err.set_title(
        r"(d) Spatial Discrepancy $|P_{\mathrm{Kratos}} - P_{\mathrm{PorousLab}}|$",
        fontsize=12.5, fontweight="bold", pad=10,
    )
    ax_err.set_xlabel(r"Position $x$ [m]", fontsize=11, fontweight="semibold")
    ax_err.set_ylabel("Absolute Pressure Difference [Pa]", fontsize=11, fontweight="semibold")
    ax_err.set_xlim(0.0, 2.6)
    ax_err.grid(True, linestyle=":", alpha=0.6)
    # Place panel (d) legend outside below the subplot
    ax_err.legend(
        loc="upper center",
        bbox_to_anchor=(0.5, -0.15),
        ncol=3,
        frameon=True,
        facecolor="white",
        edgecolor="#cbd5e0",
        fontsize=9.5,
    )

    # Shared figure-level legend outside above all panels (for panels a, b, c)
    shared_handles = [
        Line2D([0], [0], color="#222222", lw=1.8, linestyle="-", marker="o",
               markersize=5.2, markerfacecolor="white", markeredgewidth=1.4,
               label="Kratos Multiphysics"),
        Line2D([0], [0], color="#222222", lw=2.2, linestyle="--",
               label="PorousLab (MATLAB)"),
    ] + [
        Line2D([0], [0], color=colors_time[t], lw=2.4, linestyle="-", label=f"t = {t} s")
        for t in times
    ]
    fig.legend(
        handles=shared_handles,
        loc="upper center",
        bbox_to_anchor=(0.5, 0.99),
        ncol=6,
        frameon=True,
        facecolor="white",
        edgecolor="#cbd5e0",
        fontsize=10.5,
        columnspacing=1.5,
        handlelength=2.4,
    )

    plt.tight_layout(rect=[0.0, 0.06, 1.0, 0.93])

    out_path = os.path.join(case_dir, "Grafic_Validacio_Global_1000s.png")
    plt.savefig(out_path, dpi=300, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved clean English global validation figure to: {out_path}")


if __name__ == "__main__":
    main()
