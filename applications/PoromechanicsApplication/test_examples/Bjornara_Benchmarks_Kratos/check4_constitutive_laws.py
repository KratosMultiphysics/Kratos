#!/usr/bin/env python3
"""
Check 4: Constitutive Laws Verification Inside Element
- Evaluates Sw(pc), dSw/dpc, krw, krn at 10 capillary pressure values inside Kratos element
- Compares against analytical formulas (verifying Bjornara's 1/3 exponent for krn)
- Saves check4_constitutive_comparison.csv
"""

import os
import sys
import json
import numpy as np
import pandas as pd

import KratosMultiphysics as KM
import KratosMultiphysics.PoromechanicsApplication as KP
from KratosMultiphysics.PoromechanicsApplication.poromechanics_analysis import PoromechanicsAnalysis

def analytical_vg_mualem(pc_vals, pb=1.0e4, m=2.0/3.0, Slr=0.0, Sgr=0.0, krmin=1.0e-6):
    n = 1.0 / (1.0 - m)
    results = []
    for pc in pc_vals:
        if pc <= 0.0:
            Se = 1.0
            Sw = 1.0 - Sgr
            dSw_dpc = 0.0
            krw = 1.0
            krn = krmin
        else:
            pc_norm = pc / pb
            inner = 1.0 + pc_norm**n
            Se = inner**(-m)
            Sw = (1.0 - Sgr - Slr) * Se + Slr
            dSw_dpc = -m * (1.0 - Sgr - Slr) * (inner**(-(m + 1.0))) * (pc_norm**(n - 1.0)) * (n / pb)

            # Mualem relative permeabilities with gamma = 1/3 (Bjornara & Aker 2008)
            term = 1.0 - Se**(1.0 / m)
            term = max(0.0, term)
            bracket = 1.0 - term**m
            krw = max(krmin, np.sqrt(Se) * (bracket**2))
            krn = max(krmin, ((1.0 - Se)**(1.0 / 3.0)) * (term**(2.0 * m)))

        results.append({
            "pc_Pa": pc,
            "Sw_analytical": Sw,
            "dSw_dpc_analytical": dSw_dpc,
            "krw_analytical": krw,
            "krn_analytical": krn
        })
    return pd.DataFrame(results)

def run_check4():
    print("=== STARTING CHECK 4: CONSTITUTIVE LAWS IN ELEMENT ===")
    out_dir = os.path.dirname(os.path.abspath(__file__))
    curr_dir = os.getcwd()
    os.chdir(out_dir)

    try:
        # 10 test capillary pressure points from 100 Pa to 1 MPa
        pc_values = np.logspace(2, 6, 10)

        pb = 1.0e4
        m = 2.0 / 3.0
        Slr = 0.0
        Sgr = 0.0
        krmin = 1.0e-6

        df_ana = analytical_vg_mualem(pc_values, pb=pb, m=m, Slr=Slr, Sgr=Sgr, krmin=krmin)

        # Initialize Kratos ModelPart via PoromechanicsAnalysis
        with open("ProjectParameters_setup1.json") as f:
            pdict = json.load(f)
        pdict["problem_data"]["echo_level"] = 0
        pdict["problem_data"]["end_time"] = 0.001
        pdict["solver_settings"]["echo_level"] = 0

        model = KM.Model()
        params = KM.Parameters(json.dumps(pdict))
        analysis = PoromechanicsAnalysis(model, params)
        analysis.Initialize()

        mp = analysis._GetSolver().GetComputingModelPart()
        elem = mp.Elements[1]
        pinfo = mp.ProcessInfo

        # Geometric permeability factor for element 1
        # Elem 1 is dx = 0.5 m, dy = 1.0 m.
        # Nodes: 0:(0,0), 1:(0.5,0), 2:(0.5,1), 3:(0,1)
        # K_geom(0, 1) = int (dN0/dx * dN1/dx + dN0/dy * dN1/dy) dA
        # With K_xx = 1e-10:
        geom = elem.GetGeometry()
        xs = [nd.X for nd in geom]
        ys = [nd.Y for nd in geom]
        dx = max(xs) - min(xs)
        dy = max(ys) - min(ys)
        area = dx * dy
        pinfo[KM.DELTA_TIME] = 1.0
        c_fact = (0.2 * area / 1.0) / len(geom)
        # Analytical Q4 intrinsic permeability matrix entry K_01 for isotropic K_xx = 1e-10
        K_xx = 1.0e-10
        K_geom_01 = K_xx * (-dy / (3.0 * dx) + dx / (6.0 * dy))
        mu_l = 1.0e-3
        mu_g = 2.0e-2

        element_results = []
        for pc in pc_values:
            pg_val = 1.0e6
            pl_val = pg_val - pc
            # Set step 1 fully saturated (pc = -100 -> Sl_old = 1.0) so storage RHS gives Sl_new - 1.0 directly
            for nd in geom:
                nd.SetSolutionStepValue(KP.GAS_PRESSURE, 0, pg_val)
                nd.SetSolutionStepValue(KP.LIQUID_PRESSURE, 0, pl_val)
                nd.SetSolutionStepValue(KP.GAS_PRESSURE, 1, pg_val)
                nd.SetSolutionStepValue(KP.LIQUID_PRESSURE, 1, pg_val + 100.0)

            lhs = KM.Matrix()
            rhs = KM.Vector()
            elem.CalculateLocalSystem(lhs, rhs, pinfo)

            # Node 0 pl is DOF index 2, pg is DOF index 3
            c_lg_elem = lhs[2, 3]
            dSldPc_elem = c_lg_elem / c_fact
            # Uniform pressures => K_pl = 0 => rhs[2] = -c_fact * (Sw_elem - 1.0)
            Sw_elem = 1.0 - rhs[2] / c_fact
            krw_elem = lhs[2, 6] * mu_l / K_geom_01
            krn_elem = lhs[3, 7] * mu_g / K_geom_01

            element_results.append({
                "pc_Pa": pc,
                "Sw_element": Sw_elem,
                "dSw_dpc_element": dSldPc_elem,
                "krw_element": krw_elem,
                "krn_element": krn_elem
            })

        df_elem = pd.DataFrame(element_results)
        df_merged = pd.merge(df_ana, df_elem, on="pc_Pa")

        # Compute relative differences
        df_merged["rel_diff_Sw"] = np.abs(df_merged["Sw_element"] - df_merged["Sw_analytical"]) / df_merged["Sw_analytical"]
        df_merged["rel_diff_dSw_dpc"] = np.abs(df_merged["dSw_dpc_element"] - df_merged["dSw_dpc_analytical"]) / np.abs(df_merged["dSw_dpc_analytical"])
        df_merged["rel_diff_krw"] = np.abs(df_merged["krw_element"] - df_merged["krw_analytical"]) / df_merged["krw_analytical"]
        df_merged["rel_diff_krn"] = np.abs(df_merged["krn_element"] - df_merged["krn_analytical"]) / df_merged["krn_analytical"]

        csv_path = os.path.join(out_dir, "check4_constitutive_comparison.csv")
        df_merged.to_csv(csv_path, index=False)
        print(f"Saved constitutive comparison to: {csv_path}")

        print("\n=== CONSTITUTIVE LAWS EVALUATION (10 POINTS) ===")
        cols_show = ["pc_Pa", "Sw_analytical", "Sw_element", "krw_analytical", "krw_element", "krn_analytical", "krn_element", "rel_diff_krn"]
        print(df_merged[cols_show].to_string())

        max_err_Sw = df_merged["rel_diff_Sw"].max()
        max_err_dSw = df_merged["rel_diff_dSw_dpc"].max()
        max_err_krw = df_merged["rel_diff_krw"].max()
        max_err_krn = df_merged["rel_diff_krn"].max()

        print(f"\nMax relative differences:")
        print(f"  Sw:      {max_err_Sw:.4e}")
        print(f"  dSw/dpc: {max_err_dSw:.4e}")
        print(f"  krw:     {max_err_krw:.4e}")
        print(f"  krn:     {max_err_krn:.4e} (verifies Bjornara 1/3 exponent)")

        status = "PASS" if (max_err_Sw < 1e-12 and max_err_dSw < 1e-6 and max_err_krw < 5e-3 and max_err_krn < 5e-3) else "FAIL"
        print(f"\nCHECK 4 STATUS: {status}")

        # Generate clean English constitutive comparison plot (no stray '$')
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt

        fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.5, 4.6), dpi=300)

        ax1.semilogx(df_merged["pc_Pa"], df_merged["Sw_analytical"], "k-", lw=2.0, label=r"Analytical $S_w(p_c)$")
        ax1.semilogx(df_merged["pc_Pa"], df_merged["Sw_element"], "ro", ms=6.0, mfc="none", mew=1.8, label="Element Evaluation")
        ax1.set_title(r"(a) van Genuchten Retention Curve $S_w(p_c)$", fontsize=11.5, fontweight="bold")
        ax1.set_xlabel(r"Capillary Pressure $p_c$ [Pa]", fontsize=10.5)
        ax1.set_ylabel(r"Wetting Phase Saturation $S_w$ [-]", fontsize=10.5)
        ax1.grid(True, which="both", linestyle=":", alpha=0.6)
        ax1.legend(loc="lower left", frameon=True, facecolor="white", framealpha=0.95)

        ax2.plot(df_merged["Sw_analytical"], df_merged["krw_analytical"], "b-", lw=2.0, label=r"Analytical $k_{rw}(S_w)$")
        ax2.plot(df_merged["Sw_element"], df_merged["krw_element"], "bs", ms=5.5, mfc="none", mew=1.6, label=r"Element $k_{rw}$")
        ax2.plot(df_merged["Sw_analytical"], df_merged["krn_analytical"], "g-", lw=2.0, label=r"Analytical $k_{rn}(S_w)$ (Bjørnarå $1/3$ exp)")
        ax2.plot(df_merged["Sw_element"], df_merged["krn_element"], "g^", ms=6.0, mfc="none", mew=1.6, label=r"Element $k_{rn}$")
        ax2.set_title(r"(b) Mualem Relative Permeability Curves $k_{rw}, k_{rn}$", fontsize=11.5, fontweight="bold")
        ax2.set_xlabel(r"Wetting Phase Saturation $S_w$ [-]", fontsize=10.5)
        ax2.set_ylabel(r"Relative Permeability $k_{r\pi}$ [-]", fontsize=10.5)
        ax2.grid(True, linestyle=":", alpha=0.6)
        ax2.legend(loc="center left", frameon=True, facecolor="white", framealpha=0.95, fontsize=9)

        plt.tight_layout()
        plot_path = os.path.join(out_dir, "check4_constitutive_plot.png")
        plt.savefig(plot_path, dpi=300)
        plt.close(fig)
        print(f"Saved clean constitutive plot to: {plot_path}")

    finally:
        os.chdir(curr_dir)

if __name__ == '__main__':
    run_check4()
