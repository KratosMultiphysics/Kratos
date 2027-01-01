import os
import sys
import copy
import json
import time
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

import KratosMultiphysics as KM
import KratosMultiphysics.LinearSolversApplication
import KratosMultiphysics.FluidDynamicsApplication
import KratosMultiphysics.StructuralMechanicsApplication
import KratosMultiphysics.PoromechanicsApplication as KP
from KratosMultiphysics.PoromechanicsApplication.poromechanics_analysis import PoromechanicsAnalysis

case_dir = os.path.dirname(os.path.abspath(__file__))
os.chdir(case_dir)
if case_dir not in sys.path:
    sys.path.insert(0, case_dir)

# ==============================================================================
# BUCKLEY-LEVERETT WITH CAPILLARY DIFFUSION (BJORNARA REFERENCE SOLVER)
# ==============================================================================
def solve_bjornara_1d_reference(K, Pb, qw, mu_w=1.0e-3, mu_n=2.0e-2, phi=0.2, m=2.0/3.0, Sw0=0.05, L=200.0, Nx=400, t_final=300.0):
    n = 1.0 / (1.0 - m)
    dx = L / Nx
    x_grid = np.linspace(0.5 * dx, L - 0.5 * dx, Nx)

    def rel_perms(Sw):
        Sw = np.clip(Sw, 1.0e-4, 1.0 - 1.0e-4)
        krw = np.sqrt(Sw) * (1.0 - (1.0 - Sw**(1.0 / m))**m)**2
        krn = (1.0 - Sw)**(1.0 / 3.0) * (1.0 - Sw**(1.0 / m))**(2.0 * m)
        return krw, krn

    def fw(Sw):
        krw, krn = rel_perms(Sw)
        lam_w = krw / mu_w
        lam_n = krn / mu_n
        return lam_w / (lam_w + lam_n)

    def D_cap(Sw):
        Sw = np.clip(Sw, 1.0e-4, 1.0 - 1.0e-4)
        krw, krn = rel_perms(Sw)
        lam_w = krw / mu_w
        lam_n = krn / mu_n
        lam_tot = lam_w + lam_n
        dpc_dSw = Pb / (n * m) * (Sw**(-1.0 / m) - 1.0)**(1.0 / n - 1.0) * Sw**(-1.0 / m - 1.0)
        return K * (lam_w * lam_n / lam_tot) * dpc_dSw

    S = np.full(Nx, Sw0)
    t = 0.0
    dt_cfl = 0.35 * dx / (qw / phi)

    while t < t_final:
        dt = min(dt_cfl, t_final - t)
        F = np.zeros(Nx + 1)
        F[0] = qw / phi

        S_left = S[:-1]
        S_right = S[1:]
        S_face = 0.5 * (S_left + S_right)
        adv = (qw / phi) * fw(S_left)
        D_f = D_cap(S_face) / phi
        diff = D_f * (S_right - S_left) / dx
        F[1:-1] = adv - diff

        F[-1] = (qw / phi) * fw(S[-1]) - (D_cap(S[-1]) / phi) * (Sw0 - S[-1]) / (0.5 * dx)

        S = S - (dt / dx) * (F[1:] - F[:-1])
        S = np.clip(S, Sw0, 1.0)
        t += dt

    return x_grid, S

# ==============================================================================
# KRATOS SIMULATION RUNNER WITH ADAPTIVE TIME STEPPING
# ==============================================================================
class AdaptiveBjornaraAnalysis(PoromechanicsAnalysis):
    def __init__(self, model, parameters, pg0, pl0, q_val):
        super().__init__(model, parameters)
        self.pg0 = pg0
        self.pl0 = pl0
        self.q_val = q_val

    def Initialize(self):
        super().Initialize()
        mp = self._GetSolver().GetComputingModelPart()
        for nd in mp.Nodes:
            nd.SetSolutionStepValue(KP.GAS_PRESSURE, 0, self.pg0)
            nd.SetSolutionStepValue(KP.GAS_PRESSURE, 1, self.pg0)
            nd.SetSolutionStepValue(KP.LIQUID_PRESSURE, 0, self.pl0)
            nd.SetSolutionStepValue(KP.LIQUID_PRESSURE, 1, self.pl0)
            if nd.X > 199.9:
                nd.Fix(KP.GAS_PRESSURE)
                nd.Fix(KP.LIQUID_PRESSURE)

    def _GetDeltaTime(self):
        scale = 0.1 if self.q_val > 0.05 else 1.0
        if self.time < 0.5 * scale:
            return 0.05 * scale
        elif self.time < 5.0 * scale:
            return 0.2 * scale
        elif self.time < 20.0 * scale:
            return 0.5 * scale
        elif self.time < 100.0 * scale:
            return 1.0 * scale
        else:
            return 2.0 * scale

    def _AdvanceTime(self):
        dt = self._GetDeltaTime()
        if self.time + dt > self.end_time:
            dt = self.end_time - self.time
        self._GetSolver().main_model_part.ProcessInfo[KM.DELTA_TIME] = dt
        return super()._AdvanceTime()

def run_kratos_setup(setup_id, K_val, Pb_val, q_val):
    print(f"\n=======================================================")
    print(f"  RUNNING KRATOS FOR BJORNARA SETUP {setup_id}")
    print(f"  K = {K_val:.1e} m2, Pb = {Pb_val:.1e} Pa, q = {q_val:.1e} m/s")
    print(f"=======================================================")

    m = 2.0 / 3.0
    n = 3.0
    Sw0 = 0.05
    pc0 = Pb_val * (Sw0**(-1.0 / m) - 1.0)**(1.0 / n)
    pg0 = 1.0e6
    pl0 = pg0 - pc0

    # Write dynamic PoroMaterials.json
    with open("PoroMaterials.json", "r") as f:
        mat_data = json.load(f)
    var = mat_data["properties"][0]["Material"]["Variables"]
    var["PERMEABILITY_XX"] = K_val
    var["PERMEABILITY_YY"] = K_val
    var["PERMEABILITY_ZZ"] = K_val
    var["GAS_ENTRY_PRESSURE"] = Pb_val
    var["PORE_SIZE_FACTOR"] = 2.0 / 3.0
    var["DYNAMIC_VISCOSITY_GAS"] = 2.0e-2
    var["DYNAMIC_VISCOSITY_LIQUID"] = 1.0e-3
    var["POROSITY"] = 0.2
    var["RESIDUAL_LIQUID_SATURATION"] = 0.0
    var["RESIDUAL_GAS_SATURATION"] = 0.0
    var["MINIMUM_RELATIVE_PERMEABILITY"] = 1.0e-6
    with open("PoroMaterials.json", "w") as f:
        json.dump(mat_data, f, indent=4)

    # Write dynamic ProjectParameters.json
    with open("ProjectParameters.json", "r") as f:
        proj_data = json.load(f)
    for p in proj_data["processes"]["constraints_process_list"]:
        if p["Parameters"]["model_part_name"] == "PorousModelPart.Pl_BC":
            p["Parameters"]["value"] = pl0
        elif p["Parameters"]["model_part_name"] == "PorousModelPart.Pg_BC":
            p["Parameters"]["value"] = pg0
    for p in proj_data["processes"]["loads_process_list"]:
        if p["Parameters"]["model_part_name"] == "PorousModelPart.Normal_Liquid_Flux-auto-1":
            p["Parameters"]["value"] = q_val
    proj_data["solver_settings"]["model_import_settings"]["input_filename"] = "Bjornara"
    proj_data["problem_data"]["echo_level"] = 0
    proj_data["solver_settings"]["echo_level"] = 0
    proj_data["problem_data"]["end_time"] = 300.0
    proj_data["solver_settings"]["max_iteration"] = 40
    proj_data["solver_settings"]["residual_relative_tolerance"] = 1e-4

    with open("ProjectParameters.json", "w") as f:
        json.dump(proj_data, f, indent=4)

    # Run Kratos
    t_start = time.time()
    model = KM.Model()
    with open("ProjectParameters.json", "r") as f:
        params = KM.Parameters(f.read())
    sim = AdaptiveBjornaraAnalysis(model, params, pg0, pl0, q_val)
    sim.Run()
    elapsed = time.time() - t_start

    mp = sim._GetSolver().GetComputingModelPart()
    node_data = []
    for nd in mp.Nodes:
        x = nd.X
        y = nd.Y
        pl = nd.GetSolutionStepValue(KP.LIQUID_PRESSURE)
        pg = nd.GetSolutionStepValue(KP.GAS_PRESSURE)
        pc = max(0.0, pg - pl)
        Se = (1.0 + (pc / Pb_val)**n)**(-m)
        node_data.append({
            "node_id": nd.Id,
            "x": x,
            "y": y,
            "Pl": pl,
            "Pg": pg,
            "Pc": pc,
            "Sw": Se
        })

    df = pd.DataFrame(node_data)
    df_center = df[df["y"] == 0.0].sort_values("x").copy()
    return df, df_center, pc0, elapsed

# ==============================================================================
# MAIN EXECUTION AND BENCHMARK COMPARISON
# ==============================================================================
if __name__ == "__main__":
    import generate_mesh
    generate_mesh.generate_bjornara_mdpa("Bjornara.mdpa", Lx=200.0, Ly=1.0, Nx=400, Ny=1)

    setups = {
        1: {"K": 1.0e-10, "Pb": 1.0e4, "q": 1.0e-2, "name": "Setup 1 (Base Case)"},
        2: {"K": 1.0e-11, "Pb": 1.0e4, "q": 1.0e-2, "name": "Setup 2 (Low Permeability)"},
        3: {"K": 1.0e-10, "Pb": 1.0e3, "q": 1.0e-2, "name": "Setup 3 (Low Entry Pressure)"},
        4: {"K": 1.0e-10, "Pb": 1.0e4, "q": 1.0e-1, "name": "Setup 4 (High Influx Rate)"}
    }

    results = {}
    metrics = []

    for sid, sinfo in setups.items():
        # Kratos simulation
        df_full, df_center, pc0, elapsed = run_kratos_setup(sid, sinfo["K"], sinfo["Pb"], sinfo["q"])
        # Reference Buckley-Leverett capillary solution
        x_ref, S_ref = solve_bjornara_1d_reference(sinfo["K"], sinfo["Pb"], sinfo["q"])

        # Interpolate reference onto Kratos x points
        S_ref_interp = np.interp(df_center["x"].values, x_ref, S_ref)

        # Error metrics
        rmse = np.sqrt(np.mean((df_center["Sw"].values - S_ref_interp)**2))
        l2_rel = np.linalg.norm(df_center["Sw"].values - S_ref_interp) / np.linalg.norm(S_ref_interp)
        max_err = np.max(np.abs(df_center["Sw"].values - S_ref_interp))

        # Mass balance check
        phi = 0.2
        Sw0 = 0.05
        int_val = np.trapezoid(phi * (df_center["Sw"] - Sw0), df_center["x"])
        expected_m = sinfo["q"] * 300.0
        mass_ratio = int_val / expected_m

        metrics.append({
            "Setup": f"Setup {sid}",
            "Description": sinfo["name"],
            "K [m2]": f"{sinfo['K']:.1e}",
            "Pb [Pa]": f"{sinfo['Pb']:.1e}",
            "q [m/s]": f"{sinfo['q']:.1e}",
            "Elapsed [s]": f"{elapsed:.2f}",
            "RMSE": f"{rmse*100:.2f}%",
            "L2_Rel_Error": f"{l2_rel*100:.2f}%",
            "Max_Error": f"{max_err*100:.2f}%",
            "Mass_Ratio": f"{mass_ratio:.4f}"
        })

        results[sid] = {
            "df_full": df_full,
            "df_center": df_center,
            "x_ref": x_ref,
            "S_ref": S_ref,
            "rmse": rmse,
            "l2_rel": l2_rel,
            "mass_ratio": mass_ratio
        }

    # Summary DataFrame
    df_metrics = pd.DataFrame(metrics)
    print("\n=================== ERROR METRICS SUMMARY ===================")
    print(df_metrics.to_string(index=False))

    # Save CSV with all center data
    all_csv_rows = []
    for sid in setups:
        df_c = results[sid]["df_center"].copy()
        df_c["Setup"] = sid
        all_csv_rows.append(df_c)
    df_all_csv = pd.concat(all_csv_rows, ignore_index=True)
    df_all_csv.to_csv("kratos_bjornara_results.csv", index=False)
    print("\nSaved kratos_bjornara_results.csv successfully.")

    # ==============================================================================
    # GENERATE HIGH-QUALITY PUBLICATION FIGURES (300 DPI)
    # ==============================================================================
    plt.rcParams.update({
        'font.size': 11,
        'axes.labelsize': 12,
        'axes.titlesize': 13,
        'xtick.labelsize': 10,
        'ytick.labelsize': 10,
        'legend.fontsize': 10,
        'figure.titlesize': 14
    })

    # FIGURE 1: DOMAIN SCHEMATIC
    fig, ax = plt.subplots(figsize=(10, 3.2), dpi=300)
    ax.fill([0, 200, 200, 0], [0, 0, 10, 10], color='#e8f4f8', edgecolor='#1f77b4', lw=2)
    ax.annotate('', xy=(15, 5), xytext=(-15, 5), arrowprops=dict(arrowstyle="->", color='#d62728', lw=2.5))
    ax.text(-5, 6.2, 'Water Influx qw\n(x = 0, qg = 0)', color='#d62728', ha='right', va='center', fontweight='bold', fontsize=10)
    ax.axvline(200, color='#2ca02c', lw=3.0)
    ax.text(205, 5, 'Dirichlet Outlet\n(Pl = Pl0, Pg = 1 MPa)', color='#2ca02c', ha='left', va='center', fontweight='bold', fontsize=10)
    ax.text(100, 11, 'Impermeable / Symmetry (Top Boundary)', ha='center', va='bottom', fontsize=10, fontstyle='italic')
    ax.text(100, -1.5, 'Impermeable / Symmetry (Bottom Boundary)', ha='center', va='top', fontsize=10, fontstyle='italic')
    ax.text(100, 5, 'Homogeneous Porous Domain\nL = 200 m, phi = 0.20, Sw0 = 0.05, 400 Q4 Elements (dx = 0.5 m)', ha='center', va='center', fontsize=10, fontweight='bold', color='#1f77b4')
    ax.set_xlim(-35, 245)
    ax.set_ylim(-3, 14)
    ax.set_aspect('equal')
    ax.axis('off')
    ax.set_title('Figure 1: 1D Planar Geometry & Boundary Conditions for Bjornara Benchmark', pad=10, fontweight='bold')
    plt.tight_layout()
    fig.savefig('bjornara_domain_schematic.png', dpi=300)
    plt.close(fig)

    # FIGURE 2: SETUPS SATURATION COMPARISON (4 SUBPLOTS)
    fig, axs = plt.subplots(2, 2, figsize=(13, 9), dpi=300)
    axs = axs.flatten()
    colors = ['#1f77b4', '#ff7f0e', '#2ca02c', '#d62728']

    for i, sid in enumerate([1, 2, 3, 4]):
        ax = axs[i]
        res = results[sid]
        df_c = res["df_center"]
        sinfo = setups[sid]

        ax.plot(res["x_ref"], res["S_ref"], 'k-', lw=2.5, label='Bjornara Reference (Buckley-Leverett)')
        ax.plot(df_c["x"], df_c["Sw"], color=colors[i], ls='--', lw=2.2, label=f'Kratos Multiphysics (U-Pl-Pg)')

        ax.set_title(f'({chr(97+i)}) {sinfo["name"]} [t = 300 s]', fontweight='bold', fontsize=11)
        ax.set_xlabel('Offset along x-axis [m]')
        ax.set_ylabel('Effective Water Saturation Sw [-]')
        ax.set_ylim(-0.02, 1.05)
        if sid in [1, 2, 3]:
            ax.set_xlim(0, 35)
        else:
            ax.set_xlim(0, 200)
        ax.grid(True, ls=':', alpha=0.6)
        ax.legend(loc='upper right', framealpha=0.9)

    plt.suptitle('Effective Water Saturation Comparison across Setups 1 to 4 at t = 300 s', fontsize=14, fontweight='bold', y=0.995)
    plt.tight_layout()
    fig.savefig('bjornara_setups_saturation_comparison.png', dpi=300)
    plt.close(fig)

    # FIGURE 3: PRESSURE PROFILES
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13, 5), dpi=300)
    for sid in [1, 2, 3, 4]:
        df_c = results[sid]["df_center"]
        lbl = f"Setup {sid}"
        ax1.plot(df_c["x"], df_c["Pl"] / 1.0e6, lw=2.0, label=f'{lbl} (Liquid)')
        ax2.plot(df_c["x"], df_c["Pg"] / 1.0e6, lw=2.0, label=f'{lbl} (Gas)')

    ax1.set_title('(a) Liquid Pressure Profiles Pl(x)', fontweight='bold')
    ax1.set_xlabel('Offset along x-axis [m]')
    ax1.set_ylabel('Liquid Pressure Pl [MPa]')
    ax1.grid(True, ls=':', alpha=0.6)
    ax1.legend(loc='upper right')

    ax2.set_title('(b) Gas Pressure Profiles Pg(x)', fontweight='bold')
    ax2.set_xlabel('Offset along x-axis [m]')
    ax2.set_ylabel('Gas Pressure Pg [MPa]')
    ax2.grid(True, ls=':', alpha=0.6)
    ax2.legend(loc='upper right')

    plt.suptitle('Figure 3: Liquid and Gas Phase Pressure Profiles along the Reservoir Domain at t = 300 s', fontsize=13, fontweight='bold')
    plt.tight_layout()
    fig.savefig('bjornara_pressures_profile.png', dpi=300)
    plt.close(fig)

    # FIGURE 4: ERROR & CONVERGENCE SUMMARY
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12, 4.8), dpi=300)
    s_names = [f"Setup {sid}" for sid in setups]
    rmse_vals = [results[sid]["rmse"] * 100 for sid in setups]
    l2_vals = [results[sid]["l2_rel"] * 100 for sid in setups]
    mass_ratios = [results[sid]["mass_ratio"] for sid in setups]

    x_idx = np.arange(len(s_names))
    width = 0.35

    ax1.bar(x_idx - width/2, rmse_vals, width, label='RMSE [%]', color='#1f77b4', alpha=0.85)
    ax1.bar(x_idx + width/2, l2_vals, width, label='L2 Relative Error [%]', color='#ff7f0e', alpha=0.85)
    ax1.set_xticks(x_idx)
    ax1.set_xticklabels(s_names, fontweight='bold')
    ax1.set_ylabel('Error [%]')
    ax1.set_title('(a) Saturation Error Metrics vs Reference', fontweight='bold')
    ax1.grid(True, ls=':', alpha=0.6, axis='y')
    ax1.legend()
    for i in range(len(s_names)):
        ax1.text(x_idx[i] - width/2, rmse_vals[i] + 0.3, f"{rmse_vals[i]:.1f}%", ha='center', va='bottom', fontsize=9)
        ax1.text(x_idx[i] + width/2, l2_vals[i] + 0.3, f"{l2_vals[i]:.1f}%", ha='center', va='bottom', fontsize=9)
    ax1.set_ylim(0, max(l2_vals) * 1.25)

    ax2.plot(s_names, mass_ratios, 'ro-', lw=2.2, markersize=8)
    ax2.axhline(1.0, color='k', ls='--', lw=1.5, label='Ideal Conservation (1.000)')
    ax2.set_ylabel('Domain Mass / Injected Mass [-]')
    ax2.set_title('(b) Mass Conservation Verification Ratio', fontweight='bold')
    ax2.grid(True, ls=':', alpha=0.6)
    ax2.set_ylim(0.85, 1.15)
    for i, txt in enumerate(mass_ratios):
        ax2.annotate(f"{txt:.4f}", (s_names[i], mass_ratios[i] + 0.02), ha='center', fontweight='bold', fontsize=10)
    ax2.legend()

    plt.suptitle('Figure 4: Quantitative Accuracy and Global Mass Balance Verification Summary', fontsize=13, fontweight='bold')
    plt.tight_layout()
    fig.savefig('bjornara_error_summary.png', dpi=300)
    plt.close(fig)

    print("\nAll figures generated successfully at 300 DPI.")
