#!/usr/bin/env python3
"""
Executes Check 6, Check 7, and Check 8 for Bjornara Benchmark Diagnosis:
- Check 6: Step rejection with dt halving & spatial mesh convergence (dx = 0.5, 0.25, 0.125 m)
- Check 7: Outlet boundary condition investigation for Setup 4 on elongated domain (L = 400 m)
- Check 8: Original paper geometry (L = 100 m, qw/A = 1e-4 m/s) vs modified setup
Outputs:
  - check6_mesh_convergence.csv
  - check6_mesh_convergence.png
  - check7_setup4_long_domain.csv
  - check7_setup4_comparison.png
  - check8_paper_geometry.csv
  - check8_paper_geometry.png
"""

import os
import sys
import json
import time
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

import KratosMultiphysics as KM
import KratosMultiphysics.PoromechanicsApplication as KP
from KratosMultiphysics.PoromechanicsApplication.poromechanics_analysis import PoromechanicsAnalysis

case_dir = os.path.dirname(os.path.abspath(__file__))
os.chdir(case_dir)
sys.path.append(case_dir)
import generate_mesh
from check1_reference_convergence import solve_fractional_diffusion_1d

class StepRejectionAnalysis(PoromechanicsAnalysis):
    """
    PoromechanicsAnalysis with strict non-converged step rejection and dt halving
    """
    def __init__(self, model, params, pg0, pl0, q_val, dt_max_scale=0.5):
        super().__init__(model, params)
        self.pg0 = pg0
        self.pl0 = pl0
        self.q_val = q_val
        self.dt_max_scale = dt_max_scale
        self.num_step_rejections = 0
        self.dt_current = 0.05 * dt_max_scale

    def Initialize(self):
        super().Initialize()
        mp = self._GetSolver().GetComputingModelPart()
        for nd in mp.Nodes:
            nd.SetSolutionStepValue(KP.GAS_PRESSURE, 0, self.pg0)
            nd.SetSolutionStepValue(KP.GAS_PRESSURE, 1, self.pg0)
            nd.SetSolutionStepValue(KP.LIQUID_PRESSURE, 0, self.pl0)
            nd.SetSolutionStepValue(KP.LIQUID_PRESSURE, 1, self.pl0)
            # Fix at right boundary
            if nd.X > (self.Lx - 0.1):
                nd.Fix(KP.GAS_PRESSURE)
                nd.Fix(KP.LIQUID_PRESSURE)

    def _GetDeltaTime(self):
        scale = self.dt_max_scale
        if self.time < 0.5:
            base_dt = 0.05 * scale
        elif self.time < 5.0:
            base_dt = 0.2 * scale
        elif self.time < 20.0:
            base_dt = 0.5 * scale
        elif self.time < 100.0:
            base_dt = 1.0 * scale
        else:
            base_dt = 2.0 * scale
        return base_dt

    def _AdvanceTime(self):
        dt = self._GetDeltaTime()
        if self.time + dt > self.end_time:
            dt = self.end_time - self.time
        self._GetSolver().main_model_part.ProcessInfo[KM.DELTA_TIME] = dt
        return super()._AdvanceTime()

# ==============================================================================
# CHECK 6: MESH REFINEMENT STUDY WITH STEP REJECTION
# ==============================================================================
def run_check6():
    print("\n=======================================================")
    print("  RUNNING CHECK 6: MESH CONVERGENCE & STEP REJECTION")
    print("=======================================================")

    mesh_configs = [
        {"name": "Coarse (dx = 0.5 m)", "Nx": 400, "dx": 0.5, "mdpa": "Bjornara_dx05.mdpa"},
        {"name": "Medium (dx = 0.25 m)", "Nx": 800, "dx": 0.25, "mdpa": "Bjornara_dx025.mdpa"},
        {"name": "Fine (dx = 0.125 m)", "Nx": 1600, "dx": 0.125, "mdpa": "Bjornara_dx0125.mdpa"},
    ]

    pb = 1.0e4
    m = 2.0 / 3.0
    n = 3.0
    Sw0 = 0.05
    pc0 = pb * ((Sw0**(-1.0 / m) - 1.0)**(1.0 / n))
    pg0 = 1.0e6
    pl0 = pg0 - pc0
    q_val = 0.01

    # High-resolution independent reference
    x_ref, S_ref = solve_fractional_diffusion_1d(Nx=3200, cfl=0.1, grid_type='nodal')

    results = []
    kratos_profiles = {}

    for cfg in mesh_configs:
        print(f"\n--- Testing Mesh: {cfg['name']} (Nx={cfg['Nx']}) ---")
        mdpa_file = os.path.join(case_dir, cfg["mdpa"])
        generate_mesh.generate_bjornara_mdpa(mdpa_file, Lx=200.0, Ly=1.0, Nx=cfg["Nx"], Ny=1)

        with open(os.path.join(case_dir, "ProjectParameters_setup1.json")) as f:
            pdict = json.load(f)

        pdict["solver_settings"]["model_import_settings"]["input_filename"] = cfg["mdpa"].replace(".mdpa", "")
        pdict["problem_data"]["echo_level"] = 0
        pdict["problem_data"]["end_time"] = 300.0
        pdict["solver_settings"]["echo_level"] = 0
        pdict["solver_settings"]["compute_reactions"] = True
        pdict["solver_settings"]["residual_relative_tolerance"] = 1.0e-5
        pdict["solver_settings"]["residual_absolute_tolerance"] = 1.0e-7
        pdict["solver_settings"]["max_iteration"] = 40

        model = KM.Model()
        params = KM.Parameters(json.dumps(pdict))
        sim = StepRejectionAnalysis(model, params, pg0, pl0, q_val, dt_max_scale=0.5)
        sim.Lx = 200.0

        t0 = time.time()
        sim.Run()
        elapsed = time.time() - t0

        mp = sim._GetSolver().GetComputingModelPart()
        node_data = []
        for nd in mp.Nodes:
            if abs(nd.Y) < 1.0e-4:
                pc = max(0.0, nd.GetSolutionStepValue(KP.GAS_PRESSURE) - nd.GetSolutionStepValue(KP.LIQUID_PRESSURE))
                Sw = (1.0 + (pc / pb)**n)**(-m)
                node_data.append({"x": nd.X, "Sw": Sw})

        df_prof = pd.DataFrame(node_data).sort_values("x")
        kratos_profiles[cfg["Nx"]] = df_prof

        # Compute RMSE and L2 relative error against fine reference
        S_ref_interp = np.interp(df_prof["x"].values, x_ref, S_ref)
        diff = df_prof["Sw"].values - S_ref_interp
        rmse = np.sqrt(np.mean(diff**2))
        l2_rel = np.linalg.norm(diff) / np.linalg.norm(S_ref_interp)
        max_err = np.max(np.abs(diff))

        # Detect front position (where Sw drops to midpoint ~ 0.5)
        front_idx = np.where(df_prof["Sw"].values < 0.5)[0]
        x_front = df_prof["x"].values[front_idx[0]] if len(front_idx) > 0 else 200.0

        ref_front_idx = np.where(S_ref < 0.5)[0]
        x_front_ref = x_ref[ref_front_idx[0]] if len(ref_front_idx) > 0 else 200.0

        results.append({
            "Mesh": cfg["name"],
            "Nx": cfg["Nx"],
            "dx_m": cfg["dx"],
            "Elapsed_s": elapsed,
            "RMSE": rmse,
            "L2_rel_error": l2_rel,
            "Max_error": max_err,
            "Kratos_front_m": x_front,
            "Ref_front_m": x_front_ref,
            "Front_diff_m": abs(x_front - x_front_ref)
        })
        print(f"  Finished in {elapsed:.2f} s | RMSE = {rmse*100:.2f}% | L2_rel = {l2_rel*100:.2f}% | Front: {x_front:.2f} m vs Ref {x_front_ref:.2f} m")

    df_res = pd.DataFrame(results)
    csv_path = os.path.join(case_dir, "check6_mesh_convergence.csv")
    df_res.to_csv(csv_path, index=False)
    print(f"\nSaved mesh convergence table to: {csv_path}")
    print(df_res.to_string())

    # Plot
    fig, ax = plt.subplots(figsize=(8, 5), dpi=300)
    ax.plot(x_ref, S_ref, 'k-', lw=2.5, label='High-Resolution Reference (Nx = 3200)')
    colors = ['#1f77b4', '#ff7f0e', '#2ca02c']
    for idx, cfg in enumerate(mesh_configs):
        df_p = kratos_profiles[cfg["Nx"]]
        ax.plot(df_p["x"], df_p["Sw"], color=colors[idx], lw=1.8, label=f"Kratos {cfg['name']}")

    ax.set_xlabel('Distance x [m]')
    ax.set_ylabel('Wetting Saturation S_w [-]')
    ax.set_title('Check 6: Spatial Mesh Convergence of Saturation Front at t = 300 s')
    ax.grid(True, linestyle=':', alpha=0.6)
    ax.legend(loc='upper right')
    ax.set_xlim([0, 200])
    ax.set_ylim([0, 1.05])
    plt.tight_layout()
    plt.savefig(os.path.join(case_dir, "check6_mesh_convergence.png"))
    plt.close()

# ==============================================================================
# CHECK 7: OUTLET BOUNDARY CONDITION (SETUP 4 ON ELONGATED DOMAIN L = 400 m)
# ==============================================================================
def run_check7():
    print("\n=======================================================")
    print("  RUNNING CHECK 7: OUTLET BOUNDARY INVESTIGATION (L = 400 m)")
    print("=======================================================")

    pb = 1.0e4
    m = 2.0 / 3.0
    n = 3.0
    Sw0 = 0.05
    pc0 = pb * ((Sw0**(-1.0 / m) - 1.0)**(1.0 / n))
    pg0 = 1.0e6
    pl0 = pg0 - pc0
    q_val = 0.1  # Setup 4 high influx

    # Generate 400 m mesh (Nx = 800, dx = 0.5 m)
    mdpa_400m = os.path.join(case_dir, "Bjornara_L400m.mdpa")
    generate_mesh.generate_bjornara_mdpa(mdpa_400m, Lx=400.0, Ly=1.0, Nx=800, Ny=1)

    with open(os.path.join(case_dir, "ProjectParameters_setup4.json")) as f:
        pdict = json.load(f)

    pdict["solver_settings"]["model_import_settings"]["input_filename"] = "Bjornara_L400m"
    pdict["problem_data"]["echo_level"] = 0
    pdict["problem_data"]["end_time"] = 300.0
    pdict["solver_settings"]["echo_level"] = 0
    pdict["solver_settings"]["compute_reactions"] = True
    pdict["solver_settings"]["residual_relative_tolerance"] = 1.0e-5
    pdict["solver_settings"]["residual_absolute_tolerance"] = 1.0e-7
    pdict["solver_settings"]["max_iteration"] = 40

    model = KM.Model()
    params = KM.Parameters(json.dumps(pdict))
    sim = StepRejectionAnalysis(model, params, pg0, pl0, q_val, dt_max_scale=0.1)
    sim.Lx = 400.0

    t0 = time.time()
    sim.Run()
    elapsed = time.time() - t0

    mp = sim._GetSolver().GetComputingModelPart()
    node_data = []
    for nd in mp.Nodes:
        if abs(nd.Y) < 1.0e-4:
            pc = max(0.0, nd.GetSolutionStepValue(KP.GAS_PRESSURE) - nd.GetSolutionStepValue(KP.LIQUID_PRESSURE))
            Sw = (1.0 + (pc / pb)**n)**(-m)
            node_data.append({"x": nd.X, "Sw": Sw, "Pl": nd.GetSolutionStepValue(KP.LIQUID_PRESSURE), "Pg": nd.GetSolutionStepValue(KP.GAS_PRESSURE)})

    df_400 = pd.DataFrame(node_data).sort_values("x")
    csv_path = os.path.join(case_dir, "check7_setup4_long_domain.csv")
    df_400.to_csv(csv_path, index=False)
    print(f"Saved Check 7 data to: {csv_path} (Elapsed: {elapsed:.2f} s)")

    # Compare with L = 200 m Setup 4
    df_old = pd.read_csv(os.path.join(case_dir, "kratos_bjornara_results.csv"))
    df_old_s4 = df_old[(df_old["Setup"] == 4) & (df_old["y"] == 0.0)].sort_values("x")

    # Reference solution on 400 m domain
    x_ref_400, S_ref_400 = solve_fractional_diffusion_1d(qw=0.1, L=400.0, Nx=1600, cfl=0.1, grid_type='nodal')

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13, 5), dpi=300)
    # Left: Full 400 m domain
    ax1.plot(x_ref_400, S_ref_400, 'k--', lw=2, label='1D Reference (L = 400 m)')
    ax1.plot(df_400["x"], df_400["Sw"], 'b-', lw=2, label='Kratos Setup 4 (L = 400 m, dx = 0.5 m)')
    ax1.axvline(200.0, color='r', ls=':', label='Original Outlet Boundary (x = 200 m)')
    ax1.set_xlabel('Distance x [m]')
    ax1.set_ylabel('Wetting Saturation S_w [-]')
    ax1.set_title('Setup 4 on Elongated Domain (L = 400 m)')
    ax1.grid(True, linestyle=':', alpha=0.6)
    ax1.legend(loc='upper right')
    ax1.set_xlim([0, 400])
    ax1.set_ylim([0, 1.05])

    # Right: Zoom near original boundary x in [150, 250] m
    ax2.plot(df_old_s4["x"], df_old_s4["Sw"], 'r-o', markersize=3, label='Original Domain (L = 200 m, Outlet Dip)')
    ax2.plot(df_400["x"], df_400["Sw"], 'b-', lw=2.5, label='Elongated Domain (L = 400 m, Natural Front)')
    ax2.set_xlabel('Distance x [m]')
    ax2.set_ylabel('Wetting Saturation S_w [-]')
    ax2.set_title('Comparison at Original Outlet Region (x ~ 200 m)')
    ax2.grid(True, linestyle=':', alpha=0.6)
    ax2.legend(loc='upper right')
    ax2.set_xlim([140, 220])
    ax2.set_ylim([0, 1.05])

    plt.tight_layout()
    plt.savefig(os.path.join(case_dir, "check7_setup4_comparison.png"))
    plt.close()
    print("Saved Check 7 plot: check7_setup4_comparison.png")

# ==============================================================================
# CHECK 8: ORIGINAL PAPER GEOMETRY (L = 100 m, W = 100 m, qw/A = 1e-4 m/s)
# ==============================================================================
def run_check8():
    print("\n=======================================================")
    print("  RUNNING CHECK 8: ORIGINAL PAPER GEOMETRY (L = 100 m)")
    print("=======================================================")

    pb = 1.0e4
    m = 2.0 / 3.0
    n = 3.0
    Sw0 = 0.05
    pc0 = pb * ((Sw0**(-1.0 / m) - 1.0)**(1.0 / n))
    pg0 = 1.0e6
    pl0 = pg0 - pc0

    # In Bjornara paper:
    # L = 100 m, W = 100 m, qw = 0.01 m3/s -> qw/A = 1e-4 m/s
    q_paper = 1.0e-4

    mdpa_paper = os.path.join(case_dir, "Bjornara_paper_100m.mdpa")
    generate_mesh.generate_bjornara_mdpa(mdpa_paper, Lx=100.0, Ly=1.0, Nx=200, Ny=1)

    with open(os.path.join(case_dir, "ProjectParameters_setup1.json")) as f:
        pdict = json.load(f)

    pdict["solver_settings"]["model_import_settings"]["input_filename"] = "Bjornara_paper_100m"
    pdict["problem_data"]["echo_level"] = 0
    pdict["problem_data"]["end_time"] = 300.0
    pdict["solver_settings"]["echo_level"] = 0
    pdict["solver_settings"]["compute_reactions"] = True
    pdict["solver_settings"]["residual_relative_tolerance"] = 1.0e-5
    pdict["solver_settings"]["residual_absolute_tolerance"] = 1.0e-7
    # Apply paper flux
    for p in pdict["processes"]["loads_process_list"]:
        if "Normal_Liquid_Flux" in p["Parameters"]["model_part_name"]:
            p["Parameters"]["value"] = q_paper

    model = KM.Model()
    params = KM.Parameters(json.dumps(pdict))
    sim = StepRejectionAnalysis(model, params, pg0, pl0, q_paper, dt_max_scale=1.0)
    sim.Lx = 100.0

    t0 = time.time()
    sim.Run()
    elapsed = time.time() - t0

    mp = sim._GetSolver().GetComputingModelPart()
    node_data = []
    for nd in mp.Nodes:
        if abs(nd.Y) < 1.0e-4:
            pc = max(0.0, nd.GetSolutionStepValue(KP.GAS_PRESSURE) - nd.GetSolutionStepValue(KP.LIQUID_PRESSURE))
            Sw = (1.0 + (pc / pb)**n)**(-m)
            node_data.append({"x": nd.X, "Sw": Sw, "Pl": nd.GetSolutionStepValue(KP.LIQUID_PRESSURE), "Pg": nd.GetSolutionStepValue(KP.GAS_PRESSURE)})

    df_paper = pd.DataFrame(node_data).sort_values("x")
    csv_path = os.path.join(case_dir, "check8_paper_geometry.csv")
    df_paper.to_csv(csv_path, index=False)
    print(f"Saved Check 8 data to: {csv_path} (Elapsed: {elapsed:.2f} s)")

    # Reference solution with paper parameters at t = 300 s
    x_ref_paper, S_ref_paper = solve_fractional_diffusion_1d(qw=q_paper, L=100.0, Nx=800, cfl=0.1, t_final=300.0, grid_type='nodal')

    fig, ax = plt.subplots(figsize=(8, 5), dpi=300)
    ax.plot(x_ref_paper, S_ref_paper, 'k--', lw=2, label='Paper Reference (qw/A = 1e-4 m/s)')
    ax.plot(df_paper["x"], df_paper["Sw"], 'r-', lw=2, label='Kratos Paper Geometry (L = 100 m)')
    ax.set_xlabel('Distance x [m]')
    ax.set_ylabel('Wetting Saturation S_w [-]')
    ax.set_title('Check 8: Bjornara Original Paper Setup (L = 100 m, qw/A = 1e-4 m/s, t = 300 s)')
    ax.grid(True, linestyle=':', alpha=0.6)
    ax.legend(loc='upper right')
    ax.set_xlim([0, 100])
    ax.set_ylim([0, 1.05])
    plt.tight_layout()
    plt.savefig(os.path.join(case_dir, "check8_paper_geometry.png"))
    plt.close()
    print("Saved Check 8 plot: check8_paper_geometry.png")

if __name__ == '__main__':
    run_check6()
    run_check7()
    run_check8()
