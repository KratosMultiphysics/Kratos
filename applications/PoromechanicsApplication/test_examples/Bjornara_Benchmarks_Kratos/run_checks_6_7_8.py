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
    PoromechanicsAnalysis with genuine non-converged step rejection (dt halving),
    configurable dt_max cap, and exact discrete nodal mass balance tracking.
    """
    def __init__(self, model, params, pg0, pl0, q_val, dt_max_scale=0.5, dt_max_cap=None, dt_min=1.0e-5):
        super().__init__(model, params)
        self.pg0 = pg0
        self.pl0 = pl0
        self.q_val = q_val
        self.dt_max_scale = dt_max_scale
        self.dt_max_cap = dt_max_cap
        self.dt_min = dt_min
        self.num_steps_accepted = 0
        self.num_step_rejections = 0
        self.failed = False
        self.fail_reason = ""
        self.cum_inflow = 0.0
        self.cum_outflow = 0.0
        self.cum_storage_discrete = 0.0
        self.phi = 0.2
        self.pb = 1.0e4
        self.m = 2.0 / 3.0
        self.n = 3.0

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

        # Exact elemental nodal tributary volumes: V_i = sum_{e in elems(i)} V_e / n_en
        self.nodal_trib_vol = {nd.Id: 0.0 for nd in mp.Nodes}
        for elem in mp.Elements:
            geom = elem.GetGeometry()
            ve_node = geom.Area() / len(geom)
            for nd in geom:
                self.nodal_trib_vol[nd.Id] += ve_node

    def _GetTargetDeltaTime(self, current_time):
        scale = self.dt_max_scale
        if current_time < 0.5:
            base_dt = 0.05 * scale
        elif current_time < 5.0:
            base_dt = 0.2 * scale
        elif current_time < 20.0:
            base_dt = 0.5 * scale
        elif current_time < 100.0:
            base_dt = 1.0 * scale
        else:
            base_dt = 2.0 * scale
        if self.dt_max_cap is not None:
            base_dt = min(base_dt, self.dt_max_cap)
        return base_dt

    def RunSolutionLoop(self):
        """Run time loop rejecting non-converged steps and retrying with dt/2."""
        solver = self._GetSolver()
        mp = solver.GetComputingModelPart()
        dt_active = self._GetTargetDeltaTime(self.time)

        while self.time < self.end_time - 1.0e-9:
            target_dt = self._GetTargetDeltaTime(self.time)
            # Gradually recover dt_active toward target_dt after any rejection
            dt_active = min(target_dt, dt_active * 1.25)
            dt_try = min(dt_active, self.end_time - self.time)

            # Save step-0 and step-1 nodal pressures before attempting step
            saved_state = {}
            for nd in mp.Nodes:
                saved_state[nd.Id] = (
                    nd.GetSolutionStepValue(KP.LIQUID_PRESSURE, 0),
                    nd.GetSolutionStepValue(KP.GAS_PRESSURE, 0),
                    nd.GetSolutionStepValue(KP.LIQUID_PRESSURE, 1),
                    nd.GetSolutionStepValue(KP.GAS_PRESSURE, 1),
                )
            prev_time = self.time
            prev_step = mp.ProcessInfo[KM.STEP]

            accepted = False
            while not accepted:
                mp.ProcessInfo[KM.DELTA_TIME] = dt_try
                self.time = solver.AdvanceInTime(prev_time)
                self.InitializeSolutionStep()
                solver.Predict()
                is_converged = solver.SolveSolutionStep()

                # Check convergence and finite pressures
                finite_ok = True
                if is_converged:
                    for nd in mp.Nodes:
                        pl_v = nd.GetSolutionStepValue(KP.LIQUID_PRESSURE, 0)
                        pg_v = nd.GetSolutionStepValue(KP.GAS_PRESSURE, 0)
                        if not (np.isfinite(pl_v) and np.isfinite(pg_v)):
                            finite_ok = False
                            break

                if is_converged and finite_ok:
                    self.FinalizeSolutionStep()
                    accepted = True
                    self.num_steps_accepted += 1
                    dt_active = dt_try

                    # Exact discrete nodal mass balance update
                    inflow_step = self.q_val * 1.0 * dt_try
                    self.cum_inflow += inflow_step

                    outflow_rate = 0.0
                    for nd in mp.Nodes:
                        if nd.IsFixed(KP.LIQUID_PRESSURE):
                            outflow_rate += nd.GetSolutionStepValue(KP.REACTION_LIQUID_PRESSURE)
                    self.cum_outflow += outflow_rate * dt_try

                    delta_storage = 0.0
                    for nd in mp.Nodes:
                        pl_new = nd.GetSolutionStepValue(KP.LIQUID_PRESSURE, 0)
                        pg_new = nd.GetSolutionStepValue(KP.GAS_PRESSURE, 0)
                        pl_old = nd.GetSolutionStepValue(KP.LIQUID_PRESSURE, 1)
                        pg_old = nd.GetSolutionStepValue(KP.GAS_PRESSURE, 1)
                        pc_new = max(0.0, pg_new - pl_new)
                        pc_old = max(0.0, pg_old - pl_old)
                        Sw_new = (1.0 + (pc_new / self.pb)**self.n)**(-self.m)
                        Sw_old = (1.0 + (pc_old / self.pb)**self.n)**(-self.m)
                        delta_storage += self.phi * self.nodal_trib_vol[nd.Id] * (Sw_new - Sw_old)
                    self.cum_storage_discrete += delta_storage
                else:
                    # Reject step: roll back state and halve dt
                    self.num_step_rejections += 1
                    self.time = prev_time
                    mp.ProcessInfo[KM.TIME] = prev_time
                    mp.ProcessInfo[KM.STEP] = prev_step
                    for nd in mp.Nodes:
                        pl0_s, pg0_s, pl1_s, pg1_s = saved_state[nd.Id]
                        nd.SetSolutionStepValue(KP.LIQUID_PRESSURE, 0, pl0_s)
                        nd.SetSolutionStepValue(KP.GAS_PRESSURE, 0, pg0_s)
                        nd.SetSolutionStepValue(KP.LIQUID_PRESSURE, 1, pl1_s)
                        nd.SetSolutionStepValue(KP.GAS_PRESSURE, 1, pg1_s)

                    dt_try *= 0.5
                    if dt_try < self.dt_min:
                        self.failed = True
                        self.fail_reason = f"dt dropped below dt_min={self.dt_min} at t={prev_time:.4f} s"
                        print(f"  [FAIL] {self.fail_reason}")
                        return

# ==============================================================================
# CHECK 6: MESH REFINEMENT STUDY WITH STEP REJECTION
# ==============================================================================
def run_check6():
    print("\n=======================================================")
    print("  RUNNING CHECK 6: MESH CONVERGENCE & STEP REJECTION")
    print("=======================================================")

    mesh_configs = [
        {"name": "Coarse (dx = 0.5 m)", "tag": "dx05", "Nx": 400, "dx": 0.5, "mdpa": "Bjornara_dx05.mdpa", "dt_max_scale": 0.5, "dt_max_cap": 1.0},
        {"name": "Medium (dx = 0.25 m)", "tag": "dx025", "Nx": 800, "dx": 0.25, "mdpa": "Bjornara_dx025.mdpa", "dt_max_scale": 0.5, "dt_max_cap": 1.0},
        {"name": "Fine (dx = 0.125 m, dt_max = 0.1 s)", "tag": "dx0125_dt01", "Nx": 1600, "dx": 0.125, "mdpa": "Bjornara_dx0125.mdpa", "dt_max_scale": 0.5, "dt_max_cap": 0.1},
    ]

    pb = 1.0e4
    m = 2.0 / 3.0
    n = 3.0
    Sw0 = 0.05
    pc0 = pb * ((Sw0**(-1.0 / m) - 1.0)**(1.0 / n))
    pg0 = 1.0e6
    pl0 = pg0 - pc0
    q_val = 0.01

    # High-resolution independent 1D Python reference
    x_ref, S_ref = solve_fractional_diffusion_1d(Nx=3200, cfl=0.1, grid_type='nodal')
    pd.DataFrame({"x": x_ref, "Sw": S_ref}).to_csv(os.path.join(case_dir, "check6_reference_1d_Nx3200.csv"), index=False)

    results = []
    kratos_profiles = {}
    all_profiles_rows = []

    for cfg in mesh_configs:
        print(f"\n--- Testing Mesh: {cfg['name']} (Nx={cfg['Nx']}, dt_max={cfg['dt_max_cap']} s) ---")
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
        sim = StepRejectionAnalysis(
            model, params, pg0, pl0, q_val,
            dt_max_scale=cfg["dt_max_scale"],
            dt_max_cap=cfg["dt_max_cap"]
        )
        sim.Lx = 200.0

        t0 = time.time()
        sim.Run()
        elapsed = time.time() - t0

        mp = sim._GetSolver().GetComputingModelPart()
        node_data = []
        for nd in mp.Nodes:
            if abs(nd.Y) < 1.0e-4:
                pl_v = nd.GetSolutionStepValue(KP.LIQUID_PRESSURE)
                pg_v = nd.GetSolutionStepValue(KP.GAS_PRESSURE)
                pc = max(0.0, pg_v - pl_v)
                Sw = (1.0 + (pc / pb)**n)**(-m)
                node_data.append({"x": nd.X, "Sw": Sw, "Pl": pl_v, "Pg": pg_v})

        df_prof = pd.DataFrame(node_data).sort_values("x").reset_index(drop=True)
        prof_csv = os.path.join(case_dir, f"check6_profile_{cfg['tag']}.csv")
        df_prof.to_csv(prof_csv, index=False)
        if cfg["Nx"] == 1600:
            df_prof.to_csv(os.path.join(case_dir, "check6_fine_profile.csv"), index=False)

        df_prof_tagged = df_prof.copy()
        df_prof_tagged.insert(0, "Mesh", cfg["name"])
        df_prof_tagged.insert(1, "Nx", cfg["Nx"])
        df_prof_tagged.insert(2, "dx_m", cfg["dx"])
        df_prof_tagged.insert(3, "dt_max_s", cfg["dt_max_cap"])
        all_profiles_rows.append(df_prof_tagged)

        # Compute RMSE and L2 relative error against fine reference
        S_ref_interp = np.interp(df_prof["x"].values, x_ref, S_ref)
        diff = df_prof["Sw"].values - S_ref_interp
        rmse = float(np.sqrt(np.mean(diff**2)))
        l2_rel = float(np.linalg.norm(diff) / np.linalg.norm(S_ref_interp))
        max_err = float(np.max(np.abs(diff)))

        # Detect front position (where Sw drops below 0.5)
        front_idx = np.where(df_prof["Sw"].values < 0.5)[0]
        x_front = float(df_prof["x"].values[front_idx[0]]) if len(front_idx) > 0 else 200.0

        ref_front_idx = np.where(S_ref < 0.5)[0]
        x_front_ref = float(x_ref[ref_front_idx[0]]) if len(ref_front_idx) > 0 else 200.0

        # Discrete mass balance
        mass_ratio_discrete = (sim.cum_storage_discrete + sim.cum_outflow) / sim.cum_inflow if sim.cum_inflow > 0 else np.nan
        mass_ratio_storage_only = sim.cum_storage_discrete / sim.cum_inflow if sim.cum_inflow > 0 else np.nan

        # Stability criterion: reached end_time without failure, finite bounded pressures, physically consistent saturation front
        max_p = float(max(df_prof["Pl"].abs().max(), df_prof["Pg"].abs().max()))
        is_stable = (
            (not sim.failed)
            and (sim.time >= 300.0 - 1.0e-6)
            and np.isfinite(max_p)
            and (max_p < 1.0e11)
            and (df_prof["Sw"].iloc[0] > 0.5)
            and (x_front > 1.0)
            and (abs(mass_ratio_discrete - 1.0) < 0.05)
        )

        kratos_profiles[cfg["tag"]] = {"df": df_prof, "stable": is_stable, "cfg": cfg}

        results.append({
            "Mesh": cfg["name"],
            "Nx": cfg["Nx"],
            "dx_m": cfg["dx"],
            "dt_max_s": cfg["dt_max_cap"],
            "Final_time_s": sim.time,
            "Steps_accepted": sim.num_steps_accepted,
            "Steps_rejected": sim.num_step_rejections,
            "Stable": is_stable,
            "Elapsed_s": elapsed,
            "RMSE": rmse,
            "L2_rel_error": l2_rel,
            "Max_error": max_err,
            "Kratos_front_m": x_front,
            "Ref_front_m": x_front_ref,
            "Front_diff_m": abs(x_front - x_front_ref),
            "Cum_inflow_m3": sim.cum_inflow,
            "Cum_outflow_m3": sim.cum_outflow,
            "Cum_storage_m3": sim.cum_storage_discrete,
            "Mass_ratio_discrete": mass_ratio_discrete,
            "Mass_ratio_storage_only": mass_ratio_storage_only,
            "Max_abs_pressure_Pa": max_p,
        })
        print(
            f"  Finished in {elapsed:.2f} s | t={sim.time:.2f} s | Stable={is_stable} | "
            f"Steps={sim.num_steps_accepted} (rej={sim.num_step_rejections}) | "
            f"RMSE={rmse*100:.2f}% | L2_rel={l2_rel*100:.2f}% | Front={x_front:.3f} m vs Ref {x_front_ref:.4f} m | "
            f"MassRatio={(mass_ratio_discrete):.6f}"
        )

    df_res = pd.DataFrame(results)
    csv_path = os.path.join(case_dir, "check6_mesh_convergence.csv")
    df_res.to_csv(csv_path, index=False)
    pd.concat(all_profiles_rows, ignore_index=True).to_csv(os.path.join(case_dir, "check6_all_mesh_profiles.csv"), index=False)
    print(f"\nSaved mesh convergence table to: {csv_path}")
    print(df_res.to_string())

    # Plot ONLY stable curves (never include any unstable 0.125 m curve)
    fig, ax = plt.subplots(figsize=(8.5, 5.2), dpi=300)
    ax.plot(x_ref, S_ref, 'k-', lw=2.3, label=r'1D Python Reference ($N_x = 3200$)')
    colors = {'dx05': '#1f77b4', 'dx025': '#ff7f0e', 'dx0125_dt01': '#2ca02c'}
    labels = {
        'dx05': r'Kratos Coarse ($\Delta x = 0.5\ \mathrm{m},\ \Delta t_{\max} = 1.0\ \mathrm{s}$)',
        'dx025': r'Kratos Medium ($\Delta x = 0.25\ \mathrm{m},\ \Delta t_{\max} = 1.0\ \mathrm{s}$)',
        'dx0125_dt01': r'Kratos Fine ($\Delta x = 0.125\ \mathrm{m},\ \Delta t_{\max} = 0.1\ \mathrm{s}$)',
    }
    for cfg in mesh_configs:
        entry = kratos_profiles[cfg["tag"]]
        if entry["stable"]:
            df_p = entry["df"]
            ax.plot(df_p["x"], df_p["Sw"], color=colors[cfg["tag"]], lw=1.8, label=labels[cfg["tag"]])

    ax.set_xlabel(r'Distance $x$ [m]')
    ax.set_ylabel(r'Wetting Saturation $S_w$ [-]')
    ax.set_title(r'Check 6: Spatial Mesh Convergence of Saturation Front at $t = 300\ \mathrm{s}$')
    ax.grid(True, linestyle=':', alpha=0.6)
    ax.legend(loc='upper right', frameon=True, facecolor='white', framealpha=0.95)
    ax.set_xlim([0, 60])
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
