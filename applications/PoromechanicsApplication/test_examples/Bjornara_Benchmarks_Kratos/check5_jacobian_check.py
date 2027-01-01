#!/usr/bin/env python3
"""
Check 5: Jacobian Consistency Check via Numerical Finite Differences (Rigorous)
- Compares analytical element LHS against numerical finite-difference Jacobian of RHS
- Evaluates at 3 physical states:
    1. Near front (Sw ~ 0.5)
    2. Saturated (Sw ~ 1.0)
    3. Near residual (Sw ~ 0.05)
- Computes relative errors for each 2x2 block: (ll, lg, gl, gg)
- Outputs check5_jacobian_relative_errors.csv
"""

import os
import sys
import json
import numpy as np
import pandas as pd

import KratosMultiphysics as KM
import KratosMultiphysics.PoromechanicsApplication as KP
from KratosMultiphysics.PoromechanicsApplication.poromechanics_analysis import PoromechanicsAnalysis

def evaluate_jacobian_at_state(elem, pinfo, state_name, pc_target, epsilon=1.0e-3):
    geom = elem.GetGeometry()
    nodes = [geom[i] for i in range(len(geom))]

    pb = 1.0e4
    m = 2.0 / 3.0
    n = 3.0

    # Base state: pressure distribution across the quad
    pg_base = [1.0e6, 1.0e6 + 50.0, 1.0e6 + 80.0, 1.0e6 + 30.0]
    pl_base = [pg_base[i] - pc_target for i in range(4)]

    # Set historical old step (step 1) fixed at base
    for i, nd in enumerate(nodes):
        nd.SetSolutionStepValue(KP.GAS_PRESSURE, 1, pg_base[i])
        nd.SetSolutionStepValue(KP.LIQUID_PRESSURE, 1, pl_base[i])

    # Helper to set current step (step 0)
    def set_p0(pl, pg):
        for i, nd in enumerate(nodes):
            nd.SetSolutionStepValue(KP.GAS_PRESSURE, 0, pg[i])
            nd.SetSolutionStepValue(KP.LIQUID_PRESSURE, 0, pl[i])

    # 1. Compute Analytical LHS at base state
    set_p0(pl_base, pg_base)
    lhs_ana = KM.Matrix()
    rhs_base = KM.Vector()
    elem.CalculateLocalSystem(lhs_ana, rhs_base, pinfo)

    # In 2D quad with 4 DOFs/node:
    # 4*i + 0 -> u_x
    # 4*i + 1 -> u_y
    # 4*i + 2 -> pl
    # 4*i + 3 -> pg
    pl_indices = [4*i + 2 for i in range(4)]
    pg_indices = [4*i + 3 for i in range(4)]

    # 2. Compute Numerical Jacobian by Central Finite Differences of RHS
    # Note: K * delta_U = RHS => K = - d(RHS)/d(U)
    lhs_num = np.zeros((16, 16))

    # Perturb pl DOFs at step 0
    for idx_i, dof_idx in enumerate(pl_indices):
        pl_plus = list(pl_base)
        pl_minus = list(pl_base)
        pl_plus[idx_i] += epsilon
        pl_minus[idx_i] -= epsilon

        set_p0(pl_plus, pg_base)
        rhs_plus = KM.Vector()
        elem.CalculateRightHandSide(rhs_plus, pinfo)

        set_p0(pl_minus, pg_base)
        rhs_minus = KM.Vector()
        elem.CalculateRightHandSide(rhs_minus, pinfo)

        for row in range(16):
            lhs_num[row, dof_idx] = - (rhs_plus[row] - rhs_minus[row]) / (2.0 * epsilon)

    # Perturb pg DOFs at step 0
    for idx_i, dof_idx in enumerate(pg_indices):
        pg_plus = list(pg_base)
        pg_minus = list(pg_base)
        pg_plus[idx_i] += epsilon
        pg_minus[idx_i] -= epsilon

        set_p0(pl_base, pg_plus)
        rhs_plus = KM.Vector()
        elem.CalculateRightHandSide(rhs_plus, pinfo)

        set_p0(pl_base, pg_minus)
        rhs_minus = KM.Vector()
        elem.CalculateRightHandSide(rhs_minus, pinfo)

        for row in range(16):
            lhs_num[row, dof_idx] = - (rhs_plus[row] - rhs_minus[row]) / (2.0 * epsilon)

    # Reset base pressures
    set_p0(pl_base, pg_base)

    # Extract 4x4 block submatrices
    def extract_block(M, row_indices, col_indices):
        B = np.zeros((4, 4))
        for r_i, r in enumerate(row_indices):
            for c_i, c in enumerate(col_indices):
                B[r_i, c_i] = M[r, c]
        return B

    K_ana_ll = extract_block(lhs_ana, pl_indices, pl_indices)
    K_ana_lg = extract_block(lhs_ana, pl_indices, pg_indices)
    K_ana_gl = extract_block(lhs_ana, pg_indices, pl_indices)
    K_ana_gg = extract_block(lhs_ana, pg_indices, pg_indices)

    K_num_ll = extract_block(lhs_num, pl_indices, pl_indices)
    K_num_lg = extract_block(lhs_num, pl_indices, pg_indices)
    K_num_gl = extract_block(lhs_num, pg_indices, pl_indices)
    K_num_gg = extract_block(lhs_num, pg_indices, pg_indices)

    def rel_error(A, B):
        norm_diff = np.linalg.norm(A - B)
        norm_ref = np.linalg.norm(B)
        if norm_ref < 1.0e-12:
            return norm_diff
        return norm_diff / norm_ref

    err_ll = rel_error(K_ana_ll, K_num_ll)
    err_lg = rel_error(K_ana_lg, K_num_lg)
    err_gl = rel_error(K_ana_gl, K_num_gl)
    err_gg = rel_error(K_ana_gg, K_num_gg)

    if pc_target <= 0.0:
        Sw_act = 1.0
    else:
        Sw_act = (1.0 + (pc_target / pb)**n)**(-m)

    return {
        "state": state_name,
        "pc_target_Pa": pc_target,
        "Sw": Sw_act,
        "rel_err_ll": err_ll,
        "rel_err_lg": err_lg,
        "rel_err_gl": err_gl,
        "rel_err_gg": err_gg,
        "max_block_error": max(err_ll, err_lg, err_gl, err_gg)
    }

def run_check5():
    print("=== STARTING CHECK 5: JACOBIAN CONSISTENCY CHECK (RIGOROUS) ===")
    out_dir = os.path.dirname(os.path.abspath(__file__))
    curr_dir = os.getcwd()
    os.chdir(out_dir)

    try:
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

        # 3 physical states
        # 1. Front Sw ~ 0.5: pc ~ 12227 Pa
        pc_front = 12227.0
        # 2. Saturated Sw ~ 1.0: pc <= 0 Pa
        pc_sat = -50.0
        # 3. Residual Sw ~ 0.05: pc ~ 44554 Pa
        pc_res = 44554.0

        states = [
            ("Near_Front_Sw_0.50", pc_front),
            ("Saturated_Sw_1.00", pc_sat),
            ("Near_Residual_Sw_0.05", pc_res)
        ]

        records = []
        for name, pc in states:
            res = evaluate_jacobian_at_state(elem, pinfo, name, pc)
            records.append(res)
            print(f"\nState: {name} (pc = {pc:.1f} Pa, Sw = {res['Sw']:.4f})")
            print(f"  rel_err_ll: {res['rel_err_ll']:.4e}")
            print(f"  rel_err_lg: {res['rel_err_lg']:.4e}")
            print(f"  rel_err_gl: {res['rel_err_gl']:.4e}")
            print(f"  rel_err_gg: {res['rel_err_gg']:.4e}")
            print(f"  Max block error: {res['max_block_error']:.4e}")

        df = pd.DataFrame(records)
        csv_path = os.path.join(out_dir, "check5_jacobian_relative_errors.csv")
        df.to_csv(csv_path, index=False)
        print(f"\nSaved Jacobian relative errors to: {csv_path}")

        overall_max_err = df["max_block_error"].max()
        status = "PASS" if overall_max_err < 1.0e-3 else "FAIL"
        print(f"\nOverall Max Jacobian Relative Error: {overall_max_err:.4e}")
        print(f"CHECK 5 STATUS: {status}")

    finally:
        os.chdir(curr_dir)

if __name__ == '__main__':
    run_check5()
