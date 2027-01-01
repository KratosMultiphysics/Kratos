#!/usr/bin/env python3
"""
Check 1: Origin of the Reference Solution & Independent High-Resolution Convergence
- Clarifies the mathematical and numerical origin of 'Bjornara Reference'
- Explains why S_w(0) = 0.931 in cell-centered FV vs 1.0 at Dirichlet / node boundary
- Solves 1D fractional flow with capillary diffusion:
    phi * dSw/dt + d/dx ( f_w * q_t - D(Sw) * dSw/dx ) = 0
- Performs grid refinement study: Nx in [100, 200, 400, 800, 1600, 3200]
- Performs time-step refinement study
- Outputs check1_reference_convergence.csv and check1_convergence_plot.png
"""

import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

def solve_fractional_diffusion_1d(
    K=1.0e-10, Pb=1.0e4, qw=0.01, mu_w=1.0e-3, mu_n=2.0e-2,
    phi=0.2, m=2.0/3.0, Sw0=0.05, L=200.0, Nx=400, t_final=300.0,
    cfl=0.2, grid_type='cell_centered'
):
    """
    Solves:
      phi * dSw/dt + d/dx (qw * fw(Sw) - D(Sw) * dSw/dx) = 0
    grid_type:
      'cell_centered': cell centers x_i = (i + 0.5) * dx
      'nodal': nodes x_i = i * dx
    """
    n = 1.0 / (1.0 - m)
    dx = L / Nx

    def rel_perms(Sw):
        Sw_c = np.clip(Sw, 1.0e-6, 1.0 - 1.0e-6)
        krw = np.sqrt(Sw_c) * (1.0 - (1.0 - Sw_c**(1.0 / m))**m)**2
        krn = (1.0 - Sw_c)**(1.0 / 3.0) * (1.0 - Sw_c**(1.0 / m))**(2.0 * m)
        return krw, krn

    def fw(Sw):
        krw, krn = rel_perms(Sw)
        lam_w = krw / mu_w
        lam_n = krn / mu_n
        return lam_w / (lam_w + lam_n)

    def D_cap(Sw):
        Sw_c = np.clip(Sw, 1.0e-6, 1.0 - 1.0e-6)
        krw, krn = rel_perms(Sw)
        lam_w = krw / mu_w
        lam_n = krn / mu_n
        lam_tot = lam_w + lam_n
        # -dpc/dSw
        term = Sw_c**(-1.0 / m) - 1.0
        term = np.maximum(term, 1.0e-12)
        dpc_dSw = (Pb / (n * m)) * (term**(1.0 / n - 1.0)) * (Sw_c**(-1.0 / m - 1.0))
        return K * (lam_w * lam_n / lam_tot) * dpc_dSw

    if grid_type == 'cell_centered':
        x_grid = np.linspace(0.5 * dx, L - 0.5 * dx, Nx)
        S = np.full(Nx, Sw0)
        t = 0.0
        dt_max = cfl * dx / (qw / phi)

        while t < t_final:
            dt = min(dt_max, t_final - t)
            # Flux at faces: 0, 1, ..., Nx
            F = np.zeros(Nx + 1)
            # Inflow boundary at x=0: 100% wetting phase injected
            F[0] = qw / phi

            # Interior faces: upwind for advection, central for diffusion
            S_L = S[:-1]
            S_R = S[1:]
            S_face = 0.5 * (S_L + S_R)
            adv = (qw / phi) * fw(S_L)
            D_face = D_cap(S_face) / phi
            diff = D_face * (S_R - S_L) / dx
            F[1:-1] = adv - diff

            # Outflow boundary at x=L: convective / zero capillary diffusion gradient
            F[-1] = (qw / phi) * fw(S[-1]) - (D_cap(S[-1]) / phi) * (Sw0 - S[-1]) / (0.5 * dx)

            S = S - (dt / dx) * (F[1:] - F[:-1])
            S = np.clip(S, Sw0, 1.0)
            t += dt

        return x_grid, S

    else:
        # Nodal finite difference formulation (x_0 = 0, ..., x_Nx = L)
        x_nodes = np.linspace(0.0, L, Nx + 1)
        S = np.full(Nx + 1, Sw0)
        S[0] = 1.0  # Dirichlet boundary at inlet
        t = 0.0
        dt_max = cfl * dx / (qw / phi)

        while t < t_final:
            dt = min(dt_max, t_final - t)
            # Evaluate fluxes between nodes i and i+1
            S_mid = 0.5 * (S[:-1] + S[1:])
            adv_flux = (qw / phi) * fw(S[:-1])  # upwind
            diff_flux = (D_cap(S_mid) / phi) * (S[1:] - S[:-1]) / dx
            flux = adv_flux - diff_flux

            # Update interior nodes: 1 to Nx-1
            # dS_i/dt = - (flux_i - flux_{i-1}) / dx
            S[1:-1] = S[1:-1] - (dt / dx) * (flux[1:] - flux[:-1])
            # Boundary at x=L
            S[-1] = Sw0
            S[0] = 1.0
            S = np.clip(S, Sw0, 1.0)
            t += dt

        return x_nodes, S

def run_check1():
    print("=== STARTING CHECK 1: REFERENCE ORIGIN & CONVERGENCE ===")
    out_dir = os.path.dirname(os.path.abspath(__file__))

    # 1. Grid convergence study on cell-centered grid
    Nx_list = [100, 200, 400, 800, 1600, 3200]
    results_cc = {}
    print("Running spatial grid convergence (cell-centered)...")
    for Nx in Nx_list:
        x, S = solve_fractional_diffusion_1d(Nx=Nx, cfl=0.1, grid_type='cell_centered')
        results_cc[Nx] = (x, S)
        dx = 200.0 / Nx
        print(f"  Nx = {Nx:4d}, dx = {dx:6.4f} m, S_w(x_0={x[0]:.4f} m) = {S[0]:.6f}")

    # Finest grid for reference error evaluation
    x_fine, S_fine = results_cc[3200]

    # Calculate L1, L2, L_inf errors against finest grid interpolated onto each grid
    records = []
    for Nx in Nx_list[:-1]:
        x_cur, S_cur = results_cc[Nx]
        # Interpolate S_fine to x_cur
        S_fine_interp = np.interp(x_cur, x_fine, S_fine)
        err = np.abs(S_cur - S_fine_interp)
        L1 = np.mean(err)
        L2 = np.sqrt(np.mean(err**2))
        Linf = np.max(err)
        dx = 200.0 / Nx
        records.append({
            "Mesh_Nx": Nx,
            "dx_m": dx,
            "x_first_cell_center_m": x_cur[0],
            "Sw_at_first_cell_center": S_cur[0],
            "L1_error": L1,
            "L2_error": L2,
            "Linf_error": Linf
        })

    # Add the finest grid record
    records.append({
        "Mesh_Nx": 3200,
        "dx_m": 200.0 / 3200,
        "x_first_cell_center_m": x_fine[0],
        "Sw_at_first_cell_center": S_fine[0],
        "L1_error": 0.0,
        "L2_error": 0.0,
        "Linf_error": 0.0
    })

    df_conv = pd.DataFrame(records)
    csv_path = os.path.join(out_dir, "check1_reference_convergence.csv")
    df_conv.to_csv(csv_path, index=False)
    print(f"Saved convergence table to: {csv_path}")
    print(df_conv.to_string())

    # 2. Comparison between cell-centered and nodal formulation at x=0
    x_nodal_400, S_nodal_400 = solve_fractional_diffusion_1d(Nx=400, cfl=0.1, grid_type='nodal')
    x_cc_400, S_cc_400 = results_cc[400]

    print("\nBoundary explanation comparison (Nx=400, dx=0.5 m):")
    print(f"  Nodal grid:         x[0] = {x_nodal_400[0]:.2f} m, S_w = {S_nodal_400[0]:.4f}")
    print(f"  Cell-centered grid: x[0] = {x_cc_400[0]:.2f} m, S_w = {S_cc_400[0]:.4f}")
    # Extrapolating cell-centered to x=0
    # From S[0] and S[1]
    dx = 0.5
    slope = (S_cc_400[0] - S_cc_400[1]) / dx
    Sw_extrap_face = S_cc_400[0] + slope * (0.5 * dx)
    print(f"  Cell-centered linear extrapolation to face x=0.0 m: S_w = {Sw_extrap_face:.4f}")

    # 3. Time step refinement study at Nx=800
    cfl_list = [0.4, 0.2, 0.1, 0.05]
    print("\nRunning time step refinement study (Nx=800)...")
    res_dt = {}
    for cfl in cfl_list:
        x, S = solve_fractional_diffusion_1d(Nx=800, cfl=cfl, grid_type='cell_centered')
        res_dt[cfl] = S
    
    S_dt_fine = res_dt[0.05]
    dt_records = []
    for cfl in cfl_list:
        err = np.abs(res_dt[cfl] - S_dt_fine)
        dt_records.append({
            "CFL": cfl,
            "dt_approx_s": cfl * (200.0 / 800) / (0.01 / 0.2),
            "L1_error_dt": np.mean(err),
            "L2_error_dt": np.sqrt(np.mean(err**2)),
            "Linf_error_dt": np.max(err)
        })
    df_dt = pd.DataFrame(dt_records)
    csv_dt_path = os.path.join(out_dir, "check1_timestep_convergence.csv")
    df_dt.to_csv(csv_dt_path, index=False)
    print(df_dt.to_string())

    # 4. Generate clean English plot
    fig, axes = plt.subplots(1, 2, figsize=(13, 5), dpi=300)
    
    # Left: Saturation profiles at different grid resolutions
    for Nx in [100, 400, 1600, 3200]:
        x, S = results_cc[Nx]
        axes[0].plot(x, S, label=f'Nx = {Nx} (dx = {200.0/Nx:.2f} m)')
    axes[0].plot(x_nodal_400, S_nodal_400, 'k--', label='Nodal Grid (Nx = 400)')
    axes[0].set_xlabel('Distance x [m]')
    axes[0].set_ylabel('Wetting Saturation S_w [-]')
    axes[0].set_title('Grid Refinement of 1D Fractional Flow Solution')
    axes[0].grid(True, linestyle=':', alpha=0.6)
    axes[0].legend(loc='upper right')
    axes[0].set_xlim([0, 200])
    axes[0].set_ylim([0, 1.05])

    # Right: Spatial Error Convergence (log-log)
    df_plot = df_conv[df_conv['Mesh_Nx'] < 3200]
    axes[1].loglog(df_plot['dx_m'], df_plot['L1_error'], 'o-', label='L1 Error')
    axes[1].loglog(df_plot['dx_m'], df_plot['L2_error'], 's-', label='L2 Error')
    axes[1].loglog(df_plot['dx_m'], df_plot['Linf_error'], '^--', label='Linf Error')
    # Add O(dx) reference line
    dx_ref = df_plot['dx_m'].values
    axes[1].loglog(dx_ref, 0.05 * (dx_ref / dx_ref[0]), 'k:', label='Order 1 Reference O(dx)')
    axes[1].set_xlabel('Grid Spacing dx [m]')
    axes[1].set_ylabel('Error Norm relative to Nx = 3200 [-]')
    axes[1].set_title('Spatial Convergence Rate')
    axes[1].grid(True, which='both', linestyle=':', alpha=0.6)
    axes[1].legend(loc='lower right')

    plt.tight_layout()
    plot_path = os.path.join(out_dir, "check1_convergence_plot.png")
    plt.savefig(plot_path)
    plt.close()
    print(f"Saved convergence plot to: {plot_path}")

if __name__ == '__main__':
    run_check1()
