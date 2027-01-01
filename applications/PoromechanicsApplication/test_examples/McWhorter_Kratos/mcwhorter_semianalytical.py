#!/usr/bin/env python3
"""Semi-analytical McWhorter-Sunada solution for the Kratos benchmark.

Counter-current imbibition in a horizontal, semi-infinite medium with
incompressible fluids, Brooks-Corey laws and a constant saturation at x = 0.
The saturation obeys

    phi dS/dt = d/dx( D(S) dS/dx ),   x(S, t) = (2 A / phi) F'(S) sqrt(t),

where F(S) is the fractional flow function of McWhorter and Sunada (1990),
found by iterating

    F(S) = 1 - int_S^S0 (b - S) D(b)/F(b) db / int_Si^S0 (b - Si) D(b)/F(b) db,
    A^2  = (phi / 2) int_Si^S0 (b - Si) D(b)/F(b) db.

The material parameters are read from PoroMaterials.json. The stored profiles
of Kratos and PorousLab are compared with the solution at every mesh node.

Usage (from any folder, with the script stored in McWhorter_Kratos):
    python3 mcwhorter_semianalytical.py [case_folder]
Output: McWhorter_semianalytical_profiles.csv and
        McWhorter_semianalytical_errors.csv, in the case folder.
Needs: numpy, pandas.
"""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

S_INLET = 0.80     # liquid saturation imposed at x = 0
S_INITIAL = 0.05   # initial liquid saturation
# Interval and number of points used in the PorousLab article at t = 1000 s.
# The article does not list the points: they are taken here equally spaced.
X_ARTICLE = np.linspace(0.0, 0.474, 92)


def read_parameters(path):
    data = json.loads(Path(path).read_text())
    v = data["properties"][0]["Material"]["Variables"]
    if v["SATURATION_LAW_NAME"] != "BrooksAndCoreyLaw":
        raise ValueError("This script only covers the Brooks-Corey law")
    return dict(phi=v["POROSITY"], K=v["PERMEABILITY_XX"],
                mu_l=v["DYNAMIC_VISCOSITY_LIQUID"], mu_g=v["DYNAMIC_VISCOSITY_GAS"],
                Pb=v["GAS_ENTRY_PRESSURE"], lam=v["PORE_SIZE_FACTOR"],
                Slr=v["RESIDUAL_LIQUID_SATURATION"], Sgr=v["RESIDUAL_GAS_SATURATION"])


def diffusivity(S, p):
    """Capillary diffusivity D(S) = K Ml Mg / (Ml + Mg) |dpc/dS|."""
    lam, dS = p["lam"], 1.0 - p["Slr"] - p["Sgr"]
    Se = (S - p["Slr"]) / dS
    Ml = Se ** ((2 + 3 * lam) / lam) / p["mu_l"]
    Mg = (1 - Se) ** 2 * (1 - Se ** ((2 + lam) / lam)) / p["mu_g"]
    dpc = p["Pb"] / lam * Se ** (-1 / lam - 1) / dS
    return p["K"] * Ml * Mg / (Ml + Mg) * dpc


def solve(p, n=20001, tol=1e-11, max_iter=10000):
    """Return the saturations S and the similarity variable x / sqrt(t)."""
    S = np.linspace(S_INITIAL, S_INLET, n)
    h = S[1] - S[0]
    D = diffusivity(S, p)

    def cumulative(g):
        return np.concatenate([[0.0], np.cumsum(0.5 * (g[1:] + g[:-1])) * h])

    F = (S - S_INITIAL) / (S_INLET - S_INITIAL)
    for _ in range(max_iter):
        g = D / np.maximum(F, 1e-14)
        g[0] = g[1]                      # F = 0 at the initial saturation
        I0, I1 = cumulative(g), cumulative((S - S_INITIAL) * g)
        new = 1 - ((I1[-1] - I1) - (S - S_INITIAL) * (I0[-1] - I0)) / I1[-1]
        change = np.abs(new - F).max()
        F = 0.5 * (F + new)
        if change < tol:
            break
    else:
        raise RuntimeError("The iteration for F(S) did not converge")
    A = np.sqrt(0.5 * p["phi"] * I1[-1])
    dF = (I0[-1] - I0) / I1[-1]
    return S, 2 * A / p["phi"] * dF, A


def saturation(x, t, S, xi):
    """Saturation at the points x and time t (x / sqrt(t) decreases with S)."""
    return np.interp(np.asarray(x) / np.sqrt(t), xi[::-1], S[::-1])


def main():
    case = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).resolve().parent
    S, xi, _ = solve(read_parameters(case / "PoroMaterials.json"))
    codes = {c: pd.read_csv(case / f"{c}_100elem_full_snapshots.csv")
             for c in ("Kratos", "PorousLab")}
    profiles, errors, article = [], [], {}
    for t in (25, 100, 500, 1000):
        out = {}
        for c, df in codes.items():
            d = df[df["Temps"] == t].drop_duplicates("X").sort_values("X")
            exact = saturation(d["X"], t, S, xi)
            diff = d["Sl"].to_numpy() - exact
            errors.append(dict(Code=c, t_s=t, Nodes=len(d),
                               RMSE=np.sqrt(np.mean(diff ** 2)),
                               Max_abs_error=np.abs(diff).max()))
            if t == 1000:
                sl = np.interp(X_ARTICLE, d["X"], d["Sl"])
                ref = saturation(X_ARTICLE, t, S, xi)
                article[c] = np.sqrt(np.mean((sl - ref) ** 2))
            out.update({"t_s": t, "x_m": d["X"].to_numpy(), "Sl_exact": exact,
                        f"Sl_{c}": d["Sl"].to_numpy()})
        profiles.append(pd.DataFrame(out))
    errors = pd.DataFrame(errors)
    pd.concat(profiles).to_csv(case / "McWhorter_semianalytical_profiles.csv", index=False)
    errors.to_csv(case / "McWhorter_semianalytical_errors.csv", index=False)
    print("Errors of the saturation at the mesh nodes")
    print(errors.to_string(index=False))
    print("\nRMSE at 92 equally spaced points, 0 <= x <= 0.474 m, t = 1000 s")
    for c, value in article.items():
        print(f"  {c}: {value:.3e}")


if __name__ == "__main__":
    main()
