# Levee C-Phi reduction case

## Purpose

This case models a two-dimensional levee cross-section in Kratos Multiphysics
GeoMechanicsApplication. Three branches initialize and re-equilibrate the levee,
then apply the WBN water-level condition with different combinations of berm and
clay cap. Each has a separate checkpoint-based cohesion/friction-angle
reduction stage.

The inputs originated from a PLAXIS levee model, but the current material
conversion includes explicit modelling choices. This case is not a validated
one-to-one reproduction of PLAXIS results, and existing result files do not
establish convergence or a verified safety factor.

## Main files

| File | Purpose |
| --- | --- |
| [common/levee_cphi.mdpa](common/levee_cphi.mdpa) | Shared mesh, material regions and boundary SubModelParts. |
| [WBN/](WBN/) | WBN water level without berm or clay cap. |
| [WBN berm/](<WBN berm/>) | WBN water level with berm, without clay cap. |
| [WBN kap+berm/](<WBN kap+berm/>) | WBN water level with berm and clay cap. |
| `ProjectParameters.json` in each branch | Preparation stages and branch-specific checkpoint configuration. |
| `ProjectParameters-CPhi.json` in each branch | Load that branch's checkpoint and run the C-Phi stage. |
| [MainKratos_orchestrator.py](MainKratos_orchestrator.py) | Launcher; accepts an optional project-settings filename and captures C-Phi progress. |
| [common/MaterialParameters.json](common/MaterialParameters.json) | Shared material properties used in stages 2-6. |
| [common/initial_materials.json](common/initial_materials.json) | Shared linear-elastic material properties and K0 data used in stage 1. |
| [levee_cphi.svg](levee_cphi.svg) | Cross-section preview with initial and WBN reference lines. |

## Model and boundary conditions

- Model part: `PorousDomain`; computational part:
  `PorousDomain.porous_computational_model_part`.
- Mesh: 5,405 nodes, 2,602 six-node triangular
  `SmallStrainUPwDiffOrderElement2D6N` elements and 45
  `LineNormalLoadDiffOrderCondition2D3N` conditions.
- Coordinate extent: x = -36 to 104 m; y = -22 to 7 m.
- Static, small-strain, two-dimensional U-Pw formulation.
- Base (`Bottom_Fixed`): horizontal and vertical displacement fixed.
- Sides (`Left_Edge`, `Right_Edge`): horizontal displacement fixed.
- Gravity: 9.81 m/s2 in the negative y direction.
- Pore pressures are prescribed from a piecewise phreatic profile on
  `PorousDomain`; water pressure is fixed. Surface water pressures are applied
  separately as normal loads.
- Materials use `GEO_DRAINAGE_TYPE = CONSTANT_PW_FIELD` and
  `SaturatedBelowPhreaticLevelLaw`. This is not a transient groundwater-flow or
  consolidation simulation.

Kratos material units are N, m, s and kg: stresses and stiffnesses are in Pa,
densities in kg/m3, and angles in degrees. Stage times below are analysis
intervals; they should not be interpreted as physical consolidation durations.

## Analysis stages

| Stage | Interval | Operation |
| --- | --- | --- |
| `1_K0_stap` | 0-1 | Import the mesh, read linear-elastic initial materials and apply the K0 procedure to the existing soil regions. |
| `2_Nul_stap` | 1-2 | Re-equilibrate using the Mohr-Coulomb material file and initial water levels. |
| `3_Aanleg_berm` | 2-3 | Activate `Polygon_5_berm`. |
| `4_Aanleg_kleikap` | 3-4 | Activate `Polygon_6_added_clay_cap`. |
| `5_WBN`, `5_WBN_berm`, or `5_WBN_kap_berm` | 4-5 | Apply the WBN pore-pressure profile and surface water loads; save the branch's checkpoint after successful completion. |
| `6_CPhi_stage` | 5-6 | Restart from the branch's WBN checkpoint and reduce cohesion and frictional strength. |

| Branch | Preparation stages | C-Phi checkpoint |
| --- | --- | --- |
| [WBN](WBN/) | 1, 2, `5_WBN` | `checkpoints\5_WBN` |
| [WBN berm](<WBN berm/>) | 1, 2, 3, `5_WBN_berm` | `checkpoints\5_WBN_berm` |
| [WBN kap+berm](<WBN kap+berm/>) | 1, 2, 3, 4, `5_WBN_kap_berm` | `checkpoints\5_WBN_kap_berm` |

Only stage 6 is selected in each branch's `ProjectParameters-CPhi.json`; its
earlier stage definitions are not executed.

The current settings use line search and a scaled sparse-LU linear solver. The
residual relative tolerance is `0.01` except for the WBN preparation stages,
which use `0.03`; the absolute tolerance is `1e-9`. Maximum nonlinear
iterations are 350 in stage 2, 250 in the WBN preparation stages, and 150 in
the other stages.

## Materials

All eight entries in [initial_materials.json](common/initial_materials.json) use
`GeoLinearElasticPlaneStrain2DLaw`. Their material variables match
[MaterialParameters.json](common/MaterialParameters.json), with the addition of
`K0_MAIN_DIRECTION` and `K0_NC` for initialization. Stages 2-6 use
`GeoMohrCoulombLawPlaneStrain`.

| ID | Region | E (MPa) | c (kPa) | phi (degrees) | Input gamma_unsat / gamma_sat (kN/m3) |
| --- | --- | ---: | ---: | ---: | ---: |
| 1 | `Sand_foundation` | 35 | 0 | 30 | 18 / 20 |
| 2 | `Polygon_2_clay` | 12 | 1 | 25 | 14 / 14 |
| 3 | `Polygon_3_outer_levee` | 20 | 5 | 20 | 14 / 14 |
| 4 | `Polygon_4_core` | 20 | 1 | 20 | 14 / 14 |
| 5 | `Polygon_5_berm` | 20 | 5 | 30 | 14 / 14 |
| 6 | `Polygon_6_added_clay_cap` | 20 | 5 | 20 | 14 / 14 |
| 7 | `Polygon_7_river_core` | 25 | 1 | 25 | 14 / 14 |
| 8 | `Polygon_8_river_cap` | 25 | 5 | 30 | 14 / 14 |

## Water-level profiles

[![WBN kap+berm levee geometry and phreatic lines](levee_cphi.svg)](levee_cphi.svg)

The figure shows the WBN kap+berm cross-section, including the soil regions,
berm and added clay cap. The dashed blue line marks the initial phreatic
reference line; the dashed purple line marks the WBN reference line.

The initial and construction stages prescribe the following piecewise
pore-pressure reference profile in metres:

```text
Initial: (-36, 2), (-11, 2.33333333333333), (-4, 1),
         (14.8888888888889, 1), (23, -1), (104, -1)
```

The WBN preparation and C-Phi stages use:

```text
WBN:     (-36, 5), (-2, 5.33333333333333), (0, 3),
         (14.8888888888889, 1), (23, -1), (104, -1)
```

Both use water specific weight 10000 N/m3. The SVG configuration currently
draws only the first three points of each profile, taken from the river-side
surface-load reference segments. These are reference lines, not computed
seepage results. Extend their `points` arrays to the full profiles above if a
full-domain water-level illustration is wanted.

## Running the case

From the example directory, enter a branch and run its preparation stages:

```powershell
cd "WBN kap+berm"
python ..\MainKratos_orchestrator.py
```

Use `WBN` or `WBN berm` instead to run another branch. Paths in the project
settings are relative to the branch working directory. Each branch has its own
outputs and checkpoint listed above; complete its preparation run or supply a
compatible checkpoint there.

Then run the separate reduction stage:

```powershell
python ..\MainKratos_orchestrator.py ProjectParameters-CPhi.json
```

The checkpoint contains the previous model state. Regenerate it when changes to
the mesh, materials or preparation stages invalidate that state; do not assume
an older checkpoint represents newly edited inputs.

### C-Phi reduction and progress

| Branch | Final safety factor |
| --- | --- |
| WBN |  1.29293 |
| WBN berm |   1.65803 |
| WBN kap+berm |  1.76796 |

The berm configuration shows the highest safety factor value against two other configurations. The pluasible reason is it adds support at the lower slope, potentially resisting movement. The clay cap adds weight higher on the slope, which can increase driving forces. Its friction angle is 20°, versus 30° for the berm; both have cohesion of 5 kPa

The launcher creates a unique `cphi_run_*` directory containing:

- `kratos.log`: Kratos logger messages, while retaining console logging.
- `cphi_results.json`: `run_completed` and an ordered list of `trial`, `reached`
  and `final` events with the reported factors.

Trial values are attempted states, not accepted equilibria. Results are parsed
at printed-log precision. On ordinary Python exceptions, partial results are
saved and the exception is re-raised; forced process termination may prevent
this cleanup. A completed run or a reported final factor alone does not prove
that the requested end time identified the limiting collapse safety factor.

