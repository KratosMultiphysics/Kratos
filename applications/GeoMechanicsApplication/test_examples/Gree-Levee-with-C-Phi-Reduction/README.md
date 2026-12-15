# Levee C-Phi reduction case

## Purpose

This case models a two-dimensional levee cross-section in Kratos Multiphysics
GeoMechanicsApplication. It initializes in-situ stresses, re-equilibrates the
levee, adds a berm and clay cap, applies the WBN water-level condition, and
provides a separate checkpoint-based cohesion/friction-angle reduction stage.

The inputs originated from a PLAXIS levee model, but the current material
conversion includes explicit modelling choices. This case is not a validated
one-to-one reproduction of PLAXIS results, and existing result files do not
establish convergence or a verified safety factor.

## Main files

| File | Purpose |
| --- | --- |
| [levee_cphi.mdpa](levee_cphi.mdpa) | Mesh, material regions and boundary SubModelParts. |
| [ProjectParameters.json](ProjectParameters.json) | Sequential execution of stages 1-5 and stage-5 checkpoint configuration. |
| [ProjectParameters-CPhi.json](ProjectParameters-CPhi.json) | Load the stage-5 checkpoint and execute stage 6 only. |
| [MainKratos_orchestrator.py](MainKratos_orchestrator.py) | Launcher; accepts an optional project-settings filename and captures C-Phi progress. |
| [MaterialParameters.json](MaterialParameters.json) | Material properties used in stages 2-6. |
| [initial_materials.json](initial_materials.json) | Linear-elastic material properties and K0 data used in stage 1. |
| [levee_cphi_phreatic.svg](levee_cphi_phreatic.svg) | Cross-section preview with initial and WBN reference lines. |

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
| `5_WBN_kap_berm` | 4-5 | Apply the WBN pore-pressure profile and surface water loads; save a checkpoint after successful completion. |
| `6_CPhi_stage` | 5-6 | Restart from stage 5 and reduce cohesion and frictional strength. |

Stages 1-5 are selected in [ProjectParameters.json](ProjectParameters.json).
Only stage 6 is selected in
[ProjectParameters-CPhi.json](ProjectParameters-CPhi.json); its earlier stage
definitions are not executed.

The current settings use line search, a scaled sparse-LU linear solver, residual
relative tolerance `0.01`, and absolute tolerance `1e-9`. Maximum nonlinear
iterations are 150 except for stage 5, which allows 250. 

## Materials

All eight entries in [initial_materials.json](initial_materials.json) use
`GeoLinearElasticPlaneStrain2DLaw`. Their material variables match
[MaterialParameters.json](MaterialParameters.json), with the addition of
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

Stages 1-4 prescribe the following piecewise pore-pressure reference profile
in metres:

```text
Initial: (-36, 2), (-11, 2.33333333333333), (-4, 1),
         (14.8888888888889, 1), (23, -1), (104, -1)
```

Stages 5-6 use:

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

Run the five preparation stages:

```powershell
python MainKratos_orchestrator.py
```

After stage 5 completes successfully, its configured checkpoint is
`checkpoints\5_WBN_kap_berm`. The current working-folder snapshot does not contain
that checkpoint; create it by completing the preparation run or supply a
compatible existing checkpoint.

Then run the separate reduction stage:

```powershell
python MainKratos_orchestrator.py ProjectParameters-CPhi.json
```

The checkpoint contains the previous model state. Regenerate it when changes to
the mesh, materials or preparation stages invalidate that state; do not assume
an older checkpoint represents newly edited inputs.

### C-Phi reduction and progress

Reported final safety factor: **1.75824**.

For reduction factor `r`, cohesion becomes `r*c` and
`tan(phi_reduced) = r*tan(phi)`. The corresponding strength-reduction factor is
`1/r`.

The launcher creates a unique `cphi_run_*` directory containing:

- `kratos.log`: Kratos logger messages, while retaining console logging.
- `cphi_results.json`: `run_completed` and an ordered list of `trial`, `reached`
  and `final` events with the reported factors.

Trial values are attempted states, not accepted equilibria. Results are parsed
at printed-log precision. On ordinary Python exceptions, partial results are
saved and the exception is re-raised; forced process termination may prevent
this cleanup. A completed run or a reported final factor alone does not prove
that the requested end time identified the limiting collapse safety factor.

