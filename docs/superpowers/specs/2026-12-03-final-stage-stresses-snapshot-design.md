# Snapshot final stage stresses for ApplyFinalStressesOfPreviousStageToInitialState

## Problem

`ApplyFinalStressesOfPreviousStageToInitialState` (GeoMechanicsApplication) retrieves the
"final stresses of the previous stage" in `ExecuteInitialize` of the *next* stage by calling
`CalculateOnIntegrationPoints(PK2_STRESS_VECTOR, ...)`. At that moment:

1. `GeoMechanicalSolver._ExecuteCheckAndPrepare` has already run `ReadMaterialsUtility`, which
   overwrites the existing `Properties` in place (e.g. `YOUNG_MODULUS` 1 -> 2).
2. Structural elements such as `LinearTrussElement` (and beams) do not store stresses; they
   recompute them from current displacements, the (old) constitutive law instance and the
   (new) properties.

The recomputed stresses therefore mix stage-N kinematics with stage-N+1 material parameters.
In `tests/structural_material_switch/two_truss_prestress` the stage-1 equilibrium stresses
(0.5 / 0.5) become 0 / 1 in stage 2, so the middle node moves although nothing changed
physically. Geo continuum elements are unaffected because they return stored stresses.

## Solution

Capture the stresses at the end of every stage, while displacements and properties still
belong to that stage, and let the process read the captured values instead of recomputing.

### Components

1. **Variable `FINAL_STAGE_STRESSES`** (`Variable<std::vector<Vector>>`), declared in
   `geo_mechanics_application_variables.h`, created in
   `geo_mechanics_application_variables.cpp`, registered in
   `geo_mechanics_application.cpp` and exposed to Python. Stored as non-historical element
   data (`Element::SetValue` / `GetValue`), one vector per integration point.

2. **Static helper `StoreFinalStresses(ModelPart&)`** on
   `ApplyFinalStressesOfPreviousStageToInitialState`, exposed to Python.
   - For each element (parallel, `block_for_each`): request `PK2_STRESS_VECTOR`; if empty,
     request `GEO_EFFECTIVE_TRACTION_VECTOR` (same retrieval logic as the current process).
   - If a non-empty result is obtained, store it in `FINAL_STAGE_STRESSES`.
   - Elements that provide neither are skipped silently (e.g. pure water-pressure elements).

3. **`GeoMechanicsAnalysis.Finalize`** calls `StoreFinalStresses` on the computing model part
   *before* `super().Finalize()`, i.e. before the solver is cleared. This runs for every stage
   unconditionally.

4. **`ApplyFinalStressesOfPreviousStageToInitialState::ExecuteInitialize`** no longer
   recomputes stresses. For each element in the configured model parts it:
   - raises `KRATOS_ERROR` if the element has no `FINAL_STAGE_STRESSES` value, with a message
     stating that no final stresses of a previous stage are available for element `<Id>`;
   - otherwise copies the stored stresses into `mStressesByElementId`;
   - keeps the existing `CheckRetrievedElementData` checks (constitutive laws retrievable,
     stresses non-empty, counts equal).

   `ExecuteBeforeSolutionLoop` is unchanged.

### Data flow (two-truss example)

End of stage 1 -> elements store 0.5 / 0.5. Stage 2 imports E = 2, the process reads the
stored 0.5 / 0.5 and sets them as initial stress with zero initial strain; `DISPLACEMENT` is
reset by `GeoMechanicsAnalysis.Initialize`. The system is in equilibrium, the middle node
does not move.

## Testing

- C++ unit tests (`tests/cpp_tests/custom_processes/test_apply_final_stresses_of_previous_stage_to_initial_state.cpp`):
  adapt existing tests to provide `FINAL_STAGE_STRESSES` on the elements; add one test
  for the missing-snapshot error; add a test that `StoreFinalStresses` stores the element's
  PK2 stresses.
- Python: `test_structural_material_switch.py` (truss and beam) must pass, i.e. no movement
  in the unchanged-load stage after a material switch. Regression: `test_prestress.py` and
  other multistage tests using this process.

## Out of scope

- Changing StructuralMechanicsApplication elements or constitutive laws.
- Changing the order of material import vs. process initialization in `AnalysisStage`.
