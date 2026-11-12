# Design: prestress and material changes in ApplyFinalStressesOfPreviousStageToInitialState (#14919)

## Problem
`ApplyFinalStressesOfPreviousStageToInitialState` (GeoMechanicsApplication) carries stresses of stage N
into the constitutive-law `InitialState` of stage N+1. Two defects:

1. **Prestress double counting.** All StructuralMechanics truss/cable elements report
   `PK2_STRESS_VECTOR = CL stress + Properties[TRUSS_PRESTRESS_PK2]` and also add
   `TRUSS_PRESTRESS_PK2` to the internal force. The captured stress (incl. prestress) becomes the
   initial state and the element adds the prestress again.
2. **Material changes between stages.** Stresses are captured in stage N+1 `ExecuteInitialize`, after
   `ReadMaterialsUtility` has assigned stage-(N+1) properties (`geomechanics_solver.py` ~l.426,
   `analysis_stage.py` l.84-90). Elements computing stress on demand (trusses) therefore evaluate the
   stage-N state with stage-(N+1) parameters (e.g. Young's modulus).

## Constraints
- No changes to StructuralMechanicsApplication; fix lives entirely in GeoMechanicsApplication.
- Backward compatible for existing projects.

## Required semantics
`TRUSS_PRESTRESS_PK2` is **absolute**: it is the prestress in force in the current stage.
At start of stage N+1 the total axial stress is `σ + P_{N+1}`, where `σ` is the stage-N stress
without prestress (`P_N`). Unchanged, changed and zero prestress must all work.

## Design

### Prestress removal
Whenever the process reads `PK2_STRESS_VECTOR` for an element whose properties have
`TRUSS_PRESTRESS_PK2`, it subtracts that value from component 0 of each integration-point stress.
The element added the prestress from the same properties that are read at that moment, so the result is
always the bare CL stress, independent of earlier prestress values. Not applied on the
`GEO_EFFECTIVE_TRACTION_VECTOR` (interface) fallback.

### End-of-stage snapshot (opt-in, for material changes)
- New GeoMechanics variable `Variable<Matrix> GEO_STAGE_FINAL_STRESSES`, one row per
  integration point, stored in the element's data value container (`Element::SetValue`).
  Elements and their data value containers persist across stages because later stages reuse the
  existing ModelPart (`geomechanics_solver.py` l.35-37). The process instance does not persist.
- CLs cannot hold the snapshot: element `Initialize` in stage N+1 re-clones them between
  `ExecuteInitialize` and `ExecuteBeforeSolutionLoop`.

### Process lifecycle
1. `ExecuteFinalize` (stage N): capture stresses (with stage-N properties, prestress removed) and
   store the snapshot on each element.
2. `ExecuteInitialize` (stage N+1): if the element has a snapshot, use it. Otherwise, if the element's
   CLs exist, capture as today (prestress removed), which keeps backward compatibility. If there is
   no snapshot and any CL pointer is null (elements not yet initialized, i.e. the first stage), skip
   the element: there is no previous state to carry over. Check the CLs before requesting
   `PK2_STRESS_VECTOR`, because truss elements dereference their CL when computing it.
3. `ExecuteBeforeSolutionLoop` (stage N+1): apply the `InitialState` only to captured elements, then
   erase the snapshot so a stale one is never used in a later stage that does not list the process.

Users opt in to correct material-change handling by also listing the process in the earlier stage.
If the process is listed in stage 1, no initial state is applied in stage 1, only the snapshot is taken.

### Error handling
The existing `CheckRetrievedElementData` checks (non-empty, sizes match the number of CLs) apply to
both freshly captured data and snapshot data.

## Testing
Unit tests (`tests/cpp_tests/custom_processes/test_apply_final_stresses_of_previous_stage_to_initial_state.cpp`, stub element):
1. `TRUSS_PRESTRESS_PK2` is subtracted from the stored initial stress.
2. `ExecuteFinalize` stores a snapshot, and a new process instance's `ExecuteInitialize` uses it even
   after the properties change.
3. The snapshot is erased after `ExecuteBeforeSolutionLoop`.
4. An element without a snapshot and with null CLs is skipped: no exception is thrown and no initial
   state is applied.

Integration test (multi-stage truss, modelled on `tests/truss_with_reset_totals`, constant load F,
`reset_totals: true`). The truss is statically determinate, so the total stress is always F/A; the
observable is the stage-2 displacement `u_x(x) = Δε·x`:
- (a) Unchanged prestress P: `Δε = 0`.
- (b) Prestress P1 → P2: `Δε = (P1 − P2)/E`.
- (c) Young's modulus E1 → E2, process in both stages: `Δε = 0`.

## Documentation
Fix the process section in `custom_processes/README.md`, which currently describes displacements.
Document the prestress semantics and the opt-in for material changes.

## Out of scope
- Changes to StructuralMechanics elements.
- Automatic (non-opt-in) snapshotting in GeoMechanicsAnalysis or the C++ workflows.
