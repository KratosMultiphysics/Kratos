---
title: MixedULMLinearSolver
keywords: [contact mixed ulm linear solver, lagrange multiplier condensation, mortar alm]
tags: [MixedULMLinearSolver.md]
sidebar: contact_structural_mechanics_application
summary: Usage, options and detailed working principles of the mixed displacement / Lagrange-multiplier linear solver of the Contact Structural Mechanics Application.
---

# MixedULMLinearSolver

## Table of contents

- [Overview](#overview)
- [When and how it is used](#when-and-how-it-is-used)
- [Usage](#usage)
  - [Example (static ALM contact analysis)](#example-static-alm-contact-analysis)
  - [Direct construction (C++ / Python)](#direct-construction-c--python)
- [Options](#options)
- [How it works](#how-it-works)
  - [The system being solved](#the-system-being-solved)
  - [DoF classification — ProvideAdditionalData](#dof-classification--provideadditionaldata)
  - [Block extraction and condensation — FillBlockMatrices](#block-extraction-and-condensation--fillblockmatrices)
  - [Validity of the dual condensation](#validity-of-the-dual-condensation)
  - [Solution phase — PerformSolutionStep](#solution-phase--performsolutionstep)
  - [Life cycle and state](#life-cycle-and-state)
  - [Contract with the inner block solver](#contract-with-the-inner-block-solver)
  - [Interaction with FallbackLinearSolver](#interaction-with-fallbacklinearsolver)
- [Limitations and common pitfalls](#limitations-and-common-pitfalls)
- [Where things are](#where-things-are)

---

## Overview

`MixedULMLinearSolver` is a header-only linear solver of the **Contact
Structural Mechanics Application (CSMA)** for the mixed
displacement / Lagrange-multiplier (U–LM) systems produced by the dual-mortar
ALM contact conditions. Dual ("Neumann–Neumann") shape functions make the
mortar matrix $\mathbf{D}$ diagonal per slave node, so the multiplier block
can be **statically condensed**: the (usually ill-conditioned and
indefinite) saddle-point system is reduced to a **pure displacement problem**
that any standard inner linear solver can handle, and the multiplier
increments are recovered afterwards by cheap diagonal operations
(thesis formulation §4.3.3.4.4, eqs. 4.37–4.40; see the
[condensation notes](https://github.com/KratosMultiphysics/Kratos/blob/master/applications/ContactStructuralMechanicsApplication/custom_linear_solvers/README.md)).

Key properties:

- It is a **decorator**: it wraps another `LinearSolver` (the *inner
  displacement-block solver*) and presents the standard `LinearSolver`
  interface to the builder-and-solver. The builder-and-solver always sees and
  assembles the **full U–LM system**; the condensation is entirely internal
  to this class.
- It works on the **incremental unknowns** $(\Delta\mathbf{u}, \Delta\boldsymbol{\lambda})$
  assembled by the strategy at each Newton iteration.
- If the dual condensation is not valid for the current active set, it
  **reports failure** (returning `false`) instead of producing garbage, so a
  `FallbackLinearSolver` can re-solve the full, non-condensed system instead.

## When and how it is used

The CSMA solver machinery wires this solver automatically in
`auxiliary_methods_solvers.AuxiliaryCreateLinearSolver`. It is activated when
**both** conditions hold:

1. `contact_settings.use_mixed_ulm_solver` is `true` (**default**), and
2. the chosen `contact_settings.mortar_type` uses a **vector multiplier**:
   any `ALMContactFrictional*` type or `ALMContactFrictionlessComponents`.

When activated, the chain built around the user's `linear_solver_settings` is:

```
FallbackLinearSolver  (always, if contact_settings.fallback_if_dual_lm_not_valid = true [default])
├── [0] MixedULMLinearSolver                    <- condenses, solves the displacement block
│        inner block solver = <solver built from linear_solver_settings>
│        (optionally wrapped in ScalingSolver if rescale_linear_solver = true)
└── [1] fresh instance of <solver built from linear_solver_settings>
         (solves the FULL U–LM system if the condensation fails)
```

Two wiring details that matter in practice:

- The fallback wrapper is created with **`reset_solver_each_try: true`**: the
  contact active set changes between iterations, so a cut that is degenerate
  now may condense fine on the next solve.
- If the user solver is `amgcl`, it is re-validated against a dedicated
  default block in which `block_size = DOMAIN_SIZE` (required by the mixed
  block structure).

Additionally, `AuxiliaryValidateSettings` **forces**
`reform_dofs_at_each_step = true` and `clear_storage = true` in the solver
settings, because the block decomposition and sizes depend on the current
active set: you will see "Switching to True" warnings even if you left them
`false` — this is expected.

## Usage

### Example (static ALM contact analysis)

Excerpt of `ProjectParameters.json` for a mortar ALM static analysis in which
the condensed displacement block is solved with a skyline LU wrapped in the
rigid-body-mode pinning solver, with fallback to the full system:

```json
"solver_settings" : {
    "solver_type": "ContactStaticMechanicalSolver",
    ...
    "linear_solver_settings": {
        "solver_type": "rigid_body_mode_pinning",
        "inner_solver_settings": { "solver_type": "skyline_lu_factorization" },
        "echo_level": 0,
        "residual_tolerance": 1e-6
    },
    "builder_and_solver_settings": { "type": "block" }
},

"problem_data": { ... },

"contact_settings": {
    "mortar_type": "ALMContactFrictionlessComponents",

    "use_mixed_ulm_solver": true,
    "fallback_if_dual_lm_not_valid": true,
    "rescale_linear_solver": false,

    "mixed_ulm_solver_parameters": {
        "solver_type": "mixed_ulm_linear_solver",
        "tolerance": 1.0e-6,
        "max_iteration_number": 200,
        "echo_level": 0,
        "check_dual_lm_condensation": true,
        "dual_lm_zero_row_tolerance": 1.0e-12,
        "dual_lm_off_node_tolerance": 1.0e-6
    },
    ...
}
```

The solver built from `linear_solver_settings` (here: pinning+skyline) is
reused as the **inner displacement-block solver** of the mixed solver, and a
*fresh copy* of the same settings is used as the **fallback** that solves the
full system. With a plain AMGCL configuration the structure is identical.

For debugging, `"echo_level": 2, 3 or 4` on the
`mixed_ulm_solver_parameters` prints the pre-/post-condensation
right-hand sides (`2`), also the LHS (`3`), or writes both to Matrix-Market
files (`4` and above), which is very effective for inspecting the
condensation against the raw assembled system.

### Direct construction (C++ / Python)

```python
import KratosMultiphysics as KM
import KratosMultiphysics.ContactStructuralMechanicsApplication as CSMA

inner = python_linear_solver_factory.ConstructSolver(KM.Parameters("""
    { "solver_type": "skyline_lu_factorization" }"""))
mixed = CSMA.MixedULMLinearSolver(inner, KM.Parameters("""
    { "solver_type": "mixed_ulm_linear_solver", "echo_level": 1 }"""))
```

C++ equivalent: `MixedULMLinearSolver<TSparseSpace, TDenseSpace, TPreconditioner, TReorderer>`
with constructors `(pInnerSolver)`, `(pInnerSolver, tolerance, maxIterations)`
and `(pInnerSolver, rParams)`.

## Options

`mixed_ulm_solver_parameters` (defaults from `GetDefaultParameters()`):

| Option | Default | Description |
|---|---|---|
| `solver_type` | `"mixed_ulm_linear_solver"` | Factory selector. |
| `tolerance` | `1.0e-6` | Stored through the `IterativeSolver` interface. The condensation itself does not iterate and does not consult it; the **inner solver's own tolerance** governs the block solve. |
| `max_iteration_number` | `200` | Same status as `tolerance` (interface compatibility with iterative solvers). |
| `check_dual_lm_condensation` | `true` | Run the validity checks below on every fill; if they fail the solver refuses to condense and a fallback (if present) re-solves the full system. |
| `dual_lm_zero_row_tolerance` | `1.0e-12` | A row of the dual mortar matrix $\mathbf{D}$ with norm below this value is treated as a zero row (a degenerate cut), which invalidates $\mathbf{D}^{-1}$. |
| `dual_lm_off_node_tolerance` | `1.0e-6` | Relative threshold on the largest off-diagonal (other-node) coupling in a row of the active-LM block $\mathbf{K}_{S_A LM_A}$. Dual shape functions require each slave multiplier row to couple (numerically) only to its own node; a worst off-node ratio above this value means the mortar cut is too distorted for dual functions and the condensation would be wrong. A warning reports the number of bad rows and the worst ratio. |
| `echo_level` | `0` | `0` silent; `2` print condensed RHS and solution; `3` also print the LHS (full and condensed); `>= 4` additionally write them as `.mm` / `.mm.rhs` Matrix-Market files. |

Related settings that live in `contact_settings`, not here:
`use_mixed_ulm_solver`, `fallback_if_dual_lm_not_valid`,
`rescale_linear_solver` (wraps solvers in `ScalingSolver`) and the
`mortar_type` gate described above.

## How it works

File: `applications/ContactStructuralMechanicsApplication/custom_linear_solvers/mixedulm_linear_solver.h`.
All steps below refer to that file.

### The system being solved

At each Newton iteration the builder-and-solver hands `Solve(A, X, B)` the
**full** U–LM block system (displacements first, then Lagrange multipliers),
together with the full DoF set via `ProvideAdditionalData`:

$$
\begin{pmatrix}
\mathbf{K}_{uu} & \mathbf{K}_{u\lambda} \\
\mathbf{K}_{\lambda u} & \mathbf{K}_{\lambda\lambda}
\end{pmatrix}
\begin{pmatrix} \Delta\mathbf{u} \\ \Delta\boldsymbol{\lambda} \end{pmatrix}
= \begin{pmatrix} \mathbf{r}_u \\ \mathbf{r}_\lambda \end{pmatrix}
$$

Reorder the rows/columns by block type (see next section); the multiplier
rows of an **active** slave node read
$\mathbf{K}_{S_A u}\,\Delta\mathbf{u} + \mathbf{D}\,\Delta\boldsymbol{\lambda}_A + (\text{other } \lambda \text{ couplings}) = \mathbf{r}_{S_A}$,
where $\mathbf{D} = \mathbf{K}_{S_A LM_A}$ is diagonal (dual shape functions).
Solving these rows for $\Delta\boldsymbol{\lambda}_A$ and substituting
eliminates the multipliers (thesis eqs. 4.37–4.40).

### DoF classification — ProvideAdditionalData

Called by the builder-and-solver before every solve (`AdditionalPhysicalDataIsNeeded()`
returns `true`). It performs, in order:

1. **Consistency check**: the number of free DoFs must equal `A.size1()`.
2. **Tagging**: one pass over the full DoF array assigns every global DoF
   position a `BlockType` and a within-block index
   (`mGlobalToLocalIndexing`, `mWhichBlockType`, plus per-block index and
   node-id arrays):
   - DoFs of the multiplier variable (`IsLMDof`) → `LM_ACTIVE` if the node
     has the `ACTIVE` flag, else `LM_INACTIVE`;
   - displacement DoFs of `INTERFACE` nodes → `MASTER`, `SLAVE_ACTIVE` or
     `SLAVE_INACTIVE` from the node flags (a non-`ACTIVE` slave node is
     *inactive*);
   - everything else (bulk nodes, other variables) → `OTHER`.
3. **Block build**: `FillBlockMatrices` (next section) is executed here as
   well, so that the condensed matrix already exists when the inner solver
   is given its data (this ordering also makes `AllocateBlocks` clear the
   displacement DoF list, which is then re-collected below).
4. **Reduced DoF set**: `mDisplacementDofs` is deleted and rebuilt with fresh
   copies of all non-multiplier DoFs — ordered
   `OTHER`, `MASTER`, `SLAVE_INACTIVE`, `SLAVE_ACTIVE` — renumbered with
   equation ids `0..n_disp-1`. The list **must** be rebuilt on every call
   (it is the condensed coordinate system; keeping stale entries across
   Newton iterations silently corrupts any solver that sizes itself from
   the DoF set).
5. **Forwarding**: the inner block solver receives the **condensed
   quartet** `(mKDispModified, mDisp, mResidualDisp, mDisplacementDofs)` —
   never the full `A`, `X`, `B` with the reduced DoF set. Inner solvers that
   inspect the matrix together with the DoF set (e.g.
   `RigidBodyModePinningSolver`) must always see one self-consistent system.

### Block extraction and condensation — FillBlockMatrices

The full matrix (in the *original* global order) is mapped into blocks using
the index arrays above; the displacement-block ordering used for the condensed
system is:

```
            ( OTHER  MASTER  SLAVE_INACT SLAVE_ACT | LM_INACT  LM_ACT )
   OTHER    (  KNN     KNM      KNSI        KNSA   |    0        0     )
   MASTER   (  KMN     KMM      KMNSI       KMNSA  |    0     K_MLM_A  )
   SLAVE_I  (  KSIN    KSIM     KSISSI      KSISAS |    0        0     )
   SLAVE_A  (  KSAN    KSAM     KSASI       KSASA  |    0     K_SALM_A )  <- D
   LM_INACT (   0       0         0           0    | KLMILMI     0     )
   LM_ACT   (   0     KLMAM    KLMASI      KLMASA  |    0     KLMALMA  )
```

(The exact layout and its comments are in the header, right above
`FillBlockMatrices`.) On the first call (and after every `Clear()`)
`AllocateBlocks()` sizes the sparse blocks and the two dense-shaped operators;
subsequent calls (`FillBlockMatrices(false, ...)`) only refill the values.
The actual picking of the entries is delegated to the core
`CsrBlockExtractionUtility` (`kratos/utilities/csr_block_extraction_utility.h`):
all marked blocks are obtained with one counting + one filling pass over the
original CSR storage, parallelized over the rows.

The condensation itself (thesis eqs. 4.38–4.39):

- $\mathbf{P} = \mathbf{K}_{M\,LM_A}\,\mathbf{D}^{-1}$ and
  $\mathbf{C} = \mathbf{K}_{LM_A LM_A}\,\mathbf{D}^{-1}$;
- the condensed displacement matrix `mKDispModified` is assembled as the
  displacement block with
  - **master rows** corrected by $-\mathbf{P}\,[\mathbf{K}_{S_A\,\cdot}]$, and
  - **active-slave rows** replaced by
    $\mathbf{K}_{LM_A\,\cdot} - \mathbf{C}\,[\mathbf{K}_{S_A\,\cdot}]$,
  followed by a symmetry restoration of the structural block
  (`EnsureStructuralSymmetryMatrix`).
- `mKLMAModified` / `mKLMIModified` store the (diagonal-shaped) recovery
  operators for the active / inactive multipliers.

Because the active set can change between Newton iterations, sizes may change:
the sparse matrices are re-`Create`d whenever the pattern changes, otherwise
values are overwritten in place.

### Validity of the dual condensation

If `check_dual_lm_condensation` is on, every fill checks the active-LM block
$\mathbf{K}_{S_A LM_A}$:

- **zero rows** (below `dual_lm_zero_row_tolerance`) — a degenerate cut;
- **off-node couplings**: for a valid dual construction each multiplier row
  must couple, up to round-off, only to the DoFs of *its own* slave node. The
  worst ratio of off-node coupling to row scale in the block is compared with
  `dual_lm_off_node_tolerance`; if any row fails, a warning reports the number
  of offending rows and the worst ratio, `DUAL_LM_IS_VALID` is cleared, and
  `Solve()` returns **`false`** immediately after initialization — without
  touching the solution vector. A `FallbackLinearSolver` wrapping this solver
  then re-solves the **full** system. Typical root cause: a distorted mortar
  cut for which dual shape functions cannot be built.

### Solution phase — PerformSolutionStep

With the condensed pieces in place, one solve iteration is:

1. `GetUPart(rB, mResidualDisp)` — extract the displacement part of the RHS
   into the reduced numbering;
2. `mpSolverDispBlock->Solve(mKDispModified, mDisp, mResidualDisp)` — the
   inner solver runs its **complete pipeline exactly once** (see the contract
   section);
3. `SetUPart(rX, mDisp)` — write $\Delta\mathbf{u}$ back into the full
   solution vector;
4. multiplier recovery (thesis eq. 4.40): the multiplier residual parts are
   extracted (`GetLMAPart` / `GetLMIPart`) and the increments are obtained by
   applying the precomputed operators,
   $\Delta\boldsymbol{\lambda}_A = \mathrm{mKLMAModified}\,\mathbf{r}_{LM_A}$,
   $\Delta\boldsymbol{\lambda}_I = \mathrm{mKLMIModified}\,\mathbf{r}_{LM_I}$,
   then written back with `SetLMAPart` / `SetLMIPart`.

The overall return is `disp_solved && DUAL_LM_IS_VALID`. The strategy then
consumes `rX` as it normally does — no changes are required anywhere else in
the solver machinery: **the full solution is recovered here, and the usual
database update proceeds in the strategy**.

### Life cycle and state

- `ProvideAdditionalData` → (re)build everything for the current active set:
  tags → blocks → reduced DoFs → inner-solver provision.
- `Solve` → `Initialize` (once) → `InitializeSolutionStep` (refill blocks
  from the fresh `A`) → optional early `false` (invalid condensation) →
  `PerformSolutionStep` → `FinalizeSolutionStep`.
- Note that `MixedULMLinearSolver::Solve` **does not** end with `Clear()`
  (it overrides the base implementation): block sizes, operators and indexing
  persist between solves as long as the active set pattern allows. `Clear()`
  (called e.g. by the fallback machinery) frees the DoF copies, clears the
  blocks and resets all flags, requiring a full re-allocation afterwards.
- The state flags are `BLOCKS_ARE_ALLOCATED`, `IS_INITIALIZED` and
  `DUAL_LM_IS_VALID`.

### Contract with the inner block solver

This is the interface that any solver used as inner displacement-block solver
must satisfy — and the reason for a couple of explicit rules:

- The inner solver sees **only the condensed system**: matrix, RHS and
  unknown vector of size `n_disp`, and the renumbered `mDisplacementDofs`.
  It must never be handed the full `A`, `X`, `B` together with the reduced
  DoF set (and it never is, after the fix described in the companion PR).
- The inner solver is driven by **exactly one** call to its full `Solve()`
  pipeline per `MixedULMLinearSolver` solve. `MixedULM` deliberately does
  *not* forward `InitializeSolutionStep`/`FinalizeSolutionStep` — doing so
  initialized stateful wrappers twice per iteration (for a
  `RigidBodyModePinningSolver` this pinned the rigid modes against a
  soon-overwritten RHS and then re-derived the modes from an already-pinned
  matrix; for direct solvers it also factorized twice).
- Since the base `LinearSolver::Solve` ends with `Clear()`, the inner solver
  is **re-provided on every iteration** (step 1 of `ProvideAdditionalData`).
  Inner solvers with physical-data kernels (rigid-body modes, smoothed
  aggregation, …) must therefore be able to rebuild cheaply each iteration —
  which they are.
- `ProvideAdditionalData` is forwarded to the inner solver when
  `AdditionalPhysicalDataIsNeeded()`; iterative inner solvers are
  fully supported (`mDisp` doubles as the initial guess).

### Interaction with FallbackLinearSolver

The Python layer always wraps the mixed solver (unless
`fallback_if_dual_lm_not_valid = false`) in
`FallbackLinearSolver([mixed, fresh_copy_of_user_solver], {reset_solver_each_try: true})`:

- On each Newton iteration the builder-and-solver provides data to the
  *current* solver. With `reset_solver_each_try` the full system is retried
  from the mixed solver on every new solve, so both branches receive their
  (self-consistent) data via the fallback's re-provision on switch.
- If the condensation is invalid, the mixed solver fails **after**
  initialization and without touching `X`; the fallback then switches to the
  fresh solver instance, which solves the full saddle-point system with the
  user's own settings. The two branches never run on the same iteration.

## Limitations and common pitfalls

- **Formulation scope**: only vector-multiplier mortar types
  (`ALMContactFrictional*`, `ALMContactFrictionlessComponents`) — with other
  types the plain user solver is used and nothing is condensed.
- **Active-set churn**: `reform_dofs_at_each_step` and `clear_storage` are
  forced to `true`; the DoF renumbering of the condensed system is rebuilt on
  every `ProvideAdditionalData`, which is the intended (and safe) behaviour.
- **Distorted mortar cuts**: if you see repeated
  `MixedULMLinearSolver: The dual LM condensation is not valid ...` warnings,
  the fallback path is running; the results remain correct but you lose the
  benefit of condensation. Tightening `dual_lm_off_node_tolerance` *upwards*
  is rarely the right cure — improving the mesh/cut geometry is.
- **Inner-solver settings**: tune the *inner* solver's parameters in
  `linear_solver_settings`; the mixed solver's own `tolerance` /
  `max_iteration_number` are only stored for interface compatibility.
- **Third-party inner solvers** must obey the [contract](#contract-with-the-inner-block-solver):
  always treat `(matrix, DoFSet)` as one consistent system, and expect a full
  `Solve` pipeline (hence a possible internal `Clear`) per iteration.

## Where things are

| Item | Location |
|---|---|
| Solver (header-only) | `applications/ContactStructuralMechanicsApplication/custom_linear_solvers/mixedulm_linear_solver.h` |
| Condensation notes (thesis eqs.) | `applications/ContactStructuralMechanicsApplication/custom_linear_solvers/README.md` |
| pybind11 registration | `applications/ContactStructuralMechanicsApplication/custom_python/add_custom_linear_solvers_to_python.cpp` |
| Python wiring (fallback chain, defaults) | `KratosMultiphysics/ContactStructuralMechanicsApplication/auxiliary_methods_solvers.py` |
| C++ tests | `applications/ContactStructuralMechanicsApplication/tests/cpp_tests/linear_solvers/test_mixedulm_linear_solver.cpp` |
| Fallback wrapper | `kratos/linear_solvers/fallback_linear_solver.h` |
| Example inner wrapper with physical-data kernel | `kratos/linear_solvers/rigid_body_mode_pinning_solver.h` |