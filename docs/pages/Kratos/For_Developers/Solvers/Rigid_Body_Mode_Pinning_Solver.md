---
title: Rigid Body Mode Pinning Solver
keywords: linear solver, rigid body modes, singular systems, pinning, nullspace
tags: [Rigid-Body-Mode-Pinning-Solver]
sidebar: kratos_for_developers
summary: Linear solver wrapper that removes the rigid body motions of unconstrained components from a singular system and returns the minimum-norm solution
---

The rigid body mode pinning solver is a wrapper around another linear solver. It is intended for systems that are singular only because some bodies (or groups of bodies) can move as rigid bodies: free-floating parts, parts that are only connected through contact or multi-point constraints, or frictionless contact that allows sliding or spinning. A standard direct solver fails on such systems. The wrapper detects the rigid motions, pins a minimal set of degrees of freedom (DOFs) to make the system regular, solves it with the wrapped solver, and then removes the rigid content from the solution so that the result is unique.

The solver is implemented in two places that share the same algorithm:

- `kratos/linear_solvers/rigid_body_mode_pinning_solver.h`: the current linear solver interface, registered in the factory as `"rigid_body_mode_pinning"`.
- `kratos/future/linear_solvers/rigid_body_mode_pinning_solver.h`: the future linear solver interface, exposed in Python as `KratosMultiphysics.Future.RigidBodyModePinningSolver`.

Both wrap `kratos/linear_solvers/rigid_body_mode_pinning_kernel.h`, which contains the algorithm.

---

## Usage

### Requirements

- The problem dimension must be set: `DOMAIN_SIZE` must be 2 or 3 in the `ProcessInfo` of the model part.
- The solver needs the additional data of the linear system: the model part and the DOF set. Builders that call `ProvideAdditionalData` do this automatically, which is the case for the block and elimination builders when the solver reports `AdditionalPhysicalDataIsNeeded() == True`.
- The system must be assembled with the nodal DOFs of the structural elements (`DISPLACEMENT_X/Y/Z`, `ROTATION_X/Y/Z`). Other DOFs, such as Lagrange multipliers, are not used to build the rigid body modes.
- The matrix must contain the diagonal entries of the pinned DOFs in its sparsity pattern. Otherwise the pinning cannot be enforced, and a warning is printed.
- Matrix-free linear operators are not supported.
- The solver modifies the matrix, the right-hand side and the initial guess in place. The system must be re-assembled before each new call to `InitializeSolutionStep`.

### Use in a Kratos analysis

Select the solver in the `linear_solver_settings` of the solution strategy, in the same way as any other linear solver:

```json
"linear_solver_settings" : {
    "solver_type"           : "rigid_body_mode_pinning",
    "inner_solver_settings" : {
        "solver_type" : "skyline_lu_factorization"
    },
    "residual_tolerance"    : 1.0e-8,
    "use_element_topology"  : true,
    "max_svd_candidates"    : 256,
    "echo_level"            : 0
}
```

`inner_solver_settings` is a complete linear solver definition. Any solver registered in the linear solver factory can be used there.

### Use from Python

The following shows the sequence used by the tests, with the current interface. The strategy does the same steps automatically:

```python
import KratosMultiphysics

# dof_set must hold the DOFs of the system, with consecutive equation ids
linear_solver = KratosMultiphysics.LinearSolverFactory().Create(
    KratosMultiphysics.Parameters("""{
        "solver_type"           : "rigid_body_mode_pinning",
        "inner_solver_settings" : {"solver_type" : "skyline_lu_factorization"},
        "residual_tolerance"    : 1.0e-8,
        "echo_level"            : 1
    }"""))

linear_solver.Initialize(A, x, b)
linear_solver.ProvideAdditionalData(A, x, b, dof_set, model_part)
linear_solver.InitializeSolutionStep(A, x, b)
converged = linear_solver.PerformSolutionStep(A, x, b)
```

The future interface accepts the same sequence with a linear system object:

```python
linear_system = KratosMultiphysics.Future.LinearSystem(A, b, x, model_part, dof_set, "name")
solver = KratosMultiphysics.Future.RigidBodyModePinningSolver(
    KratosMultiphysics.Parameters('{"residual_tolerance": 1.0e-8, "inner_solver_settings": {"solver_type": "skyline_lu_factorization"}}'))
solver.Initialize(linear_system)
solver.PrepareAdditionalData(linear_system)
solver.InitializeSolutionStep(linear_system)
converged = solver.PerformSolutionStep(linear_system)
```

### Settings

| Parameter | Default | Interfaces | Description |
|---|---|---|---|
| `inner_solver_settings` | `skyline_lu_factorization` | both | Settings of the linear solver that solves the pinned system. |
| `residual_tolerance` | `1.0e-8` | both | Relative tolerance used to decide whether a rigid motion exists. See [Detecting rigid body motions](#detecting-rigid-body-motions). |
| `use_element_topology` | `true` | both | If `true`, bodies are identified from the connectivity of the active elements. If `false`, or if the model part has no elements, bodies are identified from the nonzero pattern of the matrix. |
| `max_svd_candidates` | `256` | both | Upper bound on the number of columns used in the SVD of a coupled group of bodies. The memory actually used is also limited to 256 MB. See [Limits](#limits). |
| `echo_level` | `0` | both | `1` prints a summary of the detection and pinning at each solve. `2` also lists every pinned DOF with its node id. |

Only the parameters in this table are read. The legacy parameters of earlier versions (`tolerance`, `rank_tolerance`, `use_svd_detection`, and `rigid_body_tolerance` in the future interface) have been removed. Input that still contains them is rejected with an error.

---

## Algorithm

### Overview

At each solution step the solver performs the following steps:

1. **Rigid body modes.** For every DOF, compute its row of the rigid body mode matrix `Z`, using the current coordinates of its node.
2. **Components.** Partition the structure into bodies, defined as groups of nodes connected by active elements.
3. **Candidate subspaces.** For every body, build a basis of its rigid motions that are compatible with the Dirichlet conditions.
4. **Detection.** Decide which candidate motions produce no residual, that is, which motions are actual null modes of the system matrix. This is done in two stages: locally on each body, then jointly on groups of bodies that share rows of the matrix.
5. **Pinning.** Select a minimal set of DOFs that is sufficient to remove all the detected null modes, and enforce them in the matrix, right-hand side and initial guess.
6. **Solve and filter.** Solve the pinned system with the wrapped solver, then remove the rigid content of the solution.

Steps 1 to 3 depend only on the mesh, so they are computed when the additional data is provided. Steps 4 to 6 depend on the matrix, so they are computed at every solution step.

### Step 1: rigid body modes

For a structure with `M` rigid body modes, `M = 3` in 2D (two translations and one rotation) and `M = 6` in 3D (three translations and three rotations). For a node with coordinates `(x, y, z)`, measured from the centroid `(cx, cy, cz)` of the model part, the rows of `Z` are:

| DOF | 2D (`M = 3`) | 3D (`M = 6`) |
|---|---|---|
| `DISPLACEMENT_X` | `[1, 0, -y]` | `[1, 0, 0, 0, z, -y]` |
| `DISPLACEMENT_Y` | `[0, 1, x]` | `[0, 1, 0, -z, 0, x]` |
| `DISPLACEMENT_Z` | — | `[0, 0, 1, y, -x, 0]` |
| `ROTATION_X` | — | `[0, 0, 0, 1, 0, 0]` |
| `ROTATION_Y` | — | `[0, 0, 0, 0, 1, 0]` |
| `ROTATION_Z` | `[0, 0, 1]` | `[0, 0, 0, 0, 0, 1]` |

Other DOFs have zero rows. The centroid is used only to keep the rotational columns well scaled. Rotations about a different point produce the same set of rigid motions, so the choice of origin does not change the result.

The rows are built from the current node coordinates, so the modes match the configuration at which the system is linearized. This matters for geometrically nonlinear elements.

### Step 2: component detection

Bodies are identified with a union-find structure:

- **Element topology (default).** For every active element, all its nodes are merged into one set. Each set is a body. Nodes that are only connected through fixed (Dirichlet) DOFs, or that were condensed out of the system, are still mapped to their body, so that the Dirichlet reduction of step 3 is applied correctly.
- **Matrix graph (fallback).** Used when the model part has no elements, or when `use_element_topology` is `false`. Structural DOFs are merged if they belong to the same node, or if the matrix has a nonzero entry between them.

Only bodies that own at least one structural DOF in the system are kept. Contact conditions do not merge bodies: bodies in mortar, augmented Lagrangian or penalty contact stay separate, and contact only couples them through the matrix in step 4.

### Step 3: candidate subspaces and Dirichlet reduction

For each body `c`, let `Z_c` be the rows of `Z` of its free structural DOFs, and `G_c = Z_c^T Z_c` the `M × M` Gram matrix. Three details are relevant:

1. **Whitening.** The eigendecomposition of `G_c` gives an orthonormal basis `Q_c0` of the rigid motions of the body, scaled so that `Q_c0^T G_c Q_c0 = I`. Directions with eigenvalues below `1e-12` times the largest are dropped. For example, a body whose nodes lie on a line has no rotation about the axis of the line.
2. **Dirichlet reduction.** Let `F_c` be the rows of `Z` of the fixed structural DOFs of body `c`. The candidate motions that also move the fixed DOFs are not null modes of the constrained system. The solver keeps the subspace `Q_c = Q_c0 · ker(F_c Q_c0)`, computed with an SVD. A body fixed in all directions gets no candidates.
3. **Result.** Each body has a candidate basis `Q_c` with `k_c ≤ M` columns. The total number of candidates is `Σ k_c`. The whitened rows `Z_i Q_c` of all DOFs are stored, so that later steps do not need to recompute them.

Steps 1 to 3 are computed in `ProvideAdditionalData`. They are recomputed each time the builder provides the additional data, which the builders do before each solve.

### Step 4: detecting rigid body motions

Let `R = diag(Z_1, ..., Z_C)` be the block-diagonal placement of the per-body rigid-body matrices `Z_c` (rows of `Z` restricted to the free structural DOFs of body `c`). A candidate `z = Z_c Q_c β` on body `c` (or globally `z = R U β`) is a rigid body motion of the system if `A z = 0`, that is, if it produces no residual. Because the candidates are whitened, the solver checks the singular values of the matrices `W = A Z_c Q_c` and compares them with a threshold:

```
threshold = residual_tolerance × s_ref
s_ref     = median of the positive diagonal entries of the free structural DOFs of A
```

The median is used, instead of the mean or the maximum, so that large penalty or contact stiffnesses do not change the threshold. A singular value below the threshold means that the corresponding motion has a residual that is negligible compared with the stiffness of the system.

Detection is done in two stages.

**Stage 1: local detection on each body.** A single sparse pass over the nonzero entries of `A` assembles, for each body `c`, the rows of `W_c = A_(:,c) Z_c Q_c`. Only nonzero rows are stored. In the same pass, the solver records which bodies share at least one row of `A`. For each body, a small SVD of `W_c` (with at most `k_c ≤ 6` columns) gives:

- the singular vectors whose singular value is below the threshold. These motions have no residual on this body alone, so they are accepted immediately. This covers, for example, a detached body or a body that slides freely against a contact surface.
- the remaining singular vectors, which are kept for stage 2. If the body shares rows with another body, the threshold is made 10 times stricter for this body, so that borderline motions are not accepted before the joint check.

If a body shares no rows with another body that still has remaining motions, its local result is final.

**Stage 2: joint detection on coupled groups.** Bodies that still have remaining motions and share rows of `A` are grouped into clusters by union-find. Each cluster is tested as a whole:

- The matrix `W_cl` collects the rows of all the bodies of the cluster, restricted to the remaining motions. A combination of motions of several bodies can cancel the residual in the shared rows, which is why this test is needed. This happens, for example, with bodies tied by springs or multi-point constraints, or with a frictional stick between two bodies.
- The SVD of `W_cl` gives the combinations whose singular value is below the threshold. These are accepted as joint rigid motions.
- A singleton cluster, with a single body and no coupled neighbor, uses the local result from stage 1 directly.

### Optimization and cost

The detection has been designed so that most of the work is linear in the size of the system:

- Stage 1 touches each nonzero entry of `A` once. It stores only the rows that are affected by the candidates of each body, so the memory is proportional to the number of such rows times `M`, not to the number of bodies squared.
- Connectivity between bodies is recorded with a union-find structure, one entry per shared row. Sharing a row between `t` bodies costs `O(t)`, not the `O(t²)` that listing every pair would cost.
- Stage 1 uses only small SVDs (at most 6 columns each), so its cost is linear in the number of bodies. Stage 2 is needed only for coupled groups, and its cost is limited to the groups that still have remaining motions.
- The joint SVD of a cluster is dense. Its size is the number of rows of the cluster times the number of remaining motions of the cluster, and the number of columns is capped (see [Limits](#limits)).

With the default `max_svd_candidates = 256`, and at most 256 MB of workspace, the joint SVD of a cluster uses at most `min(256, 256 MB / (8 × number of rows of the cluster))` columns. For very large coupled groups, the number of columns is reduced, so that the workspace stays bounded. The columns that are kept are those with the smallest local singular values. The others are not tested, and they are counted as rejected.

### Step 5: pinning

Once the rigid motions `U` are known, the solver must make the system regular. For this it pins a minimal set of DOFs. The matrix `Z_eff = R U` has one row per DOF and one column per detected rigid motion. The greedy pivoted Gram-Schmidt procedure works as follows:

1. Among the free structural DOFs that are not yet pinned, pick the DOF whose row of `Z_eff` has the largest norm. Pin it. Rows whose norms agree within `1e-4` relative are tied, and the first one in canonical order (lowest coordinates `(X0, Y0, Z0)`, then lowest DOF slot `UX` to `RZ`) is pinned.
2. Remove its contribution from all the other rows, so that the remaining rows are orthogonal to the pinned one. The projection is applied twice to limit roundoff.
3. Repeat until the largest remaining row norm is below `1e-8` times the largest norm of the first step, or until as many DOFs have been pinned as there are rigid motions.

The row norm of `Z_eff` is the norm of the row of `R` projected on the span of `U`, so it does not change under a rotation of the basis `U` inside that span. The pinned DOFs therefore depend on the detected motions and not on the arbitrary orientation of their basis. The procedure picks `r` DOFs (the number of detected motions) whose rows form a nonsingular `r × r` submatrix of `Z_eff`.

This choice is what makes the pinned system regular: if a rigid motion `Z_eff β` has zero value at every pinned DOF, then `β = 0`, because the rows of the pinned DOFs are nonsingular. A system with pinned DOFs therefore has no remaining null mode, and its solution is unique. If the procedure finds fewer pins than motions, a warning is printed, because the pinned system may still be singular.

The pinning is applied in place, in a way that keeps the sparsity pattern:

- For each pinned DOF `i`, all off-diagonal entries of its row are set to zero, and its right-hand side and initial guess entries are set to zero. The diagonal entry is kept if it is greater than `1e-3 × s_ref`. Otherwise, it is replaced by `s_ref`. This keeps the scale of the equation `x_i = 0` consistent with the rest of the matrix.
- For each pinned DOF `j`, the entries `A_ij` of all other rows are set to zero. Since `x_j = 0`, these entries do not contribute to the solution, so the remaining equations are unchanged.

### Step 6: solve and filtering

The pinned system is solved by the wrapped solver. The solution `x_p` has zero value at the pinned DOFs, but it may still contain a rigid motion of the unpinned components.

All solutions of the original system have the form `x_0 + Z β`, where `x_0` is any particular solution and `Z` spans the detected rigid motions. The solver returns the one with minimal Euclidean norm, which is unique. It is obtained by projecting out the rigid motions:

```
x ← x − R U (Uᵀ Rᵀ x)
```

This is the orthogonal projection onto the complement of the rigid motions. It is correct because the columns of `Z_eff = R U` are orthonormal, so `Z_eff Z_effᵀ` is the orthogonal projector onto their span. The projection is computed in two passes over the DOFs, plus a product with the `C·M × r` matrix `U` (where `C` is the number of bodies). Fixed DOFs are not modified.

The result does not depend on which DOFs were pinned. The pinned solution and the projected solution differ by a rigid motion, and projecting removes exactly that difference. Filtering is applied only when the solve succeeds, and only if at least one motion was detected.

---

## Memory and runtime cost

Let `n` be the number of DOFs, `N_nz` the number of nonzeros of the matrix, `C` the number of bodies, `M` the number of rigid body modes (3 or 6), and `r` the number of detected motions, with `r ≤ M·C`.

| Stage | Runtime | Memory |
|---|---|---|
| Rigid body modes (step 1) | `O(n)` lookups of nodes | `n × M` values |
| Components (step 2) | `O(elements)` with union-find | `O(nodes)` |
| Candidate subspaces (step 3) | `O(n M²)` plus `C` small eigenproblems | `n × M` whitened rows |
| Diagonal scales (step 4) | `O(N_nz + n)` | `O(n)` |
| Stage 1 (local detection) | `O(N_nz · M)` plus `C` SVDs of size `mc × k_c` | rows touched by the candidates, at most `n × M` |
| Stage 2 (joint detection) | dense SVD of each cluster | at most 256 MB, bounded by `max_svd_candidates` |
| Pinning (step 5) | `O(n · r²)` | `n × r` dense matrix, built at every step |
| Pinning in place (step 5) | `O(N_nz)` | none |
| Filtering (step 6) | `O(n M + C M r)` | `C · M × r` matrix `U` |

The step that grows fastest is the greedy pinning. It works with a dense `n × r` matrix, built at each solution step. Its cost is `O(n r²)`. For a system with many floating bodies, `r` can be several times the number of bodies, and this term then dominates the cost of the solver.

---

## Limits

- **Dense greedy pinning.** The `n × r` matrix of step 5 grows with the number of detected motions. This is the main cost for large systems with many free bodies.
- **Capped joint detection.** For very large coupled clusters, only the most nearly-null candidates are tested. If the cap is reached, a true rigid motion can be rejected. The system is then left singular in that direction, and the solver does not report it, because the warning of step 5 compares the pins with the accepted motions only. Raising `max_svd_candidates` cannot exceed the 256 MB workspace bound. Check the rejected count printed with `echo_level` set to 1.
- **Sensitivity to the tolerance.** A large `residual_tolerance` accepts nearly-zero motions that are not exact rigid motions, which changes the solution. A very small value can miss true motions, which leaves the system singular.
- **Euclidean minimal norm.** The filtered solution has minimal Euclidean norm of the DOF vector, not minimal energy or minimal mass-weighted norm. The units of translational and rotational DOFs are therefore mixed.
- **Diagonal entries.** The pinned DOFs must have diagonal entries in the sparsity pattern of the matrix. Otherwise they cannot be enforced, and a warning is printed.
- **Body identification.** Bodies are identified from the elements. Contact is not used to merge bodies, so rigid motions that exist only through contact are detected by the joint test of stage 2, not by the partition.

---

## Source files

- `kratos/linear_solvers/rigid_body_mode_pinning_kernel.h`: the algorithm, in the class `RigidBodyModePinningKernel`.
- `kratos/linear_solvers/rigid_body_mode_pinning_solver.h`: the current linear solver interface, in the class `RigidBodyModePinningSolver`.
- `kratos/future/linear_solvers/rigid_body_mode_pinning_solver.h`: the future linear solver interface.
- `kratos/future/tests/test_rigid_body_mode_pinning.py`: Python tests, including a free-floating body example and a block system.
- `kratos/future/tests/cpp_tests/test_future_linear_solvers.cpp`: C++ tests of the parameters of the future interface.
