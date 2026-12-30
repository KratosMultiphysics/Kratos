---
title: Reusing a Skyline LU factorization
keywords: linear solver, Skyline LU, multiple right-hand sides
tags: [Skyline-LU-Factorization-Solver]
sidebar: kratos_for_developers
summary: Solve two load cases with the same stiffness matrix and a single LU factorization.
---

When only the load vector changes between solves of `A x = b`, keep the same
[`SkylineLUFactorizationSolver`](https://github.com/KratosMultiphysics/Kratos/blob/master/kratos/linear_solvers/skyline_lu_factorization_solver.h)
instance and reuse its LU factors. There is no need to form the inverse of `A`.
Even if you assemble `A` only once, each call to `Solve(A, x, b)` factorizes
the matrix and releases the factors before returning.

## Two right-hand sides in Python

Call `InitializeSolutionStep` once to factorize `A`. Each call to
`PerformSolutionStep` uses the stored factors for forward and backward
substitution. Call `FinalizeSolutionStep` after the last solve to release them.

```python
import KratosMultiphysics as KM

A = KM.CompressedMatrix(2, 2)
A[0, 0], A[0, 1] = 2.0, -1.0
A[1, 0], A[1, 1] = -1.0, 2.0
A.Compress()

b1 = KM.Vector([1.0, 0.0])
b2 = KM.Vector([0.0, 1.0])
x1 = KM.Vector(2)
x2 = KM.Vector(2)

solver = KM.SkylineLUFactorizationSolver()
solver.InitializeSolutionStep(A, x1, b1)
solver.PerformSolutionStep(A, x1, b1)
solver.PerformSolutionStep(A, x2, b2)
solver.FinalizeSolutionStep(A, x2, b2)

print(list(x1))  # [2/3, 1/3] to floating-point precision
print(list(x2))  # [1/3, 2/3] to floating-point precision
```

## When to refactorize

`PerformSolutionStep` does not check whether `A` has changed. If any coefficient
changes, even with the same sparsity pattern, finalize the old system and call
`InitializeSolutionStep` with the updated matrix before solving again. Do the
same if the matrix size, sparsity pattern or equation ordering changes.
