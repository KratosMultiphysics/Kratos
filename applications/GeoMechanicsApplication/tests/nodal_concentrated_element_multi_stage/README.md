# Staged analysis with a nodal concentrated element

This test checks whether a `NodalConcentratedElement2D1N` (a spring from the StructuralMechanicsApplication) keeps its internal force in a staged analysis. In the GeoMechanicsApplication, `DISPLACEMENT` is the displacement with respect to the start of the stage. Elements with a constitutive law keep their stresses between stages through the `ApplyFinalStressesOfPreviousStageToInitialState` process. The spring is described by the `LinearNodalSpringConstitutiveLaw`, for which the displacement is the "strain" and the spring force is the "stress". Therefore, the same process sets the force of the spring at the end of the previous stage as the initial stress of its constitutive law, such that the spring keeps its force in the next stage, which starts with a zero `DISPLACEMENT`.

## Setup

The model consists of two nodes at x = 0.0 m and x = 1.0 m:
- A `LinearTrussElement2D2N` connects node 1 and node 2. The truss is described by the `TrussConstitutiveLaw` with a Young's modulus of 1.0e10 N/m2 and a cross area of 1.0 m2.
- A `NodalConcentratedElement2D1N` is attached to node 2. The spring is described by the `LinearNodalSpringConstitutiveLaw` with a `NODAL_DISPLACEMENT_STIFFNESS` of 1.0e10 N/m in the x-direction.
- The displacement of node 1 is fixed in all directions.
- The water pressure is fixed to 0 at both nodes.
- A point load is applied to node 2 in the x-direction.

The truss and the spring act in parallel, so each of them takes half of the load. In stages 2-4, the `ApplyFinalStressesOfPreviousStageToInitialState` process is applied to both the truss and the spring.

The following stages are analyzed:
- Stage 1: A point load of 1.0e8 N is applied to node 2 in the negative x-direction.
- Stage 2: The load is unchanged.
- Stage 3: The load is doubled to 2.0e8 N.
- Stage 4: The load is removed.

## Assertions

In stage 1, the displacement of node 2 is

$$u = \frac{F}{EA/L + k}$$

, where $F$ is the applied force, $E$ is Young's modulus, $A$ is the cross area, $L$ is the length of the truss and $k$ is the stiffness of the spring.

When both the truss and the spring keep their internal force from the end of the previous stage, the expected displacement of node 2 is:

| Stage | `DISPLACEMENT_X` | `TOTAL_DISPLACEMENT_X` |
|-------|------------------|------------------------|
| 1     | $u$              | $u$                    |
| 2     | $0$              | $u$                    |
| 3     | $u$              | $2u$                   |
| 4     | $-2u$            | $0$                    |
