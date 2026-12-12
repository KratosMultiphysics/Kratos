# Prestress tests

Test cases for prestressed structural elements, run by `../test_prestress.py`.

There are variants for trusses and beams respectively. Each variant consists of two structural elements in series, fixed at both ends. The first element is prestressed in the first stage.

> _**Note: the prestress is applied using the 'set initial state process' and not by using the TRUSS_PRESTRESS_PK2/BEAM_PRESTRESS_PK2 material parameters. Using these material parameters leads to issues in multistage geomechanical calculations, so it is advised to always use the initial state to prestress elements in a geomechanical computation.**_

1. **Prestress stage**: the first element is prestressed.
2. **No change stage**: nothing changes, so the results must stay the same.
3. **Extension stage**: the structure is extended, which changes the displacements and axial force.

## Setup
The test describes a structure with a length of 2m, consisting of 3 equidistant nodes (0.0, 1.0, 2.0) and 2 elements of 1m each (`TrussA` between nodes 1 and 2, `TrussB` between nodes 2 and 3, or the `beam` equivalents). The displacement in the y-direction of all nodes is fixed in all stages. The prestress is applied to the first element using the `set_initial_state_process`, and the `ApplyFinalStressesOfPreviousStageToInitialState` process carries the internal forces over to the next stages. A schematic representation of the problem is shown below:

```text
=== Stages 1 and 2 ===

x---------o---------x
1  TrussA 2  TrussB 3
(prestressed)

=== Stage 3 ===

x---------o---------x -> (node 3 is displaced 1m in the positive x-direction)
```

Both elements are described using:
-   Young's modulus equal to 1.0 N/m2
-   A cross area of 1.0 m2 (and a second moment of area of 1.0 m4 for the beams)
-   The `TrussConstitutiveLaw` for the trusses and the `TimoshenkoBeamElasticConstitutiveLaw` for the beams

The following stages can be distinguished:
- Stage 1: Both end nodes are fixed in the x-direction and `TrussA` is prestressed with a stress of 1.0 N/m2. Since the ends are fixed, the elements balance the prestress: `TrussA` contracts and `TrussB` is stretched, so the middle node moves in the negative x-direction.
- Stage 2: Nothing changes. Since the internal forces in stage 1 area already in equilibrium and the `ApplyFinalStressesOfPreviousStageToInitialState` process transfers the stresses, the stage displacement is expected to be 0.0.
- Stage 3: The left node stays fixed and the right node is displaced 1m in the positive x-direction.

## Assertions
In stage 1, both elements have the same stiffness, so the middle node moves -0.5m and the axial force in both elements is expected to be 0.5N.

In stage 2, the stage displacement is expected to be 0.0 for all nodes, while the total displacement and the axial force (0.5N) are the same as in stage 1.

In stage 3, the stage displacement of the right node is 1m and, since both elements have the same stiffness, that of the middle node is 0.5m. The total displacement of the middle node is therefore 0.0m, and that of the right node is 1.0m. The axial force in both elements is expected to be 1.0N.

The `DISPLACEMENT` and `TOTAL_DISPLACEMENT` of the nodes and the `AXIAL_FORCE` at the integration points of both elements are asserted for both element types.
