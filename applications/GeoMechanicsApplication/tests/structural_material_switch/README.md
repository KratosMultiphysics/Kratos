# Structural material switch tests

Test cases for switching the material properties of structural elements between stages, run by `../test_structural_material_switch.py`.

Each variant consists of two truss elements in series, fixed at both ends. The first element (`TrussA`) is prestressed in the first stage. The material properties are then changed in the later stages, while the stresses are carried over from the previous stage.

1. **Prestress stage**: `TrussA` is prestressed.
2. **No change stage**: the material properties are switched, but the loading does not change, so the displacements must stay the same.
3. **Extension stage**: the structure is extended, which changes the displacements and axial force based on the switched material properties.

There are two variants:
- `two_truss_prestress`: the cross area of both trusses is reduced from 1.0 m2 to 0.25 m2 in stage 2 (and kept in stage 3).
- `two_truss_young_modulus_change`: Young's modulus of both trusses is reduced from 1.0 N/m2 to 0.25 N/m2 in stage 2 (and kept in stage 3).

The `two_beam_prestress` directory is not used by this test.

## Setup
The test describes a structure with a length of 2m, consisting of 3 equidistant nodes (0.0, 1.0, 2.0) and 2 elements of 1m each (`TrussA` between nodes 1 and 2, `TrussB` between nodes 2 and 3). The displacement in the y-direction of all nodes is fixed in all stages. The prestress is applied to `TrussA` in stage 1 using the `set_initial_state_process`, and the `ApplyFinalStressesOfPreviousStageToInitialState` process carries the stresses over to the next stages. A schematic representation of the problem is shown below:

```text
=== Stages 1 and 2 ===

x---------o---------x
1  TrussA 2  TrussB 3
(prestressed)

=== Stage 3 ===

x---------o---------x -> (node 3 is displaced 1m in the positive x-direction)
```

Both elements use the `TrussConstitutiveLaw`. Each stage has its own material file (`MaterialParameters_stage<N>.json`). In stage 1, both elements have a Young's modulus of 1.0 N/m2 and a cross area of 1.0 m2. The switched values are listed above per variant.

The following stages can be distinguished:
- Stage 1: Both end nodes are fixed in the x-direction and `TrussA` is prestressed with a stress of 1.0 N/m2. Since the ends are fixed, the elements balance the prestress: `TrussA` contracts and `TrussB` is stretched, so the middle node moves in the negative x-direction.
- Stage 2: The material properties are switched. Due to the `ApplyFinalStressesOfPreviousStageToInitialState` process, the stage displacement is expected to be 0.0, since the stresses are already in equilibrium.
- Stage 3: The left node stays fixed and the right node is displaced 1m in the positive x-direction.

## Assertions
In stage 1, both elements have the same stiffness, so the middle node moves -0.5m and the axial force in both elements is expected to be 0.5N.

In stage 2, the stage displacement is expected to be 0.0 for all nodes, and the total displacement is the same as in stage 1. The axial force depends on the variant:
- `two_truss_prestress`: the stress is unchanged, but the cross area is 0.25 m2, so the axial force is 0.125N.
- `two_truss_young_modulus_change`: the stress and cross area are unchanged, so the axial force remains 0.5N.

In stage 3, the stage displacement of the right node is 1m and, since both elements have the same stiffness, that of the middle node is 0.5m. The total displacement of the middle node is therefore 0.0m, and that of the right node is 1.0m. The axial force is the stage 2 value plus the increment due to the extension (0.5m times the switched stiffness EA of 0.25N), so:
- `two_truss_prestress`: 0.25N in both elements.
- `two_truss_young_modulus_change`: 0.625N in both elements.

The `DISPLACEMENT` and `TOTAL_DISPLACEMENT` of the nodes and the `AXIAL_FORCE` at the integration points of both elements are asserted.
