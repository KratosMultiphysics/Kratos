---
title: Pressure and deformation on one surface
keywords: MDPA, pressure, design surface
tags: [Pressure-and-deformation-on-one-surface.md]
sidebar: structural_mechanics_application
summary: Apply pressure to a channel wall and select the same wall for shape optimization.
---

## Define the wall in the MDPA file

Give each triangle two condition IDs and reuse its nodes in the same order.
In `channel.mdpa`, condition `1` carries the pressure and condition `2` marks the
surface that the shape optimizer can deform. Each condition row lists the condition
ID, the property ID (`0`) and the node IDs (`1 2 3`).

```text
Begin Properties 0
End Properties

Begin Nodes
    1  0.0  0.0  0.0
    2  1.0  0.0  0.0
    3  0.0  1.0  0.0
End Nodes

Begin Conditions SurfaceLoadCondition3D3N
    1  0  1 2 3
End Conditions

Begin Conditions SurfaceCondition3D3N
    2  0  1 2 3
End Conditions

Begin SubModelPart Pressure
    Begin SubModelPartNodes
        1 2 3
    End SubModelPartNodes
    Begin SubModelPartConditions
        1
    End SubModelPartConditions
End SubModelPart

Begin SubModelPart Deformation
    Begin SubModelPartNodes
        1 2 3
    End SubModelPartNodes
    Begin SubModelPartConditions
        2
    End SubModelPartConditions
End SubModelPart
```

## Select the design surface

Load the Structural Mechanics and Shape Optimization applications before reading the mesh.
In `optimization_settings.model_settings`, give the design surface name relative to the
root model part `Structure`.

```json
{
    "model_part_name": "Structure",
    "model_import_settings": {
        "input_type": "mdpa",
        "input_filename": "channel"
    },
    "design_surface_sub_model_part_name": "Deformation"
}
```

When the optimizer computes design surface normals, it uses only condition `2`.
Selecting the design surface does not prescribe a displacement.

If the optimizer imports the mesh, set
`solver_settings.model_part_name` to `Structure` and
`solver_settings.model_import_settings.input_type` to `use_input_model_part` in the structural analysis.

## Apply pressure to the wall

Add this entry to `processes.loads_process_list` in the structural analysis parameters.
The process takes the full name of the pressure submodel part.

```json
{
    "python_module": "assign_scalar_variable_to_conditions_process",
    "kratos_module": "KratosMultiphysics",
    "process_name": "AssignScalarVariableToConditionsProcess",
    "Parameters": {
        "model_part_name": "Structure.Pressure",
        "variable_name": "PRESSURE",
        "value": 1000.0
    }
}
```

The process stores `PRESSURE` only on condition `1`. Values assigned to the shared nodes
would be visible in both submodel parts.

The triangle has area `0.5`, so the resultant force is `1000 × 0.5 = 500`.
With this node order the force points in the positive z direction. Orient each
face so that internal pressure pushes from the channel into the wall.

These snippets describe the boundary only. For a complete analysis with a point load,
see the [shell shape optimization example](https://github.com/KratosMultiphysics/Kratos/tree/master/applications/ShapeOptimizationApplication/tests/opt_process_shell_test).
