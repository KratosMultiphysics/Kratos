## Geo-Mechanics Application

The Geo-Mechanics Application contains features needed for common geotechnical/geomechanical applications within Kratos Multiphysics.

### Features:
- K<sub>0</sub> procedure, Quasi-static, dynamic

- Staged analysis

- Automatic time stepping

- 2D (plane strain and axisymmetric) and 3D UPw small displacement element for saturated and partially saturated porous media (with
equal order interpolation, unstable under incompressible-undrained
conditions)

- 2D (plane strain and axisymmetric) and 3D  Stable UPw small displacement element for saturated and partially saturated porous media
(with higher order interpolation for displacements)

- 2D (plane strain and axisymmetric) and 3D FIC-Stabilized UPw small displacement element for saturated and partially saturated porous media
(with equal order interpolation for displacements)

- UPw Quasi-zero-thickness interface elements for defining cracks and
joints under saturated and partially saturated conditions

- UPw Updated-Lagrangian element for saturated and partially saturated porous media (with
equal order interpolation, unstable under incompressible-undrained
conditions)

- Stable UPw Updated-Lagrangian element for saturated and partially saturated porous media
(with higher order interpolation for displacements)

- 2D and 3D truss and cable elements

- 2D curved beam elemens with 3 nodes

- 1D, 2D and 3D steady-state and transient groundwater flow elements

- Loading User Defined Soil Models (UDSM) dll/so, written in PLAXIS forrmat

- Loading User Materials (UMAT) dll/so, written in ABAQUS forrmat

### VTK output for multiple soil layers

In a Python analysis, list the soil submodel parts under `solver_settings` using
names relative to the main model part. Keep interfaces and structural parts in
the computing domain. For example, the following entries in `ProjectParameters.json`
write both soil layers to one VTK file per output step.

```json
{
    "solver_settings": {
        "model_part_name": "PorousDomain",
        "problem_domain_sub_model_part_list": ["Clay", "Sand", "Interface"],
        "soil_domain_sub_model_part_list": ["Clay", "Sand"]
    },
    "output_processes": {
        "vtk_output": [{
            "python_module": "vtk_output_process",
            "kratos_module": "KratosMultiphysics",
            "process_name": "VtkOutputProcess",
            "Parameters": {
                "model_part_name": "PorousDomain.aggregate_soil",
                "nodal_solution_step_data_variables": ["DISPLACEMENT", "WATER_PRESSURE"],
                "gauss_point_variables_in_elements": ["CAUCHY_STRESS_VECTOR"]
            }
        }]
    }
}
```

Each stage with a nonempty list builds or updates `aggregate_soil` before output
processes are created. It references each selected node and element once, excludes
interface elements and leaves the original parts intact. Reserve `aggregate_soil`
for this output part. Omitting the list or leaving it empty makes no changes.

### Residual convergence with master-slave constraints

See [residual convergence with master-slave constraints](custom_utilities/README.md#residual-convergence-with-master-slave-constraints)
for the strategy-dependent handling of master and slave residuals.

### How to compile Geo-Mechanics Application

Make sure that the following lines are properly set in the configuration file:

#### Windows:
~~~
CALL :add_app %KRATOS_APP_DIR%\LinearSolversApplication;
CALL :add_app %KRATOS_APP_DIR%\StructuralMechanicsApplication;
CALL :add_app %KRATOS_APP_DIR%\GeoMechanicsApplication;
~~~

#### Linux:
~~~
add_app ${KRATOS_APP_DIR}/LinearSolversApplication;
add_app ${KRATOS_APP_DIR}/StructuralMechanicsApplication;
add_app ${KRATOS_APP_DIR}/GeoMechanicsApplication;
~~~

#### Note: 
- MPI has not been tested and does not work.

- The UMAT/UDSM constitutive models are not included in this repository. Some practical constitutive models can be found at https://soilmodels.com for instance.


