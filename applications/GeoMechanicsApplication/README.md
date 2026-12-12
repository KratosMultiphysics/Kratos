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

### Residual convergence with master-slave constraints

See [residual convergence with master-slave constraints](custom_utilities/README.md#residual-convergence-with-master-slave-constraints)
for the strategy-dependent handling of master and slave residuals.

### Reading analysis results in Python

The installed GeoMechanics package includes `result_utilities`. For example, to read
water pressure at node 5 from a GiD ASCII results file at time 1.0:

```python
from KratosMultiphysics.GeoMechanicsApplication import result_utilities

pressures = result_utilities.get_nodal_variable_from_ascii("analysis.post.res", "WATER_PRESSURE")
print(pressures[1.0][5])
```

For a completed `GeoMechanicsAnalysis` named `simulation`, use
`result_utilities.get_water_pressure(simulation)` for current nodal values or
`result_utilities.get_cauchy_stress_tensor(simulation)` for integration point values
grouped by element. These functions use the first output process's model part and
follow its node or element order.

For CSV files, `get_values_from_csv_as_vectors("stress.csv", ["element_id", "ip_index"], ["xx", "yy"])`
returns a dictionary keyed by `(element_id, ip_index)` with values in `[xx, yy]` order.
A single key column yields integer keys. For parsed JSON output,
`get_nodal_values_from_json_output(data, "AXIAL_FORCE", [7, 3], index=0)` returns
the first recorded values in the requested node order.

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


