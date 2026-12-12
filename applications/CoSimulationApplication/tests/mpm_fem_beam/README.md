# MPM–FEM beam with penalty coupling

A 2D cantilever bends under its own weight. The finite element (FEM) model
runs from the fixed end at `x = 0` to `x = 4`. The material point (MPM) model
continues to the free end at `x = 8`. At their shared interface, FEM supplies
the motion and MPM returns the force.

## Run the example

Use a Python environment with NumPy and a Kratos build that includes
`CoSimulationApplication`, `StructuralMechanicsApplication`, `MPMApplication`,
`MappingApplication`, `LinearSolversApplication` and `ConstitutiveLawsApplication`.
Both participants use `LinearSolversApplication.sparse_qr`.

Start at the repository root. The [validation test](../co_simulation_test_factory.py)
reads its inputs relative to the CoSimulation tests directory.

```bash
cd applications/CoSimulationApplication/tests
python3 -m unittest -v co_simulation_test_factory.TestCoSimulationCases.test_MPM_FEM_beam_penalty
```

If the test reports `skipped`, check that all six applications are available.
You can also run the analysis directly from the same directory.

```bash
python3 -m KratosMultiphysics.CoSimulationApplication.co_simulation_analysis mpm_fem_beam/cosim_mpm_fem_beam_parameters.json
```

## Follow the coupling

In [cosim_mpm_fem_beam_parameters.json](cosim_mpm_fem_beam_parameters.json),
`solver_settings.solvers` selects the wrappers and `solver_settings.coupling_sequence`
sets their execution order. The FEM solver is `Static`. The MPM solver uses
[`Quasi-static`](../../../MPMApplication/python_scripts/mpm_quasi_static_solver.py)
to compute interface reactions during each nonlinear iteration without adding inertia.

| Participant | Solver and settings | Mesh and material |
| --- | --- | --- |
| `structure` (FEM) | [Structural mechanics wrapper](../../python_scripts/solver_wrappers/kratos/structural_mechanics_wrapper.py) and [ProjectParametersFEM.json](ProjectParametersFEM.json) | [structure.mdpa](structure.mdpa) and [StructuralMaterials.json](StructuralMaterials.json) |
| `particle` (MPM) | [MPM Dirichlet wrapper](../../python_scripts/solver_wrappers/kratos/mpm_dirichlet_wrapper.py) and [ProjectParametersMPM.json](ProjectParametersMPM.json) | [particle_Body.mdpa](particle_Body.mdpa), [particle_Grid.mdpa](particle_Grid.mdpa) and [ParticleMaterials.json](ParticleMaterials.json) |

The [MPM interface process](../../../MPMApplication/python_scripts/apply_mpm_coupling_interface_dirichlet_condition_process.py)
marks `Background_Grid.INTERFACE_coupling_to_fem` and creates coupling nodes for
the conditions in `MPM_Material.INTERFACE_coupling_to_fem`. Each of the ten line
conditions uses five Gauss points. The process imposes displacement by the
penalty method with coefficient `9e8`.

The [strong Gauss–Seidel solver](../../python_scripts/coupled_solvers/gauss_seidel_strong.py) repeats these steps.

1. Solve `structure` with the current interface load.
2. Map `disp` (`DISPLACEMENT`) and the freshly computed `normals` (`NORMAL`) from
   `Structure.INTERFACE_normal_vector_calculator` to `MPM_Coupling_Dirichlet_Interface`
   with the `nearest_element` mapper. Only the normals change sign (`swap_sign`).
3. Solve `particle` with the displacement increment imposed by the MPM wrapper.
   The transpose of the same mapping (`use_transpose`) transfers
   `load` from MPM `CONTACT_FORCE` to FEM `POINT_LOAD`.
4. Check the change in `structure.disp` against the absolute and relative
   tolerances (both `1e-5`). If neither is met, MVQN updates `structure.load`
   for the next iteration. The limit is 20 iterations.

## Check the result

Both solvers take one step of size `1.1` from time zero, passing the end
time of `1.0`. At `t = 1.1` the test checks nodal [FEM displacements](cosim_mpm_fem_beam_structure_results.json)
(`DISPLACEMENT`) and [material point displacements](cosim_mpm_fem_beam_particle_results.json)
(`MP_DISPLACEMENT`) with an absolute tolerance of `5e-3`.

The test also checks that the vertical `POINT_LOAD` values on the FEM interface
sum to the weight of the MPM half acting downward. The expected force is
`−4 × 1 × 1 × 1000 × 9.81 = −39,240 N`. The JSON files store only displacements.

The MPM reference comes from the independent [full-beam FEM solution](../../../MPMApplication/tests/beam_tests/hyperelastic_cantilever_beam/self_weight_load_2D_quad_test_results.json)
for the same material, support and gravity. To reproduce it, take the four
Gauss points of each undeformed element in `particle_Body.mdpa` in element
order, starting with material point 801. Locate each point in the [benchmark mesh](../../../MPMApplication/tests/beam_tests/hyperelastic_cantilever_beam/self_weight_load_2D_quad_test_Grid.mdpa)
and interpolate the nodal displacements with the containing quadrilateral’s
bilinear shape functions.
