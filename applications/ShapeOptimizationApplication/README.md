# ShapeOptimizationApplication

The Kratos ShapeOptimizationApplication contains an implementation of the Vertex Morphing method for node-based shape optimization.

It can be used in combination with the Adjoint Sensitivity Analysis capabilities of the Kratos StructuralMechanicsApplication and ConvectionDiffusionApplication.
Additionally it offers an interface to use external response functions via custom python code.


## Examples

Browse the [shape optimization examples](https://github.com/KratosMultiphysics/Examples/tree/master/shape_optimization).

### Growing a sphere inside the Stanford Bunny

The [surface wrapping example](https://github.com/KratosMultiphysics/Examples/tree/master/shape_optimization/use_cases/11_Shape_Update_Optimization_Stanford_Bunny) starts with the sphere in `small_sphere.mdpa` and uses the mesh in `bunny.mdpa` as a fixed boundary.
In `optimization_parameters.json`, `"design_surface_sub_model_part_name": "design_surface"` selects `small_sphere.design_surface`, the set of nodes that can move.
The `surface_normal_shape_change` objective maximizes the total outward displacement of these nodes along the surface normals.
The `mesh_based_packaging` constraint sums the squared penetration distances of nodes outside the boundary.

**Run one iteration.** Use Kratos with `ShapeOptimizationApplication` and `LinearSolversApplication`.
Save any previous results first because each run replaces `Optimization_Results/`.
In the directory containing `small_sphere.mdpa`, set `optimization_settings.optimization_algorithm.max_iterations` to `1` in `optimization_parameters.json`, then run `python3 run_optimization.py`.
The original Kratos 9.0 script calls `CreateOptimizer`. For new scripts, use `optimizer_factory.Create(model, parameters["optimization_settings"])` with the model first.

**Follow the update.** The sphere starts inside the boundary, so the warning about a zero constraint gradient is expected.
The first step follows the mapped objective gradient alone and `CORRECTION` is zero.
When nodes cross the boundary, `gradient_projection` removes the component of the search direction parallel to the constraint gradient in control point space.
It then adds a correction to reduce penetration.
Vertex Morphing filters `CONTROL_POINT_UPDATE` (`SEARCH_DIRECTION` plus `CORRECTION`) into the nodal displacement `SHAPE_UPDATE`.

**Results in `Optimization_Results/`**

- `optimization_log.csv` records the objective (`f`), constraint (`c1: <=`) and step size (`step_size`) for each iteration.
- `small_sphere_0_1.vtk` contains the initial geometry and the proposed `SHAPE_UPDATE`. Kratos applies each update at the start of the next iteration.
- With `max_iterations` set to `2` or more, `small_sphere_0_2.vtk` shows the displaced surface. `SHAPE_CHANGE` records the cumulative displacement so far.

### References

- Bletzinger, K.-U. A consistent frame for sensitivity filtering and the vertex assigned morphing of optimal shape. Struct Multidisc Optim 49, 873–895 (2014). https://doi.org/10.1007/s00158-013-1031-5
- Bletzinger, K.-U. (2017). Shape Optimization. In Encyclopedia of Computational Mechanics Second Edition (eds E. Stein, R. Borst and T.J.R. Hughes). https://doi.org/10.1002/9781119176817.ecm2109

