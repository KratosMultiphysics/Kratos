# DEM–FEM volume coupling

The CoSimulation solver `coupled_solvers.volume_coupling` supports the coarse-grained homogenization of Cheng et al. (2023), Eqs. (10), (18), (19), (27) and (32). [Paper](https://doi.org/10.1016/j.cma.2022.115651)

For each coupling element, the C++ step integrates the compact Lucy kernel against the FEM shape functions. It normalizes the mass-weighted coefficients at each element node and uses them to project particle velocity. It compares the projected particle increment with the last accepted FEM displacement increment. The FEM penalty residual is integrated over the element and the transpose of the same projection applies the opposite force to the particles. Particle candidates are found from their current positions at each step. FEM coupling forces are applied through the coupling element residual and DEM coupling forces through the volume coupling particle, leaving the problem's applied loads available independently.

To enable the C++ step in the RVE case, add this object to the CoSimulation `solver_settings`. Use empty `coupling_operations` and empty `input_data_list` and `output_data_list` on both entries in `coupling_sequence`. The existing mapper settings can be removed.

```json
"coarse_graining": {
    "fem_solver": "structure",
    "dem_solver": "dem",
    "fem_model_part_name": "Structure.Parts_Solid_Solid_Auto1",
    "dem_model_part_name": "SpheresPart.DEMParts_Define_particle_groups_Auto1",
    "width": 0.02,
    "penalty": 1e11,
    "minimum_particle_weight": 0.01,
    "layer_weights": {
        "DISPLACEMENT_layer1": 0.0,
        "DISPLACEMENT_layer2": 0.5,
        "DISPLACEMENT_layer3": 1.0
    }
}
```

The FEM model part selects the elements integrated for coupling. The DEM model part selects the particles eligible to contribute, including those outside the FEM mesh within kernel range. `width` is the kernel support radius in mesh length units. Choose it large enough for the element quadrature to resolve the kernel. A width of zero selects the local shape-function projection. Unsupported projection rows contribute no penalty force. `minimum_particle_weight` bounds the interpolated DEM blend weight away from zero because the particle uses it to scale inertia. The C++ step supports shared-memory runs and assumes synchronized DEM and FEM time stepping. Omitting `coarse_graining` retains the mapper-based workflow.

With Kratos on the Python path, run the application suite with `python applications/DEMFEMVolumeCouplingApplication/tests/test_DEMFEMVolumeCouplingApplication.py -l small` from the repository root.

Select `-l nightly` to also run the compression regression. It advances the supplied RVE by 500 steps for each of three configurations. The platen descends 2 mm in 5 ms, and the test checks DEM contact, compressive FEM stress, and the balance of the transferred forces. The two coupled cases use the same material law with 100 Pa and 100 kPa yield thresholds to check plastic and elastic response. The zero-penalty control checks that the FEM remains unloaded while DEM contact develops. The test uses up to two OpenMP threads.

The nightly RVE test compares platen motion, contact force, minimum axial stress, and plastic strain with `tests/test_data/rve_legacy_reference.json`. Tolerances account for changes in the response from coarse graining. To regenerate the data, build the revision that adds the reference files before the refactor and run `python applications/DEMFEMVolumeCouplingApplication/tests/generate_rve_reference.py` from that checkout with its Kratos build on the Python path.
