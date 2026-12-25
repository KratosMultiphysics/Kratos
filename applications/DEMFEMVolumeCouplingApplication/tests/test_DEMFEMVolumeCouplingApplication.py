import json
import math

import KratosMultiphysics as KM
import KratosMultiphysics.DEMApplication
import KratosMultiphysics.StructuralMechanicsApplication
import KratosMultiphysics.DEMFEMVolumeCouplingApplication as VCA
import KratosMultiphysics.KratosUnittest as KratosUnittest

from generate_rve_reference import (
    COMPRESSION_CASES, COMPRESSION_STEPS, FEM_PART, PLATEN_SPEED, REFERENCE_FILE, TIME_STEP,
    read_physical_response, rve_parameters,
)


class TestCoarseGrainedVolumeCoupling(KratosUnittest.TestCase):
    def setUp(self):
        self.model = KM.Model()
        self.fem = self.model.CreateModelPart("FEM", 3)
        self.dem = self.model.CreateModelPart("DEM")
        for part in (self.fem, self.dem):
            part.AddNodalSolutionStepVariable(VCA.DEMFEM_VOLUME_COUPLING_FORCE)
        self.fem.AddNodalSolutionStepVariable(KM.DISPLACEMENT)
        self.fem.AddNodalSolutionStepVariable(VCA.NODAL_COUPLING_WEIGHT)
        self.dem.AddNodalSolutionStepVariable(KM.NODAL_MASS)
        self.dem.AddNodalSolutionStepVariable(KM.VELOCITY)
        self.dem.AddNodalSolutionStepVariable(VCA.PARTICLE_COUPLING_WEIGHT)
        for node_id, position in enumerate(((0, 0, 0), (1, 0, 0), (1, 1, 0), (0, 1, 0),
                                            (0, 0, 1), (1, 0, 1), (1, 1, 1), (0, 1, 1)), 1):
            node = self.fem.CreateNewNode(node_id, *position)
            node.SetSolutionStepValue(VCA.NODAL_COUPLING_WEIGHT, 0.5)
        self.fem.CreateNewElement("VolumeCouplingElementElement3D8N", 1, list(range(1, 9)),
                                  self.fem.CreateNewProperties(1))
        self.dem_properties = self.dem.CreateNewProperties(1)

    def _create_particle(self, node_id, x, mass, velocity):
        node = self.dem.CreateNewNode(node_id, x, 0.5, 0.5)
        node.SetSolutionStepValue(KM.NODAL_MASS, mass)
        node.SetSolutionStepValue(KM.VELOCITY, [velocity, 0.0, 0.0])
        self.dem.CreateNewElement("VolumeCouplingParticle3D", node_id, [node_id], self.dem_properties)
        return node

    def _compute(self, width):
        VCA.ComputeCoarseGrainedVolumeCoupling(self.fem, self.dem, width, 10.0, 0.1)

    def _check_balance(self):
        for component in range(3):
            total = sum(node.GetSolutionStepValue(VCA.DEMFEM_VOLUME_COUPLING_FORCE)[component]
                        for part in (self.fem, self.dem) for node in part.Nodes)
            self.assertAlmostEqual(total, 0.0, places=12)

    def test_mass_weighted_projection_and_reaction(self):
        first = self._create_particle(1, 0.5, 1.0, 2.0)
        second = self._create_particle(2, 0.5, 3.0, 4.0)
        for node in self.fem.Nodes:
            node.SetSolutionStepValue(KM.DISPLACEMENT, 1, [0.1, 0.0, 0.0])
        for width in (0.0, 1.0):
            with self.subTest(width=width):
                self._compute(width)
                # Unit cube: the uniform force density is 10 * (0.35 - 0.1).
                for node in self.fem.Nodes:
                    self.assertVectorAlmostEqual(node.GetSolutionStepValue(VCA.DEMFEM_VOLUME_COUPLING_FORCE),
                                                 [2.5 / 8.0, 0.0, 0.0])
                force = VCA.DEMFEM_VOLUME_COUPLING_FORCE
                self.assertAlmostEqual(first.GetSolutionStepValue(force)[0], -2.5 / 4.0)
                self.assertAlmostEqual(second.GetSolutionStepValue(force)[0], -2.5 * 3.0 / 4.0)
                self.assertAlmostEqual(first.GetSolutionStepValue(VCA.PARTICLE_COUPLING_WEIGHT), 0.5)
                self._check_balance()

    def test_lucy_projection_varies_across_the_element(self):
        self._create_particle(1, 0.5, 1.0, 0.0)
        self._create_particle(2, 0.9, 1.0, 1.0)
        self._compute(1.0)

        # For a unit cube the eight Gauss points lie on two x planes. On each
        # plane the four points have the same distance from each particle.
        offset = 0.5 / math.sqrt(3.0)
        gauss_x = (0.5 - offset, 0.5 + offset)
        distances = [math.hypot(x - 0.9, offset, offset) for x in gauss_x]
        moving_kernel = [1.0 - 6.0 * r**2 + 8.0 * r**3 - 3.0 * r**4 for r in distances]
        stationary_kernel = 0.3125  # Lucy kernel without the common prefactor, r = 0.5.
        projected_velocity = []
        for nodal_x in (0, 1):
            shape_at_planes = [x if nodal_x else 1.0 - x for x in gauss_x]
            moving_mass = sum(n * w for n, w in zip(shape_at_planes, moving_kernel))
            projected_velocity.append(moving_mass / (stationary_kernel + moving_mass))
        # Integrating the linearly interpolated velocity over the cube averages both planes
        # of nodes. Penalty times time step equals one in this test.
        force = VCA.DEMFEM_VOLUME_COUPLING_FORCE
        self.assertAlmostEqual(sum(node.GetSolutionStepValue(force)[0] for node in self.fem.Nodes),
                               0.5 * sum(projected_velocity), places=12)
        self._check_balance()

    def test_nonlocal_support_tracks_motion_and_clears_forces(self):
        particle = self._create_particle(1, 1.1, 1.0, 1.0)
        force = VCA.DEMFEM_VOLUME_COUPLING_FORCE
        self._compute(0.0)
        self.assertAlmostEqual(particle.GetSolutionStepValue(force)[0], 0.0)
        self._compute(0.75)
        self.assertAlmostEqual(particle.GetSolutionStepValue(force)[0], -1.0)
        self._check_balance()
        particle.X = 3.0
        self._compute(0.75)
        for part in (self.fem, self.dem):
            for node in part.Nodes:
                self.assertVectorAlmostEqual(node.GetSolutionStepValue(force), [0.0, 0.0, 0.0])

    def test_matching_displacement_increments_produce_no_force(self):
        self._create_particle(1, 0.5, 2.0, 2.0)
        for node in self.fem.Nodes:
            node.SetSolutionStepValue(KM.DISPLACEMENT, 1, [0.3, 0.0, 0.0])
            node.SetSolutionStepValue(KM.DISPLACEMENT, 2, [0.1, 0.0, 0.0])
        self._compute(1.0)
        for part in (self.fem, self.dem):
            for node in part.Nodes:
                self.assertVectorAlmostEqual(node.GetSolutionStepValue(VCA.DEMFEM_VOLUME_COUPLING_FORCE),
                                             [0.0, 0.0, 0.0])


class TestCoarseGrainingCoSimulation(KratosUnittest.TestCase):
    def setUp(self):
        num_threads = KM.ParallelUtilities.GetNumThreads()
        KM.ParallelUtilities.SetNumThreads(min(num_threads, 2))
        self.addCleanup(KM.ParallelUtilities.SetNumThreads, num_threads)

    def test_rve_advances_with_conservative_coupling(self):
        response = self._run_rve(steps=4, penalty=1e11)
        self._assert_coupling_balance(response)

    def test_rve_compression_transmits_load_and_causes_yielding(self):
        reference = json.loads(REFERENCE_FILE.read_text())
        self.assertEqual(reference["steps"], COMPRESSION_STEPS)
        self.assertEqual(reference["time_step"], TIME_STEP)
        self.assertEqual(reference["platen_speed"], PLATEN_SPEED)
        responses = {}
        for name, settings in COMPRESSION_CASES.items():
            responses[name] = self._run_rve(COMPRESSION_STEPS, platen_speed=PLATEN_SPEED, **settings)
            self._assert_against_legacy_reference(name, responses[name], reference["cases"][name])

        yielding = responses["yielding"]
        elastic = responses["elastic"]
        uncoupled = responses["zero_penalty"]
        for response in (yielding, elastic):
            self._assert_coupling_balance(response)
            self.assertLess(response["fem_coupling_force"][1], -1.0)
            self.assertLess(response["minimum_axial_stress"], -1000.0)

        # Changing the yield threshold isolates the constitutive response under the same load path.
        self.assertGreater(yielding["maximum_plastic_strain"], 1e-3)
        self.assertLess(elastic["maximum_plastic_strain"], 1e-10)

        # The DEM still sees platen contact with zero penalty. The FEM stays unloaded.
        self.assertAlmostEqual(uncoupled["maximum_absolute_axial_stress"], 0.0, places=8)
        self.assertAlmostEqual(uncoupled["maximum_plastic_strain"], 0.0, places=10)
        self.assertEqual(uncoupled["maximum_coupling_force"], 0.0)

    def _assert_coupling_balance(self, response):
        scale = response["maximum_coupling_force"]
        self.assertGreater(scale, 0.0)
        for fem_force, dem_force in zip(response["fem_coupling_force"], response["dem_coupling_force"]):
            self.assertAlmostEqual((fem_force + dem_force) / scale, 0.0, places=9)

    def _assert_against_legacy_reference(self, name, response, reference):
        # The projection changes local stresses and strains more than the global platen response.
        tolerances = {
            "platen_displacement": (0.0, 1e-10),
            "platen_contact_force": (0.02, 0.0),
            "minimum_axial_stress": (0.3, 1e-8),
            "maximum_plastic_strain": (0.4, 1e-10),
        }
        for field, (relative, absolute) in tolerances.items():
            with self.subTest(case=name, observable=field):
                self.assertAlmostEqual(response[field], reference[field],
                                       delta=max(relative * abs(reference[field]), absolute))

    def _run_rve(self, steps, penalty, platen_speed=None, yield_stress=None):
        self.skipTestIfApplicationsNotAvailable("ConstitutiveLawsApplication", "CoSimulationApplication")
        import KratosMultiphysics.ConstitutiveLawsApplication
        from KratosMultiphysics.CoSimulationApplication.co_simulation_analysis import CoSimulationAnalysis

        with rve_parameters(steps, platen_speed, yield_stress) as parameters:
            settings = parameters["solver_settings"]
            settings["coarse_graining"] = {
                "fem_model_part_name": FEM_PART,
                "dem_model_part_name": "SpheresPart.DEMParts_Define_particle_groups_Auto1",
                "width": 0.02,
                "penalty": penalty,
                "layer_weights": {"DISPLACEMENT_layer1": 0.0, "DISPLACEMENT_layer2": 0.5,
                                  "DISPLACEMENT_layer3": 1.0},
            }
            settings["coupling_operations"] = {}
            settings["data_transfer_operators"] = {}
            for entry in settings["coupling_sequence"]:
                entry["input_data_list"] = []
                entry["output_data_list"] = []

            simulation = CoSimulationAnalysis(KM.Parameters(json.dumps(parameters)))
            simulation.Initialize()
            try:
                simulation.RunSolutionLoop()
                self.assertEqual(simulation.step, steps)
                self.assertAlmostEqual(simulation.time, steps * TIME_STEP, places=12)
                solver = simulation._GetSolver()
                response = read_physical_response(solver)
                response.update(self._read_coupling_forces(solver))
                return response
            finally:
                simulation.Finalize()

    def _read_coupling_forces(self, solver):
        force_variable = VCA.DEMFEM_VOLUME_COUPLING_FORCE
        fem_forces = [tuple(node.GetSolutionStepValue(force_variable)) for node in solver.fem_model_part.Nodes]
        dem_forces = [tuple(node.GetSolutionStepValue(force_variable)) for node in solver.dem_model_part.Nodes]
        self.assertTrue(all(math.isfinite(value) for force in fem_forces + dem_forces for value in force))
        return {
            "fem_coupling_force": [math.fsum(component) for component in zip(*fem_forces)],
            "dem_coupling_force": [math.fsum(component) for component in zip(*dem_forces)],
            "maximum_coupling_force": max(abs(value) for force in fem_forces + dem_forces for value in force),
        }


def AssembleTestSuites():
    suites = KratosUnittest.KratosSuites
    suites["small"].addTests(KratosUnittest.TestLoader().loadTestsFromTestCase(TestCoarseGrainedVolumeCoupling))
    suites["small"].addTest(TestCoarseGrainingCoSimulation("test_rve_advances_with_conservative_coupling"))
    suites["nightly"].addTests(suites["small"])
    suites["nightly"].addTest(TestCoarseGrainingCoSimulation("test_rve_compression_transmits_load_and_causes_yielding"))
    suites["validation"].addTests(suites["nightly"])
    suites["all"].addTests(suites["validation"])
    return suites


if __name__ == "__main__":
    KratosUnittest.runTests(AssembleTestSuites())
