import json
import math
from pathlib import Path
import shutil
from tempfile import TemporaryDirectory

import KratosMultiphysics as KM
import KratosMultiphysics.DEMApplication as DEM
import KratosMultiphysics.StructuralMechanicsApplication
import KratosMultiphysics.DEMFEMVolumeCouplingApplication as VCA
import KratosMultiphysics.KratosUnittest as KratosUnittest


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
        steps = 500
        platen_speed = 0.4  # m/s, prescribed downward from the first step.
        yielding = self._run_rve(steps, penalty=1e11, platen_speed=platen_speed, yield_stress=100.0)
        elastic = self._run_rve(steps, penalty=1e11, platen_speed=platen_speed, yield_stress=100000.0)
        uncoupled = self._run_rve(steps, penalty=0.0, platen_speed=platen_speed, yield_stress=100.0)

        for name, response in (("yielding", yielding), ("elastic", elastic), ("zero penalty", uncoupled)):
            with self.subTest(case=name):
                # The DEM platen moves 2 mm in 5 ms and feels an upward contact reaction.
                self.assertAlmostEqual(response["platen_displacement"], -0.002, places=10)
                self.assertTrue(math.isfinite(response["platen_contact_force"]))
                self.assertGreater(response["platen_contact_force"], 10.0)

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

    def _run_rve(self, steps, penalty, platen_speed=None, yield_stress=None):
        self.skipTestIfApplicationsNotAvailable("ConstitutiveLawsApplication", "CoSimulationApplication")
        import KratosMultiphysics.ConstitutiveLawsApplication as CLA
        from KratosMultiphysics.CoSimulationApplication.co_simulation_analysis import CoSimulationAnalysis

        source = Path(__file__).parent / "Elasto-plastic RVE test"
        time_step = 1e-5
        # End just before the target step time to account for roundoff in repeated time increments.
        end_time = (steps - 0.01) * time_step
        with TemporaryDirectory() as temporary_directory:
            case = Path(temporary_directory) / "rve"
            shutil.copytree(source, case)
            with KratosUnittest.WorkFolderScope(str(case), __file__):
                fem_file = Path("fem/ProjectParametersFEM.json")
                fem = json.loads(fem_file.read_text())
                fem["problem_data"].update(end_time=end_time, echo_level=0)
                fem["solver_settings"]["echo_level"] = 0
                fem["solver_settings"]["time_stepping"]["time_step"] = time_step
                fem["output_processes"] = {}
                fem_file.write_text(json.dumps(fem))

                dem_file = Path("dem/ProjectParametersDEM.json")
                dem = json.loads(dem_file.read_text())
                dem.update(FinalTime=end_time, MaxTimeStep=time_step, post_vtk_option=False,
                           ContactMeshOption=False, OutputTimeStep=1.0, GraphExportFreq=1.0,
                           VelTrapGraphExportFreq=1.0)
                if platen_speed is not None:
                    loads = dem["processes"]["loads_process_list"]
                    del loads[1:]
                    platen = loads[0]["Parameters"]
                    platen["interval"] = [0.0, "End"]
                    platen["velocity_constraints_settings"]["value"] = [0.0, -platen_speed, 0.0]
                dem_file.write_text(json.dumps(dem))

                if yield_stress is not None:
                    materials_file = Path("StructuralMaterials.json")
                    materials = json.loads(materials_file.read_text())
                    variables = materials["properties"][0]["Material"]["Variables"]
                    variables.update(YOUNG_MODULUS=250000.0, YIELD_STRESS_COMPRESSION=yield_stress,
                                     YIELD_STRESS_TENSION=yield_stress)
                    materials_file.write_text(json.dumps(materials))

                parameters = json.loads(Path("compression_dem_fem.json").read_text())
                parameters["problem_data"].update(end_time=end_time, print_colors=False)
                settings = parameters["solver_settings"]
                settings["coarse_graining"] = {
                    "fem_model_part_name": "Structure.Parts_Solid_Solid_Auto1",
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
                    self.assertAlmostEqual(simulation.time, steps * time_step, places=12)
                    return self._read_rve_response(simulation._GetSolver(), CLA.PLASTIC_STRAIN_VECTOR)
                finally:
                    simulation.Finalize()

    def _read_rve_response(self, solver, plastic_strain_variable):
        fem = solver.fem_model_part
        dem = solver.dem_model_part
        platen = solver.solver_wrappers["dem"].model["RigidFacePart.DEM-FEM-Wall_movingplate"]
        force_variable = VCA.DEMFEM_VOLUME_COUPLING_FORCE
        fem_forces = [tuple(node.GetSolutionStepValue(force_variable)) for node in fem.Nodes]
        dem_forces = [tuple(node.GetSolutionStepValue(force_variable)) for node in dem.Nodes]
        axial_stresses = [stress[1] for element in fem.Elements for stress in
                          element.CalculateOnIntegrationPoints(KM.CAUCHY_STRESS_VECTOR, fem.ProcessInfo)]
        plastic_strains = [math.hypot(*strain) for element in fem.Elements for strain in
                           element.CalculateOnIntegrationPoints(plastic_strain_variable, fem.ProcessInfo)]
        self.assertTrue(all(math.isfinite(value) for value in axial_stresses + plastic_strains))
        self.assertTrue(all(math.isfinite(value) for force in fem_forces + dem_forces for value in force))
        return {
            "platen_displacement": math.fsum(node.Y - node.Y0 for node in platen.Nodes) / platen.NumberOfNodes(),
            "platen_contact_force": math.fsum(node.GetSolutionStepValue(DEM.ELASTIC_FORCES)[1]
                                               for node in platen.Nodes),
            "fem_coupling_force": [math.fsum(component) for component in zip(*fem_forces)],
            "dem_coupling_force": [math.fsum(component) for component in zip(*dem_forces)],
            "maximum_coupling_force": max(abs(value) for force in fem_forces + dem_forces for value in force),
            "minimum_axial_stress": min(axial_stresses),
            "maximum_absolute_axial_stress": max(map(abs, axial_stresses)),
            "maximum_plastic_strain": max(plastic_strains),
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
