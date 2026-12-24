import csv
import KratosMultiphysics
import KratosMultiphysics.KratosUnittest as UnitTest
import KratosMultiphysics.kratos_utilities as KratosUtilities
from KratosMultiphysics.FluidDynamicsHydraulicsApplication import apply_hydraulic_outlet_process

class ApplyHydraulicOutletProcessTest(UnitTest.TestCase):

    def setUp(self):
        """Generates the model part to work on."""
        self.density = 1000.0
        self.gravity = 9.81

        # Set up the domain model parts
        self.model = KratosMultiphysics.Model()
        test_model_part = self.model.CreateModelPart("TestModelPart")
        test_model_part.ProcessInfo.SetValue(KratosMultiphysics.DOMAIN_SIZE, 3)
        test_model_part.ProcessInfo.SetValue(KratosMultiphysics.TIME, 1.0)
        test_model_part.SetBufferSize(2)
        for variable in (KratosMultiphysics.VELOCITY, KratosMultiphysics.DISTANCE, KratosMultiphysics.DENSITY,
                         KratosMultiphysics.PRESSURE, KratosMultiphysics.EXTERNAL_PRESSURE):
            test_model_part.AddNodalSolutionStepVariable(variable)

        # Modelpart: The outlet condition at x = 0
        # 7 - 8 - 9    z = 2
        # | \ | \ |
        # 4 - 5 - 6    z = 1
        # | \ | \ |
        # 1 - 2 - 3    z = 0
        self._create_face(test_model_part.CreateSubModelPart("Outlet"), first_id=1)

        for node in test_model_part.Nodes:
            node.SetSolutionStepValue(KratosMultiphysics.DENSITY, self.density)

    @classmethod
    def tearDown(self):
        KratosUtilities.DeleteFileIfExisting("aux_table.csv")

    @staticmethod
    def _create_face(sub_model_part, first_id, y_offset=0.0):
        # Outlet face is at x = 0, so the condition normals point towards -x.
        model_part = sub_model_part.GetRootModelPart()
        properties = model_part.Properties[0]
        node_ids = []
        for k in range(3):
            for j in range(3):
                node_ids.append(first_id + 3 * k + j)
                model_part.CreateNewNode(node_ids[-1], 0.0, y_offset + float(j), float(k))
        sub_model_part.AddNodes(node_ids)
        n = lambda j, k: first_id + 3 * k + j
        condition_id = model_part.NumberOfConditions() + 1
        for k in range(2):
            for j in range(2):
                for connectivity in ([n(j, k), n(j, k + 1), n(j + 1, k)], [n(j, k + 1), n(j + 1, k + 1), n(j + 1, k)]):
                    sub_model_part.CreateNewCondition("SurfaceCondition3D3N", condition_id, connectivity, properties)
                    condition_id += 1

    @staticmethod
    def _add_elements_behind_faces(model_part):
        # One fluid element behind each condition  and assignment of the parent element of the conditions, we need it for calculating the flow rate in the supercritical regime.
        properties = model_part.Properties[0]
        for condition in list(model_part.Conditions):
            nodes = list(condition.GetNodes())
            new_node = model_part.CreateNewNode(max(node.Id for node in model_part.Nodes) + 1, 1.0,
                sum(node.Y for node in nodes) / 3.0, sum(node.Z for node in nodes) / 3.0)
            model_part.CreateNewElement("Element3D4N", model_part.NumberOfElements() + 1,
                [nodes[0].Id, nodes[2].Id, nodes[1].Id, new_node.Id], properties)
        orientation_check = KratosMultiphysics.TetrahedralMeshOrientationCheck
        flags = ((orientation_check.COMPUTE_NODAL_NORMALS).AsFalse()
                 | (orientation_check.COMPUTE_CONDITION_NORMALS).AsFalse()
                 | orientation_check.ASSIGN_NEIGHBOUR_ELEMENTS_TO_CONDITIONS)
        orientation_check(model_part, False, flags).Execute()

    @staticmethod
    def _set_free_surface(model_part, level, vertical=lambda node: node.Z):
        for node in model_part.Nodes:
            node.SetSolutionStepValue(KratosMultiphysics.DISTANCE, vertical(node) - level(node))

    def _check_external_pressure(self, model_part, expected_depth, vertical=lambda node: node.Z):
        for node in model_part.Nodes:
            with self.subTest(node=node.Id, vertical=vertical(node)):
                self.assertAlmostEqual(node.GetSolutionStepValue(KratosMultiphysics.EXTERNAL_PRESSURE),
                    self.density * self.gravity * expected_depth(node), places=8)

    def testHydraulicOutletInputData(self):
        # Subcritical needs the water depth, supercritical does not use it
        for settings, message in (("""{"outlet_model_part_name": "TestModelPart.Outlet"}""", "provide the 'water_depth'"),
                                  ("""{"outlet_model_part_name": "TestModelPart.Outlet", "regime": "supercritical", "water_depth": 1.5}""", "is not used"),
                                  ("""{"outlet_model_part_name": "TestModelPart.Outlet", "regime": "critical", "water_depth": 1.5}""", "Unknown hydraulic outlet 'regime'")):
            with self.subTest(settings=settings):
                with self.assertRaisesRegex(Exception, message):
                    apply_hydraulic_outlet_process.ApplyHydraulicOutletProcess(self.model, KratosMultiphysics.Parameters(settings))

        # Constant, function and table water depth: 1.5 at t = 1
        with open('aux_table.csv', 'w') as f:
            csv.writer(f).writerows([[0.0, 1.0], [2.0, 2.0]])
        outlet = self.model.GetModelPart("TestModelPart.Outlet")
        self._set_free_surface(outlet, lambda node: 2.5)
        for water_depth in ('1.5', '"1.0+0.5*t"', '{"filename": "aux_table.csv"}'):
            with self.subTest(water_depth=water_depth):
                process = apply_hydraulic_outlet_process.ApplyHydraulicOutletProcess(self.model, KratosMultiphysics.Parameters(
                    f"""{{"outlet_model_part_name": "TestModelPart.Outlet", "water_depth": {water_depth}}}"""))
                process.ExecuteInitializeSolutionStep()
                self.assertAlmostEqual(process.water_depth, 1.5, places=12)

    def testHydraulicOutletSubcriticalDomainLevelAboveOutlet(self):
        # Subcritical with the domain water level higher than the outlet water level.
        outlet = self.model.GetModelPart("TestModelPart.Outlet")
        self._set_free_surface(outlet, lambda node: 2.5)
        for node in outlet.Nodes:
            node.SetSolutionStepValue(KratosMultiphysics.EXTERNAL_PRESSURE, 999.0)
        process = apply_hydraulic_outlet_process.ApplyHydraulicOutletProcess(self.model, KratosMultiphysics.Parameters(
            """{"outlet_model_part_name": "TestModelPart.Outlet", "water_depth": 1.5}"""))
        process.ExecuteInitializeSolutionStep()
        self._check_external_pressure(outlet, lambda node: max(1.5 - node.Z, 0.0))

    def testHydraulicOutletSubcriticalOutletLevelAboveDomain(self):
        # Subcritical with the outlet water level higher than the domain water level
        outlet = self.model.GetModelPart("TestModelPart.Outlet")
        process = apply_hydraulic_outlet_process.ApplyHydraulicOutletProcess(self.model, KratosMultiphysics.Parameters(
            """{"outlet_model_part_name": "TestModelPart.Outlet", "water_depth": 1.5}"""))
        free_surface = lambda node: 0.4 + 0.25 * node.Y
        self._set_free_surface(outlet, free_surface)
        process.ExecuteInitializeSolutionStep()
        self._check_external_pressure(outlet, lambda node: max(free_surface(node) - node.Z, 0.0))
        self.assertTrue(process.outlet_is_filling)

        # The water reaches the imposed level: the imposed level controls again
        self._set_free_surface(outlet, lambda node: 2.5)
        process.ExecuteInitializeSolutionStep()
        self._check_external_pressure(outlet, lambda node: max(1.5 - node.Z, 0.0))
        self.assertFalse(process.outlet_is_filling)

    def testHydraulicOutletSupercritical(self):
        # Supercritical: free outflow until the outlet discharge matches the inlet one, then the pressure of the previous step is imposed,steady state.
        model_part = self.model.GetModelPart("TestModelPart")
        inlet = model_part.CreateSubModelPart("Inlet")
        self._create_face(inlet, first_id=101, y_offset=10.0)
        for condition in inlet.Conditions:
            condition.Set(KratosMultiphysics.INLET, True)
        self._add_elements_behind_faces(model_part)
        outlet = model_part.GetSubModelPart("Outlet")
        process = apply_hydraulic_outlet_process.ApplyHydraulicOutletProcess(self.model, KratosMultiphysics.Parameters(
            """{"outlet_model_part_name": "TestModelPart.Outlet", "regime": "supercritical"}"""))
        for node in model_part.Nodes:
            node.SetSolutionStepValue(KratosMultiphysics.DISTANCE, -1.0)
            node.SetSolutionStepValue(KratosMultiphysics.PRESSURE, 1, 100.0)
        for node in inlet.Nodes:
            node.SetSolutionStepValue(KratosMultiphysics.VELOCITY, [1.0, 0.0, 0.0])

        cases = (("steady regime", 1.0, 100.0),
                 ("steady regime within tolerance", 1.005, 100.0),
                 ("non-steady regime", 2.0, 0.0))
        for name, outlet_velocity, expected_pressure in cases:
            with self.subTest(case=name):
                for node in outlet.Nodes:
                    node.SetSolutionStepValue(KratosMultiphysics.VELOCITY, [-outlet_velocity, 0.0, 0.0])
                    node.SetSolutionStepValue(KratosMultiphysics.EXTERNAL_PRESSURE, 999.0)
                process.ExecuteInitializeSolutionStep()
                for node in outlet.Nodes:
                    self.assertAlmostEqual(node.GetSolutionStepValue(KratosMultiphysics.EXTERNAL_PRESSURE), expected_pressure, places=12)

    def testHydraulicOutlet2D(self):
        # Vertical outlet line at x = 0 with nodes at y = 0, 1, 2. The vertical direction is Y.
        model_part = self.model.CreateModelPart("Domain2D")
        model_part.ProcessInfo[KratosMultiphysics.DOMAIN_SIZE] = 2
        model_part.ProcessInfo[KratosMultiphysics.TIME] = 1.0
        for variable in (KratosMultiphysics.DISTANCE, KratosMultiphysics.DENSITY, KratosMultiphysics.EXTERNAL_PRESSURE):
            model_part.AddNodalSolutionStepVariable(variable)
        outlet = model_part.CreateSubModelPart("Outlet")
        for i in range(3):
            model_part.CreateNewNode(i + 1, 0.0, float(i), 0.0)
        outlet.AddNodes([1, 2, 3])
        properties = model_part.Properties[0]
        outlet.CreateNewCondition("LineCondition2D2N", 1, [3, 2], properties)
        outlet.CreateNewCondition("LineCondition2D2N", 2, [2, 1], properties)
        for node in outlet.Nodes:
            node.SetSolutionStepValue(KratosMultiphysics.DENSITY, self.density)

        vertical = lambda node: node.Y
        self._set_free_surface(outlet, lambda node: 2.5, vertical)
        process = apply_hydraulic_outlet_process.ApplyHydraulicOutletProcess(self.model, KratosMultiphysics.Parameters(
            """{"outlet_model_part_name": "Domain2D.Outlet", "water_depth": 1.5}"""))
        process.ExecuteInitializeSolutionStep()
        self._check_external_pressure(outlet, lambda node: max(1.5 - node.Y, 0.0), vertical)

if __name__ == '__main__':
    UnitTest.main()
