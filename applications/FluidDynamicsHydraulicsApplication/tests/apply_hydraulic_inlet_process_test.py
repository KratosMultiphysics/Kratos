import csv
import itertools
import KratosMultiphysics
import KratosMultiphysics.KratosUnittest as UnitTest
import KratosMultiphysics.kratos_utilities  as KratosUtilities
from KratosMultiphysics.FluidDynamicsHydraulicsApplication import apply_hydraulic_inlet_process

class ApplyHydraulicInletProcessTest(UnitTest.TestCase):

    def setUp(self):
        """Generates the model part to work on."""

        # Set up the domain model parts
        self.model = KratosMultiphysics.Model()
        test_model_part = self.model.CreateModelPart("TestModelPart")
        inlet_model_part = test_model_part.CreateSubModelPart("Inlet")
        test_model_part.ProcessInfo.SetValue(KratosMultiphysics.DOMAIN_SIZE, 3)

        # Add VELOCITY variable to be used as DOF and DISTANCE
        test_model_part.AddNodalSolutionStepVariable(KratosMultiphysics.VELOCITY)
        test_model_part.AddNodalSolutionStepVariable(KratosMultiphysics.DISTANCE)
        
        # Modelpart: The inlet condition
        # 7 - 8 - 9
        # | \ | \ |
        # 4 - 5 - 6
        # | \ | \ |
        # 1 - 2 - 3

        # Populate model part nodes
        test_model_part.CreateNewNode(1, 0.0, 0.0, 0.0)
        test_model_part.CreateNewNode(2, 0.0, 1.0, 0.0)
        test_model_part.CreateNewNode(3, 0.0, 2.0, 0.0)
        test_model_part.CreateNewNode(4, 0.0, 0.0, 1.0)
        test_model_part.CreateNewNode(5, 0.0, 1.0, 1.0)
        test_model_part.CreateNewNode(6, 0.0, 2.0, 1.0)
        test_model_part.CreateNewNode(7, 0.0, 0.0, 2.0)
        test_model_part.CreateNewNode(8, 0.0, 1.0, 2.0)
        test_model_part.CreateNewNode(9, 0.0, 2.0, 2.0)
        inlet_model_part.AddNodes([1, 2, 3, 4, 5, 6, 7, 8, 9])

        # Create inlet conditions
        prop_0 = test_model_part.Properties[0]
        inlet_model_part.CreateNewCondition("SurfaceCondition3D3N", 1, [1, 4, 2], prop_0)
        inlet_model_part.CreateNewCondition("SurfaceCondition3D3N", 2, [4, 5, 2], prop_0)
        inlet_model_part.CreateNewCondition("SurfaceCondition3D3N", 3, [2, 5, 3], prop_0)
        inlet_model_part.CreateNewCondition("SurfaceCondition3D3N", 4, [5, 6, 3], prop_0)
        inlet_model_part.CreateNewCondition("SurfaceCondition3D3N", 5, [4, 7, 5], prop_0)
        inlet_model_part.CreateNewCondition("SurfaceCondition3D3N", 6, [7, 8, 5], prop_0)
        inlet_model_part.CreateNewCondition("SurfaceCondition3D3N", 7, [6, 5, 8], prop_0)
        inlet_model_part.CreateNewCondition("SurfaceCondition3D3N", 8, [8, 9, 6], prop_0)

        # Add velocity DOFs
        for node in test_model_part.Nodes:
            node.AddDof(KratosMultiphysics.VELOCITY_X)
            node.AddDof(KratosMultiphysics.VELOCITY_Y)
            node.AddDof(KratosMultiphysics.VELOCITY_Z)
            node.AddDof(KratosMultiphysics.DISTANCE)

        # Fluid elements behind the inlet
        self._add_elements_behind_inlet(test_model_part)

    @classmethod
    def tearDown(self):
        KratosUtilities.DeleteFileIfExisting("aux_table.csv")

    @staticmethod
    def _assign_neighbour_elements(model_part):
        # The flow rate utility used by the process needs the parent element of each inlet condition, as the fluid solvers do
        orientation_check = KratosMultiphysics.TetrahedralMeshOrientationCheck
        flags = ((orientation_check.COMPUTE_NODAL_NORMALS).AsFalse()
                 | (orientation_check.COMPUTE_CONDITION_NORMALS).AsFalse()
                 | orientation_check.ASSIGN_NEIGHBOUR_ELEMENTS_TO_CONDITIONS)
        orientation_check(model_part, False, flags).Execute()

    def _add_elements_behind_inlet(self, model_part):
        # One fluid element behind each inlet condition (towards +x), with its extra node at x = 1. The DISTANCE of the extra
        # nodes is any non-zero value: the cut of the inlet faces only depends on the DISTANCE of the inlet nodes.
        dimension = model_part.ProcessInfo[KratosMultiphysics.DOMAIN_SIZE]
        properties = model_part.Properties[0]
        for condition in list(model_part.Conditions):
            nodes = list(condition.GetNodes())
            new_node = model_part.CreateNewNode(max(node.Id for node in model_part.Nodes) + 1, 1.0,
                sum(node.Y for node in nodes) / len(nodes), sum(node.Z for node in nodes) / len(nodes))
            new_node.SetSolutionStepValue(KratosMultiphysics.DISTANCE, 1.0)
            if dimension == 2:
                model_part.CreateNewElement("Element2D3N", model_part.NumberOfElements() + 1,
                    [nodes[0].Id, nodes[1].Id, new_node.Id], properties)
            else:
                model_part.CreateNewElement("Element3D4N", model_part.NumberOfElements() + 1,
                    [nodes[0].Id, nodes[2].Id, nodes[1].Id, new_node.Id], properties)
        self._assign_neighbour_elements(model_part)

    def _create_2d_inlet(self):
        # Vertical inlet line at x = 0 with nodes at y = 0, 1, 2. The conditions go downwards so that the
        # Line2D2 normal (dy, -dx) points outwards (-x).
        model_part = self.model.CreateModelPart("Domain2D")
        model_part.ProcessInfo[KratosMultiphysics.DOMAIN_SIZE] = 2
        model_part.ProcessInfo[KratosMultiphysics.TIME] = 1.0
        model_part.AddNodalSolutionStepVariable(KratosMultiphysics.VELOCITY)
        model_part.AddNodalSolutionStepVariable(KratosMultiphysics.DISTANCE)
        inlet = model_part.CreateSubModelPart("Inlet")
        for i in range(3):
            model_part.CreateNewNode(i + 1, 0.0, float(i), 0.0)
        inlet.AddNodes([1, 2, 3])
        properties = model_part.Properties[0]
        inlet.CreateNewCondition("LineCondition2D2N", 1, [3, 2], properties)
        inlet.CreateNewCondition("LineCondition2D2N", 2, [2, 1], properties)
        for node in inlet.Nodes:
            for variable in (KratosMultiphysics.VELOCITY_X,
                             KratosMultiphysics.VELOCITY_Y,
                             KratosMultiphysics.VELOCITY_Z,
                             KratosMultiphysics.DISTANCE):
                node.AddDof(variable)
        self._add_elements_behind_inlet(model_part)
        return model_part, inlet

    def testUnitHydraulicScalar3D(self):
        """Tests the process with constant discharge."""

        # Create the parabolic inlet process
        settings = KratosMultiphysics.Parameters("""{
            "Parameters" : {
                "inlet_model_part_name" : "TestModelPart.Inlet",
                "value":1.808314132,
                "interval"        : [0.0,"End"],
                "water_depth_variable":"AUX_DISTANCE"
            }
        }""")
        process = apply_hydraulic_inlet_process.ApplyHydraulicInletProcess(self.model, settings["Parameters"])

        test_model_part = self.model.GetModelPart("TestModelPart")
        # Use inlet midpoint node as reference node
        test_node = test_model_part.GetSubModelPart("Inlet").GetNode(2)

        # Calculate normal and parallel distance
        process.ExecuteInitialize()
        self.assertEqual(test_node.Is(KratosMultiphysics.INLET), True)

        # Set current step value
        test_model_part.ProcessInfo.SetValue(KratosMultiphysics.TIME, 1.0)
        process.ExecuteInitializeSolutionStep()
        self.assertVectorAlmostEqual(test_node.GetSolutionStepValue(
            KratosMultiphysics.VELOCITY), [2.648400726, 0, 0],3)
        self.assertAlmostEqual(test_node.GetValue(KratosMultiphysics.AUX_DISTANCE), -0.436790232,3)

        # Remove fixity for next step
        process.ExecuteFinalizeSolutionStep()

    def testUnitHydraulicFunction3D(self):
        """Tests the process with hydrograph time dependant function."""

        # Create the parabolic inlet process
        settings = KratosMultiphysics.Parameters("""{
            "Parameters" : {
                "inlet_model_part_name" : "TestModelPart.Inlet",
                "value":"0.5+0.2*t",
                "interval"        : [0.0,"End"],
                "water_depth_variable":"AUX_DISTANCE"
            }
        }""")
        process = apply_hydraulic_inlet_process.ApplyHydraulicInletProcess(self.model, settings["Parameters"])

        test_model_part = self.model.GetModelPart("TestModelPart")

        # Use inlet midpoint node as reference node
        test_node = test_model_part.GetSubModelPart("Inlet").GetNode(2)

        # Calculate normal and parallel distance
        process.ExecuteInitialize()
        self.assertEqual(test_node.Is(KratosMultiphysics.INLET), True)

        # Set current step value
        test_model_part.ProcessInfo.SetValue(KratosMultiphysics.TIME, 1.0)
        process.ExecuteInitializeSolutionStep()
        self.assertVectorAlmostEqual(test_node.GetSolutionStepValue(
            KratosMultiphysics.VELOCITY), [1.706580933, 0, 0], 3)
        self.assertAlmostEqual(test_node.GetValue(
            KratosMultiphysics.AUX_DISTANCE), -0.232000557,3)

        # Remove fixity for next step
        process.ExecuteFinalizeSolutionStep()

    def testUnitHydraulicTable3D(self):
        """Tests the process with a hydrograph table."""

        # Create an auxiliary table to be used by the process
        # This will be deleted in the tearDown function once the test is finished
        with open('aux_table.csv', 'w') as f:
            writer = csv.writer(f)
            writer.writerows([
                [0.0, 0.5],
                [2.0, 1.8]
            ])

        # Create the parabolic inlet process
        settings = KratosMultiphysics.Parameters("""{
            "Parameters" : {
                "inlet_model_part_name" : "TestModelPart.Inlet",
                "value": {
                    "filename": "aux_table.csv"
                },
                "interval"        : [0.0,"End"],
                "water_depth_variable":"AUX_DISTANCE"
            }
        }""")
        process = apply_hydraulic_inlet_process.ApplyHydraulicInletProcess(self.model, settings["Parameters"])

        test_model_part = self.model.GetModelPart("TestModelPart")

        # Use inlet midpoint node as reference node
        test_node = test_model_part.GetSubModelPart("Inlet").GetNode(2)

        # Calculate normal and parallel distance
        process.ExecuteInitialize()
        self.assertEqual(test_node.Is(KratosMultiphysics.INLET), True)

        # Set current step value
        test_model_part.ProcessInfo.SetValue(KratosMultiphysics.TIME, 1.0)
        process.ExecuteInitializeSolutionStep()
        self.assertVectorAlmostEqual(test_node.GetSolutionStepValue(
            KratosMultiphysics.VELOCITY), [2.122982166, 0, 0],3)
        self.assertAlmostEqual(test_node.GetValue(
            KratosMultiphysics.AUX_DISTANCE), -0.323014656,3)

        # Remove fixity for next step
        process.ExecuteFinalizeSolutionStep()

    def testHydraulicInletCriticalDepth(self):
        # Only Q is given (subcritical): the inlet is set at the critical depth, Fr^2 = Q^2*B/(g*A^3) = 1.
        # Checked with the analytical area A(h) and free surface width B(h) of each section (2D: per unit width).
        gravity = 9.81
        discharge = 1.0

        def create_trapezoid():
            # Bottom width 2, side slopes 0.5 horizontal / vertical (setUp inlet deformed)
            inlet = self.model.GetModelPart("TestModelPart.Inlet")
            for node in inlet.Nodes:
                node.Y = (node.Y - 1.0) * (1.0 + 0.5 * node.Z)
            return inlet

        # Name, inlet, bottom node id, A(h), B(h), closed-form critical depth (None if there is none)
        sections = (
            ("2D", lambda: self._create_2d_inlet()[1], 1,
             lambda h: (h, 1.0), (discharge**2 / gravity)**(1.0 / 3.0)),
            ("3D trapezoid", create_trapezoid, 2,
             lambda h: (2.0 * h + 0.5 * h**2, 2.0 + h), None))

        for name, create_inlet, bottom_node_id, section, closed_form_depth in sections:
            with self.subTest(section=name):
                inlet = create_inlet()
                settings = KratosMultiphysics.Parameters(f"""{{
                    "inlet_model_part_name": "{inlet.FullName()}",
                    "value": {discharge}
                }}""")
                process = apply_hydraulic_inlet_process.ApplyHydraulicInletProcess(self.model, settings)
                process.ExecuteInitializeSolutionStep()
                critical_depth = -inlet.GetNode(bottom_node_id).GetValue(KratosMultiphysics.AUX_DISTANCE)
                area, width = section(critical_depth)
                self.assertAlmostEqual(process.wetted_area, area, places=10)
                self.assertAlmostEqual(discharge**2 * width / (gravity * area**3), 1.0, delta=3e-8)
                if closed_form_depth is not None:
                    self.assertAlmostEqual(critical_depth, closed_form_depth, places=8)
                process.ExecuteFinalizeSolutionStep()

    def testHydraulicInletRegime(self):
        # Imposed water depth h in both regimes (rectangular channel of width 2). The discharge is given, or Q = U*A(h)
        # if the velocity is given (supercritical).
        inlet = self.model.GetModelPart("TestModelPart.Inlet")
        inlet.ProcessInfo[KratosMultiphysics.TIME] = 1.0
        # Regime, given data, water depth, discharge
        cases = (("subcritical", '"value": 2.0', 0.5, 2.0),
                 ("supercritical", '"velocity": 5.0', 0.1, 5.0 * 2.0 * 0.1))
        for regime, given_data, water_depth, discharge in cases:
            with self.subTest(regime=regime):
                settings = KratosMultiphysics.Parameters(f"""{{
                    "inlet_model_part_name": "TestModelPart.Inlet",
                    "regime": "{regime}",
                    {given_data},
                    "water_depth": {water_depth}
                }}""")
                process = apply_hydraulic_inlet_process.ApplyHydraulicInletProcess(self.model, settings)
                process.ExecuteInitializeSolutionStep()
                self.assertAlmostEqual(process.inlet_discharge, discharge, places=12)
                for node in inlet.Nodes:
                    self.assertAlmostEqual(
                        node.GetSolutionStepValue(KratosMultiphysics.DISTANCE), node.Z - water_depth, places=12)
                process.ExecuteFinalizeSolutionStep()

    def testHydraulicInletDischargeCorrection(self):
        # Rectangular channel of width 2 and height 2 meshed with 4x4 cells (spacing 0.5), Q = 1. The velocity is scaled
        # so that the discharge integrated over the wet part is Q: dry nodes of cut elements and no-slip wall nodes (fixed
        # before the inlet) have zero velocity.
        model_part = self.model.CreateModelPart("Rectangle")
        model_part.ProcessInfo[KratosMultiphysics.DOMAIN_SIZE] = 3
        model_part.ProcessInfo[KratosMultiphysics.TIME] = 1.0
        model_part.AddNodalSolutionStepVariable(KratosMultiphysics.VELOCITY)
        model_part.AddNodalSolutionStepVariable(KratosMultiphysics.DISTANCE)
        inlet = model_part.CreateSubModelPart("Inlet")
        properties = model_part.Properties[0]
        divisions = 4
        node_id = lambda j, k: k * (divisions + 1) + j + 1  # j along Y, k along Z
        for k in range(divisions + 1):
            for j in range(divisions + 1):
                model_part.CreateNewNode(node_id(j, k), 0.0, 2.0 * j / divisions, 2.0 * k / divisions)
        inlet.AddNodes(list(range(1, (divisions + 1)**2 + 1)))
        condition_id = 1
        for k in range(divisions):
            for j in range(divisions):
                bottom_left, bottom_right = node_id(j, k), node_id(j + 1, k)
                top_left, top_right = node_id(j, k + 1), node_id(j + 1, k + 1)
                inlet.CreateNewCondition("SurfaceCondition3D3N", condition_id, [bottom_left, top_left, bottom_right], properties)
                inlet.CreateNewCondition("SurfaceCondition3D3N", condition_id + 1, [top_left, top_right, bottom_right], properties)
                condition_id += 2
        for node in inlet.Nodes:
            for variable in (KratosMultiphysics.VELOCITY_X, KratosMultiphysics.VELOCITY_Y,
                             KratosMultiphysics.VELOCITY_Z, KratosMultiphysics.DISTANCE):
                node.AddDof(variable)
        self._add_elements_behind_inlet(model_part)
        fluid_utilities = KratosMultiphysics.FluidDynamicsApplication.FluidAuxiliaryUtilities

        # Cut elements: rows z = 0 and 0.5 wet, row z = 1 dry. The velocity only depends on z:
        # Q = 2*U*(0.5 + 0.25 - 0.25^2) = 1.375*U -> U = 8/11.
        # No-slip: bottom and side walls, the 9 interior nodes carry the discharge with the same (scaled) velocity:
        # Q = 2.15625*U -> U = 32/69.
        discharge = 1.0
        wall_node_ids = [node.Id for node in inlet.Nodes if node.Z == 0.0 or node.Y in (0.0, 2.0)]
        for name, water_depth, walls, expected_velocity in (("cut elements", 0.75, [], 8.0 / 11.0),
                                                            ("no-slip walls", 1.75, wall_node_ids, 32.0 / 69.0)):
            with self.subTest(case=name):
                for node_id_wall in walls:
                    node = inlet.GetNode(node_id_wall)
                    node.SetSolutionStepValue(KratosMultiphysics.VELOCITY, [0.0, 0.0, 0.0])
                    for component in (KratosMultiphysics.VELOCITY_X, KratosMultiphysics.VELOCITY_Y, KratosMultiphysics.VELOCITY_Z):
                        node.Fix(component)
                settings = KratosMultiphysics.Parameters(f"""{{
                    "inlet_model_part_name": "Rectangle.Inlet",
                    "value": {discharge},
                    "water_depth": {water_depth}
                }}""")
                process = apply_hydraulic_inlet_process.ApplyHydraulicInletProcess(self.model, settings)
                process.ExecuteInitializeSolutionStep()
                carrier_velocities = []
                for node in inlet.Nodes:
                    velocity = node.GetSolutionStepValue(KratosMultiphysics.VELOCITY)
                    if node.Z > water_depth or node.Id in walls:
                        self.assertVectorAlmostEqual(velocity, [0.0, 0.0, 0.0], places=12)
                    else:
                        self.assertAlmostEqual(velocity[1], 0.0, places=12)
                        self.assertAlmostEqual(velocity[2], 0.0, places=12)
                        carrier_velocities.append(velocity[0])
                for velocity in carrier_velocities:
                    self.assertAlmostEqual(velocity, expected_velocity, places=12)
                self.assertAlmostEqual(-fluid_utilities.CalculateFlowRateNegativeSkin(
                    inlet, KratosMultiphysics.INLET), discharge, places=12)
                process.ExecuteFinalizeSolutionStep()
                # Only the velocity fixed by the (emulated) no-slip process remains fixed after the step
                for node in inlet.Nodes:
                    self.assertEqual(node.IsFixed(KratosMultiphysics.VELOCITY_X), node.Id in walls)

    def testHydraulicInletSubmerged(self):
        # Inlet line at x = 0 (nodes 1-3 at y = 0, 1, 2, inflow along +x) and one column of triangles up to x = 1 (nodes 4-6).
        model_part = self.model.CreateModelPart("Submerged2D")
        model_part.ProcessInfo[KratosMultiphysics.DOMAIN_SIZE] = 2
        model_part.ProcessInfo[KratosMultiphysics.DELTA_TIME] = 0.1
        for variable in (KratosMultiphysics.VELOCITY, KratosMultiphysics.DISTANCE,
                         KratosMultiphysics.DISTANCE_GRADIENT, KratosMultiphysics.NODAL_AREA):
            model_part.AddNodalSolutionStepVariable(variable)
        for i in range(3):
            model_part.CreateNewNode(i + 1, 0.0, float(i), 0.0)
            model_part.CreateNewNode(i + 4, 1.0, float(i), 0.0)
        properties = model_part.Properties[0]
        for element_id, connectivity in enumerate(([1, 4, 5], [1, 5, 2], [2, 5, 6], [2, 6, 3]), start=1):
            model_part.CreateNewElement("Element2D3N", element_id, connectivity, properties)
        inlet = model_part.CreateSubModelPart("Inlet")
        inlet.AddNodes([1, 2, 3])
        inlet.CreateNewCondition("LineCondition2D2N", 1, [3, 2], properties)
        inlet.CreateNewCondition("LineCondition2D2N", 2, [2, 1], properties)
        self._assign_neighbour_elements(model_part)
        for node in inlet.Nodes:
            for variable in (KratosMultiphysics.VELOCITY_X, KratosMultiphysics.VELOCITY_Y,
                             KratosMultiphysics.VELOCITY_Z, KratosMultiphysics.DISTANCE):
                node.AddDof(variable)
        process = apply_hydraulic_inlet_process.ApplyHydraulicInletProcess(self.model, KratosMultiphysics.Parameters("""{
            "inlet_model_part_name": "Submerged2D.Inlet",
            "value": 1.0,
            "check_submerged": true
        }"""))
        critical_depth = (1.0 / 9.81)**(1.0 / 3.0)

        def run_step(time, inlet_level, downstream_level):
            # Linear free surface between the inlet level (x = 0) and the downstream level (x = 1)
            for node in model_part.Nodes:
                node.SetSolutionStepValue(KratosMultiphysics.DISTANCE, node.Y - (inlet_level if node.X == 0.0 else downstream_level))
            model_part.ProcessInfo[KratosMultiphysics.TIME] = time
            process.ExecuteInitializeSolutionStep()
            level = -inlet.GetNode(1).GetValue(KratosMultiphysics.AUX_DISTANCE)
            process.ExecuteFinalizeSolutionStep()
            return level

        # Water higher downstream: the level rises 1 m/s * dt * (1.5 - h_c) from the critical depth
        level = run_step(1.0, critical_depth, 1.5)
        self.assertTrue(process.inlet_is_submerged)
        self.assertAlmostEqual(level, critical_depth + 0.1 * (1.5 - critical_depth), places=12)

        # Water lower downstream: the level of the previous step (above the critical depth) goes down
        new_level = run_step(2.0, level, 0.2)
        self.assertTrue(process.inlet_is_submerged)
        self.assertAlmostEqual(new_level, level - 0.1 * (level - 0.2), places=12)

        # The submerged check only applies to the subcritical regime
        supercritical_process = apply_hydraulic_inlet_process.ApplyHydraulicInletProcess(self.model, KratosMultiphysics.Parameters("""{
            "inlet_model_part_name": "Submerged2D.Inlet",
            "regime": "supercritical",
            "value": 1.0,
            "water_depth": 0.5,
            "check_submerged": true
        }"""))
        self.assertFalse(supercritical_process.check_submerged)

    def testHydraulicInletInputData(self):
        # Accepted data: subcritical Q or Q + h; supercritical Q + h or h + U. Any other combination raises.
        accepted = {"subcritical": [(True, False, False), (True, True, False)],
                    "supercritical": [(True, True, False), (False, True, True)]}
        for regime, accepted_data in accepted.items():
            for given_data in itertools.product((False, True), repeat=3):
                with self.subTest(regime=regime, given_data=given_data):
                    settings = KratosMultiphysics.Parameters(f"""{{"inlet_model_part_name": "TestModelPart.Inlet", "regime": "{regime}"}}""")
                    for name, value, is_given in zip(("value", "water_depth", "velocity"), (1.0, 0.5, 2.0), given_data):
                        if is_given:
                            settings.AddDouble(name, value)
                    if given_data in accepted_data:
                        apply_hydraulic_inlet_process.ApplyHydraulicInletProcess(self.model, settings)
                    else:
                        with self.assertRaisesRegex(Exception, "provide"):
                            apply_hydraulic_inlet_process.ApplyHydraulicInletProcess(self.model, settings)
        with self.assertRaisesRegex(Exception, "Unknown hydraulic inlet 'regime'"):
            apply_hydraulic_inlet_process.ApplyHydraulicInletProcess(self.model, KratosMultiphysics.Parameters(
                """{"inlet_model_part_name": "TestModelPart.Inlet", "regime": "critical", "value": 1.0}"""))

    def testHydraulicInletInterval(self):
        inlet = self.model.GetModelPart("TestModelPart.Inlet")
        settings = KratosMultiphysics.Parameters("""{
            "inlet_model_part_name": "TestModelPart.Inlet",
            "value": 1.0,
            "water_depth": 0.5,
            "interval": [1.0, 2.0]
        }""")
        process = apply_hydraulic_inlet_process.ApplyHydraulicInletProcess(self.model, settings)
        for time in (0.0, 3.0):
            inlet.ProcessInfo[KratosMultiphysics.TIME] = time
            for node in inlet.Nodes:
                node.SetSolutionStepValue(KratosMultiphysics.VELOCITY, [7.0, 8.0, 9.0])
                node.SetSolutionStepValue(KratosMultiphysics.DISTANCE, 42.0)
            process.ExecuteInitializeSolutionStep()
            self.assertFalse(process.step_is_active)
            for node in inlet.Nodes:
                self.assertVectorAlmostEqual(node.GetSolutionStepValue(KratosMultiphysics.VELOCITY), [7.0, 8.0, 9.0])
                self.assertEqual(node.GetSolutionStepValue(KratosMultiphysics.DISTANCE), 42.0)
                self.assertFalse(node.IsFixed(KratosMultiphysics.VELOCITY_X))
                self.assertFalse(node.IsFixed(KratosMultiphysics.DISTANCE))
            process.ExecuteFinalizeSolutionStep()

if __name__ == '__main__':
    UnitTest.main()
