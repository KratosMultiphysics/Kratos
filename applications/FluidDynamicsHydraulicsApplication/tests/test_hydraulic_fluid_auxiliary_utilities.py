import KratosMultiphysics as Kratos
import KratosMultiphysics.FluidDynamicsHydraulicsApplication as KratosFluidHydraulics
import KratosMultiphysics.KratosUnittest as UnitTest

class HydraulicFluidAuxiliaryUtilitiesTest(UnitTest.TestCase):

    def setUp(self):
        """Generates the model part to work on."""

        # Set up the domain model parts
        self.model = Kratos.Model()
        test_model_part = self.model.CreateModelPart("TestModelPart")
        inlet_model_part = test_model_part.CreateSubModelPart("Inlet")
        test_model_part.ProcessInfo.SetValue(Kratos.DOMAIN_SIZE, 3)

        # Add VELOCITY variable to be used as DOF and DISTANCE
        test_model_part.AddNodalSolutionStepVariable(Kratos.VELOCITY)
        test_model_part.AddNodalSolutionStepVariable(Kratos.DISTANCE)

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
        inlet_model_part.CreateNewCondition("SurfaceCondition3D3N", 1, [1, 2, 4], prop_0)
        inlet_model_part.CreateNewCondition("SurfaceCondition3D3N", 2, [2, 5, 4], prop_0)
        inlet_model_part.CreateNewCondition("SurfaceCondition3D3N", 3, [2, 3, 5], prop_0)
        inlet_model_part.CreateNewCondition("SurfaceCondition3D3N", 4, [3, 6, 5], prop_0)
        inlet_model_part.CreateNewCondition("SurfaceCondition3D3N", 5, [4, 5, 7], prop_0)
        inlet_model_part.CreateNewCondition("SurfaceCondition3D3N", 6, [5, 8, 7], prop_0)
        inlet_model_part.CreateNewCondition("SurfaceCondition3D3N", 7, [5, 6, 8], prop_0)
        inlet_model_part.CreateNewCondition("SurfaceCondition3D3N", 8, [6, 9, 8], prop_0)

    def testCalculateWettedPerimeter(self):

        inlet_skin_model_part = self.model.GetModelPart("TestModelPart.Inlet")
        level_set_z= 0.3
        for node in inlet_skin_model_part.Nodes:
            node.Set(Kratos.INLET, True)
        for condition in inlet_skin_model_part.Conditions:
            condition.Set(Kratos.INLET, True)
        for node in inlet_skin_model_part.Nodes:
            node.SetValue(Kratos.AUX_DISTANCE, node.Z - level_set_z)
        WettedPerimeter= KratosFluidHydraulics.HydraulicFluidAuxiliaryUtilities.CalculateWettedPetimeter(inlet_skin_model_part,Kratos.INLET, Kratos.AUX_DISTANCE, False)
        theoretical_wetted_perimeter= 2.0 +2*(level_set_z)
        self.assertAlmostEqual(WettedPerimeter, theoretical_wetted_perimeter, 12)

    def testCalculateWettedArea(self):

        inlet_skin_model_part = self.model.GetModelPart("TestModelPart.Inlet")
        level_set_z= 0.3
        for node in inlet_skin_model_part.Nodes:
            node.Set(Kratos.INLET, True)
        for condition in inlet_skin_model_part.Conditions:
            condition.Set(Kratos.INLET, True)
        for node in inlet_skin_model_part.Nodes:
            node.SetValue(Kratos.AUX_DISTANCE, node.Z - level_set_z)
        WettedArea= KratosFluidHydraulics.HydraulicFluidAuxiliaryUtilities.CalculateWettedArea(inlet_skin_model_part,Kratos.INLET,Kratos.AUX_DISTANCE, False)
        theoretical_wetted_area= 2.0*(level_set_z)
        self.assertAlmostEqual(WettedArea, theoretical_wetted_area, 12)

    def testCalculateWettedArea2D(self):
        # 2D: the inlet is a vertical line (nodes at y = 0, 1, 2) and the wetted area is the wetted length
        model_part = self.model.CreateModelPart("Inlet2D")
        model_part.ProcessInfo.SetValue(Kratos.DOMAIN_SIZE, 2)
        for i in range(3):
            model_part.CreateNewNode(i + 1, 0.0, float(i), 0.0)
        prop_0 = model_part.Properties[0]
        model_part.CreateNewCondition("LineCondition2D2N", 1, [3, 2], prop_0)
        model_part.CreateNewCondition("LineCondition2D2N", 2, [2, 1], prop_0)
        for condition in model_part.Conditions:
            condition.Set(Kratos.INLET, True)
        for level_set_y in (0.3, 1.4):
            with self.subTest(level=level_set_y):
                for node in model_part.Nodes:
                    node.SetValue(Kratos.AUX_DISTANCE, node.Y - level_set_y)
                WettedArea = KratosFluidHydraulics.HydraulicFluidAuxiliaryUtilities.CalculateWettedArea(model_part, Kratos.INLET, Kratos.AUX_DISTANCE, False)
                self.assertAlmostEqual(WettedArea, level_set_y, 12)

    def _create_w_section(self):
        # Two triangular basins with 1:1 slopes (bed elevations 1, 0, 1, 0, 1 at y = 0, ..., 4) below a top at z = 2
        model_part = self.model.CreateModelPart("WSection")
        model_part.ProcessInfo.SetValue(Kratos.DOMAIN_SIZE, 3)
        for i, bottom in enumerate((1.0, 0.0, 1.0, 0.0, 1.0)):
            model_part.CreateNewNode(i + 1, 0.0, float(i), bottom)
            model_part.CreateNewNode(i + 6, 0.0, float(i), 2.0)
        prop_0 = model_part.Properties[0]
        for i in range(4):
            model_part.CreateNewCondition("SurfaceCondition3D3N", 2 * i + 1, [i + 1, i + 6, i + 2], prop_0)
            model_part.CreateNewCondition("SurfaceCondition3D3N", 2 * i + 2, [i + 6, i + 7, i + 2], prop_0)
        for condition in model_part.Conditions:
            condition.Set(Kratos.INLET, True)
        return model_part

    def testCalculateWettedAreaTwoBasins(self):
        # Below the crest the two basins are wet separately (A = 2*h^2); above it they are joined (A = 2 + 4*(h - 1))
        model_part = self._create_w_section()
        for level_set_z, theoretical_wetted_area in ((0.5, 0.5), (1.5, 4.0)):
            with self.subTest(level=level_set_z):
                for node in model_part.Nodes:
                    node.SetValue(Kratos.AUX_DISTANCE, node.Z - level_set_z)
                WettedArea = KratosFluidHydraulics.HydraulicFluidAuxiliaryUtilities.CalculateWettedArea(model_part, Kratos.INLET, Kratos.AUX_DISTANCE, False)
                self.assertAlmostEqual(WettedArea, theoretical_wetted_area, 12)

    def testCalculateFreeSurfaceWidth(self):
        def create_rectangle():
            inlet = self.model.GetModelPart("TestModelPart.Inlet")
            for condition in inlet.Conditions:
                condition.Set(Kratos.INLET, True)
            return inlet

        def create_trapezoid():
            # Bottom width 2, side slopes 0.5 horizontal / vertical (setUp inlet deformed)
            inlet = create_rectangle()
            for node in inlet.Nodes:
                node.Y = (node.Y - 1.0) * (1.0 + 0.5 * node.Z)
            return inlet

        # Section, inlet, (level, expected width): levels at a row of nodes (1.0, 2.0) and without free surface
        # (dry -0.5, fully submerged 2.5) included for the rectangle
        sections = (
            ("rectangle", create_rectangle, ((-0.5, 0.0), (0.3, 2.0), (1.0, 2.0), (1.3, 2.0), (2.0, 2.0), (2.5, 0.0))),
            ("two basins", self._create_w_section, ((0.5, 2.0), (1.5, 4.0))),
            ("trapezoid", create_trapezoid, ((0.3, 2.3), (1.0, 3.0), (1.7, 3.7))))
        for name, create_inlet, levels in sections:
            inlet = create_inlet()
            for level, expected in levels:
                with self.subTest(section=name, level=level):
                    for node in inlet.Nodes:
                        node.SetValue(Kratos.AUX_DISTANCE, node.Z - level)
                    width = KratosFluidHydraulics.HydraulicFluidAuxiliaryUtilities.CalculateFreeSurfaceWidth(
                        inlet, Kratos.INLET, Kratos.AUX_DISTANCE, False)
                    self.assertAlmostEqual(width, expected, places=12)

    def testApplyOutletInflowLimiter(self):
        inlet_skin_model_part = self.model.GetModelPart("TestModelPart.Inlet")
        for node in inlet_skin_model_part.Nodes:
            node.SetSolutionStepValue(Kratos.VELOCITY, [0.0,0.0,1.0])
            node.SetValue(Kratos.NORMAL,[0.0,0.0,-1.0])

        KratosFluidHydraulics.HydraulicFluidAuxiliaryUtilities.ApplyOutletInflowLimiter(inlet_skin_model_part,Kratos.VELOCITY,Kratos.NORMAL)

        for node in inlet_skin_model_part.Nodes:
            if node.Id==5:
               v=node.GetSolutionStepValue(Kratos.VELOCITY_Z)
        self.assertAlmostEqual(v, 0.0, 12)

if __name__ == '__main__':
    UnitTest.main()