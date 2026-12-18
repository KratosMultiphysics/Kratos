import KratosMultiphysics
import KratosMultiphysics.KratosUnittest as KratosUnittest

class TestVariableComponent(KratosUnittest.TestCase):
    def test_GetSourceVariable(self):
        component_variable = KratosMultiphysics.VELOCITY_X
        source_variable = KratosMultiphysics.VELOCITY
        false_source_variable = KratosMultiphysics.DISPLACEMENT
        self.assertEqual(component_variable.GetSourceVariable(), source_variable)
        self.assertNotEqual(component_variable.GetSourceVariable(), false_source_variable)

    def test_AdjointVariable(self):
        KM = KratosMultiphysics
        self.assertTrue(KM.PRESSURE.HasAdjoint())
        self.assertTrue(KM.ACCELERATION.HasAdjoint())
        self.assertEqual(KM.PRESSURE.GetAdjoint(), KM.ADJOINT_PRESSURE)
        self.assertEqual(KM.DISPLACEMENT.GetAdjoint(), KM.ADJOINT_DISPLACEMENT)
        self.assertEqual(KM.DISPLACEMENT_X.GetAdjoint(), KM.ADJOINT_DISPLACEMENT_X)
        self.assertEqual(KM.VELOCITY_Z.GetAdjoint(), KM.ADJOINT_VELOCITY_Z)
        self.assertEqual(KM.ROTATION.GetAdjoint(), KM.ADJOINT_ROTATION)

        # no adjoint to primal link and no adjoint for DENSITY
        self.assertFalse(KM.ADJOINT_DISPLACEMENT.HasAdjoint())
        self.assertFalse(KM.DENSITY.HasAdjoint())
        with self.assertRaisesRegex(RuntimeError, "Adjoint variable for Variable \"DENSITY\" was not assigned"):
            KM.DENSITY.GetAdjoint()

if __name__ == '__main__':
    KratosUnittest.main()
