import KratosMultiphysics.GeoMechanicsApplication as KratosGeo
import KratosMultiphysics.KratosUnittest as KratosUnittest
import KratosGeoMechanicsApplication as bindings


class KratosGeoMechanicsPythonBindingsTests(KratosUnittest.TestCase):
    def test_quasi_newton_strategy(self):
        self.assertIs(KratosGeo.GeoMechanicsQuasiNewtonStrategy, bindings.GeoMechanicsQuasiNewtonStrategy)

    def test_write_scalar_process(self):
        self.assertIs(KratosGeo.ApplyWriteScalarProcess, bindings.ApplyWriteScalarProcess)

    def test_incremental_displacement_components(self):
        self.assertIs(KratosGeo.INCREMENTAL_DISPLACEMENT_X, bindings.INCREMENTAL_DISPLACEMENT_X)
        self.assertIs(KratosGeo.INCREMENTAL_DISPLACEMENT_Y, bindings.INCREMENTAL_DISPLACEMENT_Y)
        self.assertIs(KratosGeo.INCREMENTAL_DISPLACEMENT_Z, bindings.INCREMENTAL_DISPLACEMENT_Z)
