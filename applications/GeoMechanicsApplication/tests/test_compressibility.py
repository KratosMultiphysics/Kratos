import os

import KratosMultiphysics as Kratos
import KratosMultiphysics.KratosUnittest as KratosUnittest
from KratosMultiphysics.GeoMechanicsApplication.gid_output_file_reader import GiDOutputFileReader
import test_helper


class KratosGeoMechanicsCompressibilityTests(KratosUnittest.TestCase):
    """
    This class contains simple single-element regression tests, checking the water pressure after a single time step.
    It is a workflow test, which will fail if the additions of right hand side contributions (e.g. compressibility,
    permeability, coupling) are changed.
    """

    def test_compressibility_upw_small_strain(self):
        test_name = 'compressibility_tests/upw_small_strain'
        expected_water_pressure_at_bottom = -52.8066
        self.run_and_assert_water_pressures(expected_water_pressure_at_bottom, test_name)

    def test_compressibility_upw_small_strain_fic(self):
        test_name = 'compressibility_tests/upw_small_strain_fic'
        expected_water_pressure_at_bottom = -59.5895
        self.run_and_assert_water_pressures(expected_water_pressure_at_bottom, test_name)

    def test_compressibility_upw_updated_lagrange_fic(self):
        test_name = 'compressibility_tests/upw_updated_lagrange_fic'
        expected_water_pressure_at_bottom = -59.4597
        self.run_and_assert_water_pressures(expected_water_pressure_at_bottom, test_name)

    def test_compressibility_upw_updated_lagrange(self):
        test_name = 'compressibility_tests/upw_updated_lagrange'
        expected_water_pressure_at_bottom = -52.6811
        self.run_and_assert_water_pressures(expected_water_pressure_at_bottom, test_name)

    def test_compressibility_upw_small_strain_diff_order(self):
        test_name = 'compressibility_tests/upw_small_strain_diff_order'
        self.run_and_assert_water_pressures(-53.97, test_name)

    def test_compressibility_upw_diff_order_updated_lagrange(self):
        test_name = 'compressibility_tests/upw_diff_order_updated_lagrange'
        self.run_and_assert_water_pressures(-53.8404, test_name)

    def test_drained_fic_preserves_hydrostatic_pressure(self):
        for element in ("upw_small_strain_fic", "upw_updated_lagrange_fic"):
            with self.subTest(element=element), KratosUnittest.WorkFolderScope(
                os.path.join("compressibility_tests", element), __file__
            ):
                model = Kratos.Model()
                analysis = test_helper.make_geomechanics_analysis(model, "ProjectParameters.json")
                settings = analysis.project_parameters["solver_settings"]
                settings["residual_relative_tolerance"].SetDouble(1e-12)
                settings["residual_absolute_tolerance"].SetDouble(1e-12)
                analysis.Initialize()
                domain = model["PorousDomain"]
                drainage_type = Kratos.KratosGlobals.GetVariable("GEO_DRAINAGE_TYPE")
                domain.Properties[1][drainage_type] = "DRAINED"
                analysis.RunSolutionLoop()
                analysis.Finalize()

                # The updated Lagrangian mesh moves, so use the current height
                # for the hydrostatic pressure under unit water density.
                top_z = domain.Nodes[5].Z
                for node in domain.Nodes:
                    self.assertAlmostEqual(node.GetSolutionStepValue(Kratos.WATER_PRESSURE),
                                           (node.Z - top_z) * 9.81, delta=1e-9)

    def run_and_assert_water_pressures(self, expected_water_pressure_at_bottom, test_name):
        output_data = self.run_simulation(test_name)
        water_pressures_at_bottom, water_pressures_at_top = self.get_water_pressures(output_data)
        for water_pressure_at_top in water_pressures_at_top:
            self.assertAlmostEqual(water_pressure_at_top, 0.0, 6)
        for water_pressure_at_bottom in water_pressures_at_bottom:
            self.assertAlmostEqual(water_pressure_at_bottom, expected_water_pressure_at_bottom, 4)

    @staticmethod
    def run_simulation(test_name):
        file_path = test_helper.get_file_path(test_name)
        test_helper.run_kratos(file_path)
        output_file_path = os.path.join(file_path, 'output.post.res')
        output_reader = GiDOutputFileReader()
        return output_reader.read_output_from(output_file_path)

    @staticmethod
    def get_water_pressures(output_data):
        top_node_nbrs = [5, 6, 7, 8]
        water_pressures_at_top = GiDOutputFileReader.nodal_values_at_time(
            "WATER_PRESSURE", 1.0, output_data, node_ids=top_node_nbrs
        )
        bottom_node_nbrs = [1, 2, 3, 4]
        water_pressures_at_bottom = GiDOutputFileReader.nodal_values_at_time(
            "WATER_PRESSURE", 1.0, output_data, node_ids=bottom_node_nbrs
        )
        return water_pressures_at_bottom, water_pressures_at_top


if __name__ == '__main__':
    KratosUnittest.main()
