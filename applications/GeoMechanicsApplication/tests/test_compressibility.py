import os

import KratosMultiphysics as Kratos
import KratosMultiphysics.GeoMechanicsApplication as KratosGeo
import KratosMultiphysics.KratosUnittest as KratosUnittest
from KratosMultiphysics.GeoMechanicsApplication.geomechanics_analysis import GeoMechanicsAnalysis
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

    def test_updated_lagrange_node_position_across_stages(self):
        with KratosUnittest.WorkFolderScope('compressibility_tests/upw_updated_lagrange', __file__):
            with open('ProjectParameters.json') as parameter_file:
                parameters = Kratos.Parameters(parameter_file.read())
            parameters.RemoveValue("output_processes")
            parameters["solver_settings"]["time_stepping"]["time_step"].SetDouble(0.5)

            # Prescribe vertical motion of the top face in place of gravity.
            motion = parameters["processes"]["loads_process_list"][0]["Parameters"]
            motion["model_part_name"].SetString("PorousDomain.TopLoad")
            motion["variable_name"].SetString("DISPLACEMENT")
            motion.AddValue("is_fixed", motion["active"])

            for solver, strategy in (("U_Pw", "newton_raphson"),
                                     ("U_Pw", "quasi_newton"),
                                     ("U_Pw", "newton_raphson_with_seepage"),
                                     ("U_Pw", "line_search"),
                                     ("U_Pw", "linear"),
                                     ("geomechanics_U_Pw_solver", "newton_raphson")):
                with self.subTest(solver=solver, strategy=strategy):
                    parameters["solver_settings"]["solver_type"].SetString(solver)
                    parameters["solver_settings"]["strategy_type"].SetString(strategy)
                    self.check_node_position_across_stages(parameters)

    def check_node_position_across_stages(self, parameters):
        model = Kratos.Model()
        stages = [(-0.1, False, 4.9), (0.2, False, 5.1), (-0.1, True, 4.9)]
        for stage, (displacement, reset_totals, expected_z) in enumerate(stages):
            settings = parameters.Clone()
            settings["problem_data"]["start_time"].SetDouble(stage)
            settings["problem_data"]["end_time"].SetDouble(stage + 1)
            settings["solver_settings"]["reset_totals"].SetBool(reset_totals)
            settings["processes"]["loads_process_list"][0]["Parameters"]["value"][2].SetDouble(displacement)
            GeoMechanicsAnalysis(model, settings).Run()

            node = model["PorousDomain"].Nodes[5]
            self.assertAlmostEqual(node.Z0, 5.0)
            self.assertAlmostEqual(node.GetSolutionStepValue(Kratos.DISPLACEMENT_Z), displacement)
            self.assertAlmostEqual(node.GetSolutionStepValue(KratosGeo.TOTAL_DISPLACEMENT_Z), expected_z - 5.0)
            self.assertAlmostEqual(node.Z, expected_z)

    def test_compressibility_upw_small_strain_diff_order(self):
        test_name = 'compressibility_tests/upw_small_strain_diff_order'
        self.run_and_assert_water_pressures(-53.97, test_name)

    def test_compressibility_upw_diff_order_updated_lagrange(self):
        test_name = 'compressibility_tests/upw_diff_order_updated_lagrange'
        self.run_and_assert_water_pressures(-53.8404, test_name)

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
