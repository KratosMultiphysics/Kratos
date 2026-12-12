import os

import KratosMultiphysics.KratosUnittest as KratosUnittest
from KratosMultiphysics.GeoMechanicsApplication.gid_output_file_reader import GiDOutputFileReader
import KratosMultiphysics.GeoMechanicsApplication.run_multiple_stages as run_multiple_stages
import test_helper
from hardening_soil_lab import run_oedometer, run_triaxial
import KratosGeoUnittest
from pathlib import Path

class KratosGeoMechanicsLabElementTests(KratosGeoUnittest.TestCase):
    """
    This class contains some element tests, such as triaxial and oedometer tests.
    """
    def test_hardening_soil_oedometer(self):
        # On elastic unloading the least stress changes direction at this level.
        k0 = 0.4408070965292531
        cross = 200.0 * (k0 - 0.25) / 0.75
        levels = [50, 99.9, 100, 100.1, 200, 150, 100, 75, cross, 50,
                  cross, 75, 100, 150, 200]
        for dimension in (2, 3):
            with self.subTest(dimension=dimension):
                path = run_oedometer("Hostun", levels, initial=25.0, dimension=dimension)
                self._check_specimen(path)
                # Integrated virgin compliance and the exact elastic return
                # with the minimum principal stress resolved on both branches.
                for step, strain in ((1, 0.301806949), (3, 0.686478202), (5, 1.176765037),
                                     (10, 0.887630230), (15, 1.176765037)):
                    self.assertAlmostEqual(path[step]["axial_pct"], strain, delta=1.e-6)
                tangent = 20.0 / (path[4]["axial_pct"] - path[2]["axial_pct"])
                self.assertAlmostEqual(tangent, 16000.0, delta=0.01)
                self.assertAlmostEqual(path[3]["radial_kpa"] / 100.0, k0, delta=1.e-8)
                for row in path[6:]:
                    self.assertAlmostEqual(row["pc_kpa"], path[5]["pc_kpa"], delta=1.e-6)

    def test_hardening_soil_triaxial_drained(self):
        controls = [(300.0, step * 0.001) for step in range(1, 164)]
        controls.extend((300.0, step * 0.001) for step in range(162, 157, -1))
        for dimension in (2, 3):
            with self.subTest(dimension=dimension):
                path = run_triaxial("Hostun", 300.0, controls, dimension=dimension)
                self._check_specimen(path)
                # Independent compliance integration at 2% and analytical
                # strength followed by constant-confinement elastic unloading.
                self.assertAlmostEqual(path[20]["vertical_kpa"] - 300.0, 505.63387, delta=5.0)
                self.assertAlmostEqual(path[20]["volume_pct"], 0.654674, delta=0.02)
                peak = path[-6]
                self.assertAlmostEqual(peak["vertical_kpa"] - 300.0, 761.139611, delta=1.e-5)
                eur = (peak["vertical_kpa"] - path[-1]["vertical_kpa"]) / 0.005
                self.assertAlmostEqual(eur, 60000.0 * 3.0**0.65, delta=1.e-4)
                recovery = peak["volume_pct"] - path[-1]["volume_pct"]
                self.assertAlmostEqual(recovery, 0.3, delta=1.e-7)

    def test_hardening_soil_triaxial_undrained(self):
        # Finite storage from n=0.47 and fluid/grain bulk moduli of 2.2/36 GPa.
        # Compare both meshes with an independent differential compliance solve.
        for cell, q, ratio in ((300.0, 304.482125, 0.485307), (600.0, 586.559422, 0.461806)):
            controls = [(cell, step * 0.0004) for step in range(1, 51)]
            axisymmetric = run_triaxial("Hostun", cell, controls, sealed=True)
            solid = run_triaxial("Hostun", cell, controls, dimension=3, sealed=True)
            for path in (axisymmetric, solid):
                self._check_specimen(path)
                last = path[-1]
                self.assertAlmostEqual(last["vertical_kpa"] - last["radial_kpa"], q, delta=0.01 * q)
                self.assertAlmostEqual(last["excess_kpa"] / cell, ratio, delta=0.01)
                self.assertLess(max(abs(row["water_error"]) for row in path), 1.e-10)
            self.assertEqual(len(axisymmetric), len(solid))
            for left, right in zip(axisymmetric, solid):
                for key in ("radial_kpa", "vertical_kpa", "excess_kpa", "pc_kpa"):
                    self.assertAlmostEqual(left[key], right[key], delta=1.e-6)
                for key in ("axial_pct", "volume_pct", "gamma"):
                    self.assertAlmostEqual(left[key], right[key], delta=1.e-8)

    def _check_specimen(self, path):
        # Recover the prescribed stress, reaction and Biot stress split to
        # 1e-8 of the reference pressure across all integration points.
        for key in ("cell_error_kpa", "load_error_kpa", "vertical_error_kpa",
                    "stress_spread_kpa", "pressure_spread_kpa", "pressure_error_kpa"):
            self.assertLess(max(abs(row[key]) for row in path), 1.e-6, key)
        self.assertLess(max(row["strain_spread"] for row in path), 1.e-10)
        for previous, current in zip(path, path[1:]):
            self.assertGreaterEqual(current["pc_kpa"] + 1.e-8, previous["pc_kpa"])
            self.assertGreaterEqual(current["gamma"] + 1.e-12, previous["gamma"])

    def test_triaxial_drained(self):
        """Regression test for the triaxial experiment on a mohr coulomb model with a constant pore water pressure."""
        file_path = test_helper.get_file_path(os.path.join('test_element_lab', 'test_triaxial', 'drained'))
        expected_disp = test_helper.get_values_from_csv_as_vectors(
            Path(file_path) / "expected_disp.csv",
            ["node_id"],
            ["disp_x", "disp_y", "disp_z"])
        expected_stress = test_helper.get_values_from_csv_as_vectors(
            Path(file_path) / "expected_stress.csv",
            ["element_id", "ip_index"],
            ["stress_xx", "stress_yy", "stress_zz", "stress_xy", "stress_yz", "stress_xz"])
        expected_strain = test_helper.get_values_from_csv_as_vectors(
            Path(file_path) / "expected_strain.csv",
            ["element_id", "ip_index"],
            ["strain_xx", "strain_yy", "strain_zz", "strain_xy", "strain_yz", "strain_xz"])
        self._run_triaxial_regression_test(file_path, 'triaxial_test_output.post.res', expected_disp, expected_stress,
                                           expected_strain, 4)

    def test_triaxial_undrained(self):
        """
        Regression test for the undrained triaxial experiment.
        """
        file_path = test_helper.get_file_path(os.path.join('test_element_lab', 'test_triaxial', 'undrained'))
        expected_disp = test_helper.get_values_from_csv_as_vectors(
            Path(file_path) / "expected_disp.csv",
            ["node_id"],
            ["disp_x", "disp_y", "disp_z"])
        expected_stress = test_helper.get_values_from_csv_as_vectors(
            Path(file_path) / "expected_stress.csv",
            ["element_id", "ip_index"],
            ["stress_xx", "stress_yy", "stress_zz", "stress_xy", "stress_yz", "stress_xz"])
        expected_strain = test_helper.get_values_from_csv_as_vectors(
            Path(file_path) / "expected_strain.csv",
            ["element_id", "ip_index"],
            ["strain_xx", "strain_yy", "strain_zz", "strain_xy", "strain_yz", "strain_xz"])
        self._run_triaxial_regression_test(file_path, 'triaxial_undrained_test_output.post.res', expected_disp,
                                           expected_stress, expected_strain, 4)

    def _run_triaxial_regression_test(self, file_path, output_file_name, expected_displacement, expected_stress, expected_strain, precision_places):
        test_helper.run_kratos(file_path)
        reader = GiDOutputFileReader()
        result = reader.read_output_from(os.path.join(file_path, output_file_name))
        time = 1.0
        node_ids = list(expected_displacement.keys())
        expected_disp = [expected_displacement[node_id] for node_id in node_ids]
        self.assert_nodal_values_at_time(result, "DISPLACEMENT", node_ids, expected_disp, time, precision_places)
        self.assert_integration_point_tensors(result, "CAUCHY_STRESS_TENSOR", expected_stress, time, precision_places)
        self.assert_integration_point_tensors(result, "ENGINEERING_STRAIN_TENSOR", expected_strain, time, precision_places)

    def test_biaxial_drained_linear_elastic(self):
        """Regression test for the biaxial experiment on a model with linear elastic material and a constant pore water pressure."""
        file_path = test_helper.get_file_path(os.path.join('test_element_lab', 'test_biaxial', 'drained', 'linear_elastic'))
        self._run_biaxial_regression_test(file_path, 'biaxial_test_output.post.res', 4)

    def test_biaxial_drained_mohr_coulomb(self):
        """Regression test for the biaxial experiment on a model with Mohr Coulomb material and a constant pore water pressure."""
        file_path = test_helper.get_file_path(os.path.join('test_element_lab', 'test_biaxial', 'drained', 'mohr_coulomb'))
        self._run_biaxial_regression_test(file_path, 'biaxial_test_output.post.res', 4)

    def _run_biaxial_regression_test(self, file_path, output_file_name, precision_places):
        common_file_path = test_helper.get_file_path(
            os.path.join('test_element_lab', 'test_biaxial', 'common'))
        run_multiple_stages.run_stages(
            file_path, 1,
            filename_pattern="ProjectParameters.json",
            input_path=common_file_path)
        reader = GiDOutputFileReader()
        result = reader.read_output_from(os.path.join(file_path, output_file_name))
        time = 1.0

        expected_displacement = test_helper.get_values_from_csv_as_vectors(
            Path(file_path) / "expected_disp.csv",
            ["node_id"],
            ["disp_x", "disp_y", "disp_z"])
        expected_stress = test_helper.get_values_from_csv_as_vectors(
            Path(file_path) / "expected_stress.csv",
            ["element_id", "ip_index"],
            ["stress_xx", "stress_yy", "stress_zz", "stress_xy", "stress_yz", "stress_xz"])
        expected_strain = test_helper.get_values_from_csv_as_vectors(
            Path(file_path) / "expected_strain.csv",
            ["element_id", "ip_index"],
            ["strain_xx", "strain_yy", "strain_zz", "strain_xy", "strain_yz", "strain_xz"])

        self.assert_nodal_values_at_time(result,"DISPLACEMENT", list(expected_displacement.keys()), list(expected_displacement.values()), time, precision_places)
        self.assert_integration_point_tensors(result, "CAUCHY_STRESS_TENSOR", expected_stress, time, precision_places)
        self.assert_integration_point_tensors(result, "ENGINEERING_STRAIN_TENSOR", expected_strain, time, precision_places)

    def test_oedometer_drained(self):
        """Regression test for the oedometer experiment on a linear elastic model with constant pore water pressure."""
        expected_stress_per_ip = [-1e+06/3.0, -1e+06, -1e+06/3.0, 0.0, 0.0, 0.0]
        expected_stress = [expected_stress_per_ip] * 6
        expected_y_displacements = [-0.0208, -0.0417, -0.0625, -0.0833]
        displacement_times = [0.25, 0.5, 0.75, 1.0]
        top_nodes = [7, 8, 9]
        self._run_oedometer_regression_test('drained', 'test_oedometer_output.post.res', expected_stress,
                                            expected_y_displacements, displacement_times, top_nodes, 0, 4)
        
    def _run_oedometer_regression_test(self, stage_name, output_file_name, expected_stress,
                                       expected_y_displacements, displacement_times, top_nodes, precision_places_stress, precision_places_displacement=4):
        """Run the oedometer regression test and validate stress tensors and y-displacements in time."""
        test_name = 'test_oedometer'
        file_path = test_helper.get_file_path(os.path.join('test_element_lab', test_name, stage_name))
        test_helper.run_kratos(file_path)

        reader = GiDOutputFileReader()
        result = reader.read_output_from(os.path.join(file_path, output_file_name))

        self.assert_integration_point_tensors(
            result, "CAUCHY_STRESS_TENSOR",
            self._make_integration_point_tensor_entries(expected_stress, num_elements=2, num_integration_points_per_element=3),
            1.0, precision_places_stress)

        for time, expected_y in zip(displacement_times, expected_y_displacements):
            self.assert_uniform_y_displacement_at_time(result, top_nodes, expected_y, time, precision_places_displacement)

    def test_dss_drained(self):
        """Regression test for the direct simple shear experiment with constant pore water pressure."""
        stage_name = 'drained'
        expected_stress = [[-1.0e+05, -1.0e+05, -1.0e+05, 8.0e+05, 0.0, 0.0]] * 6
        expected_strain = [[0.0, 0.0, 0.0, 0.1, 0.0, 0.0]] * 6
        self._run_dss_regression_test(stage_name, "linear_elastic", "test_dss_output.post.res", expected_stress, 3, expected_strain, 6, time = 1.0)

        expected_stress = [[-205490, -205490, -152745, 88656.5, 0.0, 0.0]] * 6
        expected_strain = [[0.0, 0.0, 0.0, 0.1, 0.0, 0.0]] * 6
        self._run_dss_regression_test(stage_name, "mohr_coulomb", "test_dss_output.post.res", expected_stress, 3, expected_strain, 6, time = 1.0)
    
    def _run_dss_regression_test(self, stage_name, model_name, output_file_name, expected_stress, places_stress, expected_strain, places_strain, time=1.0):
        """Run the direct simple shear regression test and validate stress and strain tensors at given times."""
        test_name = 'test_dss'
        common_file_path = test_helper.get_file_path(os.path.join('test_element_lab', test_name, "common"))
        material_file_path = test_helper.get_file_path(os.path.join('test_element_lab', test_name, stage_name, model_name))
        run_multiple_stages.run_stages(material_file_path, 1, filename_pattern="ProjectParameters.json", input_path=common_file_path)

        reader = GiDOutputFileReader()
        result = reader.read_output_from(os.path.join(material_file_path, output_file_name))

        self.assert_integration_point_tensors(
            result, "CAUCHY_STRESS_TENSOR",
            self._make_integration_point_tensor_entries(expected_stress, num_elements=2, num_integration_points_per_element=3),
            time, places_stress)
        self.assert_integration_point_tensors(
            result, "ENGINEERING_STRAIN_TENSOR",
            self._make_integration_point_tensor_entries(expected_strain, num_elements=2, num_integration_points_per_element=3),
            time, places_strain)
        
    def test_crs_drained(self):
        """Regression test for the CRS experiment with constant pore water pressure."""
        stage_name = 'drained'
        nr_of_phases = 5
        expected_water_pressures = [[0.0] * 9 for _ in range(nr_of_phases)]

        linear_elastic_file_path = test_helper.get_file_path(os.path.join('test_element_lab', 'test_crs', stage_name, 'linear_elastic'))
        expected_stresses = test_helper.get_values_from_csv_grouped(
            Path(linear_elastic_file_path) / "expected_stress.csv",
            ["phase"], ["element_id", "ip_index"],
            ["stress_xx", "stress_yy", "stress_zz", "stress_yz", "stress_xz", "stress_xy"])
        expected_strains = test_helper.get_values_from_csv_grouped(
            Path(linear_elastic_file_path) / "expected_strain.csv",
            ["phase"], ["element_id", "ip_index"],
            ["strain_xx", "strain_yy", "strain_zz", "strain_yz", "strain_xz", "strain_xy"])

        self._run_crs_test_for_model(stage_name, "linear_elastic")
        self._check_crs_results(stage_name, "linear_elastic", nr_of_phases, expected_stresses, expected_strains, expected_water_pressures, delta_stress=1.0)

        mohr_coulomb_file_path = test_helper.get_file_path(os.path.join('test_element_lab', 'test_crs', stage_name, 'mohr_coulomb'))
        expected_stresses = test_helper.get_values_from_csv_grouped(
            Path(mohr_coulomb_file_path) / "expected_stress.csv",
            ["phase"], ["element_id", "ip_index"],
            ["stress_xx", "stress_yy", "stress_zz", "stress_xy", "stress_yz", "stress_xz"])
        expected_strains = test_helper.get_values_from_csv_grouped(
            Path(mohr_coulomb_file_path) / "expected_strain.csv",
            ["phase"], ["element_id", "ip_index"],
            ["strain_xx", "strain_yy", "strain_zz", "strain_xy", "strain_yz", "strain_xz"])

        self._run_crs_test_for_model(stage_name, "mohr_coulomb")
        self._check_crs_results(stage_name, "mohr_coulomb", nr_of_phases, expected_stresses, expected_strains, expected_water_pressures, delta_stress=1.0)

    def _run_crs_test_for_model(self, stage_name, model_name):
        test_name =  "test_crs"
        common_file_path = test_helper.get_file_path(os.path.join('test_element_lab', test_name, "common"))
        material_file_path = test_helper.get_file_path(os.path.join('test_element_lab', test_name, stage_name, model_name))
        run_multiple_stages.run_stages(material_file_path, 1, filename_pattern="ProjectParameters.json", input_path=common_file_path)
    
    def _check_crs_results(self, stage_name, model_name, nr_of_phases, expected_stresses, expected_strains, expected_water_pressures, times = [3600.0, 7200.0, 10800.0, 14400.0, 18000.0], places_stress=None, places_strain=4, places_water_pressure=2, delta_stress = None):
        reader = GiDOutputFileReader()
        file_path = test_helper.get_file_path(Path('test_element_lab') / "test_crs" / stage_name / model_name)
        result = reader.read_output_from(Path(file_path) / "test_crs_output.post.res")
        node_ids = list(range(1, 10))
        for i in range(nr_of_phases):
            self.assert_integration_point_tensors(
                result, "CAUCHY_STRESS_TENSOR", expected_stresses[i+1], times[i], places=places_stress, delta=delta_stress)
            self.assert_integration_point_tensors(
                result, "ENGINEERING_STRAIN_TENSOR", expected_strains[i+1], times[i], places=places_strain)
            self.assert_nodal_values_at_time(result, "WATER_PRESSURE", node_ids, expected_water_pressures[i], times[i], places=places_water_pressure)

    def test_triaxial_comp_6n(self):
        """
        Drained compression triaxial test on Mohr-Coulomb model with axisymmetric 2D6N elements
        It consists of two calculation phases:
        1) apply confining stress of -100 kPa
        2) apply deviatoric stress of -200 kPa
        """
        test_name = 'triaxial_comp_6n'
        project_path = test_helper.get_file_path(os.path.join('test_element_lab', test_name))
        n_stages = 2
        run_multiple_stages.run_stages(project_path, n_stages)
        reader = GiDOutputFileReader()

        result = reader.read_output_from(os.path.join(project_path, "triaxial_comp_6n_stage1.post.res"))
        expected_stress = [[-100.0, -100.0, -100.0, 0.0, 0.0, 0.0]] * 6
        self.assert_integration_point_tensors(
            result, "CAUCHY_STRESS_TENSOR",
            self._make_integration_point_tensor_entries(expected_stress, num_elements=2, num_integration_points_per_element=3),
            time=1.0, delta=0.002)

        result = reader.read_output_from(os.path.join(project_path, "triaxial_comp_6n_stage2.post.res"))
        expected_stress = [[-100.0, -300.0, -100.0, 0.0, 0.0, 0.0]] * 6
        self.assert_integration_point_tensors(
            result, "CAUCHY_STRESS_TENSOR",
            self._make_integration_point_tensor_entries(expected_stress, num_elements=2, num_integration_points_per_element=3),
            time=1.25, delta=0.002)

    def test_schanz_vermeer(self):
        """
        Regression test for unloading and reloading with the pressure-dependent Schanz Vermeer stiffness law
        on the axisymmetric 2D6N triaxial setup.
        """
        project_path = test_helper.get_file_path(os.path.join('test_element_lab', 'triaxial_comp_6n_schanz_vermeer'))

        run_multiple_stages.run_stages(project_path, 2)

        reader = GiDOutputFileReader()

        stage_1_output = reader.read_output_from(os.path.join(project_path, "triaxial_comp_6n_schanz_vermeer_stage1.post.res"))
        stage_2_output = reader.read_output_from(os.path.join(project_path, "triaxial_comp_6n_schanz_vermeer_stage2.post.res"))

        self._assert_average_stress_component(reader, stage_1_output, 1.0, 1, -46.667766, 4)
        self._assert_average_stress_component(reader, stage_2_output, 2.0, 1, -100.01745, 4)

        self._assert_y_displacements_at_time(stage_1_output, 1.0, [1, 2, 6],
                           [ 5.81174e-06, 5.44455e-06, 3.85041e-06], 8)
        self._assert_y_displacements_at_time(stage_2_output, 2.0, [1, 2, 6],
                           [ -5.82745e-06, -5.4599e-06, -3.8529e-06], 8)

    def _assert_average_stress_component(self, reader, output_data, time, component_index, expected_value, places):
        stress_vectors_per_element = reader.element_integration_point_values_at_time("CAUCHY_STRESS_TENSOR", time, output_data)
        component_values = [stress_vector[component_index]
                            for element_stress_vectors in stress_vectors_per_element
                            for stress_vector in element_stress_vectors]

        average_value = sum(component_values) / len(component_values)
        self.assertAlmostEqual(expected_value, average_value, places)

    def _assert_y_displacements_at_time(self, output_data, time, node_ids, expected_y_displacements, places):
        for node_id, expected_y_displacement in zip(node_ids, expected_y_displacements):
            self.assert_uniform_y_displacement_at_time(output_data, [node_id], expected_y_displacement, time, places=places)

    def test_oedometer_ULFEM(self):
        """
        Oedometer test on a linear elastic model with 2D6N elements
        """
        test_name = 'oedometer_ULFEM'
        file_path = test_helper.get_file_path(os.path.join('test_element_lab', test_name))
        simulation = test_helper.run_kratos(file_path)
        effective_stresses = test_helper.get_cauchy_stress_tensor(simulation)
        self._assert_oedometer_effective_stresses(effective_stresses, -1e+06, 2)

        top_node_nbrs = [1, 2]
        output_file = os.path.join(file_path, test_name+'.post.res')
        reader = GiDOutputFileReader()
        result = reader.read_output_from(output_file)

        self.assert_uniform_y_displacement_at_time(result, top_node_nbrs, -0.0099, 0.1, 4)
        self.assert_uniform_y_displacement_at_time(result, top_node_nbrs, -0.0654, 0.7, 4)
        self.assert_uniform_y_displacement_at_time(result, top_node_nbrs, -0.0909, 1.0, 4)

    def test_oedometer_ULFEM_diff_order(self):
        """
        Oedometer test on a linear elastic model with 2D6N with different order elements
        """
        test_name = 'oedometer_ULFEM_diff_order'
        project_path = test_helper.get_file_path(os.path.join('test_element_lab', test_name))
        simulation = test_helper.run_kratos(project_path)
        effective_stresses = test_helper.get_cauchy_stress_tensor(simulation)
        self._assert_oedometer_effective_stresses(effective_stresses, -1e+03, 3)

        output_file = os.path.join(project_path, test_name + '.post.res')
        reader = GiDOutputFileReader()
        result = reader.read_output_from(output_file)
        top_node_nbrs = [1]
        self.assert_uniform_y_displacement_at_time(result, top_node_nbrs, -1e-4, 1.0, 6)

    def _assert_oedometer_effective_stresses(self, effective_stresses, expected_yy, places_yy):
        for element in effective_stresses:
            for integration_point in element:
                self.assertAlmostEqual(0.0, integration_point[0,0], 3)
                self.assertAlmostEqual(expected_yy, integration_point[1,1], places_yy)
                self.assertAlmostEqual(0.0, integration_point[2,2], 3)

    def _make_integration_point_tensor_entries(self, expected_tensors, num_elements, num_integration_points_per_element):
        result = {}
        idx = 0
        for element_id in range(1, num_elements + 1):
            for ip_index in range(num_integration_points_per_element):
                result[(element_id, ip_index)] = expected_tensors[idx]
                idx += 1
        return result 

if __name__ == '__main__':
    KratosUnittest.main()
