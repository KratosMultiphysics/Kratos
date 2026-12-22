import os

import KratosMultiphysics as Kratos
import KratosMultiphysics.KratosUnittest as KratosUnittest
from KratosMultiphysics.GeoMechanicsApplication import geomechanics_analysis
import test_helper


class KratosGeoMechanicsDiffOrderPressureTests(KratosUnittest.TestCase):
    """
    Columns of different order U-Pw elements (T6, T10 and T15). The storage and coupling terms are switched off
    (zero porosity and Biot coefficient), such that a single step yields the steady-state water pressure, which
    satisfies grad(p) = -rho_w * g. Since the sides and the bottom are impermeable and the water pressure at the top is
    zero, p(y) = rho_w * integral from y to H of g_y(s) ds.

    A uniform gravity results in a linear pressure, which is reproduced exactly by all elements. A gravity that varies
    linearly or quadratically over the depth results in a quadratic or cubic pressure, which is only reproduced
    exactly by elements with a sufficiently high pressure order. The pressures are checked at every node, including
    the nodes without pressure degrees of freedom whose values are interpolated for output.
    """

    height = 2.0
    density_water = 1.0
    gravity = 9.81
    linear_gravity_factor = 0.5
    quadratic_gravity_factor = 0.25

    def test_hydrostatic_column_2D6N(self):
        self.run_and_assert_exact_pressures('hydrostatic_column_2D6N', 23)

    def test_hydrostatic_column_2D10N(self):
        self.run_and_assert_exact_pressures('hydrostatic_column_2D10N', 46)

    def test_hydrostatic_column_2D15N(self):
        self.run_and_assert_exact_pressures('hydrostatic_column_2D15N', 77)

    def test_quadratic_pressure_is_reproduced_by_2D10N(self):
        self.run_and_assert_exact_pressures('hydrostatic_column_2D10N', 46, gravity_variation='linear')

    def test_quadratic_pressure_is_reproduced_by_2D15N(self):
        self.run_and_assert_exact_pressures('hydrostatic_column_2D15N', 77, gravity_variation='linear')

    def test_quadratic_pressure_is_not_reproduced_by_2D6N(self):
        self.run_and_assert_inexact_pressures('hydrostatic_column_2D6N', gravity_variation='linear')

    def test_cubic_pressure_is_reproduced_by_2D15N(self):
        self.run_and_assert_exact_pressures('hydrostatic_column_2D15N', 77, gravity_variation='quadratic')

    def test_cubic_pressure_is_not_reproduced_by_2D10N(self):
        self.run_and_assert_inexact_pressures('hydrostatic_column_2D10N', gravity_variation='quadratic')

    def run_and_assert_exact_pressures(self, test_name, expected_number_of_nodes, gravity_variation=None):
        model = self.run_simulation(test_name, gravity_variation)

        nodes = model.GetModelPart('PorousDomain').Nodes
        self.assertEqual(len(nodes), expected_number_of_nodes)
        for node in nodes:
            self.assertAlmostEqual(node.GetSolutionStepValue(Kratos.WATER_PRESSURE),
                                   self.expected_water_pressure(node.Y0, gravity_variation), 6,
                                   msg=f"{test_name}: node {node.Id} at y = {node.Y0}")

    def run_and_assert_inexact_pressures(self, test_name, gravity_variation):
        # Guards that the exact checks are sensitive to the order of the pressure field
        model = self.run_simulation(test_name, gravity_variation)

        nodes = model.GetModelPart('PorousDomain').Nodes
        maximum_error = max(abs(node.GetSolutionStepValue(Kratos.WATER_PRESSURE) -
                                self.expected_water_pressure(node.Y0, gravity_variation)) for node in nodes)
        self.assertGreater(maximum_error, 1.0e-3)

    def run_simulation(self, test_name, gravity_variation):
        file_path = test_helper.get_file_path(os.path.join('diff_order_pressure_tests', test_name))
        with open(os.path.join(file_path, 'ProjectParameters.json'), 'r') as parameter_file:
            parameters = Kratos.Parameters(parameter_file.read())
        if gravity_variation:
            self.replace_gravity_by_depth_dependent_gravity(parameters, gravity_variation)

        model = Kratos.Model()
        cwd = os.getcwd()
        os.chdir(file_path)
        try:
            geomechanics_analysis.GeoMechanicsAnalysis(model, parameters).Run()
        finally:
            os.chdir(cwd)

        return model

    def replace_gravity_by_depth_dependent_gravity(self, parameters, gravity_variation):
        factors = {'linear': f'(1 + {self.linear_gravity_factor} * y)',
                   'quadratic': f'(1 + {self.quadratic_gravity_factor} * y * y)'}
        load_process = Kratos.Parameters(f"""{{
            "python_module": "assign_vector_variable_process",
            "kratos_module": "KratosMultiphysics",
            "process_name":  "AssignVectorVariableProcess",
            "Parameters":    {{
                "model_part_name": "PorousDomain.Soil",
                "variable_name":   "VOLUME_ACCELERATION",
                "value":           [0.0, "-{self.gravity} * {factors[gravity_variation]}", 0.0],
                "constrained":     false
            }}
        }}""")
        processes = parameters["processes"]
        processes.RemoveValue("loads_process_list")
        processes.AddEmptyArray("loads_process_list")
        processes["loads_process_list"].Append(load_process)

    def expected_water_pressure(self, y, gravity_variation):
        # p(y) = rho_w * integral from y to H of g_y(s) ds, with g_y(s) = -g * (1 + a * s) or -g * (1 + b * s^2)
        h = self.height
        depth_integral = h - y
        if gravity_variation == 'linear':
            depth_integral += self.linear_gravity_factor * (h ** 2 - y ** 2) / 2
        elif gravity_variation == 'quadratic':
            depth_integral += self.quadratic_gravity_factor * (h ** 3 - y ** 3) / 3
        return -self.density_water * self.gravity * depth_integral


if __name__ == '__main__':
    KratosUnittest.main()
