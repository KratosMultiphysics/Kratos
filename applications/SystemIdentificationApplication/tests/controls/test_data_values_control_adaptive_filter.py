import numpy as np
import KratosMultiphysics as Kratos
import KratosMultiphysics.KratosUnittest as kratos_unittest
from KratosMultiphysics.OptimizationApplication.utilities.optimization_problem import OptimizationProblem
from KratosMultiphysics.SystemIdentificationApplication.controls.data_values_control import DataValuesControl

class TestDataValuesControlAdaptiveFilter(kratos_unittest.TestCase):
    """Finite-difference check of the DataValuesControl chain (adaptive explicit filter + projection + MapGradient).

    J(p) = 1/2 sum_i a_i (p_i - t_i)^2 with p = control.GetPhysicalField() after control.Update(psi);
    control.MapGradient({VAR: a * (p - t)}) must be the central difference of J(psi +- delta e_i). The filter uses the
    adaptive radius (C = 3, 2 smoothing iterations) on a graded triangle strip and "consistent_gradients": true.
    Step sweep, max rel. error over all entries (conditions and elements agree to 2 digits):
        identity_projection: delta = 1e-2: 3.9e-11, 1e-3: 5.4e-11, 1e-4: 2.2e-09, 1e-5: 1.2e-08, 1e-6: 6.6e-07
        clamping_projection: delta = 1e-2: 4.5e-05, 1e-3: 4.5e-07, 1e-4: 4.5e-09, 1e-5: 1.7e-10, 1e-6: 2.2e-09
    J is quadratic in psi with the identity projection (round-off only), hence delta = 1e-3 there and 1e-4 otherwise.
    """
    xs = [0.0, 0.1, 0.2, 0.3, 0.5, 0.8, 1.2, 1.7, 2.3, 3.0]

    def _CreateControl(self, container_type: str, variable: Kratos.DoubleVariable, projection_type: str):
        self.model = Kratos.Model()
        model_part = self.model.CreateModelPart("Structure")
        model_part.ProcessInfo[Kratos.DOMAIN_SIZE] = 3
        properties = model_part.CreateNewProperties(1)
        for i, x in enumerate(self.xs):
            model_part.CreateNewNode(2 * i + 1, x, 0.0, 0.0)
            model_part.CreateNewNode(2 * i + 2, x, 0.25, 0.0)
        for i in range(len(self.xs) - 1):
            for j, connectivity in enumerate([[2 * i + 1, 2 * i + 3, 2 * i + 4], [2 * i + 1, 2 * i + 4, 2 * i + 2]]):
                if container_type == "condition":
                    model_part.CreateNewCondition("SurfaceCondition3D3N", 2 * i + j + 1, connectivity, properties)
                else:
                    model_part.CreateNewElement("Element2D3N", 2 * i + j + 1, connectivity, properties)
        entities = model_part.Conditions if container_type == "condition" else model_part.Elements
        for k, entity in enumerate(entities):
            entity.SetValue(variable, 0.4 * np.sin(1.7 * k))

        parameters = Kratos.Parameters("""{
            "control_variable_name"  : "",
            "control_variable_bounds": [-5.0, 5.0],
            "container_type"         : "",
            "filter_settings"        : {
                "filter_type"         : "explicit_filter",
                "filter_function_type": "linear",
                "consistent_gradients": true,
                "filter_radius_settings": {
                    "filter_radius_type"  : "adaptive",
                    "radius_multiplier"   : 3.0,
                    "smoothing_iterations": 2
                }
            },
            "projection_settings": {"type": ""},
            "model_part_names": [{"primal_model_part_name": "Structure", "adjoint_model_part_name": "Structure"}]
        }""")
        parameters["control_variable_name"].SetString(variable.Name())
        parameters["container_type"].SetString(container_type)
        parameters["projection_settings"]["type"].SetString(projection_type)

        optimization_problem = OptimizationProblem()
        control = DataValuesControl("test", self.model, parameters, optimization_problem)
        optimization_problem.AddComponent(control)
        control.Initialize()
        return control, len(entities)

    def _MaxRelativeError(self, container_type: str, variable: Kratos.DoubleVariable, projection_type: str, delta: float) -> float:
        control, n = self._CreateControl(container_type, variable, projection_type)
        radius = control.filter.GetFilterRadius().data
        self.assertGreater(np.ptp(radius), 0.1)
        a = 1.0 + 0.5 * np.cos(np.arange(n))
        t = 0.3 * np.cos(np.arange(n) * 2.1)

        def Set(psi: np.ndarray) -> np.ndarray:
            field = control.GetEmptyField()
            field.data[:] = psi
            control.Update(field)
            return control.GetPhysicalField().data.copy()

        def J(psi: np.ndarray) -> float:
            return 0.5 * float(np.sum(a * (Set(psi) - t) ** 2))

        psi = 0.05 * np.cos(np.arange(n) * 0.9)
        p = Set(psi)
        physical_gradient = control.GetEmptyField()
        physical_gradient.data[:] = a * (p - t)
        gradient = control.MapGradient({variable: physical_gradient}).data.copy()

        errors = []
        for i in range(n):
            e = np.zeros(n)
            e[i] = delta
            fd = (J(psi + e) - J(psi - e)) / (2.0 * delta)
            errors.append(abs(gradient[i] - fd) / max(abs(gradient[i]), 1e-12))
            Set(psi)
        return max(errors)

    def test_FiniteDifference(self):
        for container_type, variable in [("condition", Kratos.PRESSURE), ("element", Kratos.DENSITY)]:
            for projection_type, delta, rel_tol in [("identity_projection", 1e-3, 1e-8), ("clamping_projection", 1e-4, 1e-6)]:
                with self.subTest(container_type=container_type, projection_type=projection_type):
                    self.assertLess(self._MaxRelativeError(container_type, variable, projection_type, delta), rel_tol)

if __name__ == "__main__":
    kratos_unittest.main()
