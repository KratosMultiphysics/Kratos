import numpy as np
import KratosMultiphysics as Kratos
import KratosMultiphysics.KratosUnittest as kratos_unittest
from KratosMultiphysics.OptimizationApplication.utilities.optimization_problem import OptimizationProblem
from KratosMultiphysics.SystemIdentificationApplication.controls.data_values_control import DataValuesControl

def _ReferenceMatrix(entities, radius: np.ndarray) -> np.ndarray:
    """Row-normalised linear-kernel matrix w_ij = max(0, 1 - d_ij / r_i) over entity geometry centers (no damping)."""
    centers = np.array([[c.X, c.Y, c.Z] for c in (entity.GetGeometry().Center() for entity in entities)])
    d = np.linalg.norm(centers[:, None, :] - centers[None, :, :], axis=2)
    w = np.maximum(0.0, 1.0 - d / radius[:, None])
    return w / w.sum(axis=1, keepdims=True)

class TestDataValuesControlAdaptiveFilter(kratos_unittest.TestCase):
    """DataValuesControl chain (adaptive explicit filter + projection + MapGradient) on a graded triangle strip.

    Filter: adaptive radius (C = 3, 2 smoothing iterations), linear kernel, "exact_gradient": true.
    test_IdentityProjectionClosedForm: with the identity projection the chain is linear, so the physical field after
    Update(psi) must equal p0 + A psi (p0 = initial entity values, the control field starts at 0) and
    MapGradient({VAR: y}) must equal A^T y for the test-built matrix A (asserted non-symmetric, so the transpose check
    bites).
    test_ClampingProjectionFiniteDifference: J(p) = 1/2 sum_i a_i (p_i - t_i)^2 with p = GetPhysicalField();
    MapGradient of a * (p - t) must be the central difference of J(psi +- delta e_i). Max rel. error over all entries
    for delta = 1e-2: 9.7e-05, 1e-3: 9.7e-07, 1e-4: 9.8e-09, 1e-5: 3.0e-10, 1e-6: 5.4e-09 (conditions and elements
    agree), so delta = 1e-4.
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
                "exact_gradient"      : true,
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

    def _MaxRelativeError(self, container_type: str, variable: Kratos.DoubleVariable, delta: float) -> float:
        control, n = self._CreateControl(container_type, variable, "clamping_projection")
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
        physical_gradient = control.GetEmptyField()
        physical_gradient.data[:] = a * (Set(psi) - t)
        gradient = control.MapGradient({variable: physical_gradient}).data.copy()

        errors = []
        for i in range(n):
            e = np.zeros(n)
            e[i] = delta
            fd = (J(psi + e) - J(psi - e)) / (2.0 * delta)
            errors.append(abs(gradient[i] - fd) / max(abs(gradient[i]), 1e-12))
        return max(errors)

    def test_IdentityProjectionClosedForm(self):
        for container_type, variable in [("condition", Kratos.PRESSURE), ("element", Kratos.DENSITY)]:
            with self.subTest(container_type=container_type):
                control, n = self._CreateControl(container_type, variable, "identity_projection")
                model_part = self.model["Structure"]
                entities = model_part.Conditions if container_type == "condition" else model_part.Elements
                radius = control.filter.GetFilterRadius().data
                self.assertGreater(np.ptp(radius), 0.1)
                A = _ReferenceMatrix(entities, radius)
                self.assertGreater(np.max(np.abs(A - A.T)), 1e-3)

                p0 = control.GetPhysicalField().data.copy()
                psi = 0.05 * np.cos(np.arange(n) * 0.9) + 0.1
                y = 1.0 + 0.5 * np.sin(np.arange(n) * 1.3)
                field = control.GetEmptyField()
                field.data[:] = psi
                control.Update(field)
                self.assertVectorAlmostEqual(control.GetPhysicalField().data, p0 + A @ psi, 12)

                physical_gradient = control.GetEmptyField()
                physical_gradient.data[:] = y
                self.assertVectorAlmostEqual(control.MapGradient({variable: physical_gradient}).data, A.T @ y, 12)

    def test_ClampingProjectionFiniteDifference(self):
        for container_type, variable in [("condition", Kratos.PRESSURE), ("element", Kratos.DENSITY)]:
            with self.subTest(container_type=container_type):
                self.assertLess(self._MaxRelativeError(container_type, variable, 1e-4), 1e-6)

if __name__ == "__main__":
    kratos_unittest.main()
