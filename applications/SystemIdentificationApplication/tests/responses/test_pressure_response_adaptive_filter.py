import math
import numpy as np
import KratosMultiphysics as Kratos
import KratosMultiphysics.KratosUnittest as kratos_unittest
from KratosMultiphysics.kratos_utilities import DeleteFileIfExisting
from KratosMultiphysics.OptimizationApplication.responses.response_routine import ResponseRoutine
from KratosMultiphysics.OptimizationApplication.optimization_analysis import OptimizationAnalysis

class TestPressureResponseAdaptiveFilterChain(kratos_unittest.TestCase):
    """Finite-difference check of the full chain (primal + adjoint FE solve, DataValuesControl, adaptive explicit filter).

    The case of TestPressureDetectionResponse (auxiliary_files_5) with the filter replaced by the adaptive radius
    (C = 3, 2 smoothing iterations, "consistent_gradients": true). Both load conditions share the 1.118 m edge 2-8, so
    both get r = 3 * sqrt(1.25) and the filter matrix is not diagonal. ResponseRoutine.CalculateGradient() (dJ/dpsi)
    is compared with the central difference of ResponseRoutine.CalculateValue(psi +- delta e_i).
    Step sweep (max rel. error): delta = 1e-3: 2.6e-06, 1e-4: 2.6e-08, 1e-5: 2.6e-10, 1e-6: 3.7e-11, 1e-7: 1.5e-10.
    """
    @classmethod
    def setUpClass(cls) -> None:
        with kratos_unittest.WorkFolderScope(".", __file__):
            with open("auxiliary_files_5/optimization_parameters_p_norm.json", "r") as file_input:
                parameters = Kratos.Parameters(file_input.read())
        parameters["controls"][0]["settings"]["filter_settings"] = Kratos.Parameters("""{
            "filter_type"         : "explicit_filter",
            "filter_function_type": "linear",
            "consistent_gradients": true,
            "filter_radius_settings": {
                "filter_radius_type"  : "adaptive",
                "radius_multiplier"   : 3.0,
                "smoothing_iterations": 2
            }
        }""")
        cls.model = Kratos.Model()
        with kratos_unittest.WorkFolderScope(".", __file__):
            cls.analysis = OptimizationAnalysis(cls.model, parameters)
            cls.analysis.Initialize()
            cls.analysis.Check()
        cls.response_routine: ResponseRoutine = cls.analysis.optimization_problem.GetComponent("pressure_response", ResponseRoutine)

    @classmethod
    def tearDownClass(cls) -> None:
        with kratos_unittest.WorkFolderScope(".", __file__):
            DeleteFileIfExisting("auxiliary_files_5/summary.csv")
            DeleteFileIfExisting("Structure.time")

    def _CalculateValue(self, control_field: Kratos.TensorAdaptors.DoubleCombinedTensorAdaptor, psi: np.ndarray) -> float:
        control_field.GetTensorAdaptors()[0].data[:] = psi
        Kratos.TensorAdaptors.DoubleCombinedTensorAdaptor(control_field, perform_collect_data_recursively=False, copy=False).CollectData()
        return self.response_routine.CalculateValue(control_field)

    def _MaxRelativeError(self, delta: float) -> float:
        control_field = self.response_routine.GetMasterControl().GetControlField()
        # non-zero physical pressures: at psi = 0 (p = 0) this case returns an exactly zero gradient
        psi = np.array([0.02, -0.03])
        with kratos_unittest.WorkFolderScope(".", __file__):
            self._CalculateValue(control_field, psi)
            gradient = self.response_routine.CalculateGradient().data.copy()
            errors = []
            for i in range(len(psi)):
                e = np.zeros(len(psi))
                e[i] = delta
                fd = (self._CalculateValue(control_field, psi + e) - self._CalculateValue(control_field, psi - e)) / (2.0 * delta)
                errors.append(abs(gradient[i] - fd) / abs(gradient[i]))
            self._CalculateValue(control_field, psi)
        return max(errors)

    def test_FiniteDifference(self):
        control = self.response_routine.GetMasterControl().GetListOfControls()[0]
        radius = control.filter.GetFilterRadius().data
        self.assertVectorAlmostEqual(radius, [3.0 * math.sqrt(1.25)] * 2, 12)
        self.assertLess(self._MaxRelativeError(1e-5), 1e-6)

if __name__ == "__main__":
    kratos_unittest.main()
