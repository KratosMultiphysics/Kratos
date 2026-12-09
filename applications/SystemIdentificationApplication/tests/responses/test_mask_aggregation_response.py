import numpy as np
import KratosMultiphysics as Kratos
import KratosMultiphysics.OptimizationApplication as KratosOA
import KratosMultiphysics.SystemIdentificationApplication as KratosSI
import KratosMultiphysics.KratosUnittest as UnitTest
from KratosMultiphysics.OptimizationApplication.utilities.optimization_problem import OptimizationProblem
from KratosMultiphysics.OptimizationApplication.utilities.component_data_view import ComponentDataView
from KratosMultiphysics.SystemIdentificationApplication.utilities.sensor_utils import CreateSensors
from KratosMultiphysics.SystemIdentificationApplication.utilities.sensor_utils import SetSensors
from KratosMultiphysics.SystemIdentificationApplication.utilities.sensor_utils import AddMaskStatusController
from KratosMultiphysics.SystemIdentificationApplication.utilities.sensor_utils import GetMaskStatusControllers
from KratosMultiphysics.SystemIdentificationApplication.responses.sensor_localization_response import SensorLocalizationResponse
from KratosMultiphysics.SystemIdentificationApplication.responses.sensor_coverage_response import SensorCoverageResponse
from KratosMultiphysics.SystemIdentificationApplication.responses.mask_aggregation_response import MaskAggregationResponse


class TestMaskAggregationResponse(UnitTest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        cls.model = Kratos.Model()
        cls.domain_model_part = cls.model.CreateModelPart("mask")
        cls.domain_model_part.AddNodalSolutionStepVariable(Kratos.DISPLACEMENT)

        cls.domain_model_part.CreateNewNode(1, 0.0, 0.0, 0.0)
        cls.domain_model_part.CreateNewNode(2, 2.0, 0.0, 0.0)
        cls.domain_model_part.CreateNewNode(3, 4.0, 0.0, 0.0)
        cls.domain_model_part.CreateNewNode(4, 6.0, 0.0, 0.0)
        cls.domain_model_part.CreateNewNode(5, 0.0, 2.0, 0.0)
        cls.domain_model_part.CreateNewNode(6, 2.0, 2.0, 0.0)
        cls.domain_model_part.CreateNewNode(7, 4.0, 2.0, 0.0)
        cls.domain_model_part.CreateNewNode(8, 6.0, 2.0, 0.0)
        cls.domain_model_part.CreateNewNode(9, 0.0, 4.0, 0.0)
        cls.domain_model_part.CreateNewNode(10, 2.0, 4.0, 0.0)
        cls.domain_model_part.CreateNewNode(11, 4.0, 4.0, 0.0)
        cls.domain_model_part.CreateNewNode(12, 6.0, 4.0, 0.0)

        prop = cls.domain_model_part.CreateNewProperties(1)
        cls.domain_model_part.CreateNewElement("Element2D4N", 1, [1, 2, 6, 5], prop)
        cls.domain_model_part.CreateNewElement("Element2D4N", 2, [2, 3, 7, 6], prop)
        cls.domain_model_part.CreateNewElement("Element2D4N", 3, [3, 4, 8, 7], prop)
        cls.domain_model_part.CreateNewElement("Element2D4N", 4, [5, 6, 10, 9], prop)
        cls.domain_model_part.CreateNewElement("Element2D4N", 5, [6, 7, 11, 10], prop)
        cls.domain_model_part.CreateNewElement("Element2D4N", 6, [7, 8, 12, 11], prop)

        for node in cls.domain_model_part.Nodes:
            node.SetSolutionStepValue(Kratos.DISPLACEMENT, [node.Id, node.Id + 1, node.Id + 2])

        parameters = [
            Kratos.Parameters("""{"type": "displacement_sensor", "name": "disp_x_1", "value": 0, "location": [1, 1, 0.0], "direction": [1.0, 0.0, 0.0], "weight": 1.0, "variable_data": {}}"""),
            Kratos.Parameters("""{"type": "displacement_sensor", "name": "disp_x_2", "value": 0, "location": [3, 1, 0.0], "direction": [1.0, 0.0, 0.0], "weight": 1.0, "variable_data": {}}"""),
            Kratos.Parameters("""{"type": "displacement_sensor", "name": "disp_x_3", "value": 0, "location": [3, 3, 0.0], "direction": [1.0, 1.0, 0.0], "weight": 1.0, "variable_data": {}}"""),
            Kratos.Parameters("""{"type": "displacement_sensor", "name": "disp_x_4", "value": 0, "location": [5, 3, 0.0], "direction": [1.0, 1.0, 0.0], "weight": 1.0, "variable_data": {}}""")
        ]

        cls.optimization_problem = OptimizationProblem()
        cls.sensor_model_part = cls.model.CreateModelPart("sensors")
        cls.sensors = CreateSensors(cls.sensor_model_part, cls.domain_model_part, parameters)
        cls.sensor_group_data = ComponentDataView("sensors", cls.optimization_problem)
        SetSensors(cls.sensor_group_data, cls.sensors)

        masks_1 = [
            np.array([1, 1, 0, 1, 1, 0], dtype=np.float64),
            np.array([1, 1, 0, 1, 0, 1], dtype=np.float64),
            np.array([0, 0, 0, 1, 0, 0], dtype=np.float64),
            np.array([0, 0, 1, 0, 1, 1], dtype=np.float64),
        ]
        masks_2 = [
            np.array([0, 1, 1, 0, 1, 0], dtype=np.float64),
            np.array([1, 0, 1, 1, 0, 0], dtype=np.float64),
            np.array([0, 1, 0, 1, 1, 1], dtype=np.float64),
            np.array([1, 0, 0, 0, 1, 1], dtype=np.float64),
        ]
        cls.mask_names = ["mask_exp_1", "mask_exp_2"]
        for mask_name, mask_set in zip(cls.mask_names, [masks_1, masks_2]):
            ta_list = []
            elem_ta = Kratos.TensorAdaptors.VariableTensorAdaptor(cls.domain_model_part.Elements, Kratos.PRESSURE)
            for sensor, mask_vals in zip(cls.sensors, mask_set):
                elem_ta.data[:] = mask_vals
                sensor.AddTensorAdaptor(mask_name, elem_ta.Clone())
                ta_list.append(elem_ta.Clone())
            ms = KratosSI.SensorMaskStatus(cls.sensor_model_part, ta_list, 0)
            kd = KratosSI.SensorMaskStatusKDTree(ms, 100, 0)
            AddMaskStatusController(cls.sensor_group_data, mask_name, ms)
            AddMaskStatusController(cls.sensor_group_data, mask_name, kd)

    def _UpdateAllMasks(self) -> None:
        for mask_name in self.mask_names:
            for ctrl in GetMaskStatusControllers(self.sensor_group_data, mask_name):
                ctrl.Update()

    def _VerifyGradientFD(self, response: MaskAggregationResponse, places: int = 5) -> None:
        ref_value = response.CalculateValue()
        ta = Kratos.TensorAdaptors.VariableTensorAdaptor(self.sensor_model_part.Nodes, Kratos.PRESSURE)
        cta = Kratos.TensorAdaptors.DoubleCombinedTensorAdaptor(
            [ta], perform_collect_data_recursively=False, perform_store_data_recursively=False, copy=False
        )
        response.CalculateGradient({KratosSI.SENSOR_STATUS: cta})
        analytical_grad = cta.GetTensorAdaptors()[0]

        delta = 1e-8
        for i, node in enumerate(self.sensor_model_part.Nodes):
            orig = node.GetValue(KratosSI.SENSOR_STATUS)
            node.SetValue(KratosSI.SENSOR_STATUS, orig + delta)
            self._UpdateAllMasks()
            fd_grad = (response.CalculateValue() - ref_value) / delta
            node.SetValue(KratosSI.SENSOR_STATUS, orig)
            self.assertAlmostEqual(fd_grad, analytical_grad.data[i], places)
        self._UpdateAllMasks()

    def test_LocalizationWeightedSumAndGradient(self):
        for node in self.sensor_model_part.Nodes:
            node.SetValue(KratosSI.SENSOR_STATUS, (node.Id % 4) / 4)
        self._UpdateAllMasks()

        s1 = SensorLocalizationResponse("loc_1", self.model, Kratos.Parameters("""{
            "sensor_group_name": "sensors",
            "sensor_mask_name": "mask_exp_1",
            "boltzmann_beta": 4.0,
            "dissimilarity_settings": {"dissimilarity_type": "constant", "dissimilarity_value": 0.2}
        }"""), self.optimization_problem)
        s2 = SensorLocalizationResponse("loc_2", self.model, Kratos.Parameters("""{
            "sensor_group_name": "sensors",
            "sensor_mask_name": "mask_exp_2",
            "boltzmann_beta": 4.0,
            "dissimilarity_settings": {"dissimilarity_type": "constant", "dissimilarity_value": 0.2}
        }"""), self.optimization_problem)
        s1.Initialize()
        s2.Initialize()

        agg = MaskAggregationResponse("agg_loc_sum", self.model, Kratos.Parameters("""{
            "sensor_group_name": "sensors",
            "sensor_mask_names": ["mask_exp_1", "mask_exp_2"],
            "scenario_weights": [0.3, 0.7],
            "aggregation_method": "weighted_sum",
            "response_template": {
                "type": "sensor_localization_response",
                "module": "KratosMultiphysics.SystemIdentificationApplication.responses",
                "settings": {
                    "boltzmann_beta": 4.0,
                    "dissimilarity_settings": {"dissimilarity_type": "constant", "dissimilarity_value": 0.2}
                }
            }
        }"""), self.optimization_problem)
        self.optimization_problem.AddComponent(agg)
        agg.Initialize()

        self.assertAlmostEqual(agg.CalculateValue(), 0.3 * s1.CalculateValue() + 0.7 * s2.CalculateValue(), 12)
        self._VerifyGradientFD(agg, places=5)
        diag = agg.GetSAADiagnostics()
        self.assertIn("saa_ci95_half_width", diag)
        self.assertIn("grad_split_half_cosine", diag)

    def test_LocalizationBoltzmannAndGradient(self):
        for node in self.sensor_model_part.Nodes:
            node.SetValue(KratosSI.SENSOR_STATUS, (node.Id % 3) / 3)
        self._UpdateAllMasks()

        s1 = SensorLocalizationResponse("loc_b1", self.model, Kratos.Parameters("""{
            "sensor_group_name": "sensors",
            "sensor_mask_name": "mask_exp_1",
            "boltzmann_beta": 4.0,
            "dissimilarity_settings": {"dissimilarity_type": "constant", "dissimilarity_value": 0.2}
        }"""), self.optimization_problem)
        s2 = SensorLocalizationResponse("loc_b2", self.model, Kratos.Parameters("""{
            "sensor_group_name": "sensors",
            "sensor_mask_name": "mask_exp_2",
            "boltzmann_beta": 4.0,
            "dissimilarity_settings": {"dissimilarity_type": "constant", "dissimilarity_value": 0.2}
        }"""), self.optimization_problem)
        s1.Initialize()
        s2.Initialize()

        agg = MaskAggregationResponse("agg_loc_boltz", self.model, Kratos.Parameters("""{
            "sensor_group_name": "sensors",
            "sensor_mask_names": ["mask_exp_1", "mask_exp_2"],
            "aggregation_method": "boltzmann",
            "boltzmann_beta": 6.0,
            "response_template": {
                "type": "sensor_localization_response",
                "module": "KratosMultiphysics.SystemIdentificationApplication.responses",
                "settings": {
                    "boltzmann_beta": 4.0,
                    "dissimilarity_settings": {"dissimilarity_type": "constant", "dissimilarity_value": 0.2}
                }
            }
        }"""), self.optimization_problem)
        agg.Initialize()

        boltz = KratosOA.BoltzmannOperator(6.0)
        boltz.Update(Kratos.DoubleNDData(np.array([s1.CalculateValue(), s2.CalculateValue()], dtype=np.float64)))
        self.assertAlmostEqual(agg.CalculateValue(), boltz.CalculateValue(), 12)
        self._VerifyGradientFD(agg, places=5)

    def test_CoverageWeightedSumAndBoltzmann(self):
        for node in self.sensor_model_part.Nodes:
            node.SetValue(KratosSI.SENSOR_STATUS, (node.Id % 3) / 2)
        self._UpdateAllMasks()

        c1 = SensorCoverageResponse("cov_1", self.model, Kratos.Parameters("""{
            "sensor_group_name": "sensors",
            "sensor_mask_name": "mask_exp_1"
        }"""), self.optimization_problem)
        c2 = SensorCoverageResponse("cov_2", self.model, Kratos.Parameters("""{
            "sensor_group_name": "sensors",
            "sensor_mask_name": "mask_exp_2"
        }"""), self.optimization_problem)
        c1.Initialize()
        c2.Initialize()

        agg_sum = MaskAggregationResponse("agg_cov_sum", self.model, Kratos.Parameters("""{
            "sensor_group_name": "sensors",
            "sensor_mask_names": ["mask_exp_1", "mask_exp_2"],
            "scenario_weights": [0.4, 0.6],
            "aggregation_method": "weighted_sum",
            "response_template": {
                "type": "sensor_coverage_response",
                "module": "KratosMultiphysics.SystemIdentificationApplication.responses",
                "settings": {}
            }
        }"""), self.optimization_problem)
        agg_sum.Initialize()
        self.assertAlmostEqual(agg_sum.CalculateValue(), 0.4 * c1.CalculateValue() + 0.6 * c2.CalculateValue(), 12)
        self._VerifyGradientFD(agg_sum, places=5)

        agg_min = MaskAggregationResponse("agg_cov_min", self.model, Kratos.Parameters("""{
            "sensor_group_name": "sensors",
            "sensor_mask_names": ["mask_exp_1", "mask_exp_2"],
            "aggregation_method": "boltzmann",
            "boltzmann_beta": -5.0,
            "response_template": {
                "type": "sensor_coverage_response",
                "module": "KratosMultiphysics.SystemIdentificationApplication.responses",
                "settings": {}
            }
        }"""), self.optimization_problem)
        agg_min.Initialize()
        boltz = KratosOA.BoltzmannOperator(-5.0)
        boltz.Update(Kratos.DoubleNDData(np.array([c1.CalculateValue(), c2.CalculateValue()], dtype=np.float64)))
        self.assertAlmostEqual(agg_min.CalculateValue(), boltz.CalculateValue(), 12)
        self._VerifyGradientFD(agg_min, places=5)

    def test_AutoDiscoverRegisteredMasks(self):
        for node in self.sensor_model_part.Nodes:
            node.SetValue(KratosSI.SENSOR_STATUS, 0.5)
        self._UpdateAllMasks()

        agg_auto = MaskAggregationResponse("agg_auto", self.model, Kratos.Parameters("""{
            "sensor_group_name": "sensors",
            "aggregation_method": "weighted_sum",
            "response_template": {
                "type": "sensor_coverage_response",
                "module": "KratosMultiphysics.SystemIdentificationApplication.responses",
                "settings": {}
            }
        }"""), self.optimization_problem)
        agg_auto.Initialize()
        self.assertEqual(agg_auto.resolved_mask_names, self.mask_names)
        self._VerifyGradientFD(agg_auto, places=5)


if __name__ == "__main__":
    UnitTest.main()
