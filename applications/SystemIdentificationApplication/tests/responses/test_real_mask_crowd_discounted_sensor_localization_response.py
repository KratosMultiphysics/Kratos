import numpy as np
import KratosMultiphysics as Kratos
import KratosMultiphysics.OptimizationApplication as KratosOA
import KratosMultiphysics.SystemIdentificationApplication as KratosSI
import KratosMultiphysics.KratosUnittest as UnitTest
from KratosMultiphysics.OptimizationApplication.utilities.optimization_problem import OptimizationProblem
from KratosMultiphysics.OptimizationApplication.utilities.component_data_view import ComponentDataView
from KratosMultiphysics.OptimizationApplication.controls.cvar_control import CVaRControl
from KratosMultiphysics.SystemIdentificationApplication.utilities.sensor_utils import CreateSensors
from KratosMultiphysics.SystemIdentificationApplication.utilities.sensor_utils import SetSensors
from KratosMultiphysics.SystemIdentificationApplication.utilities.sensor_utils import AddMaskStatusController
from KratosMultiphysics.SystemIdentificationApplication.utilities.sensor_utils import GetMaskStatusControllers
from KratosMultiphysics.SystemIdentificationApplication.responses.sensor_localization_response import SensorLocalizationResponse
from KratosMultiphysics.SystemIdentificationApplication.responses.crowd_discounted_sensor_localization_response import CrowdDiscountedSensorLocalizationResponse
from KratosMultiphysics.SystemIdentificationApplication.responses.real_mask_crowd_discounted_sensor_localization_response import RealMaskCrowdDiscountedSensorLocalizationResponse
from KratosMultiphysics.SystemIdentificationApplication.utilities.crowding_radius_methods import CrowdingRadiusMethod
from KratosMultiphysics.SystemIdentificationApplication.utilities.crowding_radius_methods import ManualCrowdingRadiusMethod
from KratosMultiphysics.SystemIdentificationApplication.utilities.crowding_radius_methods import KnnPackingCrowdingRadiusMethod
from KratosMultiphysics.SystemIdentificationApplication.utilities.crowding_radius_methods import KnnSpacingCrowdingRadiusMethod
from KratosMultiphysics.SystemIdentificationApplication.utilities.crowding_radius_methods import MaskSimilarityCrowdingRadiusMethod
from KratosMultiphysics.SystemIdentificationApplication.utilities.crowding_radius_methods import CreateCrowdingRadiusMethod
from KratosMultiphysics.SystemIdentificationApplication.utilities.crowding_radius_methods import ComputeKthNearestNeighborDistances
from KratosMultiphysics.SystemIdentificationApplication.responses.mask_aggregation_response import MaskAggregationResponse
from KratosMultiphysics.SystemIdentificationApplication.responses.mask_cvar_response import MaskCVaRResponse


class TestRealMaskCrowdDiscountedSensorLocalizationResponse(UnitTest.TestCase):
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
            Kratos.Parameters("""{"type": "displacement_sensor", "name": "disp_x_1", "value": 0, "location": [1.0, 1.0, 0.0], "direction": [1.0, 0.0, 0.0], "weight": 1.0, "variable_data": {}}"""),
            Kratos.Parameters("""{"type": "displacement_sensor", "name": "disp_x_2", "value": 0, "location": [3.0, 1.0, 0.0], "direction": [1.0, 0.0, 0.0], "weight": 1.0, "variable_data": {}}"""),
            Kratos.Parameters("""{"type": "displacement_sensor", "name": "disp_x_3", "value": 0, "location": [3.0, 3.0, 0.0], "direction": [1.0, 1.0, 0.0], "weight": 1.0, "variable_data": {}}"""),
            Kratos.Parameters("""{"type": "displacement_sensor", "name": "disp_x_4", "value": 0, "location": [5.0, 3.0, 0.0], "direction": [1.0, 1.0, 0.0], "weight": 1.0, "variable_data": {}}""")
        ]

        cls.optimization_problem = OptimizationProblem()
        cls.sensor_model_part = cls.model.CreateModelPart("sensors")
        cls.sensors = CreateSensors(cls.sensor_model_part, cls.domain_model_part, parameters)
        cls.sensor_group_data = ComponentDataView("sensors", cls.optimization_problem)
        SetSensors(cls.sensor_group_data, cls.sensors)

        cls.bin_masks = np.array([
            [1, 1, 0, 1, 1, 0],
            [1, 1, 0, 1, 0, 1],
            [0, 0, 0, 1, 0, 0],
            [0, 0, 1, 0, 1, 1],
        ], dtype=np.float64)
        cls.real_masks_1 = np.array([
            [0.85, 0.85, -0.2, 0.4, 0.1, -0.5],
            [0.15, 0.15, 0.75, 0.3, -0.1, 0.9],
            [-0.4, -0.4, 0.25, 0.95, 0.2, 0.0],
            [0.6, 0.6, 0.0, -0.35, 0.8, 0.55],
        ], dtype=np.float64)
        cls.real_masks_2 = np.array([
            [0.2, 0.9, 0.45, -0.3, 0.7, 0.1],
            [0.8, 0.1, -0.6, 0.5, 0.25, 0.4],
            [0.35, 0.65, 0.9, 0.15, -0.2, 0.85],
            [0.5, 0.0, 0.3, 0.75, 0.6, -0.15],
        ], dtype=np.float64)

        cls.mask_names = ["bin_mask", "real_mask_1", "real_mask_2"]
        for mask_name, mask_set in zip(cls.mask_names, [cls.bin_masks, cls.real_masks_1, cls.real_masks_2]):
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

    def _ResetCrowdingCache(self) -> None:
        unbuffered = self.sensor_group_data.GetUnBufferedData()
        for key in ("crowding_radius_method", "crowding_radius", "spatial_crowding_kernels"):
            if unbuffered.HasValue(key):
                unbuffered.RemoveValue(key)

    def setUp(self) -> None:
        self._ResetCrowdingCache()

    def _UpdateStatusDependents(self) -> None:
        for mask_name in self.mask_names:
            for controller in GetMaskStatusControllers(self.sensor_group_data, mask_name):
                controller.Update()

    def _ComputeNumpyReference(
        self,
        masks_elem_by_sensor: np.ndarray,
        positions: np.ndarray,
        statuses: np.ndarray,
        boltzmann_beta: float,
        required_sensors: float,
        crowding_radius: float,
        crowding_factor: float,
        kernel_type: str,
        alpha: float,
        epsilon: float = 0.02
    ) -> tuple:
        diffs = positions[:, None, :] - positions[None, :, :]
        dists = np.linalg.norm(diffs, axis=-1)
        if crowding_factor > 0.0:
            radii = np.broadcast_to(np.asarray(crowding_radius, dtype=np.float64), (positions.shape[0],))[:, None]
            with np.errstate(divide="ignore", invalid="ignore"):
                if kernel_type == "linear":
                    K = np.where((radii > 0.0) & (dists < radii), (radii - dists) / radii, 0.0)
                elif kernel_type == "smooth_clamper":
                    u = np.clip(1.0 - dists / radii, 0.0, 1.0)
                    K = np.where((radii > 0.0) & (dists < radii), u * u * (3.0 - 2.0 * u), 0.0)
                else:
                    raise ValueError(f"Unsupported kernel in reference helper: {kernel_type}")
            np.fill_diagonal(K, 0.0)
            denom = 1.0 + crowding_factor * (K @ statuses)
            eff_weights = statuses / denom
        else:
            eff_weights = statuses.copy()

        scaled = (masks_elem_by_sensor * eff_weights[None, :]) / np.sqrt(2.0)
        p_uv = np.sum(np.abs(scaled[:, None, :] - scaled[None, :, :]), axis=2)
        x = p_uv / required_sensors
        x_tilde = 1.0 - epsilon * np.logaddexp(0.0, (1.0 - x) / epsilon)
        if abs(alpha) <= 1e-10:
            weights = 1.0 - x_tilde
        else:
            weights = (np.exp(-alpha * x_tilde) - np.exp(-alpha)) / (1.0 - np.exp(-alpha))
        n_elem = masks_elem_by_sensor.shape[0]
        cluster_sizes = np.sum(weights / n_elem, axis=1)
        boltz = KratosOA.BoltzmannOperator(boltzmann_beta)
        boltz.Update(Kratos.DoubleNDData(cluster_sizes.copy()))
        return boltz.CalculateValue(), eff_weights, cluster_sizes

    def test_MatchesBinaryCrowdDiscountedOnBinaryMasks(self):
        statuses = [0.2, 0.85, 0.45, 0.7]
        for node, val in zip(self.sensor_model_part.Nodes, statuses):
            node.SetValue(KratosSI.SENSOR_STATUS, val)
        self._UpdateStatusDependents()

        grad_bin_ta = Kratos.TensorAdaptors.VariableTensorAdaptor(self.sensor_model_part.Nodes, Kratos.PRESSURE)
        grad_real_ta = Kratos.TensorAdaptors.VariableTensorAdaptor(self.sensor_model_part.Nodes, Kratos.PRESSURE)
        cta_bin = Kratos.TensorAdaptors.DoubleCombinedTensorAdaptor([grad_bin_ta], perform_collect_data_recursively=False, perform_store_data_recursively=False, copy=False)
        cta_real = Kratos.TensorAdaptors.DoubleCombinedTensorAdaptor([grad_real_ta], perform_collect_data_recursively=False, perform_store_data_recursively=False, copy=False)

        for alpha in (-5.0, 0.0, 5.0, 20.0):
            bin_resp = CrowdDiscountedSensorLocalizationResponse("bin_ref", self.model, Kratos.Parameters(f"""{{
                "sensor_group_name"         : "sensors",
                "sensor_mask_name"          : "bin_mask",
                "boltzmann_beta"            : 4.0,
                "required_number_of_sensors": {2.0 * np.sqrt(2.0)},
                "epsilon"                   : 0.02,
                "crowding_radius"           : 3.5,
                "crowding_factor"           : 2.0,
                "alpha_settings"            : {{"type": "constant", "value": {alpha}}}
            }}"""), self.optimization_problem)
            real_resp = RealMaskCrowdDiscountedSensorLocalizationResponse("real_ref", self.model, Kratos.Parameters(f"""{{
                "sensor_group_name"         : "sensors",
                "sensor_mask_name"          : "bin_mask",
                "boltzmann_beta"            : 4.0,
                "required_number_of_sensors": 2.0,
                "epsilon"                   : 0.02,
                "crowding_radius_settings"  : {{"type": "manual", "value": 3.5}},
                "crowding_factor"           : 2.0,
                "alpha_settings"            : {{"type": "constant", "value": {alpha}}}
            }}"""), self.optimization_problem)
            bin_resp.Initialize()
            real_resp.Initialize()

            self.assertAlmostEqual(real_resp.CalculateValue(), bin_resp.CalculateValue(), places=12)
            bin_resp.CalculateGradient({KratosSI.SENSOR_STATUS: cta_bin})
            real_resp.CalculateGradient({KratosSI.SENSOR_STATUS: cta_real})
            self.assertTrue(np.allclose(grad_real_ta.data, grad_bin_ta.data, atol=1e-12))
            self.assertTrue(np.allclose(real_resp.utils.GetClusterSizes().data, bin_resp.utils.GetClusterSizes().data, atol=1e-12))
            self.assertTrue(np.allclose(real_resp.utils.GetEffectiveSensorWeights().data, bin_resp.utils.GetEffectiveSensorWeights().data, atol=1e-12))

    def test_MatchesStandardLocalizationOnRealMasksWhenCrowdingDisabled(self):
        statuses = [0.15, 0.85, 0.45, 0.7]
        for node, val in zip(self.sensor_model_part.Nodes, statuses):
            node.SetValue(KratosSI.SENSOR_STATUS, val)
        self._UpdateStatusDependents()

        grad_std_ta = Kratos.TensorAdaptors.VariableTensorAdaptor(self.sensor_model_part.Nodes, Kratos.PRESSURE)
        grad_real_ta = Kratos.TensorAdaptors.VariableTensorAdaptor(self.sensor_model_part.Nodes, Kratos.PRESSURE)
        cta_std = Kratos.TensorAdaptors.DoubleCombinedTensorAdaptor([grad_std_ta], perform_collect_data_recursively=False, perform_store_data_recursively=False, copy=False)
        cta_real = Kratos.TensorAdaptors.DoubleCombinedTensorAdaptor([grad_real_ta], perform_collect_data_recursively=False, perform_store_data_recursively=False, copy=False)

        for req_sensors in (0.5, 2.0, 4.0):
            for alpha in (-5.0, 0.0, 5.0, 20.0):
                std_resp = SensorLocalizationResponse("std_ref", self.model, Kratos.Parameters(f"""{{
                    "sensor_group_name"         : "sensors",
                    "sensor_mask_name"          : "real_mask_1",
                    "boltzmann_beta"            : 4.0,
                    "required_number_of_sensors": {req_sensors * np.sqrt(2.0)},
                    "epsilon"                   : 0.02,
                    "alpha_settings"            : {{"type": "constant", "value": {alpha}}}
                }}"""), self.optimization_problem)
                real_resp = RealMaskCrowdDiscountedSensorLocalizationResponse("real_zero", self.model, Kratos.Parameters(f"""{{
                    "sensor_group_name"         : "sensors",
                    "sensor_mask_name"          : "real_mask_1",
                    "boltzmann_beta"            : 4.0,
                    "required_number_of_sensors": {req_sensors},
                    "epsilon"                   : 0.02,
                    "crowding_radius_settings"  : {{"type": "manual", "value": 3.5}},
                    "crowding_factor"           : 0.0,
                    "alpha_settings"            : {{"type": "constant", "value": {alpha}}}
                }}"""), self.optimization_problem)
                std_resp.Initialize()
                real_resp.Initialize()

                self.assertAlmostEqual(real_resp.CalculateValue(), std_resp.CalculateValue(), places=12)
                std_resp.CalculateGradient({KratosSI.SENSOR_STATUS: cta_std})
                real_resp.CalculateGradient({KratosSI.SENSOR_STATUS: cta_real})
                self.assertTrue(np.allclose(grad_real_ta.data, grad_std_ta.data, atol=1e-12))

    def test_ExactValueAgainstNumpyReferenceOnRealMasks(self):
        statuses = np.array([0.2, 0.9, 0.55, 0.4], dtype=np.float64)
        for node, val in zip(self.sensor_model_part.Nodes, statuses):
            node.SetValue(KratosSI.SENSOR_STATUS, float(val))
        self._UpdateStatusDependents()

        positions = np.array([[n.X, n.Y, n.Z] for n in self.sensor_model_part.Nodes], dtype=np.float64)
        masks_elem_by_sensor = self.real_masks_1.T

        for kernel_type in ("linear", "smooth_clamper"):
            for alpha in (-5.0, 0.0, 5.0):
                resp = RealMaskCrowdDiscountedSensorLocalizationResponse("real_exact", self.model, Kratos.Parameters(f"""{{
                    "sensor_group_name"         : "sensors",
                    "sensor_mask_name"          : "real_mask_1",
                    "boltzmann_beta"            : 3.0,
                    "required_number_of_sensors": 1.5,
                    "epsilon"                   : 0.02,
                    "crowding_radius_settings"  : {{"type": "manual", "value": 3.5}},
                    "crowding_factor"           : 2.0,
                    "kernel_function_type"      : "{kernel_type}",
                    "alpha_settings"            : {{"type": "constant", "value": {alpha}}}
                }}"""), self.optimization_problem)
                resp.Initialize()

                ref_val, ref_eff, ref_clusters = self._ComputeNumpyReference(
                    masks_elem_by_sensor, positions, statuses,
                    3.0, 1.5, 3.5, 2.0, kernel_type, alpha, 0.02
                )
                self.assertAlmostEqual(resp.CalculateValue(), ref_val, places=12)
                self.assertTrue(np.allclose(resp.utils.GetEffectiveSensorWeights().data, ref_eff, atol=1e-12))
                self.assertTrue(np.allclose(resp.utils.GetClusterSizes().data, ref_clusters, atol=1e-12))

    def test_AnalyticalGradientMatchesFiniteDifferenceOnRealMasks(self):
        statuses = [0.0, 0.6, 0.35, 0.85]
        for node, val in zip(self.sensor_model_part.Nodes, statuses):
            node.SetValue(KratosSI.SENSOR_STATUS, val)
        self._UpdateStatusDependents()

        grad_ta = Kratos.TensorAdaptors.VariableTensorAdaptor(self.sensor_model_part.Nodes, Kratos.PRESSURE)
        cta = Kratos.TensorAdaptors.DoubleCombinedTensorAdaptor([grad_ta], perform_collect_data_recursively=False, perform_store_data_recursively=False, copy=False)

        for kernel_type in ("linear", "smooth_clamper", "gaussian"):
            for alpha in (-5.0, 0.0, 5.0, 20.0):
                resp = RealMaskCrowdDiscountedSensorLocalizationResponse("real_fd", self.model, Kratos.Parameters(f"""{{
                    "sensor_group_name"         : "sensors",
                    "sensor_mask_name"          : "real_mask_1",
                    "boltzmann_beta"            : 5.0,
                    "required_number_of_sensors": 1.5,
                    "epsilon"                   : 0.02,
                    "crowding_radius_settings"  : {{"type": "manual", "value": 3.5}},
                    "crowding_factor"           : 2.0,
                    "kernel_function_type"      : "{kernel_type}",
                    "alpha_settings"            : {{"type": "constant", "value": {alpha}}}
                }}"""), self.optimization_problem)
                resp.Initialize()

                ref_val = resp.CalculateValue()
                resp.CalculateGradient({KratosSI.SENSOR_STATUS: cta})
                analytical = grad_ta.data.copy()

                self.assertGreater(abs(analytical[0]), 1e-6)

                for i_sensor, node in enumerate(self.sensor_model_part.Nodes):
                    orig = node.GetValue(KratosSI.SENSOR_STATUS)
                    if orig == 0.0:
                        delta = 1e-7
                        node.SetValue(KratosSI.SENSOR_STATUS, orig + delta)
                        self._UpdateStatusDependents()
                        fd_val = (resp.CalculateValue() - ref_val) / delta
                    else:
                        delta = 1e-6
                        node.SetValue(KratosSI.SENSOR_STATUS, orig + delta)
                        self._UpdateStatusDependents()
                        f_plus = resp.CalculateValue()
                        node.SetValue(KratosSI.SENSOR_STATUS, orig - delta)
                        self._UpdateStatusDependents()
                        f_minus = resp.CalculateValue()
                        fd_val = (f_plus - f_minus) / (2.0 * delta)
                    node.SetValue(KratosSI.SENSOR_STATUS, orig)
                    self.assertAlmostEqual(fd_val, analytical[i_sensor], places=5)
                self._UpdateStatusDependents()

    def _BuildCustomSensorSetup(self, positions: 'list[list[float]]', masks: np.ndarray) -> tuple:
        model = Kratos.Model()
        domain_mp = model.CreateModelPart("mask")
        domain_mp.AddNodalSolutionStepVariable(Kratos.DISPLACEMENT)
        for nid in range(1, 11):
            x = float((nid - 1) % 5)
            y = float((nid - 1) // 5)
            domain_mp.CreateNewNode(nid, x, y, 0.0)
        prop = domain_mp.CreateNewProperties(1)
        domain_mp.CreateNewElement("Element2D4N", 1, [1, 2, 7, 6], prop)
        domain_mp.CreateNewElement("Element2D4N", 2, [2, 3, 8, 7], prop)
        domain_mp.CreateNewElement("Element2D4N", 3, [3, 4, 9, 8], prop)
        domain_mp.CreateNewElement("Element2D4N", 4, [4, 5, 10, 9], prop)
        for node in domain_mp.Nodes:
            node.SetSolutionStepValue(Kratos.DISPLACEMENT, [node.Id, 0.0, 0.0])

        sensor_params = [
            Kratos.Parameters(f"""{{
                "type"         : "displacement_sensor",
                "name"         : "s_{idx}",
                "value"        : 0,
                "location"     : {pos},
                "direction"    : [1.0, 0.0, 0.0],
                "weight"       : 1.0,
                "variable_data": {{}}
            }}""")
            for idx, pos in enumerate(positions)
        ]
        opt_problem = OptimizationProblem()
        sensor_mp = model.CreateModelPart("sensors")
        sensors = CreateSensors(sensor_mp, domain_mp, sensor_params)
        for node in sensor_mp.Nodes:
            node.SetValue(KratosSI.SENSOR_STATUS, 0.0)
        sensor_group_data = ComponentDataView("sensors", opt_problem)
        SetSensors(sensor_group_data, sensors)

        ta_list = []
        elem_ta = Kratos.TensorAdaptors.VariableTensorAdaptor(domain_mp.Elements, Kratos.PRESSURE)
        for sensor, row in zip(sensors, masks):
            elem_ta.data[:] = row
            sensor.AddTensorAdaptor("real_mask", elem_ta.Clone())
            ta_list.append(elem_ta.Clone())
        ms = KratosSI.SensorMaskStatus(sensor_mp, ta_list, 0)
        AddMaskStatusController(sensor_group_data, "real_mask", ms)
        return model, opt_problem, sensor_mp, ms

    def test_CrowdingPenalizesGroupingAndSmearingOnRealMasks(self):
        same_masks = np.array([
            [0.8, 0.2, 0.0, -0.4],
            [0.1, 0.9, 0.5, 0.0],
        ], dtype=np.float64)

        m_grp, opt_grp, mp_grp, ms_grp = self._BuildCustomSensorSetup([[0.5, 0.5, 0.0], [1.0, 0.5, 0.0]], same_masks)
        m_iso, opt_iso, mp_iso, ms_iso = self._BuildCustomSensorSetup([[0.5, 0.5, 0.0], [3.5, 0.5, 0.0]], same_masks)
        for node in mp_grp.Nodes:
            node.SetValue(KratosSI.SENSOR_STATUS, 1.0)
        for node in mp_iso.Nodes:
            node.SetValue(KratosSI.SENSOR_STATUS, 1.0)
        ms_grp.Update()
        ms_iso.Update()

        cfg = """{
            "sensor_group_name"         : "sensors",
            "sensor_mask_name"          : "real_mask",
            "boltzmann_beta"            : 4.0,
            "required_number_of_sensors": 2.0,
            "crowding_radius_settings"  : {"type": "manual", "value": 2.0},
            "crowding_factor"           : 2.0,
            "kernel_function_type"      : "linear",
            "alpha_settings"            : {"type": "constant", "value": 5.0}
        }"""
        resp_grp = RealMaskCrowdDiscountedSensorLocalizationResponse("grp", m_grp, Kratos.Parameters(cfg), opt_grp)
        resp_iso = RealMaskCrowdDiscountedSensorLocalizationResponse("iso", m_iso, Kratos.Parameters(cfg), opt_iso)
        resp_grp.Initialize()
        resp_iso.Initialize()
        self.assertLess(resp_iso.CalculateValue(), resp_grp.CalculateValue())

        dup_masks = np.array([
            [0.9, 0.3, -0.2, 0.0],
            [0.9, 0.3, -0.2, 0.0],
        ], dtype=np.float64)
        m_sm, opt_sm, mp_sm, ms_sm = self._BuildCustomSensorSetup([[0.5, 0.5, 0.0], [0.7, 0.5, 0.0]], dup_masks)
        resp_sm = RealMaskCrowdDiscountedSensorLocalizationResponse("smear", m_sm, Kratos.Parameters(cfg), opt_sm)
        resp_sm.Initialize()

        mp_sm.GetNode(1).SetValue(KratosSI.SENSOR_STATUS, 1.0)
        mp_sm.GetNode(2).SetValue(KratosSI.SENSOR_STATUS, 0.0)
        ms_sm.Update()
        val_crisp = resp_sm.CalculateValue()
        eff_crisp_sum = float(np.sum(resp_sm.utils.GetEffectiveSensorWeights().data))

        mp_sm.GetNode(1).SetValue(KratosSI.SENSOR_STATUS, 0.5)
        mp_sm.GetNode(2).SetValue(KratosSI.SENSOR_STATUS, 0.5)
        ms_sm.Update()
        val_smeared = resp_sm.CalculateValue()
        eff_smeared_sum = float(np.sum(resp_sm.utils.GetEffectiveSensorWeights().data))

        self.assertGreater(eff_crisp_sum, eff_smeared_sum)
        self.assertLess(val_crisp, val_smeared)

    def test_RejectsNonFiniteMasksAndInvalidParameters(self):
        non_finite = np.array([
            [1.0, np.nan, 0.0, 0.0],
            [0.0, 1.0, np.inf, 0.0],
        ], dtype=np.float64)
        m_nf, opt_nf, _, ms_nf = self._BuildCustomSensorSetup([[0.0, 0.0, 0.0], [2.0, 0.0, 0.0]], non_finite)
        ms_nf.Update()
        resp_nf = RealMaskCrowdDiscountedSensorLocalizationResponse("nf", m_nf, Kratos.Parameters("""{
            "sensor_group_name"         : "sensors",
            "sensor_mask_name"          : "real_mask",
            "required_number_of_sensors": 2.0,
            "crowding_radius_settings"  : {"type": "manual", "value": 3.0},
            "crowding_factor"           : 1.0
        }"""), opt_nf)
        with self.assertRaises(RuntimeError):
            resp_nf.Initialize()

        valid_masks = np.array([[0.8, 0.3, 0.0, -0.2], [0.1, 0.9, 0.4, 0.0]], dtype=np.float64)
        m_v, opt_v, mp_v, ms_v = self._BuildCustomSensorSetup([[0.0, 0.0, 0.0], [2.0, 0.0, 0.0]], valid_masks)
        ms_v.Update()
        dist_mat = KratosSI.DistanceMatrix()
        pos_ta = Kratos.TensorAdaptors.NodePositionTensorAdaptor(mp_v.Nodes, Kratos.Configuration.Current)
        pos_ta.CollectData()
        dist_mat.Update(pos_ta)

        fresh_utils = KratosSI.Responses.RealMaskCrowdDiscountedSensorLocalizationResponseUtils(ms_v, dist_mat, 2.0, 1.0, 3.0, 1.0)
        with self.assertRaises(RuntimeError):
            fresh_utils.CalculateGradient(1.0)
        with self.assertRaises(RuntimeError):
            fresh_utils.GetClusterSizes()
        with self.assertRaises(RuntimeError):
            fresh_utils.GetEffectiveSensorWeights()

        mp_v.GetNode(1).SetValue(KratosSI.SENSOR_STATUS, -0.1)
        mp_v.GetNode(2).SetValue(KratosSI.SENSOR_STATUS, 0.5)
        with self.assertRaises(RuntimeError):
            fresh_utils.CalculateValue(1.0)
        mp_v.GetNode(1).SetValue(KratosSI.SENSOR_STATUS, 0.5)

        invalid_configs = [
            '{"sensor_group_name": "sensors", "sensor_mask_name": "real_mask", "required_number_of_sensors": 0.0, "crowding_radius_settings": {"type": "manual", "value": 2.0}}',
            '{"sensor_group_name": "sensors", "sensor_mask_name": "real_mask", "required_number_of_sensors": 1.0, "epsilon": 0.0, "crowding_radius_settings": {"type": "manual", "value": 2.0}}',
            '{"sensor_group_name": "sensors", "sensor_mask_name": "real_mask", "required_number_of_sensors": 1.0, "crowding_factor": -1.0, "crowding_radius_settings": {"type": "manual", "value": 2.0}}',
            '{"sensor_group_name": "sensors", "sensor_mask_name": "real_mask", "required_number_of_sensors": 1.0, "crowding_factor": 0.0, "crowding_radius_settings": {"type": "manual", "value": -1.0}}',
            '{"sensor_group_name": "sensors", "sensor_mask_name": "real_mask", "required_number_of_sensors": 1.0, "crowding_factor": 1.0, "crowding_radius_settings": {"type": "manual", "value": 0.0}}'
        ]
        for cfg in invalid_configs:
            with self.assertRaises(RuntimeError):
                RealMaskCrowdDiscountedSensorLocalizationResponse("bad", m_v, Kratos.Parameters(cfg), opt_v)

        with self.assertRaises(RuntimeError):
            KratosSI.Responses.RealMaskCrowdDiscountedSensorLocalizationResponseUtils(ms_v, dist_mat, 2.0, 0.0, 2.0, 1.0)
        with self.assertRaises(RuntimeError):
            KratosSI.Responses.RealMaskCrowdDiscountedSensorLocalizationResponseUtils(ms_v, dist_mat, 2.0, 1.0, 2.0, 1.0, "unknown_kernel")

    def test_MaskAggregationAndCVaRIntegration(self):
        for node in self.sensor_model_part.Nodes:
            node.SetValue(KratosSI.SENSOR_STATUS, (node.Id % 4) / 4.0 + 0.1)
        self._UpdateStatusDependents()

        r1 = RealMaskCrowdDiscountedSensorLocalizationResponse("real_1", self.model, Kratos.Parameters("""{
            "sensor_group_name": "sensors", "sensor_mask_name": "real_mask_1",
            "boltzmann_beta": 4.0, "required_number_of_sensors": 1.5,
            "crowding_radius_settings": {"type": "manual", "value": 3.5}, "crowding_factor": 1.5,
            "alpha_settings": {"type": "constant", "value": 3.0}
        }"""), self.optimization_problem)
        r2 = RealMaskCrowdDiscountedSensorLocalizationResponse("real_2", self.model, Kratos.Parameters("""{
            "sensor_group_name": "sensors", "sensor_mask_name": "real_mask_2",
            "boltzmann_beta": 4.0, "required_number_of_sensors": 1.5,
            "crowding_radius_settings": {"type": "manual", "value": 3.5}, "crowding_factor": 1.5,
            "alpha_settings": {"type": "constant", "value": 3.0}
        }"""), self.optimization_problem)
        r1.Initialize()
        r2.Initialize()

        agg = MaskAggregationResponse("agg_real", self.model, Kratos.Parameters("""{
            "sensor_group_name" : "sensors",
            "sensor_mask_names" : ["real_mask_1", "real_mask_2"],
            "aggregation_method": "weighted_sum",
            "scenario_weights"  : [0.35, 0.65],
            "response_template" : {
                "type": "real_mask_crowd_discounted_sensor_localization_response",
                "module": "KratosMultiphysics.SystemIdentificationApplication.responses",
                "settings": {
                    "boltzmann_beta": 4.0,
                    "required_number_of_sensors": 1.5,
                    "crowding_radius_settings": {"type": "manual", "value": 3.5},
                    "crowding_factor": 1.5,
                    "alpha_settings": {"type": "constant", "value": 3.0}
                }
            }
        }"""), self.optimization_problem)
        agg.Initialize()
        self.assertAlmostEqual(agg.CalculateValue(), 0.35 * r1.CalculateValue() + 0.65 * r2.CalculateValue(), places=12)

        cvar_ctrl = CVaRControl("real_cvar_ctrl", self.model, Kratos.Parameters("""{}"""), self.optimization_problem)
        self.optimization_problem.AddComponent(cvar_ctrl)
        cvar_ctrl.Initialize()

        cvar_resp = MaskCVaRResponse("cvar_real", self.model, Kratos.Parameters("""{
            "cvar_control_name" : "real_cvar_ctrl",
            "confidence_level"  : 0.75,
            "smoothing_lambda"  : 0.02,
            "sensor_group_name" : "sensors",
            "sensor_mask_names" : ["real_mask_1", "real_mask_2"],
            "response_template" : {
                "type": "real_mask_crowd_discounted_sensor_localization_response",
                "module": "KratosMultiphysics.SystemIdentificationApplication.responses",
                "settings": {
                    "boltzmann_beta": 4.0,
                    "required_number_of_sensors": 1.5,
                    "crowding_radius_settings": {"type": "manual", "value": 3.5},
                    "crowding_factor": 1.5,
                    "alpha_settings": {"type": "constant", "value": 3.0}
                }
            }
        }"""), self.optimization_problem)
        cvar_resp.Initialize()

        cvar_resp.CalculateValue()
        sensor_ta = Kratos.TensorAdaptors.VariableTensorAdaptor(self.sensor_model_part.Nodes, Kratos.PRESSURE)
        sensor_cta = Kratos.TensorAdaptors.DoubleCombinedTensorAdaptor([sensor_ta], perform_collect_data_recursively=False, perform_store_data_recursively=False, copy=False)
        cvar_ta = cvar_ctrl.GetEmptyField()
        cvar_cta = Kratos.TensorAdaptors.DoubleCombinedTensorAdaptor([cvar_ta], perform_collect_data_recursively=False, perform_store_data_recursively=False, copy=False)
        cvar_resp.CalculateGradient({KratosSI.SENSOR_STATUS: sensor_cta, KratosOA.CVAR_THRESHOLD: cvar_cta})
        sensor_grad = sensor_cta.GetTensorAdaptors()[0].data.copy()

        delta = 1e-6
        for i_sensor, node in enumerate(self.sensor_model_part.Nodes):
            orig = node.GetValue(KratosSI.SENSOR_STATUS)
            node.SetValue(KratosSI.SENSOR_STATUS, orig + delta)
            self._UpdateStatusDependents()
            f_plus = cvar_resp.CalculateValue()
            node.SetValue(KratosSI.SENSOR_STATUS, orig - delta)
            self._UpdateStatusDependents()
            f_minus = cvar_resp.CalculateValue()
            node.SetValue(KratosSI.SENSOR_STATUS, orig)
            self.assertAlmostEqual((f_plus - f_minus) / (2.0 * delta), sensor_grad[i_sensor], places=5)
        self._UpdateStatusDependents()

    def test_SharedSpatialCrowdingKernelReusedAcrossResponses(self):
        r1 = RealMaskCrowdDiscountedSensorLocalizationResponse("shared_1", self.model, Kratos.Parameters("""{
            "sensor_group_name": "sensors", "sensor_mask_name": "real_mask_1",
            "boltzmann_beta": 4.0, "required_number_of_sensors": 1.5,
            "crowding_radius_settings": {"type": "manual", "value": 3.5}, "crowding_factor": 1.5, "kernel_function_type": "linear"
        }"""), self.optimization_problem)
        r2 = RealMaskCrowdDiscountedSensorLocalizationResponse("shared_2", self.model, Kratos.Parameters("""{
            "sensor_group_name": "sensors", "sensor_mask_name": "real_mask_2",
            "boltzmann_beta": 4.0, "required_number_of_sensors": 1.5,
            "crowding_radius_settings": {"type": "manual", "value": 3.5}, "crowding_factor": 1.5, "kernel_function_type": "linear"
        }"""), self.optimization_problem)
        r_diff_type = RealMaskCrowdDiscountedSensorLocalizationResponse("diff_type", self.model, Kratos.Parameters("""{
            "sensor_group_name": "sensors", "sensor_mask_name": "real_mask_1",
            "boltzmann_beta": 4.0, "required_number_of_sensors": 1.5,
            "crowding_radius_settings": {"type": "manual", "value": 3.5}, "crowding_factor": 1.5, "kernel_function_type": "smooth_clamper"
        }"""), self.optimization_problem)
        r1.Initialize()
        r2.Initialize()
        r_diff_type.Initialize()

        self.assertIs(r1.crowding_radius_method, r2.crowding_radius_method)
        self.assertIs(r1.crowding_radius, r2.crowding_radius)
        self.assertIs(r1.spatial_crowding_kernel, r2.spatial_crowding_kernel)
        self.assertIs(r1.crowding_radius_method, r_diff_type.crowding_radius_method)
        self.assertIs(r1.crowding_radius, r_diff_type.crowding_radius)
        self.assertIsNot(r1.spatial_crowding_kernel, r_diff_type.spatial_crowding_kernel)

        with self.assertRaises(RuntimeError):
            RealMaskCrowdDiscountedSensorLocalizationResponse("diff_rad", self.model, Kratos.Parameters("""{
                "sensor_group_name": "sensors", "sensor_mask_name": "real_mask_1",
                "boltzmann_beta": 4.0, "required_number_of_sensors": 1.5,
                "crowding_radius_settings": {"type": "manual", "value": 2.5}, "crowding_factor": 1.5, "kernel_function_type": "linear"
            }"""), self.optimization_problem)

        agg = MaskAggregationResponse("agg_shared", self.model, Kratos.Parameters("""{
            "sensor_group_name" : "sensors",
            "sensor_mask_names" : ["real_mask_1", "real_mask_2"],
            "aggregation_method": "boltzmann",
            "boltzmann_beta"    : 10.0,
            "response_template" : {
                "type": "real_mask_crowd_discounted_sensor_localization_response",
                "module": "KratosMultiphysics.SystemIdentificationApplication.responses",
                "settings": {
                    "boltzmann_beta": 4.0,
                    "required_number_of_sensors": 1.5,
                    "crowding_radius_settings": {"type": "manual", "value": 3.5},
                    "crowding_factor": 1.5,
                    "kernel_function_type": "linear"
                }
            }
        }"""), self.optimization_problem)
        agg.Initialize()
        self.assertIs(agg.sub_responses[0].crowding_radius_method, r1.crowding_radius_method)
        self.assertIs(agg.sub_responses[0].spatial_crowding_kernel, agg.sub_responses[1].spatial_crowding_kernel)
        self.assertIs(agg.sub_responses[0].spatial_crowding_kernel, r1.spatial_crowding_kernel)

        neg_ta = Kratos.TensorAdaptors.DoubleTensorAdaptor(self.sensor_model_part.Nodes, Kratos.DoubleNDData([self.sensor_model_part.NumberOfNodes()], -1.0), copy=False)
        pos_ta = Kratos.TensorAdaptors.DoubleTensorAdaptor(self.sensor_model_part.Nodes, Kratos.DoubleNDData([self.sensor_model_part.NumberOfNodes()], 3.5), copy=False)
        with self.assertRaises(RuntimeError):
            KratosSI.SpatialCrowdingKernel(r1.distance_matrix, neg_ta, "linear")
        with self.assertRaises(RuntimeError):
            KratosSI.SpatialCrowdingKernel(r1.distance_matrix, pos_ta, "unknown_kernel")

    def test_KnnCrowdingRadiusEstimationUtilities(self):
        for attr in ("ComputeKthNearestNeighborDistances", "ComputeMedianKthNearestNeighborDistance", "EstimateKnnPackingRadii", "EstimateKnnPackingRadius", "EstimateKnnSpacingRadii", "EstimateKnnSpacingRadius"):
            self.assertFalse(hasattr(KratosSI.SpatialCrowdingKernel, attr))

        # Even count (M = 4) and odd count (M = 5) in 3D.
        for coords in (
            np.array([[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [3.0, 0.0, 0.0], [3.0, 4.0, 0.0]], dtype=np.float64),
            np.array([[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [2.5, 0.5, 0.0], [4.0, 1.0, 0.5], [4.0, 3.0, 1.0]], dtype=np.float64),
        ):
            m = Kratos.Model()
            mp = m.CreateModelPart("cands")
            for idx, (x, y, z) in enumerate(coords, start=1):
                mp.CreateNewNode(idx, float(x), float(y), float(z))
            dm = KratosSI.DistanceMatrix()
            pos = Kratos.TensorAdaptors.NodePositionTensorAdaptor(mp.Nodes, Kratos.Configuration.Current)
            pos.CollectData()
            dm.Update(pos)

            pw = np.linalg.norm(coords[:, None, :] - coords[None, :, :], axis=-1)
            sorted_pw = np.sort(pw, axis=1)
            m_count = coords.shape[0]
            for k in range(1, m_count):
                self.assertTrue(np.allclose(
                    ComputeKthNearestNeighborDistances(dm, k),
                    sorted_pw[:, k],
                    atol=1e-12
                ))

            # Packing radius with target_sensors = 2.0 -> k_pack = floor(M / 2.0).
            k_pack = max(1, min(m_count - 1, int(np.floor(m_count / 2.0))))
            pack_per = KnnPackingCrowdingRadiusMethod(Kratos.Parameters('{"type": "knn_packing", "target_number_of_sensors": 2.0}'))
            pack_med = KnnPackingCrowdingRadiusMethod(Kratos.Parameters('{"type": "knn_packing", "target_number_of_sensors": 2.0, "use_median": true}'))
            self.assertTrue(np.allclose(pack_per.ComputeCrowdingRadius(mp, dm).data, sorted_pw[:, k_pack], atol=1e-12))
            self.assertTrue(np.allclose(pack_med.ComputeCrowdingRadius(mp, dm).data, np.full(m_count, np.median(sorted_pw[:, k_pack])), atol=1e-12))

            # Clamping: target_sensors > M clamps k_pack to 1; target_sensors < 1 clamps k_pack to M - 1.
            pack_high = KnnPackingCrowdingRadiusMethod(Kratos.Parameters(f'{{"type": "knn_packing", "target_number_of_sensors": {float(m_count * 10)}}}'))
            pack_low = KnnPackingCrowdingRadiusMethod(Kratos.Parameters('{"type": "knn_packing", "target_number_of_sensors": 0.25}'))
            self.assertTrue(np.allclose(pack_high.ComputeCrowdingRadius(mp, dm).data, sorted_pw[:, 1], atol=1e-12))
            self.assertTrue(np.allclose(pack_low.ComputeCrowdingRadius(mp, dm).data, sorted_pw[:, m_count - 1], atol=1e-12))

            # Spacing radius = kappa * d_1(i) and kappa * median d_1(i).
            sp_per = KnnSpacingCrowdingRadiusMethod(Kratos.Parameters('{"type": "knn_spacing", "spacing_factor": 2.5}'))
            sp_med = KnnSpacingCrowdingRadiusMethod(Kratos.Parameters('{"type": "knn_spacing", "spacing_factor": 2.5, "use_median": true}'))
            self.assertTrue(np.allclose(sp_per.ComputeCrowdingRadius(mp, dm).data, 2.5 * sorted_pw[:, 1], atol=1e-12))
            self.assertTrue(np.allclose(sp_med.ComputeCrowdingRadius(mp, dm).data, np.full(m_count, 2.5 * np.median(sorted_pw[:, 1])), atol=1e-12))

            with self.assertRaises(RuntimeError):
                ComputeKthNearestNeighborDistances(dm, 0)
            with self.assertRaises(RuntimeError):
                ComputeKthNearestNeighborDistances(dm, m_count)
            with self.assertRaises(RuntimeError):
                KnnPackingCrowdingRadiusMethod(Kratos.Parameters('{"type": "knn_packing", "target_number_of_sensors": 0.0}'))
            with self.assertRaises(RuntimeError):
                KnnSpacingCrowdingRadiusMethod(Kratos.Parameters('{"type": "knn_spacing", "spacing_factor": 0.0}'))

    def test_AutomaticCrowdingRadiusModesInResponse(self):
        for node in self.sensor_model_part.Nodes:
            node.SetValue(KratosSI.SENSOR_STATUS, 0.5)
        self._UpdateStatusDependents()

        self.assertTrue(issubclass(ManualCrowdingRadiusMethod, CrowdingRadiusMethod))
        self.assertTrue(issubclass(KnnPackingCrowdingRadiusMethod, CrowdingRadiusMethod))
        self.assertTrue(issubclass(KnnSpacingCrowdingRadiusMethod, CrowdingRadiusMethod))
        self.assertTrue(issubclass(MaskSimilarityCrowdingRadiusMethod, CrowdingRadiusMethod))
        self.assertIsInstance(CreateCrowdingRadiusMethod(Kratos.Parameters("{}")), ManualCrowdingRadiusMethod)
        self.assertIsInstance(CreateCrowdingRadiusMethod(Kratos.Parameters('{"type": "manual", "value": 2.0}')), ManualCrowdingRadiusMethod)
        self.assertIsInstance(CreateCrowdingRadiusMethod(Kratos.Parameters('{"type": "knn_packing", "target_number_of_sensors": 2.0}')), KnnPackingCrowdingRadiusMethod)
        self.assertIsInstance(CreateCrowdingRadiusMethod(Kratos.Parameters('{"type": "knn_spacing"}')), KnnSpacingCrowdingRadiusMethod)
        self.assertIsInstance(CreateCrowdingRadiusMethod(Kratos.Parameters('{"type": "mask_similarity", "min_radius": 0.5, "max_radius": 3.0}')), MaskSimilarityCrowdingRadiusMethod)
        with self.assertRaises(RuntimeError):
            CreateCrowdingRadiusMethod(Kratos.Parameters('{"type": "invalid"}'))

        # Manual override via crowding_radius_settings.
        r_manual = RealMaskCrowdDiscountedSensorLocalizationResponse("r_manual", self.model, Kratos.Parameters("""{
            "sensor_group_name": "sensors", "sensor_mask_name": "real_mask_1",
            "required_number_of_sensors": 2.0, "crowding_factor": 1.5,
            "crowding_radius_settings": {"type": "manual", "value": 3.5}
        }"""), self.optimization_problem)
        r_manual.Initialize()
        self.assertIsInstance(r_manual.crowding_radius, Kratos.TensorAdaptors.DoubleTensorAdaptor)
        self.assertTrue(np.allclose(r_manual.crowding_radius.data, np.full(4, 3.5), atol=1e-12))

        # Per-sensor knn_packing shared across responses on the same sensor group.
        self._ResetCrowdingCache()
        r_pack_1 = RealMaskCrowdDiscountedSensorLocalizationResponse("r_pack_1", self.model, Kratos.Parameters("""{
            "sensor_group_name": "sensors", "sensor_mask_name": "real_mask_1",
            "required_number_of_sensors": 1.5, "crowding_factor": 1.5,
            "crowding_radius_settings": {"type": "knn_packing", "target_number_of_sensors": 2.0}
        }"""), self.optimization_problem)
        r_pack_2 = RealMaskCrowdDiscountedSensorLocalizationResponse("r_pack_2", self.model, Kratos.Parameters("""{
            "sensor_group_name": "sensors", "sensor_mask_name": "real_mask_2",
            "required_number_of_sensors": 2.0, "crowding_factor": 1.5,
            "crowding_radius_settings": {"type": "knn_packing", "target_number_of_sensors": 2.0}
        }"""), self.optimization_problem)
        r_pack_1.Initialize()
        r_pack_2.Initialize()
        expected_pack_radii = KnnPackingCrowdingRadiusMethod(Kratos.Parameters('{"type": "knn_packing", "target_number_of_sensors": 2.0}')).ComputeCrowdingRadius(self.sensor_model_part, r_pack_1.distance_matrix).data
        self.assertIs(r_pack_1.crowding_radius_method, r_pack_2.crowding_radius_method)
        self.assertIs(r_pack_1.crowding_radius, r_pack_2.crowding_radius)
        self.assertTrue(np.allclose(r_pack_1.crowding_radius.data, expected_pack_radii, atol=1e-12))
        self.assertIs(r_pack_1.spatial_crowding_kernel, r_pack_2.spatial_crowding_kernel)

        # Median knn_packing mode.
        self._ResetCrowdingCache()
        r_pack_med = RealMaskCrowdDiscountedSensorLocalizationResponse("r_pack_med", self.model, Kratos.Parameters("""{
            "sensor_group_name": "sensors", "sensor_mask_name": "real_mask_1",
            "required_number_of_sensors": 2.0, "crowding_factor": 1.5,
            "crowding_radius_settings": {"type": "knn_packing", "target_number_of_sensors": 2.0, "use_median": true}
        }"""), self.optimization_problem)
        r_pack_med.Initialize()
        expected_pack_med = float(np.median(expected_pack_radii))
        self.assertTrue(np.allclose(r_pack_med.crowding_radius.data, np.full(4, expected_pack_med), atol=1e-12))

        # Per-sensor knn_spacing via MaskAggregationResponse.
        self._ResetCrowdingCache()
        agg_sp = MaskAggregationResponse("agg_sp", self.model, Kratos.Parameters("""{
            "sensor_group_name" : "sensors",
            "sensor_mask_names" : ["real_mask_1", "real_mask_2"],
            "aggregation_method": "boltzmann",
            "response_template" : {
                "type": "real_mask_crowd_discounted_sensor_localization_response",
                "module": "KratosMultiphysics.SystemIdentificationApplication.responses",
                "settings": {
                    "required_number_of_sensors": 1.5,
                    "crowding_factor": 1.5,
                    "crowding_radius_settings": {"type": "knn_spacing", "spacing_factor": 1.75}
                }
            }
        }"""), self.optimization_problem)
        agg_sp.Initialize()
        expected_sp_radii = KnnSpacingCrowdingRadiusMethod(Kratos.Parameters('{"type": "knn_spacing", "spacing_factor": 1.75}')).ComputeCrowdingRadius(self.sensor_model_part, r_pack_1.distance_matrix).data
        self.assertIs(agg_sp.sub_responses[0].crowding_radius_method, agg_sp.sub_responses[1].crowding_radius_method)
        self.assertTrue(np.allclose(agg_sp.sub_responses[0].crowding_radius.data, expected_sp_radii, atol=1e-12))
        self.assertIs(agg_sp.sub_responses[0].spatial_crowding_kernel, agg_sp.sub_responses[1].spatial_crowding_kernel)
        self.assertTrue(np.isfinite(agg_sp.CalculateValue()))

        for bad_cfg in (
            '{"sensor_group_name": "sensors", "sensor_mask_name": "real_mask_1", "crowding_radius_settings": {"type": "invalid"}}',
            '{"sensor_group_name": "sensors", "sensor_mask_name": "real_mask_1", "crowding_radius_settings": {"type": "knn_packing", "target_number_of_sensors": 0.0}}',
            '{"sensor_group_name": "sensors", "sensor_mask_name": "real_mask_1", "crowding_radius_settings": {"type": "knn_spacing", "spacing_factor": -1.0}}',
        ):
            with self.assertRaises(RuntimeError):
                RealMaskCrowdDiscountedSensorLocalizationResponse("bad", self.model, Kratos.Parameters(bad_cfg), self.optimization_problem)

    def test_PerSensorCrowdingRadiusAsymmetricKernelAndGradient(self):
        statuses = np.array([0.25, 0.9, 0.45, 0.7], dtype=np.float64)
        for node, val in zip(self.sensor_model_part.Nodes, statuses):
            node.SetValue(KratosSI.SENSOR_STATUS, float(val))
        self._UpdateStatusDependents()

        dm = KratosSI.DistanceMatrix()
        pos_ta = Kratos.TensorAdaptors.NodePositionTensorAdaptor(self.sensor_model_part.Nodes, Kratos.Configuration.Current)
        pos_ta.CollectData()
        dm.Update(pos_ta)
        positions = np.array([[n.X, n.Y, n.Z] for n in self.sensor_model_part.Nodes], dtype=np.float64)
        masks_elem_by_sensor = self.real_masks_1.T
        ms = next(c for c in GetMaskStatusControllers(self.sensor_group_data, "real_mask_1") if isinstance(c, KratosSI.SensorMaskStatus))

        # Non-uniform radii (including a zero entry) produce an asymmetric crowding kernel K_{il} != K_{li}.
        for radii in (
            np.array([1.5, 3.5, 2.5, 5.0], dtype=np.float64),
            np.array([0.0, 3.5, 2.5, 5.0], dtype=np.float64),
        ):
            radii_ta = Kratos.TensorAdaptors.DoubleTensorAdaptor(self.sensor_model_part.Nodes, Kratos.DoubleNDData(radii), copy=False)
            for kernel_type in ("linear", "smooth_clamper"):
                kernel = KratosSI.SpatialCrowdingKernel(dm, radii_ta, kernel_type)
                self.assertIsInstance(kernel.GetCrowdingRadius(), Kratos.TensorAdaptors.DoubleTensorAdaptor)
                self.assertTrue(np.allclose(kernel.GetCrowdingRadius().data, radii, atol=1e-12))

                utils = KratosSI.Responses.RealMaskCrowdDiscountedSensorLocalizationResponseUtils(ms, kernel, 4.0, 1.5, 2.0, 0.02, 0)
                ref_val, ref_eff, ref_clusters = self._ComputeNumpyReference(
                    masks_elem_by_sensor, positions, statuses,
                    4.0, 1.5, radii, 2.0, kernel_type, 5.0, 0.02
                )
                self.assertAlmostEqual(utils.CalculateValue(5.0), ref_val, places=12)
                self.assertTrue(np.allclose(utils.GetEffectiveSensorWeights().data, ref_eff, atol=1e-12))
                self.assertTrue(np.allclose(utils.GetClusterSizes().data, ref_clusters, atol=1e-12))

            # Finite-difference check verifies transpose CSR K^T in ApplyCrowdingChainRule.
            for kernel_type in ("linear", "smooth_clamper", "gaussian"):
                kernel = KratosSI.SpatialCrowdingKernel(dm, radii_ta, kernel_type)
                utils = KratosSI.Responses.RealMaskCrowdDiscountedSensorLocalizationResponseUtils(ms, kernel, 4.0, 1.5, 2.0, 0.02, 0)
                for alpha in (-5.0, 0.0, 5.0):
                    utils.CalculateValue(alpha)
                    analytical = utils.CalculateGradient(alpha).data.copy()
                    delta = 1e-6
                    for i_sensor, node in enumerate(self.sensor_model_part.Nodes):
                        orig = node.GetValue(KratosSI.SENSOR_STATUS)
                        node.SetValue(KratosSI.SENSOR_STATUS, orig + delta)
                        ms.Update()
                        f_plus = utils.CalculateValue(alpha)
                        node.SetValue(KratosSI.SENSOR_STATUS, orig - delta)
                        ms.Update()
                        f_minus = utils.CalculateValue(alpha)
                        node.SetValue(KratosSI.SENSOR_STATUS, orig)
                        self.assertAlmostEqual((f_plus - f_minus) / (2.0 * delta), analytical[i_sensor], places=5)
                    ms.Update()

        # Invalid TensorAdaptor shapes, sizes, or values must raise RuntimeError.
        bad_2d = Kratos.TensorAdaptors.DoubleTensorAdaptor(self.sensor_model_part.Nodes, Kratos.DoubleNDData(np.ones((4, 1), dtype=np.float64)), copy=False)
        bad_size = Kratos.TensorAdaptors.DoubleTensorAdaptor(self.domain_model_part.Elements, Kratos.DoubleNDData(np.ones(6, dtype=np.float64)), copy=False)
        bad_neg = Kratos.TensorAdaptors.DoubleTensorAdaptor(self.sensor_model_part.Nodes, Kratos.DoubleNDData(np.array([1.0, -0.1, 1.0, 1.0])), copy=False)
        bad_nan = Kratos.TensorAdaptors.DoubleTensorAdaptor(self.sensor_model_part.Nodes, Kratos.DoubleNDData(np.array([1.0, np.nan, 1.0, 1.0])), copy=False)
        for bad_ta in (bad_2d, bad_size, bad_neg, bad_nan):
            with self.assertRaises(RuntimeError):
                KratosSI.SpatialCrowdingKernel(dm, bad_ta, "linear")

    def test_MaskSimilarityCrowdingRadiusMethod(self):
        # 4 sensors along x: 0.0, 0.4, 1.5, 4.0 (sensor 3 has no neighbor within max_radius = 2.0).
        positions = [[0.0, 0.5, 0.0], [0.4, 0.5, 0.0], [1.5, 0.5, 0.0], [4.0, 0.5, 0.0]]
        # Scenario 1 (unnormalized): s0 & s1 identical, s2 orthogonal, s3 zero-norm.
        masks_1 = np.array([
            [2.0, 0.0, 0.0, 0.0],
            [4.0, 0.0, 0.0, 0.0],
            [0.0, 3.0, 0.0, 0.0],
            [0.0, 0.0, 0.0, 0.0],
        ], dtype=np.float64)
        model, opt_problem, sensor_mp, ms_1 = self._BuildCustomSensorSetup(positions, masks_1)
        sensor_group_data = ComponentDataView("sensors", opt_problem)

        # Register a second scenario where s0 & s1 are still highly similar (cos = 0.96), s2 orthogonal.
        masks_2 = np.array([
            [1.0, 0.0, 0.0, 0.0],
            [0.96, 0.28, 0.0, 0.0],
            [0.0, 0.0, 1.0, 0.0],
            [0.0, 0.0, 0.0, 1.0],
        ], dtype=np.float64)
        domain_mp = model.GetModelPart("mask")
        ta_list_2 = []
        elem_ta = Kratos.TensorAdaptors.VariableTensorAdaptor(domain_mp.Elements, Kratos.PRESSURE)
        for row in masks_2:
            elem_ta.data[:] = row
            ta_list_2.append(elem_ta.Clone())
        ms_2 = KratosSI.SensorMaskStatus(sensor_mp, ta_list_2, 0)
        AddMaskStatusController(sensor_group_data, "real_mask_2", ms_2)

        dm = KratosSI.DistanceMatrix()
        pos_ta = Kratos.TensorAdaptors.NodePositionTensorAdaptor(sensor_mp.Nodes, Kratos.Configuration.Current)
        pos_ta.CollectData()
        dm.Update(pos_ta)

        # Expected cosine similarity over all masks: (s0, s1) = 0.98 >= 0.9, (s0, s2) = 0.0 < 0.9, (s1, s2) = 0.0 < 0.9.
        # Crossing distances: s0 -> 1.5, s1 -> 1.1, s2 -> 1.1, s3 -> max_radius (2.0).
        method = CreateCrowdingRadiusMethod(Kratos.Parameters("""{
            "type": "mask_similarity", "min_radius": 0.5, "max_radius": 2.0, "similarity_threshold": 0.9
        }"""))
        radii = method.ComputeCrowdingRadius(sensor_mp, dm, sensor_group_data).data
        self.assertTrue(np.allclose(radii, [1.5, 1.1, 1.1, 2.0], atol=1e-12))

        # Clamping to min_radius = 1.2 clamps s1 and s2 from 1.1 up to 1.2.
        method_min = CreateCrowdingRadiusMethod(Kratos.Parameters("""{
            "type": "mask_similarity", "min_radius": 1.2, "max_radius": 2.0, "similarity_threshold": 0.9
        }"""))
        self.assertTrue(np.allclose(method_min.ComputeCrowdingRadius(sensor_mp, dm, sensor_group_data).data, [1.5, 1.2, 1.2, 2.0], atol=1e-12))

        # Filter to real_mask_2 with threshold = 0.99 makes (s0, s1) at d = 0.4 drop below threshold -> clamped to min_radius = 0.5.
        method_sub = CreateCrowdingRadiusMethod(Kratos.Parameters("""{
            "type": "mask_similarity", "min_radius": 0.5, "max_radius": 2.0, "similarity_threshold": 0.99, "sensor_mask_names": ["real_mask_2"]
        }"""))
        self.assertTrue(np.allclose(method_sub.ComputeCrowdingRadius(sensor_mp, dm, sensor_group_data).data, [0.5, 0.5, 1.1, 2.0], atol=1e-12))

        # Integration with MaskAggregationResponse + finite-difference gradient check.
        for node, val in zip(sensor_mp.Nodes, [0.25, 0.8, 0.5, 0.7]):
            node.SetValue(KratosSI.SENSOR_STATUS, val)
        ms_1.Update()
        ms_2.Update()

        agg = MaskAggregationResponse("agg_sim", model, Kratos.Parameters("""{
            "sensor_group_name" : "sensors",
            "sensor_mask_names" : ["real_mask", "real_mask_2"],
            "aggregation_method": "boltzmann",
            "response_template" : {
                "type": "real_mask_crowd_discounted_sensor_localization_response",
                "module": "KratosMultiphysics.SystemIdentificationApplication.responses",
                "settings": {
                    "required_number_of_sensors": 1.5,
                    "crowding_factor": 1.5,
                    "crowding_radius_settings": {"type": "mask_similarity", "min_radius": 0.5, "max_radius": 2.0, "similarity_threshold": 0.9}
                }
            }
        }"""), opt_problem)
        agg.Initialize()
        self.assertIs(agg.sub_responses[0].crowding_radius_method, agg.sub_responses[1].crowding_radius_method)
        self.assertIs(agg.sub_responses[0].crowding_radius, agg.sub_responses[1].crowding_radius)
        self.assertIs(agg.sub_responses[0].spatial_crowding_kernel, agg.sub_responses[1].spatial_crowding_kernel)
        self.assertTrue(np.allclose(agg.sub_responses[0].crowding_radius.data, [1.5, 1.1, 1.1, 2.0], atol=1e-12))

        grad_ta = Kratos.TensorAdaptors.VariableTensorAdaptor(sensor_mp.Nodes, Kratos.PRESSURE)
        cta = Kratos.TensorAdaptors.DoubleCombinedTensorAdaptor([grad_ta], perform_collect_data_recursively=False, perform_store_data_recursively=False, copy=False)
        agg.CalculateValue()
        agg.CalculateGradient({KratosSI.SENSOR_STATUS: cta})
        analytical = grad_ta.data.copy()
        delta = 1e-6
        for i_sensor, node in enumerate(sensor_mp.Nodes):
            orig = node.GetValue(KratosSI.SENSOR_STATUS)
            node.SetValue(KratosSI.SENSOR_STATUS, orig + delta)
            ms_1.Update()
            ms_2.Update()
            f_plus = agg.CalculateValue()
            node.SetValue(KratosSI.SENSOR_STATUS, orig - delta)
            ms_1.Update()
            ms_2.Update()
            f_minus = agg.CalculateValue()
            node.SetValue(KratosSI.SENSOR_STATUS, orig)
            self.assertAlmostEqual((f_plus - f_minus) / (2.0 * delta), analytical[i_sensor], places=5)

        # Invalid parameters and missing sensor_group_data.
        for bad_cfg in (
            '{"type": "mask_similarity", "min_radius": -0.1, "max_radius": 1.0}',
            '{"type": "mask_similarity", "min_radius": 2.0, "max_radius": 1.0}',
            '{"type": "mask_similarity", "min_radius": 0.0, "max_radius": 1.0, "similarity_threshold": 1.1}',
            '{"type": "mask_similarity", "min_radius": 0.0, "max_radius": 1.0, "similarity_threshold": -1.1}',
        ):
            with self.assertRaises(RuntimeError):
                CreateCrowdingRadiusMethod(Kratos.Parameters(bad_cfg))
        with self.assertRaises(RuntimeError):
            CreateCrowdingRadiusMethod(Kratos.Parameters('{"type": "mask_similarity", "min_radius": 0.0, "max_radius": 0.0}')).Check(1.0)
        with self.assertRaises(RuntimeError):
            method.ComputeCrowdingRadius(sensor_mp, dm, None)


if __name__ == '__main__':
    UnitTest.main()
