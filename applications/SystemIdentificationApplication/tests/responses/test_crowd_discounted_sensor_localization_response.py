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
from KratosMultiphysics.SystemIdentificationApplication.responses.crowd_discounted_sensor_localization_response import CrowdDiscountedSensorLocalizationResponse
from KratosMultiphysics.SystemIdentificationApplication.responses.mask_aggregation_response import MaskAggregationResponse


class TestCrowdDiscountedSensorLocalizationResponse(UnitTest.TestCase):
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

        cls.masks_1 = np.array([
            [1, 1, 0, 1, 1, 0],
            [1, 1, 0, 1, 0, 1],
            [0, 0, 0, 1, 0, 0],
            [0, 0, 1, 0, 1, 1],
        ], dtype=np.float64)
        cls.masks_2 = np.array([
            [0, 1, 1, 0, 1, 0],
            [1, 0, 1, 1, 0, 0],
            [0, 1, 0, 1, 1, 1],
            [1, 0, 0, 0, 1, 1],
        ], dtype=np.float64)

        cls.mask_names = ["mask_exp_1", "mask_exp_2"]
        for mask_name, mask_set in zip(cls.mask_names, [cls.masks_1, cls.masks_2]):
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
            if kernel_type == "linear":
                K = np.where(dists < crowding_radius, (crowding_radius - dists) / crowding_radius, 0.0)
            elif kernel_type == "smooth_clamper":
                u = np.clip(1.0 - dists / crowding_radius, 0.0, 1.0)
                K = np.where(dists < crowding_radius, u * u * (3.0 - 2.0 * u), 0.0)
            else:
                raise ValueError(f"Unsupported kernel in reference helper: {kernel_type}")
            np.fill_diagonal(K, 0.0)
            denom = 1.0 + crowding_factor * (K @ statuses)
            eff_weights = statuses / denom
        else:
            eff_weights = statuses.copy()

        scaled = masks_elem_by_sensor * eff_weights[None, :]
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

    def test_MatchesStandardLocalizationWhenCrowdingDisabled(self):
        statuses = [0.15, 0.85, 0.45, 0.7]
        for node, val in zip(self.sensor_model_part.Nodes, statuses):
            node.SetValue(KratosSI.SENSOR_STATUS, val)
        self._UpdateStatusDependents()

        grad_std_ta = Kratos.TensorAdaptors.VariableTensorAdaptor(self.sensor_model_part.Nodes, Kratos.PRESSURE)
        grad_cd_ta = Kratos.TensorAdaptors.VariableTensorAdaptor(self.sensor_model_part.Nodes, Kratos.PRESSURE)
        cta_std = Kratos.TensorAdaptors.DoubleCombinedTensorAdaptor([grad_std_ta], perform_collect_data_recursively=False, perform_store_data_recursively=False, copy=False)
        cta_cd = Kratos.TensorAdaptors.DoubleCombinedTensorAdaptor([grad_cd_ta], perform_collect_data_recursively=False, perform_store_data_recursively=False, copy=False)

        for req_sensors in (1.0, 2.0, 4.0):
            for alpha in (-5.0, 0.0, 5.0, 20.0):
                std_resp = SensorLocalizationResponse("std_ref", self.model, Kratos.Parameters(f"""{{
                    "sensor_group_name"         : "sensors",
                    "sensor_mask_name"          : "mask_exp_1",
                    "boltzmann_beta"            : 4.0,
                    "required_number_of_sensors": {req_sensors},
                    "epsilon"                   : 0.02,
                    "alpha_settings"            : {{"type": "constant", "value": {alpha}}}
                }}"""), self.optimization_problem)
                cd_resp = CrowdDiscountedSensorLocalizationResponse("cd_zero", self.model, Kratos.Parameters(f"""{{
                    "sensor_group_name"         : "sensors",
                    "sensor_mask_name"          : "mask_exp_1",
                    "boltzmann_beta"            : 4.0,
                    "required_number_of_sensors": {req_sensors},
                    "epsilon"                   : 0.02,
                    "crowding_radius"           : 3.5,
                    "crowding_factor"           : 0.0,
                    "alpha_settings"            : {{"type": "constant", "value": {alpha}}}
                }}"""), self.optimization_problem)
                std_resp.Initialize()
                cd_resp.Initialize()

                self.assertAlmostEqual(cd_resp.CalculateValue(), std_resp.CalculateValue(), places=12)
                std_resp.CalculateGradient({KratosSI.SENSOR_STATUS: cta_std})
                cd_resp.CalculateGradient({KratosSI.SENSOR_STATUS: cta_cd})
                self.assertTrue(np.allclose(grad_cd_ta.data, grad_std_ta.data, atol=1e-12))

    def test_ExactValueAgainstNumpyReference(self):
        statuses = np.array([0.2, 0.9, 0.55, 0.4], dtype=np.float64)
        for node, val in zip(self.sensor_model_part.Nodes, statuses):
            node.SetValue(KratosSI.SENSOR_STATUS, float(val))
        self._UpdateStatusDependents()

        positions = np.array([[n.X, n.Y, n.Z] for n in self.sensor_model_part.Nodes], dtype=np.float64)
        masks_elem_by_sensor = self.masks_1.T

        for kernel_type in ("linear", "smooth_clamper"):
            for alpha in (-5.0, 0.0, 5.0):
                resp = CrowdDiscountedSensorLocalizationResponse("cd_exact", self.model, Kratos.Parameters(f"""{{
                    "sensor_group_name"         : "sensors",
                    "sensor_mask_name"          : "mask_exp_1",
                    "boltzmann_beta"            : 3.0,
                    "required_number_of_sensors": 2.0,
                    "epsilon"                   : 0.02,
                    "crowding_radius"           : 3.5,
                    "crowding_factor"           : 2.0,
                    "kernel_function_type"      : "{kernel_type}",
                    "alpha_settings"            : {{"type": "constant", "value": {alpha}}}
                }}"""), self.optimization_problem)
                resp.Initialize()

                ref_val, ref_eff, ref_clusters = self._ComputeNumpyReference(
                    masks_elem_by_sensor, positions, statuses,
                    3.0, 2.0, 3.5, 2.0, kernel_type, alpha, 0.02
                )
                self.assertAlmostEqual(resp.CalculateValue(), ref_val, places=12)
                self.assertTrue(np.allclose(resp.utils.GetEffectiveSensorWeights().data, ref_eff, atol=1e-12))
                self.assertTrue(np.allclose(resp.utils.GetClusterSizes().data, ref_clusters, atol=1e-12))

    def test_AnalyticalGradientMatchesFiniteDifference(self):
        statuses = [0.0, 0.6, 0.35, 0.85]
        for node, val in zip(self.sensor_model_part.Nodes, statuses):
            node.SetValue(KratosSI.SENSOR_STATUS, val)
        self._UpdateStatusDependents()

        grad_ta = Kratos.TensorAdaptors.VariableTensorAdaptor(self.sensor_model_part.Nodes, Kratos.PRESSURE)
        cta = Kratos.TensorAdaptors.DoubleCombinedTensorAdaptor([grad_ta], perform_collect_data_recursively=False, perform_store_data_recursively=False, copy=False)

        for kernel_type in ("linear", "smooth_clamper", "gaussian"):
            for alpha in (-5.0, 0.0, 5.0, 20.0):
                resp = CrowdDiscountedSensorLocalizationResponse("cd_fd", self.model, Kratos.Parameters(f"""{{
                    "sensor_group_name"         : "sensors",
                    "sensor_mask_name"          : "mask_exp_1",
                    "boltzmann_beta"            : 5.0,
                    "required_number_of_sensors": 2.0,
                    "epsilon"                   : 0.02,
                    "crowding_radius"           : 3.5,
                    "crowding_factor"           : 2.0,
                    "kernel_function_type"      : "{kernel_type}",
                    "alpha_settings"            : {{"type": "constant", "value": {alpha}}}
                }}"""), self.optimization_problem)
                resp.Initialize()

                ref_val = resp.CalculateValue()
                resp.CalculateGradient({KratosSI.SENSOR_STATUS: cta})
                analytical = grad_ta.data.copy()

                # Inactive node 0 near active nodes receives non-zero repulsive crowding sensitivity.
                self.assertGreater(abs(analytical[0]), 1e-6)

                for i, node in enumerate(self.sensor_model_part.Nodes):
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
                    self.assertAlmostEqual(fd_val, analytical[i], places=5)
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
        sensor_group_data = ComponentDataView("sensors", opt_problem)
        SetSensors(sensor_group_data, sensors)

        ta_list = []
        elem_ta = Kratos.TensorAdaptors.VariableTensorAdaptor(domain_mp.Elements, Kratos.PRESSURE)
        for sensor, row in zip(sensors, masks):
            elem_ta.data[:] = row
            sensor.AddTensorAdaptor("bin_mask", elem_ta.Clone())
            ta_list.append(elem_ta.Clone())
        ms = KratosSI.SensorMaskStatus(sensor_mp, ta_list, 0)
        AddMaskStatusController(sensor_group_data, "bin_mask", ms)
        return model, opt_problem, sensor_mp, ms

    def test_CrowdingPenalizesGroupingAndSmearing(self):
        same_masks = np.array([
            [1, 1, 0, 0],
            [0, 1, 1, 0],
        ], dtype=np.float64)

        # Grouped vs isolated pair with identical binary masks.
        m_grp, opt_grp, mp_grp, ms_grp = self._BuildCustomSensorSetup([[0.5, 0.5, 0.0], [1.0, 0.5, 0.0]], same_masks)
        m_iso, opt_iso, mp_iso, ms_iso = self._BuildCustomSensorSetup([[0.5, 0.5, 0.0], [3.5, 0.5, 0.0]], same_masks)
        for n in mp_grp.Nodes:
            n.SetValue(KratosSI.SENSOR_STATUS, 1.0)
        for n in mp_iso.Nodes:
            n.SetValue(KratosSI.SENSOR_STATUS, 1.0)
        ms_grp.Update()
        ms_iso.Update()

        cfg = """{
            "sensor_group_name"         : "sensors",
            "sensor_mask_name"          : "bin_mask",
            "boltzmann_beta"            : 4.0,
            "required_number_of_sensors": 2.0,
            "crowding_radius"           : 2.0,
            "crowding_factor"           : 2.0,
            "kernel_function_type"      : "linear",
            "alpha_settings"            : {"type": "constant", "value": 5.0}
        }"""
        resp_grp = CrowdDiscountedSensorLocalizationResponse("grp", m_grp, Kratos.Parameters(cfg), opt_grp)
        resp_iso = CrowdDiscountedSensorLocalizationResponse("iso", m_iso, Kratos.Parameters(cfg), opt_iso)
        resp_grp.Initialize()
        resp_iso.Initialize()
        self.assertLess(resp_iso.CalculateValue(), resp_grp.CalculateValue())

        # Concentrated binary (1.0, 0.0) vs smeared fractional (0.5, 0.5) on duplicate-mask neighbors.
        dup_masks = np.array([
            [1, 1, 0, 0],
            [1, 1, 0, 0],
        ], dtype=np.float64)
        m_sm, opt_sm, mp_sm, ms_sm = self._BuildCustomSensorSetup([[0.5, 0.5, 0.0], [0.7, 0.5, 0.0]], dup_masks)
        resp_sm = CrowdDiscountedSensorLocalizationResponse("smear", m_sm, Kratos.Parameters(cfg), opt_sm)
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

    def test_RejectsNonBinaryMasksAndInvalidParameters(self):
        non_binary = np.array([
            [1.0, 0.5, 0.0, 0.0],
            [0.0, 1.0, 1.0, 0.0],
        ], dtype=np.float64)
        m_nb, opt_nb, mp_nb, ms_nb = self._BuildCustomSensorSetup([[0.0, 0.0, 0.0], [2.0, 0.0, 0.0]], non_binary)
        ms_nb.Update()
        resp_nb = CrowdDiscountedSensorLocalizationResponse("nb", m_nb, Kratos.Parameters("""{
            "sensor_group_name"         : "sensors",
            "sensor_mask_name"          : "bin_mask",
            "required_number_of_sensors": 2.0,
            "crowding_radius"           : 3.0,
            "crowding_factor"           : 1.0
        }"""), opt_nb)
        with self.assertRaises(RuntimeError):
            resp_nb.Initialize()

        # Negative SENSOR_STATUS rejected at evaluation time.
        valid_masks = np.array([[1.0, 1.0, 0.0, 0.0], [0.0, 1.0, 1.0, 0.0]], dtype=np.float64)
        m_v, opt_v, mp_v, ms_v = self._BuildCustomSensorSetup([[0.0, 0.0, 0.0], [2.0, 0.0, 0.0]], valid_masks)
        ms_v.Update()
        dist_mat = KratosSI.DistanceMatrix()
        pos_ta = Kratos.TensorAdaptors.NodePositionTensorAdaptor(mp_v.Nodes, Kratos.Configuration.Current)
        pos_ta.CollectData()
        dist_mat.Update(pos_ta)

        # Calling getters or CalculateGradient before CalculateValue raises RuntimeError.
        fresh_utils = KratosSI.Responses.CrowdDiscountedSensorLocalizationResponseUtils(ms_v, dist_mat, 2.0, 1.0, 3.0, 1.0)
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

        # Invalid parameters rejected in Python and C++.
        invalid_configs = [
            '{"sensor_group_name": "sensors", "sensor_mask_name": "bin_mask", "required_number_of_sensors": 0.0, "crowding_radius": 2.0}',
            '{"sensor_group_name": "sensors", "sensor_mask_name": "bin_mask", "required_number_of_sensors": 1.0, "epsilon": 0.0, "crowding_radius": 2.0}',
            '{"sensor_group_name": "sensors", "sensor_mask_name": "bin_mask", "required_number_of_sensors": 1.0, "crowding_factor": -1.0, "crowding_radius": 2.0}',
            '{"sensor_group_name": "sensors", "sensor_mask_name": "bin_mask", "required_number_of_sensors": 1.0, "crowding_factor": 0.0, "crowding_radius": -1.0}',
            '{"sensor_group_name": "sensors", "sensor_mask_name": "bin_mask", "required_number_of_sensors": 1.0, "crowding_factor": 1.0, "crowding_radius": 0.0}'
        ]
        for cfg in invalid_configs:
            with self.assertRaises(RuntimeError):
                CrowdDiscountedSensorLocalizationResponse("bad", m_v, Kratos.Parameters(cfg), opt_v)

        with self.assertRaises(RuntimeError):
            KratosSI.Responses.CrowdDiscountedSensorLocalizationResponseUtils(ms_v, dist_mat, 2.0, 0.0, 2.0, 1.0)
        with self.assertRaises(RuntimeError):
            KratosSI.Responses.CrowdDiscountedSensorLocalizationResponseUtils(ms_v, dist_mat, 2.0, 1.0, 2.0, 1.0, "unknown_kernel")

    def test_MaskAggregationResponseIntegration(self):
        for node in self.sensor_model_part.Nodes:
            node.SetValue(KratosSI.SENSOR_STATUS, (node.Id % 4) / 4.0 + 0.1)
        self._UpdateStatusDependents()

        r1 = CrowdDiscountedSensorLocalizationResponse("cd_1", self.model, Kratos.Parameters("""{
            "sensor_group_name": "sensors", "sensor_mask_name": "mask_exp_1",
            "boltzmann_beta": 4.0, "required_number_of_sensors": 2.0,
            "crowding_radius": 3.5, "crowding_factor": 1.5,
            "alpha_settings": {"type": "constant", "value": 3.0}
        }"""), self.optimization_problem)
        r2 = CrowdDiscountedSensorLocalizationResponse("cd_2", self.model, Kratos.Parameters("""{
            "sensor_group_name": "sensors", "sensor_mask_name": "mask_exp_2",
            "boltzmann_beta": 4.0, "required_number_of_sensors": 2.0,
            "crowding_radius": 3.5, "crowding_factor": 1.5,
            "alpha_settings": {"type": "constant", "value": 3.0}
        }"""), self.optimization_problem)
        r1.Initialize()
        r2.Initialize()

        for agg_method, extra, expected in [
            ("weighted_sum", '"scenario_weights": [0.35, 0.65],', 0.35 * r1.CalculateValue() + 0.65 * r2.CalculateValue()),
            ("boltzmann", '"boltzmann_beta": 6.0,', None),
        ]:
            agg = MaskAggregationResponse(f"agg_cd_{agg_method}", self.model, Kratos.Parameters(f"""{{
                "sensor_group_name" : "sensors",
                "sensor_mask_names" : ["mask_exp_1", "mask_exp_2"],
                "aggregation_method": "{agg_method}",
                {extra}
                "response_template" : {{
                    "type": "crowd_discounted_sensor_localization_response",
                    "module": "KratosMultiphysics.SystemIdentificationApplication.responses",
                    "settings": {{
                        "boltzmann_beta": 4.0,
                        "required_number_of_sensors": 2.0,
                        "crowding_radius": 3.5,
                        "crowding_factor": 1.5,
                        "alpha_settings": {{"type": "constant", "value": 3.0}}
                    }}
                }}
            }}"""), self.optimization_problem)
            agg.Initialize()

            if expected is None:
                boltz = KratosOA.BoltzmannOperator(6.0)
                boltz.Update(Kratos.DoubleNDData(np.array([r1.CalculateValue(), r2.CalculateValue()], dtype=np.float64)))
                expected = boltz.CalculateValue()
            self.assertAlmostEqual(agg.CalculateValue(), expected, places=12)

            ta = Kratos.TensorAdaptors.VariableTensorAdaptor(self.sensor_model_part.Nodes, Kratos.PRESSURE)
            cta = Kratos.TensorAdaptors.DoubleCombinedTensorAdaptor([ta], perform_collect_data_recursively=False, perform_store_data_recursively=False, copy=False)
            agg.CalculateGradient({KratosSI.SENSOR_STATUS: cta})
            grad = cta.GetTensorAdaptors()[0].data.copy()

            delta = 1e-6
            for i, node in enumerate(self.sensor_model_part.Nodes):
                orig = node.GetValue(KratosSI.SENSOR_STATUS)
                node.SetValue(KratosSI.SENSOR_STATUS, orig + delta)
                self._UpdateStatusDependents()
                f_plus = agg.CalculateValue()
                node.SetValue(KratosSI.SENSOR_STATUS, orig - delta)
                self._UpdateStatusDependents()
                f_minus = agg.CalculateValue()
                node.SetValue(KratosSI.SENSOR_STATUS, orig)
                self.assertAlmostEqual((f_plus - f_minus) / (2.0 * delta), grad[i], places=5)
            self._UpdateStatusDependents()

    def test_LinearRampAlphaMethod(self):
        for node in self.sensor_model_part.Nodes:
            node.SetValue(KratosSI.SENSOR_STATUS, 0.4)
        self._UpdateStatusDependents()

        opt_problem = OptimizationProblem()
        sensor_group_data = ComponentDataView("sensors", opt_problem)
        SetSensors(sensor_group_data, self.sensors)
        ms = KratosSI.SensorMaskStatus(self.sensor_model_part, [s.GetTensorAdaptor("mask_exp_1").Clone() for s in self.sensors], 0)
        ms.Update()
        AddMaskStatusController(sensor_group_data, "mask_exp_1", ms)

        ramp_resp = CrowdDiscountedSensorLocalizationResponse("ramp", self.model, Kratos.Parameters("""{
            "sensor_group_name": "sensors", "sensor_mask_name": "mask_exp_1",
            "boltzmann_beta": 4.0, "required_number_of_sensors": 2.0,
            "crowding_radius": 3.5, "crowding_factor": 1.5,
            "alpha_settings": {"type": "linear_ramp", "initial_value": -5.0, "final_value": 15.0, "ramp_period": 10}
        }"""), opt_problem)
        ramp_resp.Initialize()

        for step, expected_alpha in [(0, -5.0), (5, 5.0), (10, 15.0)]:
            while opt_problem.GetStep() < step:
                opt_problem.AdvanceStep()
            const_resp = CrowdDiscountedSensorLocalizationResponse(f"const_{step}", self.model, Kratos.Parameters(f"""{{
                "sensor_group_name": "sensors", "sensor_mask_name": "mask_exp_1",
                "boltzmann_beta": 4.0, "required_number_of_sensors": 2.0,
                "crowding_radius": 3.5, "crowding_factor": 1.5,
                "alpha_settings": {{"type": "constant", "value": {expected_alpha}}}
            }}"""), opt_problem)
            const_resp.Initialize()
            self.assertAlmostEqual(ramp_resp.CalculateValue(), const_resp.CalculateValue(), places=12)


if __name__ == '__main__':
    UnitTest.main()
