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
from KratosMultiphysics.SystemIdentificationApplication.responses.inverse_distance_discounted_sensor_localization_response import InverseDistanceDiscountedSensorLocalizationResponse
from KratosMultiphysics.SystemIdentificationApplication.responses.mask_aggregation_response import MaskAggregationResponse


class TestInverseDistanceDiscountedSensorLocalizationResponse(UnitTest.TestCase):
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
        crowding_factor: float,
        decay_exponent: float,
        alpha: float,
        epsilon: float = 0.02
    ) -> tuple:
        diffs = positions[:, None, :] - positions[None, :, :]
        dists = np.linalg.norm(diffs, axis=-1)
        d_max = float(np.max(dists))
        if crowding_factor > 0.0:
            if d_max > 0.0:
                kernel = (1.0 + dists / d_max) ** (-decay_exponent)
            else:
                kernel = np.ones_like(dists)
            np.fill_diagonal(kernel, 0.0)
            denom = 1.0 + crowding_factor * (kernel @ statuses)
            eff_weights = statuses / denom
        else:
            eff_weights = statuses.copy()

        mask_diff = np.abs(masks_elem_by_sensor[:, None, :] - masks_elem_by_sensor[None, :, :])
        p_mat = np.einsum("ijk,k->ij", mask_diff, eff_weights)
        x = p_mat / required_sensors
        t = epsilon * np.logaddexp(0.0, (1.0 - x) / epsilon)
        x_tilde = 1.0 - t
        if abs(alpha) <= 1e-10:
            w = 1.0 - x_tilde
        else:
            w = (np.exp(-alpha * x_tilde) - np.exp(-alpha)) / (1.0 - np.exp(-alpha))

        n_elems = masks_elem_by_sensor.shape[0]
        area_ratios = np.full(n_elems, 1.0 / n_elems)
        cluster_sizes = w @ area_ratios
        exp_b = np.exp(boltzmann_beta * cluster_sizes)
        val = float(np.sum(cluster_sizes * exp_b) / np.sum(exp_b))
        return val, cluster_sizes, eff_weights, d_max

    def test_ZeroCrowdingMatchesStandardLocalization(self):
        statuses = [0.2, 0.8, 0.4, 0.9]
        for sensor, status in zip(self.sensors, statuses):
            sensor.GetNode().SetValue(KratosSI.SENSOR_STATUS, status)
        self._UpdateStatusDependents()

        for alpha in [-5.0, 0.0, 5.0, 15.0]:
            for required_sensors in [1.0, 2.0]:
                std_resp = SensorLocalizationResponse("std", self.model, Kratos.Parameters(f"""{{
                    "sensor_group_name": "sensors",
                    "sensor_mask_name" : "mask_exp_1",
                    "boltzmann_beta"   : 5.0,
                    "required_number_of_sensors": {required_sensors},
                    "alpha_settings"   : {{"type": "constant", "value": {alpha}}}
                }}"""), self.optimization_problem)
                inv_resp = InverseDistanceDiscountedSensorLocalizationResponse("inv_zero", self.model, Kratos.Parameters(f"""{{
                    "sensor_group_name": "sensors",
                    "sensor_mask_name" : "mask_exp_1",
                    "boltzmann_beta"   : 5.0,
                    "required_number_of_sensors": {required_sensors},
                    "crowding_factor"  : 0.0,
                    "decay_exponent"   : 2.0,
                    "alpha_settings"   : {{"type": "constant", "value": {alpha}}}
                }}"""), self.optimization_problem)
                std_resp.Initialize()
                inv_resp.Initialize()

                self.assertAlmostEqual(inv_resp.CalculateValue(), std_resp.CalculateValue(), places=12)

                std_grad = Kratos.TensorAdaptors.VariableTensorAdaptor(self.sensor_model_part.Nodes, Kratos.PRESSURE)
                inv_grad = Kratos.TensorAdaptors.VariableTensorAdaptor(self.sensor_model_part.Nodes, Kratos.PRESSURE)
                std_resp.CalculateGradient({KratosSI.SENSOR_STATUS: Kratos.TensorAdaptors.DoubleCombinedTensorAdaptor([std_grad], copy=False)})
                inv_resp.CalculateGradient({KratosSI.SENSOR_STATUS: Kratos.TensorAdaptors.DoubleCombinedTensorAdaptor([inv_grad], copy=False)})
                self.assertVectorAlmostEqual(inv_grad.data, std_grad.data, places=12)

    def test_MatchesNumpyReference(self):
        statuses = np.array([0.3, 0.7, 0.5, 0.9], dtype=np.float64)
        positions = np.array([[s.GetNode().X, s.GetNode().Y, s.GetNode().Z] for s in self.sensors], dtype=np.float64)
        for sensor, status in zip(self.sensors, statuses):
            sensor.GetNode().SetValue(KratosSI.SENSOR_STATUS, float(status))
        self._UpdateStatusDependents()

        for crowding_factor in [0.5, 2.0]:
            for decay_exponent in [1.0, 2.0, 4.0]:
                for alpha in [-5.0, 0.0, 10.0]:
                    resp = InverseDistanceDiscountedSensorLocalizationResponse("inv_ref", self.model, Kratos.Parameters(f"""{{
                        "sensor_group_name": "sensors",
                        "sensor_mask_name" : "mask_exp_1",
                        "boltzmann_beta"   : 4.0,
                        "required_number_of_sensors": 2.0,
                        "crowding_factor"  : {crowding_factor},
                        "decay_exponent"   : {decay_exponent},
                        "alpha_settings"   : {{"type": "constant", "value": {alpha}}}
                    }}"""), self.optimization_problem)
                    resp.Initialize()

                    ref_val, ref_clusters, ref_eff, ref_dmax = self._ComputeNumpyReference(
                        self.masks_1.T, positions, statuses, 4.0, 2.0, crowding_factor, decay_exponent, alpha
                    )
                    self.assertAlmostEqual(resp.CalculateValue(), ref_val, places=12)
                    self.assertAlmostEqual(resp.utils.GetMaxDistance(), ref_dmax, places=12)
                    self.assertVectorAlmostEqual(resp.utils.GetClusterSizes().data, ref_clusters, places=12)
                    self.assertVectorAlmostEqual(resp.utils.GetEffectiveSensorWeights().data, ref_eff, places=12)

    def test_GradientFiniteDifferences(self):
        statuses = [0.25, 0.85, 0.45, 0.0]
        for sensor, status in zip(self.sensors, statuses):
            sensor.GetNode().SetValue(KratosSI.SENSOR_STATUS, status)
        self._UpdateStatusDependents()

        delta = 1e-6
        for crowding_factor, decay_exponent, alpha in [(1.0, 1.5, -5.0), (1.5, 2.0, 0.0), (2.5, 4.0, 10.0)]:
            resp = InverseDistanceDiscountedSensorLocalizationResponse("inv_fd", self.model, Kratos.Parameters(f"""{{
                "sensor_group_name": "sensors",
                "sensor_mask_name" : "mask_exp_1",
                "boltzmann_beta"   : 3.0,
                "required_number_of_sensors": 2.0,
                "crowding_factor"  : {crowding_factor},
                "decay_exponent"   : {decay_exponent},
                "alpha_settings"   : {{"type": "constant", "value": {alpha}}}
            }}"""), self.optimization_problem)
            resp.Initialize()
            resp.CalculateValue()

            grad_ta = Kratos.TensorAdaptors.VariableTensorAdaptor(self.sensor_model_part.Nodes, Kratos.PRESSURE)
            resp.CalculateGradient({KratosSI.SENSOR_STATUS: Kratos.TensorAdaptors.DoubleCombinedTensorAdaptor([grad_ta], copy=False)})

            for i_sensor, sensor in enumerate(self.sensors):
                node = sensor.GetNode()
                s0 = node.GetValue(KratosSI.SENSOR_STATUS)
                if s0 >= delta:
                    node.SetValue(KratosSI.SENSOR_STATUS, s0 + delta)
                    self._UpdateStatusDependents()
                    v_plus = resp.CalculateValue()
                    node.SetValue(KratosSI.SENSOR_STATUS, s0 - delta)
                    self._UpdateStatusDependents()
                    v_minus = resp.CalculateValue()
                    fd_grad = (v_plus - v_minus) / (2.0 * delta)
                else:
                    node.SetValue(KratosSI.SENSOR_STATUS, s0)
                    self._UpdateStatusDependents()
                    v_0 = resp.CalculateValue()
                    node.SetValue(KratosSI.SENSOR_STATUS, s0 + delta)
                    self._UpdateStatusDependents()
                    v_plus = resp.CalculateValue()
                    fd_grad = (v_plus - v_0) / delta
                node.SetValue(KratosSI.SENSOR_STATUS, s0)
                self._UpdateStatusDependents()
                self.assertAlmostEqual(float(grad_ta.data[i_sensor]), fd_grad, places=6)

    def test_CoordinateScaleInvariance(self):
        def BuildAndEval(scale_factor: float) -> tuple:
            model = Kratos.Model()
            dom = model.CreateModelPart("mask")
            dom.CreateNewNode(1, 0.0, 0.0, 0.0)
            dom.CreateNewNode(2, 2.0 * scale_factor, 0.0, 0.0)
            dom.CreateNewNode(3, 2.0 * scale_factor, 2.0 * scale_factor, 0.0)
            dom.CreateNewNode(4, 0.0, 2.0 * scale_factor, 0.0)
            dom.CreateNewElement("Element2D4N", 1, [1, 2, 3, 4], dom.CreateNewProperties(1))
            dom.CreateNewElement("Element2D4N", 2, [1, 2, 3, 4], dom.GetProperties(1))

            s_mp = model.CreateModelPart("sensors")
            s_params = [
                Kratos.Parameters(f"""{{"type": "displacement_sensor", "name": "s1", "value": 0, "location": [0.0, 0.0, 0.0], "direction": [1.0, 0.0, 0.0], "weight": 1.0, "variable_data": {{}}}}"""),
                Kratos.Parameters(f"""{{"type": "displacement_sensor", "name": "s2", "value": 0, "location": [{0.5 * scale_factor}, 0.0, 0.0], "direction": [1.0, 0.0, 0.0], "weight": 1.0, "variable_data": {{}}}}"""),
                Kratos.Parameters(f"""{{"type": "displacement_sensor", "name": "s3", "value": 0, "location": [{2.0 * scale_factor}, {2.0 * scale_factor}, 0.0], "direction": [1.0, 0.0, 0.0], "weight": 1.0, "variable_data": {{}}}}""")
            ]
            sensors = CreateSensors(s_mp, dom, s_params)
            opt = OptimizationProblem()
            sg = ComponentDataView("sensors", opt)
            SetSensors(sg, sensors)

            elem_ta = Kratos.TensorAdaptors.VariableTensorAdaptor(dom.Elements, Kratos.PRESSURE)
            ta_list = []
            for sensor, vals in zip(sensors, [[1.0, 0.0], [1.0, 0.0], [0.0, 1.0]]):
                elem_ta.data[:] = vals
                sensor.AddTensorAdaptor("mask_s", elem_ta.Clone())
                ta_list.append(elem_ta.Clone())
            ms = KratosSI.SensorMaskStatus(s_mp, ta_list, 0)
            AddMaskStatusController(sg, "mask_s", ms)

            for sensor, status in zip(sensors, [0.4, 0.7, 0.9]):
                sensor.GetNode().SetValue(KratosSI.SENSOR_STATUS, status)
            ms.Update()

            resp = InverseDistanceDiscountedSensorLocalizationResponse("scale", model, Kratos.Parameters("""{
                "sensor_group_name": "sensors",
                "sensor_mask_name" : "mask_s",
                "boltzmann_beta"   : 2.0,
                "required_number_of_sensors": 1.0,
                "crowding_factor"  : 1.5,
                "decay_exponent"   : 2.0
            }"""), opt)
            resp.Initialize()
            val = resp.CalculateValue()
            grad = Kratos.TensorAdaptors.VariableTensorAdaptor(s_mp.Nodes, Kratos.PRESSURE)
            resp.CalculateGradient({KratosSI.SENSOR_STATUS: Kratos.TensorAdaptors.DoubleCombinedTensorAdaptor([grad], copy=False)})
            return val, grad.data.copy(), resp.utils.GetEffectiveSensorWeights().data.copy(), resp.utils.GetMaxDistance()

        v1, g1, w1, d1 = BuildAndEval(1.0)
        v1000, g1000, w1000, d1000 = BuildAndEval(1000.0)
        self.assertAlmostEqual(v1, v1000, places=10)
        self.assertAlmostEqual(d1000, d1 * 1000.0, places=8)
        self.assertVectorAlmostEqual(g1, g1000, places=10)
        self.assertVectorAlmostEqual(w1, w1000, places=10)

    def test_CrowdingAndDecayExponentBehavior(self):
        def EvalConfig(locations: list, decay_exponent: float) -> tuple:
            model = Kratos.Model()
            dom = model.CreateModelPart("mask")
            dom.CreateNewNode(1, 0.0, 0.0, 0.0)
            dom.CreateNewNode(2, 1.0, 0.0, 0.0)
            dom.CreateNewNode(3, 1.0, 1.0, 0.0)
            dom.CreateNewNode(4, 0.0, 1.0, 0.0)
            dom.CreateNewElement("Element2D4N", 1, [1, 2, 3, 4], dom.CreateNewProperties(1))
            dom.CreateNewElement("Element2D4N", 2, [1, 2, 3, 4], dom.GetProperties(1))

            s_mp = model.CreateModelPart("sensors")
            s_params = [
                Kratos.Parameters(f"""{{"type": "displacement_sensor", "name": "s{i_loc}", "value": 0, "location": {loc}, "direction": [1.0, 0.0, 0.0], "weight": 1.0, "variable_data": {{}}}}""")
                for i_loc, loc in enumerate(locations)
            ]
            sensors = CreateSensors(s_mp, dom, s_params)
            opt = OptimizationProblem()
            sg = ComponentDataView("sensors", opt)
            SetSensors(sg, sensors)

            elem_ta = Kratos.TensorAdaptors.VariableTensorAdaptor(dom.Elements, Kratos.PRESSURE)
            ta_list = []
            for sensor, vals in zip(sensors, [[1.0, 0.0], [1.0, 0.0]]):
                elem_ta.data[:] = vals
                sensor.AddTensorAdaptor("m", elem_ta.Clone())
                ta_list.append(elem_ta.Clone())
            ms = KratosSI.SensorMaskStatus(s_mp, ta_list, 0)
            AddMaskStatusController(sg, "m", ms)

            for sensor in sensors:
                sensor.GetNode().SetValue(KratosSI.SENSOR_STATUS, 1.0)
            ms.Update()

            resp = InverseDistanceDiscountedSensorLocalizationResponse("beh", model, Kratos.Parameters(f"""{{
                "sensor_group_name": "sensors",
                "sensor_mask_name" : "m",
                "boltzmann_beta"   : 2.0,
                "required_number_of_sensors": 1.0,
                "crowding_factor"  : 2.0,
                "decay_exponent"   : {decay_exponent}
            }}"""), opt)
            resp.Initialize()
            val = resp.CalculateValue()
            eff = resp.utils.GetEffectiveSensorWeights().data.copy()
            return val, eff

        # Closely grouped sensors vs well-separated sensors: normalized d_max=1 -> same two-point d_norm=1,
        # so compare 3-sensor cluster (two close + one far) where d_max is fixed by the far sensor.
        model = Kratos.Model()
        dom = model.CreateModelPart("mask")
        dom.CreateNewNode(1, 0.0, 0.0, 0.0)
        dom.CreateNewNode(2, 10.0, 0.0, 0.0)
        dom.CreateNewNode(3, 10.0, 1.0, 0.0)
        dom.CreateNewNode(4, 0.0, 1.0, 0.0)
        dom.CreateNewElement("Element2D4N", 1, [1, 2, 3, 4], dom.CreateNewProperties(1))
        dom.CreateNewElement("Element2D4N", 2, [1, 2, 3, 4], dom.GetProperties(1))

        s_mp = model.CreateModelPart("sensors")
        sensors = CreateSensors(s_mp, dom, [
            Kratos.Parameters("""{"type": "displacement_sensor", "name": "s0", "value": 0, "location": [0.0, 0.0, 0.0], "direction": [1.0, 0.0, 0.0], "weight": 1.0, "variable_data": {}}"""),
            Kratos.Parameters("""{"type": "displacement_sensor", "name": "s1", "value": 0, "location": [0.1, 0.0, 0.0], "direction": [1.0, 0.0, 0.0], "weight": 1.0, "variable_data": {}}"""),
            Kratos.Parameters("""{"type": "displacement_sensor", "name": "s2", "value": 0, "location": [10.0, 0.0, 0.0], "direction": [1.0, 0.0, 0.0], "weight": 1.0, "variable_data": {}}""")
        ])
        opt = OptimizationProblem()
        sg = ComponentDataView("sensors", opt)
        SetSensors(sg, sensors)
        elem_ta = Kratos.TensorAdaptors.VariableTensorAdaptor(dom.Elements, Kratos.PRESSURE)
        ta_list = []
        for sensor, vals in zip(sensors, [[1.0, 0.0], [1.0, 0.0], [0.0, 1.0]]):
            elem_ta.data[:] = vals
            sensor.AddTensorAdaptor("m", elem_ta.Clone())
            ta_list.append(elem_ta.Clone())
        ms = KratosSI.SensorMaskStatus(s_mp, ta_list, 0)
        AddMaskStatusController(sg, "m", ms)
        for sensor in sensors:
            sensor.GetNode().SetValue(KratosSI.SENSOR_STATUS, 1.0)
        ms.Update()

        r_p1 = InverseDistanceDiscountedSensorLocalizationResponse("p1", model, Kratos.Parameters("""{
            "sensor_group_name": "sensors", "sensor_mask_name": "m", "boltzmann_beta": 2.0,
            "required_number_of_sensors": 1.0, "crowding_factor": 2.0, "decay_exponent": 1.0
        }"""), opt)
        r_p4 = InverseDistanceDiscountedSensorLocalizationResponse("p4", model, Kratos.Parameters("""{
            "sensor_group_name": "sensors", "sensor_mask_name": "m", "boltzmann_beta": 2.0,
            "required_number_of_sensors": 1.0, "crowding_factor": 2.0, "decay_exponent": 4.0
        }"""), opt)
        r_p1.Initialize()
        r_p4.Initialize()
        v_p1 = r_p1.CalculateValue()
        v_p4 = r_p4.CalculateValue()
        eff_p1 = r_p1.utils.GetEffectiveSensorWeights().data
        eff_p4 = r_p4.utils.GetEffectiveSensorWeights().data

        # Closely grouped sensors (s0, s1) are discounted more strongly than the isolated sensor (s2).
        self.assertLess(eff_p1[0], eff_p1[2])
        self.assertLess(eff_p4[0], eff_p4[2])
        # Higher decay_exponent reduces long-range discounting, yielding higher effective weights and lower response.
        self.assertGreater(eff_p4[2], eff_p1[2])
        self.assertLess(v_p4, v_p1)

        # Two-sensor sanity check still succeeds.
        _, eff_two = EvalConfig([[0.0, 0.0, 0.0], [1.0, 0.0, 0.0]], 2.0)
        self.assertAlmostEqual(eff_two[0], 1.0 / (1.0 + 2.0 * (2.0 ** -2.0)), places=12)

    def test_ValidationErrors(self):
        m_v = Kratos.Model()
        dom = m_v.CreateModelPart("mask")
        dom.CreateNewNode(1, 0.0, 0.0, 0.0)
        dom.CreateNewNode(2, 1.0, 0.0, 0.0)
        dom.CreateNewNode(3, 1.0, 1.0, 0.0)
        dom.CreateNewNode(4, 0.0, 1.0, 0.0)
        dom.CreateNewElement("Element2D4N", 1, [1, 2, 3, 4], dom.CreateNewProperties(1))
        s_mp = m_v.CreateModelPart("sensors")
        sensors = CreateSensors(s_mp, dom, [
            Kratos.Parameters("""{"type": "displacement_sensor", "name": "s1", "value": 0, "location": [0.0, 0.0, 0.0], "direction": [1.0, 0.0, 0.0], "weight": 1.0, "variable_data": {}}""")
        ])
        opt_v = OptimizationProblem()
        sg_v = ComponentDataView("sensors", opt_v)
        SetSensors(sg_v, sensors)
        elem_ta = Kratos.TensorAdaptors.VariableTensorAdaptor(dom.Elements, Kratos.PRESSURE)
        elem_ta.data[:] = [0.5]
        sensors[0].AddTensorAdaptor("nb", elem_ta.Clone())
        ms_nb = KratosSI.SensorMaskStatus(s_mp, [elem_ta.Clone()], 0)
        AddMaskStatusController(sg_v, "nb", ms_nb)
        ms_nb.Update()
        dist_mat = KratosSI.DistanceMatrix()
        nodal_pos = Kratos.TensorAdaptors.NodePositionTensorAdaptor(s_mp.Nodes, Kratos.Configuration.Current)
        nodal_pos.CollectData()
        dist_mat.Update(nodal_pos)

        resp_nb = InverseDistanceDiscountedSensorLocalizationResponse("nb", m_v, Kratos.Parameters("""{
            "sensor_group_name": "sensors",
            "sensor_mask_name": "nb",
            "crowding_factor": 1.0,
            "decay_exponent": 2.0
        }"""), opt_v)
        with self.assertRaises(RuntimeError):
            resp_nb.Initialize()

        elem_ta.data[:] = [1.0]
        sensors[0].AddTensorAdaptor("bin", elem_ta.Clone())
        ms_v = KratosSI.SensorMaskStatus(s_mp, [elem_ta.Clone()], 0)
        AddMaskStatusController(sg_v, "bin", ms_v)
        sensors[0].GetNode().SetValue(KratosSI.SENSOR_STATUS, -0.1)
        ms_v.Update()

        fresh_utils = KratosSI.Responses.InverseDistanceDiscountedSensorLocalizationResponseUtils(ms_v, dist_mat, 2.0, 1.0, 1.0, 2.0)
        with self.assertRaises(RuntimeError):
            fresh_utils.CalculateValue(0.0)
        with self.assertRaises(RuntimeError):
            fresh_utils.CalculateGradient(0.0)
        with self.assertRaises(RuntimeError):
            fresh_utils.GetClusterSizes()
        with self.assertRaises(RuntimeError):
            fresh_utils.GetEffectiveSensorWeights()

        for cfg in [
            """{"sensor_group_name": "sensors", "sensor_mask_name": "bin", "required_number_of_sensors": 0.0}""",
            """{"sensor_group_name": "sensors", "sensor_mask_name": "bin", "epsilon": 0.0}""",
            """{"sensor_group_name": "sensors", "sensor_mask_name": "bin", "crowding_factor": -1.0}""",
            """{"sensor_group_name": "sensors", "sensor_mask_name": "bin", "decay_exponent": 0.0}""",
            """{"sensor_group_name": "sensors", "sensor_mask_name": "bin", "decay_exponent": -1.0}""",
        ]:
            with self.assertRaises(RuntimeError):
                InverseDistanceDiscountedSensorLocalizationResponse("bad", m_v, Kratos.Parameters(cfg), opt_v)

    def test_LinearRampAlphaAndMaskAggregation(self):
        for sensor, status in zip(self.sensors, [0.4, 0.7, 0.2, 0.8]):
            sensor.GetNode().SetValue(KratosSI.SENSOR_STATUS, status)
        self._UpdateStatusDependents()

        agg = MaskAggregationResponse("agg_inv", self.model, Kratos.Parameters("""{
            "sensor_group_name": "sensors",
            "sensor_mask_names": ["mask_exp_1", "mask_exp_2"],
            "aggregation_method": "weighted_sum",
            "response_template": {
                "type": "inverse_distance_discounted_sensor_localization_response",
                "settings": {
                    "boltzmann_beta": 3.0,
                    "required_number_of_sensors": 2.0,
                    "crowding_factor": 1.0,
                    "decay_exponent": 2.0,
                    "alpha_settings": {
                        "type": "linear_ramp",
                        "initial_value": -5.0,
                        "final_value": 15.0,
                        "ramp_period": 2
                    }
                }
            }
        }"""), self.optimization_problem)
        agg.Initialize()

        for step in range(3):
            expected_alpha = -5.0 + min(1.0, step / 2.0) * 20.0
            vals = []
            for mask_name in self.mask_names:
                sub = InverseDistanceDiscountedSensorLocalizationResponse(f"sub_{mask_name}_{step}", self.model, Kratos.Parameters(f"""{{
                    "sensor_group_name": "sensors",
                    "sensor_mask_name": "{mask_name}",
                    "boltzmann_beta": 3.0,
                    "required_number_of_sensors": 2.0,
                    "crowding_factor": 1.0,
                    "decay_exponent": 2.0,
                    "alpha_settings": {{"type": "constant", "value": {expected_alpha}}}
                }}"""), self.optimization_problem)
                sub.Initialize()
                vals.append(sub.CalculateValue())

            self.assertAlmostEqual(agg.CalculateValue(), 0.5 * sum(vals), places=12)
            self.optimization_problem.AdvanceStep()


if __name__ == '__main__':
    UnitTest.main()
