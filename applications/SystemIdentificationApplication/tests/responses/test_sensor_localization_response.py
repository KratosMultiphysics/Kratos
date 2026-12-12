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

class TestSensorLocalizationResponse(UnitTest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        """
          (0,0)
            1------2------3------4
            |      |      |      |
            |   1  |  2   |  3   |
            |      |      |      |
            5------6------7------8
            |      |      |      |
            |   4  |  5   |  6   |
            |      |      |      |
            9-----10-----11-----12
                                (6,4)
        """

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
            Kratos.Parameters("""{

                "type"         : "displacement_sensor",
                "name"         : "disp_x_1",
                "value"        : 0,
                "location"     : [1, 1, 0.0],
                "direction"    : [1.0, 0.0, 0.0],
                "weight"       : 1.0,
                "variable_data": {}
            }"""),
            Kratos.Parameters("""{

                "type"         : "displacement_sensor",
                "name"         : "disp_x_2",
                "value"        : 0,
                "location"     : [3, 1, 0.0],
                "direction"    : [1.0, 0.0, 0.0],
                "weight"       : 1.0,
                "variable_data": {}
            }"""),
            Kratos.Parameters("""{

                "type"         : "displacement_sensor",
                "name"         : "disp_x_3",
                "value"        : 0,
                "location"     : [3, 3, 0],
                "direction"    : [1.0, 1.0, 0.0],
                "weight"       : 1.0,
                "variable_data": {}
            }"""),
            Kratos.Parameters("""{

                "type"         : "displacement_sensor",
                "name"         : "disp_x_4",
                "value"        : 0,
                "location"     : [5, 3, 0.0],
                "direction"    : [1.0, 1.0, 0.0],
                "weight"       : 1.0,
                "variable_data": {}
            }""")
        ]

        cls.optimization_problem = OptimizationProblem()

        cls.sensor_model_part = cls.model.CreateModelPart("sensors")
        cls.sensors = CreateSensors(cls.sensor_model_part, cls.domain_model_part, parameters)

        cls.sensor_group_data = ComponentDataView("sensors", cls.optimization_problem)

        SetSensors(cls.sensor_group_data, cls.sensors)

        for sensor in cls.sensors:
            sensor.GetNode().SetValue(KratosSI.SENSOR_STATUS, (sensor.GetNode().Id % 2) / 2)

        elem_ta = Kratos.TensorAdaptors.VariableTensorAdaptor(cls.domain_model_part.Elements, Kratos.PRESSURE)

        elem_ta.data[:] = np.array([1, 1, 0, 1, 1, 0], dtype=np.float64)
        cls.sensors[0].AddTensorAdaptor("mask_exp", elem_ta.Clone())

        elem_ta.data[:] = np.array([1, 1, 0, 1, 0, 1], dtype=np.float64)
        cls.sensors[1].AddTensorAdaptor("mask_exp", elem_ta.Clone())

        elem_ta.data[:] = np.array([0, 0, 0, 1, 0, 0], dtype=np.float64)
        cls.sensors[2].AddTensorAdaptor("mask_exp", elem_ta.Clone())

        elem_ta.data[:] = np.array([0, 0, 1, 0, 1, 1], dtype=np.float64)
        cls.sensors[3].AddTensorAdaptor("mask_exp", elem_ta.Clone())

        # add the mask status controller
        cls.sensor_mask_status = KratosSI.SensorMaskStatus(cls.sensor_model_part, [sensor.GetTensorAdaptor("mask_exp").Clone() for sensor in cls.sensors], 0)
        cls.sensor_mask_status_kd_tree = KratosSI.SensorMaskStatusKDTree(cls.sensor_mask_status, 100, 0)
        AddMaskStatusController(cls.sensor_group_data, "mask_exp", cls.sensor_mask_status)
        AddMaskStatusController(cls.sensor_group_data, "mask_exp", cls.sensor_mask_status_kd_tree)

    def test_CalculateValue1(self):
        self.sensor_model_part.GetNode(1).SetValue(KratosSI.SENSOR_STATUS, 1)
        self.sensor_model_part.GetNode(2).SetValue(KratosSI.SENSOR_STATUS, 0)
        self.sensor_model_part.GetNode(3).SetValue(KratosSI.SENSOR_STATUS, 1)
        self.sensor_model_part.GetNode(4).SetValue(KratosSI.SENSOR_STATUS, 0)

        """
        status  1   0   1   0
        mask    m1  m2  m3  m4
        e1      1   1   0   0
        e2      1   1   0   0
        e3      0   0   0   1
        e4      1   1   1   0
        e5      1   0   0   1
        e6      0   1   0   1

        So the clustering will be based on m1 and m3

        c_1 = e1, e2, e5
        c_2 = e1, e2, e5
        c_3 = e3, e6
        c_4 = e4
        c_5 = e1, e2, e5
        c_6 = e3, e6
        """
        self.__UpdateStatusDependents()

        params = Kratos.Parameters("""{
            "sensor_group_name"         : "sensors",
            "sensor_mask_name"          : "mask_exp",
            "boltzmann_beta"            : 5,
            "required_number_of_sensors": 2.0,
            "epsilon"                   : 0.02,
            "alpha_settings": {
                "type": "constant",
                "value": 100.0
            }
        }""")
        response = SensorLocalizationResponse("test1", self.model, params, self.optimization_problem)
        response.Initialize()

        cluster_size_ratio_ta = Kratos.TensorAdaptors.VariableTensorAdaptor(self.domain_model_part.Elements, Kratos.PRESSURE)
        cluster_size_ratio_ta.data[:] = np.array([3, 3, 2, 1, 3, 2]) / 6.0
        boltzmann_operator = KratosOA.BoltzmannOperator(5.0)
        boltzmann_operator.Update(cluster_size_ratio_ta)

        self.assertAlmostEqual(boltzmann_operator.CalculateValue(), response.CalculateValue())

        self.sensor_model_part.GetNode(1).SetValue(KratosSI.SENSOR_STATUS, 1)
        self.sensor_model_part.GetNode(2).SetValue(KratosSI.SENSOR_STATUS, 1)
        self.sensor_model_part.GetNode(3).SetValue(KratosSI.SENSOR_STATUS, 1)
        self.sensor_model_part.GetNode(4).SetValue(KratosSI.SENSOR_STATUS, 1)

        """
        status  1   1   1   1
        mask    m1  m2  m3  m4
        e1      1   1   0   0
        e2      1   1   0   0
        e3      0   0   0   1
        e4      1   1   1   0
        e5      1   0   0   1
        e6      0   1   0   1

        So the clustering will be based on m1, m2, m3, m4

        c_1 = e1, e2
        c_2 = e1, e2
        c_3 = e3
        c_4 = e4
        c_5 = e5
        c_6 = e6
        """

        self.__UpdateStatusDependents()
        cluster_size_ratio_ta.data[:] = np.array([2, 2, 1, 1, 1, 1]) / 6.0
        boltzmann_operator.Update(cluster_size_ratio_ta)
        self.assertAlmostEqual(boltzmann_operator.CalculateValue(), response.CalculateValue())

    def test_CalculateValue2(self):
        params = Kratos.Parameters("""{
            "sensor_group_name"         : "sensors",
            "sensor_mask_name"          : "mask_exp",
            "boltzmann_beta"            : 2,
            "alpha_settings": {
                "type": "constant",
                "value": 2.0
            }
        }""")
        response = SensorLocalizationResponse("test2", self.model, params, self.optimization_problem)
        response.Initialize()
        for node in self.sensor_model_part.Nodes:
            node.SetValue(KratosSI.SENSOR_STATUS, (node.Id % 3) / 2)
        self.__UpdateStatusDependents()
        masks = np.array([
            [1, 1, 0, 0],
            [1, 1, 0, 0],
            [0, 0, 0, 1],
            [1, 1, 1, 0],
            [1, 0, 0, 1],
            [0, 1, 0, 1]
        ], dtype=np.float64)
        statuses = np.array([((i + 1) % 3) / 2.0 for i in range(4)], dtype=np.float64)
        scaled = masks * statuses[None, :]
        l1_dists = np.sum(np.abs(scaled[:, None, :] - scaled[None, :, :]), axis=2)
        eps = 0.02
        alpha = 2.0
        x = l1_dists / 1.0
        x_tilde = 1.0 - eps * np.logaddexp(0.0, (1.0 - x) / eps)
        weights = (np.exp(-alpha * x_tilde) - np.exp(-alpha)) / (1.0 - np.exp(-alpha))
        cluster_sizes = np.sum(weights / 6.0, axis=1)
        boltzmann_ta = Kratos.TensorAdaptors.VariableTensorAdaptor(self.domain_model_part.Elements, Kratos.PRESSURE)
        boltzmann_ta.data[:] = cluster_sizes
        boltzmann_op = KratosOA.BoltzmannOperator(2.0)
        boltzmann_op.Update(boltzmann_ta)
        self.assertAlmostEqual(response.CalculateValue(), boltzmann_op.CalculateValue(), 12)

    def test_CalculateGradient1(self):
        params = Kratos.Parameters("""{
            "sensor_group_name"         : "sensors",
            "sensor_mask_name"          : "mask_exp",
            "boltzmann_beta"            : 5,
            "alpha_settings"            : {
                "type": "constant",
                "value": 5.0
            }
        }""")
        response = SensorLocalizationResponse("test4", self.model, params, self.optimization_problem)
        response.Initialize()

        for node in self.sensor_model_part.Nodes:
            node.SetValue(KratosSI.SENSOR_STATUS, (node.Id % 4) / 4)
        self.__UpdateStatusDependents()

        ref_value = response.CalculateValue()
        analytical_gradient = Kratos.TensorAdaptors.VariableTensorAdaptor(self.sensor_model_part.Nodes, Kratos.PRESSURE)
        cta = Kratos.TensorAdaptors.DoubleCombinedTensorAdaptor([analytical_gradient], perform_collect_data_recursively=False, perform_store_data_recursively=False, copy=False)
        response.CalculateGradient({KratosSI.SENSOR_STATUS: cta})

        delta = 1e-8
        for i, node in enumerate(self.sensor_model_part.Nodes):
            node.SetValue(KratosSI.SENSOR_STATUS, node.GetValue(KratosSI.SENSOR_STATUS) + delta)
            self.__UpdateStatusDependents()
            fd_sensitivity = (response.CalculateValue() - ref_value) / delta
            node.SetValue(KratosSI.SENSOR_STATUS, node.GetValue(KratosSI.SENSOR_STATUS) - delta)
            self.assertAlmostEqual(fd_sensitivity, analytical_gradient.data[i], 5)

    def test_CalculateGradient2(self):
        params = Kratos.Parameters("""{
            "sensor_group_name"         : "sensors",
            "sensor_mask_name"          : "mask_exp",
            "boltzmann_beta"            : 5,
            "alpha_settings"            : {
                "type": "constant",
                "value": -5.0
            }
        }""")
        response = SensorLocalizationResponse("test5", self.model, params, self.optimization_problem)
        response.Initialize()

        for node in self.sensor_model_part.Nodes:
            node.SetValue(KratosSI.SENSOR_STATUS, (node.Id % 4) / 4)
        self.__UpdateStatusDependents()

        ref_value = response.CalculateValue()
        analytical_gradient = Kratos.TensorAdaptors.VariableTensorAdaptor(self.sensor_model_part.Nodes, Kratos.PRESSURE)
        cta = Kratos.TensorAdaptors.DoubleCombinedTensorAdaptor([analytical_gradient], perform_collect_data_recursively=False, perform_store_data_recursively=False, copy=False)
        response.CalculateGradient({KratosSI.SENSOR_STATUS: cta})

        delta = 1e-8
        for i, node in enumerate(self.sensor_model_part.Nodes):
            node.SetValue(KratosSI.SENSOR_STATUS, node.GetValue(KratosSI.SENSOR_STATUS) + delta)
            self.__UpdateStatusDependents()
            fd_sensitivity = (response.CalculateValue() - ref_value) / delta
            node.SetValue(KratosSI.SENSOR_STATUS, node.GetValue(KratosSI.SENSOR_STATUS) - delta)
            self.assertAlmostEqual(fd_sensitivity, analytical_gradient.data[i], 5)

    def test_BinaryAndNonBinaryConsistencyAndFD(self):
        # Binary masks with duplicate rows: compare KD-tree vs brute-force and FD gradients.
        for i, node in enumerate(self.sensor_model_part.Nodes):
            node.SetValue(KratosSI.SENSOR_STATUS, 0.2 + 0.2 * i)
        self.sensor_mask_status.Update()
        self.sensor_mask_status_kd_tree.Update()

        utils_kd = KratosSI.Responses.SensorLocalizationResponseUtils(self.sensor_mask_status_kd_tree, 5.0, 1.0, 0.02)
        kd_tree_brute = KratosSI.SensorMaskStatusKDTree(self.sensor_mask_status, 100, 0, False)
        kd_tree_brute.Update()
        utils_brute = KratosSI.Responses.SensorLocalizationResponseUtils(kd_tree_brute, 5.0, 1.0, 0.02)

        for alpha in [-5.0, 0.0, 5.0, 20.0]:
            v_kd = utils_kd.CalculateValue(alpha)
            v_br = utils_brute.CalculateValue(alpha)
            self.assertAlmostEqual(v_kd, v_br, 10)
            g_kd = utils_kd.CalculateGradient(alpha).data.copy()
            g_br = utils_brute.CalculateGradient(alpha).data.copy()
            self.assertTrue(np.allclose(g_kd, g_br, atol=1e-10))

            delta = 1e-7
            for i, node in enumerate(self.sensor_model_part.Nodes):
                orig = node.GetValue(KratosSI.SENSOR_STATUS)
                node.SetValue(KratosSI.SENSOR_STATUS, orig + delta)
                self.sensor_mask_status.Update()
                self.sensor_mask_status_kd_tree.Update()
                fd = (utils_kd.CalculateValue(alpha) - v_kd) / delta
                node.SetValue(KratosSI.SENSOR_STATUS, orig)
                self.assertAlmostEqual(fd, g_kd[i], 4)
            self.sensor_mask_status.Update()
            self.sensor_mask_status_kd_tree.Update()

        # Non-binary continuous masks: verify general path with both KD-tree and brute-force vs FD.
        cont_masks = []
        for idx, vals in enumerate([
            [0.0, 0.3, 0.0, 0.3, 1.0, 0.0],
            [0.7, 0.2, 0.0, 0.7, 0.0, 1.0],
            [0.0, 0.0, 0.5, 0.9, 0.0, 0.0],
            [0.1, 0.4, 1.0, 0.1, 0.8, 1.0],
        ]):
            ta = Kratos.TensorAdaptors.VariableTensorAdaptor(self.domain_model_part.Elements, Kratos.PRESSURE)
            ta.data[:] = np.array(vals, dtype=np.float64)
            cont_masks.append(ta)

        cont_status = KratosSI.SensorMaskStatus(self.sensor_model_part, cont_masks, 0)
        cont_kd = KratosSI.SensorMaskStatusKDTree(cont_status, 100, 0, True)
        cont_br = KratosSI.SensorMaskStatusKDTree(cont_status, 100, 0, False)
        cont_status.Update()
        cont_kd.Update()
        cont_br.Update()

        u_cont_kd = KratosSI.Responses.SensorLocalizationResponseUtils(cont_kd, 5.0, 1.0, 0.02)
        u_cont_br = KratosSI.Responses.SensorLocalizationResponseUtils(cont_br, 5.0, 1.0, 0.02)
        for alpha in [-5.0, 0.0, 5.0]:
            val_kd = u_cont_kd.CalculateValue(alpha)
            val_br = u_cont_br.CalculateValue(alpha)
            self.assertAlmostEqual(val_kd, val_br, 10)
            grad_kd = u_cont_kd.CalculateGradient(alpha).data.copy()
            grad_br = u_cont_br.CalculateGradient(alpha).data.copy()
            self.assertTrue(np.allclose(grad_kd, grad_br, atol=1e-10))

            delta = 1e-7
            for i, node in enumerate(self.sensor_model_part.Nodes):
                orig = node.GetValue(KratosSI.SENSOR_STATUS)
                node.SetValue(KratosSI.SENSOR_STATUS, orig + delta)
                cont_status.Update()
                cont_kd.Update()
                fd = (u_cont_kd.CalculateValue(alpha) - val_kd) / delta
                node.SetValue(KratosSI.SENSOR_STATUS, orig)
                self.assertAlmostEqual(fd, grad_kd[i], 5)
            cont_status.Update()
            cont_kd.Update()

    def test_LinearRampAlphaMethod(self):
        from KratosMultiphysics.SystemIdentificationApplication.responses.sensor_localization_response import LinearRampAlphaMethod

        opt_problem = OptimizationProblem()
        ramp = LinearRampAlphaMethod(
            self.model,
            Kratos.Parameters("""{
                "type"         : "linear_ramp",
                "initial_value": -5.0,
                "final_value"  : 15.0,
                "ramp_period"  : 10
            }"""),
            opt_problem
        )
        self.assertAlmostEqual(ramp.ComputeAlpha(), -5.0, 12)
        for _ in range(5):
            opt_problem.AdvanceStep()
        self.assertAlmostEqual(ramp.ComputeAlpha(), 5.0, 12)
        for _ in range(10):
            opt_problem.AdvanceStep()
        self.assertAlmostEqual(ramp.ComputeAlpha(), 15.0, 12)

    def __UpdateStatusDependents(self) -> None:
        for mask_status_controller in GetMaskStatusControllers(self.sensor_group_data, "mask_exp"):
            mask_status_controller.Update()

if __name__ == '__main__':
    UnitTest.main()