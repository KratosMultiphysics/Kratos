import KratosMultiphysics as Kratos
import KratosMultiphysics.SystemIdentificationApplication as KratosSI
import KratosMultiphysics.OptimizationApplication as KratosOA
import KratosMultiphysics.KratosUnittest as UnitTest
from KratosMultiphysics.SystemIdentificationApplication.utilities.sensor_utils import CreateSensors
from KratosMultiphysics.OptimizationApplication.utilities.optimization_problem import OptimizationProblem
from KratosMultiphysics.OptimizationApplication.utilities.component_data_view import ComponentDataView
from KratosMultiphysics.SystemIdentificationApplication.utilities.sensor_utils import SetSensors
from KratosMultiphysics.SystemIdentificationApplication.responses.sensor_isolation_response import SensorIsolationResponse

class TestSensorIsolationResponse(UnitTest.TestCase):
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

        cls.sensor_model_part = cls.model.CreateModelPart("sensors")
        cls.sensors = CreateSensors(cls.sensor_model_part, cls.domain_model_part, parameters)

        cls.optimization_problem = OptimizationProblem()
        cls.sensor_group_data = ComponentDataView("sensors", cls.optimization_problem)
        SetSensors(cls.sensor_group_data, cls.sensors)

        for sensor in cls.sensors:
            sensor.GetNode().SetValue(KratosSI.SENSOR_STATUS, (sensor.GetNode().Id % 3) / 2)

        params = Kratos.Parameters("""{
            "sensor_group_name": "sensors",
            "isolation_radius" : 10.0
        }""")

        cls.response = SensorIsolationResponse("test", cls.model, params, cls.optimization_problem)
        cls.response.Initialize()

    def test_CalculateValue(self):
        distance = 0.0
        for node_i in self.sensor_model_part.Nodes:
            for node_j in self.sensor_model_part.Nodes:
                if node_i.Id != node_j.Id:
                    current_distance = ((node_i.X - node_j.X) ** 2 + (node_i.Y - node_j.Y) ** 2 + (node_i.Z - node_j.Z) ** 2) ** (0.5)
                    if current_distance > 10.0:
                        current_distance = 0.0
                    else:
                        x = 1.0 - current_distance / 10.0
                        current_distance = x*x*(3.0-2.0*x)
                    distance += node_i.GetValue(KratosSI.SENSOR_STATUS) * node_j.GetValue(KratosSI.SENSOR_STATUS) * current_distance
        self.assertAlmostEqual(self.response.CalculateValue(), distance * 0.5)

    def test_CalculateGradient(self):
        ref_value = self.response.CalculateValue()
        analytical_gradient = Kratos.TensorAdaptors.VariableTensorAdaptor(self.sensor_model_part.Nodes, Kratos.PRESSURE)
        cta = Kratos.TensorAdaptors.DoubleCombinedTensorAdaptor([analytical_gradient], copy=False)
        self.response.CalculateGradient({KratosSI.SENSOR_STATUS: cta})

        delta = 1e-8
        for i, node in enumerate(self.sensor_model_part.Nodes):
            node.SetValue(KratosSI.SENSOR_STATUS, node.GetValue(KratosSI.SENSOR_STATUS) + delta)
            fd_sensitivity = (self.response.CalculateValue() - ref_value) / delta
            node.SetValue(KratosSI.SENSOR_STATUS, node.GetValue(KratosSI.SENSOR_STATUS) - delta)
            self.assertAlmostEqual(fd_sensitivity, analytical_gradient.data[i])

    def test_CalculateValueWithPenaltyFactor(self):
        for p in (2.0, 3.0):
            params = Kratos.Parameters(f"""{{
                "sensor_group_name": "sensors",
                "isolation_radius" : 10.0,
                "penalty_factor"   : {p}
            }}""")
            response = SensorIsolationResponse(f"test_p_{int(p)}", self.model, params, self.optimization_problem)
            response.Initialize()

            expected = 0.0
            for node_i in self.sensor_model_part.Nodes:
                for node_j in self.sensor_model_part.Nodes:
                    if node_i.Id != node_j.Id:
                        dist = ((node_i.X - node_j.X) ** 2 + (node_i.Y - node_j.Y) ** 2 + (node_i.Z - node_j.Z) ** 2) ** 0.5
                        if dist <= 10.0:
                            x = 1.0 - dist / 10.0
                            w = x * x * (3.0 - 2.0 * x)
                            expected += (node_i.GetValue(KratosSI.SENSOR_STATUS) ** p) * (node_j.GetValue(KratosSI.SENSOR_STATUS) ** p) * w
            self.assertAlmostEqual(response.CalculateValue(), expected * 0.5)

        # Diffuse uniform field scales by s**(2*(p-1)) relative to p=1.0.
        orig_statuses = [node.GetValue(KratosSI.SENSOR_STATUS) for node in self.sensor_model_part.Nodes]
        try:
            s_diffuse = 0.003
            for node in self.sensor_model_part.Nodes:
                node.SetValue(KratosSI.SENSOR_STATUS, s_diffuse)
            val_p1 = self.response.CalculateValue()
            for p in (2.0, 3.0):
                params = Kratos.Parameters(f"""{{
                    "sensor_group_name": "sensors",
                    "isolation_radius" : 10.0,
                    "penalty_factor"   : {p}
                }}""")
                response = SensorIsolationResponse(f"test_diffuse_{int(p)}", self.model, params, self.optimization_problem)
                response.Initialize()
                self.assertAlmostEqual(response.CalculateValue(), val_p1 * (s_diffuse ** (2.0 * (p - 1.0))), places=12)
        finally:
            for node, status in zip(self.sensor_model_part.Nodes, orig_statuses):
                node.SetValue(KratosSI.SENSOR_STATUS, status)

    def test_CalculateGradientWithPenaltyFactor(self):
        for p in (2.0, 3.0):
            params = Kratos.Parameters(f"""{{
                "sensor_group_name": "sensors",
                "isolation_radius" : 10.0,
                "penalty_factor"   : {p}
            }}""")
            response = SensorIsolationResponse(f"test_grad_p_{int(p)}", self.model, params, self.optimization_problem)
            response.Initialize()

            analytical_gradient = Kratos.TensorAdaptors.VariableTensorAdaptor(self.sensor_model_part.Nodes, Kratos.PRESSURE)
            cta = Kratos.TensorAdaptors.DoubleCombinedTensorAdaptor([analytical_gradient], copy=False)
            response.CalculateGradient({KratosSI.SENSOR_STATUS: cta})

            delta = 1e-6
            for i, node in enumerate(self.sensor_model_part.Nodes):
                s0 = node.GetValue(KratosSI.SENSOR_STATUS)
                if s0 == 0.0:
                    fd_delta = 1e-8
                    node.SetValue(KratosSI.SENSOR_STATUS, fd_delta)
                    f_plus = response.CalculateValue()
                    node.SetValue(KratosSI.SENSOR_STATUS, s0)
                    fd_sensitivity = (f_plus - response.CalculateValue()) / fd_delta
                else:
                    node.SetValue(KratosSI.SENSOR_STATUS, s0 + delta)
                    f_plus = response.CalculateValue()
                    node.SetValue(KratosSI.SENSOR_STATUS, s0 - delta)
                    f_minus = response.CalculateValue()
                    node.SetValue(KratosSI.SENSOR_STATUS, s0)
                    fd_sensitivity = (f_plus - f_minus) / (2.0 * delta)
                self.assertAlmostEqual(fd_sensitivity, analytical_gradient.data[i], places=6)

    def test_InvalidPenaltyFactor(self):
        for invalid_p in (0.5, 0.0):
            params = Kratos.Parameters(f"""{{
                "sensor_group_name": "sensors",
                "isolation_radius" : 10.0,
                "penalty_factor"   : {invalid_p}
            }}""")
            with self.assertRaises(RuntimeError):
                SensorIsolationResponse("invalid", self.model, params, self.optimization_problem)

        with self.assertRaises(RuntimeError):
            KratosSI.Responses.SensorIsolationResponseUtils.CalculateValue(
                self.sensor_model_part, 10.0, self.response.distance_matrix, 0.5
            )
        with self.assertRaises(RuntimeError):
            KratosSI.Responses.SensorIsolationResponseUtils.CalculateGradient(
                self.sensor_model_part, 10.0, self.response.distance_matrix, 0.5
            )

if __name__ == '__main__':
    UnitTest.main()