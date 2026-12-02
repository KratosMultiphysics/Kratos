import numpy

import KratosMultiphysics as Kratos
import KratosMultiphysics.OptimizationApplication as KratosOA
import KratosMultiphysics.KratosUnittest as kratos_unittest
from KratosMultiphysics.OptimizationApplication.utilities.optimization_problem import OptimizationProblem
from KratosMultiphysics.OptimizationApplication.utilities.component_data_view import ComponentDataView
from KratosMultiphysics.OptimizationApplication.responses.mass_response_function import MassResponseFunction
from KratosMultiphysics.OptimizationApplication.responses.discrete_value_residual_response_function import DiscreteValueResidualResponseFunction
from KratosMultiphysics.OptimizationApplication.controls.material.material_properties_control import MaterialPropertiesControl

try:
    import scipy
    from KratosMultiphysics.OptimizationApplication.algorithms.algorithm_proximal_trust_region import AlgorithmProximalTrustRegion
    scipy_available = True
except ImportError:
    scipy_available = False


class AlgorithmDataRecorder(Kratos.OutputProcess):
    """Keeps the per-step scalar algorithm data (the algorithm buffer only holds two steps)."""
    def __init__(self, optimization_problem: OptimizationProblem) -> None:
        super().__init__()
        self.optimization_problem = optimization_problem
        self.history: 'list[dict]' = []

    def IsOutputStep(self) -> bool:
        return True

    def PrintOutput(self) -> None:
        data = ComponentDataView("algorithm", self.optimization_problem).GetBufferedData()
        self.history.append({key: value for key, value in data.GetMap().items() if isinstance(value, (int, float))})


@kratos_unittest.skipIf(not scipy_available, "scipy is not available")
class TestAlgorithmProximalTrustRegion(kratos_unittest.TestCase):
    def setUp(self) -> None:
        self.__CreateProblem()

    def __CreateProblem(self) -> None:
        self.model = Kratos.Model()
        self.model_part = self.model.CreateModelPart("test")
        self.model_part.ProcessInfo[Kratos.DOMAIN_SIZE] = 2
        n = 4
        node_id = lambda i, j: j * (n + 1) + i + 1
        for j in range(n + 1):
            for i in range(n + 1):
                self.model_part.CreateNewNode(node_id(i, j), i / n, j / n, 0.0)
        properties = self.model_part.CreateNewProperties(1)
        properties[Kratos.DENSITY] = 1.0
        properties[Kratos.THICKNESS] = 1.0
        element_id = 1
        for j in range(n):
            for i in range(n):
                self.model_part.CreateNewElement("Element2D3N", element_id, [node_id(i, j), node_id(i + 1, j), node_id(i + 1, j + 1)], properties)
                self.model_part.CreateNewElement("Element2D3N", element_id + 1, [node_id(i, j), node_id(i + 1, j + 1), node_id(i, j + 1)], properties)
                element_id += 2

        self.control = MaterialPropertiesControl("control", self.model, Kratos.Parameters("""{
            "model_part_names"     : ["test"],
            "control_variable_name": "DENSITY"
        }"""))
        self.control.Initialize()

        # initial density: a step with a deterministic perturbation
        centroids = numpy.array([[sum(node.X for node in element.GetNodes()) / 3.0] for element in self.model_part.Elements]).ravel()
        density = KratosOA.TensorAdaptors.PropertiesVariableTensorAdaptor(self.model_part.Elements, Kratos.DENSITY)
        density.data[:] = numpy.where(centroids < 0.5, 1.4, 2.6) + 0.1 * numpy.sin(7.0 * numpy.arange(centroids.size))
        density.StoreData()

        self.optimization_problem = OptimizationProblem()
        self.optimization_problem.AddComponent(self.control)
        self.optimization_problem.AddProcessType("output_processes")
        self.recorder = AlgorithmDataRecorder(self.optimization_problem)
        self.optimization_problem.AddProcess("output_processes", self.recorder)

    def __AddTrackingResponse(self, values: 'list[float]') -> None:
        response = DiscreteValueResidualResponseFunction("tracking", self.model, Kratos.Parameters("""{
            "evaluated_model_part_names": ["test"],
            "container_type"            : "element_properties",
            "variable_name"             : "DENSITY",
            "residual_type"             : "exact",
            "list_of_discrete_values"   : """ + str(values) + """
        }"""))
        self.optimization_problem.AddComponent(response)

    def __CreateAlgorithm(self, response_name: str, settings: str, scaling: float = 1.0) -> AlgorithmProximalTrustRegion:
        parameters = Kratos.Parameters("""{
            "module"   : "KratosMultiphysics.OptimizationApplication.algorithms",
            "type"     : "algorithm_proximal_trust_region",
            "objective": {
                "response_expression": \"""" + response_name + """\",
                "type"               : "minimization",
                "scaling"            : """ + repr(scaling) + """
            },
            "controls" : ["control"],
            "settings" : """ + settings + """
        }""")
        return AlgorithmProximalTrustRegion(self.model, parameters, self.optimization_problem)

    def __Run(self, algorithm: AlgorithmProximalTrustRegion) -> bool:
        algorithm.Initialize()
        algorithm.Check()
        converged = algorithm.Solve()
        algorithm.Finalize()
        return converged

    def __CheckMonotoneDecrease(self) -> None:
        total_values = [step["total_value"] for step in self.recorder.history]
        for previous, current in zip(total_values[:-1], total_values[1:]):
            self.assertLessEqual(current, previous + 1e-12)

    def test_ConvexTrackingConvergesToTarget(self):
        # min sum (rho - 2)^2: the minimizer is rho = 2
        self.__AddTrackingResponse([2.0])
        algorithm = self.__CreateAlgorithm("tracking", """{
            "stationarity_tolerance": 1e-8,
            "control_settings": [{
                "control_name"    : "control",
                "model_part_names": ["test"],
                "metric"          : { "type": "euclidean" },
                "regularizer"     : { "type": "none" }
            }],
            "model"        : { "type": "zero" },
            "conv_settings": { "max_iter": 200 }
        }""")
        self.assertTrue(self.__Run(algorithm))
        self.assertLessEqual(self.recorder.history[-1]["stationarity_bound"], 1e-8)
        self.assertLess(len(self.recorder.history), 200)
        self.assertVectorAlmostEqual(algorithm.GetCurrentControlField().data, numpy.full(32, 2.0), 6)
        self.__CheckMonotoneDecrease()

    def test_DoubleWellStationarity(self):
        # nonconvex smooth part: sum (rho - 1)^2 (rho - 3)^2, each element goes to the well of its initial half
        for metric, model in [("lumped_mass", "lbfgs"), ("h1", "lbfgs"), ("h1", "zero")]:
            with self.subTest(metric=metric, model=model):
                self.__CreateProblem()
                self.__AddTrackingResponse([1.0, 3.0])
                algorithm = self.__CreateAlgorithm("tracking", """{
                    "stationarity_tolerance": 1e-6,
                    "control_settings": [{
                        "control_name"    : "control",
                        "model_part_names": ["test"],
                        "metric"          : { "type": \"""" + metric + """\", "length_scale": 0.25 },
                        "regularizer"     : { "type": "none" }
                    }],
                    "model"        : { "type": \"""" + model + """\" },
                    "conv_settings": { "max_iter": 300 }
                }""")
                self.assertTrue(self.__Run(algorithm))
                self.assertLessEqual(self.recorder.history[-1]["stationarity_bound"], 1e-6)
                self.__CheckMonotoneDecrease()
                # the wells are reached in both halves
                rho = algorithm.GetCurrentControlField().data
                self.assertTrue(numpy.all((rho > 0.8) & (rho < 3.2)))
                self.assertGreater(numpy.ptp(rho), 1.0)

    def test_ControlScaleInvariance(self):
        # rho -> c rho with objective scaling c^-4 and control_scale c gives identical iterates in rho / c;
        # c is a power of two so that the scaling is exact in floating point arithmetic
        results = []
        for c in [1.0, 2.0 ** 33]:
            self.__CreateProblem()
            density = KratosOA.TensorAdaptors.PropertiesVariableTensorAdaptor(self.model_part.Elements, Kratos.DENSITY)
            density.CollectData()
            density.data[:] *= c
            density.StoreData()
            self.__AddTrackingResponse([1.0 * c, 3.0 * c])
            algorithm = self.__CreateAlgorithm("tracking", """{
                "stationarity_tolerance": 1e-6,
                "control_settings": [{
                    "control_name"    : "control",
                    "model_part_names": ["test"],
                    "control_scale"   : """ + repr(c) + """,
                    "metric"          : { "type": "h1", "length_scale": 0.25 },
                    "regularizer"     : { "type": "none" }
                }],
                "conv_settings": { "max_iter": 300 }
            }""", c ** -4)
            self.assertTrue(self.__Run(algorithm))
            results.append((len(self.recorder.history), numpy.array(algorithm.GetCurrentControlField().data) / c))
        self.assertEqual(results[0][0], results[1][0])
        self.assertVectorAlmostEqual(results[0][1], results[1][1], 12)

    def test_MassMinimizationMechanics(self):
        # linear objective: every step is limited by the trust region
        self.optimization_problem.AddComponent(MassResponseFunction("mass", self.model, Kratos.Parameters("""{"evaluated_model_part_names": ["test"]}""")))
        algorithm = self.__CreateAlgorithm("mass", """{
            "control_settings": [{
                "control_name"    : "control",
                "model_part_names": ["test"],
                "metric"          : { "type": "lumped_mass" },
                "regularizer"     : { "type": "none" }
            }],
            "trust_region" : { "initial_radius": 0.05, "max_radius": 0.2 },
            "conv_settings": { "max_iter": 3 }
        }""")
        self.assertTrue(self.__Run(algorithm))
        self.assertEqual(len(self.recorder.history), 4)
        for key in ["std_obj_value", "regularizer_value", "total_value", "stationarity_bound", "trust_region_radius", "rho", "num_trials",
                    "step_norm", "prox_calls", "dual_iterations", "model_step_iterations", "model_step_used", "model_norm_bound", "cumulative_trials", "cumulative_evaluations"]:
            self.assertIn(key, self.recorder.history[-1])
        for previous, current in zip(self.recorder.history[:-1], self.recorder.history[1:]):
            self.assertLessEqual(current["step_norm"], previous["trust_region_radius"] * (1.0 + 1e-12))
            self.assertGreaterEqual(current["rho"], 0.1)
        self.assertAlmostEqual(self.recorder.history[-1]["trust_region_radius"], 0.2)
        self.__CheckMonotoneDecrease()

    def test_NoControlSettings(self):
        # without control settings the method is a trust-region gradient method (R = 0)
        self.__AddTrackingResponse([2.0])
        algorithm = self.__CreateAlgorithm("tracking", """{
            "stationarity_tolerance": 1e-8,
            "conv_settings": { "max_iter": 100 }
        }""")
        self.assertTrue(self.__Run(algorithm))
        self.assertVectorAlmostEqual(algorithm.GetCurrentControlField().data, numpy.full(32, 2.0), 7)
        self.assertEqual(self.recorder.history[-1]["regularizer_value"], 0.0)

    def test_InvalidSettings(self):
        self.__AddTrackingResponse([2.0])
        with self.assertRaises(RuntimeError):
            self.__CreateAlgorithm("tracking", """{"control_settings": [{"control_name": "unknown"}]}""")
        with self.assertRaises(RuntimeError):
            self.__CreateAlgorithm("tracking", """{"control_settings": [{"control_name": "control", "metric": {"type": "h1"}}]}""")
        with self.assertRaises(RuntimeError):
            self.__CreateAlgorithm("tracking", """{"sigma": 1.5}""")
        with self.assertRaises(RuntimeError):
            self.__CreateAlgorithm("tracking", """{"control_settings": [{"control_name": "control", "model_part_names": ["test"], "regularizer": {"type": "total_variation"}}]}""")

    def __ControlSettings(self, graph: str) -> str:
        # the h1 metric needs the graph of the control
        return """{"control_settings": [{"control_name": "control", "model_part_names": ["test"], "graph": """ + graph + """, "metric": {"type": "h1", "length_scale": 0.25}}]}"""

    def __CreateFromGraph(self, graph: str) -> AlgorithmProximalTrustRegion:
        self.setUp()  # an algorithm needs a fresh optimization problem
        self.__AddTrackingResponse([2.0])
        return self.__CreateAlgorithm("tracking", self.__ControlSettings(graph))

    def test_InvalidGraphSettings(self):
        # rejected when reading the settings
        for graph in ['{"type": "bogus"}', '{"type": "radius", "radius": 0.0}', '{"type": "radius", "radius": -1.0}', '{"edge_weighting": "bogus"}']:
            with self.assertRaises(RuntimeError, msg=graph):
                self.__CreateFromGraph(graph)
        # point graphs and edge weights are not available on element fields (rejected when the operators are built)
        for graph in ['{"type": "radius", "radius": 1.0}', '{"type": "mesh_edges"}', '{"edge_weighting": "inverse_distance"}']:
            algorithm = self.__CreateFromGraph(graph)
            with self.assertRaises(RuntimeError, msg=graph):
                algorithm.Initialize()
        # the default and element_faces graphs are the element face graph
        for graph in ['{"type": "default"}', '{"type": "element_faces"}']:
            self.__CreateFromGraph(graph).Initialize()


if __name__ == "__main__":
    kratos_unittest.main()
