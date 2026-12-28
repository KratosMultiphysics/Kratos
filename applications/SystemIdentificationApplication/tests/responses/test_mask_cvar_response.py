import tempfile
import shutil
import numpy as np
import KratosMultiphysics as Kratos
import KratosMultiphysics.OptimizationApplication as KratosOA
import KratosMultiphysics.SystemIdentificationApplication as KratosSI
import KratosMultiphysics.KratosUnittest as UnitTest
from KratosMultiphysics.OptimizationApplication.optimization_analysis import OptimizationAnalysis
from KratosMultiphysics.OptimizationApplication.utilities.optimization_problem import OptimizationProblem
from KratosMultiphysics.OptimizationApplication.utilities.component_data_view import ComponentDataView
from KratosMultiphysics.OptimizationApplication.controls.cvar_control import CVaRControl
from KratosMultiphysics.OptimizationApplication.controls.master_control import MasterControl
from KratosMultiphysics.OptimizationApplication.responses.response_routine import ResponseRoutine
from KratosMultiphysics.SystemIdentificationApplication.controls.sensor_status_control import SensorStatusControl
from KratosMultiphysics.SystemIdentificationApplication.utilities.sensor_utils import CreateSensors
from KratosMultiphysics.SystemIdentificationApplication.utilities.sensor_utils import SetSensors
from KratosMultiphysics.SystemIdentificationApplication.utilities.sensor_utils import AddMaskStatusController
from KratosMultiphysics.SystemIdentificationApplication.utilities.sensor_utils import GetMaskStatusControllers
from KratosMultiphysics.SystemIdentificationApplication.responses.sensor_count_response import SensorCountResponse
from KratosMultiphysics.SystemIdentificationApplication.responses.mask_cvar_response import MaskCVaRResponse


class TestMaskCVaRResponse(UnitTest.TestCase):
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

        mask_sets = [
            [
                np.array([1, 1, 0, 1, 1, 0], dtype=np.float64),
                np.array([1, 1, 0, 1, 0, 1], dtype=np.float64),
                np.array([0, 0, 0, 1, 0, 0], dtype=np.float64),
                np.array([0, 0, 1, 0, 1, 1], dtype=np.float64),
            ],
            [
                np.array([0, 1, 1, 0, 1, 0], dtype=np.float64),
                np.array([1, 0, 1, 1, 0, 0], dtype=np.float64),
                np.array([0, 1, 0, 1, 1, 1], dtype=np.float64),
                np.array([1, 0, 0, 0, 1, 1], dtype=np.float64),
            ],
            [
                np.array([1, 0, 0, 1, 0, 1], dtype=np.float64),
                np.array([0, 1, 1, 0, 1, 0], dtype=np.float64),
                np.array([1, 0, 1, 0, 0, 1], dtype=np.float64),
                np.array([0, 1, 0, 1, 1, 0], dtype=np.float64),
            ],
            [
                np.array([1, 1, 1, 0, 0, 0], dtype=np.float64),
                np.array([0, 0, 0, 1, 1, 1], dtype=np.float64),
                np.array([1, 0, 1, 1, 0, 0], dtype=np.float64),
                np.array([0, 1, 0, 0, 1, 1], dtype=np.float64),
            ],
        ]
        cls.mask_names = ["mask_exp_1", "mask_exp_2", "mask_exp_3", "mask_exp_4"]
        for mask_name, mask_set in zip(cls.mask_names, mask_sets):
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

    def _VerifyGradientFD(self, response: MaskCVaRResponse, cvar_ctrl: CVaRControl, places: int = 5) -> None:
        ref_value = response.CalculateValue()

        sensor_ta = Kratos.TensorAdaptors.VariableTensorAdaptor(self.sensor_model_part.Nodes, Kratos.PRESSURE)
        sensor_cta = Kratos.TensorAdaptors.DoubleCombinedTensorAdaptor(
            [sensor_ta], perform_collect_data_recursively=False, perform_store_data_recursively=False, copy=False
        )
        cvar_ta = cvar_ctrl.GetEmptyField()
        cvar_cta = Kratos.TensorAdaptors.DoubleCombinedTensorAdaptor(
            [cvar_ta], perform_collect_data_recursively=False, perform_store_data_recursively=False, copy=False
        )
        grad_map = {
            KratosSI.SENSOR_STATUS: sensor_cta,
            KratosOA.CVAR_THRESHOLD: cvar_cta
        }
        response.CalculateGradient(grad_map)

        analytical_sensor_grad = sensor_cta.GetTensorAdaptors()[0]
        analytical_alpha_grad = float(cvar_cta.GetTensorAdaptors()[0].data[0])

        delta = 1e-7
        for i_node, node in enumerate(self.sensor_model_part.Nodes):
            orig = node.GetValue(KratosSI.SENSOR_STATUS)
            node.SetValue(KratosSI.SENSOR_STATUS, orig + delta)
            self._UpdateAllMasks()
            val_plus = response.CalculateValue()
            node.SetValue(KratosSI.SENSOR_STATUS, orig - delta)
            self._UpdateAllMasks()
            val_minus = response.CalculateValue()
            node.SetValue(KratosSI.SENSOR_STATUS, orig)
            self.assertAlmostEqual((val_plus - val_minus) / (2.0 * delta), analytical_sensor_grad.data[i_node], places=places)
        self._UpdateAllMasks()

        orig_alpha = float(cvar_ctrl.GetControlField().data[0])
        alpha_field = cvar_ctrl.GetEmptyField()
        alpha_field.data[0] = orig_alpha + delta
        cvar_ctrl.Update(alpha_field)
        val_plus = response.CalculateValue()
        alpha_field.data[0] = orig_alpha - delta
        cvar_ctrl.Update(alpha_field)
        val_minus = response.CalculateValue()
        alpha_field.data[0] = orig_alpha
        cvar_ctrl.Update(alpha_field)
        self.assertAlmostEqual((val_plus - val_minus) / (2.0 * delta), analytical_alpha_grad, places=places)
        self.assertAlmostEqual(response.CalculateValue(), ref_value, places=12)

    def test_MaskCVaRLocalizationAndGradient(self):
        for i_node, node in enumerate(self.sensor_model_part.Nodes):
            node.SetValue(KratosSI.SENSOR_STATUS, (i_node + 1) / 5.0)
        self._UpdateAllMasks()

        cvar_ctrl = CVaRControl("cvar_loc_ctrl", self.model, Kratos.Parameters("""{}"""), self.optimization_problem)
        self.optimization_problem.AddComponent(cvar_ctrl)
        cvar_ctrl.Initialize()

        cvar_resp = MaskCVaRResponse("mask_cvar_loc", self.model, Kratos.Parameters("""{
            "cvar_control_name": "cvar_loc_ctrl",
            "confidence_level": 0.75,
            "smoothing_lambda": 0.02,
            "sensor_group_name": "sensors",
            "sensor_mask_names": [],
            "response_template": {
                "type": "sensor_localization_response",
                "module": "KratosMultiphysics.SystemIdentificationApplication.responses",
                "settings": {
                    "boltzmann_beta": 4.0,
                    "alpha_settings": {"type": "constant", "value": 2.0}
                }
            }
        }"""), self.optimization_problem)
        self.optimization_problem.AddComponent(cvar_resp)
        cvar_resp.Initialize()

        self.assertEqual(cvar_resp.resolved_mask_names, self.mask_names)
        self._VerifyGradientFD(cvar_resp, cvar_ctrl, places=5)
        self.assertIn("exact_sample_cvar", cvar_resp.GetCVaRDiagnostics())
        self.assertIn("grad_split_half_cosine", cvar_resp.GetSAADiagnostics())

    def test_MaskCVaRInverseDistanceAndMasterControl(self):
        for i_node, node in enumerate(self.sensor_model_part.Nodes):
            node.SetValue(KratosSI.SENSOR_STATUS, 0.2 + 0.15 * i_node)
        self._UpdateAllMasks()

        sensor_ctrl = SensorStatusControl("sensor_ctrl", self.model, Kratos.Parameters("""{
            "sensor_group_name": "sensors",
            "sensor_mask_names": [],
            "control_variable_bounds": [0.0, 1.0],
            "projection_settings": {"type": "identity_projection"}
        }"""), self.optimization_problem)
        cvar_ctrl = CVaRControl("cvar_inv_ctrl", self.model, Kratos.Parameters("""{}"""), self.optimization_problem)
        self.optimization_problem.AddComponent(sensor_ctrl)
        self.optimization_problem.AddComponent(cvar_ctrl)

        cvar_resp = MaskCVaRResponse("mask_cvar_inv", self.model, Kratos.Parameters("""{
            "cvar_control_name": "cvar_inv_ctrl",
            "confidence_level": 0.75,
            "smoothing_lambda": 0.02,
            "sensor_group_name": "sensors",
            "response_template": {
                "type": "inverse_distance_discounted_sensor_localization_response",
                "module": "KratosMultiphysics.SystemIdentificationApplication.responses",
                "settings": {
                    "boltzmann_beta": 4.0,
                    "required_number_of_sensors": 2.0,
                    "alpha_settings": {"type": "constant", "value": 2.0}
                }
            }
        }"""), self.optimization_problem)
        count_resp = SensorCountResponse("sensor_count", self.model, Kratos.Parameters("""{
            "sensor_group_name": "sensors"
        }"""))
        self.optimization_problem.AddComponent(cvar_resp)
        self.optimization_problem.AddComponent(count_resp)

        master = MasterControl()
        master.AddControl(sensor_ctrl)
        master.AddControl(cvar_ctrl)
        master.Initialize()

        cvar_routine = ResponseRoutine(master, cvar_resp)
        count_routine = ResponseRoutine(master, count_resp)
        cvar_routine.Initialize()
        count_routine.Initialize()

        field = master.GetControlField()
        cvar_routine.CalculateValue(field)
        cvar_grad = cvar_routine.CalculateGradient()
        self.assertEqual(cvar_grad.GetTensorAdaptors()[0].data.size, 4)
        self.assertEqual(cvar_grad.GetTensorAdaptors()[1].data.size, 1)

        count_routine.CalculateValue(field)
        count_grad = count_routine.CalculateGradient()
        # SensorCountResponse must have zero gradient for CVaRControl.
        self.assertAlmostEqual(float(count_grad.GetTensorAdaptors()[1].data[0]), 0.0, places=12)

    def test_MaskCVaRJointMinimizationWithVTUAndASCIIOutput(self):
        tmp_dir = tempfile.mkdtemp(prefix="kratos_mask_cvar_opt_")
        try:
            for i_node, node in enumerate(self.sensor_model_part.Nodes):
                node.SetValue(KratosSI.SENSOR_STATUS, 0.5)
            self._UpdateAllMasks()

            opt_problem = OptimizationProblem()
            sensor_ctrl = SensorStatusControl("sensor_ctrl", self.model, Kratos.Parameters("""{
                "sensor_group_name": "sensors",
                "sensor_mask_names": [],
                "control_variable_bounds": [0.0, 1.0],
                "projection_settings": {"type": "identity_projection"}
            }"""), opt_problem)
            cvar_ctrl = CVaRControl("cvar_opt_ctrl", self.model, Kratos.Parameters("""{
                "initial_value": 0.0
            }"""), opt_problem)
            opt_problem.AddComponent(sensor_ctrl)
            opt_problem.AddComponent(cvar_ctrl)

            # Share the prebuilt sensor group data on opt_problem.
            sensor_data = ComponentDataView("sensors", opt_problem)
            SetSensors(sensor_data, self.sensors)
            for mask_name in self.mask_names:
                for ctrl in GetMaskStatusControllers(self.sensor_group_data, mask_name):
                    AddMaskStatusController(sensor_data, mask_name, ctrl)

            cvar_resp = MaskCVaRResponse("mask_cvar_opt", self.model, Kratos.Parameters("""{
                "cvar_control_name": "cvar_opt_ctrl",
                "confidence_level": 0.75,
                "smoothing_lambda": 0.02,
                "auto_initialize_threshold": true,
                "sensor_group_name": "sensors",
                "response_template": {
                    "type": "sensor_localization_response",
                    "module": "KratosMultiphysics.SystemIdentificationApplication.responses",
                    "settings": {
                        "boltzmann_beta": 4.0,
                        "alpha_settings": {"type": "constant", "value": 2.0}
                    }
                }
            }"""), opt_problem)
            opt_problem.AddComponent(cvar_resp)

            params = Kratos.Parameters("""{
                "problem_data": {"parallel_type": "OpenMP", "echo_level": 0},
                "algorithm_settings": {
                    "type": "algorithm_steepest_descent",
                    "controls": ["sensor_ctrl", "cvar_opt_ctrl"],
                    "objective": {"response_expression": "mask_cvar_opt", "type": "minimization"},
                    "settings": {
                        "line_search": {"type": "BB_step", "init_step": 0.05, "max_step": 0.2, "gradient_scaling": "inf_norm"},
                        "conv_settings": {"max_iter": 5}
                    }
                },
                "processes": {
                    "optimization_data_processes": {
                        "output_processes": [
                            {
                                "type": "optimization_problem_ascii_output_process",
                                "module": "KratosMultiphysics.OptimizationApplication.processes",
                                "settings": {"output_file_name": \"""" + tmp_dir + """/mask_cvar.csv"}
                            },
                            {
                                "type": "optimization_problem_vtu_output_process",
                                "module": "KratosMultiphysics.OptimizationApplication.processes",
                                "settings": {
                                    "output_path": \"""" + tmp_dir + """/vtu",
                                    "save_output_files_in_folder": true
                                }
                            }
                        ]
                    }
                }
            }""")

            from KratosMultiphysics.OptimizationApplication.utilities.optimization_problem_utilities import OptimizationComponentFactory
            from KratosMultiphysics.OptimizationApplication.utilities.helper_utilities import CallOnAll

            params.ValidateAndAssignDefaults(OptimizationAnalysis.GetDefaultParameters())
            algo_settings = params["algorithm_settings"]
            algo_settings.AddMissingParameters(Kratos.Parameters("""{"module": "KratosMultiphysics.OptimizationApplication.algorithms"}"""))
            algorithm = OptimizationComponentFactory(self.model, algo_settings, opt_problem)

            for proc_type in algorithm.GetProcessesOrder():
                opt_problem.AddProcessType(proc_type)
                opt_data_procs = params["processes"]["optimization_data_processes"]
                if opt_data_procs.Has(proc_type):
                    for proc_settings in opt_data_procs[proc_type].values():
                        proc_settings.AddMissingParameters(Kratos.Parameters("""{"module": "KratosMultiphysics.OptimizationApplication.optimization_data_processes"}"""))
                        opt_problem.AddProcess(proc_type, OptimizationComponentFactory(self.model, proc_settings, opt_problem))
                CallOnAll(opt_problem.GetListOfProcesses(proc_type), Kratos.Process.ExecuteInitialize)
                CallOnAll(opt_problem.GetListOfProcesses(proc_type), Kratos.Process.ExecuteBeforeSolutionLoop)

            algorithm.Initialize()
            initial_val = cvar_resp.CalculateValue()
            algorithm.Check()
            algorithm.Solve()
            for proc_type in algorithm.GetProcessesOrder():
                CallOnAll(opt_problem.GetListOfProcesses(proc_type), Kratos.Process.ExecuteFinalize)
            algorithm.Finalize()

            self.assertLessEqual(cvar_resp.CalculateValue(), initial_val + 1e-12)
        finally:
            shutil.rmtree(tmp_dir, ignore_errors=True)


if __name__ == "__main__":
    UnitTest.main()
