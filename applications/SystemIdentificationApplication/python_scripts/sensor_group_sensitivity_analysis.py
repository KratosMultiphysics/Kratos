from pathlib import Path
import tempfile
import numpy
import KratosMultiphysics as Kratos
import KratosMultiphysics.SystemIdentificationApplication as KratosSI

from KratosMultiphysics.OptimizationApplication.optimization_analysis import OptimizationAnalysis
from KratosMultiphysics.OptimizationApplication.utilities.component_data_view import ComponentDataView
from KratosMultiphysics.OptimizationApplication.utilities.helper_utilities import CallOnAll
from KratosMultiphysics.OptimizationApplication.utilities.optimization_problem_utilities import OptimizationComponentFactory
from KratosMultiphysics.SystemIdentificationApplication.utilities.sensor_utils import GetSensors
from KratosMultiphysics.SystemIdentificationApplication.sensor_sensitivity_solvers.response_sensitivity_analysis import ResponseSensitivityAnalysis
from KratosMultiphysics.OptimizationApplication.utilities.logger_utilities import OptimizationAlgorithmTimeLogger

class SensorGroupSensitivityAnalysis(OptimizationAnalysis):
    @classmethod
    def GetDefaultParameters(cls) -> Kratos.Parameters:
        return Kratos.Parameters("""{
            "problem_data"      : {},
            "model_parts"       : [],
            "analyses"          : [],
            "algorithm_settings": {},
            "processes"  : {
                "kratos_processes"           : {},
                "optimization_data_processes": {}
            }
        }""")

    def Run(self):
        self.Initialize()
        self.Check()
        self.__Solve()
        self.Finalize()

    def _CreateResponses(self):
        pass

    def _CreateControls(self):
        pass

    def _CreateAlgorithm(self):
        default_settings = Kratos.Parameters("""{
            "module"            : "KratosMultiphysics.SystemIdentificationApplication.sensor_sensitivity_solvers",
            "sensor_group_name" : "",
            "control_variable"  : "",
            "control_model_part": "",
            "control_container" : ""
        }""")
        algorithm_settings = self.project_parameters["algorithm_settings"]
        algorithm_settings.AddMissingParameters(default_settings)
        self.sensor_group_name = algorithm_settings["sensor_group_name"].GetString()
        self.control_variable = Kratos.KratosGlobals.GetVariable(algorithm_settings["control_variable"].GetString() + "_SENSITIVITY")
        self.control_container = algorithm_settings["control_container"].GetString()
        self.control_model_part_name = algorithm_settings["control_model_part"].GetString()

        self._algorithm = OptimizationComponentFactory(self.model, algorithm_settings, self.optimization_problem)

    def GetAlgorithm(self) -> ResponseSensitivityAnalysis:
        return self._algorithm

    def __Solve(self) -> None:
        # first get the sensors list
        sensor_group_data = ComponentDataView(self.sensor_group_name, self.optimization_problem)
        list_of_sensors = GetSensors(sensor_group_data)

        sensor_model_part = self.model[self.sensor_group_name]
        computing_model_part: Kratos.ModelPart = self.GetAlgorithm()._GetSolver().GetComputingModelPart()

        # clear sensor data containers
        for sensor in list_of_sensors:
            sensor.ClearTensorAdaptors()

        for process_type in self.GetAlgorithm().GetProcessesOrder():
            CallOnAll(self.optimization_problem.GetListOfProcesses(process_type), Kratos.Process.ExecuteBeforeSolutionLoop)

        if self.control_container == "nodal_historical":
            container = (self.model[self.control_model_part_name].Nodes, True)
        elif self.control_container == "nodal_non_historical":
            container = (self.model[self.control_model_part_name].Nodes, False)
        elif self.control_container == "conditions":
            container = (self.model[self.control_model_part_name].Conditions, False)
        elif self.control_container == "elements":
            container = (self.model[self.control_model_part_name].Elements, False)
        else:
            raise RuntimeError(f"Unsupported control container type [ control_container = \"{self.control_container}\" ]. Followings are supported:\n\t" + "\n\t".join(["nodal_historical", "nodal_non_historical", "conditions", "elements"]))

        with tempfile.TemporaryDirectory(prefix="kratos_sensor_sensitivity_") as temp_dir:
            policy_state_prefix = str(Path(temp_dir) / "policy_initial_state")
            for execution_policy in self.optimization_problem.GetListOfExecutionPolicies():
                with OptimizationAlgorithmTimeLogger(self.__class__.__name__,self.optimization_problem.GetStep()):
                    sensor_model_part.ProcessInfo[KratosSI.TEST_ANALYSIS_NAME] = execution_policy.GetName()
                    computing_model_part.ProcessInfo[KratosSI.TEST_ANALYSIS_NAME] = execution_policy.GetName()

                    # run the test analysis corresponding to a given load case
                    execution_policy.Execute()

                    Path(f"{policy_state_prefix}.rest").unlink(missing_ok=True)
                    Kratos.FileSerializer(policy_state_prefix, Kratos.SerializerTraceType.SERIALIZER_NO_TRACE, True).Save(
                        computing_model_part.FullName(), computing_model_part
                    )

                    for sensor in list_of_sensors:
                        Kratos.FileSerializer(policy_state_prefix, Kratos.SerializerTraceType.SERIALIZER_NO_TRACE, True).Load(
                            computing_model_part.FullName(), computing_model_part
                        )
                        self.GetAlgorithm()._GetSolver().Clear()

                        self.optimization_problem.AdvanceStep()

                        sensor_model_part.ProcessInfo[Kratos.STEP] = self.optimization_problem.GetStep()
                        computing_model_part.ProcessInfo[Kratos.STEP] = self.optimization_problem.GetStep()

                        sensor_model_part.ProcessInfo[KratosSI.SENSOR_NAME] = sensor.GetName()
                        computing_model_part.ProcessInfo[KratosSI.SENSOR_NAME] = sensor.GetName()

                        for process_type in self.GetAlgorithm().GetProcessesOrder():
                            CallOnAll(self.optimization_problem.GetListOfProcesses(process_type), Kratos.Process.ExecuteInitializeSolutionStep)

                        # now run the sensor analysis to get sensor sensitivities.
                        self.GetAlgorithm().CalculateGradient(sensor)
                        tensor_adaptor = Kratos.TensorAdaptors.VariableTensorAdaptor(container[0], self.control_variable)
                        self.GetAlgorithm().GetGradient(self.control_variable, tensor_adaptor)
                        grad_norm = float(numpy.linalg.norm(tensor_adaptor.data))
                        if not numpy.isfinite(grad_norm):
                            non_finite_count = int(numpy.size(tensor_adaptor.data) - numpy.count_nonzero(numpy.isfinite(tensor_adaptor.data)))
                            raise RuntimeError(
                                f"Non-finite gradient values ({non_finite_count}/{numpy.size(tensor_adaptor.data)}) detected for "
                                f"\"{self.control_variable.Name()}\" [ sensor = \"{sensor.GetName()}\", "
                                f"analysis = \"{execution_policy.GetName()}\", step = {self.optimization_problem.GetStep()} ]."
                            )
                        Kratos.Logger.PrintInfo(
                            self.__class__.__name__,
                            f"Gradient bounds for \"{self.control_variable.Name()}\" [ sensor = \"{sensor.GetName()}\", "
                            f"analysis = \"{execution_policy.GetName()}\" ]: "
                            f"min = {float(numpy.min(tensor_adaptor.data)):.6e}, "
                            f"max = {float(numpy.max(tensor_adaptor.data)):.6e}, "
                            f"norm = {grad_norm:.6e}."
                        )

                        sensor_group_data.GetUnBufferedData().SetValue(f"{self.control_variable.Name()}", tensor_adaptor.Clone(), overwrite=True)

                        for process_type in self.GetAlgorithm().GetProcessesOrder():
                            CallOnAll(self.optimization_problem.GetListOfProcesses(process_type), Kratos.Process.ExecuteFinalizeSolutionStep)

                        for process_type in self.GetAlgorithm().GetProcessesOrder():
                            CallOnAll(self.optimization_problem.GetListOfProcesses(process_type), Kratos.Process.ExecuteBeforeOutputStep)

                        for process in self.optimization_problem.GetListOfProcesses("output_processes"):
                            if process.IsOutputStep():
                                process.PrintOutput()

                    Kratos.FileSerializer(policy_state_prefix, Kratos.SerializerTraceType.SERIALIZER_NO_TRACE, True).Load(
                        computing_model_part.FullName(), computing_model_part
                    )
                    Kratos.Logger.PrintInfo(self.__class__.__name__, f"Finished sensor analysis for \"{execution_policy.GetName()}\"." )


if __name__ == "__main__":
    from sys import argv

    if len(argv) > 2:
        raise RuntimeError("Usage: python3 sensor_group_sensitivity_analysis.py [parameters.json]")

    param_file_name = argv[1] if len(argv) == 2 else "SensorGroupSensitivityParameters.json"
    with open(param_file_name, "r") as param_file:
        params = Kratos.Parameters(param_file.read())

    model = Kratos.Model()
    SensorGroupSensitivityAnalysis(model, params).Run()
