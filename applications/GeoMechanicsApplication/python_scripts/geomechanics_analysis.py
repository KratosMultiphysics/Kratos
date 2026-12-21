import json
import time as timer
import os
import sys
from pathlib import Path

sys.path.append(os.path.join('..','..','..'))

import KratosMultiphysics as Kratos
import KratosMultiphysics.StructuralMechanicsApplication
import KratosMultiphysics.GeoMechanicsApplication as KratosGeo

from KratosMultiphysics.analysis_stage import AnalysisStage
from KratosMultiphysics.GeoMechanicsApplication import geomechanics_solvers_wrapper
from KratosMultiphysics.GeoMechanicsApplication import incremental_c_phi_reduction_diagnostics
from KratosMultiphysics.GeoMechanicsApplication import validation_helpers

def copy_nodal_solution_step_values(model_part, variable, source_index, destination_index):
    if not model_part.HasNodalSolutionStepVariable(variable):
        return

    for node in model_part.Nodes:
        node.SetSolutionStepValue(variable, destination_index, node.GetSolutionStepValue(variable, source_index))


class GeoMechanicsAnalysis(AnalysisStage):
    def __init__(self, model, project_parameters):
        # Time monitoring
        KratosMultiphysics.Logger.PrintInfo(self._GetSimulationName(),timer.ctime())
        self.initial_time = timer.perf_counter()

        problem_data_settings = project_parameters["problem_data"]
        number_of_threads = problem_data_settings["number_of_threads"].GetInt() if problem_data_settings.Has("number_of_threads") else 1
        Kratos.ParallelUtilities.SetNumThreads(number_of_threads)

        parallel_configuration = problem_data_settings["parallel_type"].GetString()
        KratosMultiphysics.Logger.PrintInfo(self._GetSimulationName(), f"{parallel_configuration} parallel configuration | number of threads = {Kratos.ParallelUtilities.GetNumThreads()}")

        # Creating solver and model part and adding variables
        super().__init__(model, project_parameters)

        # time step related stuff
        self.start_time          = problem_data_settings["start_time"].GetDouble()
        self.end_time            = problem_data_settings["end_time"].GetDouble()

        solver_settings = project_parameters["solver_settings"]
        self.delta_time          = min(solver_settings["time_stepping"]["time_step"].GetDouble(), self.end_time - self.start_time)
        self.initial_delta_time  = self.delta_time
        self.reduction_factor    = solver_settings["reduction_factor"].GetDouble()
        self.increase_factor     = solver_settings["increase_factor"].GetDouble()
        self.min_iterations      = solver_settings["min_iterations"].GetInt()
        self.max_delta_time_factor = solver_settings["time_stepping"]["max_delta_time_factor"].GetDouble() if solver_settings["time_stepping"].Has("max_delta_time_factor") else 1000.0
        self.max_delta_time      = self.delta_time * self.max_delta_time_factor
        self.min_delta_time      = solver_settings["time_stepping"]["minimum_allowable_value"].GetDouble() if solver_settings["time_stepping"].Has("minimum_allowable_value") else None
        self.number_cycles       = solver_settings["number_cycles"].GetInt()
        self.max_iterations      = solver_settings["max_iterations"].GetInt()
        self.solution_type       = solver_settings["solution_type"].GetString()
        self.reset_totals        = solver_settings["reset_totals"].GetBool()
        self.rebuild_level       = solver_settings["rebuild_level"].GetInt()
        self.move_mesh_flag      = solver_settings["move_mesh_flag"].GetBool()

        self._incremental_c_phi_process = None
        self._incremental_c_phi_diagnostics = None
        self._srf_indicators_utility = None
        self.incremental_c_phi_trial_results = []
        self.incremental_c_phi_points = []

    def _GetIncrementalCPhiMonitoredNodeIds(self):
        if not self.project_parameters.Has("processes"):
            return []
        processes = self.project_parameters["processes"]
        for list_name in processes.keys():
            for process_settings in processes[list_name].values():
                if (process_settings.Has("process_name") and
                        process_settings["process_name"].GetString() == "ApplyIncrementalCPhiReductionProcess" and
                        process_settings["Parameters"].Has("monitored_node_ids")):
                    node_ids = process_settings["Parameters"]["monitored_node_ids"]
                    return [node_ids[i].GetInt() for i in range(node_ids.size())]
        return []

    def _GetIncrementalCPhiSrfIndicatorsSettings(self):
        if not self.project_parameters.Has("processes"):
            return None
        processes = self.project_parameters["processes"]
        for list_name in processes.keys():
            for process_settings in processes[list_name].values():
                if (process_settings.Has("process_name") and
                        process_settings["process_name"].GetString() == "ApplyIncrementalCPhiReductionProcess" and
                        process_settings["Parameters"].Has("srf_indicators")):
                    srf_indicators_settings = process_settings["Parameters"]["srf_indicators"]
                    if (srf_indicators_settings.Has("enabled") and
                            srf_indicators_settings["enabled"].GetBool()):
                        utility_settings = Kratos.Parameters("{}")
                        if srf_indicators_settings.Has("output_file_name"):
                            utility_settings.AddValue("output_file_name",
                                                      srf_indicators_settings["output_file_name"])
                        return utility_settings
        return None

    def Initialize(self):
        super().Initialize()

        incremental_process_type = getattr(KratosGeo, "ApplyIncrementalCPhiReductionProcess", None)
        if incremental_process_type is not None:
            self._incremental_c_phi_process = next(
                (process for process in self._GetListOfProcesses()
                 if isinstance(process, incremental_process_type)),
                None)
        if self._incremental_c_phi_process is not None:
            self._incremental_c_phi_diagnostics = (
                incremental_c_phi_reduction_diagnostics.IncrementalCPhiReductionDiagnostics(
                    monitored_node_ids=self._GetIncrementalCPhiMonitoredNodeIds()))
            self.incremental_c_phi_trial_results = self._incremental_c_phi_diagnostics.trial_results
            self.incremental_c_phi_points = self._incremental_c_phi_diagnostics.factor_displacement_points

            srf_indicators_settings = self._GetIncrementalCPhiSrfIndicatorsSettings()
            if srf_indicators_settings is not None:
                self._srf_indicators_utility = KratosGeo.StrengthReductionIndicatorsUtility(
                    self._GetSolver().GetComputingModelPart(), srf_indicators_settings)

        # Displacement and rotation variables are defined as stage displacement and rotation,
        # so they need to be reset at the start of a stage
        self.ResetIfHasNodalSolutionStepVariable(KratosMultiphysics.DISPLACEMENT)
        self.ResetIfHasNodalSolutionStepVariable(KratosMultiphysics.ROTATION)

        if self.reset_totals:
            self.ResetIfHasNodalSolutionStepVariable(KratosGeo.TOTAL_DISPLACEMENT)
            self.ResetIfHasNodalSolutionStepVariable(KratosGeo.TOTAL_ROTATION)

            KratosMultiphysics.VariableUtils().UpdateCurrentToInitialConfiguration(self._GetSolver().GetComputingModelPart().Nodes)

    def Finalize(self):
        super().Finalize()

        if (self._incremental_c_phi_process is not None and
                self._incremental_c_phi_process.HasLastConvergedFactor()):
            process = self._incremental_c_phi_process
            summary = {"factor_of_safety": process.GetFactorOfSafety(),
                       "last_converged_factor": process.GetLastConvergedFactor(),
                       "stop_reason": process.GetStopReason(),
                       "stiffness_ratio": process.GetStiffnessRatio(),
                       "flexibility": process.GetFlexibility(),
                       "converged_steps": process.GetTrialNumber(),
                       "cuts": process.GetTotalNumberOfCuts()}
            with open("c_phi_factor_of_safety.json", "w") as summary_file:
                json.dump(summary, summary_file, indent=2)

        # Finalizing strategy
        if self.parallel_type == "OpenMP":
            self._GetSolver().Clear()

        # Time control
        KratosMultiphysics.Logger.PrintInfo(self._GetSimulationName(),"Analysis Completed. Elapsed Time = %.3f" % (timer.perf_counter() - self.initial_time)," seconds.")
        KratosMultiphysics.Logger.PrintInfo(self._GetSimulationName(),timer.ctime())

    def FinalizeSolutionStep(self):
        super().FinalizeSolutionStep()

        if self._GetSolver().GetComputingModelPart().ProcessInfo[KratosMultiphysics.NL_ITERATION_NUMBER] > self.max_iterations:
            raise RuntimeError("max_number_of_iterations_exceeded")

    def _CheckDeltaTimeSize(self):
        min_delta_time = self._GetMinDeltaTimeValueOrDefault()
        if self.delta_time < min_delta_time:
            origin_of_value = "given" if self.min_delta_time is not None else "default"
            KratosMultiphysics.Logger.PrintInfo(self._GetSimulationName(), f"The time step {self.delta_time} is smaller than a {origin_of_value} minimum value of {min_delta_time}")
            KratosMultiphysics.Logger.PrintInfo(self._GetSimulationName(), "Please check settings in Project Parameters and Materials files.")
            raise RuntimeError('The time step is too small!')

    def _RevertStateToStartOfStep(self):
        # Note that this function does NOT revert the fixity of the nodal variables, which may lead to incorrect results
        # when a seepage analysis attempts another cycle when the solution step did not converge. This still needs to be
        # fixed.
        if self.move_mesh_flag:
            KratosMultiphysics.VariableUtils().UpdateCurrentPosition(self._GetSolver().GetComputingModelPart().Nodes, KratosMultiphysics.DISPLACEMENT, 1)
        copy_nodal_solution_step_values(self._GetSolver().GetComputingModelPart(), KratosMultiphysics.DISPLACEMENT, 1, 0)
        copy_nodal_solution_step_values(self._GetSolver().GetComputingModelPart(), KratosMultiphysics.ROTATION, 1, 0)
        copy_nodal_solution_step_values(self._GetSolver().GetComputingModelPart(), KratosMultiphysics.WATER_PRESSURE, 1, 0)

    def RunSolutionLoop(self):
        """This function executes the solution loop of the AnalysisStage
        It can be overridden by derived classes
        """
        self._GetSolver().GetComputingModelPart().ProcessInfo[KratosMultiphysics.START_TIME] = self.start_time
        self._GetSolver().GetComputingModelPart().ProcessInfo[KratosMultiphysics.END_TIME]   = self.end_time

        self._GetSolver().solving_strategy.SetRebuildLevel(self.rebuild_level)

        while self.KeepAdvancingSolutionLoop():
            # check against max_delta_time should only be necessary here when the very first increment exceeds the maximum increment.
            if self.delta_time > self.max_delta_time:
                self.delta_time = self.max_delta_time
                KratosMultiphysics.Logger.PrintInfo(self._GetSimulationName(), "Reducing delta_time to max_delta_time: ", self.max_delta_time)

            # maximize delta_time to avoid exceeding the end_time
            t               = self._GetSolver().GetComputingModelPart().ProcessInfo[KratosMultiphysics.TIME]
            self.delta_time = min(self.delta_time, self.end_time - t)
            new_time        = t + self.delta_time

            # avoid very small remaining time steps
            if self.end_time - new_time < self._GetMinDeltaTimeValueOrDefault():
                new_time = self.end_time
                self.delta_time = new_time - t
                KratosMultiphysics.Logger.PrintInfo(self._GetSimulationName(), "Up-scaling to reach end_time without small increments: ", self.delta_time)

            self._CheckDeltaTimeSize()

            # start the new step
            self._GetSolver().GetComputingModelPart().ProcessInfo[KratosMultiphysics.STEP] += 1
            self._GetSolver().main_model_part.CloneTimeStep(new_time)

            KratosMultiphysics.Logger.PrintInfo(self._GetSimulationName(), "--------------------------------------", " ")

            converged = False
            number_cycle = 0
            trial_start_time = timer.perf_counter()
            trial_factor = (self._incremental_c_phi_process.GetTrialFactor()
                            if self._incremental_c_phi_process is not None else None)
            while not converged and number_cycle < self.number_cycles:

                number_cycle += 1
                KratosMultiphysics.Logger.PrintInfo(self._GetSimulationName(), "cycle: ", number_cycle)

                # set new_time and delta_time in the nonlinear solver
                new_time = t + self.delta_time
                self._GetSolver().GetComputingModelPart().ProcessInfo[KratosMultiphysics.TIME]             = new_time
                self._GetSolver().GetComputingModelPart().ProcessInfo[KratosMultiphysics.DELTA_TIME]       = self.delta_time
                self._GetSolver().GetComputingModelPart().ProcessInfo[KratosMultiphysics.NUMBER_OF_CYCLES] = number_cycle

                # do the nonlinear solver iterations
                self.InitializeSolutionStep()
                converged = self._GetSolver().SolveSolutionStep()
                self._GetSolver().solving_strategy.SetStiffnessMatrixIsBuilt(True)

                if converged:
                    # scale next step if desired
                    if new_time < self.end_time:
                        if self._GetSolver().GetComputingModelPart().ProcessInfo[KratosMultiphysics.NL_ITERATION_NUMBER] < self.min_iterations:
                            # scale up next step
                            self.delta_time = min(self.increase_factor * self.delta_time, self.max_delta_time)
                            if new_time + self.delta_time <= self.end_time:
                                KratosMultiphysics.Logger.PrintInfo(self._GetSimulationName(), "Up-scaling to delta time: ", self.delta_time)
                            else:
                                KratosMultiphysics.Logger.PrintInfo(self._GetSimulationName(), "Up-scaling to reach end_time: ", self.delta_time)
                                self.delta_time = self.end_time - new_time
                        elif self._GetSolver().GetComputingModelPart().ProcessInfo[KratosMultiphysics.NL_ITERATION_NUMBER] == self.max_iterations:
                            # converged, but max_iterations reached, scale down next step
                            self.delta_time *= self.reduction_factor
                            KratosMultiphysics.Logger.PrintInfo(self._GetSimulationName(), "Down-scaling with factor: ", self.reduction_factor)
                else:
                    if self._incremental_c_phi_process is not None:
                        # Record the failed trial and retry from the last converged state with a smaller increment
                        if not self._incremental_c_phi_process.CutIncrementAfterNonConvergence():
                            break
                        self._RecordIncrementalCPhiTrial(trial_factor, converged, timer.perf_counter() - trial_start_time)
                        self._RevertStateToStartOfStep()
                        number_cycle -= 1
                        trial_start_time = timer.perf_counter()
                        trial_factor = self._incremental_c_phi_process.GetTrialFactor()
                        continue

                    # scale down step and restart
                    KratosMultiphysics.Logger.PrintInfo(self._GetSimulationName(), "Down-scaling with factor: ", self.reduction_factor)
                    self.delta_time *= self.reduction_factor
                    self._CheckDeltaTimeSize()
                    self._RevertStateToStartOfStep()

            if converged and self._GetSolver().settings["solver_type"].GetString() == "U_Pw":
                KratosGeo.CalculateIncrementalMotionProcess(
                    self._GetSolver().GetComputingModelPart(),
                    Kratos.Parameters("""{"variable_name": "DISPLACEMENT"}""")).Execute()

                KratosGeo.CalculateTotalMotionProcess(
                    self._GetSolver().GetComputingModelPart(),
                    Kratos.Parameters("""{"variable_name": "DISPLACEMENT"}""")).Execute()

                if self._GetSolver().main_model_part.HasNodalSolutionStepVariable(KratosMultiphysics.ROTATION):
                    KratosGeo.CalculateIncrementalMotionProcess(
                        self._GetSolver().GetComputingModelPart(),
                        Kratos.Parameters("""{"variable_name": "ROTATION"}""")).Execute()

                    KratosGeo.CalculateTotalMotionProcess(
                        self._GetSolver().GetComputingModelPart(),
                        Kratos.Parameters("""{"variable_name": "ROTATION"}""")).Execute()

            if self._incremental_c_phi_process is not None:
                self._RecordIncrementalCPhiTrial(trial_factor, converged, timer.perf_counter() - trial_start_time)

            if not converged:
                if self._incremental_c_phi_process is not None and self._incremental_c_phi_process.IsFinished():
                    # The factor of safety is the last converged factor; keep its state
                    self._RevertStateToStartOfStep()
                    continue
                if self._incremental_c_phi_process is not None:
                    raise RuntimeError("The incremental c-phi trial did not converge!")
                raise RuntimeError('The maximum number of cycles is reached without convergence!')

            self.FinalizeSolutionStep()
            self.OutputSolutionStep()

    def _RecordIncrementalCPhiTrial(self, trial_factor, converged, elapsed_time):
        if self._srf_indicators_utility is not None:
            self._srf_indicators_utility.RecordIncrement(
                self._incremental_c_phi_process.GetTrialNumber() + 1, trial_factor, converged)

        has_invalid_values = self._incremental_c_phi_diagnostics.RecordTrial(
            self._GetSolver().GetComputingModelPart(), trial_factor, converged, elapsed_time)
        if has_invalid_values and converged:
            raise RuntimeError("The incremental c-phi trial contains NaN or Inf values!")

    def KeepAdvancingSolutionLoop(self):
        if (self._incremental_c_phi_process is not None and
                self._incremental_c_phi_process.IsFinished()):
            return False
        return self._GetSolver().KeepAdvancingSolutionLoop(self.end_time)

    def ResetIfHasNodalSolutionStepVariable(self, variable):
        if self._GetSolver().main_model_part.HasNodalSolutionStepVariable(variable):
            zero_vector = Kratos.Array3([0.0, 0.0, 0.0])
            KratosGeo.NodeUtilities.AssignUpdatedVectorVariableToNodes(
                self._GetSolver().GetComputingModelPart().Nodes, variable, zero_vector, 0)
            KratosGeo.NodeUtilities.AssignUpdatedVectorVariableToNodes(
                self._GetSolver().GetComputingModelPart().Nodes, variable, zero_vector, 1)

    def PrintAnalysisStageProgressInformation(self):
        KratosMultiphysics.Logger.PrintInfo(self._GetSimulationName(), "STEP      : ", self._GetSolver().GetComputingModelPart().ProcessInfo[KratosMultiphysics.STEP])
        KratosMultiphysics.Logger.PrintInfo(self._GetSimulationName(), "DELTA_TIME: ", self._GetSolver().GetComputingModelPart().ProcessInfo[KratosMultiphysics.DELTA_TIME])
        KratosMultiphysics.Logger.PrintInfo(self._GetSimulationName(), "TIME      : ", self._GetSolver().GetComputingModelPart().ProcessInfo[KratosMultiphysics.TIME])

    def _CreateSolver(self):
        return geomechanics_solvers_wrapper.CreateSolver(self.model, self.project_parameters)

    def _GetOrderOfProcessesInitialization(self):
        return ["constraints_process_list",
                "loads_process_list",
                "auxiliary_process_list"]

    def _GetSimulationName(self):
        return "GeoMechanics Analysis"

    def _GetMinDeltaTimeValueOrDefault(self):
        delta_time_as_fraction_of_time_span = 0.0001
        return self.min_delta_time if self.min_delta_time is not None else min(self.initial_delta_time, delta_time_as_fraction_of_time_span * (self.end_time - self.start_time))

if __name__ == '__main__':
    from sys import argv

    if len(argv) > 2:
        err_msg =  'Too many input arguments!\n'
        err_msg += 'Use this script in the following way:\n'
        err_msg += '- With default parameter file (assumed to be called "ProjectParameters.json"):\n'
        err_msg += '    "python geomechanics_analysis.py"\n'
        err_msg += '- With custom parameter file:\n'
        err_msg += '    "python geomechanics_analysis.py <my-parameter-file>.json"\n'
        raise TypeError(err_msg)

    if len(argv) == 2: # ProjectParameters is being passed from outside
        parameter_file_name = argv[1]
    else: # using default name
        parameter_file_name = "ProjectParameters.json"

    path_to_parameter_file = validation_helpers.validated_parameter_path(parameter_file_name)

    with open(path_to_parameter_file,'r') as parameter_file:
        parameters = Kratos.Parameters(parameter_file.read())

    model = Kratos.Model()
    simulation = GeoMechanicsAnalysis(model,parameters)
    simulation.Run()
