# Time monitoring
import time as timer
print(timer.ctime())
initial_time = timer.perf_counter()

import os
import math

# Importing Kratos Core, Applications and Dependencies
import KratosMultiphysics
import KratosMultiphysics.ConvectionDiffusionApplication as KratosConvDiff
import KratosMultiphysics.StructuralMechanicsApplication as KratosStructural
import KratosMultiphysics.PoromechanicsApplication as KratosPoro
import KratosMultiphysics.DamApplication as KratosDam

# Importing the base class
from KratosMultiphysics.analysis_stage import AnalysisStage

from importlib import import_module

class DamAnalysis(AnalysisStage):
    """Main-script of the DamApplication put in a class."""
    def __init__(self, model, project_parameters):
        """DamApplication analysis."""
        self.model = model
        self.project_parameters = project_parameters
        self.DefineParallelType()
        self.DefineVariables()

        self.CreateModelPart()

        if self.add_previous_results:
            if self.type_of_results == "Mechanical":
                self.model_mechanical = KratosMultiphysics.Model()
                self.CreatePostModelPartMechanical()
            elif self.type_of_results == "Thermal":
                self.model_thermal = KratosMultiphysics.Model()
                self.CreatePostModelPartThermal()
            else:
                self.model_mechanical = KratosMultiphysics.Model()
                self.model_thermal = KratosMultiphysics.Model()
                self.CreatePostModelPartMechanical()
                self.CreatePostModelPartThermal()

        self.SetSolver()

    def DefineParallelType(self):
        KratosMultiphysics.ParallelUtilities.SetNumThreads(self.project_parameters["problem_data"]["number_of_threads"].GetInt())
        print("OpenMP parallel configuration. OMP_NUM_THREADS =",KratosMultiphysics.ParallelUtilities.GetNumThreads())

    def DefineVariables(self):
        self.domain_size = self.project_parameters["problem_data"]["domain_size"].GetInt()
        self.problem_name = self.project_parameters["problem_data"]["problem_name"].GetString()
        self.problem_path = os.getcwd()
        self.echo_level = self.project_parameters["solver_settings"]["echo_level"].GetInt()
        self.buffer_size = self.project_parameters["solver_settings"]["buffer_size"].GetInt()
        if self.project_parameters["problem_data"].Has("consider_selfweight"):
            if self.project_parameters["problem_data"]["consider_selfweight"].GetBool():
                raise Exception(
                    "The legacy SelfWeight workflow has been removed. "
                    "'problem_data.consider_selfweight' must not be true; "
                    "use standard gravity/body-force loading instead."
                )
        self.consider_construction = self.project_parameters["problem_data"]["consider_construction"].GetBool()
        self.use_streamline_utility = self.project_parameters["problem_data"]["streamlines_utility"].GetBool()
        self.delta_time = self.project_parameters["problem_data"]["time_step"].GetDouble()
        self.end_time = self.project_parameters["problem_data"]["end_time"].GetDouble()
        self.time = self.project_parameters["problem_data"]["start_time"].GetDouble()
        self.tol = self.delta_time*1.0e-10
        self.time_scale = self.project_parameters["problem_data"]["time_scale"].GetString()
        self.save_intermediate_mechanical_variables = self.project_parameters["transfer_results_process"]["save_intermediate_mechanical_variables"].GetBool()
        self.save_intermediate_thermal_variables = self.project_parameters["transfer_results_process"]["save_intermediate_thermal_variables"].GetBool()
        self.save_intermediate_variables_step = self.project_parameters["transfer_results_process"]["save_intermediate_variables_step"].GetInt()
        self.save_final_mechanical_variables = self.project_parameters["transfer_results_process"]["save_final_mechanical_variables"].GetBool()
        self.save_final_thermal_variables = self.project_parameters["transfer_results_process"]["save_final_thermal_variables"].GetBool()
        self.add_previous_results = self.project_parameters["transfer_results_process"]["add_previous_results"].GetBool()
        self.type_of_results = self.project_parameters["transfer_results_process"]["type_of_results"].GetString()
        self.add_displacement = self.project_parameters["transfer_results_process"]["add_displacement"].GetBool()
        self.add_stress = self.project_parameters["transfer_results_process"]["add_stress"].GetBool()
        self.add_temperature = self.project_parameters["transfer_results_process"]["add_temperature"].GetBool()
        self.add_reference_temperature = self.project_parameters["transfer_results_process"]["add_reference_temperature"].GetBool()

        # Time Units Converter
        if(self.time_scale=="Weeks"):               # Factor to pass from weeks to seconds
            self.time_unit_converter = 604800.0
        elif(self.time_scale=="Days"):               # Factor to pass from days to seconds
            self.time_unit_converter = 86400.0
        elif(self.time_scale=="Hours"):              # Factor to pass from hours to seconds
            self.time_unit_converter = 3600.0
        else:                                       # No changes
            self.time_unit_converter = 1.0

        # Update time variables
        self.start_time = self.time
        self.delta_time = self.delta_time * self.time_unit_converter
        self.end_time = self.end_time * self.time_unit_converter
        self.time = self.time * self.time_unit_converter
        self.tol = self.tol * self.time_unit_converter

    def CreateModelPart(self):
        self.main_model_part = self.model.CreateModelPart(self.project_parameters["problem_data"]["model_part_name"].GetString())
        self.main_model_part.ProcessInfo.SetValue(KratosMultiphysics.DOMAIN_SIZE, self.domain_size)
        self.main_model_part.ProcessInfo.SetValue(KratosMultiphysics.TIME, self.time)
        self.main_model_part.ProcessInfo.SetValue(KratosMultiphysics.DELTA_TIME, self.delta_time)
        self.main_model_part.ProcessInfo.SetValue(KratosDam.TIME_UNIT_CONVERTER, self.time_unit_converter)

    def CreatePostModelPartMechanical(self):
        self.file_name_mechanical = self.project_parameters["transfer_results_process"]["file_name_mechanical"].GetString()
        self.post_model_part_mechanical = self.model_mechanical.CreateModelPart(self.file_name_mechanical)
        self.post_model_part_mechanical.ProcessInfo.SetValue(KratosMultiphysics.DOMAIN_SIZE, self.domain_size)
        self.post_model_part_mechanical.ProcessInfo.SetValue(KratosMultiphysics.TIME, self.time)
        self.post_model_part_mechanical.ProcessInfo.SetValue(KratosMultiphysics.DELTA_TIME, self.delta_time)
        self.post_model_part_mechanical.ProcessInfo.SetValue(KratosDam.TIME_UNIT_CONVERTER, self.time_unit_converter)

    def CreatePostModelPartThermal(self):
        self.file_name_thermal = self.project_parameters["transfer_results_process"]["file_name_thermal"].GetString()
        self.post_model_part_thermal = self.model_thermal.CreateModelPart(self.file_name_thermal)
        self.post_model_part_thermal.ProcessInfo.SetValue(KratosMultiphysics.DOMAIN_SIZE, self.domain_size)
        self.post_model_part_thermal.ProcessInfo.SetValue(KratosMultiphysics.TIME, self.time)
        self.post_model_part_thermal.ProcessInfo.SetValue(KratosMultiphysics.DELTA_TIME, self.delta_time)
        self.post_model_part_thermal.ProcessInfo.SetValue(KratosDam.TIME_UNIT_CONVERTER, self.time_unit_converter)

    def SetSolver(self):
        python_module_name = "KratosMultiphysics.DamApplication"
        full_module_name = python_module_name + "." + self.project_parameters["solver_settings"]["solver_type"].GetString()
        solver_module = import_module(full_module_name)
        self.solver = solver_module.CreateSolver(self.main_model_part, self.project_parameters["solver_settings"])

    def Run(self):
        self.Initialize()

        self.RunMainTemporalLoop()

        self.Finalize()

    def Initialize(self):

        self.solver.AddVariables() # Add problem variables
        self.solver.ImportModelPart() # Read model_part (note: the buffer_size is set here)
        self.solver.AddDofs() # Add degrees of freedom

        #DamModel = KratosMultiphysics.Model() # Creation of Kratos model
        #DamModel.AddModelPart(self.main_model_part)

        # Print model_part and properties
        if(self.echo_level > 1):
            print(self.main_model_part)
            for self.properties in self.main_model_part.Properties:
                print(self.properties)

        # Initialize GiD I/O
        computing_model_part = self.solver.GetComputingModelPart()

        ## Initialize Construction Utility
        if self.consider_construction:
            thermal_computing_model_part = self.solver.GetComputingThermalModelPart()
            from KratosMultiphysics.DamApplication import dam_construction_utility
            self.construction_utilities = dam_construction_utility.DamConstructionUtility(computing_model_part, thermal_computing_model_part, self.project_parameters["construction_process"])
            self.construction_utilities.Initialize()

        # Construct processes to be applied
        import KratosMultiphysics.process_factory
        self.list_of_processes = KratosMultiphysics.process_factory.KratosProcessFactory(self.model).ConstructListOfProcesses( self.project_parameters["constraints_process_list"] )
        self.list_of_processes += KratosMultiphysics.process_factory.KratosProcessFactory(self.model).ConstructListOfProcesses( self.project_parameters["loads_process_list"] )
        self.list_of_processes += KratosMultiphysics.process_factory.KratosProcessFactory(self.model).ConstructListOfProcesses( self.project_parameters["temperature_by_device_list"] )

        # Hydro-mechanical uplift coupling. Straight uplift processes with a
        # missing block (or without 'enabled') use the automatic policy: the
        # coupling is enabled only for supported configurations. An explicit
        # 'enabled' value is never overridden.
        from KratosMultiphysics.DamApplication import dam_uplift_coupling_utility
        raw_uplift_coupling_data = []
        for process in self.list_of_processes:
            if hasattr(process, "GetUpliftCouplingData"):
                raw_uplift_coupling_data.extend(process.GetUpliftCouplingData())

        self.uplift_coupling_data = []
        if raw_uplift_coupling_data:
            solver_type = self.project_parameters["solver_settings"]["solver_type"].GetString()
            mechanical_settings = None
            if self.solver.settings.Has("mechanical_solver_settings"):
                mechanical_settings = self.solver.settings[
                    "mechanical_solver_settings"]
            supported, reason = dam_uplift_coupling_utility.GetUpliftCouplingCompatibility(
                mechanical_settings, solver_type)
            reference_settings = None
            for entry in raw_uplift_coupling_data:
                mode = entry.get("mode", "automatic")
                effective_settings = KratosMultiphysics.Parameters(
                    entry["settings"].WriteJsonString())
                if mode == "automatic":
                    effective_settings["enabled"].SetBool(supported)
                    if not supported:
                        KratosMultiphysics.Logger.PrintWarning(
                            "DamUpliftCoupling",
                            "Automatic uplift coupling is disabled because it "
                            "is not supported for {}; using one-way uplift "
                            "pressure.".format(reason))
                elif mode == "enabled":
                    if not supported:
                        raise RuntimeError(
                            "DamApplication: hydro-mechanical uplift coupling "
                            "is explicitly enabled but is not supported for "
                            "{}.".format(reason))
                    effective_settings["enabled"].SetBool(True)
                elif mode == "disabled":
                    effective_settings["enabled"].SetBool(False)
                else:
                    raise RuntimeError(
                        "DamApplication: unknown uplift coupling mode '{}'.".format(mode))

                settings_json = effective_settings.WriteJsonString()
                if reference_settings is None:
                    reference_settings = settings_json
                elif settings_json != reference_settings:
                    raise RuntimeError(
                        "DamApplication: multiple straight uplift processes "
                        "have different 'hydro_mechanical_coupling' settings. "
                        "Use identical coupling settings for all of them.")
                entry["settings"] = effective_settings
                if effective_settings["enabled"].GetBool():
                    self.uplift_coupling_data.append(entry)

        self._use_uplift_coupling = len(self.uplift_coupling_data) > 0
        if self._use_uplift_coupling:
            if not hasattr(self.solver, "SolveWithUpliftCoupling"):
                raise RuntimeError(
                    "DamApplication: the selected solver does not support the "
                    "hydro-mechanical uplift coupling required by the straight "
                    "uplift process.")
            dam_uplift_coupling_utility.ValidateMechanicalSettings(
                self.solver.settings["mechanical_solver_settings"], solver_type)
            self._uplift_coupling_settings = self.uplift_coupling_data[0]["settings"]

        initial_state_import_processes = [
            process for process in self.list_of_processes
            if hasattr(process, "PrevalidateInitialState")]

        if any(getattr(process, "imports_reference_temperature", False)
               for process in self.list_of_processes):
            reference_processes = [
                process for process in self.list_of_processes
                if (getattr(process, "assigns_reference_temperature", False) or
                    isinstance(
                        process,
                        KratosDam.DamNodalReferenceTemperatureProcess))]
            if reference_processes:
                raise RuntimeError(
                    "Cannot import NODAL_REFERENCE_TEMPERATURE while a process "
                    "that assigns it is active. Remove or disable the "
                    "reference-temperature process for this analysis.")

        if self.add_previous_results and initial_state_import_processes:
            raise RuntimeError(
                "An initial-state transfer process cannot be combined with "
                "'transfer_results_process.add_previous_results'. Use only one "
                "initial-state transfer mechanism per analysis.")

        if self.project_parameters.Has("output_device_list"):
            self.list_of_output_processes = KratosMultiphysics.process_factory.KratosProcessFactory(self.model).ConstructListOfProcesses( self.project_parameters["output_device_list"] )
        else:
            self.list_of_output_processes = []

        # Construct standard output processes from the optional output_processes block
        self.list_of_standard_output_processes = []
        if self.project_parameters.Has("output_processes"):
            output_processes = self.project_parameters["output_processes"]
            for _, process_list in output_processes.items():
                self.list_of_standard_output_processes += KratosMultiphysics.process_factory.KratosProcessFactory(self.model).ConstructListOfProcesses(process_list)

        # A standard GiD process takes precedence over the legacy output_configuration
        from KratosMultiphysics.gid_output_process import GiDOutputProcess
        has_standard_gid_output = any(
            isinstance(output_process, GiDOutputProcess)
            for output_process in self.list_of_standard_output_processes
        )
        use_legacy_gid_output = (
            self.project_parameters.Has("output_configuration") and
            not has_standard_gid_output
        )
        if has_standard_gid_output and self.project_parameters.Has("output_configuration"):
            KratosMultiphysics.Logger.PrintWarning(
                "DamAnalysis",
                "Both 'output_configuration' and a standard GiD process in 'output_processes' "
                "are present. The standard GiD process is used and the legacy "
                "'output_configuration' is ignored."
            )

        # Standard GiD must clean previous post files before its ExecuteInitialize below.
        # Legacy GiD keeps its original cleanup point, immediately before construction.
        # In particular, VTK-only runs must not delete existing GiD results.
        if has_standard_gid_output:
            from KratosMultiphysics.DamApplication import dam_cleaning_utility
            dam_cleaning_utility.CleanPreviousFiles(self.problem_path)

        self.gid_output = None

        # Print list of constructed processes
        if(self.echo_level>1):
            for self.process in self.list_of_processes:
                print(self.process)

            for self.output_process in self.list_of_output_processes:
                print(self.output_process)

            for self.output_process in self.list_of_standard_output_processes:
                print(self.output_process)

        # Initialize processes
        for self.process in self.list_of_processes:
            self.process.ExecuteInitialize()

        for self.output_process in self.list_of_output_processes:
            self.output_process.ExecuteInitialize()

        for self.output_process in self.list_of_standard_output_processes:
            self.output_process.ExecuteInitialize()

        # Set TIME and DELTA_TIME and fill the previous steps of the buffer with the initial conditions
        self.time = self.time - (self.buffer_size-1)*self.delta_time
        self.main_model_part.ProcessInfo.SetValue(KratosMultiphysics.TIME, self.time)
        for step in range(self.buffer_size-1):
            self.time = self.time + self.delta_time
            self.main_model_part.CloneTimeStep(self.time)


        ## Initialize Mapping Variables Utility
        if self.add_previous_results:

            from KratosMultiphysics.DamApplication import dam_mapping_variables_utility
            dam_mapping_variables_utility = dam_mapping_variables_utility.MappingVariablesUtility(self.domain_size)

            if self.type_of_results == "Mechanical":
                self.post_model_part_mechanical.AddNodalSolutionStepVariable(KratosMultiphysics.DISPLACEMENT)
                self.post_model_part_mechanical.AddNodalSolutionStepVariable(KratosPoro.NODAL_CAUCHY_STRESS_TENSOR)
                self.aux_file_name_mechanical = self.file_name_mechanical.replace('.mdpa','')
                KratosMultiphysics.ModelPartIO(self.aux_file_name_mechanical).ReadModelPart(self.post_model_part_mechanical)

                dam_mapping_variables_utility.AddPreviousModelPartMechanical(self.main_model_part,self.post_model_part_mechanical,self.add_displacement,self.add_stress)

            if self.type_of_results == "Thermal":
                self.post_model_part_thermal.AddNodalSolutionStepVariable(KratosMultiphysics.TEMPERATURE)
                self.post_model_part_thermal.AddNodalSolutionStepVariable(KratosDam.NODAL_REFERENCE_TEMPERATURE)
                self.aux_file_name_thermal = self.file_name_thermal.replace('.mdpa','')
                KratosMultiphysics.ModelPartIO(self.aux_file_name_thermal).ReadModelPart(self.post_model_part_thermal)

                dam_mapping_variables_utility.AddPreviousModelPartThermal(self.main_model_part,self.post_model_part_thermal,self.add_temperature,self.add_reference_temperature)

            if self.type_of_results == "Thermo-Mechanical":
                self.post_model_part_mechanical.AddNodalSolutionStepVariable(KratosMultiphysics.DISPLACEMENT)
                self.post_model_part_mechanical.AddNodalSolutionStepVariable(KratosPoro.NODAL_CAUCHY_STRESS_TENSOR)
                self.aux_file_name_mechanical = self.file_name_mechanical.replace('.mdpa','')
                KratosMultiphysics.ModelPartIO(self.aux_file_name_mechanical).ReadModelPart(self.post_model_part_mechanical)

                self.post_model_part_thermal.AddNodalSolutionStepVariable(KratosMultiphysics.TEMPERATURE)
                self.post_model_part_thermal.AddNodalSolutionStepVariable(KratosDam.NODAL_REFERENCE_TEMPERATURE)
                self.aux_file_name_thermal = self.file_name_thermal.replace('.mdpa','')
                KratosMultiphysics.ModelPartIO(self.aux_file_name_thermal).ReadModelPart(self.post_model_part_thermal)

                dam_mapping_variables_utility.AddPreviousModelPartThermoMechanical(self.main_model_part,self.post_model_part_mechanical,self.post_model_part_thermal,self.add_displacement,self.add_stress,self.add_temperature,self.add_reference_temperature)

        if use_legacy_gid_output:
            from KratosMultiphysics.DamApplication import dam_cleaning_utility
            dam_cleaning_utility.CleanPreviousFiles(self.problem_path) # Clean previous post files
            output_settings = self.project_parameters["output_configuration"]
            from KratosMultiphysics.DamApplication.gid_dam_output_process import GiDDamOutputProcess
            self.gid_output = GiDDamOutputProcess(computing_model_part,
                                                  self.problem_name,
                                                  self.start_time,
                                                  output_settings)
            self.gid_output.ExecuteInitialize()

        self.solver.Initialize() # Initialize the solver

        if self.consider_construction:
            # Execute initialize solution
            self.construction_utilities.BeforeSolutionLoop()

        # Validate every configured initial-state import before any process
        # applies fields. This rejects overlapping stress elements and
        # conflicting shared-node temperatures without modifying the model.
        if initial_state_import_processes:
            from KratosMultiphysics.DamApplication import dam_initial_state_file
            dam_initial_state_file.ValidateCombinedImports(initial_state_import_processes)

        # ExecuteBeforeSolutionLoop
        for self.process in self.list_of_processes:
            self.process.ExecuteBeforeSolutionLoop()

        for self.output_process in self.list_of_output_processes:
            self.output_process.ExecuteBeforeSolutionLoop()

        for self.output_process in self.list_of_standard_output_processes:
            self.output_process.ExecuteBeforeSolutionLoop()

        if self.gid_output is not None:
            self.gid_output.ExecuteBeforeSolutionLoop() # Set results when they are written in a single file

        # Initialize streamlines_output_utility
        self.UseStreamlineUtility = False
        if self.use_streamline_utility and self.domain_size==3:
            self.UseStreamlineUtility = True
            from KratosMultiphysics.DamApplication import streamlines_output_utility
            self.streamline_utility = streamlines_output_utility.StreamlinesOutputUtility(self.domain_size)

        if (self.echo_level > 1):
            f = open("ProjectParametersOutput.json", 'w')
            f.write(self.project_parameters.PrettyPrintJsonString())
            f.close()

    def RunMainTemporalLoop(self):

        while( (self.time+self.tol) <= self.end_time ):

            # Update temporal variables
            self.time = self.time + self.delta_time
            self.main_model_part.ProcessInfo.SetValue(KratosMultiphysics.DELTA_TIME, self.delta_time)
            self.main_model_part.CloneTimeStep(self.time)

            if self.add_previous_results:
                if self.type_of_results == "Mechanical":
                    self.post_model_part_mechanical.ProcessInfo.SetValue(KratosMultiphysics.DELTA_TIME, self.delta_time)
                if self.type_of_results == "Thermal":
                    self.post_model_part_thermal.ProcessInfo.SetValue(KratosMultiphysics.DELTA_TIME, self.delta_time)
                if self.type_of_results == "Thermo-Mechanical":
                    self.post_model_part_mechanical.ProcessInfo.SetValue(KratosMultiphysics.DELTA_TIME, self.delta_time)
                    self.post_model_part_thermal.ProcessInfo.SetValue(KratosMultiphysics.DELTA_TIME, self.delta_time)

            if self.consider_construction:
                # Execute initialize solution
                self.construction_utilities.InitializeSolutionStep()

            # Update imposed conditions
            for self.process in self.list_of_processes:
                self.process.ExecuteInitializeSolutionStep()

            for self.output_process in self.list_of_output_processes:
                self.output_process.ExecuteInitializeSolutionStep()

            # ExecuteInitializeSolutionStep
            for self.output_process in self.list_of_standard_output_processes:
                self.output_process.ExecuteInitializeSolutionStep()

            if self.gid_output is not None:
                self.gid_output.ExecuteInitializeSolutionStep()

            if self._use_uplift_coupling:
                self._SolveWithUpliftCoupling()
            else:
                self.solver.Solve() # Solve step

            # streamlines_output_utility
            if self.UseStreamlineUtility:
                self.streamline_utility.ComputeOutputStep(self.main_model_part, self.domain_size)

            if self.gid_output is not None:
                self.gid_output.ExecuteFinalizeSolutionStep()

            for self.output_process in self.list_of_standard_output_processes:
                self.output_process.ExecuteFinalizeSolutionStep()

            for self.process in self.list_of_processes:
                self.process.ExecuteFinalizeSolutionStep()

            for self.output_process in self.list_of_output_processes:
                self.output_process.ExecuteFinalizeSolutionStep()

            standard_output_flags = [
                (output_process, output_process.IsOutputStep())
                for output_process in self.list_of_standard_output_processes
            ]
            output_device_flags = [
                (output_process, output_process.IsOutputStep())
                for output_process in self.list_of_output_processes
            ]
            legacy_gid_output_step = (
                self.gid_output is not None and self.gid_output.IsOutputStep()
            )
            has_output_step = (
                legacy_gid_output_step or
                any(flag for _, flag in standard_output_flags) or
                any(flag for _, flag in output_device_flags)
            )

            if has_output_step:
                for self.process in self.list_of_processes:
                    self.process.ExecuteBeforeOutputStep()

                for self.output_process in self.list_of_output_processes:
                    self.output_process.ExecuteBeforeOutputStep()

            # add previous results utility
            # Only the smoothing schemes recompute NODAL_CAUCHY_STRESS_TENSOR.
            # When displacement is mapped, that recomputation already contains
            # the initial state. When only stress is transferred, the imported
            # initial stress is added after each smoothing reset. UP/P schemes
            # never reset the field, so the value assigned by the mapping
            # utility already remains valid and must not be added again.
            recomputes_nodal_cauchy_stress = getattr(
                self.solver, "_recomputes_nodal_cauchy_stress", False)
            if (self.add_previous_results and self.add_stress and
                    recomputes_nodal_cauchy_stress and not self.add_displacement):
                if self.type_of_results == "Mechanical" or self.type_of_results == "Thermo-Mechanical":
                    from KratosMultiphysics.DamApplication import transfer_initial_stress_utility
                    self.transfer_utility = transfer_initial_stress_utility.TransferInitialStressToMainModelPartUtility()
                    self.transfer_utility.TransferInitialStress(self.main_model_part, self.domain_size)

            if has_output_step:
                for output_process, _ in standard_output_flags:
                    output_process.ExecuteBeforeOutputStep()

                if self.gid_output is not None:
                    self.gid_output.ExecuteBeforeOutputStep()

                # Write legacy GiD results
                if legacy_gid_output_step:
                    self.PrintOutput()

                for output_process, flag in standard_output_flags:
                    if flag:
                        output_process.PrintOutput()

                for output_process, flag in output_device_flags:
                    if flag:
                        output_process.PrintOutput()

                for self.process in self.list_of_processes:
                    self.process.ExecuteAfterOutputStep()

                for self.output_process in self.list_of_output_processes:
                    self.output_process.ExecuteAfterOutputStep()

                for output_process, _ in standard_output_flags:
                    output_process.ExecuteAfterOutputStep()

                if self.gid_output is not None:
                    self.gid_output.ExecuteAfterOutputStep()

            if self.consider_construction:
                #  After initialize solution
                self.construction_utilities.AfterOutputStep()

            # Save results at any time in an auxiliary .mdpa
            if self.time == (self.save_intermediate_variables_step*self.time_unit_converter):
                from KratosMultiphysics.DamApplication import save_variables_utility
                self.save_utility = save_variables_utility.SaveVariablesUtility
                if self.save_intermediate_mechanical_variables:
                    self.save_utility.SaveMechanicalVariables(self.problem_name, self.project_parameters, self.main_model_part, self.save_intermediate_variables_step)
                if self.save_intermediate_thermal_variables:
                    self.save_utility.SaveThermalVariables(self.problem_name, self.project_parameters, self.main_model_part, self.save_intermediate_variables_step)

    @staticmethod
    def _SnapshotNodalValues(model_part, variable):
        return {
            node.Id: node.GetSolutionStepValue(variable)
            for node in model_part.Nodes
        }

    def _CheckFiniteCouplingQuantity(self, quantity, value, iteration):
        """Reject non-finite values before reductions or convergence checks."""
        try:
            is_finite = math.isfinite(value)
        except TypeError:
            is_finite = False
        if is_finite:
            return
        try:
            physical_time = self.main_model_part.ProcessInfo[
                KratosMultiphysics.TIME]
            time_text = "{:g}".format(physical_time)
        except Exception:
            time_text = "unknown"
        iteration_text = (
            "unknown" if iteration is None else str(iteration))
        raise RuntimeError(
            "DamApplication: non-finite {} ({!r}) detected at physical time {} "
            "during hydro-mechanical coupling iteration {}. "
            "FinalizeSolutionStep() was NOT called; the time step is NOT "
            "advanced.".format(
                quantity, value, time_text, iteration_text))

    def _SolveWithUpliftCoupling(self):
        """Iterate the mechanical solve and the uplift pressure of the step."""
        self._uplift_coupling_pressure_history = []
        state = []
        for entry in self.uplift_coupling_data:
            pressure = self._SnapshotNodalValues(
                entry["model_part"], entry["variable"])
            for node_id, value in pressure.items():
                self._CheckFiniteCouplingQuantity(
                    "initial uplift pressure at node {}".format(node_id),
                    value, 0)
            front = entry["process"].GetJointPosition()
            self._CheckFiniteCouplingQuantity(
                "initial crack-front position", front, 0)
            state.append({"pressure": pressure, "front": front})

        def update_uplift(iteration):
            return self._UpdateUpliftCoupling(state, iteration)

        (self._last_uplift_coupling_iterations,
         self._last_uplift_coupling_metrics) = self.solver.SolveWithUpliftCoupling(
            update_uplift, self._uplift_coupling_settings)

    def GetLastUpliftCouplingIterations(self):
        """Number of hydro-mechanical iterations of the last solved step."""
        return getattr(self, "_last_uplift_coupling_iterations", 0)

    def GetUpliftCouplingPressureHistory(self):
        """Diagnostic record of the last step (only with echo_level > 1).

        Each entry is a list (one item per coupled uplift process) of
        (used, raw, applied) pressure dictionaries: the pressure used by the
        mechanical solve, the pressure recomputed from the resulting aperture,
        and the pressure actually written for the next solve.
        """
        return getattr(self, "_uplift_coupling_pressure_history", [])

    def _UpdateUpliftCoupling(self, state, iteration=None):
        settings = self._uplift_coupling_settings
        pressure_rtol = settings["pressure_relative_tolerance"].GetDouble()
        pressure_atol = settings["pressure_absolute_tolerance"].GetDouble()
        opening_atol = settings["joint_width_absolute_tolerance"].GetDouble()
        front_rtol = settings["front_relative_tolerance"].GetDouble()
        relaxation = settings["relaxation_factor"].GetDouble()
        store_history = settings["echo_level"].GetInt() > 1

        if (not math.isfinite(relaxation) or
                relaxation <= 0.0 or relaxation > 1.0):
            raise RuntimeError(
                "DamApplication: 'hydro_mechanical_coupling.relaxation_factor' "
                "must be in (0, 1].")

        pressure_change = 0.0
        pressure_norm = 0.0
        opening_change = 0.0
        front_change = 0.0
        front_scale = 1.0
        history_record = []

        for index, entry in enumerate(self.uplift_coupling_data):
            process = entry["process"]
            model_part = entry["model_part"]
            variable = entry["variable"]

            # Recompute the uplift pressure from the current joint aperture.
            process.ExecuteInitializeSolutionStep()

            new_pressure = self._SnapshotNodalValues(model_part, variable)
            old_pressure = state[index]["pressure"]

            for node_id, value in new_pressure.items():
                self._CheckFiniteCouplingQuantity(
                    "calculated uplift pressure at node {}".format(node_id),
                    value, iteration)
                previous_value = old_pressure[node_id]
                self._CheckFiniteCouplingQuantity(
                    "applied uplift pressure at node {}".format(node_id),
                    previous_value, iteration)
                residual = value - previous_value
                self._CheckFiniteCouplingQuantity(
                    "uplift pressure residual at node {}".format(node_id),
                    residual, iteration)
                pressure_change = max(pressure_change, abs(residual))
                pressure_norm = max(pressure_norm, abs(value))

            last_opening_change = process.GetMaxJointWidthChange()
            self._CheckFiniteCouplingQuantity(
                "joint aperture change", last_opening_change, iteration)
            opening_change = max(opening_change, last_opening_change)

            front = process.GetJointPosition()
            self._CheckFiniteCouplingQuantity(
                "crack-front position", front, iteration)
            previous_front = state[index]["front"]
            self._CheckFiniteCouplingQuantity(
                "previous crack-front position", previous_front, iteration)
            front_delta = front - previous_front
            self._CheckFiniteCouplingQuantity(
                "crack-front change", front_delta, iteration)
            front_change = max(front_change, abs(front_delta))
            front_scale = max(front_scale, abs(front), abs(previous_front))
            state[index]["front"] = front

            if relaxation < 1.0:
                used_pressure = {}
                for node in model_part.Nodes:
                    value = ((1.0 - relaxation) * old_pressure[node.Id] +
                             relaxation * new_pressure[node.Id])
                    self._CheckFiniteCouplingQuantity(
                        "relaxed uplift pressure at node {}".format(node.Id),
                        value, iteration)
                    node.SetSolutionStepValue(variable, value)
                    used_pressure[node.Id] = value
                state[index]["pressure"] = used_pressure
                applied_pressure = used_pressure
            else:
                state[index]["pressure"] = new_pressure
                applied_pressure = new_pressure

            if store_history:
                history_record.append(
                    (dict(old_pressure), dict(new_pressure),
                     dict(applied_pressure)))

        if store_history:
            self._uplift_coupling_pressure_history.append(history_record)

        pressure_tolerance = pressure_atol + pressure_rtol * pressure_norm
        front_tolerance = front_rtol * front_scale
        for quantity, value in (
                ("maximum uplift pressure residual", pressure_change),
                ("uplift pressure convergence tolerance", pressure_tolerance),
                ("maximum joint aperture change", opening_change),
                ("maximum crack-front change", front_change),
                ("crack-front convergence tolerance", front_tolerance)):
            self._CheckFiniteCouplingQuantity(quantity, value, iteration)

        is_converged = (
            pressure_change <= pressure_tolerance and
            opening_change <= opening_atol and
            front_change <= front_tolerance)

        metrics = (
            "dp={:.6e} (tol {:.3e}), dw={:.3e} (tol {:.3e}), "
            "dfront={:.3e} (tol {:.3e})".format(
                pressure_change, pressure_tolerance,
                opening_change, opening_atol,
                front_change, front_tolerance))

        return is_converged, metrics

    def PrintOutput(self):
        if self.gid_output is not None:
            self.gid_output.PrintOutput()

    def Finalize(self):
        # Save final results in an auxiliary .mdpa
        from KratosMultiphysics.DamApplication import save_variables_utility
        self.save_utility = save_variables_utility.SaveVariablesUtility
        if self.save_final_mechanical_variables:
            self.save_utility.SaveFinalMechanicalVariables(self.problem_name, self.project_parameters, self.main_model_part)

        if self.save_final_thermal_variables:
            self.save_utility.SaveFinalThermalVariables(self.problem_name, self.project_parameters, self.main_model_part)

        if self.gid_output is not None:
            self.gid_output.ExecuteFinalize() # Finalizing output files

        for self.output_process in self.list_of_standard_output_processes:
            self.output_process.ExecuteFinalize()

        for self.process in self.list_of_processes:
            self.process.ExecuteFinalize()

        for self.output_process in self.list_of_output_processes:
            self.output_process.ExecuteFinalize()

        # Finalizing strategy
        #if self.parallel_type == "OpenMP":
        self.solver.Clear()

        # Time control
        print("Analysis Completed. Elapsed Time = %.3f" % (timer.perf_counter() - initial_time)," seconds.")
        print(timer.ctime())

if __name__ == "__main__":
    from sys import argv

    if len(argv) > 2:
        err_msg =  'Too many input arguments!\n'
        err_msg += 'Use this script in the following way:\n'
        err_msg += '- With default ProjectParameters (read from "ProjectParameters.json"):\n'
        err_msg += '    "python3 dam_analysis.py"\n'
        err_msg += '- With custom ProjectParameters:\n'
        err_msg += '    "python3 dam_analysis.py CustomProjectParameters.json"\n'
        raise Exception(err_msg)

    if len(argv) == 2: # ProjectParameters is being passed from outside
        project_parameters_file_name = argv[1]
    else: # using default name
        project_parameters_file_name = "ProjectParameters.json"

    with open(project_parameters_file_name,'r') as parameter_file:
        parameters = KratosMultiphysics.Parameters(parameter_file.read())

    model = KratosMultiphysics.Model()
    simulation = DamAnalysis(model, parameters)
    simulation.Run()
