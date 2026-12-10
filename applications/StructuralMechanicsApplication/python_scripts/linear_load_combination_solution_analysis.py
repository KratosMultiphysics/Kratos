import KratosMultiphysics
from KratosMultiphysics.analysis_stage import AnalysisStage
from KratosMultiphysics.process_factory import KratosProcessFactory
import numpy as np
import scipy.sparse.linalg
import KratosMultiphysics.scipy_conversion_tools
#-------------------------------------------------------------------


class LinearLoadCombinationSolutionAnalysis(AnalysisStage):
    def __init__(self, model, project_parameters):
        super().__init__(model, project_parameters)
        self.model = model
        self.solver_settings = project_parameters["solver_settings"]
        self.combination_list = project_parameters["process_combinations"]["combinations"]
        self.fixity_ids = project_parameters["process_combinations"]["fixity_ids"]
        self.model_part_name = self.solver_settings["model_part_name"].GetString()
        self.combination_solutions = {}
        self.load_solutions = {}

        #TODO: Change the input format so all of these are accessible via their ids?
        if self.project_parameters.Has("process_combinations"):
            if self.project_parameters["process_combinations"].Has("fixity_processes"):
                self.fixity_processes = self.__CreateFixityDictionary()
            if self.project_parameters["process_combinations"].Has("mpc_processes"):
                #TODO: Create a method "self.__CreateMpcDictionary()"
                pass
            if self.project_parameters["process_combinations"].Has("combinations"):
                self.combinations = self.__CreateCombinationDictionary()
                #print(self.combinations)

        if self.model_part_name == "":
            raise Exception('Please specify a model_part name!')
        
        #check if model already has model part, otherwise create it and set domain size
        if self.model.HasModelPart(self.model_part_name):
            self.main_model_part = self.model[self.model_part_name]
        else:
            self.main_model_part = self.model.CreateModelPart(self.model_part_name)
            domain_size = self.solver_settings["domain_size"].GetInt()
            if domain_size < 0:
                raise Exception('Please specify a "domain size" >= 0!')
            self.main_model_part.ProcessInfo.SetValue(KratosMultiphysics.DOMAIN_SIZE, domain_size)

    def GetProjectOutputData(self, stage_name, output_data):
        preparation_data = output_data[stage_name]
        self.scheme = preparation_data["scheme"]
        self.strategy_data = preparation_data["strategy_data"]
        self.lhs = preparation_data["lhs"]
        self.rhss = preparation_data["rhss"]
        self.fixity_processes = preparation_data["fixities"]

    def GetComputingModelPart(self):
        return self.main_model_part

    def _CreateProcesses(self, parameter_name, initialization_order):
        """Adds the fixities selected by 'fixity_ids' to the regular stage processes."""
        list_of_processes = super()._CreateProcesses(parameter_name, initialization_order)
        if parameter_name == "processes":
            list_of_processes += self.__CreateFixityProcesses()
        return list_of_processes

    def __CreateFixityProcesses(self):
        process_list = KratosMultiphysics.Parameters("[]")
        for fixity_id in self.fixity_ids.values():
            process_list.Append(self.__GetFixity(fixity_id.GetString()))
        return KratosProcessFactory(self.model).ConstructListOfProcesses(process_list)

    def _InitializeInternals(self):
        """Scheme and system arrays come from the preparation stage. Only the reference state is stored here."""
        self.dofset = self.strategy_data.GetDofSet()
        self.reference_values = self.dofset.GetValues()

    def RunSolutionLoop(self):
        """Solves all load cases once. Each combination is then finalized and output as its own step."""
        self.InitializeSolutionStep()
        self.SolveSolutionStep()

        process_info = self.main_model_part.ProcessInfo
        step = process_info[KratosMultiphysics.STEP]
        for i, (combination_id, solution) in enumerate(self.combination_solutions.items()):
            process_info[KratosMultiphysics.STEP] = combination_id
            if i > 0:
                # The first combination reuses the initialization of the solve
                self.__RestoreReferenceValues()
                self.InitializeSolutionStep()
            self.dofset.SetValues(solution)
            self.FinalizeSolutionStep()
            self.OutputSolutionStep()

        self.__RestoreReferenceValues()
        process_info[KratosMultiphysics.STEP] = step

    def InitializeSolutionStep(self):
        super().InitializeSolutionStep()
        self.scheme.InitializeSolutionStep(self.strategy_data)
        self.scheme.Predict(self.strategy_data)

    def SolveSolutionStep(self):
        factorization_solve = self.__FactorizeEffectiveLHS()
        for load_id in self.__GetLoads():
            self.__RestoreReferenceValues()
            self.__SolveLoad(load_id, factorization_solve)
        self.__SolveCombinations()
        return True

    def FinalizeSolutionStep(self):
        self.scheme.FinalizeSolutionStep(self.strategy_data)
        super().FinalizeSolutionStep()

    def OutputSolutionStep(self):
        """Writes the output of the current combination. The output controllers are bypassed, since the combination ids used as STEP need not increase."""
        for process in self._GetListOfProcesses():
            process.ExecuteBeforeOutputStep()
        for output_process in self._GetListOfOutputProcesses():
            output_process.PrintOutput()
        for process in self._GetListOfProcesses():
            process.ExecuteAfterOutputStep()

    def __FactorizeEffectiveLHS(self):
        # The block builder applies the Dirichlet conditions in place, so each stage works on its own copy of the unconstrained LHS
        linear_system = self.strategy_data.GetLinearSystem()
        linear_system.SetMatrix(self.lhs.copy(), KratosMultiphysics.Future.SparseMatrixTag.LHS)
        self.scheme.BuildLinearSystemConstraints(self.strategy_data)
        self.scheme.ApplyLinearSystemConstraints(self.strategy_data)

        effective_system = self.strategy_data.GetEffectiveLinearSystem()
        lhs_eff = effective_system.GetMatrix(KratosMultiphysics.Future.SparseMatrixTag.LHS)

        #TODO: Change back to Kratos solver in the future
        lhs_eff_scipy = KratosMultiphysics.scipy_conversion_tools.to_csr(lhs_eff)
        return scipy.sparse.linalg.factorized(lhs_eff_scipy.tocsc())

    def __SolveLoad(self, load_id, factorization_solve):
        KratosMultiphysics.Logger.PrintInfo("::[LinearLoadCombinationSolutionAnalysis]::", f"Solve load {load_id}")
        linear_system = self.strategy_data.GetLinearSystem()
        linear_system.SetVector(self.__GetRHS(load_id), KratosMultiphysics.Future.DenseVectorTag.RHS)
        self.scheme.ApplyLinearSystemConstraints(self.strategy_data, right_hand_side_only=True)

        effective_system = self.strategy_data.GetEffectiveLinearSystem()
        rhs_eff = effective_system.GetVector(KratosMultiphysics.Future.DenseVectorTag.RHS)
        dx_eff = effective_system.GetVector(KratosMultiphysics.Future.DenseVectorTag.Dx)

        np.asarray(dx_eff)[:] = factorization_solve(np.asarray(rhs_eff))

        self.scheme.CalculateUpdateVector(self.strategy_data)
        self.__StoreLoadSolution(load_id, self.strategy_data)

    def __GetLoads(self):
        load_ids = set()

        for combination in self.combination_list.values():
            for load in combination["loads"].values():
                load_ids.add(load["load_case_id"].GetString())

        return list(load_ids)
    
    def __SolveCombinations(self):
        KratosMultiphysics.Logger.PrintInfo("::[LinearLoadCombinationSolutionAnalysis]::", "Solving combinations")
        for combination in self.combination_list.values():
            combination_factor = combination["combination_factor"].GetDouble()
            combination_id = combination["combination_id"].GetInt()
            combination_Dx = None
            for load in combination["loads"].values():
                load_factor = load["load_factor"].GetDouble()
                load_id = load["load_case_id"].GetString()
                dx = self.load_solutions[load_id]
                if combination_Dx is None:
                    combination_Dx = dx.copy()
                    combination_Dx.SetValue(0.0)
                combination_Dx += load_factor * dx
            combination_Dx *= combination_factor
            self.combination_solutions[combination_id] = combination_Dx.copy()


    def __StoreLoadSolution(self, id, strategy_data):
        dx = strategy_data.GetLinearSystem().GetVector(KratosMultiphysics.Future.DenseVectorTag.Dx)
        self.load_solutions[id] = dx.copy()

    def GetFinalData(self):
        return self.combination_solutions

    def __CreateFixityDictionary(self):

        fixities = {}
        for fixity_definition in self.project_parameters["process_combinations"]["fixity_processes"].values():
            process_id = fixity_definition["process_id"].GetString()
            fixities[process_id] = fixity_definition

        return fixities
    
    def __CreateMpcDictionary(self):
        #TODO: Implement this
        pass
    
    def __CreateCombinationDictionary(self):

        combinations = {}
        for combination in self.project_parameters["process_combinations"]["combinations"].values():
            combination_id = combination["combination_id"].GetInt()
            combinations[combination_id] = combination

        return combinations
    
    def __GetRHS(self, id):
        return self.rhss[id].copy()
    
    def __GetFixity(self, id):
        return self.fixity_processes[id]
    
    def __GetCombination(self, id):
        return self.combinations[id]

    def __RestoreReferenceValues(self):
        self.dofset.SetValues(self.reference_values)