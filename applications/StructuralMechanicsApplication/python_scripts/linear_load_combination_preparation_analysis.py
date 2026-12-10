import KratosMultiphysics
from KratosMultiphysics.analysis_stage import AnalysisStage
from KratosMultiphysics.process_factory import KratosProcessFactory
import KratosMultiphysics.StructuralMechanicsApplication as StructuralMechanicsApplication
import KratosMultiphysics.scipy_conversion_tools #just for debugging
from KratosMultiphysics.StructuralMechanicsApplication.structural_mechanics_solver import MechanicalSolver

class LinearLoadCombinationPreparationAnalysis(AnalysisStage):
    """This stage prepares a reusable unconstrained LHS once and assembles one RHS for each load process defined, as well as a fixity database. The resulting data is passed to subsequent 'LinearLoadCombinationSolutionAnalysis' stages, where the fixities are applied and the stored RHS vectors can be combined linearly."""
    def __init__(self, model, project_parameters):
        self.model = model
        self.settings = project_parameters["solver_settings"]
        self.scheme_settings = project_parameters["future_scheme_settings"]
        self.__CheckBuilder()
        self.model_part_name = self.settings["model_part_name"].GetString()
        self.mass_matrix = None
        
        if self.model_part_name == "":
            raise Exception('Please specify a model_part name!')
        
        #check if model already has model part, otherwise create it and set domain size
        if self.model.HasModelPart(self.model_part_name):
            self.main_model_part = self.model[self.model_part_name]
        else:
            self.main_model_part = self.model.CreateModelPart(self.model_part_name)
            domain_size = self.settings["domain_size"].GetInt()
            if domain_size < 0:
                raise Exception('Please specify a "domain size" >= 0!')
            self.main_model_part.ProcessInfo.SetValue(KratosMultiphysics.DOMAIN_SIZE, domain_size)

        super().__init__(model, project_parameters)
        if self.project_parameters.Has("process_combinations"):
            if self.project_parameters["process_combinations"].Has("load_cases"):
                self.load_cases = self.project_parameters["process_combinations"]["load_cases"]
                self.load_variables = self.__GetLoadVariables()
            if self.project_parameters["process_combinations"].Has("fixity_processes"):
                self.__PrepareFixityDataBase()

        self.lumped_mass_matrix = False
        self.compute_mass_matrix = False
        if self.project_parameters.Has("mass_matrix"):
            self.compute_mass_matrix = True
            if self.project_parameters["mass_matrix"].GetString().lower() == "lumped":
                self.lumped_mass_matrix = True

    def __PrepareFixityDataBase(self):
        self.fixities = {}
        for fixity_definition in self.project_parameters["process_combinations"]["fixity_processes"].values():
            process_id = fixity_definition["process_id"].GetString()
            self.__CheckHomogeneousFixity(process_id, fixity_definition)
            self.fixities[process_id] = fixity_definition
        
    def __BuildRHSsFromModelPart(self):
        """Builds one RHS per load case. All load processes of a load case contribute to the same RHS."""
        self.rhss = {}
        factory = KratosProcessFactory(self.model)

        for load_case in self.load_cases.values():
            load_case_id = load_case["load_case_id"].GetString()
            if load_case_id in self.rhss:
                raise Exception(f"Load case '{load_case_id}' is defined more than once.")

            self.__ResetLoadVariables()
            for process in factory.ConstructListOfProcesses(load_case["processes"]):
                process.ExecuteInitialize()
                process.ExecuteBeforeSolutionLoop()
                process.ExecuteInitializeSolutionStep()

            self.rhss[load_case_id] = self.__BuildRHS()
        KratosMultiphysics.Logger.PrintInfo("::[LinearLoadCombinationPreparationAnalysis]:: ", "RHSs built")

    def __ResetLoadVariables(self):
        variable_utils = KratosMultiphysics.VariableUtils()

        for variable in self.load_variables:
            variable_utils.SetNonHistoricalVariableToZero(variable, self.main_model_part.Conditions)

    def __BuildRHS(self):
        linear_system = self.strategy_data.GetLinearSystem()
        rhs = linear_system.GetVector(KratosMultiphysics.Future.DenseVectorTag.RHS)

        rhs.SetValue(0.0)
        self.scheme.Build(rhs)
        return rhs.copy()

    def __CheckBuilder(self):
        """The unconstrained LHS is reused with different fixities, which requires a fixity-independent equation numbering (block build)."""
        builder_name = "block_builder" # default of the scheme
        if self.scheme_settings.Has("build_settings"):
            builder_name = self.scheme_settings["build_settings"]["name"].GetString()
        if builder_name != "block_builder":
            raise Exception(f"'{builder_name}' is not supported. The elimination builder numbers the equations according to the fixities, which breaks the reuse of the unconstrained LHS. Use 'block_builder'.")
        
    def RunSolutionLoop(self):
        """Run a single pass through the solution step hooks.
        
        This stage does not advance in time: it only assembles the system arrays once."""
        self.InitializeSolutionStep()
        self.SolveSolutionStep()
        self.FinalizeSolutionStep()
        self.OutputSolutionStep()

    def InitializeSolutionStep(self):
        super().InitializeSolutionStep()
        self.scheme.InitializeSolutionStep(self.strategy_data)
        self.scheme.Predict(self.strategy_data)

    def SolveSolutionStep(self):
        self.__BuildLHS()
        if self.compute_mass_matrix:
            self.__BuildMassMatrix(self.lumped_mass_matrix)
        self.__BuildRHSsFromModelPart()
        return True

    def FinalizeSolutionStep(self):
        super().FinalizeSolutionStep()
        self.scheme.FinalizeSolutionStep(self.strategy_data)
    
    def __BuildMassMatrix(self, lumped=False):
        # The builder does not allocate a mass matrix. It has the same sparsity pattern as the LHS, so a copy of the LHS is used.
        self.mass_matrix = self.lhs.copy()
        self.mass_matrix.SetValue(0.0)
        self.main_model_part.ProcessInfo[KratosMultiphysics.COMPUTE_LUMPED_MASS_MATRIX] = lumped
        self.scheme.BuildMassMatrix(self.mass_matrix)
        KratosMultiphysics.Logger.PrintInfo("::[LinearLoadCombinationPreparationAnalysis]:: ", "Lumped mass matrix built" if lumped else "Consistent mass matrix built")

    def __BuildLHS(self):
        """Construct the lhs"""
        #get linear system container stored inside the strategy data
        linear_system = self.strategy_data.GetLinearSystem()
        #Get the matrix stored under the tag LHS
        lhs = linear_system.GetMatrix(KratosMultiphysics.Future.SparseMatrixTag.LHS)
        lhs.SetValue(0.0)
        self.scheme.Build(lhs)
        self.lhs = lhs
        KratosMultiphysics.Logger.PrintInfo("::[LinearLoadCombinationPreparationAnalysis]:: ", "LHS built")

    def _InitializeInternals(self):
        self.__InitializeScheme()
    
    def __InitializeScheme(self):
        self.strategy_data = KratosMultiphysics.Future.ImplicitStrategyData() #stores DOF set, eff. DOF set, linear system, eff. linear system, constraint matrices
        self.scheme = KratosMultiphysics.Future.StaticScheme(self.main_model_part, self.scheme_settings) # scheme settings from json file
        self.scheme.Initialize(self.strategy_data) #initialize the scheme

    def GetComputingModelPart(self):
        """Is used in Initialize()"""
        return self.main_model_part

    def _AddDofs(self):
        MechanicalSolver.AddDofsToModelPart(self.main_model_part, self.settings)
        KratosMultiphysics.Logger.PrintInfo("::[LinearLoadCombinationPreparationAnalysis]:: ", "DOF's ADDED")

    def _AddVariables(self):
        MechanicalSolver.AddVariablesToModelPart(self.main_model_part, self.settings)
        KratosMultiphysics.Logger.PrintInfo("::[LinearLoadCombinationPreparationAnalysis]:: ", "Variables ADDED")

    def _PrepareModelPart(self):
        self.__ReadMaterials()

    def __ReadMaterials(self):
        """Reads materials. Was done by solver before in 'PrepareModelPart'"""
        materials_filename = self.settings["material_import_settings"]["materials_filename"].GetString()
        if materials_filename != "":
            material_settings = KratosMultiphysics.Parameters("""{"Parameters": {"materials_filename": ""}}""")
            material_settings["Parameters"]["materials_filename"].SetString(materials_filename)
            KratosMultiphysics.ReadMaterialsUtility(material_settings, self.model)
            KratosMultiphysics.Logger.PrintInfo("::[LinearLoadCombinationPreparationAnalysis]:: ", "Materials successfully imported")
        else:
            raise Exception("Please specify a 'materials_filename'!")
        
    def __GetLoadVariables(self):
        load_variables = {}

        for load_case in self.load_cases.values():
            load_case_id = load_case["load_case_id"].GetString()
            for process_definition in load_case["processes"].values():
                parameters = process_definition["Parameters"]

                if not parameters.Has("variable_name"):
                    raise RuntimeError(f"A load process of load case '{load_case_id}' does not define 'Parameters.variable_name'")

                variable_name = parameters["variable_name"].GetString()
                if not KratosMultiphysics.KratosGlobals.HasVariable(variable_name):
                    raise RuntimeError(f"A load process of load case '{load_case_id}' uses the unregistered variable {variable_name}")

                load_variables[variable_name] = KratosMultiphysics.KratosGlobals.GetVariable(variable_name)

        return list(load_variables.values())
        
    def GetFinalData(self):
        """Returns the final data dictionary.

        The main purpose of this function is to retrieve any data (in a key-value format) from outside the stage.
        Note that even though it can be called at any point, it is intended to be called at the end of the stage run.
        """
        return {"lhs": self.lhs.copy(),
                "mass_matrix": self.mass_matrix,
                "scheme": self.scheme,
                "strategy_data": self.strategy_data,
                "fixities": self.fixities,
                "rhss": self.rhss,
                "model_part_name": self.main_model_part.FullName()}

    def __CheckHomogeneousFixity(self, process_id, fixity_definition):
        """Superposition requires homogeneous fixities: prescribed values do not scale with the load factors."""
        parameters = fixity_definition["Parameters"]
        if not parameters.Has("value"):
            return
        value = parameters["value"]
        components = value.values() if value.IsArray() else [value]
        for component in components:
            if component.IsNull():
                continue
            if not component.IsNumber() or component.GetDouble() != 0.0:
                raise Exception(f"Fixity '{process_id}' prescribes the value {value.WriteJsonString()}. Only homogeneous fixities (value 0.0) can be superimposed.")

if __name__ == "__main__":
    from sys import argv

    if len(argv) == 2: # ProjectParameters is being passed from outside
        project_parameters_file_name = argv[1]
    else: # using default name
        project_parameters_file_name = "ProjectParameters.json"

    with open(project_parameters_file_name,'r') as parameter_file:
        parameters = KratosMultiphysics.Parameters(parameter_file.read())

    model = KratosMultiphysics.Model()
    simulation = LinearLoadCombinationPreparationAnalysis(model, parameters)
    simulation.Run()
