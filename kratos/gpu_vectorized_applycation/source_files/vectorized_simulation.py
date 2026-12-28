r'''
VectorizedSimulation: the base of every vectorized explicit simulation

    \partial_t \phi = RHS(\phi)        (+ a projection step, overridden in the physics solver, e.g. the CFD)
    
It allocates and owns everything:
    ComputationalUtilities  device, float size, CPU <-> GPU     (problem_data)
    MeshManager             mesh of every physics                (built after the processes)
    DataContainer           nodal arrays of every physics        (built after the mesh)
    ExplicitRungeKutta      unique, for every explicit variable  (built after the data)
    TimeKeeper              time, end time, CFL and unique dt   ("time_stepping")
    Input / output          the Kratos processes; here only the copy Kratos nodes <-> DataContainer
    PhysicsSolver           one per physics: its RHS, its matrices, its boundary conditions and its time scale (built at the end, uses all the others)

There is nothing particular to a model here: it is in the solver of each physics (physics_solver_definition.py, folder application).

JSON ("solver_settings"): the physics solved, with the model part and the materials of each one, keyed by the Physics enum names
    "domain_size" : 2,
    "time_scheme" : "SSPRK3",
    "time_stepping" : { "mode" : "FIXED_CFL", "max_cfl_number" : 0.5 },
    "physics"     : {
        "THERMAL" : { "model_part_name" : "Solid.Parts_Solid", "material_import_settings" : { "materials_filename" : "SolidMaterials.json" } },
        "FLUID"   : { "model_part_name" : "Water.Parts_Water", "material_import_settings" : { "materials_filename" : "WaterMaterials.json" } }
    }
    
Every physics has its own root model part: its own mdpa (one ImportMDPAModeler per physics in "modelers") and its own materials .json.
'''
import numpy as np

import KratosMultiphysics as KM
import KratosMultiphysics.analysis_stage as analysis_stage

# Note: import path to be fixed once the location of the package is decided
from utilities_operations.computational_utilities import ComputationalUtilities
from mesh.mesh_manager import MeshManager
from data_container import DataContainer
from physics_solver.physics_solver_definition import PHYSICS_SOLVERS
from problem_variables import Physics, VariableType, PHYSICS_VARIABLES
from time_manager.time_integrator import ExplicitRungeKutta
from time_manager.time_integrator_definition import DEFAULT_TIME_SCHEME, TimeScheme
from time_manager.time_keeper import TimeKeeper


class VectorizedSimulation(analysis_stage.AnalysisStage):

    def __init__(self, model, project_parameters):
        #This emulates the design of c++(a priori we know which attributes the class has)
        self._DeclareAttributes()

        # Device and float size: first, every other object uses them
        self.utilities                  = ComputationalUtilities(project_parameters)

        # Solver settings: only the common keys are read here (every physics solver reads and validates its own ones)
        settings                        = project_parameters["solver_settings"]
        self.dim                        = self._ReadDomainSize(settings)
        self.physics_model_part_names   = self._ReadPhysicsModelPartNames(settings)
        self.materials_filenames        = self._ReadMaterialsFilenames(settings)
        self.time_scheme                = self._ReadTimeScheme(settings)

        # The root model parts must exist before the base constructor (it calls _AddVariables); the modelers read every mdpa later
        self.root_model_parts           = self._CreateRootModelParts(model)

        super().__init__(model, project_parameters)

    def Initialize(self):
        # Base AnalysisStage: modelers (mdpa), processes (flags, boundary conditions, initial values), ...
        super().Initialize()

        # Unique time and time step for all physics
        self.time_keeper        = TimeKeeper(self.project_parameters["solver_settings"], self.time, self.end_time, self.root_model_parts)

        # Model independent containers, in this order (the data needs the number of nodes of every physics mesh)
        physics_list            = tuple(self.physics_model_part_names)
        self.mesh_manager       = MeshManager(self.model, self.physics_model_part_names, self._GetInterfaces(), self.dim, self.utilities)
        self.data               = DataContainer(physics_list, self.mesh_manager, self.utilities)
        self.time_integrator    = ExplicitRungeKutta(self.time_scheme, physics_list, self.data, self.utilities)

        # Initial values, boundary values and sources, already set in the Kratos nodes by the processes
        self.nodal_rows         = self._ComputeNodalRows()
        self.LoadDataFromKratos()

        # The solver of every physics: it builds its own boundary conditions and matrices (once: fixed mesh)
        self.physics_solvers    = {physics: PHYSICS_SOLVERS[physics](physics, self) for physics in physics_list}

    def GetComputingModelPart(self):
        # The base class needs one model part for TIME, STEP and IS_RESTARTED: the one of the first physics (all of them share the time)
        return next(iter(self.root_model_parts.values()))

    #------------------------ Time loop ------------------------#
    def KeepAdvancingSolutionLoop(self):
        return self.time_keeper.KeepAdvancing()

    def _AdvanceTime(self):
        self._ComputeDeltaTime()
        return self.time_keeper.AdvanceTime()    # the new time, not dt: AnalysisStage does self.time = self._AdvanceTime()

    def _ComputeDeltaTime(self):
        # One characteristic time per physics; the TimeKeeper takes the minimum: unique time step (self.time_keeper.dt)
        characteristic_times = {physics: physics_solver.ComputeCharacteristicTime() for physics, physics_solver in self.physics_solvers.items()}
        self.time_keeper.ComputeDeltaTime(characteristic_times)

    def SolveSolutionStep(self):
        for physics_solver in self.physics_solvers.values():
            # Values of the boundary conditions at this step
            physics_solver.InitializeBoundaryConditions()
            #Computation of kernels
            physics_solver.InitializeTimeStep()

        # \partial_t \phi = M^{-1} RHS(\phi): all the physics advance together, stage by stage
        for stage in range(self.time_integrator.GetNumberOfStages()):
            for physics_solver in self.physics_solvers.values():
                physics_solver.ComputeRHS(stage)
            self.time_integrator.IntegrateSubStep(stage, self.time_keeper.dt)
            for physics_solver in self.physics_solvers.values():
                physics_solver.ApplyStateConditions(stage)


        #Applying any splitting opertor(fractional step in hydrodynamics)        
        for physics_solver in self.physics_solvers.values():

            #For fluid this is the poisson equaiton solution
            physics_solver.ComputeProjectionStep()

            #Update nodal solution after projection
            physics_solver.UpdateNodalStates()

            # The STATE conditions again, on phi^{n+1}
            physics_solver.ApplyStateConditions(None)

        self.time_integrator.FinalizeStep()

    def OutputSolutionStep(self):
        # The Kratos output processes read the Kratos nodes: copy the solution there only when an output is written
        if any(output_process.IsOutputStep() for output_process in self._GetListOfOutputProcesses()):
            self.StoreSolutionToKratos()
        super().OutputSolutionStep()

    def _GetInterfaces(self):
        # Interface members of the coupled problems (default: none)
        return ()

    def _GetSimulationName(self):
        return "Vectorized Simulation"

    def _GetOrderOfProcessesInitialization(self):
        # The initial conditions go before the boundary conditions, otherwise they overwrite them
        # Note that Kratos reads the lists not given here in alphabetical order, after these ones
        return ["gravity",
                "initial_conditions_process_list",
                "boundary_conditions_process_list",
                "auxiliar_process_list"]

    #------------------------ Model independent: driven by problem_variables.py ------------------------#
    def _AddVariables(self):
        # Every physics adds its own nodal variables to its own root model part (called by the base constructor)
        for physics, root_model_part in self.root_model_parts.items():
            for declaration in PHYSICS_VARIABLES[physics]:
                root_model_part.AddNodalSolutionStepVariable(declaration.kratos_variable)
            root_model_part.SetBufferSize(2)

    def _PrepareModelPart(self):
        super()._PrepareModelPart()

        # One materials .json per physics (every physics solver takes the values it needs from the properties)
        for materials_filename in self.materials_filenames.values():
            material_settings = KM.Parameters("""{"Parameters": {"materials_filename": ""}}""")
            material_settings["Parameters"]["materials_filename"].SetString(materials_filename)
            KM.ReadMaterialsUtility(material_settings, self.model)

        # The Kratos output processes need STEP, TIME and elements before they are created
        for physics, root_model_part in self.root_model_parts.items():
            root_model_part.ProcessInfo[KM.STEP] = 0
            root_model_part.ProcessInfo[KM.TIME] = self.project_parameters["problem_data"]["start_time"].GetDouble()
            self._CreateOutputElements(self.model.GetModelPart(self.physics_model_part_names[physics]))

    def _CreateOutputElements(self, model_part):
        # The output writes elements, not geometries: elements without physics on the volume geometries
        # Note that nothing is done if a modeler of the JSON has already created them
        if model_part.NumberOfElements() > 0:
            return
        n_in_el         = self.dim + 1
        element_name    = f"Element{self.dim}D{n_in_el}N"
        properties      = model_part.GetProperties(1)
        for g in model_part.Geometries:
            if len(g) == n_in_el:
                model_part.CreateNewElement(element_name, g.Id, [node.Id for node in g], properties)

    def _AddDofs(self):
        # Every nodal variable declared as DOF (needed by the processes to fix it). Note that no reactions are added
        for physics, root_model_part in self.root_model_parts.items():
            dofs = []
            for declaration in PHYSICS_VARIABLES[physics]:
                if declaration.is_dof:
                    name  = declaration.kratos_variable.Name()
                    dofs += [name] if declaration.rank == "scalar" else [f"{name}_X", f"{name}_Y", f"{name}_Z"]
            KM.VariableUtils.AddDofsList(dofs, root_model_part)
            KM.Logger.PrintInfo(self.__class__.__name__, f"DOFs added to '{root_model_part.Name}': {dofs}.")

    #------------------------ Copy Kratos nodes <-> DataContainer ------------------------#
    def LoadDataFromKratos(self):
        # Kratos nodes -> BASE buffer, every declared variable
        for physics in self.physics_model_part_names:
            rows = self.nodal_rows[physics]
            for declaration in PHYSICS_VARIABLES[physics]:
                adaptor = self._CollectNodalAdaptor(physics, declaration)
                values  = adaptor.data[rows] if declaration.rank == "scalar" else adaptor.data[rows, :self.dim]
                self.data.GetVariableData(physics, declaration.kratos_variable)[...] = self.utilities.ToDevice(values)

    def StoreSolutionToKratos(self):
        # BASE buffer -> Kratos nodes, only what is solved (explicit and implicit variables)
        for physics in self.physics_model_part_names:
            rows = self.nodal_rows[physics]
            for declaration in PHYSICS_VARIABLES[physics]:
                if declaration.role != VariableType.DATA:
                    adaptor = self._CollectNodalAdaptor(physics, declaration)
                    values  = self.utilities.ToHost(self.data.GetVariableData(physics, declaration.kratos_variable))
                    if declaration.rank == "scalar":
                        adaptor.data[rows]            = values
                    else:
                        adaptor.data[rows, :self.dim] = values
                    adaptor.StoreData()

    def _CollectNodalAdaptor(self, physics, declaration):
        # Current values of all the nodes of the root model part
        adaptor = KM.TensorAdaptors.HistoricalVariableTensorAdaptor(self.root_model_parts[physics].Nodes, declaration.kratos_variable, 0)
        adaptor.CollectData()
        return adaptor

    def _ComputeNodalRows(self):
        # Position of the nodes of every physics mesh within the nodes of its root model part (both sorted by Id)
        nodal_rows = {}
        for physics, root_model_part in self.root_model_parts.items():
            root_ids            = np.array([node.Id for node in root_model_part.Nodes])
            nodal_rows[physics] = np.searchsorted(root_ids, self.mesh_manager.GetMesh(physics).node_ids)
        return nodal_rows

    #------------------------ Settings ------------------------#
    def _ReadDomainSize(self, settings):
        if not settings.Has("domain_size"):
            raise ValueError('Please provide the problem dimension as the "domain_size" (int) parameter in "solver_settings"!')
        dim = settings["domain_size"].GetInt()
        if dim not in (2, 3):
            raise ValueError(f"Provided domain size is '{dim}'. Only 2 or 3 are supported.")
        return dim

    def _ReadPhysicsModelPartNames(self, settings):
        if not settings.Has("physics") or len(settings["physics"].keys()) == 0:
            raise ValueError(f'Please provide the "physics" block in "solver_settings", e.g. {{"THERMAL": {{"model_part_name": "Solid.Parts_Solid", ...}}}}. Available physics: {list(Physics.__members__)}.')

        physics_model_part_names = {}
        for physics_name in settings["physics"].keys():
            if physics_name not in Physics.__members__:
                raise ValueError(f"Provided physics is '{physics_name}'. Available: {list(Physics.__members__)}.")
            if Physics[physics_name] not in PHYSICS_SOLVERS:
                raise NotImplementedError(f"There is no solver for '{physics_name}' yet. Available: {[physics.name for physics in PHYSICS_SOLVERS]}.")
            physics_settings = settings["physics"][physics_name]
            if not physics_settings.Has("model_part_name") or physics_settings["model_part_name"].GetString() == "":
                raise ValueError(f'Please provide the "model_part_name" (string) of the physics "{physics_name}"!')
            physics_model_part_names[Physics[physics_name]] = physics_settings["model_part_name"].GetString()
        return physics_model_part_names

    def _ReadMaterialsFilenames(self, settings):
        materials_filenames = {}
        for physics in self.physics_model_part_names:
            physics_settings = settings["physics"][physics.name]
            if not physics_settings.Has("material_import_settings") or physics_settings["material_import_settings"]["materials_filename"].GetString() == "":
                raise ValueError(f'Please provide the "materials_filename" (string) within the "material_import_settings" block of the physics "{physics.name}"!')
            materials_filenames[physics] = physics_settings["material_import_settings"]["materials_filename"].GetString()
        return materials_filenames

    def _ReadTimeScheme(self, settings):
        # The same scheme for all physics: they advance together, stage by stage
        time_scheme = settings["time_scheme"].GetString() if settings.Has("time_scheme") else DEFAULT_TIME_SCHEME
        if time_scheme not in TimeScheme.__members__:
            raise ValueError(f"Provided time scheme is '{time_scheme}'. Available: {list(TimeScheme.__members__)}.")
        return TimeScheme[time_scheme]

    def _CreateRootModelParts(self, model):
        # One root model part (one mdpa) per physics: e.g. "Solid.Parts_Solid" -> root "Solid"
        root_model_parts = {}
        for physics, name in self.physics_model_part_names.items():
            root_name = name.split(".")[0]
            if root_name in [root.Name for root in root_model_parts.values()]:
                raise ValueError(f"Every physics must have its own root model part (its own mdpa). Root '{root_name}' is repeated.")
            root_model_parts[physics] = model.GetModelPart(root_name) if model.HasModelPart(root_name) else model.CreateModelPart(root_name)
            root_model_parts[physics].ProcessInfo.SetValue(KM.DOMAIN_SIZE, self.dim)
        return root_model_parts

    # Attributes (all of them, no exceptions)
    def _DeclareAttributes(self):
        self.utilities                  = None    # ComputationalUtilities: device, float size, CPU <-> GPU
        self.dim                        = None    # int: 2 or 3
        self.physics_model_part_names   = None    # dict: Physics -> model part name
        self.materials_filenames        = None    # dict: Physics -> materials .json
        self.time_scheme                = None    # TimeScheme: "time_scheme" in the JSON
        self.root_model_parts           = None    # dict: Physics -> Kratos root ModelPart (its own mdpa)
        self.time_keeper                = None    # TimeKeeper: time, end time, CFL and unique time step
        self.mesh_manager               = None    # MeshManager
        self.data                       = None    # DataContainer
        self.time_integrator            = None    # ExplicitRungeKutta: unique, for every physics and explicit variable
        self.nodal_rows                 = None    # dict: Physics -> rows of its mesh nodes within the nodes of the root model part
        self.physics_solvers            = None    # dict: Physics -> PhysicsSolver (RHS and matrices of each physics)
