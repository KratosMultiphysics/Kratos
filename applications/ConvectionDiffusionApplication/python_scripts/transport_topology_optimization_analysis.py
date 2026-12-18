from sys import argv

import numpy as np #import the numpy library
import scipy as sp #import the scipy library
from scipy.spatial import KDTree
from scipy.sparse import dok_matrix, lil_matrix
import mmapy as MMA # import the MMA subroutines python library: https://github.com/arjendeetman/GCMMA-MMA-Python
import time

import KratosMultiphysics as KratosMultiphysics
# Import applications
import KratosMultiphysics.FluidDynamicsApplication as KratosCFD
import KratosMultiphysics.ConvectionDiffusionApplication as KratosCD
import KratosMultiphysics.MeshingApplication as KratosMMG

from KratosMultiphysics.FluidDynamicsApplication.fluid_dynamics_analysis import FluidDynamicsAnalysis
from KratosMultiphysics.ConvectionDiffusionApplication.convection_diffusion_analysis import ConvectionDiffusionAnalysis
from KratosMultiphysics.FluidDynamicsApplication.fluid_topology_optimization_analysis import FluidTopologyOptimizationAnalysis
from KratosMultiphysics.ConvectionDiffusionApplication import transport_topology_optimization_solver
from KratosMultiphysics.ConvectionDiffusionApplication import trilinos_transport_topology_optimization_solver

# Auxiliary function to check the parallel type at runtime
#TODO: Delete this once we come up with the final factory-based design
def _CheckIsDistributed():
    if KratosMultiphysics.ParallelEnvironment.HasDataCommunicator("World"):
        world_data_comm = KratosMultiphysics.ParallelEnvironment.GetDataCommunicator("World")
        return world_data_comm.IsDistributed()  
    else:
        return False
# If required, import parallel applications and modules
if _CheckIsDistributed():
    import KratosMultiphysics.mpi as KratosMPI
    import KratosMultiphysics.MetisApplication as KratosMetis
    import KratosMultiphysics.TrilinosApplication as KratosTrilinos
    import KratosMultiphysics.mpi.distributed_import_model_part_utility as distributed_import_model_part_utility
# Importing factories
if _CheckIsDistributed():
    import KratosMultiphysics.TrilinosApplication.trilinos_linear_solver_factory as linear_solver_factory
else:
    import KratosMultiphysics.python_linear_solver_factory as linear_solver_factory
    import KratosMultiphysics.base_convergence_criteria_factory as convergence_criteria_factory

class TransportTopologyOptimizationAnalysis(FluidTopologyOptimizationAnalysis):
    def _SetTopologyOptimizationName(self):
        self.topology_optimization_name = "TRANSPORT"

    def _CreateTopologyOptimizationSolvers(self):
        """
        This method creates the NS and ADJ_NS solvers
        """
        if self.IsMpiParallelism():
            self.physics_solver = trilinos_transport_topology_optimization_solver.CreateSolver(self.model, self.project_parameters)
            self.adjoint_solver = trilinos_transport_topology_optimization_solver.CreateSolver(self.model, self.project_parameters_adjoint, isAdjointSolver=True)
        else:
            self.physics_solver = transport_topology_optimization_solver.CreateSolver(self.model, self.project_parameters)
            self.adjoint_solver = transport_topology_optimization_solver.CreateSolver(self.model, self.project_parameters_adjoint, isAdjointSolver=True)

    def _CreateSolver(self, isAdjointSolver = False):
        """
        This method creates a solver
        isAdjointSolver == False --> physics_solver
        isAdjointSolver == True  --> adjoint_solver
        """
        if self.IsMpiParallelism():
            return trilinos_transport_topology_optimization_solver.CreateSolver(self.model, self.project_parameters_adjoint if isAdjointSolver else self.project_parameters, isAdjointSolver)
        else:
            return transport_topology_optimization_solver.CreateSolver(self.model, self.project_parameters_adjoint if isAdjointSolver else self.project_parameters, isAdjointSolver)

    def _RunStageSolutionLoop(self):
        """
        This method executes a single physics solution of the Topology Optimization problem loop
        N.B.: must be called after the creation of the transport model part
        problem_stage = 1: Navier Stokes solution
        problem_stage = 2: Adjoint Navier-Stokes solution
        """
        self._PrepareTransportSettings()
        super()._RunStageSolutionLoop()

    def _SetTimePhysicsSolutionStorage(self):
        self._SetTimeTransportSolutionStorage()

    def _SetTimeTransportSolutionStorage(self):
        # transport_scalar
        self.transport_scalar_solutions         = np.zeros((self.n_time_steps, self.n_nodes))
        self.adjoint_transport_scalar_solutions = np.zeros((self.n_time_steps, self.n_nodes))
        # transport_scalar_gradient
        self.transport_scalar_gradient_solutions         = np.zeros((self.n_time_steps, self.n_nodes, self.dim))
        self.adjoint_transport_scalar_gradient_solutions = np.zeros((self.n_time_steps, self.n_nodes, self.dim))
        if self.IsUnsteadySolution():
            self.initial_transport_scalar = np.zeros(self.n_nodes)
            self.initial_transport_source = np.zeros(self.n_nodes)
        # convection velocity
        self.velocity_solutions = np.zeros((self.n_time_steps, self.n_nodes, self.dim))

    def ResetPhysicsTimeStepVariables(self):
        self._ResetTransportTimeStepVariables()
    
    def _ResetTransportTimeStepVariables(self):
        if (self.IsPhysicsStage()):
            self._GetPhysicsSolver().GetMainModelPart().ProcessInfo[KratosCD.TRANSPORT_TOP_OPT_T_STEP] = 0
        elif (self.IsAdjointStage()):
            self._GetAdjointSolver().GetMainModelPart().ProcessInfo[KratosCD.TRANSPORT_TOP_OPT_ADJ_T_STEP] = 0

    def InitializePhysicsSolutionStep(self):
        self._InitializeTransportSolutionStep()

    def _InitializeTransportSolutionStep(self):
        self._InitializeTransportSolutionStepConvectionVelocity()

    def InitializeAdjointPhysicsSolutionStep(self):
        self._InitializeAdjointTransportSolutionStep()

    def _SetTransportHistory(self, i, adjoint):
        # The theta method couples T_i to R_i and R_(i+1) only.
        mp = self._GetTransportModelPart()
        info = mp.ProcessInfo
        nodes = self._GetLocalMeshNodes(mp)
        utils = KratosMultiphysics.VariableUtils()
        previous = self.transport_scalar_solutions[i-1] if i else self.initial_transport_scalar
        old_source = self.transport_source if i else self.initial_transport_source
        fields = [(KratosCD.TRANSPORT_PREVIOUS_TEMPERATURE, previous),
                  (KratosCD.TRANSPORT_PREVIOUS_SOURCE, old_source)]
        if adjoint:
            weights = self.time_steps_integration_weights
            has_next = i + 1 < self.n_time_steps
            info[KratosCD.TRANSPORT_ADJOINT_TIME_WEIGHT_RATIO] = weights[i+1] / weights[i] if has_next else 0.0
            next_velocity = self.velocity_solutions[i+1] if has_next else np.zeros_like(self.velocity_solutions[i])
            fields.append((KratosCD.TRANSPORT_NEXT_VELOCITY, next_velocity))
        for variable, values in fields:
            if len(nodes):
                utils.SetValuesVector(nodes, variable, values.ravel())
            mp.GetCommunicator().SynchronizeNonHistoricalVariable(variable)

    def _InitializeAdjointTransportSolutionStep(self):
        if self.IsUnsteadySolution():
            i = self.n_time_steps - self.time_step_counter
            self._SetTransportHistory(i, adjoint=True)
            if abs(self.functional_weights[4]) > 1e-10:
                self._UpdateOptimizationTransportScalarVariable(self.transport_scalar_solutions[i])
        self._InitializeAdjointTransportSolutionStepConvectionVelocity()
        self._InitializeAdjointPhysicsSolutionStepFunctionalDerivativeVelocity()
        self._InitializeAdjointPhysicsSolutionStepFunctionalDerivativeTransportScalar()
        if self.time_step_counter == 1 and abs(self.functional_weights[3]) > 1e-10:
            KratosMultiphysics.VariableUtils().SetNonHistoricalVariable(
                KratosCD.TRANSPORT_OUTLET_TARGET, self.target_outlet_transport_scalar,
                self._GetTransportOutlet().Conditions)

    def _InitializeTransportSolutionStepConvectionVelocity(self):
        convection_velocity = self.velocity_solutions[self.time_step_counter-1,:,:].copy()
        self._GetPhysicsSolver()._UpdateConvectionVelocityVariable(convection_velocity)
        self._GetMainModelPart().GetCommunicator().SynchronizeNonHistoricalVariable(KratosCD.CONVECTION_VELOCITY)

    def _InitializeAdjointTransportSolutionStepConvectionVelocity(self):
        convection_velocity = self.velocity_solutions[self.n_time_steps-self.time_step_counter,:,:].copy()
        self._GetAdjointSolver()._UpdateConvectionVelocityVariable(convection_velocity)
        self._GetMainModelPart().GetCommunicator().SynchronizeNonHistoricalVariable(KratosCD.CONVECTION_VELOCITY)

    def _InitializeAdjointPhysicsSolutionStepFunctionalDerivativeTransportScalar(self):
        transport_scalar = self.transport_scalar_solutions[self.n_time_steps-self.time_step_counter,:].copy()
        self._GetAdjointSolver()._UpdateFunctionalDerivativeTransportScalarVariable(transport_scalar)
        self._GetMainModelPart().GetCommunicator().SynchronizeNonHistoricalVariable(KratosMultiphysics.FUNCTIONAL_DERIVATIVE_TRANSPORT_SCALAR)

    def StoreTimeStepSolution(self):
        if self.IsPhysicsStage():
            # The primal element reads historical VELOCITY, including prescribed fields.
            velocity = KratosMultiphysics.VariableUtils().GetSolutionStepValuesVector(
                self._GetLocalMeshNodes(), KratosMultiphysics.VELOCITY, 0, self.dim)
            self.velocity_solutions[self.time_step_counter-1] = np.asarray(velocity).reshape(self.n_nodes, self.dim)
        self.StoreTimeStepTransportSolution()
    
    def StoreTimeStepTransportSolution(self):
        if self.IsPhysicsStage():
            if self.IsUnsteadySolution() and self.time_step_counter == 1:
                utils = KratosMultiphysics.VariableUtils()
                nodes = self._GetLocalMeshNodes()
                self.initial_transport_scalar[:] = utils.GetSolutionStepValuesVector(nodes, KratosMultiphysics.TEMPERATURE, 1)
                self.initial_transport_source[:] = utils.GetSolutionStepValuesVector(nodes, KratosMultiphysics.HEAT_FLUX, 1)
            transport_scalar = np.asarray(KratosMultiphysics.VariableUtils().GetSolutionStepValuesVector(self._GetLocalMeshNodes(), KratosMultiphysics.TEMPERATURE, 0))
            transport_scalar_gradient = np.asarray(KratosMultiphysics.VariableUtils().GetSolutionStepValuesVector(self._GetLocalMeshNodes(), KratosMultiphysics.TEMPERATURE_GRADIENT, 0, self.dim)).reshape(self.n_nodes, self.dim)
            self.transport_scalar_solutions[self.time_step_counter-1,:]   = transport_scalar.copy()
            self.transport_scalar_gradient_solutions[self.time_step_counter-1,:,:] = transport_scalar_gradient.copy()
        elif self.IsAdjointStage():
            transport_scalar_adj = np.asarray(KratosMultiphysics.VariableUtils().GetSolutionStepValuesVector(self._GetLocalMeshNodes(), KratosMultiphysics.TEMPERATURE_ADJ, 0))
            transport_scalar_adj_gradient = np.asarray(KratosMultiphysics.VariableUtils().GetSolutionStepValuesVector(self._GetLocalMeshNodes(), KratosMultiphysics.TEMPERATURE_ADJ_GRADIENT, 0, self.dim)).reshape(self.n_nodes, self.dim)
            self.adjoint_transport_scalar_solutions[self.n_time_steps-self.time_step_counter,:]   = transport_scalar_adj.copy()
            self.adjoint_transport_scalar_gradient_solutions[self.n_time_steps-self.time_step_counter,:,:] = transport_scalar_adj_gradient.copy()

    def _PrepareTransportSettings(self):
        convention_diffusion_settings = self._GetComputingModelPart().ProcessInfo.GetValue(KratosMultiphysics.CONVECTION_DIFFUSION_SETTINGS)
        if (self.IsPhysicsStage()):
            convention_diffusion_settings.SetUnknownVariable(KratosMultiphysics.KratosGlobals.GetVariable("TEMPERATURE"))
            convention_diffusion_settings.SetVolumeSourceVariable(KratosMultiphysics.KratosGlobals.GetVariable("HEAT_FLUX"))
            convention_diffusion_settings.SetSurfaceSourceVariable(KratosMultiphysics.KratosGlobals.GetVariable("FACE_HEAT_FLUX"))
        elif (self.IsAdjointStage()):
            convention_diffusion_settings.SetUnknownVariable(KratosMultiphysics.KratosGlobals.GetVariable("TEMPERATURE_ADJ"))
            convention_diffusion_settings.SetVolumeSourceVariable(KratosMultiphysics.KratosGlobals.GetVariable("HEAT_FLUX_ADJ"))
            convention_diffusion_settings.SetSurfaceSourceVariable(KratosMultiphysics.KratosGlobals.GetVariable("FACE_HEAT_FLUX_ADJ"))
        else:
            raise RuntimeError("Calling '_PrepareTransportSettings' in the wrong topology optimization stage.")

    def _InitializeAdjointPhysicsSolutionStabilization(self):
        self._InitializeAdjointTransportSolutionStabilization()

    def _InitializeAdjointTransportSolutionStabilization(self):
        self._InitializeAdjointSolutionConductivityAdaptation()

    def _InitializeAdjointSolutionConductivityAdaptation(self):
        self.adjoint_conductivity_adaptation_settings = self.optimization_solution_stabilization_settings["adjoint_conductivity_adaptation_settings"]
        self.use_adjoint_conductivity_adaptation = self.adjoint_conductivity_adaptation_settings["use_adjoint_conductivity_adaptation"].GetBool()
        if self.use_adjoint_conductivity_adaptation:
            self.adjoint_conductivity_adaptation_factor = self.adjoint_conductivity_adaptation_settings["adjoint_conductivity_adaptation_factor"].GetDouble()
            if (abs(self.adjoint_conductivity_adaptation_factor-1.0) > 1e-10):
                self.physics_conductivity = self._GetConductivity()
                self.adjoint_conductivity = self.physics_conductivity * self.adjoint_conductivity_adaptation_factor
            else:
                self.use_adjoint_conductivity_adaptation = False

    def _InitializeAdjointPhysicsSolutionLoopStabilization(self):
        self._InitializeAdjointTransportSolutionLoopStabilization()

    def _InitializeAdjointTransportSolutionLoopStabilization(self):
        self._InitializeAdjointSolutionLoopConductivityAdaptation()
    
    def _InitializeAdjointSolutionLoopConductivityAdaptation(self):
        if (self.use_adjoint_conductivity_adaptation):
            for elem in self._GetMainModelPart().GetCommunicator().LocalMesh().Elements:
                elem.Properties[KratosMultiphysics.CONDUCTIVITY] = self.adjoint_conductivity

    def _FinalizeAdjointPhysicsSolutionLoopStabilization(self):
        self._FinalizeAdjointConductivitySolutionLoopStabilization()

    def _FinalizeAdjointConductivitySolutionLoopStabilization(self):
        self._FinalizeAdjointSolutionLoopConductivityAdaptation()

    def _FinalizeAdjointSolutionLoopConductivityAdaptation(self):
        if (self.use_adjoint_conductivity_adaptation):
            for elem in self._GetMainModelPart().GetCommunicator().LocalMesh().Elements:
                elem.Properties[KratosMultiphysics.CONDUCTIVITY] = self.physics_conductivity

    def _GetPhysicsMainModelPartsList(self):
        return [self._GetPhysicsSolver().main_model_part]

    def PrintAnalysisStagePhysicsStepProgressInformation(self):
        self._PrintAnalysisStageTransportStepProgressInformation()

    def _PrintAnalysisStageTransportStepProgressInformation(self):
        if self.IsPhysicsStage(): # T
            KratosMultiphysics.Logger.PrintInfo(self._GetSimulationName(), "T STEP: ", self._GetComputingModelPart().ProcessInfo[KratosCD.TRANSPORT_TOP_OPT_T_STEP])
        elif self.IsAdjointStage(): # ADJ T
            KratosMultiphysics.Logger.PrintInfo(self._GetSimulationName(), "ADJ T STEP: ", self._GetComputingModelPart().ProcessInfo[KratosCD.TRANSPORT_TOP_OPT_ADJ_T_STEP])

    def _FindAdjointVolumeSourceProcess(self):
        # Get the list of processes
        process_list = self._GetListOfProcesses()
        # Find a process by class name
        found = False
        for process in process_list:
            if isinstance(process, KratosMultiphysics.assign_scalar_variable_process.AssignScalarVariableProcess):
                if (process.variable == KratosCD.HEAT_FLUX_ADJ):
                    found = True
                    volume_source_process = process
        if (found):
            return volume_source_process
        else:
            raise RuntimeError("Not Found Adjoint Volume Source Process", "It should be using the 'HEAT_FLUX_ADJ' variable")

    def _PrintPhysicsFunctionals(self):
        self._PrintTransportFunctionals()
    
    def _PrintTransportFunctionals(self):
        if (abs(self.functional_weights[3]) > 1e-10):
            self.MpiPrint("--|" + self.topology_optimization_stage_str + "| ---> Outlet Transport Scalar Functional (" + str(self.functional_weights[3]) + "): " + str(self.weighted_functionals[3]), min_echo=0)
        if (abs(self.functional_weights[4]) > 1e-10):
            self.MpiPrint("--|" + self.topology_optimization_stage_str + "| ---> Focus Region Transport Scalar Functional (" + str(self.functional_weights[4]) + "): " + str(self.weighted_functionals[4]), min_echo=0)
        if (abs(self.functional_weights[5]) > 1e-10):
            self.MpiPrint("--|" + self.topology_optimization_stage_str + "| ---> Transport Scalar Diffusion Functional (" + str(self.functional_weights[5]) + "): " + str(self.weighted_functionals[5]), min_echo=0)
        if (abs(self.functional_weights[6]) > 1e-10):
            self.MpiPrint("--|" + self.topology_optimization_stage_str + "| ---> Transport Scalar Convection Functional (" + str(self.functional_weights[6]) + "): " + str(self.weighted_functionals[6]), min_echo=0)
        if (abs(self.functional_weights[7]) > 1e-10):
            self.MpiPrint("--|" + self.topology_optimization_stage_str + "| ---> Transport Scalar Decay Functional (" + str(self.functional_weights[7]) + "): " + str(self.weighted_functionals[7]), min_echo=0)
        if (abs(self.functional_weights[8]) > 1e-10):
            self.MpiPrint("--|" + self.topology_optimization_stage_str + "| ---> Transport Scalar Source Functional (" + str(self.functional_weights[8]) + "): " + str(self.weighted_functionals[8]), min_echo=0)
        if (abs(self.functional_weights[9]) > 1e-10):
            self.MpiPrint("--|" + self.topology_optimization_stage_str + "| ---> Transport Scalar 1st Order Decay Functional (" + str(self.functional_weights[9]) + "): " + str(self.weighted_functionals[9]), min_echo=0)

    def InitializePhysicsFunctionalsWeightsInTime(self):
        self._InitializeTransportFunctionalsWeightsInTime()

    def _InitializeTransportFunctionalsWeightsInTime(self):
        # Divide the derivative of each time-integrated objective by the
        # residual weight at the same step. This also handles partial windows.
        if not self.IsUnsteadySolution():
            self.functional_weights_in_time[:, 3:10] = 1.0
            return
        residual_weights = self.time_steps_integration_weights / self.time_integral_normalization_factor
        functionals = (
            (self.outlet_transport_scalar_functional_time_steps_integration_weights, self.outlet_transport_scalar_functional_time_info),
            (self.focus_region_transport_scalar_functional_time_steps_integration_weights, self.focus_region_transport_scalar_functional_time_info),
            (self.transport_scalar_diffusion_functional_time_steps_integration_weights, self.transport_scalar_diffusion_functional_time_info),
            (self.transport_scalar_convection_functional_time_steps_integration_weights, self.transport_scalar_convection_functional_time_info),
            (self.transport_scalar_decay_functional_time_steps_integration_weights, self.transport_scalar_decay_functional_time_info),
            (self.transport_scalar_source_functional_time_steps_integration_weights, self.transport_scalar_source_functional_time_info),
            (self.transport_scalar_1st_order_decay_functional_time_steps_integration_weights, self.transport_scalar_1st_order_decay_functional_time_info))
        for index, (weights, info) in enumerate(functionals, start=3):
            self.functional_weights_in_time[:, index] = (
                weights / info["time_integral_normalization_factor"] / residual_weights)

    def _InitializeFunctionalWeights(self):
        "This method assumes that the '_ImportFunctionalWeights()' has already been called"
        if (self.functional_weights_imported):
            # get number of functionals
            self.n_transport_functionals = len(self.normalized_transport_functional_weights)
            self.n_fluid_functionals = 3  # Reserved entries in FUNCTIONAL_DERIVATIVE_WEIGHTS
            self.n_functionals = self.n_fluid_functionals + self.n_transport_functionals
            # initialize initial functionals vector container
            self.initial_transport_functionals_values = np.zeros(self.n_transport_functionals)
            self.initial_functionals_values = np.zeros(self.n_functionals)
            # initialize functionals vector container
            self.transport_functionals = np.zeros(self.n_transport_functionals)
            self.functionals = np.zeros(self.n_functionals)
            self.EvaluateFunctionals(print_functional=False)
            self._SetInitialFunctionals()
            self._SetNormalizationFunctionals()
            self._CreateFunctionalWeights()
        else:
            info_msg = "Calling '_InitializeFunctionalWeights' method before '_ImportFunctionalWeights()'"
            raise RuntimeError("TransportTopologyOptimizationAnalysis: " + info_msg)
        
    def ImportPhysicsFunctionalWeights(self):
        self._ImportTransportFunctionalWeights()

    def _ImportTransportFunctionalWeights(self):
        transport_functional_weights = [0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0]
        functional_weights_parameters = self.functional_settings["functional_weights"]["transport_functionals"]
        self.transport_functional_normalization_strategy = functional_weights_parameters["normalization"]["type"].GetString()
        if self.transport_functional_normalization_strategy == "custom":
            self.transport_functional_normalization_value = functional_weights_parameters["normalization"]["value"].GetDouble()
        else:
            self.transport_functional_normalization_strategy == "initial"
        transport_functional_weights[0] = functional_weights_parameters["outlet_transport_scalar"]["weight"].GetDouble()
        transport_functional_weights[1] = functional_weights_parameters["focus_region_transport_scalar"]["weight"].GetDouble()
        transport_functional_weights[2] = functional_weights_parameters["diffusion_transport"]["weight"].GetDouble()
        transport_functional_weights[3] = functional_weights_parameters["convection_transport"]["weight"].GetDouble()
        transport_functional_weights[4] = functional_weights_parameters["decay_transport"]["weight"].GetDouble()
        transport_functional_weights[5] = functional_weights_parameters["source_transport"]["weight"].GetDouble()
        transport_functional_weights[6] = functional_weights_parameters["decay_1st_order_transport"]["weight"].GetDouble()
        self.normalized_transport_functional_weights = self._NormalizeFunctionalWeights(np.asarray(transport_functional_weights))
        
    def _SetInitialPhysicsFunctionals(self):
        self._SetInitialTransportFunctionals()

    def _SetInitialTransportFunctionals(self):
        self.initial_transport_functional = np.dot(self.normalized_transport_functional_weights, self.initial_transport_functionals_values)
        if (abs(self.initial_transport_functional) < 1e-10):
            self.MpiPrint("[WARNING] Initial transport functional is zero")

    def _SetNormalizationPhysicsFunctionals(self):
        self._SetNormalizationTransportFunctionals()

    def _SetNormalizationTransportFunctionals(self):
        if self.transport_functional_normalization_strategy == "initial":
            self.transport_functional_normalization_value = self.initial_transport_functional
        else: # custom value, already defined
            pass

    def _RescaleTransportFunctionalWeightsByNormalizationValues(self):
        if (np.sum(np.abs(self.normalized_transport_functional_weights)) < 1e-10):
            transport_functional_weights = np.zeros(self.normalized_transport_functional_weights.size)
        else:
            transport_functional_weights  = self.normalized_transport_functional_weights.copy()
            if (self.transport_functional_normalization_strategy == "custom"):
                transport_functional_weights /= abs(self.transport_functional_normalization_value)
            else:
                if (abs(self.initial_transport_functional) > 1e-15):
                    transport_functional_weights /= abs(self.transport_functional_normalization_value)
        return transport_functional_weights
    
    def _RescaleFunctionalWeightsByNormalizationValues(self):
        transport_functional_weights = self._RescaleTransportFunctionalWeightsByNormalizationValues()
        return np.concatenate((np.zeros(self.n_functionals-self.n_transport_functionals), transport_functional_weights))
    
    def _PrintFunctionalWeightsPhysicsInfo(self):
        self.MpiPrint("--|" + self.topology_optimization_stage_str + "| INITIAL FUNCTIONAL: " + str(self.initial_transport_functional))
        self.MpiPrint("--|" + self.topology_optimization_stage_str + "| NORMALIZED FUNCTIONAL WEIGHTS: " + str(self.normalized_transport_functional_weights))

    def _EvaluateOptimizationPhysicsRequiredGradients(self):
        self._EvaluateTransportScalarGradient()

    def _EvaluateTransportScalarGradient(self, physics=True, adjoint=True):
        if (physics):
            self._ComputeScalarVariableNodalGradient(KratosMultiphysics.TEMPERATURE, KratosMultiphysics.TEMPERATURE_GRADIENT)
        if (adjoint):
            self._ComputeScalarVariableNodalGradient(KratosMultiphysics.TEMPERATURE_ADJ, KratosMultiphysics.TEMPERATURE_ADJ_GRADIENT)       

    def EvaluatePhysicsFunctionals(self, print_functional):
        self.EvaluateTransportFunctionals(print_functional)

    def EvaluateTransportFunctionals(self, print_functional):
        if (abs(self.normalized_transport_functional_weights[0]) > 1e-10):
            self._EvaluateOutletTransportScalarFunctional(print_functional)
        if (abs(self.normalized_transport_functional_weights[1]) > 1e-10):
            self._EvaluateFocusRegionTransportScalarFunctional(print_functional)
        if (abs(self.normalized_transport_functional_weights[2]) > 1e-10):
            self._EvaluateTransportScalarDiffusionFunctional(print_functional)
        if (abs(self.normalized_transport_functional_weights[3]) > 1e-10):
            self._EvaluateTransportScalarConvectionFunctional(print_functional)
        if (abs(self.normalized_transport_functional_weights[4]) > 1e-10):
            self._EvaluateTransportScalarDecayFunctional(print_functional)
        if (abs(self.normalized_transport_functional_weights[5]) > 1e-10):
            self._EvaluateTransportScalarSourceFunctional(print_functional)
        if (abs(self.normalized_transport_functional_weights[6]) > 1e-10):
            self._EvaluateTransportScalar1stOrderDecayFunctional(print_functional)

    def EvaluatePhysicsFunctionalInDeltaTime(self, time_step_id):
        self.EvaluateTransportFunctionalsInDeltaTime(time_step_id)

    def EvaluateTransportFunctionalsInDeltaTime(self, time_step_id):
        if (abs(self.normalized_transport_functional_weights[0]) > 1e-10):
            if time_step_id == 0:
                self.SetTargetOutletTransportScalar()
            self.outlet_transport_scalar_functionals_in_delta_time[time_step_id]          = self._EvaluateOutletTransportScalarFunctionalInDeltaTime()
        if (abs(self.normalized_transport_functional_weights[1]) > 1e-10):
            if time_step_id == 0:
                self.SetTargetFocusRegionTransportScalar()
            self.focus_region_transport_scalar_functionals_in_delta_time[time_step_id]    = self._EvaluateFocusRegionTransportScalarFunctionalInDeltaTime()
        if (abs(self.normalized_transport_functional_weights[2]) > 1e-10):
            self.transport_scalar_diffusion_functionals_in_delta_time[time_step_id]       = self._EvaluateTransportScalarDiffusionFunctionalInDeltaTime()
        if (abs(self.normalized_transport_functional_weights[3]) > 1e-10):
            self.transport_scalar_convection_functionals_in_delta_time[time_step_id]      = self._EvaluateTransportScalarConvectionFunctionalInDeltaTime()
        if (abs(self.normalized_transport_functional_weights[4]) > 1e-10):
            self.transport_scalar_decay_functionals_in_delta_time[time_step_id]           = self._EvaluateTransportScalarDecayFunctionalInDeltaTime()
        source_active = abs(self.normalized_transport_functional_weights[5]) > 1e-10
        linear_decay_active = abs(self.normalized_transport_functional_weights[6]) > 1e-10
        if source_active or linear_decay_active:
            # Both linear objectives contract their nodal coefficient with integral(N_i T_h).
            moments = self._ComputeTransportScalarMoments()
            if source_active:
                self.transport_scalar_source_functionals_in_delta_time[time_step_id] = (
                    self._EvaluateTransportScalarSourceFunctionalInDeltaTime(moments))
            if linear_decay_active:
                self.transport_scalar_1st_order_decay_functionals_in_delta_time[time_step_id] = (
                    self._EvaluateTransportScalar1stOrderDecayFunctionalInDeltaTime(moments))

    def _ConcatenatePhysicsFunctionals(self):
        self.functionals = np.concatenate((np.zeros(self.n_functionals-self.n_transport_functionals), self.transport_functionals))

    def EvaluatePhysicsFunctional(self):
        self._EvaluateTransportFunctional()
    
    def _EvaluateTransportFunctional(self):
        self.transport_functional = np.sum(self.weighted_functionals[self.n_fluid_functionals:self.n_functionals])

    def _EvaluateOutletTransportScalarFunctional(self, print_functional=False):
        """Integrate half the squared temperature error on the selected outlet."""
        self.transport_functionals[0] = np.dot(self.outlet_transport_scalar_functionals_in_delta_time, self.outlet_transport_scalar_functional_time_steps_integration_weights) / self.outlet_transport_scalar_functional_time_info["time_integral_normalization_factor"]
        if _CheckIsDistributed():
            self.transport_functionals[0] = self.MpiSumLocalValues(self.transport_functionals[0])
        if (self.first_iteration):
            self.initial_transport_functionals_values[0] = self.transport_functionals[0] 
        if (print_functional):
            self.MpiPrint("--|" + self.topology_optimization_stage_str + "| ---> Outlet Transport Scalar Functional (no weight): " + str(self.transport_functionals[0]))
        else:
            self.MpiPrint("--|" + self.topology_optimization_stage_str + "| ---> Outlet Transport Scalar Functional")

    def _GetTransportOutlet(self):
        outlet = self._GetTransportModelPart().GetSubModelPart(self.target_outlet_transport_scalar_model_part_name)
        if outlet.GetCommunicator().GlobalNumberOfConditions() == 0:
            raise RuntimeError("The transport outlet must contain boundary conditions.")
        return outlet

    def _EvaluateOutletTransportScalarFunctionalInDeltaTime(self):
        return KratosCD.TransportTopologyOptimizationSensitivityUtility.CalculateOutletFunctional(
            self._GetTransportOutlet(), self.target_outlet_transport_scalar)

    def _EvaluateFocusRegionTransportScalarFunctional(self, print_functional=False):
        """Time average of the squared temperature error over the focus region."""
        self.transport_functionals[1] = np.dot(self.focus_region_transport_scalar_functionals_in_delta_time, self.focus_region_transport_scalar_functional_time_steps_integration_weights) / self.focus_region_transport_scalar_functional_time_info["time_integral_normalization_factor"]
        if _CheckIsDistributed():
            self.transport_functionals[1] = self.MpiSumLocalValues(self.transport_functionals[1])
        if (self.first_iteration):
            self.initial_transport_functionals_values[1] = self.transport_functionals[1] 
        if (print_functional):
            self.MpiPrint("--|" + self.topology_optimization_stage_str + "| ---> Focus Region Concentration Functional (no weight): " + str(self.transport_functionals[1]))
        else:
            self.MpiPrint("--|" + self.topology_optimization_stage_str + "| ---> Focus Region Concentration Functional")

    def _EvaluateFocusRegionTransportScalarFunctionalInDeltaTime(self):
        self._UpdateOptimizationTransportScalarVariable()
        mp = self._focus_integration_model_part
        error = KratosCD.OPTIMIZATION_TEMPERATURE
        squared_error = self._ComputeNodalDotProduct(error, error, model_part=mp)
        # Use the areas assembled on the selected cells, including at the region boundary.
        areas = np.asarray(KratosMultiphysics.VariableUtils().GetValuesVector(
            self._GetLocalMeshNodes(mp), KratosMultiphysics.NODAL_AREA))
        return np.dot(areas * self._focus_node_weights, squared_error)

    def _EvaluateTransportScalarDiffusionFunctional(self, print_functional=False):
        """
        This method computes the Transport Scalar Diffusion functional: int_{\Omega}{D\\||grad(u)||^2}
        """
        self.transport_functionals[2] = np.dot(self.transport_scalar_diffusion_functionals_in_delta_time, self.transport_scalar_diffusion_functional_time_steps_integration_weights) / self.transport_scalar_diffusion_functional_time_info["time_integral_normalization_factor"]
        if _CheckIsDistributed():
            self.transport_functionals[2] = self.MpiSumLocalValues(self.transport_functionals[2])
        if (self.first_iteration):
            self.initial_transport_functionals_values[2] = self.transport_functionals[2]
        if (print_functional):
            self.MpiPrint("--|" + self.topology_optimization_stage_str + "| ---> Transport Scalar Diffusion Functional (no weight): " + str(self.transport_functionals[2]))
        else:
            self.MpiPrint("--|" + self.topology_optimization_stage_str + "| ---> Transport Scalar Diffusion Functional")

    def _EvaluateTransportScalarDiffusionFunctionalInDeltaTime(self):
        """
        This method computes the Transport Scalar Diffusion functional: int_{\Omega}{D\\||grad(u)||^2}
        """
        transport_scalar_gradient_norm_squared = self._ComputeNodalDotProductOfGradients(
            KratosMultiphysics.TEMPERATURE, KratosMultiphysics.TEMPERATURE)
        integrand = self.conductivity * transport_scalar_gradient_norm_squared
        transport_scalar_diffusion_functional_in_delta_time = np.dot(integrand, self.nodal_domain_sizes)
        return transport_scalar_diffusion_functional_in_delta_time

    def _EvaluateTransportScalarConvectionFunctional(self, print_functional=False):
        """
        This method computes the Transport Scalar Convection functional: int_{\Omega}{beta*T*dot(u,grad(T))}
        """
        self.transport_functionals[3] = np.dot(self.transport_scalar_convection_functionals_in_delta_time, self.transport_scalar_convection_functional_time_steps_integration_weights) / self.transport_scalar_convection_functional_time_info["time_integral_normalization_factor"]
        if _CheckIsDistributed():
            self.transport_functionals[3] = self.MpiSumLocalValues(self.transport_functionals[3])
        if (self.first_iteration):
            self.initial_transport_functionals_values[3] = self.transport_functionals[3]
        if (print_functional):
            self.MpiPrint("--|" + self.topology_optimization_stage_str + "| ---> Transport Scalar Convection Functional (no weight): " + str(self.transport_functionals[3]))
        else:
            self.MpiPrint("--|" + self.topology_optimization_stage_str + "| ---> Transport Scalar Convection Functional")

    def _ComputeTransportConvectionMoments(self):
        """Integrate N_i T_h (u_h . grad T_h) with the element quadrature."""
        mp = self._GetComputingModelPart()
        result = KratosCFD.DOT_PRODUCT
        KratosCFD.ComputeNodalScalarTimesVectorDotGradientProcess(
            mp, KratosMultiphysics.TEMPERATURE, KratosMultiphysics.VELOCITY,
            KratosMultiphysics.TEMPERATURE, result, KratosMultiphysics.NODAL_AREA).Execute()
        projection = np.asarray(KratosMultiphysics.VariableUtils().GetValuesVector(
            self._GetLocalMeshNodes(mp), result))
        return projection * self.nodal_domain_sizes

    def _EvaluateTransportScalarConvectionFunctionalInDeltaTime(self):
        return np.dot(self.convection_coefficient, self._ComputeTransportConvectionMoments())

    def _EvaluateTransportScalarDecayFunctional(self, print_functional=False):
        """
        This method computes the Transport Scalar Decay functional: int_{\Omega}{kT^2}
        """
        self.transport_functionals[4] = np.dot(self.transport_scalar_decay_functionals_in_delta_time, self.transport_scalar_decay_functional_time_steps_integration_weights) / self.transport_scalar_decay_functional_time_info["time_integral_normalization_factor"]
        if _CheckIsDistributed():
            self.transport_functionals[4] = self.MpiSumLocalValues(self.transport_functionals[4])
        if (self.first_iteration):
            self.initial_transport_functionals_values[4] = self.transport_functionals[4]
        if (print_functional):
            self.MpiPrint("--|" + self.topology_optimization_stage_str + "| ---> Transport Scalar Decay Functional (no weight): " + str(self.transport_functionals[4]))
        else:
            self.MpiPrint("--|" + self.topology_optimization_stage_str + "| ---> Transport Scalar Decay Functional")

    def _EvaluateTransportScalarDecayFunctionalInDeltaTime(self):
        """
        This method computes the Transport Scalar Decay functional: int_{\Omega}{kT^2}
        """
        transport_scalar_squared = self._ComputeNodalDotProduct(KratosMultiphysics.TEMPERATURE, KratosMultiphysics.TEMPERATURE)
        integrand = self.decay * transport_scalar_squared
        transport_scalar_decay_functional_in_delta_time = np.dot(integrand, self.nodal_domain_sizes)
        return transport_scalar_decay_functional_in_delta_time

    def _EvaluateTransportScalarSourceFunctional(self, print_functional=False):
        """
        This method computes the Transport Scalar Source functional: int_{\Omega}{-Q*T}
        """
        self.transport_functionals[5] = np.dot(self.transport_scalar_source_functionals_in_delta_time, self.transport_scalar_source_functional_time_steps_integration_weights) / self.transport_scalar_source_functional_time_info["time_integral_normalization_factor"]
        if _CheckIsDistributed():
            self.transport_functionals[5] = self.MpiSumLocalValues(self.transport_functionals[5])
        if (self.first_iteration):
            self.initial_transport_functionals_values[5] = self.transport_functionals[5]
        if (print_functional):
            self.MpiPrint("--|" + self.topology_optimization_stage_str + "| ---> Transport Scalar Source Functional (no weight): " + str(self.transport_functionals[5]))
        else:
            self.MpiPrint("--|" + self.topology_optimization_stage_str + "| ---> Transport Scalar Source Functional")

    def _ComputeTransportScalarMoments(self):
        return self.nodal_domain_sizes * self._ComputeNodalDotProduct(KratosMultiphysics.TEMPERATURE)

    def _EvaluateTransportScalarSourceFunctionalInDeltaTime(self, moments):
        source = np.asarray(KratosMultiphysics.VariableUtils().GetSolutionStepValuesVector(
            self._GetLocalMeshNodes(), KratosMultiphysics.HEAT_FLUX, 0))
        return -np.dot(source, moments)

    def _EvaluateTransportScalar1stOrderDecayFunctional(self, print_functional=False):
        """
        This method computes the Transport Scalar Decay functional: int_{\Omega}{kT}
        """
        self.transport_functionals[6] = np.dot(self.transport_scalar_1st_order_decay_functionals_in_delta_time, self.transport_scalar_1st_order_decay_functional_time_steps_integration_weights) / self.transport_scalar_1st_order_decay_functional_time_info["time_integral_normalization_factor"]
        if _CheckIsDistributed():
            self.transport_functionals[6] = self.MpiSumLocalValues(self.transport_functionals[6])
        if (self.first_iteration):
            self.initial_transport_functionals_values[6] = self.transport_functionals[6]
        if (print_functional):
            self.MpiPrint("--|" + self.topology_optimization_stage_str + "| ---> Transport Scalar 1st Order Decay Functional (no weight): " + str(self.transport_functionals[6]))
        else:
            self.MpiPrint("--|" + self.topology_optimization_stage_str + "| ---> Transport Scalar 1st Order Decay Functional")

    def _EvaluateTransportScalar1stOrderDecayFunctionalInDeltaTime(self, moments):
        return np.dot(self.decay, moments)

    def _InitializeFunctionalsInTime(self):
        self._InitializeTransportFunctionalsInTime()
    
    def _InitializeTransportFunctionalsInTime(self):
        self._InitializeOutletTransportScalarFunctionalInTime()
        self._InitializeFocusRegionTransportScalarFunctionalInTime()
        self._InitializeTransportScalarDiffusionFunctionalsInTime()
        self._InitializeTransportScalarConvectionFunctionalsInTime()
        self._InitializeTransportScalarDecayFunctionalsInTime()
        self._InitializeTransportScalarSourceFunctionalsInTime()
        self._InitializeTransportScalar1stOrderDecayFunctionalsInTime()

    def _InitializeOutletTransportScalarFunctionalInTime(self):
        self.outlet_transport_scalar_functionals_in_delta_time  = np.zeros(self.n_time_steps)
        self.outlet_transport_scalar_functional_time_steps_integration_weights, self.outlet_transport_scalar_functional_time_info = self._InitializeFunctionalTimeIntegrationWeights(functional_physics="transport_functionals", functional_name="outlet_transport_scalar")

    def _InitializeFocusRegionTransportScalarFunctionalInTime(self):
        self.focus_region_transport_scalar_functionals_in_delta_time  = np.zeros(self.n_time_steps)
        self.focus_region_transport_scalar_functional_time_steps_integration_weights, self.focus_region_transport_scalar_functional_time_info = self._InitializeFunctionalTimeIntegrationWeights(functional_physics="transport_functionals", functional_name="focus_region_transport_scalar")

    def _InitializeTransportScalarDiffusionFunctionalsInTime(self):
        self.transport_scalar_diffusion_functionals_in_delta_time  = np.zeros(self.n_time_steps)
        self.transport_scalar_diffusion_functional_time_steps_integration_weights, self.transport_scalar_diffusion_functional_time_info = self._InitializeFunctionalTimeIntegrationWeights(functional_physics="transport_functionals", functional_name="diffusion_transport")

    def _InitializeTransportScalarConvectionFunctionalsInTime(self):
        self.transport_scalar_convection_functionals_in_delta_time  = np.zeros(self.n_time_steps)
        self.transport_scalar_convection_functional_time_steps_integration_weights, self.transport_scalar_convection_functional_time_info = self._InitializeFunctionalTimeIntegrationWeights(functional_physics="transport_functionals", functional_name="convection_transport")

    def _InitializeTransportScalarDecayFunctionalsInTime(self):
        self.transport_scalar_decay_functionals_in_delta_time  = np.zeros(self.n_time_steps)
        self.transport_scalar_decay_functional_time_steps_integration_weights, self.transport_scalar_decay_functional_time_info = self._InitializeFunctionalTimeIntegrationWeights(functional_physics="transport_functionals", functional_name="decay_transport")

    def _InitializeTransportScalarSourceFunctionalsInTime(self):
        self.transport_scalar_source_functionals_in_delta_time  = np.zeros(self.n_time_steps)
        self.transport_scalar_source_functional_time_steps_integration_weights, self.transport_scalar_source_functional_time_info = self._InitializeFunctionalTimeIntegrationWeights(functional_physics="transport_functionals", functional_name="source_transport")

    def _InitializeTransportScalar1stOrderDecayFunctionalsInTime(self):
        self.transport_scalar_1st_order_decay_functionals_in_delta_time  = np.zeros(self.n_time_steps)
        self.transport_scalar_1st_order_decay_functional_time_steps_integration_weights, self.transport_scalar_1st_order_decay_functional_time_info = self._InitializeFunctionalTimeIntegrationWeights(functional_physics="transport_functionals", functional_name="decay_1st_order_transport")

    def SetTargetOutletTransportScalar(self):
        functional_settings = self.functional_settings["functional_weights"]["transport_functionals"]["outlet_transport_scalar"]
        self.target_outlet_transport_scalar_model_part_name = functional_settings["outlet_model_part"].GetString()
        self.target_outlet_transport_scalar = functional_settings["target_value"].GetDouble()

    def SetTargetFocusRegionTransportScalar(self):
        settings = self.functional_settings["functional_weights"]["transport_functionals"]["focus_region_transport_scalar"]
        self.target_focus_region_transport_scalar_model_part_name = settings["focus_region_model_part"].GetString()
        self.target_focus_region_transport_scalar = settings["target_value"].GetDouble()
        mp = self._GetTransportModelPart()
        focus = self._GetSubModelPart(mp, self.target_focus_region_transport_scalar_model_part_name)
        if focus is None:
            focus = self._GetSubModelPart(mp, self.optimization_domain_name)
        if focus is None:
            focus = mp

        # A cell region is integrated on its own elements. With a node-only
        # selection, interpolate its indicator on the complete transport mesh.
        has_cells = focus.GetCommunicator().GlobalNumberOfElements() > 0
        self._focus_integration_model_part = focus if has_cells else mp
        utils = KratosMultiphysics.VariableUtils()
        weight = KratosCD.TRANSPORT_FOCUS_WEIGHT
        utils.SetNonHistoricalVariable(weight, 0.0 if has_cells else 1.0, mp.Elements)
        utils.SetNonHistoricalVariable(weight, 1.0 if has_cells else 0.0, mp.Nodes)
        if has_cells:
            utils.SetNonHistoricalVariable(weight, 1.0, focus.Elements)
        else:
            utils.SetNonHistoricalVariable(weight, 1.0, focus.Nodes)
            mp.GetCommunicator().SynchronizeNonHistoricalVariable(weight)
        nodes = self._GetLocalMeshNodes(self._focus_integration_model_part)
        self._focus_node_weights = np.asarray(utils.GetValuesVector(nodes, weight)).copy()
        # if self.symmetry_enabled:
        #     indices = [self.nodes_ids_global_to_local_partition_dictionary[node.Id] for node in nodes]
        #     self._focus_node_weights[np.isin(indices, self.symmetry_nodes_mask)] *= 2.0

    def _ComputeFunctionalDerivativesFunctionalContribution(self, istep):
        return self._ComputeFunctionalDerivativesTransportFunctionalContribution(istep)

    def _ComputeFunctionalDerivativesPhysicsContribution(self, istep):
        return self._ComputeFunctionalDerivativesTransportPhysicsContribution(istep)

    def _ComputeFunctionalDerivativesTransportFunctionalContribution(self, istep):
        transport_functional_derivatives = np.zeros(self.n_nodes)
        weights = self.functional_derivative_weights
        if weights[5] != 0.0:
            transport_functional_derivatives += weights[5] * self._ComputeFunctionalDerivativesDiffusionFunctionalContribution(istep)
        if weights[6] != 0.0:
            transport_functional_derivatives += weights[6] * self._ComputeFunctionalDerivativesConvectionFunctionalContribution(istep)
        if weights[7] != 0.0:
            transport_functional_derivatives += weights[7] * self._ComputeFunctionalDerivativesDecayFunctionalContribution(istep)
        if weights[8] != 0.0 or weights[9] != 0.0:
            moments = self._ComputeTransportScalarMoments()
            if weights[8] != 0.0:
                transport_functional_derivatives += weights[8] * self._ComputeFunctionalDerivativesSourceFunctionalContribution(istep, moments)
            if weights[9] != 0.0:
                transport_functional_derivatives += weights[9] * self._ComputeFunctionalDerivatives1stOrderDecayFunctionalContribution(istep, moments)
        return transport_functional_derivatives

    def _ComputeFunctionalDerivativesDiffusionFunctionalContribution(self, istep):
        transport_scalar_gradient_norm_squared = self._ComputeNodalDotProductOfGradients(
            KratosMultiphysics.TEMPERATURE, KratosMultiphysics.TEMPERATURE)
        time_weight = (self.transport_scalar_diffusion_functional_time_steps_integration_weights[istep] /
                       self.transport_scalar_diffusion_functional_time_info["time_integral_normalization_factor"])
        return time_weight * self.conductivity_derivative_wrt_design_base * transport_scalar_gradient_norm_squared * self.nodal_domain_sizes

    def _ComputeFunctionalDerivativesConvectionFunctionalContribution(self, istep):
        time_weight = (self.transport_scalar_convection_functional_time_steps_integration_weights[istep] /
                       self.transport_scalar_convection_functional_time_info["time_integral_normalization_factor"])
        return time_weight * self.convection_coefficient_derivative_wrt_design_base * self._ComputeTransportConvectionMoments()

    def _ComputeFunctionalDerivativesDecayFunctionalContribution(self, istep):
        transport_scalar_squared = self._ComputeNodalDotProduct(KratosMultiphysics.TEMPERATURE, KratosMultiphysics.TEMPERATURE)
        time_weight = (self.transport_scalar_decay_functional_time_steps_integration_weights[istep] /
                       self.transport_scalar_decay_functional_time_info["time_integral_normalization_factor"])
        return time_weight * self.decay_derivative_wrt_design_base * transport_scalar_squared * self.nodal_domain_sizes

    def _ComputeFunctionalDerivativesSourceFunctionalContribution(self, istep, moments):
        time_weight = (self.transport_scalar_source_functional_time_steps_integration_weights[istep] /
                       self.transport_scalar_source_functional_time_info["time_integral_normalization_factor"])
        # The source functional is defined with a negative sign.
        return -time_weight * self.transport_source_derivative_wrt_design_base * moments

    def _ComputeFunctionalDerivatives1stOrderDecayFunctionalContribution(self, istep, moments):
        time_weight = (self.transport_scalar_1st_order_decay_functional_time_steps_integration_weights[istep] /
                       self.transport_scalar_1st_order_decay_functional_time_info["time_integral_normalization_factor"])
        return time_weight * self.decay_derivative_wrt_design_base * moments

    def _ComputeFunctionalDerivativesTransportPhysicsContribution(self, istep):
        if self.IsUnsteadySolution():
            self._SetTransportHistory(istep, adjoint=False)
        # Columns are integrated derivatives of Galerkin + ASGS with respect
        # to nodal conductivity, decay, convection coefficient and source.
        partials = np.asarray(KratosCD.TransportTopologyOptimizationSensitivityUtility.CalculateDesignPartials(
            self._GetTransportModelPart()))
        derivative = (partials[:, 0] * self.conductivity_derivative_wrt_design_base
                    + partials[:, 1] * self.decay_derivative_wrt_design_base
                    + partials[:, 2] * self.convection_coefficient_derivative_wrt_design_base
                    + partials[:, 3] * self.transport_source_derivative_wrt_design_base)
        # if self.symmetry_enabled:
        #     derivative[self.symmetry_nodes_mask] *= 2.0
        return derivative * (self.time_steps_integration_weights[istep] / self.time_integral_normalization_factor)

    def _UpdateRelevantPhysicsVariables(self):
        self._UpdateRelevantTransportPhysicsVariables()
    
    def _UpdateRelevantTransportPhysicsVariables(self):
        pass

    def _UpdateRelevantAdjointVariables(self):
        self._UpdateRelevantTransportAdjointVariables()
    
    def _UpdateRelevantTransportAdjointVariables(self):
        if abs(self.functional_weights[4]) > 1e-10 and not self.IsUnsteadySolution():
            self._UpdateOptimizationTransportScalarVariable(self.transport_scalar_solutions[0])

    def _UpdateOptimizationTransportScalarVariable(self, temperatures=None):
        if temperatures is None:
            temperatures = np.asarray(KratosMultiphysics.VariableUtils().GetSolutionStepValuesVector(
                self._GetLocalMeshNodes(), KratosMultiphysics.TEMPERATURE, 0))
        # Interpolate the error independently of the integration region.
        self._SetAndSynchronizeTimeSolutionStepVariable(
            KratosCD.OPTIMIZATION_TEMPERATURE, temperatures - self.target_focus_region_transport_scalar)

    def _CheckMaterialProperties(self, check = False):
        if (check):
            self.MpiPrint("--|CHECK| Check Physics Properties")
            self._GetSolver()._CheckMaterialProperties()

    def _InitializePhysicsParameters(self):
        self._InitializeTransportPhysicsParameters()

    def _InitializeTransportPhysicsParameters(self):
        self._InitializeConductivity()
        self._InitializeDecay()
        self._InitializeConvectionCoefficient()
        self._InitializeTransportSource()

    def _InitializeConductivity(self):
        self.MpiPrint("--|" + self.topology_optimization_stage_str + "| INITIALIZE CONDUCTIVITY")
        self.conductivity_parameters = self.physics_parameters_settings["conductivity"] 
        self._ResetConductivity()
        self._UpdateConductivityVariable()

    def _InitializeDecay(self):
        self.MpiPrint("--|" + self.topology_optimization_stage_str + "| INITIALIZE DECAY")
        self.decay_parameters = self.physics_parameters_settings["decay"] 
        self._ResetDecay()
        self._UpdateDecayVariable()

    def _InitializeConvectionCoefficient(self):
        self.MpiPrint("--|" + self.topology_optimization_stage_str + "| INITIALIZE CONVECTION COEFFICIENT")
        self.convection_coefficient_parameters = self.physics_parameters_settings["convection_coefficient"] 
        self._ResetConvectionCoefficient()
        self._UpdateConvectionCoefficientVariable()

    def _InitializeTransportSource(self):
        self.MpiPrint("--|" + self.topology_optimization_stage_str + "| INITIALIZE TRANSPORT SOURCE")
        self.transport_source_parameters = self.physics_parameters_settings["transport_source"] 
        self._ResetTransportSource()
        self._UpdateTransportSourceVariable()

    def _ResetPhysicsParameters(self):
        self._ResetTransportPhysicsParameters()

    def _ResetTransportPhysicsParameters(self):
        self._ResetConductivity()
        self._ResetDecay()
        self._ResetConvectionCoefficient()
        self._ResetTransportSource()

    def _ResetConductivity(self):
        self.conductivity = np.zeros(self.n_nodes)
        self.conductivity_derivative_wrt_design_base = np.zeros(self.n_nodes)

    def _ResetDecay(self):
        self.decay = np.zeros(self.n_nodes)
        self.decay_derivative_wrt_design = np.zeros(self.n_nodes)

    def _ResetConvectionCoefficient(self):
        self.convection_coefficient = np.zeros(self.n_nodes)
        self.convection_coefficient_derivative_wrt_design = np.zeros(self.n_nodes)

    def _ResetTransportSource(self):
        self.transport_source = np.zeros(self.n_nodes)
        self.transport_source_derivative_wrt_design = np.zeros(self.n_nodes)

    def _UpdatePhysicsParametersVariables(self):
        self._UpdateTransportPhysicsParametersVariables()

    def _UpdateTransportPhysicsParametersVariables(self):
        self._UpdateConductivityVariable()
        self._UpdateDecayVariable()
        self._UpdateConvectionCoefficientVariable()
        self._UpdateTransportSourceVariable()

    def _UpdateConductivityVariable(self):
        self._GetSolver()._UpdateConductivityVariable(self.conductivity)

    def _UpdateDecayVariable(self):
        self._GetSolver()._UpdateDecayVariable(self.decay)

    def _UpdateConvectionCoefficientVariable(self):
        self._GetSolver()._UpdateConvectionCoefficientVariable(self.convection_coefficient)

    def _UpdateTransportSourceVariable(self):
        self._GetSolver()._UpdateTransportSourceVariable(self.transport_source)

    def _UpdatePhysicsParameters(self):
        self._UpdateTransportPhysicsParameters()

    def _UpdateTransportPhysicsParameters(self):
        self._UpdateConductivity()
        self._UpdateDecay()
        self._UpdateConvectionCoefficient()
        self._UpdateTransportSource()

    def _UpdateConductivity(self):
        """
        This method handles the conductivity update.
        """
        self.MpiPrint("--|" + self.topology_optimization_stage_str + "| UPDATE CONDUCTIVITY")
        self.conductivity, self.conductivity_derivative_wrt_design_base = self._ComputeConductivity(self.design_parameter)
        self._UpdateConductivityVariable()

    def _UpdateDecay(self):
        """
        This method handles the decay update.
        """
        self.MpiPrint("--|" + self.topology_optimization_stage_str + "| UPDATE DECAY")
        self.decay, self.decay_derivative_wrt_design_base = self._ComputeDecay(self.design_parameter)
        self._UpdateDecayVariable()

    def _UpdateConvectionCoefficient(self):
        """
        This method handles the convection coefficient update.
        """
        self.MpiPrint("--|" + self.topology_optimization_stage_str + "| UPDATE CONVECTION COEFFICIENT")
        self.convection_coefficient, self.convection_coefficient_derivative_wrt_design_base = self._ComputeConvectionCoefficient(self.design_parameter)
        self._UpdateConvectionCoefficientVariable()

    def _UpdateTransportSource(self):
        """
        Update the transport source and its design derivative.
        """
        self.MpiPrint("--|" + self.topology_optimization_stage_str + "| UPDATE TRANSPORT SOURCE")
        self.transport_source, self.transport_source_derivative_wrt_design_base = self._ComputeTransportSource(self.design_parameter)
        self._UpdateTransportSourceVariable()
        if self.IsUnsteadySolution() and self.IsMpiParallelism():
            # CloneTimeStep copies the initial source into the theta history on ghost nodes too.
            self._GetMainModelPart().GetCommunicator().SynchronizeVariable(KratosMultiphysics.HEAT_FLUX)
    
    def _ComputeConductivity(self, design_parameter):
        return self._ComputePhysicsParameter(self.conductivity_parameters, design_parameter)
    
    def _ComputeDecay(self, design_parameter):
        return self._ComputePhysicsParameter(self.decay_parameters, design_parameter)
    
    def _ComputeConvectionCoefficient(self, design_parameter):
        return self._ComputePhysicsParameter(self.convection_coefficient_parameters, design_parameter)
    
    def _ComputeTransportSource(self, design_parameter):
        return self._ComputePhysicsParameter(self.transport_source_parameters, design_parameter)

    def _GetTransportModelPart(self):
        return self._GetMainModelPart()
    
    def _GetConductivity(self):
        """
        Returns the conductivity of the transport from the main model part.
        The method accesses the first element in the local mesh and retrieves the value
        of `CONDUCTIVITY` from its properties, assuming a uniform conductivity across
        all elements.
        """
        for elem in self._GetMainModelPart().GetCommunicator().LocalMesh().Elements:
            conductivity = elem.Properties.GetValue(KratosMultiphysics.CONDUCTIVITY)
            break
        return conductivity

    def GetDefaultPhysicsParametersSettings(self):
        ##settings string in json format
        default_physics_parameters_settings = KratosMultiphysics.Parameters("""
        {
            "conductivity": [{
                "interpolation_method": "polynomial",
                "value_void"        : 1e-4,
                "value_full"        : 1e-4,
                "interpolation_slope": {
                    "initial_slope": 1.0,
                    "final_slope"  : 10.0,
                    "iterations"   : [2,50]
                },
                "domain": "all"
            }],
            "decay": [{
                "interpolation_method": "polynomial",
                "value_void"        : 0.0,
                "value_full"        : 0.0,
                "interpolation_slope": {
                    "initial_slope": 1.0,
                    "final_slope"  : 10.0,
                    "iterations"   : [2,50]
                },
                "domain": "all"
            }],
            "convection_coefficient": [{
                "interpolation_method": "polynomial",
                "value_void"        : 1.0,
                "value_full"        : 1.0,
                "interpolation_slope": {
                    "initial_slope": 1.0,
                    "final_slope"  : 10.0,
                    "iterations"   : [2,50]
                },
                "domain": "all"
            }],
            "transport_source": [{
                "interpolation_method": "polynomial",
                "value_void"        : 0.0,
                "value_full"        : 0.0,
                "interpolation_slope": {
                    "initial_slope": 1.0,
                    "final_slope"  : 10.0,
                    "iterations"   : [2,50]
                },
                "domain": "all"
            }]
        }""")
        default_physics_parameters_settings.AddMissingParameters(super().GetDefaultPhysicsParametersSettings())
        return default_physics_parameters_settings
    
    def GetDefaultOptimizationSettings(self):
        # Keep the fluid time intervals, normalization and derivative settings.
        settings = super().GetDefaultOptimizationSettings()
        weights = settings["optimization_problem_settings"]["functional_settings"]["functional_weights"]
        transport = weights["transport_functionals"]
        for old, new in (("conductivity_transfer", "diffusion_transport"),
                         ("convection_transfer", "convection_transport"),
                         ("decay_transfer", "decay_transport"),
                         ("source_transfer", "source_transport")):
            transport.AddValue(new, transport[old].Clone())
            transport.RemoveValue(old)
        transport["diffusion_transport"]["weight"].SetDouble(0.0)
        return settings

    def _GetTimeSolutionStepPhysicsVariables(self, for_derivatives=False):
        variables = self._GetTimeSolutionStepTransportVariables(for_derivatives)
        if for_derivatives:
            variables.append((KratosMultiphysics.VELOCITY, self.velocity_solutions))
        return variables

    def _GetTimeSolutionStepTransportVariables(self, for_derivatives):
        variables = [(KratosMultiphysics.TEMPERATURE, self.transport_scalar_solutions),
                     (KratosMultiphysics.TEMPERATURE_ADJ, self.adjoint_transport_scalar_solutions)]
        if not for_derivatives:
            variables.extend([(KratosMultiphysics.TEMPERATURE_GRADIENT, self.transport_scalar_gradient_solutions),
                              (KratosMultiphysics.TEMPERATURE_ADJ_GRADIENT, self.adjoint_transport_scalar_gradient_solutions)])
        return variables
    
    def _SynchronizePhysicsParametersVariables(self):
        self._SynchronizeTransportPhysicsParametersVariables()
    
    def _SynchronizeTransportPhysicsParametersVariables(self):
        self._GetMainModelPart().GetCommunicator().SynchronizeNonHistoricalVariable(KratosMultiphysics.CONDUCTIVITY)
        self._GetMainModelPart().GetCommunicator().SynchronizeNonHistoricalVariable(KratosCD.DECAY)
        self._GetMainModelPart().GetCommunicator().SynchronizeNonHistoricalVariable(KratosMultiphysics.CONVECTION_COEFFICIENT)
        self._GetMainModelPart().GetCommunicator().SynchronizeVariable(KratosMultiphysics.HEAT_FLUX)

    def _SolveFluidPhysics(self):
        return False
    
    def _SolveTransportPhysics(self):
        return True


    
    

    


