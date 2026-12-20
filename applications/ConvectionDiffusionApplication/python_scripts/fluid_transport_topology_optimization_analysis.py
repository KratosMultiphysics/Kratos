from sys import argv

import numpy as np #import the numpy library
import scipy as sp #import the scipy library
from scipy.spatial import KDTree
from scipy.sparse import dok_matrix, lil_matrix
import mmapy as MMA # import the MMA subroutines python library: https://github.com/arjendeetman/GCMMA-MMA-Python
import time

import KratosMultiphysics as KratosMultiphysics
from KratosMultiphysics.kratos_utilities import IssueDeprecationWarning
# Import applications
import KratosMultiphysics.FluidDynamicsApplication as KratosCFD
import KratosMultiphysics.ConvectionDiffusionApplication as KratosCD
import KratosMultiphysics.MeshingApplication as KratosMMG

from KratosMultiphysics.FluidDynamicsApplication.fluid_dynamics_analysis import FluidDynamicsAnalysis
from KratosMultiphysics.ConvectionDiffusionApplication.convection_diffusion_analysis import ConvectionDiffusionAnalysis
from KratosMultiphysics.FluidDynamicsApplication.fluid_topology_optimization_analysis import FluidTopologyOptimizationAnalysis
from KratosMultiphysics.ConvectionDiffusionApplication.transport_topology_optimization_analysis import TransportTopologyOptimizationAnalysis
from KratosMultiphysics.analysis_stage import AnalysisStage
from KratosMultiphysics.FluidDynamicsApplication import fluid_topology_optimization_solver
from KratosMultiphysics.ConvectionDiffusionApplication import transport_topology_optimization_solver
from KratosMultiphysics.ConvectionDiffusionApplication import fluid_transport_topology_optimization_solver
from KratosMultiphysics.FluidDynamicsApplication import trilinos_fluid_topology_optimization_solver
from KratosMultiphysics.ConvectionDiffusionApplication import trilinos_transport_topology_optimization_solver
from KratosMultiphysics.ConvectionDiffusionApplication import trilinos_fluid_transport_topology_optimization_solver

# MPI utilities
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

from KratosMultiphysics import DataCommunicator

class FluidTransportTopologyOptimizationAnalysis(TransportTopologyOptimizationAnalysis):
    def __init__(self,model,parameters):
        super().__init__(model,parameters) 

    def _SetTopologyOptimizationName(self):
        self.topology_optimization_name = "FLUID-TRANSPORT"

    def _CreateTopologyOptimizationSolvers(self):
        """
        This method creates the NS and ADJ_NS solvers
        """
        if self.IsMpiParallelism():
            self.physics_solver = trilinos_fluid_transport_topology_optimization_solver.CreateSolver(self.model, self.project_parameters)
            self.adjoint_solver = trilinos_fluid_transport_topology_optimization_solver.CreateSolver(self.model, self.project_parameters_adjoint, isAdjointSolver=True)
        else:
            self.physics_solver = fluid_transport_topology_optimization_solver.CreateSolver(self.model, self.project_parameters)
            self.adjoint_solver = fluid_transport_topology_optimization_solver.CreateSolver(self.model, self.project_parameters_adjoint, isAdjointSolver=True)

    def _CreateSolver(self, isAdjointSolver = False):
        """
        This method creates a solver
        isAdjointSolver == False --> physics_solver
        isAdjointSolver == True  --> adjoint_solver
        """
        if self.IsMpiParallelism():
            return trilinos_fluid_transport_topology_optimization_solver.CreateSolver(self.model, self.project_parameters_adjoint if isAdjointSolver else self.project_parameters, isAdjointSolver)
        else:
            return fluid_transport_topology_optimization_solver.CreateSolver(self.model, self.project_parameters_adjoint if isAdjointSolver else self.project_parameters, isAdjointSolver)
    
    def _InitializeTopologyOptimizationProblem(self):
        super()._InitializeTopologyOptimizationProblem()        
        
    def _GetPhysicsMainModelPartsList(self):
        return [self._GetFluidSolver().main_model_part, self._GetTransportSolver().main_model_part]

    def PrintAnalysisStagePhysicsStepProgressInformation(self):
        self._PrintAnalysisStageFluidStepProgressInformation()
        self._PrintAnalysisStageTransportStepProgressInformation()

    def _PrintPhysicsFunctionals(self):
        self._PrintFluidFunctionals()
        self._PrintTransportFunctionals()
        
    def _InitializeFunctionalWeights(self):
        "This method assumes that the '_ImportFunctionalWeights()' has already been called"
        if (self.functional_weights_imported):
            # get number of functionals
            self.n_fluid_functionals = len(self.normalized_fluid_functional_weights)
            self.n_transport_functionals = len(self.normalized_transport_functional_weights)
            self.n_functionals = self.n_fluid_functionals + self.n_transport_functionals
            # initialize initial functionals vector container
            self.initial_fluid_functionals_values = np.zeros(self.n_fluid_functionals)
            self.initial_transport_functionals_values = np.zeros(self.n_transport_functionals)
            self.initial_functionals_values = np.zeros(self.n_functionals)
            # initialize functionals vector container
            self.fluid_functionals = np.zeros(self.n_fluid_functionals)
            self.transport_functionals = np.zeros(self.n_transport_functionals)
            self.functionals = np.zeros(self.n_functionals)
            self.EvaluateFunctionals(print_functional=False)
            self._SetInitialFunctionals()
            self._SetNormalizationFunctionals()
            self._CreateFunctionalWeights()
        else:
            info_msg = "Calling '_InitializeFunctionalWeights' method before '_ImportFunctionalWeights()'"
            raise RuntimeError("FluidTopologyOptimizationAnalysis: " + info_msg)

    def _ImportFunctionalWeights(self):
        self._ImportCouplingFunctionalWeights()
        super()._ImportFunctionalWeights()

    def ImportPhysicsFunctionalWeights(self):
        self._ImportFluidFunctionalWeights()
        self._ImportTransportFunctionalWeights()

    def _ImportCouplingFunctionalWeights(self):
        coupling_weights = [0.0, 0.0]
        functional_weights_parameters = self.functional_settings["functional_weights"]["coupling"]
        coupling_weights[0] = functional_weights_parameters["fluid"].GetDouble()
        coupling_weights[1] = functional_weights_parameters["transport"].GetDouble()
        self.normalized_coupling_functional_weights = self._NormalizeFunctionalWeights(np.asarray(coupling_weights))
        self.physics_derivatives_weights_type = functional_weights_parameters["derivatives_weights_type"].GetString().lower()
        if self.physics_derivatives_weights_type == "log-like":
            raise NotImplementedError(
                "Log-like coupling normalization is not supported. "
                "Set functional_weights.coupling.derivatives_weights_type to 'constant'."
            )
        self.physics_derivatives_weights_type = "constant"

    def _SetInitialFunctionals(self):
        super()._SetInitialFunctionals()
        self._SetInitialCouplingFunctionals()

    def _SetInitialPhysicsFunctionals(self):
        self._SetInitialFluidFunctionals()
        self._SetInitialTransportFunctionals()

    def _SetInitialCouplingFunctionals(self):
        self.initial_coupling_functionals = np.asarray([self.initial_fluid_functional, self.initial_transport_functional])
        self.initial_coupling_functionals_abs_value = np.abs(self.initial_coupling_functionals)

    def _SetNormalizationPhysicsFunctionals(self):
        self._SetNormalizationFluidFunctionals()
        self._SetNormalizationTransportFunctionals()
    
    def _RescaleFunctionalWeightsByNormalizationValues(self):
        fluid_functional_weights = self._RescaleFluidFunctionalWeightsByNormalizationValues()
        transport_functional_weights = self._RescaleTransportFunctionalWeightsByNormalizationValues()
        return np.concatenate((fluid_functional_weights, transport_functional_weights))
    
    def _RescaleFluidFunctionalWeightsByNormalizationValues(self):
        if (np.abs(self.normalized_coupling_functional_weights[0]) < 1e-10):
            fluid_functional_weights = np.zeros(self.normalized_fluid_functional_weights.size)
        else:
            fluid_functional_weights = self.normalized_coupling_functional_weights[0] * super()._RescaleFluidFunctionalWeightsByNormalizationValues()
        return fluid_functional_weights
    
    def _RescaleTransportFunctionalWeightsByNormalizationValues(self):
        if (np.abs(self.normalized_coupling_functional_weights[1]) < 1e-10):
            transport_functional_weights = np.zeros(self.normalized_transport_functional_weights.size)
        else:
            transport_functional_weights = self.normalized_coupling_functional_weights[1] * super()._RescaleTransportFunctionalWeightsByNormalizationValues()
        return transport_functional_weights

    def _PrintFunctionalWeightsPhysicsInfo(self):
        self.MpiPrint("--|" + self.topology_optimization_stage_str + "| INITIAL FLUID FUNCTIONAL: " + str(self.initial_fluid_functional))
        self.MpiPrint("--|" + self.topology_optimization_stage_str + "| INITIAL TRANSPORT FUNCTIONAL: " + str(self.initial_transport_functional))
        self.MpiPrint("--|" + self.topology_optimization_stage_str + "| NORMALIZED FLUID FUNCTIONAL WEIGHTS: " + str(self.normalized_fluid_functional_weights))
        self.MpiPrint("--|" + self.topology_optimization_stage_str + "| NORMALIZED TRANSPORT FUNCTIONAL WEIGHTS: " + str(self.normalized_transport_functional_weights))

    def _EvaluateOptimizationPhysicsRequiredGradients(self):
        self._EvaluateVelocityGradient()
        self._EvaluateTransportScalarGradient()

    def EvaluatePhysicsFunctionals(self, print_functional):
        self.EvaluateFluidFunctionals(print_functional)
        self.EvaluateTransportFunctionals(print_functional)

    def _ConcatenatePhysicsFunctionals(self):
        self.functionals = np.concatenate((self.fluid_functionals, self.transport_functionals))

    def EvaluatePhysicsFunctional(self):
        self._EvaluateFluidFunctional()
        self._EvaluateTransportFunctional()

    def EvaluateTotalFunctional(self):
        super().EvaluateTotalFunctional()
        if self.physics_derivatives_weights_type == "log-like":
            # The existing 1/J_i scaling differentiates log|J_i|. Use the same
            # floor for the reported value and the derivative near zero.
            self.functional = 0.0
            self.functional_derivative_weights = self.functional_weights.copy()
            for group, value in ((slice(0, self.n_fluid_functionals), self.fluid_functional),
                                 (slice(self.n_fluid_functionals, None), self.transport_functional)):
                weights = self.functional_derivative_weights[group]
                if not np.any(weights):
                    continue
                self.functional += np.log(max(abs(value), 1e-10))
                if abs(value) > 1e-10:
                    weights /= value
                else:
                    weights.fill(0.0)
            if self.first_iteration:
                self.initial_functional = self.functional

    def _ComputeFunctionalDerivativesFunctionalContribution(self, istep):
        fluid_contribution = self._ComputeFunctionalDerivativesFluidFunctionalContribution(istep)
        transport_contribution = self._ComputeFunctionalDerivativesTransportFunctionalContribution(istep)
        return (fluid_contribution + transport_contribution)

    def _ComputeFunctionalDerivativesPhysicsContribution(self, istep):
        fluid_contribution = self._ComputeFunctionalDerivativesFluidPhysicsContribution(istep)
        transport_contribution = self._ComputeFunctionalDerivativesTransportPhysicsContribution(istep)
        return (fluid_contribution + transport_contribution)

    def _GetFluidSolver(self):
        if (not self.IsAdjointStage()):
            return self._GetPhysicsSolver()._GetFluidSolver()
        else:
            return self._GetAdjointSolver()._GetFluidSolver()
    
    def _GetTransportSolver(self):
        if (not self.IsAdjointStage()):
            return self._GetPhysicsSolver()._GetTransportSolver()
        else:
            return self._GetAdjointSolver()._GetTransportSolver()
        
    def _GetFluidModelPart(self):
        return self._GetFluidSolver().GetMainModelPart()

    def _GetTransportModelPart(self):
        return self._GetTransportSolver().GetMainModelPart()

    def _CheckMaterialProperties(self, check = False):
        if (check):
            self.MpiPrint("--|CHECK| Check Physics Properties")
            self._GetSolver()._CheckMaterialProperties()

    def InitializeAnalysisTimeSettings(self):
        self.InitializeCoupledAnalysisTimeStepsSettings()
        super().InitializeAnalysisTimeSettings()

    def InitializeCoupledAnalysisTimeStepsSettings(self):
        pass

    def _InitializePhysicsParameters(self):
        self._InitializeFluidPhysicsParameters()
        self._InitializeTransportPhysicsParameters()

    def _ResetPhysicsParameters(self):
        self._ResetFluidPhysicsParameters()
        self._ResetTransportPhysicsParameters()

    def _UpdatePhysicsParametersVariables(self):
        self._UpdateFluidPhysicsParametersVariables()
        self._UpdateTransportPhysicsParametersVariables()

    def _UpdatePhysicsParameters(self):
        self._UpdateFluidPhysicsParameters()
        self._UpdateTransportPhysicsParameters()

    def _UpdateRelevantPhysicsVariables(self):
        self._UpdateRelevantFluidPhysicsVariables()
        self._UpdateRelevantTransportPhysicsVariables()

    def _UpdateRelevantAdjointVariables(self):
        if self.physics_derivatives_weights_type == "log-like" and not self.first_iteration:
            # Refresh denominators from this primal solve before the backward loop.
            self.EvaluateFunctionals(print_functional=False)
            self.EvaluateTotalFunctional()
        self._UpdateRelevantFluidAdjointVariables()
        self._UpdateRelevantTransportAdjointVariables()

    def _InitializeFunctionalsInTime(self):
        self._InitializeFluidFunctionalsInTime()
        self._InitializeTransportFunctionalsInTime()

    def _SynchronizePhysicsParametersVariables(self):
        self._SynchronizeFluidPhysicsParametersVariables()
        self._SynchronizeTransportPhysicsParametersVariables()

    def EvaluatePhysicsFunctionalInDeltaTime(self, time_step_id):
        self.EvaluateFluidFunctionalsInDeltaTime(time_step_id)
        self.EvaluateTransportFunctionalsInDeltaTime(time_step_id)

    def StoreTimeStepSolution(self):
        self.StoreTimeStepFluidSolution()
        self.StoreTimeStepTransportSolution()
    
    def _GetTimeSolutionStepPhysicsVariables(self, for_derivatives=False):
        return (self._GetTimeSolutionStepFluidVariables(for_derivatives) +
                self._GetTimeSolutionStepTransportVariables(for_derivatives))

    def GetDefaultOptimizationSettings(self):
        settings = super().GetDefaultOptimizationSettings()
        weights = settings["optimization_problem_settings"]["functional_settings"]["functional_weights"]
        weights["transport_functionals"]["diffusion_transport"]["weight"].SetDouble(1.0)
        return settings

    def ResetPhysicsTimeStepVariables(self):
        self._ResetFluidTimeStepVariables()
        self._ResetTransportTimeStepVariables()

    def _SetTimePhysicsSolutionStorage(self):
        self._SetTimeFluidSolutionStorage()
        self._SetTimeTransportSolutionStorage()

    def InitializePhysicsSolutionStep(self):
        self._InitializeFluidSolutionStep()
        self._InitializeTransportSolutionStep()

    def _InitializeTransportSolutionStep(self):
        # Since we are working in coupled fluid problems, for each time step the corrsponding velocity is pass to the transport physics in the solver SolveSolutionStep.
        # It is not necessary to pass it at each InitializeSolutionStep.
        # For this reason the following line has been commented w.r.t. the Transport Top Opt Analysis:
        # self._InitializeTransportSolutionStepConvectionVelocity()
        pass

    def InitializeAdjointPhysicsSolutionStep(self):
        self._InitializeAdjointFluidSolutionStep()
        self._InitializeAdjointTransportSolutionStep()

    def _FinalizeAdjointPhysicsSolutionLoopStabilization(self):
        super()._FinalizeAdjointPhysicsSolutionLoopStabilization()
        # Restore the primal fields replayed by the inherited fluid adjoint.
        if self.IsUnsteadySolution():
            self._RestorePrimalFluidASGSHistory()

    def InitializePhysicsFunctionalsWeightsInTime(self):
        self._InitializeFluidFunctionalsWeightsInTime()
        self._InitializeTransportFunctionalsWeightsInTime()

    def _InitializeAdjointFluidSolutionStep(self):
        super()._InitializeAdjointFluidSolutionStep()
        # self._InitializeAdjointPhysicsSolutionStepFunctionalDerivativeTransportScalar()
        # Since we are working in coupled fluid problems, for each time step the corrsponding velocity is pass to the transport physics in the solver SolveSolutionStep.
        # It is not necessary to pass it at each InitializeSolutionStep.
        # For this reason the following line has been commented w.r.t. the Transport Top Opt Analysis:
        # self._InitializeAdjointPhysicsSolutionStepFunctionalDerivativeTransportScalarAdjoint()

    # def _InitializeAdjointPhysicsSolutionStepFunctionalDerivativeTransportScalarAdjoint(self):
    #     transport_scalar_adj = self.adjoint_transport_scalar_solutions[self.n_time_steps-self.time_step_counter,:].copy()
    #     self._GetAdjointSolver()._UpdateFunctionalDerivativeTransportScalarAdjointVariable(transport_scalar_adj)
    #     self._GetMainModelPart().GetCommunicator().SynchronizeNonHistoricalVariable(KratosMultiphysics.FUNCTIONAL_DERIVATIVE_TRANSPORT_SCALAR_ADJ)
        
        




    








        