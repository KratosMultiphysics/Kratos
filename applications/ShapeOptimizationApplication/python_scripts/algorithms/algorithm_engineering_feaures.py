# ==============================================================================
#  KratosShapeOptimizationApplication
#
#  License:         BSD License
#                   license: ShapeOptimizationApplication/license.txt
#
#  Main authors:    Bastian Devresse
#
# ==============================================================================

# Kratos Core and Apps
import KratosMultiphysics as KM
import KratosMultiphysics.ShapeOptimizationApplication as KSO

# Additional imports
from KratosMultiphysics.ShapeOptimizationApplication.algorithms.algorithm_base import OptimizationAlgorithm
# from KratosMultiphysics.ShapeOptimizationApplication.algorithms.algorithm_steepest_descent import AlgorithmSteepestDescent
from KratosMultiphysics.ShapeOptimizationApplication import mapper_factory
from KratosMultiphysics.ShapeOptimizationApplication.loggers import data_logger_factory
from KratosMultiphysics.ShapeOptimizationApplication.utilities.custom_timer import Timer
from KratosMultiphysics.ShapeOptimizationApplication.utilities.custom_variable_utilities import WriteDictionaryDataOnNodalVariable

from KratosMultiphysics import Logger

# external imports
import numpy as np

# ==============================================================================
class AlgorithmEngineeringFeatures(OptimizationAlgorithm):
    # --------------------------------------------------------------------------
    def __init__(self, optimization_settings, analyzer, communicator, model_part_controller):
        default_algorithm_settings = KM.Parameters("""
        {
            "name"               : "engineering_features",
            "structuring_element_radius"    : 0.15,
            "bead_height"                   : 0.05,
            "bead_direction"                : [0.0, 0.0, 1.0],
            "bead_side"                     : "both",
            "max_iterations"     : 100,
            "relative_tolerance" : 1e-3,
            "gradient_tolerance" : 1e-5,
            "gradient_aggregation"          : false,
            "update_aggregation"            : false,
            "line_search" : {
                "line_search_type"           : "manual_stepping",
                "normalize_search_direction" : true,
                "step_size"                  : 0.1
            },
            "momentum"                   : false,
            "beta_1"                     : 0.9,
            "beta_2"                     : 0.9
        }""")
        self.algorithm_settings =  optimization_settings["optimization_algorithm"]
        self.algorithm_settings.RecursivelyValidateAndAssignDefaults(default_algorithm_settings)

        self.optimization_settings = optimization_settings
        self.mapper_vm_type = "vertex_morphing"
        self.mapper_mo_type = optimization_settings["design_variables"]["type"]
        self.mapper_settings_vm = optimization_settings["design_variables"]["vertex_morphing_filter"]
        self.mapper_settings_mo = optimization_settings["design_variables"]["morphological_filter"]

        self.analyzer = analyzer
        self.communicator = communicator
        self.model_part_controller = model_part_controller
        # first try with only one model part controller
        # self.model_part_controller_vm = model_part_controller
        # self.model_part_controller_mo = copy.copy(model_part_controller)

        self.initial_surface = None
        self.design_surface = None
        self.mapper_vm = None
        self.mapper_mo = None
        self.data_logger = None
        self.optimization_utilities = None

        self.objectives = optimization_settings["objectives"]
        self.constraints = optimization_settings["constraints"]

        self.previos_objective_value = None

        self.max_iterations = self.algorithm_settings["max_iterations"].GetInt() + 1
        self.relative_tolerance = self.algorithm_settings["relative_tolerance"].GetDouble()
        self.gradient_tolerance = self.algorithm_settings["gradient_tolerance"].GetDouble()
        self.line_search_type = self.algorithm_settings["line_search"]["line_search_type"].GetString()
        self.step_size = self.algorithm_settings["line_search"]["step_size"].GetDouble()
        self.bead_direction = self.algorithm_settings["bead_direction"].GetVector()
        self.bead_height = self.algorithm_settings["bead_height"].GetDouble()
        self.beta_1 = self.algorithm_settings["beta_1"].GetDouble()
        self.beta_2 = self.algorithm_settings["beta_2"].GetDouble()
        self.gradient_aggregation = self.algorithm_settings["gradient_aggregation"].GetBool()
        self.update_aggregation = self.algorithm_settings["update_aggregation"].GetBool()

        # register or initialize variables
        self.optimization_model_part = model_part_controller.GetOptimizationModelPart()
        self.optimization_model_part.AddNodalSolutionStepVariable(KSO.DJDX)
        self.optimization_model_part.AddNodalSolutionStepVariable(KSO.DJDX_PROJECTED)
        self.optimization_model_part.AddNodalSolutionStepVariable(KSO.DJDX_DXDS)
        self.optimization_model_part.AddNodalSolutionStepVariable(KSO.DSDP)
        self.optimization_model_part.AddNodalSolutionStepVariable(KSO.DJDX_DXDS_DSDP)        
        self.optimization_model_part.AddNodalSolutionStepVariable(KSO.DJDX_DXDS_DSDP_AGGREGATED)        
        self.optimization_model_part.AddNodalSolutionStepVariable(KSO.SEARCH_DIRECTION_P)
        self.optimization_model_part.AddNodalSolutionStepVariable(KSO.P)
        self.optimization_model_part.AddNodalSolutionStepVariable(KSO.P_UPDATE_AGGREGATED)
        self.optimization_model_part.AddNodalSolutionStepVariable(KSO.P_UPDATE)
        self.optimization_model_part.AddNodalSolutionStepVariable(KSO.S)
        self.optimization_model_part.AddNodalSolutionStepVariable(KSO.X)
        self.optimization_model_part.AddNodalSolutionStepVariable(KSO.X_PROJECTED)

        self.optimization_model_part.AddNodalSolutionStepVariable(KSO.BEAD_DIRECTION)

        self.optimization_model_part.AddNodalSolutionStepVariable(KSO.SHAPE_UPDATE)

        self.optimization_model_part.AddNodalSolutionStepVariable(KSO.OPEN_EROSION)
        self.optimization_model_part.AddNodalSolutionStepVariable(KSO.OPEN_DILATION)
        self.optimization_model_part.AddNodalSolutionStepVariable(KSO.CLOSE_DILATION)
        self.optimization_model_part.AddNodalSolutionStepVariable(KSO.CLOSE_EROSION)

        self.optimization_model_part.AddNodalSolutionStepVariable(KSO.FIRST_MOMENT_ESTIMATE)
        self.optimization_model_part.AddNodalSolutionStepVariable(KSO.SECOND_MOMENT_ESTIMATE)

    # --------------------------------------------------------------------------
    def CheckApplicability(self):
        if self.objectives.size() > 1:
            raise RuntimeError("Engineering features algorithm only supports one objective function currently!")
        if self.constraints.size() > 0:
            raise RuntimeError("Engineering features algorithm does not allow for any constraints yet!")

    # --------------------------------------------------------------------------
    def InitializeOptimizationLoop(self):
        self.model_part_controller.Initialize()
        # self.model_part_controller_vm.Initialize()
        # self.model_part_controller_mo.Initialize()

        self.analyzer.InitializeBeforeOptimizationLoop()

        self.design_surface = self.model_part_controller.GetDesignSurface()
        self.initial_surface = self.model_part_controller.initial_design
        
        self.mapper_vm = mapper_factory.CreateMapper(self.initial_surface, self.design_surface, self.mapper_settings_vm)
        self.mapper_vm.Initialize()

        self.mapper_mo = KSO.MorphologicalOpenClose(self.design_surface, self.design_surface, self.mapper_settings_mo)
        self.mapper_mo.Initialize()

        self.model_part_controller.InitializeDamping()
        self.data_logger = data_logger_factory.CreateDataLogger(self.model_part_controller, self.communicator, self.optimization_settings)
        self.data_logger.InitializeDataLogging()

        #logs everything
        KM.Logger.AddOutput(KM.FileLoggerOutput("kratos_shape_opt.log"))

        self.optimization_utilities = KSO.OptimizationUtilities


        for node in self.design_surface.Nodes:
            node.SetSolutionStepValue(KSO.BEAD_DIRECTION, self.bead_direction)

    # --------------------------------------------------------------------------
    def RunOptimizationLoop(self):
        timer = Timer()
        timer.StartTimer()

        for self.optimization_iteration in range(1,self.max_iterations):
            KM.Logger.Print("")
            KM.Logger.Print("===============================================================================")
            KM.Logger.PrintInfo("ShapeOpt", "",timer.GetTimeStamp(), ": Starting optimization iteration ",self.optimization_iteration)
            KM.Logger.Print("===============================================================================\n")

            timer.StartNewLap()

            self.__initializeNewShape()

            self.__analyzeShape()

            self.__computeShapeUpdate()

            self.__logCurrentOptimizationStep()

            KM.Logger.Print("")
            KM.Logger.PrintInfo("ShapeOpt", "Time needed for current optimization step = ", timer.GetLapTime(), "s")
            KM.Logger.PrintInfo("ShapeOpt", "Time needed for total optimization so far = ", timer.GetTotalTime(), "s")

            if self.__isAlgorithmConverged():
                break
            else:
                self.__determineAbsoluteChanges()

    # --------------------------------------------------------------------------
    def FinalizeOptimizationLoop(self):
        self.data_logger.FinalizeDataLogging()
        self.analyzer.FinalizeAfterOptimizationLoop()

    # --------------------------------------------------------------------------
    def __saveInitialSurface(self):
        pass        

    # --------------------------------------------------------------------------
    def __initializeNewShape(self):
        self.model_part_controller.UpdateTimeStep(self.optimization_iteration)
        self.model_part_controller.UpdateMeshAccordingInputVariable(KSO.SHAPE_UPDATE)
        self.model_part_controller.SetReferenceMeshToMesh()

    # --------------------------------------------------------------------------
    def __analyzeShape(self):
        self.communicator.initializeCommunication()
        self.communicator.requestValueOf(self.objectives[0]["identifier"].GetString())
        self.communicator.requestGradientOf(self.objectives[0]["identifier"].GetString())

        self.analyzer.AnalyzeDesignAndReportToCommunicator(self.optimization_model_part, self.optimization_iteration, self.communicator)

        objGradientDict = self.communicator.getStandardizedGradient(self.objectives[0]["identifier"].GetString())
        WriteDictionaryDataOnNodalVariable(objGradientDict, self.optimization_model_part, KSO.DJDX)

        # project physical gradients on bead direction
        self.model_part_controller.ProjectNodalVariableOnDirectionMagnitude(KSO.DJDX, KSO.BEAD_DIRECTION, KSO.DJDX_PROJECTED)
        # mutliply with bead height
        for node in self.design_surface.Nodes:
            gradients_projected_magnitude = node.GetSolutionStepValue(KSO.DJDX_PROJECTED)
            node.SetSolutionStepValue(KSO.DJDX_PROJECTED, gradients_projected_magnitude * self.bead_height)

        self.model_part_controller.DampNodalSensitivityVariableIfSpecified(KSO.DJDX_PROJECTED)

    # --------------------------------------------------------------------------
    def __checkVariableBounds(self):
        """
        Make sure the update of the variables leads to values inside the variable bounds.
        If this is not the case, the variables updates are cut off.
        """
        Logger.PrintInfo("Starting","__checkVariableBounds")
        
        upper_bound = 1.0 #self.bead_height
        lower_bound = -1.0 #* self.bead_height

        max_norm_without_bounded_nodes = 0.0
        for node in self.design_surface.Nodes:
            p_variable = node.GetSolutionStepValue(KSO.P)
            p_update = node.GetSolutionStepValue(KSO.P_UPDATE_AGGREGATED)
            if ( abs(p_variable) == 1.0 ):
                continue
            else:
                max_norm_without_bounded_nodes = max( max_norm_without_bounded_nodes, abs(p_update) )
        
        max_norm_p_update = self.optimization_utilities.ComputeMaxNormOfNodalVariable(self.design_surface, KSO.P_UPDATE_AGGREGATED)

        if max_norm_without_bounded_nodes != 0.0:
            for node in self.design_surface.Nodes:
                p_update = node.GetSolutionStepValue(KSO.P_UPDATE_AGGREGATED)
                p_update *= max_norm_p_update / max_norm_without_bounded_nodes
                node.SetSolutionStepValue(KSO.P_UPDATE_AGGREGATED, p_update)
        
        for node in self.design_surface.Nodes:
            p_variable = node.GetSolutionStepValue(KSO.P)
            p_update = node.GetSolutionStepValue(KSO.P_UPDATE_AGGREGATED)
            new_p = p_variable + p_update
            new_p = max(lower_bound, min(upper_bound, new_p))
            p_update = new_p - p_variable
            node.SetSolutionStepValue(KSO.P_UPDATE_AGGREGATED, p_update)

        max_grad_norm = self.optimization_utilities.ComputeMaxNormOfNodalVariable(self.design_surface, KSO.P_UPDATE_AGGREGATED)
        # print("Max norm of KSO.P_UPDATE_AGGREGATED:", max_grad_norm)
        KM.Logger.PrintInfo("ShapeOpt", "Max norm of KSO.P_UPDATE_AGGREGATED: {}".format(max_grad_norm))
        
        Logger.PrintInfo("Finished","__checkVariableBounds")

    # --------------------------------------------------------------------------
    def __computeShapeUpdate(self):
        
        # apply backward mapping by vertex morphing
        # self.mapper_vm.Update() # avoid update sice we want to use initial mapper throughout optimization
        self.mapper_vm.InverseMap(KSO.DJDX_PROJECTED, KSO.DJDX_DXDS)

        # apply morphological gradient to design control variables KSO.P
        # this mapper should first be updated to compute on current configuration
        # self.mapper_mo.Update()   # not yet implemented
        self.mapper_mo.InverseMap(KSO.P, KSO.DSDP)

        # multiply KSO.DJDX_DXDS with KSO.DSDP to get KSO.DJDX_DXDS_DSDP
        for node in self.design_surface.Nodes:
            dJdX_dXdS = node.GetSolutionStepValue(KSO.DJDX_DXDS)
            dSdP = node.GetSolutionStepValue(KSO.DSDP)
            node.SetSolutionStepValue(KSO.DJDX_DXDS_DSDP, dJdX_dXdS * dSdP)

        # perform gradient aggregation
        if self.gradient_aggregation:
            self.mapper_mo.AggregateField(KSO.DJDX_DXDS_DSDP, KSO.DJDX_DXDS_DSDP_AGGREGATED)
        else:
            # copy data into aggregated variable
            for node in self.design_surface.Nodes:
                node.SetSolutionStepValue(KSO.DJDX_DXDS_DSDP_AGGREGATED, node.GetSolutionStepValue(KSO.DJDX_DXDS_DSDP))

        # TODO apply adam momentum
        if self.optimization_iteration > 1:
            KM.Logger.PrintInfo("ShapeOpt", "Applying Adam momentum with beta_1: {}, and beta_2: {} ".format(self.beta_1,self.beta_2))
            for node in self.design_surface.Nodes:
                gt = node.GetSolutionStepValue(KSO.DJDX_DXDS_DSDP_AGGREGATED)
                previous_mt = node.GetSolutionStepValue(KSO.FIRST_MOMENT_ESTIMATE)
                previous_vt = node.GetSolutionStepValue(KSO.SECOND_MOMENT_ESTIMATE)

                new_mt = self.beta_1 * previous_mt + (1 - self.beta_1) * gt
                new_vt = self.beta_2 * previous_vt + (1 - self.beta_2) * gt**2

                node.SetSolutionStepValue(KSO.FIRST_MOMENT_ESTIMATE, new_mt)
                node.SetSolutionStepValue(KSO.SECOND_MOMENT_ESTIMATE, new_vt)

                # bias-corrected moments
                mt_corr = new_mt / (1 - self.beta_1**self.optimization_iteration)
                vt_corr = new_vt / (1 - self.beta_2**self.optimization_iteration)

                node.SetSolutionStepValue(KSO.SEARCH_DIRECTION_P, - mt_corr/np.sqrt(vt_corr + 1e-8))
        else:
            for node in self.design_surface.Nodes:
                gt = node.GetSolutionStepValue(KSO.DJDX_DXDS_DSDP_AGGREGATED)
                
                node.SetSolutionStepValue(KSO.FIRST_MOMENT_ESTIMATE, gt)
                node.SetSolutionStepValue(KSO.SECOND_MOMENT_ESTIMATE, gt**2)

                node.SetSolutionStepValue(KSO.SEARCH_DIRECTION_P, - gt)

        max_grad_norm = self.optimization_utilities.ComputeMaxNormOfNodalVariable(self.design_surface, KSO.SEARCH_DIRECTION_P)
        # print("Max norm of KSO.DJDX_DXDS_DSDP_AGGREGATED:", max_grad_norm)
        KM.Logger.PrintInfo("ShapeOpt", "Max norm of KSO.SEARCH_DIRECTION_P: {}".format(max_grad_norm))
        for node in self.design_surface.Nodes:
            # search direction is negative gradient
            p_update = node.GetSolutionStepValue(KSO.SEARCH_DIRECTION_P) / max_grad_norm * self.step_size
            node.SetSolutionStepValue(KSO.P_UPDATE, p_update)
            node.SetSolutionStepValue(KSO.P_UPDATE_AGGREGATED, p_update)
        
        max_grad_norm = self.optimization_utilities.ComputeMaxNormOfNodalVariable(self.design_surface, KSO.P_UPDATE)
        # print("Max norm of KSO.P_UPDATE:", max_grad_norm)
        KM.Logger.PrintInfo("ShapeOpt", "Max norm of KSO.P_UPDATE: {}".format(max_grad_norm))

        # TODO perform update aggregation
        if self.update_aggregation:
            self.mapper_mo.AggregateField(KSO.P_UPDATE, KSO.P_UPDATE_AGGREGATED)
        else:
            # copy data into aggregated variable
            for node in self.design_surface.Nodes:
                node.SetSolutionStepValue(KSO.P_UPDATE_AGGREGATED, node.GetSolutionStepValue(KSO.P_UPDATE))


        # KM.VariableUtils.CopyVariable(KSO.P_UPDATE, KSO.P_UPDATE_AGGREGATED, self.design_surface.Nodes)
        

        max_grad_norm = self.optimization_utilities.ComputeMaxNormOfNodalVariable(self.design_surface, KSO.P_UPDATE_AGGREGATED)
        # print("Max norm of KSO.P_UPDATE_AGGREGATED:", max_grad_norm)
        KM.Logger.PrintInfo("ShapeOpt", "Max norm of KSO.P_UPDATE_AGGREGATED: {}".format(max_grad_norm))
        for node in self.design_surface.Nodes:
            p_update = node.GetSolutionStepValue(KSO.P_UPDATE_AGGREGATED) / max_grad_norm * self.step_size
            node.SetSolutionStepValue(KSO.P_UPDATE_AGGREGATED, p_update)

        max_grad_norm = self.optimization_utilities.ComputeMaxNormOfNodalVariable(self.design_surface, KSO.P_UPDATE_AGGREGATED)
        # print("Max norm of KSO.P_UPDATE_AGGREGATED:", max_grad_norm)
        KM.Logger.PrintInfo("ShapeOpt", "Max norm of KSO.P_UPDATE_AGGREGATED: {}".format(max_grad_norm))
            
        self.__checkVariableBounds()
        
        for node in self.design_surface.Nodes:
            # apply update to compute SHAPE_UPDATE
            p_update = node.GetSolutionStepValue(KSO.P_UPDATE_AGGREGATED)
            p_variable = node.GetSolutionStepValue(KSO.P)
            node.SetSolutionStepValue(KSO.P, p_variable + p_update)

        # get vertex morphing variables KSO.S
        self.mapper_mo.Map(KSO.P, KSO.S)

        # get smooth height values KSO.X
        self.mapper_vm.Map(KSO.S, KSO.X)

        # get actual geometry by mutliplying smooth height with self.bead_direction
        for node in self.design_surface.Nodes:
            smooth_height = node.GetSolutionStepValue(KSO.X)
            bead_direction = node.GetSolutionStepValue(KSO.BEAD_DIRECTION)
            shape_change_previous = node.GetSolutionStepValue(KSO.SHAPE_CHANGE)
            new_configuration = smooth_height * bead_direction * self.bead_height
            node.SetSolutionStepValue(KSO.X_PROJECTED, new_configuration)
            node.SetSolutionStepValue(KSO.SHAPE_CHANGE, new_configuration)
            
            # determine shape change / update
            shape_update = new_configuration - shape_change_previous
            node.SetSolutionStepValue(KSO.SHAPE_UPDATE, shape_update)


            # undo update of design variables, it's done in the beginning of next iteration
            # p_update = node.GetSolutionStepValue(KSO.P_UPDATE)
            # p_new = node.GetSolutionStepValue(KSO.P)
            # node.SetSolutionStepValue(KSO.P, p_new - p_update)


            # import pdb
            # pdb.set_trace()
    # --------------------------------------------------------------------------
    def __logCurrentOptimizationStep(self):

        self.previos_objective_value = self.communicator.getStandardizedValue(self.objectives[0]["identifier"].GetString())
        self.norm_objective_gradient = self.optimization_utilities.ComputeL2NormOfNodalVariable(self.design_surface, KSO.DF1DX_MAPPED)

        additional_values_to_log = {}
        additional_values_to_log["step_size"] = self.step_size
        additional_values_to_log["norm_objective_gradient"] = self.norm_objective_gradient
        # self.data_logger.LogSensitivityHeatmap(self.optimization_iteration, self.mapper)
        self.data_logger.LogCurrentValues(self.optimization_iteration, additional_values_to_log)
        self.data_logger.LogCurrentDesign(self.optimization_iteration)

    # --------------------------------------------------------------------------
    def __isAlgorithmConverged(self):

        if self.optimization_iteration > 1 :
            # Check if maximum iterations were reached
            if self.optimization_iteration == self.max_iterations:
                KM.Logger.Print("")
                KM.Logger.PrintInfo("ShapeOpt", "Maximal iterations of optimization problem reached!")
                return True

            # Check gradient norm
            if self.optimization_iteration == 2:
                self.initial_norm_objective_gradient = self.norm_objective_gradient
            else:
                if self.norm_objective_gradient < self.gradient_tolerance*self.initial_norm_objective_gradient:
                    KM.Logger.Print("")
                    KM.Logger.PrintInfo("ShapeOpt", "Optimization problem converged as gradient norm reached specified tolerance of ",self.gradient_tolerance)
                    return True

            # Check for relative tolerance
            relative_change_of_objective_value = self.data_logger.GetValues("rel_change_objective")[self.optimization_iteration]
            if abs(relative_change_of_objective_value) < self.relative_tolerance:
                KM.Logger.Print("")
                KM.Logger.PrintInfo("ShapeOpt", "Optimization problem converged within a relative objective tolerance of ",self.relative_tolerance,"%.")
                return True

    # --------------------------------------------------------------------------
    def __determineAbsoluteChanges(self):
        # self.optimization_utilities.AddFirstVariableToSecondVariable(self.design_surface, KSO.CONTROL_POINT_UPDATE, KSO.CONTROL_POINT_CHANGE)
        # self.optimization_utilities.AddFirstVariableToSecondVariable(self.design_surface, KSO.SHAPE_UPDATE, KSO.SHAPE_CHANGE)
        pass
# ==============================================================================
