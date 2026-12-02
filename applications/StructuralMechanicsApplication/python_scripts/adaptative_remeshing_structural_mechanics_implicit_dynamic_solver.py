# Importing the Kratos Library
import json

import KratosMultiphysics

# Import applications
import KratosMultiphysics.StructuralMechanicsApplication as StructuralMechanicsApplication

import KratosMultiphysics.kratos_utilities as kratos_utilities
if kratos_utilities.CheckIfApplicationsAvailable("MeshingApplication"):
    import KratosMultiphysics.MeshingApplication as MeshingApplication
    missing_meshing_dependencies = True
else:
    missing_meshing_dependencies = False

# Import base class file
from KratosMultiphysics.StructuralMechanicsApplication import structural_mechanics_implicit_dynamic_solver

# Import auxiliary methods
from KratosMultiphysics.StructuralMechanicsApplication import auxiliary_methods_adaptative_solvers
from KratosMultiphysics.StructuralMechanicsApplication import adaptative_remeshing_structural_mechanics_utilities

def CreateSolver(model, custom_settings):
    return AdaptativeRemeshingImplicitMechanicalSolver(model, custom_settings)

class AdaptativeRemeshingImplicitMechanicalSolver(structural_mechanics_implicit_dynamic_solver.ImplicitMechanicalSolver):
    """The structural mechanics implicit dynamic solver. (For adaptative remeshing)
    See structural_mechanics_implicit_dynamic_solver.py for more information.
    """
    def __init__(self, model, custom_settings):
        # Set defaults and validate custom settings.
        self.adaptative_remeshing_utilities = adaptative_remeshing_structural_mechanics_utilities.AdaptativeRemeshingMechanicalUtilities()

        # Construct the base solver.
        super().__init__(model, custom_settings)
        KratosMultiphysics.Logger.PrintInfo("::[AdaptativeRemeshingImplicitMechanicalSolver]:: ", "Construction finished")

    #### Private functions ####

    def AddVariables(self):
        super().AddVariables()
        if not missing_meshing_dependencies:
            self.main_model_part.AddNodalSolutionStepVariable(KratosMultiphysics.NODAL_H)
        KratosMultiphysics.Logger.PrintInfo("::[AdaptativeRemeshingImplicitMechanicalSolver]:: ", "Variables ADDED")

    def get_remeshing_process(self):
        if not hasattr(self, '_remeshing_process'):
            self._remeshing_process = self._create_remeshing_process()
        return self._remeshing_process

    def _create_remeshing_process(self):
        return auxiliary_methods_adaptative_solvers.CreateRemeshingProcess(self.main_model_part, self.settings)

    def get_metric_process(self):
        if not hasattr(self, '_metric_process'):
            self._metric_process = self._create_metric_process()
        return self._metric_process

    def _create_metric_process(self):
        return auxiliary_methods_adaptative_solvers.CreateMetricProcess(self.main_model_part, self.settings)

    def _CreateConvergenceCriterion(self):
        error_criteria = self.settings["convergence_criterion"].GetString()
        conv_settings = self._get_convergence_criterion_settings()
        return self.adaptative_remeshing_utilities.GetConvergenceCriteria(error_criteria, conv_settings)

    @classmethod
    def GetDefaultParameters(cls):
        this_defaults = adaptative_remeshing_structural_mechanics_utilities.AdaptativeRemeshingMechanicalUtilities().GetDefaultParameters()
        this_defaults.AddMissingParameters(super().GetDefaultParameters())
        return this_defaults

    @classmethod
    def GetSchema(cls):
        """This function returns the JSON Schema for the settings used by this class
        """
        defaults = json.loads(super().GetSchema().WriteJsonString())
        defaults["description"] = "Settings for the AdaptativeRemeshingImplicitMechanicalSolver."
        defaults["properties"].update({
            "solver_type": {
                "enum": ["dynamic", "Dynamic"],
                "description": "Type of the solver (used by the solver factory)."
            },
            "compute_error_settings": {
                "type": "object",
                "default": {"error_mesh_tolerance": 0.005, "error_mesh_constant": 0.005, "compute_error_extra_parameters": {"stress_vector_variable": "CAUCHY_STRESS_VECTOR", "echo_level": 0}},
                "description": "Settings of the error computation used to drive the adaptative remeshing."
            },
            "metric_error_parameters": {
                "type": "object",
                "default": {"minimal_size": 0.01, "maximal_size": 1.0, "error_strategy_parameters": {"target_error": 0.01, "set_target_number_of_elements": False, "target_number_of_elements": 1000, "perform_nodal_h_averaging": False}, "echo_level": 0},
                "description": "Settings of the metric computation used to drive the adaptative remeshing."
            },
            "remeshing_parameters": {
                "type": "object",
                "default": {"filename": "out", "framework": "Lagrangian", "internal_variables_parameters": {"allocation_size": 1000, "bucket_size": 4, "search_factor": 2, "interpolation_type": "LST", "internal_variable_interpolation_list": []}, "save_external_files": False, "max_number_of_searchs": 1000, "echo_level": 0},
                "description": "Settings of the meshing operation performed at each remeshing step."
            }
        })
        return KratosMultiphysics.Parameters(json.dumps(defaults))
