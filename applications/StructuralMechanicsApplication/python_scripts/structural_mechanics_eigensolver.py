# Importing the Kratos Library
import json

import KratosMultiphysics

# Import applications
import KratosMultiphysics.StructuralMechanicsApplication as StructuralMechanicsApplication

# Import base class file
from KratosMultiphysics.StructuralMechanicsApplication.structural_mechanics_solver import MechanicalSolver

from KratosMultiphysics import eigen_solver_factory
from KratosMultiphysics.kratos_utilities import IssueDeprecationWarning

def CreateSolver(main_model_part, custom_settings):
    return EigenSolver(main_model_part, custom_settings)

class EigenSolver(MechanicalSolver):
    """The structural mechanics eigen solver.

    This class creates the mechanical solvers for eigenvalue analysis.

    See structural_mechanics_solver.py for more information.
    """
    def __init__(self, main_model_part, custom_settings):
        if custom_settings.Has("linear_solver_settings"):
            IssueDeprecationWarning('EigenSolver', '"linear_solver_settings" was specified which is not used in the EigenSolver. Use "eigensolver_settings"!')
            custom_settings.RemoveValue("linear_solver_settings")

        # Construct the base solver.
        super().__init__(main_model_part, custom_settings)
        KratosMultiphysics.Logger.PrintInfo("::[EigenSolver]:: ", "Construction finished")

    @classmethod
    def GetDefaultParameters(cls):
        this_defaults = KratosMultiphysics.Parameters("""{
            "scheme_type"         : "dynamic",
            "compute_modal_decomposition": false,
            "normalize_eigenvectors_with_mass_matrix": false,
            "eigensolver_settings" : {
                "solver_type"           : "spectra_sym_g_eigs_shift",
                "max_iteration"         : 1000,
                "number_of_eigenvalues" : 5,
                "echo_level"            : 1
            },
            "eigensolver_diagonal_values" : { }
        }""")
        base_parameters = super().GetDefaultParameters()
        base_parameters.RemoveValue("linear_solver_settings")
        this_defaults.AddMissingParameters(base_parameters)
        return this_defaults

    @classmethod
    def GetSchema(cls):
        """This function returns the JSON Schema for the settings used by this class
        """
        defaults = json.loads(super().GetSchema().WriteJsonString())
        defaults["description"] = "Settings for the EigenSolver."
        defaults["properties"].update({
            "solver_type": {
                "const": "eigen_value",
                "description": "Type of the solver (used by the solver factory)."
            },
            "scheme_type": {
                "type": "string",
                "default": "dynamic",
                "description": "Type of the solution scheme."
            },
            "compute_modal_decomposition": {
                "type": "boolean",
                "default": False,
                "description": "Compute the modal decomposition after the eigenanalysis."
            },
            "normalize_eigenvectors_with_mass_matrix": {
                "type": "boolean",
                "default": False,
                "description": "Normalize the eigenvectors with the mass matrix."
            },
            "eigensolver_settings": {
                "type": "object",
                "default": {"solver_type": "spectra_sym_g_eigs_shift", "max_iteration": 1000, "number_of_eigenvalues": 5, "echo_level": 1},
                "description": "Settings of the eigenvalue solver.",
                "properties": {
                    "solver_type": {"type": "string", "default": "spectra_sym_g_eigs_shift", "description": "Type of the eigenvalue solver."},
                    "max_iteration": {"type": "integer", "default": 1000, "description": "Maximum number of iterations."},
                    "number_of_eigenvalues": {"type": "integer", "default": 5, "description": "Number of eigenvalues to compute."},
                    "echo_level": {"type": "integer", "default": 1, "description": "Echo level of the eigenvalue solver."}
                }
            },
            "eigensolver_diagonal_values": {
                "type": "object",
                "default": {},
                "description": "Diagonal values used by the eigenvalue solver."
            }
        })
        return KratosMultiphysics.Parameters(json.dumps(defaults))

    #### Private functions ####

    def _CreateScheme(self):
        """Create the scheme for the eigenvalue problem.

        The scheme determines the left- and right-hand side matrices in the
        generalized eigenvalue problem.
        """
        scheme_type = self.settings["scheme_type"].GetString()
        if scheme_type == "dynamic":
            solution_scheme = StructuralMechanicsApplication.EigensolverDynamicScheme()
        else: # here e.g. a stability scheme could be added
            err_msg =  "The requested scheme type \"" + scheme_type + "\" is not available!\n"
            err_msg += "Available options are: \"dynamic\""
            raise Exception(err_msg)

        return solution_scheme

    def _CreateLinearSolver(self):
        """Create the eigensolver.

        This overrides the base class method and replaces the usual linear solver
        with an eigenvalue problem solver.
        """
        return eigen_solver_factory.ConstructSolver(self.settings["eigensolver_settings"])

    def _CreateSolutionStrategy(self):
        eigen_scheme = self._GetScheme() # The scheme defines the matrices of the eigenvalue problem.
        builder_and_solver = self._GetBuilderAndSolver() # The eigensolver is created here.
        computing_model_part = self.GetComputingModelPart()

        solver_type = self.settings["eigensolver_settings"]["solver_type"].GetString()
        if solver_type in ["eigen_eigensystem", "spectra_sym_g_eigs_shift"]: # TODO evaluate what has to be used for spectra
            mass_matrix_diagonal_value = 0.0
            stiffness_matrix_diagonal_value = 1.0
        elif solver_type == "feast":
            mass_matrix_diagonal_value = 1.0
            stiffness_matrix_diagonal_value = -1.0
        else:
            diag_values = self.settings["eigensolver_diagonal_values"]
            if not diag_values.Has("mass_matrix_diagonal_value") or not diag_values.Has("stiffness_matrix_diagonal_value"):
                err_msg  = 'For the used eigensolver "{}" no defaults for '.format(solver_type)
                err_msg += '"mass_matrix_diagonal_value" and "stiffness_matrix_diagonal_value" exist, '
                err_msg += 'please specify them under "eigensolver_diagonal_values"'
                raise Exception(err_msg)

            mass_matrix_diagonal_value = diag_values["mass_matrix_diagonal_value"].GetDouble()
            stiffness_matrix_diagonal_value = diag_values["stiffness_matrix_diagonal_value"].GetDouble()

        return StructuralMechanicsApplication.EigensolverStrategy(computing_model_part,
                                                                  eigen_scheme,
                                                                  builder_and_solver,
                                                                  mass_matrix_diagonal_value,
                                                                  stiffness_matrix_diagonal_value,
                                                                  self.settings["compute_modal_decomposition"].GetBool(),
                                                                  self.settings["normalize_eigenvectors_with_mass_matrix"].GetBool())
