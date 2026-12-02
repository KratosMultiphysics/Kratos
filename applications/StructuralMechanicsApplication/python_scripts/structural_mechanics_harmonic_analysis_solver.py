# Importing the Kratos Library
import json

import KratosMultiphysics

# Import applications
import KratosMultiphysics.StructuralMechanicsApplication as StructuralMechanicsApplication
import KratosMultiphysics.LinearSolversApplication as KratosLinearSolvers

# Import base class file
from KratosMultiphysics.StructuralMechanicsApplication.structural_mechanics_solver import MechanicalSolver


def CreateSolver(model, custom_settings):
    return HarmonicAnalysisSolver(model, custom_settings)


class HarmonicAnalysisSolver(MechanicalSolver):
    """The structural mechanics harmonic analysis solver.

    Supports:
    - modal harmonic analysis
    - direct harmonic analysis
    """

    def __init__(self, model, custom_settings):
        super().__init__(model, custom_settings)

        harmonic_type = self.settings["harmonic_analysis_type"].GetString()
        if harmonic_type not in ["modal", "direct"]:
            err_msg = f'Unknown "harmonic_analysis_type": "{harmonic_type}"\n'
            err_msg += 'Available options are: "modal", "direct"'
            raise Exception(err_msg)

        self._ValidateCustomSettings()

        KratosMultiphysics.Logger.PrintInfo(
            "::[HarmonicAnalysisSolver]:: ",
            f'Construction finished, harmonic_analysis_type = "{harmonic_type}"'
        )

    def _ValidateCustomSettings(self):
        self.settings["modal_harmonic_analysis_settings"].ValidateAndAssignDefaults(
            KratosMultiphysics.Parameters(r'''{
                "use_effective_material_damping" : false
            }''')
        )

        self.settings["direct_harmonic_analysis_settings"].ValidateAndAssignDefaults(
            KratosMultiphysics.Parameters(r'''{
                "assemble_damping_matrix"         : false,
                "real_load_sub_model_part_list"        : [],
                "imaginary_load_sub_model_part_list" : [],
                "complex_linear_solver_settings"  : {
                    "solver_type" : "pardiso_lu_complex"
                }
            }''')
        )
    
    def AddVariables(self):
        # First add the standard structural mechanics variables
        super().AddVariables()

        # Then add harmonic-analysis-specific variables
        self.main_model_part.AddNodalSolutionStepVariable(
            StructuralMechanicsApplication.DISPLACEMENT_IMAGINARY
        )
        self.main_model_part.AddNodalSolutionStepVariable(
            StructuralMechanicsApplication.ROTATION_IMAGINARY
        )
        self.main_model_part.AddNodalSolutionStepVariable(
            StructuralMechanicsApplication.POINT_LOAD_IMAGINARY
        )

        KratosMultiphysics.Logger.PrintInfo(
            "::[HarmonicMechanicalSolver]:: ",
            "Harmonic variables ADDED"
        )

    @classmethod
    def GetDefaultParameters(cls):
        this_defaults = KratosMultiphysics.Parameters(r'''{
            "scheme_type" : "dynamic",
            "harmonic_analysis_type" : "modal",
            "modal_harmonic_analysis_settings" : {
                "use_effective_material_damping" : false
            },
            "direct_harmonic_analysis_settings" : {
                "assemble_damping_matrix"         : false,
                "real_load_sub_model_part_list"      : [],
                "imaginary_load_sub_model_part_list" : [],
                "complex_linear_solver_settings"  : {
                    "solver_type" : "pardiso_lu_complex"
                }
            }
        }''')
        this_defaults.AddMissingParameters(super().GetDefaultParameters())
        return this_defaults

    @classmethod
    def GetSchema(cls):
        """This function returns the JSON Schema for the settings used by this class
        """
        defaults = json.loads(super().GetSchema().WriteJsonString())
        defaults["description"] = "Settings for the HarmonicAnalysisSolver."
        defaults["properties"].update({
            "solver_type": {
                "const": "harmonic_analysis",
                "description": "Type of the solver (used by the solver factory)."
            },
            "scheme_type": {
                "type": "string",
                "default": "dynamic",
                "description": "Type of the solution scheme."
            },
            "harmonic_analysis_type": {
                "enum": ["modal", "direct"],
                "description": "Type of harmonic analysis to perform."
            },
            "modal_harmonic_analysis_settings": {
                "type": "object",
                "default": {"use_effective_material_damping": False},
                "description": "Settings for the modal harmonic analysis.",
                "properties": {
                    "use_effective_material_damping": {"type": "boolean", "default": False, "description": "Use the effective material damping in the modal analysis."}
                }
            },
            "direct_harmonic_analysis_settings": {
                "type": "object",
                "default": {"assemble_damping_matrix": False, "real_load_sub_model_part_list": [], "imaginary_load_sub_model_part_list": [], "complex_linear_solver_settings": {"solver_type": "pardiso_lu_complex"}},
                "description": "Settings for the direct harmonic analysis.",
                "properties": {
                    "assemble_damping_matrix": {"type": "boolean", "default": False, "description": "Assemble the damping matrix."},
                    "real_load_sub_model_part_list": {"type": "array", "items": {"type": "string"}, "default": [], "description": "Sub model parts carrying the real part of the load."},
                    "imaginary_load_sub_model_part_list": {"type": "array", "items": {"type": "string"}, "default": [], "description": "Sub model parts carrying the imaginary part of the load."},
                    "complex_linear_solver_settings": {
                        "allOf": [{"$ref": "linear_solvers.json"}],
                        "default": {"solver_type": "pardiso_lu_complex"},
                        "description": "Block passed to the complex linear-solver factory."
                    }
                }
            }
        })
        return KratosMultiphysics.Parameters(json.dumps(defaults))

    #### Private functions ####

    def _CreateScheme(self):
        """Create the scheme to construct the global operators."""
        scheme_type = self.settings["scheme_type"].GetString()

        if scheme_type == "dynamic":
            return StructuralMechanicsApplication.EigensolverDynamicScheme()
        else:
            err_msg = f'The requested scheme type "{scheme_type}" is not available!\n'
            err_msg += 'Available options are: "dynamic"'
            raise Exception(err_msg)

    def _CreateLinearSolver(self):
        """Create the real linear solver used by the standard builder-and-solver.

        Important:
        - The direct harmonic strategy uses its own COMPLEX linear solver.
        - The standard StructuralMechanics builder-and-solver still expects a
          regular real Kratos.LinearSolver-compatible object.
        """
        harmonic_type = self.settings["harmonic_analysis_type"].GetString()

        if harmonic_type == "modal":
            # Same behavior as before: modal strategy does not need a standard solve.
            return KratosMultiphysics.LinearSolver()

        elif harmonic_type == "direct":
            # Keep the builder-and-solver infrastructure real-valued.
            # The complex solver is created separately in _CreateComplexLinearSolver().
            return KratosMultiphysics.LinearSolver()

        else:
            err_msg = f'Unknown "harmonic_analysis_type": "{harmonic_type}"'
            raise Exception(err_msg)

    def _CreateComplexLinearSolver(self):
        """Create the complex linear solver used ONLY by the direct harmonic strategy.
        """
        KratosMultiphysics.Logger.PrintInfo(
            "::[HarmonicAnalysisSolver]::",
            self.settings.PrettyPrintJsonString()
        )
        complex_solver_settings = self.settings["direct_harmonic_analysis_settings"]["complex_linear_solver_settings"]

        factory = KratosMultiphysics.ComplexLinearSolverFactory()
        return factory.Create(complex_solver_settings)

    def _CreateSolutionStrategy(self):
        scheme = self._GetScheme()
        builder_and_solver = self._GetBuilderAndSolver()
        computing_model_part = self.GetComputingModelPart()

        harmonic_type = self.settings["harmonic_analysis_type"].GetString()

        if harmonic_type == "modal":
            return StructuralMechanicsApplication.ModalHarmonicAnalysisStrategy(
                computing_model_part,
                scheme,
                builder_and_solver,
                self.settings["modal_harmonic_analysis_settings"]["use_effective_material_damping"].GetBool()
            )

        elif harmonic_type == "direct":
            direct_settings = self.settings["direct_harmonic_analysis_settings"]
            complex_linear_solver = self._CreateComplexLinearSolver()

            strategy_settings = KratosMultiphysics.Parameters(r'''{}''')
            strategy_settings.AddValue("assemble_damping_matrix", direct_settings["assemble_damping_matrix"])
            strategy_settings.AddValue("real_load_sub_model_part_list", direct_settings["real_load_sub_model_part_list"])
            strategy_settings.AddValue("imaginary_load_sub_model_part_list", direct_settings["imaginary_load_sub_model_part_list"])

            return StructuralMechanicsApplication.DirectHarmonicAnalysisStrategy(
                computing_model_part,
                scheme,
                builder_and_solver,
                complex_linear_solver,
                strategy_settings
            )

        else:
            err_msg = f'Unknown "harmonic_analysis_type": "{harmonic_type}"'
            raise Exception(err_msg)