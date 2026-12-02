# Importing the Kratos Library
import json

import KratosMultiphysics

# Import applications
import KratosMultiphysics.StructuralMechanicsApplication as StructuralMechanicsApplication

# Import base class file
from KratosMultiphysics.StructuralMechanicsApplication.structural_mechanics_solver import MechanicalSolver

from KratosMultiphysics.StructuralMechanicsApplication import auxiliary_methods_solvers

def CreateSolver(model, custom_settings):
    return ImplicitMechanicalSolver(model, custom_settings)

class ImplicitMechanicalSolver(MechanicalSolver):
    """The structural mechanics implicit dynamic solver.

    This class creates the mechanical solvers for implicit dynamic analysis.
    It currently supports Newmark, Bossak and dynamic relaxation schemes.

    See structural_mechanics_solver.py for more information.
    """
    def __init__(self, model, custom_settings):
        # Construct the base solver.
        super().__init__(model, custom_settings)
        KratosMultiphysics.Logger.PrintInfo("::[ImplicitMechanicalSolver]:: ", "Construction finished")

    @classmethod
    def GetDefaultParameters(cls):
        this_defaults = KratosMultiphysics.Parameters("""{
            "time_integration_method" : "implicit",
            "scheme_type"             : "bossak",
            "damp_factor_m"           :-0.3,
            "newmark_beta"            : 0.25,
            "rayleigh_alpha"          : 0.0,
            "rayleigh_beta"           : 0.0
        }""")
        this_defaults.AddMissingParameters(super().GetDefaultParameters())
        return this_defaults

    @classmethod
    def GetSchema(cls):
        """This function returns the JSON Schema for the settings used by this class
        """
        defaults = json.loads(super().GetSchema().WriteJsonString())
        defaults["description"] = "Settings for the ImplicitMechanicalSolver."
        defaults["properties"].update({
            "solver_type": {
                "enum": ["dynamic", "Dynamic"],
                "description": "Type of the solver (used by the solver factory)."
            },
            "time_integration_method": {
                "type": "string",
                "default": "implicit",
                "description": "Time integration method."
            },
            "scheme_type": {
                "type": "string",
                "default": "bossak",
                "description": "Type of the solution scheme."
            },
            "damp_factor_m": {
                "type": "number",
                "default": -0.3,
                "description": "Damping factor for the mass matrix (Newmark family)."
            },
            "newmark_beta": {
                "type": "number",
                "default": 0.25,
                "description": "Newmark beta parameter."
            },
            "rayleigh_alpha": {
                "type": "number",
                "default": 0.0,
                "description": "Rayleigh damping alpha coefficient."
            },
            "rayleigh_beta": {
                "type": "number",
                "default": 0.0,
                "description": "Rayleigh damping beta coefficient."
            }
        })
        return KratosMultiphysics.Parameters(json.dumps(defaults))

    def GetMinimumBufferSize(self):
        base_min_buffer_size = super().GetMinimumBufferSize()

        scheme_type = self.settings["scheme_type"].GetString()
        if "bdf" in scheme_type or scheme_type == "backward_euler":
            return max(base_min_buffer_size, auxiliary_methods_solvers.GetBDFIntegrationOrder(scheme_type)+1)
        else:
            return base_min_buffer_size

    def AddVariables(self):
        super().AddVariables()
        self._add_dynamic_variables()
        KratosMultiphysics.Logger.PrintInfo("::[ImplicitMechanicalSolver]:: ", "Variables ADDED")

    def AddDofs(self):
        super().AddDofs()
        self._add_dynamic_dofs()
        KratosMultiphysics.Logger.PrintInfo("::[ImplicitMechanicalSolver]:: ", "DOF's ADDED")

    def InitializeSolutionStep(self):
        # Using the base InitializeSolutionStep
        super().InitializeSolutionStep()

        # Some pre-processes may affect the system of equations, we rebuild the equation ids
        process_info = self.main_model_part.ProcessInfo
        if process_info[KratosMultiphysics.STEP] == 1 and process_info[StructuralMechanicsApplication.RESET_EQUATION_IDS]:
            # Resetting the global equations ids
            self._GetBuilderAndSolver().SetUpSystem(self.GetComputingModelPart())

    #### Private functions ####

    def _CreateScheme(self):
        scheme_type = self.settings["scheme_type"].GetString()

        # Setting the Rayleigh damping parameters
        process_info = self.main_model_part.ProcessInfo
        process_info[StructuralMechanicsApplication.RAYLEIGH_ALPHA] = self.settings["rayleigh_alpha"].GetDouble()
        process_info[StructuralMechanicsApplication.RAYLEIGH_BETA] = self.settings["rayleigh_beta"].GetDouble()

        # Check that OSS are supported by current scheme
        oss_available_schemes = ("newmark","bossak")
        if self.settings["use_orthogonal_subscales"].GetBool():
            if not scheme_type in oss_available_schemes:
                err_msg = f"'{scheme_type}' scheme does not support OSS. Please switch 'use_orthogonal_subscales' off."
                raise Exception(err_msg)

        # Setting the time integration schemes
        if scheme_type in ("newmark", "bossak"):
            scheme_settings = KratosMultiphysics.Parameters("""{
                "damp_factor_m" : 0.0,
                "newmark_beta" : 0.0,
                "projection_variables_list" : []
            }""")
            scheme_settings["damp_factor_m"].SetDouble(0.0 if scheme_type == "newmark" else self.settings["damp_factor_m"].GetDouble())
            scheme_settings["newmark_beta"].SetDouble(self.settings["newmark_beta"].GetDouble())
            if self.settings["use_orthogonal_subscales"].GetBool():
                if self.settings["volumetric_strain_dofs"].GetBool():
                    scheme_settings["projection_variables_list"].SetStringArray(["VOLUMETRIC_STRAIN_PROJECTION","DISPLACEMENT_PROJECTION"])
            mechanical_scheme = StructuralMechanicsApplication.StructuralMechanicsBossakScheme(scheme_settings)
        elif(scheme_type == "pseudo_static"):
            mechanical_scheme = KratosMultiphysics.ResidualBasedPseudoStaticDisplacementScheme(StructuralMechanicsApplication.RAYLEIGH_BETA)
        elif(scheme_type.startswith("bdf") or scheme_type == "backward_euler"):
            order = auxiliary_methods_solvers.GetBDFIntegrationOrder(scheme_type)
            # In case of rotation dof we declare the dynamic variables
            if self.settings["rotation_dofs"].GetBool():
                bdf_parameters = KratosMultiphysics.Parameters(""" {
                    "domain_size"           : 3,
                    "integration_order"     : 2,
                    "solution_variables"    : ["DISPLACEMENT","ROTATION"]
                } """)
                bdf_parameters["domain_size"].SetInt(process_info[KratosMultiphysics.DOMAIN_SIZE])
                mechanical_scheme = KratosMultiphysics.ResidualBasedBDFCustomScheme(order, bdf_parameters)
            else:
                mechanical_scheme = KratosMultiphysics.ResidualBasedBDFDisplacementScheme(order)
        elif(scheme_type == "relaxation"):
            damp_factor_f =-0.3
            dynamic_factor_m = 10.0
            mechanical_scheme = StructuralMechanicsApplication.ResidualBasedRelaxationScheme(damp_factor_f, dynamic_factor_m)
        else:
            err_msg = "The requested scheme type \"" + scheme_type + "\" is not available!\n"
            err_msg += "Available options are: \"newmark\", \"bossak\", \"pseudo_static\", \"backward_euler\", \"bdf1\", \"bdf2\", \"bdf3\", \"bdf4\", \"bdf5\", \"relaxation\""
            raise Exception(err_msg)
        return mechanical_scheme
