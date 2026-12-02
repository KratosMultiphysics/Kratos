# Importing the Kratos Library
import json

import KratosMultiphysics
import KratosMultiphysics.StructuralMechanicsApplication as KratosStructural

# Import base class file
from KratosMultiphysics.StructuralMechanicsApplication.structural_mechanics_solver import MechanicalSolver

def CreateSolver(model, custom_settings):
    return StaticMechanicalSolver(model, custom_settings)

class StaticMechanicalSolver(MechanicalSolver):
    """The structural mechanics static solver.

    This class creates the mechanical solvers for static analysis.

    See structural_mechanics_solver.py for more information.
    """
    def __init__(self, model, custom_settings):
        # Construct the base solver.
        super().__init__(model, custom_settings)
        KratosMultiphysics.Logger.PrintInfo("::[StaticMechanicalSolver]:: ", "Construction finished")

    @classmethod
    def GetSchema(cls):
        """This function returns the JSON Schema for the settings used by this class
        """
        defaults = json.loads(super().GetSchema().WriteJsonString())
        defaults["description"] = "Settings for the StaticMechanicalSolver."
        defaults["properties"].update({
            "solver_type": {
                "enum": ["static", "Static"],
                "description": "Type of the solver (used by the solver factory)."
            }
        })
        return KratosMultiphysics.Parameters(json.dumps(defaults))

    def _CreateScheme(self):
        scheme_settings = KratosMultiphysics.Parameters("""{
            "projection_variables_list" : []
        }""")
        if self.settings["use_orthogonal_subscales"].GetBool():
            if self.settings["volumetric_strain_dofs"].GetBool():
                scheme_settings["projection_variables_list"].SetStringArray(["VOLUMETRIC_STRAIN_PROJECTION","DISPLACEMENT_PROJECTION"])
        return KratosStructural.StructuralMechanicsStaticScheme(scheme_settings)
