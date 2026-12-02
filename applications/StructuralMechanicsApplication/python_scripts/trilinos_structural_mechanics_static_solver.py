# Importing the Kratos Library
import json

import KratosMultiphysics

# Import applications
import KratosMultiphysics.TrilinosApplication as TrilinosApplication

# Import base class file
from KratosMultiphysics.StructuralMechanicsApplication.trilinos_structural_mechanics_solver import TrilinosMechanicalSolver

def CreateSolver(model, custom_settings):
    return TrilinosStaticMechanicalSolver(model, custom_settings)

class TrilinosStaticMechanicalSolver(TrilinosMechanicalSolver):
    """The trilinos structural mechanics static solver.

    For more information see:
    structural_mechanics_solver.py
    trilinos_structural_mechanics_solver.py
    """
    def __init__(self, model, custom_settings):
        # Construct the base solver.
        super().__init__(model, custom_settings)
        KratosMultiphysics.Logger.PrintInfo("::[TrilinosStaticMechanicalSolver]:: ", "Construction finished")

    @classmethod
    def GetSchemaString(cls):
        """This function returns the JSON Schema string for the settings used by this class
        """
        defaults = json.loads(super().GetSchemaString())
        defaults["description"] = "Settings for the TrilinosStaticMechanicalSolver."
        defaults["properties"].update({
            "solver_type": {
                "enum": ["static", "Static"],
                "description": "Type of the solver (used by the solver factory)."
            }
        })
        return json.dumps(defaults)

    def _CreateScheme(self):
        return TrilinosApplication.TrilinosResidualBasedIncrementalUpdateStaticScheme()
