# Importing the Kratos Library
import json

import KratosMultiphysics

# Import applications
import KratosMultiphysics.StructuralMechanicsApplication as StructuralMechanicsApplication

# Import base class file
from KratosMultiphysics.StructuralMechanicsApplication.structural_mechanics_solver import MechanicalSolver

def CreateSolver(main_model_part, custom_settings):
    return FormfindingMechanicalSolver(main_model_part, custom_settings)

class FormfindingMechanicalSolver(MechanicalSolver):
    """The structural mechanics formfinding solver.

    This class creates the mechanical solver for formfinding.

    See structural_mechanics_solver.py for more information.
    """
    def __init__(self, main_model_part, custom_settings):
        # Construct the base solver.
        super().__init__(main_model_part, custom_settings)
        custom_settings["projection_settings"].ValidateAndAssignDefaults(self.GetDefaultParameters()["projection_settings"])

        KratosMultiphysics.Logger.PrintInfo("::[FormfindingMechanicalSolver]:: ", "Construction finished")


    @classmethod
    def GetDefaultParameters(cls):
        this_defaults = KratosMultiphysics.Parameters("""{
            "printing_format"             : "all",
            "write_formfound_geometry_file"    : true,
            "formfinding_model_part_name" : "",
            "projection_settings": {
                "model_part_name"  : "Structure",
                "echo_level"       : 0,
                "projection_type"  : "planar",
                "global_direction" : [1,0,0],
                "variable_name"    : "PLEASE_SPECIFY",
                "visualize_in_vtk" : false,
                "method_specific_settings" : { },
                "check_local_space_dimension" : false
            }
        }""")
        this_defaults.AddMissingParameters(super().GetDefaultParameters())
        return this_defaults

    @classmethod
    def GetSchema(cls):
        """This function returns the JSON Schema for the settings used by this class
        """
        defaults = json.loads(super().GetSchema().WriteJsonString())
        defaults["description"] = "Settings for the FormfindingMechanicalSolver."
        defaults["properties"].update({
            "solver_type": {
                "const": "formfinding",
                "description": "Type of the solver (used by the solver factory)."
            },
            "printing_format": {
                "type": "string",
                "default": "all",
                "description": "Format of the printing of the formfinding results."
            },
            "write_formfound_geometry_file": {
                "type": "boolean",
                "default": True,
                "description": "Write a file with the geometry found by the algorithm."
            },
            "formfinding_model_part_name": {
                "type": "string",
                "default": "",
                "description": "Name of the model part used by the formfinding process."
            },
            "projection_settings": {
                "type": "object",
                "default": {"model_part_name": "Structure", "echo_level": 0, "projection_type": "planar", "global_direction": [1, 0, 0], "variable_name": "PLEASE_SPECIFY", "visualize_in_vtk": False, "method_specific_settings": {}, "check_local_space_dimension": False},
                "description": "Settings of the projection used by the formfinding algorithm.",
                "properties": {
                    "model_part_name": {"type": "string", "default": "Structure", "description": "Name of the model part to project."},
                    "echo_level": {"type": "integer", "default": 0, "description": "Echo level of the projection process."},
                    "projection_type": {"type": "string", "default": "planar", "description": "Type of the projection."},
                    "global_direction": {"type": "array", "items": {"type": "number"}, "minItems": 3, "maxItems": 3, "default": [1, 0, 0], "description": "Direction defining the projection plane."},
                    "variable_name": {"type": "string", "default": "PLEASE_SPECIFY", "description": "Name of the variable used in the projection."},
                    "visualize_in_vtk": {"type": "boolean", "default": False, "description": "Write VTK files to visualize the projection."},
                    "method_specific_settings": {"type": "object", "default": {}, "description": "Settings of the specific projection method."},
                    "check_local_space_dimension": {"type": "boolean", "default": False, "description": "Check the dimension of the local space."}
                }
            }
        })
        return KratosMultiphysics.Parameters(json.dumps(defaults))



    def Finalize(self):
        super().Finalize()
        if (self.settings["write_formfound_geometry_file"].GetBool()):
            StructuralMechanicsApplication.FormfindingStrategy.WriteFormFoundMdpa(self.GetComputingModelPart())

    def _CreateScheme(self):
        return KratosMultiphysics.ResidualBasedIncrementalUpdateStaticScheme()

    def _CreateSolutionStrategy(self):
        computing_model_part = self.GetComputingModelPart()
        mechanical_scheme = self._GetScheme()
        mechanical_convergence_criterion = self._GetConvergenceCriterion()
        builder_and_solver = self._GetBuilderAndSolver()


        # in some cases not all elements need to be reset by the formfinding strategy
        formfinding_model_part = self.GetComputingModelPart()
        if len(self.settings["formfinding_model_part_name"].GetString())>0:
            formfinding_model_part = computing_model_part.GetSubModelPart(self.settings["formfinding_model_part_name"].GetString())
        return StructuralMechanicsApplication.FormfindingStrategy(
                                                                computing_model_part,
                                                                mechanical_scheme,
                                                                mechanical_convergence_criterion,
                                                                builder_and_solver,
                                                                formfinding_model_part,
                                                                self.settings["write_formfound_geometry_file"].GetBool(),
                                                                self.settings["printing_format"].GetString(),
                                                                self.settings["projection_settings"],
                                                                self.settings["max_iteration"].GetInt(),
                                                                self.settings["compute_reactions"].GetBool(),
                                                                self.settings["reform_dofs_at_each_step"].GetBool(),
                                                                self.settings["move_mesh_flag"].GetBool())
