# Importing the Kratos Library
import KratosMultiphysics

# Import applications
import KratosMultiphysics.StructuralMechanicsApplication as StructuralMechanicsApplication

# Import base class file
from KratosMultiphysics.StructuralMechanicsApplication import structural_mechanics_static_solver

def CreateSolver(main_model_part, custom_settings):
    return StaticMechanicalShiftedBoundarySolver(main_model_part, custom_settings)

class StaticMechanicalShiftedBoundarySolver(structural_mechanics_static_solver.StaticMechanicalSolver):

    def __init__(self, main_model_part, custom_settings):
        # Construct the base solver and validate the remaining settings in the base class
        super().__init__(main_model_part, custom_settings)

        # Overwrite the base solver minimum buffer size
        self.min_buffer_size = 1

        KratosMultiphysics.Logger.PrintInfo(self.__class__.__name__, "Construction finished")

    @classmethod
    def GetDefaultParameters(cls):
        this_defaults = KratosMultiphysics.Parameters(r"""{
            "conforming_basis" : true,
            "extension_operator_type" : "MLS",
            "mls_extension_operator_order" : 1,
            "nitsche_flag": false,
            "sbm_interface_condition_name" : "DisplacementShiftedBoundaryCondition"                                    
        }""")
        this_defaults.AddMissingParameters(super().GetDefaultParameters())
        return this_defaults

    def AddVariables(self):
        # Add structural mechanics required variables
        super().AddVariables()

        # Add DISTANCE variable to represent the skin
        self.main_model_part.AddNodalSolutionStepVariable(KratosMultiphysics.DISTANCE)

    def Initialize(self):
        # Avoid zeros with positive epsilon
        tol = 1.0e-12
        for node in self.GetComputingModelPart().Nodes:
            dist = node.GetSolutionStepValue(KratosMultiphysics.DISTANCE)
            if abs(dist) < tol:
                node.SetSolutionStepValue(KratosMultiphysics.DISTANCE, 0, tol)

        # Calculate the required neighbours
        nodal_neighbours_process = KratosMultiphysics.FindGlobalNodalNeighboursProcess(self.main_model_part)
        nodal_neighbours_process.Execute()
        elemental_neighbours_process = KratosMultiphysics.GenericFindElementalNeighboursProcess(self.main_model_part)
        elemental_neighbours_process.Execute()

        # Create the boundary elements and MLS basis
        settings = KratosMultiphysics.Parameters("""{}""")
        settings.AddEmptyValue("model_part_name").SetString(self.main_model_part.Name)
        settings.AddEmptyValue("boundary_sub_model_part_name").SetString("shifted_boundary")
        settings.AddEmptyValue("conforming_basis").SetBool(self.settings["conforming_basis"].GetBool())
        settings.AddEmptyValue("nitsche_flag").SetBool(self.settings["nitsche_flag"].GetBool())
        settings.AddEmptyValue("extension_operator_type").SetString(self.settings["extension_operator_type"].GetString())
        settings.AddEmptyValue("mls_extension_operator_order").SetInt(self.settings["mls_extension_operator_order"].GetInt())
        settings.AddEmptyValue("sbm_interface_condition_name").SetString(self.settings["sbm_interface_condition_name"].GetString())
        sbm_interface_utility = KratosMultiphysics.ShiftedBoundaryMeshlessInterfaceUtility(self.model, settings)
        sbm_interface_utility.CalculateExtensionOperator()

        # Nodal normals for the curvature coupling of the shift
        self._SetNodalSurfaceNormals()

        # Initialize base solver strategy
        super().Initialize()

    def _SetNodalSurfaceNormals(self):
        """Area-averaged nodal normals of the background mesh, stored in LOCAL_AXIS_3."""
        import numpy as np
        mp = self.GetComputingModelPart()
        if mp.NumberOfElements() == 0:
            return
        nodes = list(mp.Nodes)
        index = {node.Id: k for k, node in enumerate(nodes)}
        coords = np.array([[node.X0, node.Y0, node.Z0] for node in nodes])
        conn = np.array([[index[node.Id] for node in elem.GetGeometry()][:3] for elem in mp.Elements])
        face = np.cross(coords[conn[:, 1]] - coords[conn[:, 0]], coords[conn[:, 2]] - coords[conn[:, 0]])
        acc = np.zeros_like(coords)
        ref = np.zeros_like(coords)
        for k in range(3):  # orient with the first face normal at the node
            for e, f in zip(conn[:, k], face):
                if not ref[e].any():
                    ref[e] = f
                acc[e] += f if np.dot(f, ref[e]) >= 0.0 else -f
        norms = np.linalg.norm(acc, axis=1)
        for node, a, n in zip(nodes, acc, norms):
            if n > 0.0:
                node.SetValue(KratosMultiphysics.LOCAL_AXIS_3, KratosMultiphysics.Array3(list(a / n)))

    def InitializeSolutionStep(self):
        self._SetElementalSurfaceLoad()
        super().InitializeSolutionStep()

    def _SetElementalSurfaceLoad(self):
        """Copy SURFACE_LOAD (from a condition on the element's nodes, or averaged nodal values) to the element,
        for the Gap-SBM load on the element extensions."""
        mp = self.GetComputingModelPart()
        by_nodes = {}
        for cond in mp.Conditions:
            if cond.Has(StructuralMechanicsApplication.SURFACE_LOAD):
                key = tuple(sorted(node.Id for node in cond.GetGeometry()))
                by_nodes[key] = cond.GetValue(StructuralMechanicsApplication.SURFACE_LOAD)
        nodal = mp.NumberOfNodes() > 0 and next(iter(mp.Nodes)).SolutionStepsDataHas(StructuralMechanicsApplication.SURFACE_LOAD)
        if not by_nodes and not nodal:
            return
        for elem in mp.Elements:
            geom = elem.GetGeometry()
            key = tuple(sorted(node.Id for node in geom))
            if key in by_nodes:
                elem.SetValue(StructuralMechanicsApplication.SURFACE_LOAD, by_nodes[key])
            elif nodal:
                value = KratosMultiphysics.Array3([0.0, 0.0, 0.0])
                for node in geom:
                    value += node.GetSolutionStepValue(StructuralMechanicsApplication.SURFACE_LOAD)
                elem.SetValue(StructuralMechanicsApplication.SURFACE_LOAD, value / len(geom))