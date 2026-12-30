import json
import os
import tempfile

import KratosMultiphysics as KM
import KratosMultiphysics.IgaApplication
import KratosMultiphysics.KratosUnittest as KratosUnittest
from KratosMultiphysics.StructuralMechanicsApplication.structural_mechanics_analysis import StructuralMechanicsAnalysis

# Refinement step of one THB level / one uniform NURBS refinement: (degree elevation, knots inserted per span)
REFINEMENT_STEPS = {"h": (0, 1), "p": (1, 0), "k": (1, 1)}


class RefinementInputs:
    """Derives all refinement inputs of a THB test from its single local refinement file
    and writes them into a temporary folder (removed by Cleanup):
      - LocalRefinement: the given layout with another refinement method and/or fewer levels
      - FullRefinement:  the same levels, each over the whole patch
      - UniformRefinement: the equivalent uniform NURBS refinement (RefinementModeler)
      - Geometry: a copy of a geometry file with modified surface settings (e.g. is_trimmed)
    """

    def __init__(self, local_refinement_file_name):
        with KratosUnittest.WorkFolderScope(".", __file__):
            with open(local_refinement_file_name, 'r') as local_refinement_file:
                self.local_refinement = json.load(local_refinement_file)
        self.brep_ids = [brep["brep_id"] for brep in self.local_refinement["breps"]]
        # local refinement technique (e.g. "THB"), taken from the given file
        self.refinement_type = self.local_refinement["breps"][0]["local_refinement"][0]["type"]
        self.folder = tempfile.TemporaryDirectory()

    def Cleanup(self):
        self.folder.cleanup()

    def _Write(self, file_name, data):
        path = os.path.join(self.folder.name, file_name)
        with open(path, 'w') as output_file:
            json.dump(data, output_file)
        return path

    def LocalRefinement(self, method, number_of_levels=None):
        entries = {brep["brep_id"]: [dict(entry, refinement_method=method) for entry in brep["local_refinement"]
                                     if number_of_levels is None or entry["refinement_level"] <= number_of_levels]
                   for brep in self.local_refinement["breps"]}
        return self._WriteLocalRefinement(f"local_{method}_{number_of_levels}.json", entries)

    def FullRefinement(self, method, number_of_levels):
        entries = [{"type": self.refinement_type, "refinement_level": level, "refinement_method": method,
                    "refined_region": {"u_range": [0.0, 1.0], "v_range": [0.0, 1.0]}}
                   for level in range(1, number_of_levels + 1)]
        return self._WriteLocalRefinement(f"full_{method}_{number_of_levels}.json", {brep_id: entries for brep_id in self.brep_ids})

    def _WriteLocalRefinement(self, file_name, entries_per_brep):
        return self._Write(file_name, {"breps": [
            {"brep_id": brep_id, "locally_refined": True, "local_refinement": entries}
            for brep_id, entries in entries_per_brep.items()]})

    def UniformRefinement(self, methods, number_of_levels=1):
        """Uniform refinement steps; methods is one method applied number_of_levels times or a list of methods."""
        methods = [methods] * number_of_levels if isinstance(methods, str) else list(methods)
        steps = []
        for method in methods:
            degree_elevation, knots_per_span = REFINEMENT_STEPS[method]
            steps.append({"brep_ids": self.brep_ids, "geometry_type": "NurbsSurface", "model_part_name": "IgaModelPart",
                          "parameters": {"insert_nb_per_span_u": knots_per_span, "insert_nb_per_span_v": knots_per_span,
                                         "increase_degree_u": degree_elevation, "increase_degree_v": degree_elevation}})
        # the RefinementModeler expects the .iga.json extension
        return self._Write(f"uniform_{''.join(methods)}.iga.json", {"refinements": steps})

    def Geometry(self, geometry_file_name, **surface_settings):
        with KratosUnittest.WorkFolderScope(".", __file__):
            with open(geometry_file_name, 'r') as geometry_file:
                geometry = json.load(geometry_file)
        for brep in geometry["breps"]:
            for face in brep.get("faces", []):
                face["surface"].update(surface_settings)
        return self._Write(os.path.basename(geometry_file_name), geometry)


def RunAnalysis(project_parameters_file_name, local_ref_file_name=None, refinements_file_name=None, geometry_file_name=None):
    """Runs the structural analysis of the given project parameters (CadIoModeler + IgaModeler)
    with an optional THB local refinement, uniform refinement or replaced geometry file."""
    with KratosUnittest.WorkFolderScope(".", __file__):
        with open(project_parameters_file_name, 'r') as parameter_file:
            parameters = KM.Parameters(parameter_file.read())

        cad_io_modeler, iga_modeler = parameters["modelers"][0].Clone(), parameters["modelers"][1].Clone()
        if geometry_file_name is not None:
            cad_io_modeler["Parameters"]["geometry_file_name"].SetString(geometry_file_name)
        if local_ref_file_name is not None:
            cad_io_modeler["Parameters"].AddEmptyValue("local_ref_file_name").SetString(local_ref_file_name)
        modelers = KM.Parameters("[]")
        modelers.Append(cad_io_modeler)
        if refinements_file_name is not None:
            refinement_modeler = KM.Parameters('{"modeler_name": "RefinementModeler", "Parameters": {"echo_level": 0}}')
            refinement_modeler["Parameters"].AddEmptyValue("refinements_file_name").SetString(refinements_file_name)
            modelers.Append(refinement_modeler)
        modelers.Append(iga_modeler)
        parameters.RemoveValue("modelers")
        parameters.AddValue("modelers", modelers)

        KM.Logger.GetDefaultOutput().SetSeverity(KM.Logger.Severity.WARNING)
        model = KM.Model()
        StructuralMechanicsAnalysis(model, parameters).Run()
    return model
