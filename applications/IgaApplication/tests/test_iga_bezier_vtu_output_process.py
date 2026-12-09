import KratosMultiphysics as KM
import KratosMultiphysics.KratosUnittest as KratosUnittest
from KratosMultiphysics.IgaApplication import iga_bezier_vtu_output_process as bezier_output

from thb_test_utilities import RefinementInputs, RunAnalysis

import base64
import json
import tempfile
import xml.etree.ElementTree as ET
from math import comb, factorial
from pathlib import Path

import numpy as np

SCORDELIS = "scordelis_roof_thb_test/scordelis_roof_thb_"
PLATE_WITH_HOLE = "plate_with_hole_thb_test/plate_with_hole_thb_"


def _WriteOutput(model, folder, name, brep_ids, variables):
    params = KM.Parameters("""{
        "model_part_name"                    : "IgaModelPart",
        "output_control_type"                : "step",
        "output_frequency"                   : 1
    }""")
    params.AddEmptyValue("output_file_name").SetString(str(Path(folder) / name))
    params.AddEmptyArray("brep_surface_ids")
    for brep_id in brep_ids:
        params["brep_surface_ids"].Append(brep_id)
    params.AddEmptyArray("nodal_solution_step_data_variables")
    for variable in variables:
        params["nodal_solution_step_data_variables"].Append(variable)
    process = bezier_output.IgaBezierVtuOutputProcess(model, params)
    process.ExecuteBeforeSolutionLoop()
    process.PrintOutput()
    return Path(folder) / f"{name}_0.vtu", Path(folder) / f"{name}.pvd"


def _ReadVtu(file_name):
    """Reads the binary .vtu written by the process into numpy arrays."""
    types = {"Float64": np.float64, "Int64": np.int64, "Int32": np.int32, "UInt8": np.uint8}
    piece = ET.parse(file_name).getroot().find("UnstructuredGrid/Piece")
    arrays = {}
    for element in piece.iter("DataArray"):
        raw = base64.b64decode(element.text)
        data = np.frombuffer(raw[8:8 + int(np.frombuffer(raw[:8], np.uint64)[0])], dtype=types[element.get("type")])
        components = int(element.get("NumberOfComponents", "1"))
        arrays[element.get("Name")] = data.reshape(-1, components) if components > 1 else data
    return arrays


def _BezierCells(arrays):
    """Control points, weights and field values of the Bezier cells as tensor arrays [i, j]."""
    connectivity, offsets = arrays["connectivity"], arrays["offsets"]
    starts = np.concatenate([[0], offsets[:-1]])
    for cell, (start, end) in enumerate(zip(starts, offsets)):
        if arrays["types"][cell] != bezier_output.VTK_BEZIER_QUADRILATERAL:
            continue
        p_u, p_v, _ = arrays["HigherOrderDegrees"][cell]
        ids = connectivity[start:end]
        tensor_ids = np.zeros((p_u + 1, p_v + 1), dtype=np.int64)
        for k, (i, j) in enumerate(bezier_output._TensorIndexToVtk(p_u, p_v)):
            tensor_ids[i, j] = ids[k]
        yield p_u, p_v, tensor_ids


def _BezierTriangles(arrays):
    """Control point ids, in VTK order, and degree of the Bezier triangles."""
    connectivity, offsets = arrays["connectivity"], arrays["offsets"]
    starts = np.concatenate([[0], offsets[:-1]])
    for cell, (start, end) in enumerate(zip(starts, offsets)):
        if arrays["types"][cell] == bezier_output.VTK_BEZIER_TRIANGLE:
            yield arrays["HigherOrderDegrees"][cell][0], connectivity[start:end]


def _EvaluateRationalBezierTriangle(control_values, weights, n, r, s):
    basis = np.array([factorial(n) / (factorial(i) * factorial(j) * factorial(k)) * r ** i * s ** j * (1 - r - s) ** k
                      for i, j, k in bezier_output._TriangleIndexToVtk(n)])
    return (basis * weights) @ control_values / (basis @ weights)


def _RoofWithHole(folder):
    """Scordelis roof geometry with a circular hole of radius 0.1 in the parameter space at (0.5, 0.5)."""
    with KratosUnittest.WorkFolderScope(".", __file__):
        with open(SCORDELIS + "geometry.cad.json", "r") as geometry_file:
            geometry = json.load(geometry_file)
    face = geometry["breps"][0]["faces"][0]
    face["surface"]["is_trimmed"] = True
    corners = [(1, 0), (1, -1), (0, -1), (-1, -1), (-1, 0), (-1, 1), (0, 1), (1, 1), (1, 0)]
    control_points = [[5000 + k, [0.5 + 0.1 * a, 0.5 + 0.1 * b, 0.0, np.sqrt(0.5) if k % 2 else 1.0]]
                      for k, (a, b) in enumerate(corners)]
    face["boundary_loops"].append({"loop_type": "inner", "trimming_curves": [{"trim_index": 4, "curve_direction": True,
        "parameter_curve": {"is_rational": True, "degree": 2, "knot_vector": [0, 0, 0, .25, .25, .5, .5, .75, .75, 1, 1, 1],
                            "active_range": [0.0, 1.0], "control_points": control_points}}]})
    file_name = str(Path(folder) / "roof_with_hole.cad.json")
    with open(file_name, "w") as geometry_file:
        json.dump(geometry, geometry_file)
    return file_name


def _EvaluateRationalBezier(control_values, weights, r, s):
    p_u, p_v = weights.shape[0] - 1, weights.shape[1] - 1
    b_u = np.array([comb(p_u, i) * r ** i * (1 - r) ** (p_u - i) for i in range(p_u + 1)])
    b_v = np.array([comb(p_v, j) * s ** j * (1 - s) ** (p_v - j) for j in range(p_v + 1)])
    weighted = np.einsum("i,j,ij,ijk->k", b_u, b_v, weights, control_values)
    return weighted / np.einsum("i,j,ij->", b_u, b_v, weights)


@KratosUnittest.skipIfApplicationsNotAvailable("LinearSolversApplication")
class TestIgaBezierVtuOutputProcess(KratosUnittest.TestCase):

    @classmethod
    def setUpClass(cls):
        cls.folder = tempfile.TemporaryDirectory()
        roof_inputs = RefinementInputs(SCORDELIS + "local_refinement.json")
        plate_inputs = RefinementInputs(PLATE_WITH_HOLE + "local_refinement.json")
        try:
            roof = RunAnalysis(SCORDELIS + "project_parameters.json", local_ref_file_name=roof_inputs.LocalRefinement("h"))
            cls.roof_vtu, cls.roof_pvd = _WriteOutput(roof, cls.folder.name, "roof", [2], ["DISPLACEMENT", "DISPLACEMENT_Z"])
            cls.roof_free_edge_deflection = cls._Deflection(roof, 0.5, 0.0)

            plate = RunAnalysis(PLATE_WITH_HOLE + "project_parameters.json", local_ref_file_name=plate_inputs.LocalRefinement("h", 2))
            cls.plate_vtu, _ = _WriteOutput(plate, cls.folder.name, "plate", [2], ["DISPLACEMENT"])

            plain = RunAnalysis(PLATE_WITH_HOLE + "project_parameters.json")
            cls.plain_vtu, _ = _WriteOutput(plain, cls.folder.name, "plain", [2], ["DISPLACEMENT"])

            roof_with_hole = RunAnalysis(SCORDELIS + "project_parameters.json", local_ref_file_name=roof_inputs.LocalRefinement("h"),
                                         geometry_file_name=_RoofWithHole(cls.folder.name))
            cls.roof_with_hole_vtu, _ = _WriteOutput(roof_with_hole, cls.folder.name, "roof_with_hole", [2], ["DISPLACEMENT"])
        finally:
            roof_inputs.Cleanup()
            plate_inputs.Cleanup()

    @classmethod
    def tearDownClass(cls):
        cls.folder.cleanup()

    @staticmethod
    def _Deflection(model, u, v):
        model_part = model["IgaModelPart"]
        node_ids, N = model_part.GetGeometry(2).EvaluateShapeFunctionsAtLocalCoordinates(KM.Array3([u, v, 0.0]), 0)
        return sum(N_i * model_part.GetNode(i).GetSolutionStepValue(KM.DISPLACEMENT_Z) for N_i, i in zip(N, node_ids))

    def test_rational_thb_surface(self):
        arrays = _ReadVtu(self.roof_vtu)
        self.assertTrue(np.all(arrays["types"] == bezier_output.VTK_BEZIER_QUADRILATERAL))

        corner_deflections = []
        for p_u, p_v, ids in _BezierCells(arrays):
            points, weights = arrays["Points"][ids], arrays["RationalWeights"][ids]
            # the rational Bezier cells reproduce the exact cylinder of radius 25
            for r in (0.1, 0.4, 0.8):
                for s in (0.2, 0.5, 0.9):
                    x = _EvaluateRationalBezier(points, weights, r, s)
                    self.assertAlmostEqual(np.hypot(x[1], x[2]), 25.0, 9)
            corner_deflections += [arrays["DISPLACEMENT"][ids[i, j], 2] for i in (0, p_u) for j in (0, p_v)]

        # the cell corners interpolate the solution; the free-edge midpoint is a corner
        self.assertAlmostEqual(min(corner_deflections), self.roof_free_edge_deflection, 10)
        self.assertVectorAlmostEqual(arrays["DISPLACEMENT_Z"], arrays["DISPLACEMENT"][:, 2], 12)

        collection = ET.parse(self.roof_pvd).getroot().findall("Collection/DataSet")
        self.assertEqual([data_set.get("file") for data_set in collection], [self.roof_vtu.name])

    def test_trimmed_thb_surface(self):
        arrays = _ReadVtu(self.plate_vtu)
        types = arrays["types"]
        self.assertGreater(np.count_nonzero(types == bezier_output.VTK_BEZIER_QUADRILATERAL), 0)
        self.assertGreater(np.count_nonzero(types == bezier_output.VTK_BEZIER_TRIANGLE), 0)
        # nothing inside the hole of radius 1 (the cut cells follow the trimming curve, tessellated with a
        # chordal tolerance of 1e-3 in the parameter space, i.e. 0.02 here)
        self.assertGreater(np.hypot(arrays["Points"][:, 0], arrays["Points"][:, 1]).min(), 0.97)

    def test_trimmed_curved_surface(self):
        # the cut cells of the curved roof are rational Bezier triangles of degree p + q on the exact cylinder
        arrays = _ReadVtu(self.roof_with_hole_vtu)
        triangles = list(_BezierTriangles(arrays))
        self.assertGreater(len(triangles), 0)
        for n, ids in triangles:
            self.assertEqual(n, 6)
            for r, s in ((0.2, 0.2), (0.6, 0.1), (0.1, 0.5), (1 / 3, 1 / 3)):
                x = _EvaluateRationalBezierTriangle(arrays["Points"][ids], arrays["RationalWeights"][ids], n, r, s)
                self.assertAlmostEqual(np.hypot(x[1], x[2]), 25.0, 9)
                # outside of the hole: x = 50 (u - 0.5), arc angle 80 deg (v - 0.5)
                u, v = x[0] / 50.0 + 0.5, np.degrees(np.arctan2(x[1], x[2])) / 80.0 + 0.5
                self.assertGreater(np.hypot(u - 0.5, v - 0.5), 0.1 - 2e-3)

    def test_nurbs_surface(self):
        arrays = _ReadVtu(self.plain_vtu)
        self.assertGreater(np.count_nonzero(arrays["types"] == bezier_output.VTK_BEZIER_QUADRILATERAL), 0)
        self.assertGreater(np.count_nonzero(arrays["types"] == bezier_output.VTK_BEZIER_TRIANGLE), 0)


if __name__ == '__main__':
    KratosUnittest.main()
