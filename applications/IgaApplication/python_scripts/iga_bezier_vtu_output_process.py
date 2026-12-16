# Importing the Kratos Library
import KratosMultiphysics as KM
import KratosMultiphysics.IgaApplication
import numpy as np
from math import comb, factorial
from pathlib import Path
import base64
import xml.etree.ElementTree as ET

VTK_BEZIER_TRIANGLE = 76
VTK_BEZIER_QUADRILATERAL = 77


def Factory(settings, model):
    return IgaBezierVtuOutputProcess(model, settings["Parameters"])


class IgaBezierVtuOutputProcess(KM.OutputProcess):
    """Writes BRep surfaces (NURBS or locally refined, e.g. THB) as VTK Bezier cells (.vtu, one file per output step
    plus a .pvd collection). Every knot span / active cell that is not cut by the trimming curves is written as a rational
    Bezier quadrilateral of its own degree, i.e. geometry and nodal fields are represented exactly. Cells cut by the
    trimming curves are written as rational Bezier triangles of degree p + q over the triangles of their parametric
    triangulation, which represent the surface and the fields exactly as well (the trimmed boundary follows the
    tessellated trimming curve). Cells outside the trimmed domain are skipped.
    Requires ParaView 5.6 or newer (Bezier cells)."""

    def __init__(self, model, params):
        KM.OutputProcess.__init__(self)
        default_parameters = KM.Parameters("""{
            "output_file_name"                    : "",
            "brep_surface_ids"                    : [],
            "model_part_name"                     : "",
            "nodal_solution_step_data_variables"  : [],
            "output_control_type"                 : "step",
            "output_frequency"                    : 1,
            "output_interval"                     : 0.0,
            "interval"                            : [0.0, "End"]
        }""")
        params.ValidateAndAssignDefaults(default_parameters)

        self.model = model
        self.settings = params
        self.model_part = model[params["model_part_name"].GetString()]
        self.output_file_name = Path(params["output_file_name"].GetString()).with_suffix("")
        self.brep_surface_ids = [
            params["brep_surface_ids"][i].GetInt()
            for i in range(params["brep_surface_ids"].size())
        ]
        self.nodal_variables = [
            KM.KratosGlobals.GetVariable(params["nodal_solution_step_data_variables"][i].GetString())
            for i in range(params["nodal_solution_step_data_variables"].size())
        ]
        for var in self.nodal_variables:
            if not self.model_part.HasNodalSolutionStepVariable(var):
                raise Exception(
                    f"Variable '{var.Name()}' is not in the model part. "
                    f"Make sure to call AddNodalSolutionStepVariable."
                )

        self.printed_step_count = 0
        self.pvd_entries = []
        self._layout = None
        self._nodes = []         # control points used by the output; the sample points refer to their index
        self._node_index = {}
        self._bernstein_inv_cache = {}

    def ExecuteBeforeSolutionLoop(self):
        self.__controller = KM.OutputController(self.model, self.settings)

    def IsOutputStep(self):
        return self.__controller.Evaluate()

    def PrintOutput(self):
        # geometry, cells and shape function data do not change over time and are computed once
        if self._layout is None:
            self._layout = self.__BuildLayout()

        file_name = self.output_file_name.parent / f"{self.output_file_name.name}_{self.printed_step_count}.vtu"
        point_data = {"RationalWeights": self._layout["weights"]}
        for var in self.nodal_variables:
            nodal_values = np.array([np.atleast_1d(node.GetSolutionStepValue(var)) for node in self._nodes], dtype=float)
            values = np.concatenate([self.__ToBezierCell(cell, nodal_values)[0] for cell in self._layout["cells"]])
            point_data[var.Name()] = values[:, 0] if values.shape[1] == 1 else values
        _WriteVtu(file_name, self._layout, point_data)

        # collection file for the time series
        time = float(self.model_part.ProcessInfo[KM.TIME])
        self.pvd_entries.append((time, file_name.name))
        _WritePvd(self.output_file_name.with_suffix(".pvd"), self.pvd_entries)

        self.printed_step_count += 1
        self.__controller.Update()

    def __BuildLayout(self):
        """Cells of all BRep surfaces with their sample points, then the Bezier control points and weights."""
        weight_by_node_id = {}
        cells = []  # (vtk type, degrees, sample points [(control point indices, shape function values)])

        for brep_id in self.brep_surface_ids:
            brep = self.model_part.GetGeometry(brep_id)
            weight_by_node_id.update(brep.GetLocalRefinedSurface().WeightsByNodeId()
                                     if hasattr(brep, "GetLocalRefinedSurface") else brep.WeightsByNodeId())

            for (u0, u1, v0, v1), (p_u, p_v) in _CellsWithDegrees(brep):
                if abs(u1 - u0) < 1e-12 or abs(v1 - v0) < 1e-12:
                    continue

                is_cut, triangles = brep.ComputeSpanTriangulationLocalSpace(u0, u1, v0, v1)

                if not is_cut:
                    # (p+1) x (q+1) equidistant samples (u-major), converted to the Bezier control values
                    samples = [self.__Sample(brep, u, v)
                               for u in np.linspace(u0, u1, p_u + 1) for v in np.linspace(v0, v1, p_v + 1)]
                    cells.append((VTK_BEZIER_QUADRILATERAL, (p_u, p_v), samples))
                else:
                    # cut cell: one Bezier triangle of degree p + q per triangle of the parametric triangulation of the
                    # trimmed part (none if the cell lies outside); a straight triangle in the parameter space is mapped
                    # to a rational surface triangle of degree p + q, sampled at the lattice points of the triangle
                    n = p_u + p_v
                    for triangle in triangles:
                        corner_0, corner_1, corner_2 = (np.array([triangle[k, 0], triangle[k, 1]]) for k in range(3))
                        samples = [self.__Sample(brep, *(corner_0 + (b0 * (corner_1 - corner_0) + b1 * (corner_2 - corner_0)) / n))
                                   for b0, b1, _ in _TriangleIndexToVtk(n)]
                        cells.append((VTK_BEZIER_TRIANGLE, (n, n), samples))

        if len(cells) == 0:
            raise RuntimeError(
                f"No cells were generated for the Bezier VTU output of brep_surface_ids={self.brep_surface_ids}."
            )

        # NURBS denominator W = 1 / sum(R_i / w_i) at the samples (rational basis R_i = w_i B_i / W)
        inverse_weights = np.array([1.0 / weight_by_node_id.get(node.Id, 1.0) for node in self._nodes])
        initial_coordinates = np.array([[node.X0, node.Y0, node.Z0] for node in self._nodes])
        layout_cells = []
        points, weights, types, degrees, offsets = [], [], [], [], []
        for vtk_type, cell_degrees, samples in cells:
            W = np.array([1.0 / (N @ inverse_weights[rows]) for rows, N in samples])
            cell = {"type": vtk_type, "degrees": cell_degrees, "samples": samples, "W": W}
            cell_points, cell_weights = self.__ToBezierCell(cell, initial_coordinates)
            layout_cells.append(cell)
            points.append(cell_points)
            weights.append(cell_weights)
            types.append(vtk_type)
            degrees.append((*cell_degrees, 0))
            offsets.append(sum(len(p) for p in points))

        return {
            "points": np.concatenate(points),
            "weights": np.concatenate(weights),
            "connectivity": np.arange(offsets[-1], dtype=np.int64),
            "offsets": np.array(offsets, dtype=np.int64),
            "types": np.array(types, dtype=np.uint8),
            "degrees": np.array(degrees, dtype=np.int32),
            "cells": layout_cells,
        }

    def __ToBezierCell(self, cell, nodal_values):
        """Bezier control values (VTK order) of a nodal quantity on a cell, and the Bezier weights:
        the samples of W * value are converted to Bezier coefficients and divided by those of W."""
        W = cell["W"]
        values = np.array([N @ nodal_values[rows] for rows, N in cell["samples"]])
        if cell["type"] == VTK_BEZIER_QUADRILATERAL:
            p_u, p_v = cell["degrees"]
            shape = (p_u + 1, p_v + 1)
            W_bezier = self.__ToBezier(W.reshape(shape), p_u, p_v)
            weighted = np.stack([self.__ToBezier((W * values[:, c]).reshape(shape), p_u, p_v)
                                 for c in range(values.shape[1])], axis=-1)
            order = _TensorIndexToVtk(p_u, p_v)
            W_bezier = np.array([W_bezier[i, j] for i, j in order])
            weighted = np.array([weighted[i, j] for i, j in order])
        else:
            n = cell["degrees"][0]
            W_bezier = self.__TriangleBernsteinInverse(n) @ W
            weighted = self.__TriangleBernsteinInverse(n) @ (W[:, np.newaxis] * values)
        return weighted / W_bezier[:, np.newaxis], W_bezier

    def __Sample(self, brep, u, v):
        """Control point indices and shape function values at the local coordinates (u, v)."""
        node_ids, N = brep.EvaluateShapeFunctionsAtLocalCoordinates(KM.Array3([float(u), float(v), 0.0]), 0)
        if len(node_ids) == 0:
            raise RuntimeError(f"No active control points found for geometry {brep.Id} at ({u}, {v}).")
        rows = []
        for node_id in node_ids:
            if node_id not in self._node_index:
                self._node_index[node_id] = len(self._nodes)
                self._nodes.append(self.model_part.GetNode(node_id))
            rows.append(self._node_index[node_id])
        return np.array(rows, dtype=np.int64), np.array(N)

    def __ToBezier(self, sampled_values, p_u, p_v):
        """Bezier control values from values sampled at (p_u+1) x (p_v+1) equidistant points."""
        return self.__BernsteinInverse(p_u) @ sampled_values @ self.__BernsteinInverse(p_v).T

    def __TriangleBernsteinInverse(self, n):
        """Bezier control values of a degree-n triangle from values at its lattice points (both in VTK order)."""
        key = ("triangle", n)
        if key not in self._bernstein_inv_cache:
            lattice = _TriangleIndexToVtk(n)
            M = np.array([[factorial(n) / (factorial(i) * factorial(j) * factorial(k))
                           * (a / n) ** i * (b / n) ** j * (c / n) ** k for i, j, k in lattice] for a, b, c in lattice])
            self._bernstein_inv_cache[key] = np.linalg.inv(M)
        return self._bernstein_inv_cache[key]

    def __BernsteinInverse(self, p):
        if p not in self._bernstein_inv_cache:
            t = np.linspace(0.0, 1.0, p + 1)
            M = np.array([[comb(p, i) * t[k] ** i * (1.0 - t[k]) ** (p - i) for i in range(p + 1)] for k in range(p + 1)])
            self._bernstein_inv_cache[p] = np.linalg.inv(M)
        return self._bernstein_inv_cache[p]


def _CellsWithDegrees(brep):
    """Knot span cells (u0, u1, v0, v1) with their degrees (p, q): the active cells of a locally refined surface
    (degrees of the level of each cell), the knot spans of a NURBS surface otherwise."""
    if hasattr(brep, "GetActiveCellsWithDegrees"):
        return [(tuple(cell), tuple(degrees)) for cell, degrees in brep.GetActiveCellsWithDegrees()]

    spans_u = _UniqueBreakpoints(brep.KnotsU())
    spans_v = _UniqueBreakpoints(brep.KnotsV())
    degrees = (brep.PolynomialDegree(0), brep.PolynomialDegree(1))
    return [((spans_u[i], spans_u[i + 1], spans_v[j], spans_v[j + 1]), degrees)
            for j in range(len(spans_v) - 1) for i in range(len(spans_u) - 1)]


def _UniqueBreakpoints(knots, tolerance=1e-10):
    out = []
    for k in knots:
        k = float(k)
        if not out or k - out[-1] > tolerance:
            out.append(k)
    return out


def _TensorIndexToVtk(p_u, p_v):
    """Order of the (p_u+1) x (p_v+1) Bezier control points of a VTK Bezier quadrilateral."""
    order = [(0, 0), (p_u, 0), (p_u, p_v), (0, p_v)]
    order += [(i, 0) for i in range(1, p_u)]               # edge 0: +u
    order += [(p_u, j) for j in range(1, p_v)]             # edge 1: +v
    order += [(i, p_v) for i in range(1, p_u)]             # edge 2: +u (VTK orders all edges in +u / +v)
    order += [(0, j) for j in range(1, p_v)]               # edge 3: +v
    order += [(i, j) for j in range(1, p_v) for i in range(1, p_u)]
    return order


def _TriangleIndexToVtk(n):
    """Barycentric indices (b0, b1, b2), b0 + b1 + b2 = n, of the control points of a VTK Bezier triangle of degree n
    in VTK order: vertices, edges 0-1, 1-2, 2-0, then the interior recursively. The point (b0, b1, b2) lies at the
    parametric position (b0, b1) / n."""
    if n == 0:
        return [(0, 0, 0)]
    order = [(0, 0, n), (n, 0, 0), (0, n, 0)]
    order += [(i, 0, n - i) for i in range(1, n)]
    order += [(n - i, i, 0) for i in range(1, n)]
    order += [(0, n - i, i) for i in range(1, n)]
    if n >= 3:
        order += [(i + 1, j + 1, k + 1) for i, j, k in _TriangleIndexToVtk(n - 3)]
    return order


def _Base64(array):
    data = np.ascontiguousarray(array).tobytes()
    return base64.b64encode(np.uint64(len(data)).tobytes() + data).decode("ascii")


def _DataArray(parent, array, name, vtk_type, number_of_components=1):
    element = ET.SubElement(parent, "DataArray", type=vtk_type, Name=name, format="binary")
    if number_of_components > 1:
        element.set("NumberOfComponents", str(number_of_components))
    element.text = _Base64(array)


def _WriteVtu(file_name, layout, point_data):
    root = ET.Element("VTKFile", type="UnstructuredGrid", version="1.0", byte_order="LittleEndian", header_type="UInt64")
    piece = ET.SubElement(ET.SubElement(root, "UnstructuredGrid"), "Piece",
                          NumberOfPoints=str(len(layout["points"])), NumberOfCells=str(len(layout["types"])))

    pd = ET.SubElement(piece, "PointData", RationalWeights="RationalWeights")
    for name, values in point_data.items():
        _DataArray(pd, values, name, "Float64", 1 if values.ndim == 1 else values.shape[1])

    cd = ET.SubElement(piece, "CellData", HigherOrderDegrees="HigherOrderDegrees")
    _DataArray(cd, layout["degrees"], "HigherOrderDegrees", "Int32", 3)

    _DataArray(ET.SubElement(piece, "Points"), layout["points"], "Points", "Float64", 3)

    cells = ET.SubElement(piece, "Cells")
    _DataArray(cells, layout["connectivity"], "connectivity", "Int64")
    _DataArray(cells, layout["offsets"], "offsets", "Int64")
    _DataArray(cells, layout["types"], "types", "UInt8")

    ET.ElementTree(root).write(file_name, xml_declaration=True, encoding="utf-8")


def _WritePvd(file_name, entries):
    root = ET.Element("VTKFile", type="Collection", version="0.1", byte_order="LittleEndian")
    collection = ET.SubElement(root, "Collection")
    for time, vtu_file_name in entries:
        ET.SubElement(collection, "DataSet", timestep=repr(time), group="", part="0", file=vtu_file_name)
    ET.ElementTree(root).write(file_name, xml_declaration=True, encoding="utf-8")
