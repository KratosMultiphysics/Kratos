# Importing the Kratos Library
import KratosMultiphysics as KM
import KratosMultiphysics.IgaApplication
import numpy as np
from math import comb
from pathlib import Path
import base64
import xml.etree.ElementTree as ET

VTK_TRIANGLE = 5
VTK_BEZIER_QUADRILATERAL = 77


def Factory(settings, model):
    return IgaBezierVtuOutputProcess(model, settings["Parameters"])


class IgaBezierVtuOutputProcess(KM.OutputProcess):
    """Writes BRep surfaces (NURBS or locally refined, e.g. THB) as VTK Bezier cells (.vtu, one file per output step
    plus a .pvd collection). Every knot span / active cell that is not cut by the trimming curves is written as a rational
    Bezier quadrilateral of its own degree, i.e. geometry and nodal fields are represented exactly. Cells cut by the
    trimming curves are written as linear triangles of their triangulation, cells outside the trimmed domain are skipped.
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
            point_data[var.Name()] = self.__EvaluateField(var)
        _WriteVtu(file_name, self._layout, point_data)

        # collection file for the time series
        time = float(self.model_part.ProcessInfo[KM.TIME])
        self.pvd_entries.append((time, file_name.name))
        _WritePvd(self.output_file_name.with_suffix(".pvd"), self.pvd_entries)

        self.printed_step_count += 1
        self.__controller.Update()

    def __BuildLayout(self):
        """Output points and cells. Bezier cells store the sample points (with shape function data) and the
        Bernstein inversion needed to turn sampled values into Bezier control values."""
        points, weights, connectivity, offsets, types, degrees = [], [], [], [], [], []
        samples = []  # per output cell: ("bezier", p_u, p_v, [(nodes, N)], W) or ("linear", [(nodes, N)])

        for brep_id in self.brep_surface_ids:
            brep = self.model_part.GetGeometry(brep_id)
            weight_by_node_id = brep.GetLocalRefinedSurface().WeightsByNodeId() \
                if hasattr(brep, "GetLocalRefinedSurface") else brep.WeightsByNodeId()

            for (u0, u1, v0, v1), (p_u, p_v) in _CellsWithDegrees(brep):
                if abs(u1 - u0) < 1e-12 or abs(v1 - v0) < 1e-12:
                    continue

                is_cut, triangles = brep.ComputeSpanTriangulationLocalSpace(u0, u1, v0, v1)

                if not is_cut:
                    # (p+1) x (q+1) equidistant samples of W x and W, converted to Bezier control values
                    grid = [[self.__ShapeFunctionData(brep, u, v)
                             for v in np.linspace(v0, v1, p_v + 1)] for u in np.linspace(u0, u1, p_u + 1)]
                    W = np.array([[_Denominator(nodes, N, weight_by_node_id) for nodes, N in row] for row in grid])
                    X = np.array([[_Interpolate(nodes, N, lambda node: (node.X0, node.Y0, node.Z0)) for nodes, N in row]
                                  for row in grid])
                    W_bezier = self.__ToBezier(W, p_u, p_v)
                    X_bezier = np.stack([self.__ToBezier(W * X[..., c], p_u, p_v) for c in range(3)], axis=-1) \
                        / W_bezier[..., np.newaxis]

                    offsets_cell = len(points)
                    for (i, j) in _TensorIndexToVtk(p_u, p_v):
                        points.append(X_bezier[i, j])
                        weights.append(W_bezier[i, j])
                    connectivity.extend(range(offsets_cell, len(points)))
                    types.append(VTK_BEZIER_QUADRILATERAL)
                    degrees.append((p_u, p_v, 0))
                    samples.append(("bezier", p_u, p_v, grid, W))
                    offsets.append(len(connectivity))
                else:
                    # cut cell: linear triangles of the trimmed part (none if the cell lies outside)
                    for triangle in triangles:
                        vertex_data = [self.__ShapeFunctionData(brep, triangle[k, 0], triangle[k, 1]) for k in range(3)]
                        offsets_cell = len(points)
                        for nodes, N in vertex_data:
                            points.append(_Interpolate(nodes, N, lambda node: (node.X0, node.Y0, node.Z0)))
                            weights.append(1.0)
                        connectivity.extend(range(offsets_cell, len(points)))
                        types.append(VTK_TRIANGLE)
                        degrees.append((1, 1, 0))
                        samples.append(("linear", vertex_data))
                        offsets.append(len(connectivity))

        if len(types) == 0:
            raise RuntimeError(
                f"No cells were generated for the Bezier VTU output of brep_surface_ids={self.brep_surface_ids}."
            )

        return {
            "points": np.array(points, dtype=np.float64),
            "weights": np.array(weights, dtype=np.float64),
            "connectivity": np.array(connectivity, dtype=np.int64),
            "offsets": np.array(offsets, dtype=np.int64),
            "types": np.array(types, dtype=np.uint8),
            "degrees": np.array(degrees, dtype=np.int32),
            "samples": samples,
        }

    def __EvaluateField(self, variable):
        """Nodal field at the output points: Bezier control values of W f / W for Bezier cells, point values otherwise."""
        values = []
        for sample in self._layout["samples"]:
            if sample[0] == "bezier":
                _, p_u, p_v, grid, W = sample
                f = np.array([[_AsVector(_Interpolate(nodes, N, lambda node: node.GetSolutionStepValue(variable)))
                               for nodes, N in row] for row in grid])
                W_bezier = self.__ToBezier(W, p_u, p_v)
                f_bezier = np.stack([self.__ToBezier(W * f[..., c], p_u, p_v) for c in range(f.shape[-1])], axis=-1) \
                    / W_bezier[..., np.newaxis]
                values.extend(f_bezier[i, j] for (i, j) in _TensorIndexToVtk(p_u, p_v))
            else:
                values.extend(_AsVector(_Interpolate(nodes, N, lambda node: node.GetSolutionStepValue(variable)))
                              for nodes, N in sample[1])
        values = np.array(values, dtype=np.float64)
        return values[:, 0] if values.shape[1] == 1 else values

    def __ShapeFunctionData(self, brep, u, v):
        local_coordinates = KM.Array3([float(u), float(v), 0.0])
        node_ids, N = brep.EvaluateShapeFunctionsAtLocalCoordinates(local_coordinates, 0)
        if len(node_ids) == 0:
            raise RuntimeError(f"No active control points found for geometry {brep.Id} at ({u}, {v}).")
        return [self.model_part.GetNode(node_id) for node_id in node_ids], np.array(N)

    def __ToBezier(self, sampled_values, p_u, p_v):
        """Bezier control values from values sampled at (p_u+1) x (p_v+1) equidistant points."""
        return self.__BernsteinInverse(p_u) @ sampled_values @ self.__BernsteinInverse(p_v).T

    def __BernsteinInverse(self, p):
        if p not in self._bernstein_inv_cache:
            t = np.linspace(0.0, 1.0, p + 1)
            M = np.array([[comb(p, i) * t[k] ** i * (1.0 - t[k]) ** (p - i) for i in range(p + 1)] for k in range(p + 1)])
            self._bernstein_inv_cache[p] = np.linalg.inv(M)
        return self._bernstein_inv_cache[p]


def _CellsWithDegrees(brep):
    """Knot span cells (u0, u1, v0, v1) with their degrees (p, q): the active cells of a locally refined surface
    (degree of the level of each cell), the knot spans of a NURBS surface otherwise."""
    if hasattr(brep, "GetLocalRefinedSurface"):
        levels = brep.GetLocalRefinedSurface().Levels()
        level_spans = [(int(level.DegreeU), int(level.DegreeV),
                        _UniqueBreakpoints(level.KnotsU), _UniqueBreakpoints(level.KnotsV)) for level in levels]
        cells = []
        for (u0, u1, v0, v1) in brep.GetActiveCells():
            # finest level containing the cell as a knot span
            for p_u, p_v, spans_u, spans_v in reversed(level_spans):
                if _HasSpan(spans_u, u0, u1) and _HasSpan(spans_v, v0, v1):
                    cells.append(((u0, u1, v0, v1), (p_u, p_v)))
                    break
            else:
                raise RuntimeError(
                    f"Could not locate the active cell ({u0}, {u1}) x ({v0}, {v1}) in the knot spans "
                    f"of any level of brep {brep.Id}.")
        return cells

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


def _HasSpan(unique_knots, a, b, tolerance=1e-10):
    return any(abs(unique_knots[i] - a) <= tolerance and abs(unique_knots[i + 1] - b) <= tolerance
               for i in range(len(unique_knots) - 1))


def _Interpolate(nodes, N, value_of_node):
    return sum(N_i * np.array(value_of_node(node), dtype=float) for N_i, node in zip(N, nodes))


def _Denominator(nodes, N, weight_by_node_id):
    """NURBS denominator W from the rational basis R_i = w_i B_i / W: sum(R_i / w_i) = 1 / W."""
    return 1.0 / sum(N_i / weight_by_node_id.get(node.Id, 1.0) for N_i, node in zip(N, nodes))


def _AsVector(value):
    return np.atleast_1d(np.asarray(value, dtype=float))


def _TensorIndexToVtk(p_u, p_v):
    """Order of the (p_u+1) x (p_v+1) Bezier control points of a VTK Bezier quadrilateral."""
    order = [(0, 0), (p_u, 0), (p_u, p_v), (0, p_v)]
    order += [(i, 0) for i in range(1, p_u)]               # edge 0: +u
    order += [(p_u, j) for j in range(1, p_v)]             # edge 1: +v
    order += [(i, p_v) for i in range(1, p_u)]             # edge 2: +u (VTK orders all edges in +u / +v)
    order += [(0, j) for j in range(1, p_v)]               # edge 3: +v
    order += [(i, j) for j in range(1, p_v) for i in range(1, p_u)]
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
