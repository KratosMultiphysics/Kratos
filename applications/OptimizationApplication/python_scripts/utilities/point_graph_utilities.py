from dataclasses import dataclass

import numpy
import scipy.spatial
import KratosMultiphysics as Kratos

# Local edges of linear elements keyed by (local space dimension, number of nodes). Quadrilaterals
# have no diagonals, surface elements (shells, membranes) use their edges, so the graph follows the manifold.
_LOCAL_EDGES = {
    (1, 2): numpy.array([[0, 1]]),
    (2, 3): numpy.array([[0, 1], [1, 2], [2, 0]]),
    (2, 4): numpy.array([[0, 1], [1, 2], [2, 3], [3, 0]]),
    (3, 4): numpy.array([[0, 1], [0, 2], [0, 3], [1, 2], [1, 3], [2, 3]]),
    (3, 8): numpy.array([[0, 1], [1, 2], [2, 3], [3, 0], [4, 5], [5, 6], [6, 7], [7, 4], [0, 4], [1, 5], [2, 6], [3, 7]]),
}

_GRAPH_TYPES = ["mesh_edges", "radius"]
_EDGE_WEIGHTINGS = ["unit", "inverse_distance"]


@dataclass
class PointGraph:
    """Graph of point conditions. Vertex i is the i-th condition of the container, edges are (first[e], second[e])."""
    first_points: numpy.ndarray
    second_points: numpy.ndarray
    edge_lengths: numpy.ndarray
    number_of_points: int

    def NumberOfEdges(self) -> int:
        return self.first_points.size

    def NumberOfIsolatedPoints(self) -> int:
        return self.number_of_points - numpy.unique(numpy.concatenate([self.first_points, self.second_points])).size

    def EdgeWeights(self, edge_weighting: str) -> numpy.ndarray:
        """Edge weights: "unit" gives 1, "inverse_distance" gives 1 / edge length."""
        if edge_weighting == "unit":
            return numpy.ones(self.NumberOfEdges())
        if edge_weighting == "inverse_distance":
            return 1.0 / self.edge_lengths
        raise RuntimeError(f"Unsupported edge_weighting \"{edge_weighting}\". Supported: " + ", ".join(_EDGE_WEIGHTINGS) + ".")


def _NodeRows(model_part: Kratos.ModelPart) -> 'tuple[numpy.ndarray, numpy.ndarray, numpy.ndarray]':
    """Returns the root node positions, the sorted root node ids and the sorting permutation."""
    root_nodes = model_part.GetRootModelPart().Nodes
    position_ta = Kratos.TensorAdaptors.NodePositionTensorAdaptor(root_nodes, Kratos.Configuration.Initial)
    position_ta.CollectData()
    node_ids = numpy.fromiter((node.Id for node in root_nodes), dtype=numpy.int64, count=len(root_nodes))
    order = numpy.argsort(node_ids)
    return numpy.asarray(position_ta.data), node_ids, order


def _SourceEdges(source: Kratos.ModelPart) -> numpy.ndarray:
    """Node id pairs (E, 2) of the element edges of a model part (its conditions if it has no elements)."""
    container = source.Elements if source.NumberOfElements() > 0 else source.Conditions
    if len(container) == 0:
        return numpy.zeros((0, 2), dtype=numpy.int64)
    first_geometry = next(iter(container)).GetGeometry()
    key = (first_geometry.LocalSpaceDimension(), first_geometry.PointsNumber())
    if key not in _LOCAL_EDGES:
        raise RuntimeError(f"Unsupported geometry for the point graph [ local dimension = {key[0]}, number of nodes = {key[1]}, model part name = \"{source.FullName()}\" ]. Supported: linear lines, triangles, quadrilaterals, tetrahedra and hexahedra.")
    connectivity_ta = Kratos.TensorAdaptors.ConnectivityIdsTensorAdaptor(container)
    connectivity_ta.CollectData()
    connectivity_ids = numpy.asarray(connectivity_ta.data, dtype=numpy.int64)
    if connectivity_ids.shape[1] != key[1]:
        raise RuntimeError(f"Mixed geometries are not supported in \"{source.FullName()}\".")
    return connectivity_ids[:, _LOCAL_EDGES[key]].reshape(-1, 2)


def BuildPointConditionGraph(model_part: Kratos.ModelPart, graph_settings: Kratos.Parameters) -> PointGraph:
    """Builds the graph between the 1-node conditions of a model part (vectorized, serial only).

    graph_settings: "type" is "mesh_edges" (two loaded nodes are neighbours if they share an edge of
    the elements of "model_part_names", default the root model part) or "radius" (distance <= "radius").
    Isolated points are allowed. Raises on distributed model parts, conditions that are not 1-node,
    duplicate nodes, coincident points, a non-positive radius or a graph without edges.
    """
    graph_type = graph_settings["type"].GetString()
    if graph_type not in _GRAPH_TYPES:
        raise RuntimeError(f"Unsupported point graph type \"{graph_type}\". Supported: " + ", ".join(_GRAPH_TYPES) + ".")
    if model_part.IsDistributed():
        raise RuntimeError(f"BuildPointConditionGraph does not support distributed model parts [ model part name = \"{model_part.FullName()}\" ].")
    number_of_points = model_part.NumberOfConditions()
    if number_of_points == 0:
        raise RuntimeError(f"No conditions found in \"{model_part.FullName()}\".")

    connectivity_ta = Kratos.TensorAdaptors.ConnectivityIdsTensorAdaptor(model_part.Conditions)
    connectivity_ta.CollectData()
    connectivity_ids = numpy.asarray(connectivity_ta.data, dtype=numpy.int64)
    if connectivity_ids.shape[1] != 1:
        raise RuntimeError(f"The point graph requires 1-node conditions [ model part name = \"{model_part.FullName()}\", number of nodes = {connectivity_ids.shape[1]} ].")
    point_node_ids = connectivity_ids.ravel()
    if numpy.unique(point_node_ids).size != number_of_points:
        raise RuntimeError(f"Found conditions sharing the same node in \"{model_part.FullName()}\".")

    positions, root_node_ids, order = _NodeRows(model_part)
    point_positions = positions[order[numpy.searchsorted(root_node_ids[order], point_node_ids)]]
    extent = max(float(numpy.ptp(point_positions, axis=0).max()) if number_of_points > 1 else 0.0, 1.0)
    tree = scipy.spatial.cKDTree(point_positions)
    if len(tree.query_pairs(1e-12 * extent)) > 0:
        raise RuntimeError(f"Found coincident points in \"{model_part.FullName()}\".")

    if graph_type == "radius":
        radius = graph_settings["radius"].GetDouble()
        if radius <= 0.0:
            raise RuntimeError("The point graph type \"radius\" requires a positive \"radius\".")
        pairs = numpy.array(sorted(tree.query_pairs(radius)), dtype=numpy.int64).reshape(-1, 2)
        first, second = pairs[:, 0], pairs[:, 1]
    else:
        model = model_part.GetModel()
        source_names = graph_settings["model_part_names"].GetStringArray()
        sources = [model_part.GetRootModelPart()] if len(source_names) == 0 else [model.GetModelPart(name) for name in source_names]
        edges = numpy.concatenate([_SourceEdges(source) for source in sources])
        point_of_node = {int(node_id): i for i, node_id in enumerate(point_node_ids)}
        loaded = numpy.isin(edges, point_node_ids).all(axis=1)
        edges = numpy.unique(numpy.sort(edges[loaded], axis=1), axis=0)
        first = numpy.fromiter((point_of_node[int(i)] for i in edges[:, 0]), dtype=numpy.int64, count=edges.shape[0])
        second = numpy.fromiter((point_of_node[int(i)] for i in edges[:, 1]), dtype=numpy.int64, count=edges.shape[0])

    if first.size == 0:
        raise RuntimeError(f"The point graph of \"{model_part.FullName()}\" has no edges [ type = \"{graph_type}\" ].")
    edge_lengths = numpy.linalg.norm(point_positions[first] - point_positions[second], axis=1)
    return PointGraph(first, second, edge_lengths, number_of_points)
