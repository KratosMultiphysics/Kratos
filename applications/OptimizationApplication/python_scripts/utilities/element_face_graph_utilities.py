from dataclasses import dataclass

import numpy
import KratosMultiphysics as Kratos

# Local faces (sides) of linear elements keyed by (local space dimension, number of nodes).
# Surface elements (shells, membranes) use their edges, so the graph follows the manifold.
_LOCAL_FACES = {
    (2, 3): numpy.array([[0, 1], [1, 2], [2, 0]]),
    (2, 4): numpy.array([[0, 1], [1, 2], [2, 3], [3, 0]]),
    (3, 4): numpy.array([[0, 1, 2], [0, 1, 3], [1, 2, 3], [0, 2, 3]]),
    (3, 8): numpy.array([[0, 1, 2, 3], [4, 5, 6, 7], [0, 1, 5, 4], [1, 2, 6, 5], [2, 3, 7, 6], [3, 0, 4, 7]]),
}


@dataclass
class ElementFaceGraph:
    """Interior faces of an element container. Indices refer to the element order of the container."""
    element_measures: numpy.ndarray
    first_elements: numpy.ndarray
    second_elements: numpy.ndarray
    face_measures: numpy.ndarray
    centroid_distances: numpy.ndarray
    number_of_boundary_faces: int

    def NumberOfElements(self) -> int:
        return self.element_measures.size

    def NumberOfInteriorFaces(self) -> int:
        return self.first_elements.size


def _FaceMeasures(coordinates: numpy.ndarray) -> numpy.ndarray:
    """Measures of faces given as (faces, nodes per face, 3) coordinates: edge lengths, triangle or quad areas."""
    nodes_per_face = coordinates.shape[1]
    if nodes_per_face == 2:
        return numpy.linalg.norm(coordinates[:, 1] - coordinates[:, 0], axis=1)
    def TriangleArea(a, b, c):
        return 0.5 * numpy.linalg.norm(numpy.cross(b - a, c - a), axis=1)
    if nodes_per_face == 3:
        return TriangleArea(coordinates[:, 0], coordinates[:, 1], coordinates[:, 2])
    # planar or mildly warped quads, split along the 0-2 diagonal
    return TriangleArea(coordinates[:, 0], coordinates[:, 1], coordinates[:, 2]) + TriangleArea(coordinates[:, 0], coordinates[:, 2], coordinates[:, 3])


def BuildElementFaceGraph(model_part: Kratos.ModelPart) -> ElementFaceGraph:
    """Builds the interior-face graph of the elements of a model part (vectorized, serial only).

    Two elements are neighbours if they share a full face (an edge for surface elements). Faces seen
    once are boundary faces; faces shared by more than two elements (non-manifold junctions) raise,
    because the two-point jump operator is undefined there.
    """
    if model_part.IsDistributed():
        raise RuntimeError(f"BuildElementFaceGraph does not support distributed model parts [ model part name = \"{model_part.FullName()}\" ].")
    number_of_elements = model_part.NumberOfElements()
    if number_of_elements == 0:
        raise RuntimeError(f"No elements found in \"{model_part.FullName()}\".")

    first_geometry = next(iter(model_part.Elements)).GetGeometry()
    key = (first_geometry.LocalSpaceDimension(), first_geometry.PointsNumber())
    if key not in _LOCAL_FACES:
        raise RuntimeError(f"Unsupported element geometry for the face graph [ local dimension = {key[0]}, number of nodes = {key[1]}, model part name = \"{model_part.FullName()}\" ]. Supported: linear triangles, quadrilaterals, tetrahedra and hexahedra.")
    local_faces = _LOCAL_FACES[key]

    connectivity_ta = Kratos.TensorAdaptors.ConnectivityIdsTensorAdaptor(model_part.Elements)
    connectivity_ta.CollectData()
    connectivity_ids = numpy.asarray(connectivity_ta.data, dtype=numpy.int64)
    if connectivity_ids.shape[1] != key[1]:
        raise RuntimeError(f"Mixed element geometries are not supported in \"{model_part.FullName()}\".")

    # node ids -> rows of the coordinate array (the elements may use nodes from the root model part)
    root_nodes = model_part.GetRootModelPart().Nodes
    position_ta = Kratos.TensorAdaptors.NodePositionTensorAdaptor(root_nodes, Kratos.Configuration.Initial)
    position_ta.CollectData()
    positions = numpy.asarray(position_ta.data)
    node_ids = numpy.fromiter((node.Id for node in root_nodes), dtype=numpy.int64, count=len(root_nodes))
    order = numpy.argsort(node_ids)
    rows = order[numpy.searchsorted(node_ids[order], connectivity_ids)]
    element_coordinates = positions[rows]                                   # (elements, nodes, 3)

    measure_ta = Kratos.TensorAdaptors.GeometryMetricsTensorAdaptor(model_part.Elements, Kratos.TensorAdaptors.GeometryMetricsTensorAdaptor.Metric.DomainSize)
    measure_ta.CollectData()
    element_measures = numpy.asarray(measure_ta.data, dtype=numpy.float64).ravel().copy()
    centroids = element_coordinates.mean(axis=1)

    faces_per_element = local_faces.shape[0]
    face_ids = connectivity_ids[:, local_faces].reshape(-1, local_faces.shape[1])   # unsorted, keeps quad orientation
    face_rows = rows[:, local_faces].reshape(-1, local_faces.shape[1])
    face_owner = numpy.repeat(numpy.arange(number_of_elements), faces_per_element)

    _, inverse, counts = numpy.unique(numpy.sort(face_ids, axis=1), axis=0, return_inverse=True, return_counts=True)
    inverse = inverse.ravel()
    if numpy.any(counts > 2):
        raise RuntimeError(f"Found faces shared by more than two elements in \"{model_part.FullName()}\" (non-manifold mesh).")

    grouped = numpy.argsort(inverse, kind="stable")
    starts = numpy.cumsum(counts) - counts
    interior = numpy.flatnonzero(counts == 2)
    first_occurrence = grouped[starts[interior]]
    second_occurrence = grouped[starts[interior] + 1]

    first_elements = face_owner[first_occurrence]
    second_elements = face_owner[second_occurrence]
    face_measures = _FaceMeasures(positions[face_rows[first_occurrence]])
    centroid_distances = numpy.linalg.norm(centroids[first_elements] - centroids[second_elements], axis=1)
    if numpy.any(centroid_distances <= 0.0):
        raise RuntimeError(f"Found neighbouring elements with coinciding centroids in \"{model_part.FullName()}\".")

    return ElementFaceGraph(element_measures, first_elements, second_elements, face_measures, centroid_distances, int(numpy.count_nonzero(counts == 1)))
