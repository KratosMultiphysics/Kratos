import math
import numpy

import KratosMultiphysics as Kratos
import KratosMultiphysics.KratosUnittest as kratos_unittest
from KratosMultiphysics.OptimizationApplication.utilities.element_face_graph_utilities import BuildElementFaceGraph


class TestElementFaceGraphUtilities(kratos_unittest.TestCase):
    def setUp(self) -> None:
        self.model = Kratos.Model()

    def __CreateModelPart(self, name: str, nodes: 'list[tuple[int, float, float, float]]', element_name: str, connectivities: 'list[list[int]]') -> Kratos.ModelPart:
        model_part = self.model.CreateModelPart(name)
        for node_id, x, y, z in nodes:
            model_part.CreateNewNode(node_id, x, y, z)
        properties = model_part.CreateNewProperties(1)
        for i, connectivity in enumerate(connectivities):
            model_part.CreateNewElement(element_name, i + 1, connectivity, properties)
        return model_part

    def __QuadGrid(self, name: str, nx: int, ny: int, node_id_stride: int = 1) -> Kratos.ModelPart:
        node_id = lambda i, j: node_id_stride * (j * (nx + 1) + i) + 7
        nodes = [(node_id(i, j), float(i), float(j), 0.0) for j in range(ny + 1) for i in range(nx + 1)]
        connectivities = [[node_id(i, j), node_id(i + 1, j), node_id(i + 1, j + 1), node_id(i, j + 1)] for j in range(ny) for i in range(nx)]
        return self.__CreateModelPart(name, nodes, "Element2D4N", connectivities)

    def test_QuadGrid(self):
        # non-contiguous node ids check the id -> coordinate mapping
        graph = BuildElementFaceGraph(self.__QuadGrid("quads", 2, 2, 3))
        self.assertEqual(graph.NumberOfElements(), 4)
        self.assertEqual(graph.NumberOfInteriorFaces(), 4)
        self.assertEqual(graph.number_of_boundary_faces, 8)
        self.assertVectorAlmostEqual(graph.face_measures, numpy.ones(4))
        self.assertVectorAlmostEqual(graph.centroid_distances, numpy.ones(4))
        self.assertVectorAlmostEqual(graph.element_measures, numpy.ones(4))
        pairs = sorted(tuple(sorted(p)) for p in zip(graph.first_elements, graph.second_elements))
        self.assertEqual(pairs, [(0, 1), (0, 2), (1, 3), (2, 3)])

    def test_StepFieldTotalVariation(self):
        graph = BuildElementFaceGraph(self.__QuadGrid("quads", 4, 4))
        z = numpy.array([1.0 if i < 2 else 0.0 for j in range(4) for i in range(4)])
        tv = numpy.sum(graph.face_measures * numpy.abs(z[graph.first_elements] - z[graph.second_elements]))
        self.assertAlmostEqual(tv, 4.0)  # interface length

    def test_Triangles(self):
        model_part = self.__CreateModelPart("triangles", [(1, 0, 0, 0), (2, 1, 0, 0), (3, 1, 1, 0), (4, 0, 1, 0)], "Element2D3N", [[1, 2, 3], [1, 3, 4]])
        graph = BuildElementFaceGraph(model_part)
        self.assertEqual(graph.NumberOfInteriorFaces(), 1)
        self.assertEqual(graph.number_of_boundary_faces, 4)
        self.assertAlmostEqual(graph.face_measures[0], math.sqrt(2.0))
        self.assertAlmostEqual(graph.centroid_distances[0], math.sqrt(2.0) / 3.0)
        self.assertVectorAlmostEqual(graph.element_measures, [0.5, 0.5])

    def test_FoldedShellStrip(self):
        # surface triangles in 3D (as shells) share edges; the graph follows the manifold
        model_part = self.__CreateModelPart("shell", [(1, 0, 0, 0), (2, 1, 0, 0), (3, 0, 1, 0), (4, 1, 1, 1)], "Element3D3N", [[1, 2, 3], [2, 4, 3]])
        graph = BuildElementFaceGraph(model_part)
        self.assertEqual(graph.NumberOfInteriorFaces(), 1)
        self.assertEqual(graph.number_of_boundary_faces, 4)
        self.assertAlmostEqual(graph.face_measures[0], math.sqrt(2.0))
        c1, c2 = numpy.array([1.0, 1.0, 0.0]) / 3.0, numpy.array([2.0, 2.0, 1.0]) / 3.0
        self.assertAlmostEqual(graph.centroid_distances[0], numpy.linalg.norm(c1 - c2))

    def test_Tetrahedra(self):
        nodes = [(1, 0, 0, 0), (2, 1, 0, 0), (3, 0, 1, 0), (4, 0, 0, 1), (5, 1, 1, 1)]
        graph = BuildElementFaceGraph(self.__CreateModelPart("tets", nodes, "Element3D4N", [[1, 2, 3, 4], [2, 3, 4, 5]]))
        self.assertEqual(graph.NumberOfInteriorFaces(), 1)
        self.assertEqual(graph.number_of_boundary_faces, 6)
        self.assertAlmostEqual(graph.face_measures[0], math.sqrt(3.0) / 2.0)

    def test_Hexahedra(self):
        nodes = [(i + 1 + 3 * j + 6 * k, float(i), float(j), float(k)) for k in range(2) for j in range(2) for i in range(3)]
        node = lambda i, j, k: i + 1 + 3 * j + 6 * k
        connectivities = [[node(i, 0, 0), node(i + 1, 0, 0), node(i + 1, 1, 0), node(i, 1, 0), node(i, 0, 1), node(i + 1, 0, 1), node(i + 1, 1, 1), node(i, 1, 1)] for i in range(2)]
        graph = BuildElementFaceGraph(self.__CreateModelPart("hexes", nodes, "Element3D8N", connectivities))
        self.assertEqual(graph.NumberOfInteriorFaces(), 1)
        self.assertEqual(graph.number_of_boundary_faces, 10)
        self.assertAlmostEqual(graph.face_measures[0], 1.0)
        self.assertAlmostEqual(graph.centroid_distances[0], 1.0)
        self.assertVectorAlmostEqual(graph.element_measures, [1.0, 1.0])

    def test_SubModelPartUsesRootNodes(self):
        model_part = self.__QuadGrid("root", 3, 1)
        sub_model_part = model_part.CreateSubModelPart("sub")
        sub_model_part.AddElements([2, 3])
        graph = BuildElementFaceGraph(sub_model_part)
        self.assertEqual(graph.NumberOfElements(), 2)
        self.assertEqual(graph.NumberOfInteriorFaces(), 1)

    def test_NonManifoldRaises(self):
        nodes = [(1, 0, 0, 0), (2, 1, 0, 0), (3, 0, 1, 0), (4, 0, -1, 0), (5, 0, 0, 1)]
        model_part = self.__CreateModelPart("junction", nodes, "Element3D3N", [[1, 2, 3], [1, 2, 4], [1, 2, 5]])
        with self.assertRaises(RuntimeError):
            BuildElementFaceGraph(model_part)

    def test_UnsupportedGeometryRaises(self):
        nodes = [(i + 1, float(i % 3 == 1), float(i % 3 == 2), float(i >= 3)) for i in range(6)]
        model_part = self.__CreateModelPart("prism", nodes, "Element3D6N", [[1, 2, 3, 4, 5, 6]])
        with self.assertRaises(RuntimeError):
            BuildElementFaceGraph(model_part)


if __name__ == "__main__":
    kratos_unittest.main()
