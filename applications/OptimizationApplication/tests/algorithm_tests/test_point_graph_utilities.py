import math
import numpy

import KratosMultiphysics as Kratos
import KratosMultiphysics.KratosUnittest as kratos_unittest

try:
    import scipy.spatial
    from KratosMultiphysics.OptimizationApplication.utilities.point_graph_utilities import BuildPointConditionGraph
    scipy_available = True
except ImportError:
    scipy_available = False


def Settings(graph_type: str = "mesh_edges", model_part_names: 'list[str]' = [], radius: float = 0.0) -> Kratos.Parameters:
    parameters = Kratos.Parameters("""{"type": "", "model_part_names": [], "radius": 0.0}""")
    parameters["type"].SetString(graph_type)
    parameters["model_part_names"].SetStringArray(model_part_names)
    parameters["radius"].SetDouble(radius)
    return parameters


@kratos_unittest.skipIf(not scipy_available, "scipy is not available")
class TestPointGraphUtilities(kratos_unittest.TestCase):
    def setUp(self) -> None:
        self.model = Kratos.Model()

    def __Grid(self, element_name: str, nx: int, ny: int) -> Kratos.ModelPart:
        """Unit grid on [0, nx] x [0, ny]; node id = 10 * (j * (nx + 1) + i) + 5 (non-contiguous)."""
        model_part = self.model.CreateModelPart("plate")
        node_id = lambda i, j: 10 * (j * (nx + 1) + i) + 5
        for j in range(ny + 1):
            for i in range(nx + 1):
                model_part.CreateNewNode(node_id(i, j), float(i), float(j), 0.0)
        properties = model_part.CreateNewProperties(1)
        element_id = 1
        for j in range(ny):
            for i in range(nx):
                a, b, c, d = node_id(i, j), node_id(i + 1, j), node_id(i + 1, j + 1), node_id(i, j + 1)
                if element_name == "Element2D4N":
                    model_part.CreateNewElement(element_name, element_id, [a, b, c, d], properties)
                    element_id += 1
                else:
                    model_part.CreateNewElement(element_name, element_id, [a, b, c], properties)
                    model_part.CreateNewElement(element_name, element_id + 1, [a, c, d], properties)
                    element_id += 2
        self.node_id = node_id
        return model_part

    def __Loads(self, model_part: Kratos.ModelPart, nodes: 'list[int]', name: str = "loads") -> Kratos.ModelPart:
        loads = model_part.CreateSubModelPart(name)
        properties = model_part.GetProperties(1)
        loads.AddNodes(nodes)
        first_id = 100 + model_part.NumberOfConditions()
        for i, node in enumerate(nodes):
            loads.CreateNewCondition("PointCondition3D1N", first_id + i, [node], properties)
        return loads

    def __Pairs(self, graph) -> 'list[tuple[int, int]]':
        return sorted(tuple(sorted(p)) for p in zip(graph.first_points.tolist(), graph.second_points.tolist()))

    def test_TriangleGridHasDiagonals(self):
        plate = self.__Grid("Element2D3N", 2, 2)
        # nodes (0,0), (1,0), (1,1) (diagonal of the splitting) and (0,2), which has no loaded neighbour
        loads = self.__Loads(plate, [self.node_id(0, 0), self.node_id(1, 0), self.node_id(1, 1), self.node_id(0, 2)])
        graph = BuildPointConditionGraph(loads, Settings())
        self.assertEqual(graph.number_of_points, 4)
        self.assertEqual(self.__Pairs(graph), [(0, 1), (0, 2), (1, 2)])
        self.assertEqual(graph.NumberOfIsolatedPoints(), 1)
        lengths = {(0, 1): 1.0, (0, 2): math.sqrt(2.0), (1, 2): 1.0}
        for first, second, length in zip(graph.first_points, graph.second_points, graph.edge_lengths):
            self.assertAlmostEqual(length, lengths[tuple(sorted((int(first), int(second))))], 12)

    def test_QuadGridHasNoDiagonals(self):
        plate = self.__Grid("Element2D4N", 2, 2)
        loads = self.__Loads(plate, [self.node_id(0, 0), self.node_id(1, 0), self.node_id(1, 1)])
        self.assertEqual(self.__Pairs(BuildPointConditionGraph(loads, Settings())), [(0, 1), (1, 2)])

    def test_EdgeWeights(self):
        plate = self.__Grid("Element2D3N", 2, 2)
        graph = BuildPointConditionGraph(self.__Loads(plate, [self.node_id(0, 0), self.node_id(1, 1)]), Settings())
        self.assertVectorAlmostEqual(graph.EdgeWeights("unit"), [1.0])
        self.assertVectorAlmostEqual(graph.EdgeWeights("inverse_distance"), [1.0 / math.sqrt(2.0)])
        with self.assertRaisesRegex(RuntimeError, "edge_weighting"):
            graph.EdgeWeights("bogus")

    def test_SkinSubModelPartSource(self):
        # edges come from the conditions of the source (line skin) when it has no elements; the interior edge is not in the skin
        plate = self.__Grid("Element2D3N", 2, 2)
        skin = plate.CreateSubModelPart("skin")
        properties = plate.GetProperties(1)
        skin.AddNodes([self.node_id(0, 0), self.node_id(1, 0), self.node_id(2, 0)])
        for i, (a, b) in enumerate([((0, 0), (1, 0)), ((1, 0), (2, 0))]):
            skin.CreateNewCondition("LineCondition2D2N", 200 + i, [self.node_id(*a), self.node_id(*b)], properties)
        loads = self.__Loads(plate, [self.node_id(0, 0), self.node_id(1, 0), self.node_id(2, 0), self.node_id(1, 1)])
        self.assertEqual(self.__Pairs(BuildPointConditionGraph(loads, Settings(model_part_names=["plate.skin"]))), [(0, 1), (1, 2)])
        # without a source the whole mesh is used: adds the edges (0,0)-(1,1) and (1,0)-(1,1)
        self.assertEqual(self.__Pairs(BuildPointConditionGraph(loads, Settings())), [(0, 1), (0, 3), (1, 2), (1, 3)])

    def test_SubModelPartUsingRootNodes(self):
        # the element source is a sub model part whose nodes live in the root model part
        plate = self.__Grid("Element2D4N", 3, 1)
        left = plate.CreateSubModelPart("left")
        left.AddElements([1])
        left.AddNodes([self.node_id(0, 0), self.node_id(1, 0), self.node_id(0, 1), self.node_id(1, 1)])
        loads = self.__Loads(plate, [self.node_id(0, 0), self.node_id(1, 0), self.node_id(2, 0), self.node_id(3, 0)])
        graph = BuildPointConditionGraph(loads, Settings(model_part_names=["plate.left"]))
        self.assertEqual(self.__Pairs(graph), [(0, 1)])
        self.assertEqual(graph.NumberOfIsolatedPoints(), 2)

    def test_TetrahedraEdges(self):
        model_part = self.model.CreateModelPart("tet")
        for i, (x, y, z) in enumerate([(0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1)]):
            model_part.CreateNewNode(i + 1, float(x), float(y), float(z))
        properties = model_part.CreateNewProperties(1)
        model_part.CreateNewElement("Element3D4N", 1, [1, 2, 3, 4], properties)
        loads = self.__Loads(model_part, [1, 2, 3, 4])
        self.assertEqual(len(self.__Pairs(BuildPointConditionGraph(loads, Settings()))), 6)

    def test_RadiusGraph(self):
        plate = self.__Grid("Element2D4N", 3, 3)
        nodes = [self.node_id(i, j) for j in range(2) for i in range(3)]
        loads = self.__Loads(plate, nodes)
        graph = BuildPointConditionGraph(loads, Settings("radius", radius=1.0 + 1e-9))
        self.assertEqual(self.__Pairs(graph), [(0, 1), (0, 3), (1, 2), (1, 4), (2, 5), (3, 4), (4, 5)])
        self.assertVectorAlmostEqual(graph.edge_lengths, numpy.ones(7), 12)
        # a radius above sqrt(2) adds the 4 cell diagonals
        self.assertEqual(len(self.__Pairs(BuildPointConditionGraph(loads, Settings("radius", radius=1.5)))), 7 + 4)

    def test_ConnectedComponents(self):
        plate = self.__Grid("Element2D4N", 4, 1)
        loads = self.__Loads(plate, [self.node_id(i, 0) for i in [0, 1, 3, 4]])
        graph = BuildPointConditionGraph(loads, Settings())
        self.assertEqual(self.__Pairs(graph), [(0, 1), (2, 3)])
        self.assertEqual(graph.NumberOfIsolatedPoints(), 0)

    def test_InvalidInput(self):
        plate = self.__Grid("Element2D3N", 2, 2)
        # no edge between the loaded nodes
        isolated = self.__Loads(plate, [self.node_id(0, 0), self.node_id(2, 2)], "isolated")
        with self.assertRaisesRegex(RuntimeError, "no edges"):
            BuildPointConditionGraph(isolated, Settings())
        # unknown type, non-positive radius
        loads = self.__Loads(plate, [self.node_id(0, 0), self.node_id(1, 0)], "loads")
        with self.assertRaisesRegex(RuntimeError, "Unsupported point graph type"):
            BuildPointConditionGraph(loads, Settings("bogus"))
        for radius in [0.0, -1.0]:
            with self.assertRaisesRegex(RuntimeError, "positive"):
                BuildPointConditionGraph(loads, Settings("radius", radius=radius))
        # a 2-node condition is not a point load
        two_node = plate.CreateSubModelPart("two_node")
        two_node.AddNodes([self.node_id(0, 0), self.node_id(1, 0)])
        two_node.CreateNewCondition("LineCondition2D2N", 300, [self.node_id(0, 0), self.node_id(1, 0)], plate.GetProperties(1))
        with self.assertRaisesRegex(RuntimeError, "1-node"):
            BuildPointConditionGraph(two_node, Settings())
        # two conditions on one node
        duplicate = plate.CreateSubModelPart("duplicate")
        duplicate.AddNodes([self.node_id(0, 0)])
        duplicate.CreateNewCondition("PointCondition3D1N", 301, [self.node_id(0, 0)], plate.GetProperties(1))
        duplicate.CreateNewCondition("PointCondition3D1N", 302, [self.node_id(0, 0)], plate.GetProperties(1))
        with self.assertRaisesRegex(RuntimeError, "same node"):
            BuildPointConditionGraph(duplicate, Settings())
        # coincident points on different nodes
        coincident = self.model.CreateModelPart("coincident")
        coincident.CreateNewNode(1, 0.0, 0.0, 0.0)
        coincident.CreateNewNode(2, 0.0, 0.0, 0.0)
        coincident.CreateNewNode(3, 1.0, 0.0, 0.0)
        properties = coincident.CreateNewProperties(1)
        for i, node in enumerate([1, 2, 3]):
            coincident.CreateNewCondition("PointCondition3D1N", i + 1, [node], properties)
        with self.assertRaisesRegex(RuntimeError, "coincident"):
            BuildPointConditionGraph(coincident, Settings("radius", radius=2.0))
        # no conditions
        empty = self.model.CreateModelPart("empty")
        with self.assertRaisesRegex(RuntimeError, "No conditions"):
            BuildPointConditionGraph(empty, Settings())


if __name__ == "__main__":
    kratos_unittest.main()
