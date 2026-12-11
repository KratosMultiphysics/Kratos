"""Compare batched C++ segment queries with the existing Python search."""
import math
import random

import KratosMultiphysics as KM
import KratosMultiphysics.KratosUnittest as KratosUnittest
import KratosMultiphysics.FluidDynamicsApplication as CFD
from KratosMultiphysics.FluidDynamicsApplication.two_fluid_interface_velocity import closest_point_on_segments


class TestPiecewiseLinearInterfaceSearch(KratosUnittest.TestCase):
    def test_batch_matches_python(self):
        random_generator = random.Random(2718)
        circle = [(math.cos(i*math.pi/8), math.sin(i*math.pi/8)) for i in range(16)]
        geometries = [list(zip(circle, circle[1:] + circle[:1])),
                      [((0.0, -1.0), (0.0, 1.0)), ((-1.0, 0.0), (1.0, 0.0)),
                       ((2.0, 1.0), (3.0, 3.0)), ((2.0, 2.0), (2.0, 2.0))]]
        points = [(random_generator.uniform(-3, 3), random_generator.uniform(-3, 3)) for _ in range(300)]
        points += [(0.0, 0.0), (0.0, 1.0), (10000.0, -10000.0), (-1e6, 1e6)]
        for segments in geometries:
            search = CFD.PiecewiseLinearInterfaceSearch([((a[0], a[1], 0.0), (b[0], b[1], 0.0)) for a, b in segments])
            results = search.ClosestPoints([(x, y, 0.0) for x, y in points])
            maximum_difference = 0.0
            for point, (distance, projection) in zip(points, results):
                expected_distance, expected_projection = closest_point_on_segments(point, segments)
                maximum_difference = max(maximum_difference, abs(distance-expected_distance))
                self.assertAlmostEqual(distance, expected_distance, delta=1e-9)
                self.assertAlmostEqual(projection[0], expected_projection[0], delta=1e-9)
                self.assertAlmostEqual(projection[1], expected_projection[1], delta=1e-9)
            print("maximum C++/Python segment-distance difference", maximum_difference)

    def test_sign_is_caller_supplied_and_nodes_can_be_excluded(self):
        search = CFD.PiecewiseLinearInterfaceSearch([((0.0, 0.0, 0.0), (1.0, 0.0, 0.0))])
        points = [(0.5, 2.0, 0.0), (0.5, 2.0, 0.0), (2.0, 0.0, 0.0)]
        self.assertVectorAlmostEqual(search.SignedDistances(points, [-1, 1, 1]), [-2.0, 2.0, 1.0])
        model = KM.Model()
        part = model.CreateModelPart("Queries")
        for i, point in enumerate(points, 1):
            part.CreateNewNode(i, *point)
        results = search.ClosestNodes(part, [2])
        self.assertEqual([node_id for node_id, _ in results], [1, 3])
        self.assertAlmostEqual(results[0][1][0], 2.0)
        with self.assertRaises(RuntimeError):
            search.SignedDistances(points, [1, 0, 1])

    def test_gino_signed_values_and_three_dimensional_segments(self):
        segments = [((0.0, 0.3), (0.5, 0.6)), ((0.5, 0.6), (1.0, 0.2))]
        search = CFD.PiecewiseLinearInterfaceSearch([((a[0], a[1], 0.0), (b[0], b[1], 0.0)) for a, b in segments])
        points = [(i/10, j/10, 0.0) for i in range(11) for j in range(11)]
        signs = []
        expected = []
        for x, y, _ in points:
            a, b = segments[0] if x < 0.5 else segments[1]
            interface_y = a[1] + (x-a[0])*(b[1]-a[1])/(b[0]-a[0])
            sign = 1 if y >= interface_y else -1
            signs.append(sign)
            expected.append(sign*closest_point_on_segments((x, y), segments)[0])
        self.assertVectorAlmostEqual(search.SignedDistances(points, signs), expected, places=12)
        search3 = CFD.PiecewiseLinearInterfaceSearch([((0.0, 0.0, 0.0), (0.0, 0.0, 2.0))])
        distance, point = search3.Closest((3.0, 4.0, 1.0))
        self.assertAlmostEqual(distance, 5.0)
        self.assertVectorAlmostEqual(point, (0.0, 0.0, 1.0))


if __name__ == "__main__":
    KratosUnittest.main()
