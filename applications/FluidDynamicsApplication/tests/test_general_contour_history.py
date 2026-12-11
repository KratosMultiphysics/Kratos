"""Ownership-aware history transfer on general-contour gap seams."""
from types import SimpleNamespace
from unittest import mock
import math

import KratosMultiphysics as KM
import KratosMultiphysics.KratosUnittest as KratosUnittest
from KratosMultiphysics.FluidDynamicsApplication.two_fluid_phase_history import (
    PhaseHistory, transfer_phase_histories, _overlap_area_threshold)
from KratosMultiphysics.FluidDynamicsApplication.general_level_set_overlay import _convex_overlap


def parent(ids, coordinates, velocity):
    return tuple((node_id, x, y, tuple(velocity)) for node_id, (x, y) in zip(ids, coordinates))


class TestGeneralContourHistory(KratosUnittest.TestCase):
    def test_disconnected_supports_share_parent_in_bdf_histories(self):
        coords = ((0., 0.), (1., 0.), (1., 1.), (0., 1.))
        polygons = (((0., 0.), (.4, 0.), (.4, .4), (0., .4)),
                    ((.6, .6), (1., .6), (1., 1.), (.6, 1.)))
        history = PhaseHistory("water")
        for slot, time, velocity in ((1, 1., (2., 3., 0.)), (2, 0., (-1., 4., 0.))):
            shared = parent((1, 2, 3, 4), coords, velocity)
            history.slots[slot] = (time, [(polygon, shared, "gap") for polygon in polygons])
            for polygon, (x, y) in zip(polygons, ((.2, .2), (.8, .8))):
                value, source = history.sample_general(slot, time, SimpleNamespace(Id=999, X=x, Y=y), [polygon])
                self.assertEqual(source, "gap")
                self.assertVectorAlmostEqual(value, velocity)

    def test_gap_basis_used_in_both_bdf_slots(self):
        coordinates = ((0., 0.), (1., 0.), (1., 1.), (0., 1.))
        nodes = tuple((i + 1, x, y, (0., y, 0.)) for i, (x, y) in enumerate(coordinates))
        polygon = ((0., 1.), (1., 1.), (1., 4.), (0., 4.))
        history = PhaseHistory("water")
        history.gap_basis_settings = (1., 1.)
        history.slots[1] = (1., [(polygon, nodes, "gap")])
        history.slots[2] = (0., [(polygon, nodes, "gap")])
        point = SimpleNamespace(Id=999, X=0., Y=3.)
        for slot, time in ((1, 1.), (2, 0.)):
            value, source = history.sample_general(slot, time, point, [polygon])
            self.assertEqual(source, "gap")
            self.assertAlmostEqual(value[1], 3. - math.exp(-1.))

    def setUp(self):
        self.point = SimpleNamespace(Id=187, X=0.16, Y=0.28)
        self.left = parent((134, 135, 161, 160), ((0.12, 0.20), (0.16, 0.20), (0.16, 0.24), (0.12, 0.24)),
                           (-0.4966137111364701, 0.8136284232513966, 0.0))
        self.right = parent((162, 163, 189, 188), ((0.20, 0.24), (0.24, 0.24), (0.24, 0.28), (0.20, 0.28)),
                            (-0.4337382040209724, 0.8456523610738748, 0.0))
        self.left_polygon = ((0.14, 0.26), (0.16, 0.26), (0.16, 0.28))
        self.right_polygon = ((0.16, 0.26), (0.17985327591756728, 0.2798532759175673),
                              (0.16029398666234568, 0.28), (0.16, 0.28))
        self.destination_right = ((0.16, 0.24), (0.20, 0.24), (0.20, 0.28), (0.16, 0.28))
        self.destination_left = ((0.12, 0.24), (0.16, 0.24), (0.16, 0.28), (0.12, 0.28))
        self.history = PhaseHistory("water")
        self.history.slots[1] = (2.76, [(self.left_polygon, self.left, "gap"),
                                        (self.right_polygon, self.right, "gap")])

    def test_saved_gap_seam_selects_destination_owner(self):
        right, source = self.history.sample_general(1, 2.76, self.point, [self.destination_right])
        self.assertEqual(source, "gap")
        self.assertVectorAlmostEqual(right, self.right[0][3])
        left, _ = self.history.sample_general(1, 2.76, self.point, [self.destination_left])
        self.assertVectorAlmostEqual(left, self.left[0][3])
        records = []
        value, _ = self.history.sample_general(1, 2.76, self.point,
            [self.destination_left, self.destination_right],
            parent_element_ids={tuple(n[0] for n in self.left): 129, tuple(n[0] for n in self.right): 156},
            diagnostic_records=records)
        right_area = 0.5 * ((0.17985327591756728 - 0.16) * (0.28 - 0.26) -
                            (0.16029398666234568 - 0.16) * (0.2798532759175673 - 0.26) +
                            (0.16029398666234568 - 0.16) * (0.28 - 0.26))
        left_area = 0.5 * 0.02 * 0.02
        weight = left_area / (left_area + right_area)
        self.assertVectorAlmostEqual(value, [weight*a + (1-weight)*b for a, b in zip(self.left[0][3], self.right[0][3])])
        self.assertEqual([p["parent_id"] for p in records[0]["parents"]], [129, 156])
        self.assertAlmostEqual(records[0]["parents"][0]["weight"], weight)
        self.assertGreater(records[0]["max_velocity_jump"], 0.0)

    def test_equal_unequal_duplicate_and_zero_intersections(self):
        for y in (0.28, 0.20):
            node = SimpleNamespace(Id=999, X=0.16, Y=y)
            left = ((0.14, y-0.02), (0.16, y-0.02), (0.16, y), (0.14, y))
            right = ((0.16, y-0.02), (0.18, y-0.02), (0.18, y), (0.16, y))
            destination = ((0.14, y-0.02), (0.18, y-0.02), (0.18, y), (0.14, y))
            unequal = ((0.14, y-0.02), (0.17, y-0.02), (0.17, y), (0.14, y))
            cells = [(left, self.left, "gap"), (right, self.right, "gap")]
            self.history.slots[1] = (2.76, cells)
            equal, _ = self.history.sample_general(1, 2.76, node, [destination])
            self.assertVectorAlmostEqual(equal, [(a+b)/2 for a, b in zip(self.left[0][3], self.right[0][3])])
            value, _ = self.history.sample_general(1, 2.76, node, [unequal])
            self.assertVectorAlmostEqual(value, [(2*a+b)/3 for a, b in zip(self.left[0][3], self.right[0][3])])
            self.history.slots[1] = (2.76, list(reversed(cells)) + [(tuple(reversed(left)), self.left, "gap")])
            duplicate, _ = self.history.sample_general(1, 2.76, node, [unequal, unequal])
            self.assertVectorAlmostEqual(duplicate, value)
            away = ((0.3, 0.3), (0.31, 0.3), (0.31, 0.31), (0.3, 0.31))
            with self.assertRaisesRegex(RuntimeError, "zero destination intersection"):
                self.history.sample_general(1, 2.76, node, [away])

    def test_constant_and_linear_fields(self):
        for field in (lambda x, y: (2.0, -3.0, 0.0),
                      lambda x, y: (1.0 + 2*x - y, x + 3*y, 0.0)):
            def with_field(p):
                return tuple((n, x, y, field(x, y)) for n, x, y, _ in p)
            self.history.slots[1] = (2.76, [(self.left_polygon, with_field(self.left), "gap"),
                                            (self.right_polygon, with_field(self.right), "gap")])
            result, _ = self.history.sample_general(1, 2.76, self.point,
                                                     [self.destination_left, self.destination_right])
            self.assertVectorAlmostEqual(result, field(self.point.X, self.point.Y))

    def test_parent_support_includes_polygons_away_from_target_node(self):
        node = SimpleNamespace(Id=999, X=0.16, Y=0.28)
        left = ((0.14, 0.26), (0.16, 0.26), (0.16, 0.28), (0.14, 0.28))
        right = ((0.16, 0.26), (0.18, 0.26), (0.18, 0.28), (0.16, 0.28))
        extra = ((0.12, 0.26), (0.14, 0.26), (0.14, 0.28), (0.12, 0.28))
        region = ((0.12, 0.26), (0.18, 0.26), (0.18, 0.28), (0.12, 0.28))
        self.history.slots[1] = (2.76, [(left, self.left, "gap"), (right, self.right, "gap"),
                                        (extra, self.left, "gap")])
        value, _ = self.history.sample_general(1, 2.76, node, [region])
        self.assertVectorAlmostEqual(value, [(2*a+b)/3 for a, b in zip(self.left[0][3], self.right[0][3])])

    def test_exact_accepted_node_and_time_take_priority(self):
        exact = parent((187, 901, 902, 903), ((0.16, 0.28), (0.20, 0.28), (0.20, 0.32), (0.16, 0.32)),
                       (3., 4., 0.))
        self.history.slots[1][1].append((((0.16, 0.28), (0.20, 0.28), (0.20, 0.32), (0.16, 0.32)), exact, "bulk"))
        value, source = self.history.sample_general(1, 2.76, self.point, [self.destination_right])
        self.assertEqual(source, "existing")
        self.assertVectorAlmostEqual(value, (3., 4., 0.))
        with self.assertRaisesRegex(RuntimeError, "time mismatch"):
            self.history.sample_general(1, 2.75, self.point, [self.destination_right])

    def test_bulk_interpolation_precedes_gap_trace(self):
        bulk = parent((201, 202, 203, 204), self.destination_right, (7., 8., 0.))
        self.history.slots[1] = (2.76, [(self.left_polygon, self.left, "gap"),
                                        (self.destination_right, bulk, "bulk")])
        value, source = self.history.sample_general(1, 2.76, self.point, [self.destination_right])
        self.assertEqual(source, "bulk")
        self.assertVectorAlmostEqual(value, (7., 8., 0.))

    def test_true_overlap_is_rejected(self):
        self.history.slots[1] = (2.76, [(self.left_polygon, self.left, "gap"),
                                        (self.left_polygon, self.right, "gap")])
        with self.assertRaisesRegex(RuntimeError, "Overlapping"):
            self.history.sample_general(1, 2.76, self.point, [self.destination_left])

    def test_same_parent_overlap_reports_geometry(self):
        overlapping = ((0.145, 0.26), (0.16, 0.26), (0.16, 0.28))
        # The node touches all three gap pieces; the first two share a parent.
        self.history.slots[1] = (2.76, [(self.left_polygon, self.left, "gap"),
                                        (overlapping, self.left, "gap"),
                                        (self.right_polygon, self.right, "gap")])
        self.history.general_geometry_slots[1] = {
            "pieces": [(12, 129, self.left_polygon), (13, 129, overlapping)],
            "triangles": [(129, self.left_polygon), (129, overlapping)],
        }
        with self.assertRaisesRegex(RuntimeError, r"area=.*first=.*second=.*integration_triangles="):
            self.history.sample_general(1, 2.76, self.point,
                [self.destination_left, self.destination_right],
                parent_element_ids={tuple(n[0] for n in self.left): 129})

    def test_recorded_shared_edge_roundoff(self):
        first = ((0.16, 0.26), (0.17830000210358138, 0.2783000021035814),
                 (0.16, 0.2783659789122249))
        second = ((0.16, 0.26), (0.18, 0.26), (0.18, 0.2782764837981335),
                  (0.17830000210358135, 0.2783000021035814))
        overlap = _convex_overlap(list(first), list(second))
        self.assertGreater(overlap, 1e-20)
        self.assertLessEqual(overlap, _overlap_area_threshold(first, second, 1e-10))
        history_parent = parent((135, 136, 162, 161),
            ((0.16, 0.20), (0.20, 0.20), (0.20, 0.24), (0.16, 0.24)), self.left[0][3])
        left = ((0.14, 0.24), (0.16, 0.24), (0.16, 0.26), (0.14, 0.26))
        self.history.slots[2] = (2.758, [(first, history_parent, "gap"), (second, history_parent, "gap"),
                                         (left, self.left, "gap")])
        node = SimpleNamespace(Id=999, X=0.16, Y=0.26)
        value, source = self.history.sample_general(2, 2.758, node,
            [self.destination_left, self.destination_right])
        self.assertEqual(source, "gap")
        self.assertTrue(all(value_component == value_component for value_component in value))

    def test_resolved_overlap_is_not_treated_as_roundoff(self):
        first = ((0.0, 0.0), (1.0, 0.0), (0.0, 1.0))
        second = ((0.0, 0.0), (1.0, 1e-10), (1.0, 1.0))
        area = _convex_overlap(list(first), list(second))
        self.assertGreater(area, _overlap_area_threshold(first, second, 1e-10))

    def test_geometry_provenance_follows_bdf_slots(self):
        first = {"pieces": [(12, 129, self.left_polygon)], "triangles": []}
        second = {"pieces": [(13, 129, self.right_polygon)], "triangles": []}
        self.history.general_geometry_slots[0] = first
        self.history.advance()
        self.history.general_geometry_slots[0] = second
        self.history.advance()
        self.assertEqual(self.history.general_geometry_slots[1], second)
        self.assertEqual(self.history.general_geometry_slots[2], first)

    def test_bdf_slots_transfer_with_independent_weights_and_values(self):
        old_right = parent((162, 163, 189, 188), ((0.20, 0.24), (0.24, 0.24), (0.24, 0.28), (0.20, 0.28)),
                           (4., 5., 0.))
        self.history.slots[2] = (2.758, [(self.left_polygon, self.left, "gap"),
                                         (self.right_polygon, old_right, "gap")])
        model = KM.Model()
        part = model.CreateModelPart("Nodes", 3)
        part.AddNodalSolutionStepVariable(KM.VELOCITY)
        node = part.CreateNewNode(187, 0.16, 0.28, 0.)
        counts = transfer_phase_histories(self.history, [node], 2.762, 0.002, (1, 2),
                                         [set(), set(), set()],
                                         destination_regions={187: [self.destination_left, self.destination_right]},
                                         parent_element_ids={tuple(n[0] for n in self.left): 129,
                                                             tuple(n[0] for n in self.right): 156})
        self.assertEqual(counts["gap"], 2)
        self.assertEqual([record["slot"] for record in counts["weighted_transfers"]], [1, 2])
        weight = counts["weighted_transfers"][0]["parents"][0]["weight"]
        for slot, right_parent in ((1, self.right), (2, old_right)):
            self.assertVectorAlmostEqual(node.GetSolutionStepValue(KM.VELOCITY, slot),
                [weight*a + (1-weight)*b for a, b in zip(self.left[0][3], right_parent[0][3])])

    def test_ten_fluid_cell_width_history_search_for_both_slots(self):
        polygon = ((0., 0.), (1., 0.), (1., 1.), (0., 1.))
        first = parent((1, 2, 3, 4), polygon, (1., 2., 0.))
        second = parent((1, 2, 3, 4), polygon, (3., 4., 0.))
        self.history.slots[1] = (2.76, [(polygon, first, "gap")])
        self.history.slots[2] = (2.758, [(polygon, second, "gap")])
        node = SimpleNamespace(Id=999, X=10.5, Y=0.5)
        for slot, time, expected in ((1, 2.76, (1., 2., 0.)), (2, 2.758, (3., 4., 0.))):
            for general in (False, True):
                with mock.patch.object(KM.Logger, "PrintWarning") as warning:
                    if general:
                        value, source = self.history.sample_general(slot, time, node, [])
                    else:
                        value, source = self.history.sample(slot, time, node.X, node.Y)
                    warning.assert_called_once()
                self.assertEqual(source, "extrapolation")
                self.assertVectorAlmostEqual(value, expected)
                with mock.patch.object(KM.Logger, "PrintWarning") as warning:
                    if general:
                        self.history.sample_general(slot, time, SimpleNamespace(Id=999, X=2.5, Y=0.5), [])
                    else:
                        self.history.sample(slot, time, 2.5, 0.5)
                    warning.assert_not_called()
                with self.assertRaisesRegex(RuntimeError, "ten fluid cell widths"):
                    if general:
                        self.history.sample_general(slot, time, SimpleNamespace(Id=999, X=11.01, Y=0.5), [])
                    else:
                        self.history.sample(slot, time, 11.01, 0.5)

    def test_zero_overlap_matching_shared_edge_extensions(self):
        left_poly = ((0., 0.), (1., 0.), (1., 1.), (0., 1.))
        right_poly = ((1., 0.), (2., 0.), (2., 1.), (1., 1.))
        def field(x, y):
            return (x + 2*y, 3*x - y, 0.)
        def snapshot(ids, coords):
            return tuple((node_id, x, y, field(x, y)) for node_id, (x, y) in zip(ids, coords))
        left = snapshot((1, 2, 3, 4), left_poly)
        right = snapshot((2, 5, 6, 3), right_poly)
        self.history.slots[1] = (2.76, [(left_poly, left, "gap"), (right_poly, right, "gap")])
        node = SimpleNamespace(Id=999, X=1., Y=1.5)
        destination = [((0.9, 1.4), (1.1, 1.4), (1.1, 1.6), (0.9, 1.6))]
        value, source = self.history.sample_general(1, 2.76, node, destination,
            parent_element_ids={(1, 2, 3, 4): 129, (2, 5, 6, 3): 156})
        self.assertEqual(source, "extrapolation")
        self.assertVectorAlmostEqual(value, field(1.0, 1.0))

    def test_zero_overlap_uses_matching_historical_support_trace_for_both_slots(self):
        left_poly = ((0., 0.), (1., 0.), (1., 1.), (0., 1.))
        right_poly = ((1., 0.), (2., 0.), (2., 1.), (1., 1.))
        def snapshot(ids, coords, sign, offset):
            return tuple((node_id, x, y, (offset, sign*(y-1.), 0.))
                         for node_id, (x, y) in zip(ids, coords))
        node = SimpleNamespace(Id=999, X=1., Y=1.5)
        destination = [((0.9, 1.4), (1.1, 1.4), (1.1, 1.6), (0.9, 1.6))]
        for slot, time, offset in ((1, 2.76, 2.), (2, 2.758, 3.)):
            left = snapshot((1, 2, 3, 4), left_poly, 1., offset)
            right = snapshot((5, 6, 7, 8), right_poly, -1., offset)
            self.history.slots[slot] = (time, [(left_poly, left, "gap"), (right_poly, right, "gap")])
            records = []
            value, source = self.history.sample_general(slot, time, node, destination,
                parent_element_ids={(1, 2, 3, 4): 129, (5, 6, 7, 8): 156}, diagnostic_records=records)
            self.assertEqual(source, "extrapolation")
            self.assertVectorAlmostEqual(value, (offset, 0., 0.))
            self.assertEqual(records[0]["source_point"], (1., 1.))
            self.assertAlmostEqual(records[0]["source_distance"], 0.5)
            self.assertAlmostEqual(records[0]["max_velocity_jump"], 1.)
            self.assertEqual(records[0]["parent_id"], 129)
            self.assertEqual(records[0]["slot"], slot)

    def test_zero_overlap_trace_tolerance_scales_with_velocity(self):
        left = ((0., 0.), (1., 0.), (1., 1.), (0., 1.))
        right = ((1., 0.), (2., 0.), (2., 1.), (1., 1.))
        node = SimpleNamespace(Id=999, X=1., Y=1.5)
        destination = [((0.9, 1.4), (1.1, 1.4), (1.1, 1.6), (0.9, 1.6))]
        first = (0.0832215675, 1.6035816796, 0.)
        second = (0.0832215739, 1.6035817589, 0.)
        for factor in (0.1, 1.0, 10.0):
            values = [tuple(factor * v for v in trace) for trace in (first, second)]
            self.history.slots[2] = (3.510, [(left, parent((1, 2, 3, 4), left, values[0]), "gap"),
                                              (right, parent((5, 6, 7, 8), right, values[1]), "gap")])
            records = []
            velocity, source = self.history.sample_general(2, 3.510, node, destination,
                                                            diagnostic_records=records)
            self.assertEqual(source, "extrapolation")
            self.assertVectorAlmostEqual(velocity, values[0])
            self.assertLess(records[0]["source_velocity_jump"], records[0]["source_trace_tolerance"])
        self.history.slots[2] = (3.510, [(left, parent((1, 2, 3, 4), left, (0., 0., 0.)), "gap"),
                                          (right, parent((5, 6, 7, 8), right, (2e-6, 0., 0.)), "gap")])
        with self.assertRaisesRegex(RuntimeError, "conflicting closest support traces.*trace_tolerance"):
            self.history.sample_general(2, 3.510, node, destination)

    def test_zero_overlap_rejects_distinct_equidistant_support_points(self):
        left = ((0., 0.), (1., 0.), (1., 1.), (0., 1.))
        right = ((2., 0.), (3., 0.), (3., 1.), (2., 1.))
        self.history.slots[1] = (2.76, [(left, parent((1, 2, 3, 4), left, (0., 0., 0.)), "gap"),
                                        (right, parent((5, 6, 7, 8), right, (0., 0., 0.)), "gap")])
        node = SimpleNamespace(Id=999, X=1.5, Y=0.5)
        destination = [((1.4, 0.4), (1.6, 0.4), (1.6, 0.6), (1.4, 0.6))]
        with self.assertRaisesRegex(RuntimeError, "multiple closest support points"):
            self.history.sample_general(1, 2.76, node, destination)

    def test_nearly_coincident_closest_supports(self):
        left = ((0., 0.), (1., 0.), (1., 1.), (0., 1.))
        right = ((1., 0.), (2., 0.), (2., 1.), (1., 1.))
        node = SimpleNamespace(Id=999, X=1.00000007, Y=1.00695)
        destination = [((0.9, 1.004), (1.1, 1.004), (1.1, 1.01), (0.9, 1.01))]

        def linear_snapshot(ids, polygon, offset):
            return tuple((node_id, x, y, (x+2*y+offset, 3*x-y, 0.))
                         for node_id, (x, y) in zip(ids, polygon))

        for slot, time in ((1, 2.76), (2, 2.758)):
            first = linear_snapshot((1, 2, 3, 4), left, 0.)
            second = linear_snapshot((5, 6, 7, 8), right, 0.)
            self.history.slots[slot] = (time, [(left, first, "gap"), (right, second, "gap")])
            records = []
            value, source = self.history.sample_general(slot, time, node, destination,
                                                         diagnostic_records=records)
            self.assertEqual(source, "extrapolation")
            self.assertVectorAlmostEqual(value, (node.X+2., 3*node.X-1., 0.))
            self.assertEqual(records[0]["source_point"], (node.X, 1.))
            self.assertEqual(len(records[0]["candidate_source_points"]), 2)
            # Different parent traces remain an error, even when their closest
            # points fall within the geometric uncertainty of the distance tie.
            second = linear_snapshot((5, 6, 7, 8), right, 0.1)
            self.history.slots[slot] = (time, [(left, first, "gap"), (right, second, "gap")])
            with self.assertRaisesRegex(RuntimeError, "conflicting closest support traces"):
                self.history.sample_general(slot, time, node, destination)

    def test_nearly_coincident_disconnected_supports_rejected(self):
        left = ((0., 0.), (1., 0.), (1., 1.))
        right = ((1., 1.), (2., 0.), (2., 1.))
        left_parent = ((0., 0.), (1., 0.), (1., 1.), (0., 1.))
        right_parent = ((1., 0.), (2., 0.), (2., 1.), (1., 1.))
        self.history.slots[1] = (2.76, [(left, parent((1, 2, 3, 4), left_parent, (0., 0., 0.)), "gap"),
                                        (right, parent((5, 6, 7, 8), right_parent, (0., 0., 0.)), "gap")])
        node = SimpleNamespace(Id=999, X=1.00000007, Y=1.00695)
        destination = [((0.9, 1.004), (1.1, 1.004), (1.1, 1.01), (0.9, 1.01))]
        with self.assertRaisesRegex(RuntimeError, "disconnected closest supports"):
            self.history.sample_general(1, 2.76, node, destination)

    def test_zero_overlap_different_traces_reports_rejection(self):
        left_parent = ((0., 0.), (1., 0.), (1., 1.), (0., 1.))
        right_parent = ((1., 0.), (2., 0.), (2., 1.), (1., 1.))
        left = ((0., 0.), (1., 0.), (1., 1.))
        right = ((1., 1.), (2., 0.), (2., 1.))
        self.history.slots[1] = (2.76, [(left, parent((1, 2, 3, 4), left_parent, (1., 0., 0.)), "gap"),
                                        (right, parent((5, 6, 7, 8), right_parent, (2., 0., 0.)), "gap")])
        node = SimpleNamespace(Id=999, X=1., Y=1.5)
        destination = [((0.9, 1.4), (1.1, 1.4), (1.1, 1.6), (0.9, 1.6))]
        with self.assertRaisesRegex(RuntimeError, "disconnected closest supports"):
            self.history.sample_general(1, 2.76, node, destination)


if __name__ == "__main__":
    KratosUnittest.main()
