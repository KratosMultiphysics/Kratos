"""Conservative P1-water/Q1-fluid overlay tests."""
import math
from unittest import mock
import KratosMultiphysics as KM
import KratosMultiphysics.KratosUnittest as KratosUnittest
from KratosMultiphysics.FluidDynamicsApplication.general_level_set_overlay import (
    build_water_overlay, assign_water_parents, water_parent_connectors, create_water_gap_elements,
    create_water_gap_connectors, assemble_water_overlay, water_physical_segments, _shared_edge)
from KratosMultiphysics.FluidDynamicsApplication.general_level_set_overlay import _prepare_water_gap_triangles
import KratosMultiphysics.FluidDynamicsApplication as CFD
import KratosMultiphysics.FluidDynamicsApplication.general_level_set_overlay as overlay_module
from KratosMultiphysics.FluidDynamicsApplication.two_fluid_level_set_geometry import create_transport_mesh
from KratosMultiphysics.FluidDynamicsApplication.two_fluid_phase_history import PhaseHistory


class TestGeneralLevelSetOverlay(KratosUnittest.TestCase):
    def test_two_phase_interface_partitions_follow_both_owners(self):
        contour = [(0., 0.), (0., 1.), (-1., 1.)]
        water = [(1, (0., 0.4), (0., 0.)), (2, (0., 1.), (0., 0.4)),
                 (3, (-1., 1.), (0., 1.))]
        air = [(4, (0., 0.7), (0., 0.)), (5, (0., 1.), (0., 0.7)),
               (6, (-0.3, 1.), (0., 1.)), (7, (-1., 1.), (-0.3, 1.))]
        with mock.patch.object(overlay_module, "water_physical_segments", side_effect=[water, air]):
            segments = overlay_module.two_phase_physical_segments(contour, {}, {})
        self.assertEqual([(w, a) for w, a, _, _ in segments],
                         [(1, 4), (2, 4), (2, 5), (3, 6), (3, 7)])
        self.assertEqual(segments[0][3], contour[0])
        self.assertEqual(segments[-1][2], contour[-1])

    def test_two_phase_interface_rejects_unmatched_coverage(self):
        water = [(1, (1., 0.), (0., 0.))]
        air = [(2, (0.5, 0.), (0., 0.))]
        with mock.patch.object(overlay_module, "water_physical_segments", side_effect=[water, air]):
            with self.assertRaisesRegex(ValueError, "Incomplete"):
                overlay_module.two_phase_physical_segments([(0., 0.), (1., 0.)], {}, {})

    def test_two_phase_interface_partitions_components_independently(self):
        contours = [[(0., 0.), (1., 0.)], [(0., 1.), (1., 1.)]]
        supports = [[(1, (1., 0.), (0., 0.))], [(2, (1., 0.), (0., 0.))],
                    [(3, (1., 1.), (0., 1.))], [(4, (1., 1.), (0., 1.))]]
        with mock.patch.object(overlay_module, "water_physical_segments", side_effect=supports):
            segments = overlay_module.two_phase_physical_segments(contours, {}, {})
        self.assertEqual(segments, [(1, 2, (1., 0.), (0., 0.)),
                                    (3, 4, (1., 1.), (0., 1.))])

    def make_parts(self, distance, element_name="Element2D4N"):
        model = KM.Model()
        patch = model.CreateModelPart("Fluid")
        patch.AddNodalSolutionStepVariable(KM.PRESSURE)
        patch.AddNodalSolutionStepVariable(KM.VELOCITY)
        properties = patch.CreateNewProperties(1)
        for j in range(3):
            for i in range(3):
                node = patch.CreateNewNode(j*3+i+1, i/2, j/2, 0.)
                node.AddDof(KM.PRESSURE)
                node.SetSolutionStepValue(KM.VELOCITY, [node.X+2*node.Y, 2*node.X-node.Y, 0.])
        for j in range(2):
            for i in range(2):
                a = j*3+i+1
                patch.CreateNewElement(element_name, j*2+i+1, [a, a+1, a+4, a+3], properties)
        part = create_transport_mesh(model, "LevelSet", (0., 0.), (1., 1.), (4, 4))
        for node in part.Nodes:
            node.SetSolutionStepValue(KM.DISTANCE, distance(node.X, node.Y))
        return model, patch, part

    def test_horizontal_and_vertical_interfaces(self):
        for distance in (lambda x, y: y-0.3, lambda x, y: x-0.3):
            model, patch, part = self.make_parts(distance)
            overlay = build_water_overlay(patch, part)
            self.assertAlmostEqual(overlay["water_area"], 0.3, places=12)
            self.assertAlmostEqual(sum(overlay["water_areas"].values()), 0.3, places=12)
            self.assertTrue(any(area == 0.0 for area in overlay["water_areas"].values()))
            self.assertEqual(len(overlay["pieces"]), patch.NumberOfElements())

    def test_positive_phase_overlay_preserves_distances(self):
        for distance in (lambda x, y: y-0.3, lambda x, y: x-0.3):
            model, patch, part = self.make_parts(distance)
            original = {node.Id: node.GetSolutionStepValue(KM.DISTANCE) for node in part.Nodes}
            overlay = build_water_overlay(patch, part, positive_phase=True)
            self.assertAlmostEqual(overlay["water_area"], 0.7, places=12)
            self.assertAlmostEqual(sum(overlay["water_areas"].values()), 0.7, places=12)
            self.assertEqual(original, {node.Id: node.GetSolutionStepValue(KM.DISTANCE) for node in part.Nodes})

    def test_small_water_sliver_is_retained(self):
        model, patch, part = self.make_parts(lambda x, y: y-1e-7)
        overlay = build_water_overlay(patch, part)
        self.assertAlmostEqual(overlay["water_area"], 1e-7, places=14)
        self.assertTrue(any(0.0 < area < 1e-6 for area in overlay["water_areas"].values()))
        with self.assertRaisesRegex(ValueError, "No complete water parent"):
            assign_water_parents(patch, overlay)

    def test_roundoff_zero_does_not_create_disconnected_piece(self):
        model, patch, part = self.make_parts(lambda x, y: y-0.5+1e-16)
        original = {node.Id: node.GetSolutionStepValue(KM.DISTANCE) for node in part.Nodes}
        overlay = build_water_overlay(patch, part)
        self.assertGreater(overlay["roundoff_zero_nodes"], 0)
        self.assertLess(abs(overlay["roundoff_area_change"]), 1e-14)
        self.assertEqual(original, {node.Id: node.GetSolutionStepValue(KM.DISTANCE) for node in part.Nodes})
        self.assertAlmostEqual(overlay["water_area"], 0.5, places=12)
        ownership = assign_water_parents(patch, overlay)
        self.assertEqual(len(ownership["parents"]), len(ownership["pieces"]))

    def test_water_pieces_have_connected_complete_parents(self):
        model, patch, part = self.make_parts(lambda x, y: y-0.6)
        overlay = build_water_overlay(patch, part)
        ownership = assign_water_parents(patch, overlay)
        self.assertEqual(len(ownership["parents"]), len(ownership["pieces"]))
        for owner in ownership["parents"].values():
            self.assertEqual(overlay["air_areas"][owner], 0.0)
        self.assertTrue(ownership["shared_edges"])

    def test_parent_assignment_minimizes_maximum_extrapolation(self):
        model, patch, part = self.make_parts(lambda x, y: y-0.6)
        pieces = [(1, ((0., 0.), (0.5, 0.), (0.5, 0.5), (0., 0.5))),
                  (2, ((0.5, 0.), (1., 0.), (1., 0.5), (0.5, 0.5))),
                  (3, ((0.45, 0.51), (0.49, 0.51), (0.49, 0.55), (0.45, 0.55)))]
        edges = [(0, 1, ((0.5, 0.), (0.5, 0.5))),
                 (0, 2, ((0.45, 0.5), (0.49, 0.5)))]
        owners = CFD.AssignGeneralContourWaterParents(patch, pieces,
            {1: 0., 2: 0., 3: 0.1, 4: 0.1}, edges, 1e-10)
        self.assertEqual(list(owners), [1, 2, 1])

    def test_parent_assignment_reports_excess_extrapolation(self):
        model = KM.Model()
        patch = model.CreateModelPart("LongPatch")
        properties = patch.CreateNewProperties(1)
        for j in range(2):
            for i in range(24):
                patch.CreateNewNode(j*24+i+1, float(i), float(j), 0.)
        for i in range(23):
            a = i+1
            patch.CreateNewElement("Element2D4N", i+1, [a, a+1, a+25, a+24], properties)
        pieces = [(1, ((0., 0.), (1., 0.), (1., 1.), (0., 1.)))]
        pieces.extend((i+1, ((float(i), 0.2), (float(i+1), 0.2),
                              (float(i+1), 0.4), (float(i), 0.4))) for i in range(1, 22))
        edges = [(i-1, i, ((float(i), 0.2), (float(i), 0.4))) for i in range(1, 22)]
        air = {1: 0., **{i: 1. for i in range(2, 24)}}
        owners = CFD.AssignGeneralContourWaterParents(patch, pieces[:21], air, edges[:20], 1e-10)
        self.assertEqual(list(owners), [1]*21)
        triangles = CFD.PrepareGeneralContourGapTriangles(patch, pieces[:21], list(owners), air, 1e-10)
        self.assertGreater(len(triangles), 0)
        with self.assertRaisesRegex(RuntimeError, "requires extrapolation.*cell widths"):
            CFD.AssignGeneralContourWaterParents(patch, pieces, air, edges, 1e-10)

    def disconnected_parent_fixture(self):
        model, patch, part = self.make_parts(lambda x, y: y-0.6)
        pieces = [(1, ((0., 0.), (0.5, 0.), (0.5, 0.5), (0., 0.5))),
                  (3, ((0.1, 0.51), (0.2, 0.51), (0.2, 0.6), (0.1, 0.6))),
                  (3, ((0.1, 0.6), (0.2, 0.6), (0.2, 0.7), (0.1, 0.7)))]
        air = {1: 0., 2: 0.1, 3: 0.1, 4: 0.1}
        edges = [(1, 2, ((0.1, 0.6), (0.2, 0.6)))]
        return model, patch, pieces, air, edges

    def test_cpp_parent_assignment_falls_back_for_disconnected_water(self):
        model, patch, pieces, air, edges = self.disconnected_parent_fixture()
        owners = CFD.AssignGeneralContourWaterParents(patch, pieces, air, edges, 1e-10)
        self.assertEqual(list(owners), [1, 1, 1])
        with self.assertRaisesRegex(RuntimeError, "no complete parent in its connected water component"):
            CFD.AssignGeneralContourWaterParents(patch, pieces, air, edges, 1e-10, False)

    def test_parent_assignment_handles_disconnected_water(self):
        model, patch, pieces, air, edges = self.disconnected_parent_fixture()
        overlay = {"pieces": {1: [pieces[0][1]], 2: [], 3: [pieces[1][1], pieces[2][1]], 4: []},
                   "air_areas": air}
        result = assign_water_parents(patch, overlay)
        self.assertEqual(list(result["parents"].values()), [1, 1, 1])
        with self.assertRaisesRegex(ValueError, "no complete parent in its connected water component"):
            assign_water_parents(patch, overlay, allow_disconnected=False)

    def test_disconnected_fallback_respects_extrapolation_limit(self):
        model = KM.Model()
        patch = model.CreateModelPart("LongPatch")
        properties = patch.CreateNewProperties(1)
        for j in range(2):
            for i in range(24):
                patch.CreateNewNode(j*24+i+1, float(i), float(j), 0.)
        for i in range(23):
            a = i+1
            patch.CreateNewElement("Element2D4N", i+1, [a, a+1, a+25, a+24], properties)
        pieces = {i: [] for i in range(1, 24)}
        pieces[1] = [((0., 0.), (1., 0.), (1., 1.), (0., 1.))]
        pieces[23] = [((22.1, 0.2), (22.2, 0.2), (22.2, 0.3), (22.1, 0.3))]
        overlay = {"pieces": pieces, "air_areas": {i: 0. if i == 1 else 1. for i in pieces}}
        with self.assertRaisesRegex(ValueError, "no wall-compatible complete parent within"):
            assign_water_parents(patch, overlay)

    def test_connectivity_and_connectors_reference_valid_parents(self):
        for distance in (lambda x, y: y-0.6, lambda x, y: x-0.6):
            model, patch, part = self.make_parts(distance)
            overlay = build_water_overlay(patch, part)
            ownership = assign_water_parents(patch, overlay)
            self.assertEqual(len(ownership["parents"]), len(ownership["pieces"]))
            for first, second, start, end in water_parent_connectors(ownership):
                self.assertNotEqual(first, second)
                self.assertNotEqual(start, end)
                self.assertIn(first, ownership["bulk_cells"])
                self.assertIn(second, ownership["bulk_cells"])

    def test_reject_corner_without_wall_compatible_parent(self):
        model, patch, part = self.make_parts(lambda x, y: y-0.5+0.04*(x-0.5))
        overlay = build_water_overlay(patch, part)
        with self.assertRaises(ValueError):
            assign_water_parents(patch, overlay)

    def test_overlay_conserves_area(self):
        for distance in (lambda x, y: y-0.3, lambda x, y: x-0.3,
                         lambda x, y: y-0.5+1e-16, lambda x, y: y-1e-7,
                         lambda x, y: max(y-0.8, min(y-0.4, x-0.6)),
                         lambda x, y: (x-0.5)**2+(y-0.5)**2-0.09):
            model, patch, part = self.make_parts(distance)
            overlay = build_water_overlay(patch, part)
            self.assertAlmostEqual(sum(overlay["water_areas"].values()), overlay["water_area"], places=12)
            for cell_id, area in overlay["cell_areas"].items():
                self.assertAlmostEqual(overlay["water_areas"][cell_id] + overlay["air_areas"][cell_id], area, places=12)

    def test_connector_is_oriented_between_parents(self):
        ownership = {"pieces": [(1, ((0., 0.), (0.5, 0.), (0.5, 1.), (0., 1.))),
                                 (2, ((0.5, 0.), (1., 0.), (1., 1.), (0.5, 1.)))],
                     "parents": {0: 4, 1: 8},
                     "shared_edges": [(0, 1, ((0.5, 0.), (0.5, 1.)))]}
        first, second, a, b = water_parent_connectors(ownership)[0]
        self.assertEqual((first, second), (4, 8))
        self.assertGreater(b[1]-a[1], 0.0)  # Right normal points towards the second parent.
        ownership["bulk_cells"] = {1, 2}
        self.assertEqual(water_parent_connectors(ownership), [])

    def test_short_shared_edges_and_distinct_nearby_edges(self):
        first = ((0.5, 0.3), (0.500000000001, 0.3), (0.5, 0.300000000001))
        adjacent = ((0.5, 0.3), (0.5, 0.300000000001), (0.49, 0.3))
        separated = tuple((x-1e-11, y) for x, y in adjacent)
        self.assertTrue(_shared_edge(first, adjacent, 1e-10))
        self.assertFalse(_shared_edge(first, separated, 1e-10))

    def test_physical_segments_follow_water_to_air_normal(self):
        ownership = {"pieces": [(1, ((0., 0.), (0.5, 0.), (0.5, 0.5), (0., 0.5))),
                                 (2, ((0.5, 0.), (1., 0.), (1., 0.5), (0.5, 0.5)))],
                     "parents": {0: 4, 1: 8}}
        segments = water_physical_segments([(0., 0.5), (1., 0.5)], ownership)
        self.assertEqual(len(segments), 2)
        self.assertEqual([item[0] for item in segments], [4, 8])
        for _, start, end in segments:
            self.assertGreater(start[0], end[0])
        with self.assertRaisesRegex(ValueError, "Uncovered"):
            water_physical_segments([(0., 0.6), (1., 0.6)], ownership)

    def test_coincident_physical_intervals_are_merged_only_for_same_parent(self):
        polygon = ((0., 0.), (1., 0.), (1., 0.5), (0., 0.5))
        near_polygon = tuple((x, y+1e-12) for x, y in polygon)
        ownership = {"pieces": [(1, polygon), (2, near_polygon)], "parents": {0: 4, 1: 4}}
        segments = water_physical_segments([(0., 0.5), (1., 0.5)], ownership)
        self.assertEqual(segments, [(4, (1., 0.5), (0., 0.5))])
        ownership["parents"][1] = 8
        with self.assertRaisesRegex(ValueError, "Overlapping water support"):
            water_physical_segments([(0., 0.5), (1., 0.5)], ownership)

    def test_physical_segments_cover_contour(self):
        model, patch, part = self.make_parts(lambda x, y: y-0.6)
        overlay = build_water_overlay(patch, part)
        ownership = assign_water_parents(patch, overlay)
        segments = water_physical_segments([(0., 0.6), (0.5, 0.6), (1., 0.6)], ownership)
        self.assertAlmostEqual(sum(math.dist(a, b) for _, a, b in segments), 1.0, places=12)

    def test_gap_triangulation_conserves_area(self):
        model, patch, part = self.make_parts(lambda x, y: y-0.6)
        overlay = build_water_overlay(patch, part)
        ownership = assign_water_parents(patch, overlay)
        triangles = _prepare_water_gap_triangles(patch, overlay, ownership, 1e-10)
        area = sum(abs((b[0]-a[0])*(c[1]-a[1])-(b[1]-a[1])*(c[0]-a[0]))/2
                   for _, (a, b, c) in triangles)
        gap_area = sum(value for cell, value in overlay["water_areas"].items()
                       if cell not in ownership["bulk_cells"])
        self.assertAlmostEqual(area, gap_area, places=12)

    def test_overlay_history_uses_same_water_support_and_parent(self):
        model, patch, part = self.make_parts(lambda x, y: y-0.6)
        overlay = build_water_overlay(patch, part)
        ownership = assign_water_parents(patch, overlay)
        history = PhaseHistory("water")
        history.capture_water_overlay(patch, overlay, ownership, 0.)
        sampler = CFD.TwoFluidPhaseVelocitySampler(history.slots[0][1], "water", 1e-10)
        for x, y in ((0.2, 0.1), (0.3, 0.55), (0.7, 0.58)):
            self.assertVectorAlmostEqual(sampler.Sample(x, y), (x+2*y, 2*x-y, 0.0), places=10)
        with self.assertRaisesRegex(RuntimeError, "No physical water velocity support"):
            sampler.Sample(0.25, 0.7)

    def test_gap_elements_are_created_on_parent_nodes(self):
        if not hasattr(CFD, "CreateQSVMSGapTriangle") or not hasattr(CFD, "CreateQSVMSGapConnector"):
            self.skipTest("Rebuild FluidDynamicsApplication for the gap factories")
        model, patch, part = self.make_parts(lambda x, y: y-0.6, "TimeIntegratedQSVMS2D4N")
        overlay = build_water_overlay(patch, part)
        ownership = assign_water_parents(patch, overlay)
        destination = patch.CreateSubModelPart("GapVolumes")
        elements = create_water_gap_elements(patch, destination, overlay, ownership)
        self.assertGreater(len(elements), 0)
        self.assertEqual(destination.NumberOfElements(), len(elements))
        bulk_area = sum(overlay["cell_areas"][cell_id] for cell_id in overlay["pieces"]
                        if overlay["air_areas"][cell_id] == 0.0)
        expected_gap = overlay["water_area"]-bulk_area
        for element in elements:
            geometry = element.GetGeometry()
            self.assertEqual(len(geometry), 4)
        gap_area = sum(weight for _, _, weight in KM.FemMultipatchUtilities.GetGaussPointsWithWeights(destination))
        self.assertAlmostEqual(gap_area, expected_gap, places=10)
        connector_part = patch.CreateSubModelPart("GapInterfaces")
        connectors = create_water_gap_connectors(patch, connector_part, patch.GetProperties()[1], ownership)
        self.assertGreater(len(connectors), 0)
        self.assertEqual(connector_part.NumberOfConditions(), len(connectors))

    def test_cpp_batched_creation_matches_individual_factories(self):
        if not hasattr(CFD, "CreateQSVMSGapTriangles") or not hasattr(CFD, "CreateQSVMSGapConnectors"):
            self.skipTest("Rebuild FluidDynamicsApplication for batched creation")
        model, patch, part = self.make_parts(lambda x, y: y-0.6, "TimeIntegratedQSVMS2D4N")
        triangle = ((0., 0.5), (0.5, 0.5), (0.25, 0.6))
        individual = patch.CreateSubModelPart("Individual")
        batch = patch.CreateSubModelPart("Batch")
        element = CFD.CreateQSVMSGapTriangle(100, patch.GetElement(1), triangle)
        individual.AddElement(element)
        result = CFD.CreateQSVMSGapTriangles(patch, batch, 101, [(1, triangle)])
        self.assertEqual(len(result), 1)
        first = KM.FemMultipatchUtilities.GetGaussPointsWithWeights(individual)
        second = KM.FemMultipatchUtilities.GetGaussPointsWithWeights(batch)
        self.assertEqual(len(first), len(second))
        for (_, point, weight), (_, other_point, other_weight) in zip(first, second):
            self.assertVectorAlmostEqual(point, other_point, places=12)
            self.assertAlmostEqual(weight, other_weight, places=12)
        endpoints = ((0.5, 0.5), (0.5, 0.6))
        reference = CFD.CreateQSVMSGapConnector(individual, 1, patch.GetElement(1),
                                                patch.GetElement(2), patch.GetProperties()[1], endpoints)
        conditions = CFD.CreateQSVMSGapConnectors(patch, batch, 2, patch.GetProperties()[1],
                                                  [(1, 2, endpoints)])
        self.assertEqual(len(conditions), 1)
        self.assertEqual([node.Id for node in conditions[0].GetGeometry()],
                         [node.Id for node in reference.GetGeometry()])

    def test_ambiguous_triangle_is_rejected(self):
        model, patch, part = self.make_parts(lambda x, y: y-0.3)
        for node in next(iter(part.Elements)).GetGeometry():
            node.SetSolutionStepValue(KM.DISTANCE, 0.0)
        with self.assertRaisesRegex(ValueError, "Ambiguous"):
            build_water_overlay(patch, part)

    def test_assemble_one_phase_water_entities(self):
        if not hasattr(CFD, "CreateQSVMSGapTriangle") or not hasattr(CFD, "CreateQSVMSGapConnector"):
            self.skipTest("Rebuild FluidDynamicsApplication for the gap factories")
        model, patch, part = self.make_parts(lambda x, y: y-0.6, "TimeIntegratedQSVMS2D4N")
        computing, overlay, ownership = assemble_water_overlay(patch, part, patch.GetProperties()[1], "Computing")
        self.assertEqual(computing.GetSubModelPart("WaterBulk").NumberOfElements(), 2)
        self.assertGreater(computing.GetSubModelPart("GapVolumes").NumberOfElements(), 0)
        self.assertGreater(computing.GetSubModelPart("GapInterfaces").NumberOfConditions(), 0)
        self.assertFalse(any(node.IsFixed(KM.PRESSURE) for node in computing.Nodes))
        self.assertTrue(all(node.Id in {n.Id for n in patch.Nodes} for node in computing.Nodes))
        self.assertAlmostEqual(overlay["water_area"], 0.6, places=12)

    def test_pressure_pin_rejected_and_generated_entities_removed(self):
        if not hasattr(CFD, "CreateQSVMSGapTriangle") or not hasattr(CFD, "CreateQSVMSGapConnector"):
            self.skipTest("Rebuild FluidDynamicsApplication for the gap factories")
        model, patch, part = self.make_parts(lambda x, y: y-0.6, "TimeIntegratedQSVMS2D4N")
        patch.GetNode(1).Fix(KM.PRESSURE)
        original_ids = {element.Id for element in patch.Elements}
        with self.assertRaisesRegex(ValueError, "no fixed pressure"):
            assemble_water_overlay(patch, part, patch.GetProperties()[1], "Computing")
        self.assertFalse(patch.HasSubModelPart("Computing"))
        self.assertEqual({element.Id for element in patch.Elements}, original_ids)

    def test_overlapping_triangles_do_not_hide_equal_area_hole(self):
        model, patch, part = self.make_parts(lambda x, y: y-0.3)
        first, second = list(part.Elements)[:2]
        ids = [node.Id for node in first.GetGeometry()]
        replacement_id = second.Id
        part.RemoveElement(replacement_id)
        part.CreateNewElement("Element2D3N", replacement_id, ids, part.GetProperties()[1])
        with self.assertRaisesRegex(ValueError, "Overlapping level-set triangles"):
            build_water_overlay(patch, part)


if __name__ == "__main__":
    KratosUnittest.main()
