"""Regression for roundoff-scale pieces in the body-fitted dam-break overlay."""
import json
import math
import os
from pathlib import Path

import KratosMultiphysics as KM
import KratosMultiphysics.FluidDynamicsApplication as CFD
import KratosMultiphysics.KratosUnittest as KratosUnittest
from KratosMultiphysics.FluidDynamicsApplication.general_level_set_overlay import water_physical_segments
from KratosMultiphysics.FluidDynamicsApplication.two_fluid_level_set_geometry import (
    body_fitted_rectilinear_topology, create_body_fitted_transport_mesh, extract_fixed_solid_contour_components)


class TestFixedSolidRoundoffOverlay(KratosUnittest.TestCase):
    @staticmethod
    def _create_fluid(model, topology):
        fluid = model.CreateModelPart("Fluid")
        properties = fluid.CreateNewProperties(1)
        for node_id, x, y in topology[0]:
            fluid.CreateNewNode(node_id, x, y, 0.0)
        for element_id, nodes in enumerate(topology[1], 1):
            fluid.CreateNewElement("Element2D4N", element_id, nodes, properties)
        return fluid

    def _verify_interface_coverage(self, fluid, level, solids, shortest_edge=None):
        tolerance = 1e-10
        before = [node.GetSolutionStepValue(KM.DISTANCE) for node in level.Nodes]
        contours = extract_fixed_solid_contour_components(level, solids, tolerance)
        overlay = CFD.BuildFixedSolidPhaseOverlay(fluid, level, solids, tolerance, True, True)
        pieces, parents, _, bulk, gaps, _ = CFD.BuildFixedSolidGapOwnership(
            fluid, overlay, solids, 0, tolerance, False, True, .5, .1)
        segments = water_physical_segments(contours, {"pieces": pieces, "parents": dict(enumerate(parents))}, tolerance)
        contour_lengths = [math.dist(a, b) for chain in contours for a, b in zip(chain, chain[1:])]
        segment_lengths = [math.dist(a, b) for _, a, b in segments]
        self.assertGreater(math.fsum(contour_lengths), 0.0)
        self.assertAlmostEqual(math.fsum(segment_lengths), math.fsum(contour_lengths), places=12)
        if shortest_edge is not None:
            self.assertAlmostEqual(min(contour_lengths), shortest_edge, delta=1e-14)
            self.assertAlmostEqual(min(segment_lengths), shortest_edge, delta=1e-14)
        self.assertEqual(before, [node.GetSolutionStepValue(KM.DISTANCE) for node in level.Nodes])
        area = math.fsum(overlay[2].values())
        self.assertAlmostEqual(area + math.fsum(overlay[3].values()), overlay[4], places=12)
        gap_areas = [
            0.5*((b[0]-a[0])*(c[1]-a[1]) - (b[1]-a[1])*(c[0]-a[0]))
            for _, (a, b, c) in gaps
        ]
        self.assertTrue(all(gap_area > 0.0 for gap_area in gap_areas))
        bulk_area = math.fsum(fluid.GetElement(cell).GetGeometry().Area() for cell in bulk)
        self.assertAlmostEqual(bulk_area + math.fsum(gap_areas), area, places=12)
        return area

    def test_short_contour_clipping_keeps_resolvable_intervals(self):
        tolerance = 1e-10
        delta = 2.0**-35
        solids = [[(.5, .25), (.75, .25), (.75, .75), (.5, .75)]]
        start, contact = (.5 - delta, .5), (.5, .5)
        outside = [(start, contact), ((.75, .5), (1.0, .5))]
        for chain in ([start, (1.0, .5)], [start, (.5 + delta, .5), (1.0, .5)]):
            clipped = CFD.ClipFixedSolidContours([chain], solids, tolerance)
            self.assertEqual([tuple(map(tuple, piece)) for piece in clipped], outside)
        with self.assertRaisesRegex(RuntimeError, "Invalid contour segment"):
            CFD.ClipFixedSolidContours([[start, start]], solids, tolerance)
        with self.assertRaisesRegex(RuntimeError, "coincides with a solid boundary"):
            CFD.ClipFixedSolidContours([[contact, (.5, .5 + delta)]], solids, tolerance)

    def test_short_contour_parent_matching_requires_full_unique_coverage(self):
        tolerance = 1e-10
        delta = 2.0**-35
        a, middle, b = (.5, .5), (.5 + delta, .5), (.5 + 2.0*delta, .5)
        first = (1, [a, middle, (.5, .25)])
        second = (2, [middle, b, (.5 + 2.0*delta, .25)])
        full = (1, [a, b, (.5, .25)])
        def match(pieces, contour=(a, b)):
            ownership = {"pieces": pieces, "parents": {i: piece[0] for i, piece in enumerate(pieces)}}
            return water_physical_segments(list(contour), ownership, tolerance)

        self.assertEqual(match([first, second]), [(1, middle, a), (2, b, middle)])
        with self.assertRaisesRegex(ValueError, "Uncovered physical water interface"):
            match([first])
        with self.assertRaisesRegex(ValueError, "Overlapping water support"):
            match([full, second])
        with self.assertRaisesRegex(ValueError, "degenerate segment"):
            match([full], (a, a))

    def test_fixed_solid_near_zero_contour_matches_phase_polygons(self):
        model = KM.Model()
        solids = [[(.75, 0.0), (1.0, 0.0), (1.0, .25), (.75, .25)]]
        bounds = ((0.0, 0.0), (1.0, 1.0))
        divisions = (4, 4)
        topology = body_fitted_rectilinear_topology(*bounds, divisions, solids)
        fluid = self._create_fluid(model, topology)
        level = create_body_fitted_transport_mesh(model, "LevelSet", *bounds, divisions, solids, topology=topology)
        for offset in (6.67e-11, -6.67e-11, 2e-10, -2e-10):
            with self.subTest(offset=offset):
                for node in level.Nodes:
                    node.SetSolutionStepValue(KM.DISTANCE, 0.1 * (node.Y - .5) + offset)
                area = self._verify_interface_coverage(fluid, level, solids)
                expected_area = .5 - .25**2
                if abs(offset) > 1e-10:
                    expected_area -= offset / .1
                self.assertAlmostEqual(area, expected_area, places=13)

    def _verify_saved_interface_coverage(self, run, shortest_edge=None):
        env = f"GINO_RUN{run}_DIR"
        directory = Path(os.environ.get(env, ""))
        snapshot = directory / "failure_level_set.npz"
        if not snapshot.is_file():
            self.skipTest(f"Set {env} to the saved debug_convection_predictor_run{run} directory")
        import numpy as np

        model = KM.Model()
        project = json.loads((directory / "ProjectParameters_snapshot.json").read_text())
        mesh = project["solver_settings"]["mesh_settings"]
        obstacle = project["benchmark_settings"]["obstacle"]
        x0, x1, height = (obstacle[key] for key in ("x_min", "x_max", "height"))
        solids = [[(x0, 0.0), (x1, 0.0), (x1, height), (x0, height)]]
        topology = body_fitted_rectilinear_topology(
            (0., 0.), (mesh["width"], mesh["height"]),
            (mesh["number_of_divisions_x"], mesh["number_of_divisions_y"]), solids)
        fluid = self._create_fluid(model, topology)
        level = model.CreateModelPart("LevelSet")
        level.AddNodalSolutionStepVariable(KM.DISTANCE)
        properties = level.CreateNewProperties(1)
        with np.load(snapshot) as saved:
            for node_id, (x, y), distance in zip(saved["node_ids"], saved["coordinates"], saved["distance_history"]):
                node = level.CreateNewNode(int(node_id), float(x), float(y), 0.0)
                node.SetSolutionStepValue(KM.DISTANCE, float(distance[0]))
            for i, triangle in enumerate(saved["triangle_node_ids"], 1):
                level.CreateNewElement("Element2D3N", i, list(map(int, triangle)), properties)
        area = self._verify_interface_coverage(fluid, level, solids, shortest_edge)
        self.assertAlmostEqual(area, CFD.FixedSolidLevelSetWaterArea(level, solids), delta=1e-12)
        return area

    def test_saved_run176_near_zero_interface_coverage(self):
        self._verify_saved_interface_coverage(176)

    def test_saved_run192_short_edge_keeps_physical_area_and_coverage(self):
        area = self._verify_saved_interface_coverage(192, shortest_edge=8.422023380664096e-11)
        self.assertAlmostEqual(area, 0.04286555810382864, delta=1e-12)

    def test_saved_run195_lid_ownership(self):
        directory = Path(os.environ.get("GINO_RUN195_DIR", ""))
        snapshot = directory / "failure_level_set.npz"
        if not snapshot.is_file():
            self.skipTest("Set GINO_RUN195_DIR to the saved run 195 directory")
        import numpy as np

        project = json.loads((directory / "ProjectParameters_snapshot.json").read_text())
        mesh = project["solver_settings"]["mesh_settings"]
        obstacle = project["benchmark_settings"]["obstacle"]
        x0, x1, height = (obstacle[key] for key in ("x_min", "x_max", "height"))
        solids = [[(x0, 0.), (x1, 0.), (x1, height), (x0, height)]]
        model = KM.Model()
        topology = body_fitted_rectilinear_topology(
            (0., 0.), (mesh["width"], mesh["height"]),
            (mesh["number_of_divisions_x"], mesh["number_of_divisions_y"]), solids)
        fluid = self._create_fluid(model, topology)
        level = model.CreateModelPart("LevelSet")
        level.AddNodalSolutionStepVariable(KM.DISTANCE)
        properties = level.CreateNewProperties(1)
        with np.load(snapshot) as saved:
            for node_id, (x, y) in zip(saved["node_ids"], saved["coordinates"]):
                level.CreateNewNode(int(node_id), float(x), float(y), 0.)
            for i, triangle in enumerate(saved["triangle_node_ids"], 1):
                level.CreateNewElement("Element2D3N", i, list(map(int, triangle)), properties)
            for slot in (2, 1, 0):
                with self.subTest(step=894-slot):
                    for node_id, distance in zip(saved["node_ids"], saved["distance_history"][:, slot]):
                        level.GetNode(int(node_id)).SetSolutionStepValue(KM.DISTANCE, float(distance))
                    overlay = CFD.BuildFixedSolidPhaseOverlay(fluid, level, solids, 1e-10, True, True)
                    ownership = CFD.BuildFixedSolidGapOwnership(
                        fluid, overlay, solids, 0, 1e-10, False, True, .5, .1,
                        [False, False, False, True])
                    roof = [record for record in CFD.FindFixedSolidTankBoundaryParents(
                        fluid, ownership, 0, 1e-10) if record[1] == 3]
                    self.assertTrue(roof)
                    self.assertTrue(all(record[2] == 9968 for record in roof))
                    gap_area = math.fsum(
                        0.5*((b[0]-a[0])*(c[1]-a[1])-(b[1]-a[1])*(c[0]-a[0]))
                        for _, (a, b, c) in ownership[4])
                    bulk_area = math.fsum(fluid.GetElement(cell).GetGeometry().Area() for cell in ownership[3])
                    self.assertAlmostEqual(gap_area + bulk_area, math.fsum(overlay[2].values()), places=12)

    def test_body_fitted_dam_break_initial_ownership(self):
        model = KM.Model()
        solids = [[(0.292, 0.0), (0.316, 0.0), (0.316, 0.048), (0.292, 0.048)]]
        bounds = ((0.0, 0.0), (0.584, 0.584))
        fluid_topology = body_fitted_rectilinear_topology(*bounds, (80, 80), solids)
        level_topology = body_fitted_rectilinear_topology(*bounds, (160, 160), solids)
        fluid = self._create_fluid(model, fluid_topology)
        level = create_body_fitted_transport_mesh(model, "LevelSet", *bounds, (160, 160), solids,
                                                 topology=level_topology)
        for node in level.Nodes:
            dx, dy = node.X - 0.1461, node.Y - 0.292
            node.SetSolutionStepValue(KM.DISTANCE,
                                      math.hypot(max(dx, 0.0), max(dy, 0.0)) + min(max(dx, dy), 0.0))
        overlay = CFD.BuildFixedSolidPhaseOverlay(fluid, level, solids, 1e-10, True, True)
        ownership = CFD.BuildFixedSolidGapOwnership(fluid, overlay, solids, 0, 1e-10, False)
        self.assertEqual(len(ownership[0]), len(ownership[1]))
        self.assertTrue(ownership[3])
        # Compare with the actual P1 level-set geometry: interpolation near
        # the column corner does not reproduce the exact rectangle area.
        self.assertAlmostEqual(sum(overlay[2].values()), CFD.FixedSolidLevelSetWaterArea(level, solids), places=11)
        self.assertAlmostEqual(sum(overlay[2].values()) + sum(overlay[3].values()), overlay[4], places=11)


if __name__ == "__main__":
    KratosUnittest.main()
