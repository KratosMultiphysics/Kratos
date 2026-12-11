"""Multiple-component P1 interface extraction checks."""
import math
import json
import os
from pathlib import Path
from unittest import mock

import KratosMultiphysics as KM
import KratosMultiphysics.FluidDynamicsApplication as CFD
import KratosMultiphysics.KratosUnittest as KratosUnittest
from KratosMultiphysics.FluidDynamicsApplication.two_fluid_level_set_transport import TwoFluidLevelSetTransport
from KratosMultiphysics.FluidDynamicsApplication import two_fluid_level_set_geometry as geometry


class TestGeneralContourComponents(KratosUnittest.TestCase):
    def test_cleanup_area_factor_controls_water_air_and_wall_components(self):
        fluid = self.full_cleanup_patch()
        for phase in ("water", "air", "wall"):
            for factor in (0.0, 0.5, 1.0, 2.0, math.pi):
                with self.subTest(phase=phase, factor=factor):
                    model = KM.Model()
                    part = geometry.create_transport_mesh(model, "Level", (0., 0.), (1., 1.), (80, 80))
                    for node in part.Nodes:
                        if phase == "wall":
                            value = min(math.hypot(node.X-.7, node.Y)-.065,
                                        math.hypot(node.X-.2, node.Y-.5)-.12)
                        elif phase == "air":
                            value = max(node.Y-.32, .075-math.hypot(node.X-.5, node.Y-.15))
                        else:
                            value = min(node.Y-.32, math.hypot(node.X-.7, node.Y-.7)-.075)
                        node.SetSolutionStepValue(KM.DISTANCE, value)
                    before = {node.Id: node.GetSolutionStepValue(KM.DISTANCE) for node in part.Nodes}
                    contours = geometry.extract_general_contour_components(part)
                    initial_area = CFD.FixedSolidLevelSetWaterArea(part, [])
                    records, change = geometry.remove_small_isolated_water(
                        part, fluid, 1e-10, remove_wall_attached=phase == "wall",
                        minimum_parent_water_fraction=.9, remove_water=phase != "air",
                        remove_enclosed_air=phase == "air", cleanup_area_factor=factor)
                    removed = factor >= (1.0 if phase == "wall" else 2.0)
                    self.assertEqual(len(records), int(removed))
                    self.assertAlmostEqual(change, CFD.FixedSolidLevelSetWaterArea(part, [])-initial_area, places=12)
                    if removed:
                        self.assertIn(geometry.extract_general_contour_components(part)[0], contours)
                        changed = set(records[0]["nodes"])
                        for node in part.Nodes:
                            if node.Id not in changed:
                                self.assertEqual(node.GetSolutionStepValue(KM.DISTANCE), before[node.Id])
                    else:
                        self.assertEqual(change, 0.0)
                        self.assertEqual(before, {node.Id: node.GetSolutionStepValue(KM.DISTANCE)
                                                  for node in part.Nodes})

    def test_cleanup_area_factor_validation_and_zero_skips_cleanup(self):
        for invalid in (-1.0, math.inf, math.nan, True, "1"):
            with self.subTest(invalid=invalid):
                with self.assertRaisesRegex(ValueError, "cleanup_area_factor"):
                    TwoFluidLevelSetTransport(KM.Model(), "Invalid", (0., 0.), (1., 1.), (10, 10),
                                              KM.SkylineLUFactorizationSolver(), cleanup_area_factor=invalid)
        transport = TwoFluidLevelSetTransport(
            KM.Model(), "ZeroCleanup", (0., 0.), (1., 1.), (10, 10), KM.SkylineLUFactorizationSolver(),
            remove_small_isolated_water=True, remove_small_enclosed_air=True,
            cleanup_area_factor=0.0)
        with mock.patch("KratosMultiphysics.FluidDynamicsApplication.two_fluid_level_set_transport.remove_small_isolated_water") as cleanup:
            self.assertEqual(transport.cleanup_isolated_water(), ([], 0.0))
            cleanup.assert_not_called()
        self.assertEqual(transport._isolated_water_cleanup_seconds, 0.0)

    def test_wall_cleanup_reuses_overlay_only_if_field_is_unchanged(self):
        fluid = self.full_cleanup_patch()
        for with_droplet in (False, True):
            def distance(x, y):
                background = .68 - y
                return min(background, math.hypot(x-.7, y)-.012) if with_droplet else background

            model_a, original = self.make_mesh(distance)
            model_b, cached = self.make_mesh(distance)
            reference = geometry.remove_small_isolated_water(
                original, fluid, 1e-10, remove_wall_attached=True,
                minimum_parent_water_fraction=.2, remove_enclosed_air=True)
            overlay = []
            actual = geometry.remove_small_isolated_water(
                cached, fluid, 1e-10, remove_wall_attached=True,
                minimum_parent_water_fraction=.2, remove_enclosed_air=True,
                physical_overlay_out=overlay)
            self.assertEqual(reference, actual)
            self.assertEqual([node.GetSolutionStepValue(KM.DISTANCE) for node in original.Nodes],
                             [node.GetSolutionStepValue(KM.DISTANCE) for node in cached.Nodes])
            self.assertEqual(bool(reference[0]), with_droplet)
            self.assertEqual(overlay[0] is None, with_droplet)
            if not with_droplet:
                fresh = CFD.BuildFixedSolidPhaseOverlay(fluid, cached, [], 1e-10, False, False)
                self.assertEqual(overlay[0], fresh)

    def test_water_droplet_inside_air_preserves_enclosing_interface(self):
        model = KM.Model()
        part = geometry.create_transport_mesh(model, "Level", (0., 0.), (1., 1.), (40, 40))
        for node in part.Nodes:
            radius = math.hypot(node.X-.5, node.Y-.5)
            node.SetSolutionStepValue(KM.DISTANCE, min(.2-radius, radius-.02))
        before = geometry.extract_general_contour_components(part)
        old_area = CFD.FixedSolidLevelSetWaterArea(part, [])
        records, change = geometry.remove_small_isolated_water(part, self.full_cleanup_patch(), 1e-10)
        self.assertEqual(len(records), 1)
        self.assertEqual(records[0]["phase"], "water")
        self.assertLess(change, 0.)
        self.assertAlmostEqual(change, CFD.FixedSolidLevelSetWaterArea(part, [])-old_area, places=12)
        after = geometry.extract_general_contour_components(part)
        self.assertEqual(len(after), 1)
        self.assertIn(after[0], before)

    def test_enclosed_air_cleanup_is_opt_in_and_reports_area(self):
        model = KM.Model()
        part = geometry.create_transport_mesh(model, "Level", (0., 0.), (1., 1.), (40, 40))
        for node in part.Nodes:
            node.SetSolutionStepValue(KM.DISTANCE, max(node.Y-.32, .02-math.hypot(node.X-.5, node.Y-.15)))
        fluid = self.full_cleanup_patch()
        before = {node.Id: node.GetSolutionStepValue(KM.DISTANCE) for node in part.Nodes}
        records, _ = geometry.remove_small_isolated_water(part, fluid, 1e-10)
        self.assertEqual(records, [])
        self.assertEqual(before, {node.Id: node.GetSolutionStepValue(KM.DISTANCE) for node in part.Nodes})
        old_area = CFD.FixedSolidLevelSetWaterArea(part, [])
        records, change = geometry.remove_small_isolated_water(part, fluid, 1e-10,
                                                               remove_water=False, remove_enclosed_air=True)
        self.assertEqual(len(records), 1)
        self.assertEqual(records[0]["phase"], "air")
        self.assertGreater(change, 0.)
        self.assertAlmostEqual(change, CFD.FixedSolidLevelSetWaterArea(part, [])-old_area, places=12)

    def test_closed_cleanup_uses_physical_area(self):
        fluid = self.full_cleanup_patch()
        for phase in ("water", "air"):
            for radius, removed in ((.075, True), (.095, True), (.105, False)):
                with self.subTest(phase=phase, radius=radius):
                    model = KM.Model()
                    part = geometry.create_transport_mesh(model, "Level", (0., 0.), (1., 1.), (80, 80))
                    center = (.7, .7) if phase == "water" else (.5, .15)
                    for node in part.Nodes:
                        circle = math.hypot(node.X-center[0], node.Y-center[1])
                        value = (min(node.Y-.32, circle-radius) if phase == "water" else
                                 max(node.Y-.32, radius-circle))
                        node.SetSolutionStepValue(KM.DISTANCE, value)
                    before = {node.Id: node.GetSolutionStepValue(KM.DISTANCE) for node in part.Nodes}
                    contours = geometry.extract_general_contour_components(part)
                    loop = next(chain for chain in contours if chain[0] == chain[-1])
                    area = .5*abs(sum((a[0]-loop[0][0])*(b[1]-loop[0][1]) -
                                      (b[0]-loop[0][0])*(a[1]-loop[0][1])
                                      for a, b in zip(loop, loop[1:])))
                    cutoff = math.pi*.1**2
                    if removed:
                        self.assertLess(area, cutoff)
                    else:
                        self.assertGreater(area, cutoff)
                    old_area = CFD.FixedSolidLevelSetWaterArea(part, [])
                    records, change = geometry.remove_small_isolated_water(
                        part, fluid, 1e-10, remove_water=phase == "water", remove_enclosed_air=phase == "air")
                    self.assertEqual(len(records), int(removed))
                    self.assertAlmostEqual(change, CFD.FixedSolidLevelSetWaterArea(part, [])-old_area, places=12)
                    if removed:
                        self.assertEqual(records[0]["phase"], phase)
                        self.assertGreater(change if phase == "air" else -change, 0.)
                        remaining = geometry.extract_general_contour_components(part)
                        self.assertEqual(len(remaining), 1)
                        self.assertIn(remaining[0], contours)
                        changed_nodes = set(records[0]["nodes"])
                        for node in part.Nodes:
                            if node.Id not in changed_nodes:
                                self.assertEqual(before[node.Id], node.GetSolutionStepValue(KM.DISTANCE))
                    else:
                        self.assertEqual(change, 0.)
                        self.assertEqual(before, {node.Id: node.GetSolutionStepValue(KM.DISTANCE)
                                                  for node in part.Nodes})

    def test_air_bubble_containing_water_is_preserved(self):
        model = KM.Model()
        part = geometry.create_transport_mesh(model, "Level", (0., 0.), (1., 1.), (80, 80))
        for node in part.Nodes:
            radius = math.hypot(node.X-.5, node.Y-.5)
            node.SetSolutionStepValue(KM.DISTANCE, min(.04-radius, radius-.015))
        original = {node.Id: node.GetSolutionStepValue(KM.DISTANCE) for node in part.Nodes}
        records, _ = geometry.remove_small_isolated_water(part, self.full_cleanup_patch(), 1e-10,
                                                           remove_water=False, remove_enclosed_air=True)
        self.assertEqual(records, [])
        self.assertEqual(original, {node.Id: node.GetSolutionStepValue(KM.DISTANCE) for node in part.Nodes})

    def test_long_thin_closed_components_use_area(self):
        for phase in ("water", "air"):
            with self.subTest(phase=phase):
                model = KM.Model()
                part = geometry.create_transport_mesh(model, "Level", (0., 0.), (1., 1.), (80, 80))
                center = (.7, .7) if phase == "water" else (.5, .15)
                for node in part.Nodes:
                    rectangle = max(abs(node.X-center[0])-.12, abs(node.Y-center[1])-.014)
                    node.SetSolutionStepValue(KM.DISTANCE,
                        min(node.Y-.32, rectangle) if phase == "water" else max(node.Y-.32, -rectangle))
                before = geometry.extract_general_contour_components(part)
                area_before = CFD.FixedSolidLevelSetWaterArea(part, [])
                records, change = geometry.remove_small_isolated_water(
                    part, self.full_cleanup_patch(), 1e-10,
                    remove_water=phase == "water", remove_enclosed_air=phase == "air")
                self.assertEqual(len(records), 1)
                self.assertEqual(records[0]["phase"], phase)
                self.assertGreater(records[0]["diameter"], 2.*records[0]["local_edge"])
                self.assertLess(abs(change), math.pi*records[0]["local_edge"]**2)
                self.assertGreater(change if phase == "air" else -change, 0.)
                self.assertAlmostEqual(change, CFD.FixedSolidLevelSetWaterArea(part, [])-area_before, places=12)
                after = geometry.extract_general_contour_components(part)
                self.assertEqual(len(after), 1)
                self.assertIn(after[0], before)

    def test_long_thin_wall_component_uses_area(self):
        model = KM.Model()
        part = geometry.create_transport_mesh(model, "Level", (0., 0.), (1., 1.), (80, 80))
        for node in part.Nodes:
            wall = max(abs(node.X-.7)-.13, node.Y-.018)
            node.SetSolutionStepValue(KM.DISTANCE, min(wall, math.hypot(node.X-.2, node.Y-.5)-.12))
        before = geometry.extract_general_contour_components(part)
        area_before = CFD.FixedSolidLevelSetWaterArea(part, [])
        records, change = geometry.remove_small_isolated_water(
            part, self.full_cleanup_patch(), 1e-10,
            remove_wall_attached=True, minimum_parent_water_fraction=.9)
        self.assertEqual(len(records), 1)
        self.assertGreater(records[0]["diameter"], 2.*records[0]["local_edge"])
        self.assertLess(-change, math.pi*records[0]["local_edge"]**2)
        self.assertLess(change, 0.)
        self.assertAlmostEqual(change, CFD.FixedSolidLevelSetWaterArea(part, [])-area_before, places=12)
        after = geometry.extract_general_contour_components(part)
        self.assertEqual(len(after), 1)
        self.assertIn(after[0], before)

    def test_large_and_fixed_air_bubbles_are_preserved(self):
        for radius, fixed in ((.12, False), (.02, True)):
            model, part = self.make_mesh(lambda x, y: max(y-.32, radius-math.hypot(x-.5, y-.15)))
            if fixed:
                node = min(part.Nodes, key=lambda n: math.hypot(n.X-.5, n.Y-.15))
                node.AddDof(KM.DISTANCE)
                node.Fix(KM.DISTANCE)
            original = {node.Id: node.GetSolutionStepValue(KM.DISTANCE) for node in part.Nodes}
            records, _ = geometry.remove_small_isolated_water(part, self.full_cleanup_patch(), 1e-10,
                                                               remove_water=False, remove_enclosed_air=True)
            self.assertEqual(records, [])
            self.assertEqual(original, {node.Id: node.GetSolutionStepValue(KM.DISTANCE) for node in part.Nodes})

    def full_cleanup_patch(self):
        model = KM.Model()
        self.addCleanup(lambda: model)
        part = model.CreateModelPart("Fluid")
        properties = part.CreateNewProperties(1)
        for j in range(11):
            for i in range(11):
                part.CreateNewNode(j*11+i+1, i/10, j/10, 0.)
        for j in range(10):
            for i in range(10):
                a = j*11+i+1
                part.CreateNewElement("Element2D4N", j*10+i+1, [a, a+1, a+12, a+11], properties)
        return part

    def test_wall_cleanup_uses_component_fraction_and_preserves_neighbor(self):
        # Both wall droplets occupy one fluid parent; only the larger qualifies.
        model = KM.Model()
        part = geometry.create_transport_mesh(model, "Level", (0., 0.), (1., 1.), (40, 40))
        for node in part.Nodes:
            node.SetSolutionStepValue(KM.DISTANCE, min(
                math.hypot(node.X-.525, node.Y)-.006,
                math.hypot(node.X-.575, node.Y)-.012))
        fluid = self.full_cleanup_patch()
        before = {node.Id: node.GetSolutionStepValue(KM.DISTANCE) for node in part.Nodes}
        contours = geometry.extract_general_contour_components(part)
        records, _ = geometry.remove_small_isolated_water(part, fluid, 1e-10)
        self.assertEqual(records, [])
        records, change = geometry.remove_small_isolated_water(
            part, fluid, 1e-10, remove_wall_attached=True, minimum_parent_water_fraction=.015)
        self.assertEqual(len(records), 1)
        self.assertLess(change, 0.)
        removed = min(part.Nodes, key=lambda node: math.hypot(node.X-.525, node.Y))
        self.assertEqual(records[0]["nodes"], [removed.Id])
        self.assertLess(before[removed.Id], 0.)
        self.assertGreater(removed.GetSolutionStepValue(KM.DISTANCE), 0.)
        for node in part.Nodes:
            if node.Id != removed.Id:
                self.assertEqual(before[node.Id], node.GetSolutionStepValue(KM.DISTANCE))
        remaining = geometry.extract_general_contour_components(part)
        self.assertEqual(len(remaining), 1)
        self.assertIn(remaining[0], contours)

    def test_wall_cleanup_uses_physical_area(self):
        model = KM.Model()
        part = geometry.create_transport_mesh(model, "Level", (0., 0.), (1., 1.), (80, 80))
        for node in part.Nodes:
            node.SetSolutionStepValue(KM.DISTANCE, min(
                math.hypot(node.X-.7, node.Y)-.065,
                math.hypot(node.X-.2, node.Y-.5)-.12))
        before = geometry.extract_general_contour_components(part)
        old_area = CFD.FixedSolidLevelSetWaterArea(part, [])
        records, change = geometry.remove_small_isolated_water(
            part, self.full_cleanup_patch(), 1e-10,
            remove_wall_attached=True, minimum_parent_water_fraction=.9)
        self.assertEqual(len(records), 1)
        self.assertGreater(records[0]["diameter"], records[0]["local_edge"])
        self.assertLess(records[0]["diameter"], 2.*records[0]["local_edge"])
        self.assertLess(change, 0.)
        self.assertAlmostEqual(change, CFD.FixedSolidLevelSetWaterArea(part, [])-old_area, places=12)
        remaining = geometry.extract_general_contour_components(part)
        self.assertEqual(len(remaining), 1)
        self.assertIn(remaining[0], before)

    def test_wall_cleanup_area_threshold(self):
        fluid = self.full_cleanup_patch()
        for half_width, removed in ((.185, True), (.21, False)):
            with self.subTest(half_width=half_width):
                model = KM.Model()
                part = geometry.create_transport_mesh(model, "Level", (0., 0.), (1., 1.), (80, 80))
                for node in part.Nodes:
                    wall = max(abs(node.X-.7)-half_width, node.Y-.08)
                    node.SetSolutionStepValue(KM.DISTANCE,
                        min(wall, math.hypot(node.X-.2, node.Y-.5)-.12))
                before = {node.Id: node.GetSolutionStepValue(KM.DISTANCE) for node in part.Nodes}
                contours = geometry.extract_general_contour_components(part)
                old_area = CFD.FixedSolidLevelSetWaterArea(part, [])
                records, change = geometry.remove_small_isolated_water(
                    part, fluid, 1e-10, remove_wall_attached=True,
                    minimum_parent_water_fraction=.9)
                self.assertEqual(len(records), int(removed))
                self.assertAlmostEqual(change, CFD.FixedSolidLevelSetWaterArea(part, [])-old_area, places=12)
                if removed:
                    self.assertLess(change, 0.)
                    self.assertIn(geometry.extract_general_contour_components(part)[0], contours)
                    changed = set(records[0]["nodes"])
                    for node in part.Nodes:
                        if node.Id not in changed:
                            self.assertEqual(before[node.Id], node.GetSolutionStepValue(KM.DISTANCE))
                else:
                    self.assertEqual(change, 0.)
                    self.assertEqual(before, {node.Id: node.GetSolutionStepValue(KM.DISTANCE)
                                              for node in part.Nodes})

    def test_wall_cleanup_respects_size_fraction_and_fixed_nodes(self):
        fluid = self.full_cleanup_patch()
        for radius, fraction, fixed in ((.16, .9, False), (.04, .01, False), (.04, .9, True)):
            model, part = self.make_mesh(lambda x, y: min(math.hypot(x-.7, y)-radius,
                                                          math.hypot(x-.2, y-.5)-.12))
            if fixed:
                node = min(part.Nodes, key=lambda n: math.hypot(n.X-.7, n.Y))
                node.AddDof(KM.DISTANCE)
                node.Fix(KM.DISTANCE)
            original = {node.Id: node.GetSolutionStepValue(KM.DISTANCE) for node in part.Nodes}
            records, _ = geometry.remove_small_isolated_water(
                part, fluid, 1e-10, remove_wall_attached=True, minimum_parent_water_fraction=fraction)
            self.assertEqual(records, [])
            self.assertEqual(original, {node.Id: node.GetSolutionStepValue(KM.DISTANCE) for node in part.Nodes})

    def test_wall_cleanup_on_fitted_solid(self):
        solids = [[(.4, .4), (.6, .4), (.6, .6), (.4, .6)]]
        model = KM.Model()
        part = geometry.create_body_fitted_transport_mesh(
            model, "Level", (0., 0.), (1., 1.), (40, 40), solids)
        for node in part.Nodes:
            node.SetSolutionStepValue(KM.DISTANCE, min(math.hypot(node.X-.4, node.Y-.5)-.012,
                                                       math.hypot(node.X-.2, node.Y-.8)-.12))
        records, _ = geometry.remove_small_isolated_water(
            part, self.full_cleanup_patch(), 1e-10, solids, remove_wall_attached=True,
            minimum_parent_water_fraction=.2, body_fitted=True)
        self.assertEqual(len(records), 1)
        self.assertAlmostEqual(records[0]["location"][0], .394, places=3)

    def test_wall_cleanup_restores_distances_if_interface_changes(self):
        model, part = self.make_mesh(lambda x, y: min(math.hypot(x-.7, y)-.02,
                                                      math.hypot(x-.2, y-.5)-.12))
        original = {node.Id: node.GetSolutionStepValue(KM.DISTANCE) for node in part.Nodes}
        extract = geometry.extract_general_contour_components
        with mock.patch.object(geometry, "extract_general_contour_components",
                               side_effect=[extract(part), ValueError("bad geometry")]):
            with self.assertRaisesRegex(ValueError, "bad geometry"):
                geometry.remove_small_isolated_water(
                    part, self.full_cleanup_patch(), 1e-10, remove_wall_attached=True,
                    minimum_parent_water_fraction=.2)
        self.assertEqual(original, {node.Id: node.GetSolutionStepValue(KM.DISTANCE) for node in part.Nodes})

    def test_saved_run61_wall_component(self):
        run = Path(os.environ.get("GINO_RUN61_DIR", ""))
        if not (run / "failure_level_set.npz").is_file():
            self.skipTest("Set GINO_RUN61_DIR to the saved debug_convection_predictor_run61 directory")
        import numpy as np
        project = json.loads((run / "ProjectParameters_snapshot.json").read_text())
        settings = project["solver_settings"]
        mesh = settings["mesh_settings"]
        obstacle = project["benchmark_settings"]["obstacle"]
        solids = [[(obstacle["x_min"], 0.), (obstacle["x_max"], 0.),
                   (obstacle["x_max"], obstacle["height"]), (obstacle["x_min"], obstacle["height"])]]
        model = KM.Model()
        fluid = model.CreateModelPart("Fluid")
        properties = fluid.CreateNewProperties(1)
        nodes, elements = geometry.body_fitted_rectilinear_topology(
            (0., 0.), (mesh["width"], mesh["height"]),
            (mesh["number_of_divisions_x"], mesh["number_of_divisions_y"]), solids)
        for node_id, x, y in nodes:
            fluid.CreateNewNode(node_id, x, y, 0.)
        for i, element in enumerate(elements, 1):
            fluid.CreateNewElement("Element2D4N", i, list(element), properties)
        level = model.CreateModelPart("Level")
        level.AddNodalSolutionStepVariable(KM.DISTANCE)
        properties = level.CreateNewProperties(1)
        with np.load(run / "failure_level_set.npz") as data:
            for node_id, (x, y), values in zip(data["node_ids"], data["coordinates"], data["distance_history"]):
                level.CreateNewNode(int(node_id), float(x), float(y), 0.).SetSolutionStepValue(KM.DISTANCE, float(values[0]))
            for i, triangle in enumerate(data["triangle_node_ids"], 1):
                level.CreateNewElement("Element2D3N", i, [int(n) for n in triangle], properties)
        before = geometry.extract_fixed_solid_contour_components(level, solids, 1e-10)
        records, change = geometry.remove_small_isolated_water(
            level, fluid, 1e-10, solids, remove_wall_attached=True,
            minimum_parent_water_fraction=.2, body_fitted=True, fluid_body_fitted=True)
        target = [record for record in records if abs(record["location"][0]-.36015) < .003 and record["location"][1] < .004]
        self.assertEqual(len(target), 1)
        self.assertAlmostEqual(target[0]["diameter"], .00595352734, places=8)
        self.assertLess(change, 0.)
        after = geometry.extract_fixed_solid_contour_components(level, solids, 1e-10)
        self.assertGreaterEqual(len(before), len(after))
        for chain in after:
            self.assertIn(chain, before)

    def test_saved_run70_water_droplet_inside_air(self):
        run = Path(os.environ.get("GINO_RUN70_DIR", ""))
        if not (run / "failure_level_set.npz").is_file():
            self.skipTest("Set GINO_RUN70_DIR to the saved debug_convection_predictor_run70 directory")
        import numpy as np
        project = json.loads((run / "ProjectParameters_snapshot.json").read_text())
        mesh = project["solver_settings"]["mesh_settings"]
        obstacle = project["benchmark_settings"]["obstacle"]
        solids = [[(obstacle["x_min"], 0.), (obstacle["x_max"], 0.),
                   (obstacle["x_max"], obstacle["height"]), (obstacle["x_min"], obstacle["height"])]]
        model = KM.Model()
        fluid = model.CreateModelPart("Fluid")
        props = fluid.CreateNewProperties(1)
        nodes, elements = geometry.body_fitted_rectilinear_topology(
            (0., 0.), (mesh["width"], mesh["height"]),
            (mesh["number_of_divisions_x"], mesh["number_of_divisions_y"]), solids)
        for node_id, x, y in nodes:
            fluid.CreateNewNode(node_id, x, y, 0.)
        for i, element in enumerate(elements, 1):
            fluid.CreateNewElement("Element2D4N", i, list(element), props)
        level = model.CreateModelPart("Level")
        level.AddNodalSolutionStepVariable(KM.DISTANCE)
        props = level.CreateNewProperties(1)
        with np.load(run / "failure_level_set.npz") as data:
            for node_id, (x, y), values in zip(data["node_ids"], data["coordinates"], data["distance_history"]):
                level.CreateNewNode(int(node_id), float(x), float(y), 0.).SetSolutionStepValue(KM.DISTANCE, float(values[0]))
            for i, triangle in enumerate(data["triangle_node_ids"], 1):
                level.CreateNewElement("Element2D3N", i, [int(n) for n in triangle], props)
        before = geometry.extract_fixed_solid_contour_components(level, solids, 1e-10)
        area = CFD.FixedSolidLevelSetWaterArea(level, solids)
        records, change = geometry.remove_small_isolated_water(level, fluid, 1e-10, solids,
                                                               body_fitted=True, fluid_body_fitted=True)
        target = [r for r in records if 2938 in r["nodes"]]
        self.assertEqual(len(target), 1)
        self.assertEqual(target[0]["phase"], "water")
        self.assertAlmostEqual(target[0]["diameter"], .00178644846, delta=1e-9)
        self.assertAlmostEqual(change, CFD.FixedSolidLevelSetWaterArea(level, solids)-area, places=12)
        after = geometry.extract_fixed_solid_contour_components(level, solids, 1e-10)
        for chain in after:
            self.assertIn(chain, before)

    def test_saved_run138_removes_small_area_filament(self):
        run = Path(os.environ.get("GINO_RUN138_DIR", ""))
        if not (run / "failure_level_set.npz").is_file():
            self.skipTest("Set GINO_RUN138_DIR to the saved debug_convection_predictor_run138 directory")
        import numpy as np
        project = json.loads((run / "ProjectParameters_snapshot.json").read_text())
        mesh = project["solver_settings"]["mesh_settings"]
        obstacle = project["benchmark_settings"]["obstacle"]
        solids = [[(obstacle["x_min"], 0.), (obstacle["x_max"], 0.),
                   (obstacle["x_max"], obstacle["height"]), (obstacle["x_min"], obstacle["height"])]]
        model = KM.Model()
        fluid = model.CreateModelPart("Fluid")
        props = fluid.CreateNewProperties(1)
        nodes, elements = geometry.body_fitted_rectilinear_topology(
            (0., 0.), (mesh["width"], mesh["height"]),
            (mesh["number_of_divisions_x"], mesh["number_of_divisions_y"]), solids)
        for node_id, x, y in nodes:
            fluid.CreateNewNode(node_id, x, y, 0.)
        for i, element in enumerate(elements, 1):
            fluid.CreateNewElement("Element2D4N", i, list(element), props)
        level = model.CreateModelPart("Level")
        level.AddNodalSolutionStepVariable(KM.DISTANCE)
        props = level.CreateNewProperties(1)
        with np.load(run / "failure_level_set.npz") as data:
            for node_id, (x, y), values in zip(data["node_ids"], data["coordinates"], data["distance_history"]):
                level.CreateNewNode(int(node_id), float(x), float(y), 0.).SetSolutionStepValue(KM.DISTANCE, float(values[0]))
            for i, triangle in enumerate(data["triangle_node_ids"], 1):
                level.CreateNewElement("Element2D3N", i, [int(n) for n in triangle], props)
        before = geometry.extract_fixed_solid_contour_components(level, solids, 1e-10)
        values_before = {node.Id: node.GetSolutionStepValue(KM.DISTANCE) for node in level.Nodes}
        area_before = CFD.FixedSolidLevelSetWaterArea(level, solids)
        records, change = geometry.remove_small_isolated_water(
            level, fluid, 1e-10, solids, body_fitted=True, fluid_body_fitted=True)
        target = [record for record in records if .537 < record["location"][0] < .553 and
                  .128 < record["location"][1] < .131]
        self.assertEqual(len(target), 1)
        self.assertEqual(target[0]["phase"], "water")
        self.assertGreater(target[0]["diameter"], 2.*target[0]["local_edge"])
        self.assertLess(-target[0]["water_area_change"], math.pi*target[0]["local_edge"]**2)
        self.assertAlmostEqual(change, CFD.FixedSolidLevelSetWaterArea(level, solids)-area_before, places=12)
        changed_nodes = {node_id for record in records for node_id in record["nodes"]}
        for node in level.Nodes:
            if node.Id not in changed_nodes:
                self.assertEqual(values_before[node.Id], node.GetSolutionStepValue(KM.DISTANCE))
        after = geometry.extract_fixed_solid_contour_components(level, solids, 1e-10)
        self.assertEqual(len(after), len(before)-len(records))
        for chain in after:
            self.assertIn(chain, before)

    def test_saved_run132_adaptive_parents_are_local_and_supported(self):
        run = Path(os.environ.get("GINO_RUN132_DIR", ""))
        if not (run / "failure_level_set.npz").is_file():
            self.skipTest("Set GINO_RUN132_DIR to the saved debug_convection_predictor_run132 directory")
        import numpy as np
        project = json.loads((run / "ProjectParameters_snapshot.json").read_text())
        mesh = project["solver_settings"]["mesh_settings"]
        obstacle = project["benchmark_settings"]["obstacle"]
        solids = [[(obstacle["x_min"], 0.), (obstacle["x_max"], 0.),
                   (obstacle["x_max"], obstacle["height"]), (obstacle["x_min"], obstacle["height"])]]
        model = KM.Model()
        fluid = model.CreateModelPart("Fluid")
        props = fluid.CreateNewProperties(1)
        nodes, elements = geometry.body_fitted_rectilinear_topology(
            (0., 0.), (mesh["width"], mesh["height"]),
            (mesh["number_of_divisions_x"], mesh["number_of_divisions_y"]), solids)
        for node_id, x, y in nodes:
            fluid.CreateNewNode(node_id, x, y, 0.)
        for i, element in enumerate(elements, 1):
            fluid.CreateNewElement("Element2D4N", i, list(element), props)
        level = model.CreateModelPart("Level")
        level.AddNodalSolutionStepVariable(KM.DISTANCE)
        props = level.CreateNewProperties(1)
        with np.load(run / "failure_level_set.npz") as data:
            for node_id, (x, y), values in zip(data["node_ids"], data["coordinates"], data["distance_history"]):
                level.CreateNewNode(int(node_id), float(x), float(y), 0.).SetSolutionStepValue(KM.DISTANCE, float(values[0]))
            for i, triangle in enumerate(data["triangle_node_ids"], 1):
                level.CreateNewElement("Element2D3N", i, [int(n) for n in triangle], props)
        with np.load(run / "failure_fluid_state.npz") as data:
            saved_cells = data["piece_cells"].copy()
            saved_parents = data["parent_ids"].copy()
            saved_offsets = data["piece_offsets"].copy()
            saved_vertices = data["piece_vertices"].copy()
        distances_before = {node.Id: node.GetSolutionStepValue(KM.DISTANCE) for node in level.Nodes}
        overlay = CFD.BuildFixedSolidPhaseOverlay(fluid, level, solids, 1e-10, True, True)
        pieces, parents, edges, bulk, triangles, connectors = CFD.BuildFixedSolidGapOwnership(
            fluid, overlay, solids, 0, 1e-10, False, True, .5, .1)
        self.assertEqual(list(saved_cells), [cell for cell, _ in pieces])
        self.assertEqual(len(saved_parents), len(parents))
        roots = list(range(len(pieces)))
        def find(i):
            while roots[i] != i:
                i = roots[i]
            return i
        for i, j, _ in edges:
            roots[find(i)] = find(j)
        roots = [find(i) for i in range(len(pieces))]
        polygons = [np.asarray(polygon, dtype=float) for _, polygon in pieces]
        for i, polygon in enumerate(polygons):
            np.testing.assert_allclose(polygon, saved_vertices[saved_offsets[i]:saved_offsets[i+1]],
                                       rtol=0., atol=1e-12)
        def polygon_area(polygon):
            return .5 * abs(np.dot(polygon[:, 0], np.roll(polygon[:, 1], -1)) -
                            np.dot(polygon[:, 1], np.roll(polygon[:, 0], -1)))
        areas = np.array([polygon_area(polygon) for polygon in polygons])
        component_areas = {}
        for root, (cell, _), area in zip(roots, pieces, areas):
            component_areas[(root, cell)] = component_areas.get((root, cell), 0.) + area
        parent_geometry = {}
        for parent in set(map(int, saved_parents)) | set(parents):
            geom = fluid.GetElement(parent).GetGeometry()
            coords = np.array([(node.X, node.Y) for node in geom])
            parent_geometry[parent] = (coords.min(axis=0), coords.max(axis=0), [node.Id for node in geom])
        # Degree-four triangle quadrature integrates the square of a Q1 basis
        # exactly. The resulting support is a geometric proxy; it does not
        # represent the spectrum of the assembled or regularized system.
        barycentric = np.array([[.445948490915965, .445948490915965, .108103018168070],
                                [.445948490915965, .108103018168070, .445948490915965],
                                [.108103018168070, .445948490915965, .445948490915965],
                                [.091576213509771, .091576213509771, .816847572980458],
                                [.091576213509771, .816847572980458, .091576213509771],
                                [.816847572980458, .091576213509771, .091576213509771]])
        weights = np.array([.223381589678011]*3 + [.109951743655322]*3)
        film_root = roots[next(i for i, (cell, _) in enumerate(pieces) if cell == 6068)]
        film = [i for i, ((cell, _), root) in enumerate(zip(pieces, roots))
                if root == film_root and 6068 <= cell <= 8068 and cell % 100 == 68]
        self.assertTrue(film)
        def metrics(assignment):
            parent_areas, node_support, reference_support = {}, {}, {}
            distances, film_distances = [], []
            categories = {"standard": set(), "adaptive": set(), "below_adaptive": set()}
            active = set(map(int, assignment))
            for parent in active:
                lo, hi, node_ids = parent_geometry[parent]
                for node_id in node_ids:
                    reference_support[node_id] = reference_support.get(node_id, 0.) + float(np.prod(hi-lo))/9.
                    node_support.setdefault(node_id, 0.)
            for i, (polygon, parent, area, root) in enumerate(zip(polygons, assignment, areas, roots)):
                parent = int(parent)
                lo, hi, node_ids = parent_geometry[parent]
                delta = np.maximum(np.maximum(lo-polygon, polygon-hi), 0.)
                dist = float(np.max(np.linalg.norm(delta, axis=1)))
                distances.append(dist)
                if i in film_set:
                    film_distances.append(dist)
                parent_areas[parent] = parent_areas.get(parent, 0.) + float(area)
                fraction = component_areas[(root, parent)] / float(np.prod(hi-lo))
                category = "standard" if fraction >= .5-1e-12 else ("adaptive" if fraction >= .1-1e-12 else "below_adaptive")
                categories[category].add((root, parent))
                for j in range(1, len(polygon)-1):
                    triangle = polygon[[0, j, j+1]]
                    triangle_area = polygon_area(triangle)
                    q = barycentric @ triangle
                    x, y = ((q-lo)/(hi-lo)).T
                    shape = np.stack(((1-x)*(1-y), x*(1-y), x*y, (1-x)*y), axis=1)
                    support = triangle_area * (weights @ (shape*shape))
                    for node_id, value in zip(node_ids, support):
                        node_support[node_id] += float(value)
            # Count all active velocity/pressure DOFs, including fixed wall DOFs.
            # The adaptive 0.1 threshold is reused as the geometric support cutoff.
            poor_nodes = sum(node_support[n] < .1*reference_support[n] for n in node_support)
            return {"maximum_extrapolation_m": max(distances),
                    "mean_extrapolation_m": float(np.mean(distances)),
                    "area_weighted_mean_extrapolation_m": float(np.average(distances, weights=areas)),
                    "film_maximum_extrapolation_m": max(film_distances),
                    "parent_component_counts": {key: len(value) for key, value in categories.items()},
                    "poorly_supported_active_dofs_proxy": 3*poor_nodes,
                    "physical_area_by_parent": parent_areas}
        film_set = set(film)
        before, after = metrics(saved_parents), metrics(parents)
        active_components = {(root, parent) for root, parent in zip(roots, parents)}
        for i, (cell, _) in enumerate(pieces):
            if (roots[i], cell) in active_components:
                self.assertEqual(parents[i], cell)
            if cell == 6068 and roots[i] == film_root:
                self.assertEqual(parents[i], 6068)
        local_area = component_areas[(film_root, 6068)]
        self.assertGreaterEqual(after["physical_area_by_parent"][6068], local_area-1e-12)
        self.assertGreater(after["physical_area_by_parent"][6068], before["physical_area_by_parent"][6068])
        h = max(parent_geometry[6068][1]-parent_geometry[6068][0])
        self.assertGreater(before["film_maximum_extrapolation_m"], 19.*h)
        self.assertLessEqual(after["film_maximum_extrapolation_m"], 3.*h+1e-10)
        self.assertLess(after["area_weighted_mean_extrapolation_m"], before["area_weighted_mean_extrapolation_m"])
        def triangle_area(t):
            a, b, c = t
            det = (b[0]-a[0])*(c[1]-a[1])-(b[1]-a[1])*(c[0]-a[0])
            self.assertGreater(det, 0.)
            return .5*det
        physical_area = sum(overlay[2].values())
        self.assertAlmostEqual(sum(areas), physical_area, places=10)
        self.assertAlmostEqual(sum(fluid.GetElement(i).GetGeometry().Area() for i in bulk) +
                               sum(triangle_area(t) for _, t in triangles), physical_area, places=10)
        self.assertAlmostEqual(sum(before["physical_area_by_parent"].values()), physical_area, places=10)
        self.assertAlmostEqual(sum(after["physical_area_by_parent"].values()), physical_area, places=10)
        integrated_by_parent = {i: fluid.GetElement(i).GetGeometry().Area() for i in bulk}
        for parent, triangle in triangles:
            integrated_by_parent[parent] = integrated_by_parent.get(parent, 0.) + triangle_area(triangle)
        self.assertEqual(set(integrated_by_parent), set(after["physical_area_by_parent"]))
        for parent, area in after["physical_area_by_parent"].items():
            self.assertAlmostEqual(integrated_by_parent[parent], area, places=10)
        edge_parents = {frozenset((parents[i], parents[j])) for i, j, _ in edges}
        self.assertTrue(all(frozenset((a, b)) in edge_parents for a, b, _, _ in connectors))
        self.assertEqual(distances_before, {node.Id: node.GetSolutionStepValue(KM.DISTANCE) for node in level.Nodes})
        comparison = {"before": before, "after": after, "physical_water_area": physical_area,
                      "support_proxy": "integral of unregularized Q1 shape squared; cutoff 0.1 of full-cell support"}
        output = os.environ.get("GINO_RUN132_METRICS_PATH")
        if output:
            Path(output).write_text(json.dumps(comparison, indent=2) + "\n")
        print("Run 132 parent metrics:", json.dumps({key: {k: v for k, v in value.items()
              if k != "physical_area_by_parent"} for key, value in (("before", before), ("after", after))}))

    def test_saved_run120_obstacle_corner_adaptive_parent(self):
        run = Path(os.environ.get("GINO_RUN120_DIR", ""))
        if not (run / "failure_level_set.npz").is_file():
            self.skipTest("Set GINO_RUN120_DIR to the saved debug_convection_predictor_run120 directory")
        import numpy as np
        project = json.loads((run / "ProjectParameters_snapshot.json").read_text())
        mesh = project["solver_settings"]["mesh_settings"]
        obstacle = project["benchmark_settings"]["obstacle"]
        solids = [[(obstacle["x_min"], 0.), (obstacle["x_max"], 0.),
                   (obstacle["x_max"], obstacle["height"]), (obstacle["x_min"], obstacle["height"])]]
        model = KM.Model()
        fluid = model.CreateModelPart("Fluid")
        props = fluid.CreateNewProperties(1)
        nodes, elements = geometry.body_fitted_rectilinear_topology(
            (0., 0.), (mesh["width"], mesh["height"]),
            (mesh["number_of_divisions_x"], mesh["number_of_divisions_y"]), solids)
        for node_id, x, y in nodes:
            fluid.CreateNewNode(node_id, x, y, 0.)
        for i, element in enumerate(elements, 1):
            fluid.CreateNewElement("Element2D4N", i, list(element), props)
        level = model.CreateModelPart("Level")
        level.AddNodalSolutionStepVariable(KM.DISTANCE)
        props = level.CreateNewProperties(1)
        with np.load(run / "failure_level_set.npz") as data:
            for node_id, (x, y), values in zip(data["node_ids"], data["coordinates"], data["distance_history"]):
                level.CreateNewNode(int(node_id), float(x), float(y), 0.).SetSolutionStepValue(KM.DISTANCE, float(values[0]))
            for i, triangle in enumerate(data["triangle_node_ids"], 1):
                level.CreateNewElement("Element2D3N", i, [int(n) for n in triangle], props)
        overlay = CFD.BuildFixedSolidPhaseOverlay(fluid, level, solids, 1e-10, True, True)
        before = {node.Id: node.GetSolutionStepValue(KM.DISTANCE) for node in level.Nodes}
        pieces, parents, edges, bulk, triangles, connectors = CFD.BuildFixedSolidGapOwnership(
            fluid, overlay, solids, 0, 1e-10, False, True, .5, .1)
        roots = list(range(len(pieces)))
        def find(i):
            while roots[i] != i:
                i = roots[i]
            return i
        for i, j, _ in edges:
            roots[find(i)] = find(j)
        component_areas = {}
        def polygon_area(polygon):
            return abs(sum(a[0]*b[1] - b[0]*a[1]
                           for a, b in zip(polygon, polygon[1:] + polygon[:1]))) / 2
        for i, (cell, polygon) in enumerate(pieces):
            key = (find(i), cell)
            component_areas[key] = component_areas.get(key, 0.) + polygon_area(polygon)
        for i, ((_, polygon), parent) in enumerate(zip(pieces, parents)):
            self.assertIn((find(i), parent), component_areas)
            nodes = fluid.GetElement(parent).GetGeometry()
            center = (sum(n.X for n in nodes)/4, sum(n.Y for n in nodes)/4)
            if any(CFD.FixedSolidSegmentCrossesInterior(center, p, solids[0]) for p in polygon):
                self.assertGreaterEqual(component_areas[(find(i), parent)] / nodes.Area(), .1 - 1e-12)
        # A nearby adaptive parent can now avoid a crossing; the dedicated C++
        # obstacle-corner test exercises the last-resort crossing path.
        def triangle_area(t):
            a, b, c = t
            det = (b[0]-a[0])*(c[1]-a[1])-(b[1]-a[1])*(c[0]-a[0])
            self.assertGreater(det, 0.)
            return .5*det
        self.assertAlmostEqual(sum(fluid.GetElement(i).GetGeometry().Area() for i in bulk) +
                               sum(triangle_area(t) for _, t in triangles), sum(overlay[2].values()), places=10)
        edge_parents = {frozenset((parents[i], parents[j])) for i, j, _ in edges}
        self.assertTrue(all(frozenset((a, b)) in edge_parents for a, b, _, _ in connectors))
        self.assertEqual(before, {node.Id: node.GetSolutionStepValue(KM.DISTANCE) for node in level.Nodes})

    def test_saved_run118_local_adaptive_parent(self):
        run = Path(os.environ.get("GINO_RUN118_DIR", ""))
        if not (run / "failure_level_set.npz").is_file():
            self.skipTest("Set GINO_RUN118_DIR to the saved debug_convection_predictor_run118 directory")
        import numpy as np
        project = json.loads((run / "ProjectParameters_snapshot.json").read_text())
        mesh = project["solver_settings"]["mesh_settings"]
        obstacle = project["benchmark_settings"]["obstacle"]
        solids = [[(obstacle["x_min"], 0.), (obstacle["x_max"], 0.),
                   (obstacle["x_max"], obstacle["height"]), (obstacle["x_min"], obstacle["height"])]]
        model = KM.Model()
        fluid = model.CreateModelPart("Fluid")
        props = fluid.CreateNewProperties(1)
        nodes, elements = geometry.body_fitted_rectilinear_topology(
            (0., 0.), (mesh["width"], mesh["height"]),
            (mesh["number_of_divisions_x"], mesh["number_of_divisions_y"]), solids)
        for node_id, x, y in nodes:
            fluid.CreateNewNode(node_id, x, y, 0.)
        for i, element in enumerate(elements, 1):
            fluid.CreateNewElement("Element2D4N", i, list(element), props)
        level = model.CreateModelPart("Level")
        level.AddNodalSolutionStepVariable(KM.DISTANCE)
        props = level.CreateNewProperties(1)
        with np.load(run / "failure_level_set.npz") as data:
            for node_id, (x, y), values in zip(data["node_ids"], data["coordinates"], data["distance_history"]):
                level.CreateNewNode(int(node_id), float(x), float(y), 0.).SetSolutionStepValue(KM.DISTANCE, float(values[0]))
            for i, triangle in enumerate(data["triangle_node_ids"], 1):
                level.CreateNewElement("Element2D3N", i, [int(n) for n in triangle], props)
        overlay = CFD.BuildFixedSolidPhaseOverlay(fluid, level, solids, 1e-10, True, True)
        before = {node.Id: node.GetSolutionStepValue(KM.DISTANCE) for node in level.Nodes}
        pieces, parents, _, bulk, triangles, _ = CFD.BuildFixedSolidGapOwnership(
            fluid, overlay, solids, 0, 1e-10, False, True, .5, .1)
        target = [i for i, (cell, _) in enumerate(pieces) if cell == 122]
        self.assertTrue(target)
        self.assertTrue(any(parents[i] in (170, 220) for i in target))
        def area(t):
            a, b, c = t
            det = (b[0]-a[0])*(c[1]-a[1])-(b[1]-a[1])*(c[0]-a[0])
            self.assertGreater(det, 0.)
            return .5*det
        self.assertAlmostEqual(sum(fluid.GetElement(i).GetGeometry().Area() for i in bulk) +
                               sum(area(t) for _, t in triangles), sum(overlay[2].values()), places=10)
        for (cell, polygon), parent in zip(pieces, parents):
            nodes = fluid.GetElement(parent).GetGeometry()
            center = (sum(n.X for n in nodes)/4, sum(n.Y for n in nodes)/4)
            for point in polygon:
                self.assertFalse(CFD.FixedSolidSegmentCrossesInterior(center, point, solids[0]))
        self.assertEqual(before, {node.Id: node.GetSolutionStepValue(KM.DISTANCE) for node in level.Nodes})

    def test_saved_run108_shared_parents(self):
        run = Path(os.environ.get("GINO_RUN108_DIR", ""))
        if not (run / "failure_level_set.npz").is_file():
            self.skipTest("Set GINO_RUN108_DIR to the saved debug_convection_predictor_run108 directory")
        import numpy as np
        project = json.loads((run / "ProjectParameters_snapshot.json").read_text())
        mesh = project["solver_settings"]["mesh_settings"]
        obstacle = project["benchmark_settings"]["obstacle"]
        solids = [[(obstacle["x_min"], 0.), (obstacle["x_max"], 0.),
                   (obstacle["x_max"], obstacle["height"]), (obstacle["x_min"], obstacle["height"])]]
        model = KM.Model()
        fluid = model.CreateModelPart("Fluid")
        props = fluid.CreateNewProperties(1)
        nodes, elements = geometry.body_fitted_rectilinear_topology(
            (0., 0.), (mesh["width"], mesh["height"]),
            (mesh["number_of_divisions_x"], mesh["number_of_divisions_y"]), solids)
        for node_id, x, y in nodes:
            fluid.CreateNewNode(node_id, x, y, 0.)
        for i, element in enumerate(elements, 1):
            fluid.CreateNewElement("Element2D4N", i, list(element), props)
        level = model.CreateModelPart("Level")
        level.AddNodalSolutionStepVariable(KM.DISTANCE)
        props = level.CreateNewProperties(1)
        with np.load(run / "failure_level_set.npz") as data:
            for node_id, (x, y), values in zip(data["node_ids"], data["coordinates"], data["distance_history"]):
                level.CreateNewNode(int(node_id), float(x), float(y), 0.).SetSolutionStepValue(KM.DISTANCE, float(values[0]))
            for i, triangle in enumerate(data["triangle_node_ids"], 1):
                level.CreateNewElement("Element2D3N", i, [int(n) for n in triangle], props)
        overlay = CFD.BuildFixedSolidPhaseOverlay(fluid, level, solids, 1e-10, True, True)
        before = {node.Id: node.GetSolutionStepValue(KM.DISTANCE) for node in level.Nodes}
        pieces, parents, edges, bulk, triangles, connectors = CFD.BuildFixedSolidGapOwnership(
            fluid, overlay, solids, 0, 1e-10, False, True, .2, .1)
        self.assertEqual(len(pieces), len(parents))
        expected = sum(overlay[2].values())
        bulk_area = sum(fluid.GetElement(i).GetGeometry().Area() for i in bulk)
        def area(t):
            a, b, c = t
            det = (b[0]-a[0])*(c[1]-a[1]) - (b[1]-a[1])*(c[0]-a[0])
            self.assertGreater(det, 0.)
            return .5*det
        self.assertAlmostEqual(bulk_area + sum(area(t) for _, t in triangles), expected, places=10)
        self.assertEqual(before, {node.Id: node.GetSolutionStepValue(KM.DISTANCE) for node in level.Nodes})
        roots = list(range(len(pieces)))
        def find(i):
            while roots[i] != i:
                i = roots[i]
            return i
        for i, j, _ in edges:
            roots[find(i)] = find(j)
        owners = {}
        for i, parent in enumerate(parents):
            for node in fluid.GetElement(parent).GetGeometry():
                owners.setdefault(node.Id, set()).add(find(i))
        self.assertTrue(any(len(components) > 1 for components in owners.values()))
        edge_parents = {frozenset((parents[i], parents[j])) for i, j, _ in edges}
        self.assertTrue(all(frozenset((a, b)) in edge_parents for a, b, _, _ in connectors))

    def test_saved_run69_adaptive_parent(self):
        run = Path(os.environ.get("GINO_RUN69_DIR", ""))
        if not (run / "failure_level_set.npz").is_file():
            self.skipTest("Set GINO_RUN69_DIR to the saved debug_convection_predictor_run69 directory")
        import numpy as np
        project = json.loads((run / "ProjectParameters_snapshot.json").read_text())
        mesh = project["solver_settings"]["mesh_settings"]
        obstacle = project["benchmark_settings"]["obstacle"]
        solids = [[(obstacle["x_min"], 0.), (obstacle["x_max"], 0.),
                   (obstacle["x_max"], obstacle["height"]), (obstacle["x_min"], obstacle["height"])]]
        model = KM.Model()
        fluid = model.CreateModelPart("Fluid")
        props = fluid.CreateNewProperties(1)
        nodes, elements = geometry.body_fitted_rectilinear_topology(
            (0., 0.), (mesh["width"], mesh["height"]),
            (mesh["number_of_divisions_x"], mesh["number_of_divisions_y"]), solids)
        for node_id, x, y in nodes:
            fluid.CreateNewNode(node_id, x, y, 0.)
        for i, element in enumerate(elements, 1):
            fluid.CreateNewElement("Element2D4N", i, list(element), props)
        level = model.CreateModelPart("Level")
        level.AddNodalSolutionStepVariable(KM.DISTANCE)
        props = level.CreateNewProperties(1)
        with np.load(run / "failure_level_set.npz") as data:
            for node_id, (x, y), values in zip(data["node_ids"], data["coordinates"], data["distance_history"]):
                level.CreateNewNode(int(node_id), float(x), float(y), 0.).SetSolutionStepValue(KM.DISTANCE, float(values[0]))
            for i, triangle in enumerate(data["triangle_node_ids"], 1):
                level.CreateNewElement("Element2D3N", i, [int(n) for n in triangle], props)
        before = {node.Id: node.GetSolutionStepValue(KM.DISTANCE) for node in level.Nodes}
        overlay = CFD.BuildFixedSolidPhaseOverlay(fluid, level, solids, 1e-10, True, True)
        with self.assertRaisesRegex(RuntimeError, "no connected admissible parent"):
            CFD.BuildFixedSolidGapOwnership(fluid, overlay, solids, 0, 1e-10, False, True, .2)
        ownership = CFD.BuildFixedSolidGapOwnership(fluid, overlay, solids, 0, 1e-10, False, True, .2, .1)
        pieces, parents, _, _, triangles, _ = ownership
        target = [i for i, (cell, polygon) in enumerate(pieces)
                  if cell in (9935, 9936, 9937, 9938) and
                  all(.385 < p[0] < .406 and p[1] > .582 for p in polygon)]
        self.assertTrue(target)
        self.assertTrue(set(parents[i] for i in target).issubset({9935, 9936, 9937}))
        self.assertTrue(any(parents[i] == 9936 for i in target))
        for _, triangle in triangles:
            a, b, c = triangle
            self.assertGreater((b[0]-a[0])*(c[1]-a[1])-(b[1]-a[1])*(c[0]-a[0]), 0.)
        self.assertEqual(before, {node.Id: node.GetSolutionStepValue(KM.DISTANCE) for node in level.Nodes})

    def test_isolated_water_cleanup_preserves_bubbles_and_other_interface(self):
        def distance(x, y):
            water = min(y-.32, math.hypot(x-.7, y-.7)-.02,
                        math.hypot(x-.85, y-.7)-.02)
            return max(water, .02-math.hypot(x-.5, y-.15))
        model, part = self.make_mesh(distance)
        bubble = min(part.Nodes, key=lambda node: math.hypot(node.X-.5, node.Y-.15))
        bubble_distance = bubble.GetSolutionStepValue(KM.DISTANCE)
        old_area = CFD.LevelSetGradientDiagnostics.WaterArea(part)
        records, change = geometry.remove_small_isolated_water(part, self.full_cleanup_patch(), 1e-10)
        self.assertEqual(len(records), 2)
        self.assertLess(change, 0.)
        self.assertAlmostEqual(change, CFD.LevelSetGradientDiagnostics.WaterArea(part)-old_area, places=12)
        self.assertEqual(bubble.GetSolutionStepValue(KM.DISTANCE), bubble_distance)
        self.assertEqual(len(geometry.extract_general_contour_components(part)), 2)

    def test_larger_water_component_is_preserved(self):
        model, part = self.make_mesh(lambda x, y: min(y-.32, math.hypot(x-.7, y-.7)-.12))
        records, change = geometry.remove_small_isolated_water(part, self.full_cleanup_patch(), 1e-10)
        self.assertEqual(records, [])
        self.assertEqual(change, 0.)

    def test_wall_touching_water_is_preserved(self):
        model, part = self.make_mesh(lambda x, y: min(y-.32, math.hypot(x, y-.7)-.02))
        original = {node.Id: node.GetSolutionStepValue(KM.DISTANCE) for node in part.Nodes}
        records, _ = geometry.remove_small_isolated_water(part, self.full_cleanup_patch(), 1e-10)
        self.assertEqual(records, [])
        self.assertEqual(original, {node.Id: node.GetSolutionStepValue(KM.DISTANCE) for node in part.Nodes})

    def test_cleanup_is_opt_in(self):
        model = KM.Model()
        transport = TwoFluidLevelSetTransport(model, "OptIn", (0., 0.), (1., 1.), (10, 10),
                                              KM.SkylineLUFactorizationSolver())
        with mock.patch("KratosMultiphysics.FluidDynamicsApplication.two_fluid_level_set_transport.remove_small_isolated_water") as cleanup:
            self.assertEqual(transport.cleanup_isolated_water(), ([], 0.))
            cleanup.assert_not_called()

    def test_solid_contact_and_fixed_nodes_are_preserved(self):
        model, part = self.make_mesh(lambda x, y: min(y-.32, math.hypot(x-.7, y-.7)-.02))
        solid = [[(.72, .68), (.8, .68), (.8, .72), (.72, .72)]]
        records, _ = geometry.remove_small_isolated_water(part, self.full_cleanup_patch(), 1e-10, solid)
        self.assertEqual(records, [])
        node = min(part.Nodes, key=lambda n: math.hypot(n.X-.7, n.Y-.7))
        node.AddDof(KM.DISTANCE)
        node.Fix(KM.DISTANCE)
        records, _ = geometry.remove_small_isolated_water(part, self.full_cleanup_patch(), 1e-10)
        self.assertEqual(records, [])

    def test_fixed_solid_cleanup_reports_physical_area(self):
        model, part = self.make_mesh(lambda x, y: min(y-.32, math.hypot(x-.7, y-.7)-.02))
        solids = [[(.4, .45), (.5, .45), (.5, .55), (.4, .55)]]
        before = CFD.FixedSolidLevelSetWaterArea(part, solids)
        records, change = geometry.remove_small_isolated_water(part, self.full_cleanup_patch(), 1e-10, solids)
        self.assertEqual(len(records), 1)
        self.assertAlmostEqual(change, CFD.FixedSolidLevelSetWaterArea(part, solids)-before, places=12)

    def test_failed_validation_restores_nodal_distances(self):
        model, part = self.make_mesh(lambda x, y: min(y-.32, math.hypot(x-.7, y-.7)-.02))
        original = {node.Id: node.GetSolutionStepValue(KM.DISTANCE) for node in part.Nodes}
        extract = geometry.extract_general_contour_components
        with mock.patch.object(geometry, "extract_general_contour_components",
                               side_effect=[extract(part), ValueError("bad geometry")]):
            with self.assertRaisesRegex(ValueError, "bad geometry"):
                geometry.remove_small_isolated_water(part, self.full_cleanup_patch(), 1e-10)
        self.assertEqual(original, {node.Id: node.GetSolutionStepValue(KM.DISTANCE) for node in part.Nodes})


    def make_mesh(self, distance):
        model = KM.Model()
        part = geometry.create_transport_mesh(model, "Transport", (0., 0.), (1., 1.), (20, 20))
        for node in part.Nodes:
            node.SetSolutionStepValue(KM.DISTANCE, distance(node.X, node.Y))
        return model, part

    def test_wall_pocket_has_separate_oriented_chains(self):
        def distance(x, y):
            return max(y - 0.48, 0.13 - math.hypot(x, y - 0.24))

        model, part = self.make_mesh(distance)
        contours = geometry.extract_general_contour_components(part)
        self.assertEqual(len(contours), 2)
        self.assertTrue(all(len(chain) > 2 for chain in contours))
        self.assertTrue(all(abs(chain[0][0]) < 1e-10 for chain in contours))
        self.assertEqual(sum(abs(chain[-1][0]) < 1e-10 for chain in contours), 1)
        self.assertEqual(sum(abs(chain[-1][0] - 1.) < 1e-10 for chain in contours), 1)
        # The upper water-air interface travels right, with air on the left.
        main = next(chain for chain in contours if abs(chain[-1][0] - 1.) < 1e-10)
        self.assertLess(main[0][0], main[-1][0])

    def test_closed_air_and_water_loops_are_retained(self):
        for air in (True, False):
            def distance(x, y):
                circle = math.hypot(x - 0.5, y - (0.25 if air else 0.75)) - 0.13
                return max(y - 0.48, -circle) if air else min(y - 0.48, circle)

            model, part = self.make_mesh(distance)
            contours = geometry.extract_general_contour_components(part)
            self.assertEqual(len(contours), 2)
            loop = next(chain for chain in contours if chain[0] == chain[-1])
            signed_area = sum(a[0]*b[1] - b[0]*a[1] for a, b in zip(loop, loop[1:]))
            # Air is on the left, so air loops are counterclockwise.
            self.assertGreater(signed_area if air else -signed_area, 0.)

    def test_transport_can_initialize_with_multiple_components(self):
        model = KM.Model()
        transport = TwoFluidLevelSetTransport(
            model, "Components", (0., 0.), (1., 1.), (20, 20), KM.SkylineLUFactorizationSolver(),
            contour_mode="general")
        try:
            contours = transport.initialize(
                lambda x, y: max(y - 0.48, 0.13 - math.hypot(x, y - 0.24)))
            self.assertEqual(len(contours), 2)
            self.assertEqual(len(transport.extract_contour_chains()), 2)
        finally:
            transport.close()

    def test_transport_initializes_left_to_bottom_interface(self):
        model = KM.Model()
        transport = TwoFluidLevelSetTransport(
            model, "DamBreak", (0., 0.), (1., 1.), (20, 20), KM.SkylineLUFactorizationSolver(),
            contour_mode="general")
        try:
            contours = transport.initialize(lambda x, y: max(x - 0.27, y - 0.53))
            self.assertEqual(len(contours), 1)
            chain = contours[0]
            self.assertAlmostEqual(chain[0][0], 0.)
            self.assertAlmostEqual(chain[-1][1], 0.)
            self.assertAlmostEqual(chain[-1][0], 0.27)
        finally:
            transport.close()

    def test_single_contour_chain_representation(self):
        model = KM.Model()
        transport = TwoFluidLevelSetTransport(
            model, "Single", (0., 0.), (1., 1.), (10, 10), KM.SkylineLUFactorizationSolver(),
            contour_mode="general")
        try:
            contours = transport.initialize(lambda x, y: y - 0.48)
            self.assertEqual(len(contours), 1)
            self.assertEqual(transport.extract_contour_chains(), (tuple(contours[0]),))
        finally:
            transport.close()


if __name__ == "__main__":
    KratosUnittest.main()
