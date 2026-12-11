import math
import random
from unittest import mock

import KratosMultiphysics as KM
import KratosMultiphysics.FluidDynamicsApplication as CFD
import KratosMultiphysics.KratosUnittest as KratosUnittest
from KratosMultiphysics.FluidDynamicsApplication.two_fluid_interface_velocity import (
    InterfaceVelocityExtension, WaterNormalVelocityExtension, closest_point_on_segments,
    phase_densities, select_interface_velocity)
from KratosMultiphysics.FluidDynamicsApplication.two_fluid_level_set_transport import TwoFluidLevelSetTransport
from KratosMultiphysics.FluidDynamicsApplication.two_fluid_level_set_geometry import create_transport_mesh
from KratosMultiphysics.FluidDynamicsApplication.two_fluid_phase_history import (
    PhaseHistory, make_current_phase_velocity_sampler, _make_current_phase_velocity_sampler_python,
    _HistoryCellIndex, _distance_to_polygon)
from KratosMultiphysics.FluidDynamicsApplication.two_fluid_moving_gap_lifecycle import TwoFluidMovingGapLifecycle
import KratosMultiphysics.FluidDynamicsApplication.two_fluid_moving_gap_lifecycle as moving_lifecycle


class TestTwoFluidInterfaceVelocity(KratosUnittest.TestCase):
    def test_general_interface_velocity_closest_segment(self):
        contour = [(0., 0.25), (0.5, 0.25), (0.5, 0.75), (0.3, 0.8), (1., 0.9)]
        extension = InterfaceVelocityExtension(contour, lambda x, y, phase: (x, y),
                                               "density_weighted", (10., 1.), 0.3)
        distance, point = extension.closest(0.6, 0.5)
        self.assertAlmostEqual(distance, 0.1)
        self.assertVectorAlmostEqual(point, (0.5, 0.5))

    def test_exponential_gap_basis_sampling(self):
        polygon = ((0., 0.), (1., 0.), (1., 4.), (0., 4.))
        nodes = ((0., 0.), (1., 0.), (1., 1.), (0., 1.))
        parent = tuple((i + 1, x, y, (x, y, 0.)) for i, (x, y) in enumerate(nodes))
        sampler = CFD.TwoFluidPhaseVelocitySampler([(polygon, parent, "gap")], "water", 1e-10)
        sampler.SetGapBasisRegularization(True, 1., 1.)
        self.assertVectorAlmostEqual(sampler.Sample(0., 3.), (0., 3. - math.exp(-1.), 0.))
        with self.assertRaisesRegex(RuntimeError, "cannot both"):
            sampler.SetTransportRegularization(True, 1.)

    def test_transport_parent_extrapolation_regularization(self):
        polygon = ((0., 0.), (1., 0.), (1., 4.), (0., 4.))
        nodes = ((0., 0.), (1., 0.), (1., 1.), (0., 1.))
        parent = tuple((i + 1, x, y, (x, 2. * y, 0.)) for i, (x, y) in enumerate(nodes))
        sampler = CFD.TwoFluidPhaseVelocitySampler([(polygon, parent, "gap")], "water", 1e-10)
        self.assertVectorAlmostEqual(sampler.Sample(0., 3.), (0., 6., 0.))
        sampler.SetTransportRegularization(True, 1.0)
        self.assertVectorAlmostEqual(sampler.Sample(0., 0.5), (0., 1., 0.))
        self.assertVectorAlmostEqual(sampler.Sample(0., 1.5), (0., 3., 0.))
        self.assertVectorAlmostEqual(sampler.Sample(0., 3.), (0., 4., 0.))
        count, distance, correction, point, parent_ids = sampler.GetTransportStatistics()
        self.assertEqual(count, 1)
        self.assertAlmostEqual(distance, 2.)
        self.assertAlmostEqual(correction, 2.)
        self.assertVectorAlmostEqual(point, (0., 3.))
        self.assertEqual(tuple(parent_ids), (1, 2, 3, 4))
        sampler.SetTransportRegularization(False, 1.0)
        self.assertVectorAlmostEqual(sampler.Sample(0., 3.), (0., 6., 0.))

    def test_regularization_applies_before_parent_averaging(self):
        polygon = ((0., 0.), (1., 0.), (1., 4.), (0., 4.))
        nodes = ((0., 0.), (1., 0.), (1., 1.), (0., 1.))
        def parent(offset, slope):
            return tuple((offset + i, x, y, (0., slope * y, 0.))
                         for i, (x, y) in enumerate(nodes))
        sampler = CFD.TwoFluidPhaseVelocitySampler(
            [(polygon, parent(1, 2.), "gap"), (polygon, parent(5, 4.), "gap")], "water", 1e-10)
        sampler.SetTransportRegularization(True, 1.0)
        self.assertVectorAlmostEqual(sampler.Sample(0., 3.), (0., 6., 0.))
        self.assertEqual(sampler.GetTransportStatistics()[0], 2)

    def test_regularized_constant_and_diagnostic_query(self):
        polygon = ((0., 0.), (1., 0.), (1., 4.), (0., 4.))
        nodes = ((0., 0.), (1., 0.), (1., 1.), (0., 1.))
        parent = tuple((i + 1, x, y, (0., 2., 0.)) for i, (x, y) in enumerate(nodes))
        sampler = CFD.TwoFluidPhaseVelocitySampler([(polygon, parent, "gap")], "water", 1e-10)
        with self.assertRaises(RuntimeError):
            sampler.SetTransportRegularization(True, 0.)
        sampler.SetTransportRegularization(True, 1.)
        original, regularized, ratio = sampler.CompareTransportSample(0., 3.)
        self.assertVectorAlmostEqual(original, (0., 2., 0.))
        self.assertVectorAlmostEqual(regularized, original)
        self.assertAlmostEqual(ratio, 2.)
        self.assertEqual(sampler.GetTransportStatistics()[0], 0)

    def test_transport_regularization_does_not_change_history_slots(self):
        polygon = ((0., 0.), (1., 0.), (1., 4.), (0., 4.))
        nodes = ((0., 0.), (1., 0.), (1., 1.), (0., 1.))
        slots = [tuple((i + 1, x, y, (0., scale * y, 0.))
                       for i, (x, y) in enumerate(nodes)) for scale in (2., 3.)]
        original_slots = list(slots)
        samplers = [CFD.TwoFluidPhaseVelocitySampler([(polygon, parent, "gap")], "water", 1e-10)
                    for parent in slots]
        for sampler, scale in zip(samplers, (2., 3.)):
            sampler.SetTransportRegularization(True, 1.)
            self.assertVectorAlmostEqual(sampler.Sample(0., 3.), (0., 2. * scale, 0.))
        self.assertEqual(slots, original_slots)
    def test_general_water_normal_extension_uses_vertical_segment(self):
        model = KM.Model()
        part = create_transport_mesh(model, "GeneralNormal", (0., 0.), (1., 1.), (4, 4))
        contour = [(0., 0.25), (0.5, 0.25), (0.5, 0.75), (0.3, 0.8), (1., 0.9)]
        extension = WaterNormalVelocityExtension(contour, lambda x, y, phase: (x, y),
                                                  (10., 1.), part, water_only=True)
        self.assertVectorAlmostEqual(extension(0.6, 0.5, 1), (0.5, 0.5))

    def test_diagnostics_and_batch_use_reconstructed_water_interface(self):
        model = KM.Model()
        part = create_transport_mesh(model, "CorrectedInterface", (0., 0.), (1., 1.), (4, 4))
        for node in part.Nodes:
            node.SetSolutionStepValue(KM.DISTANCE, node.Y-0.52)
        polygon = ((0., 0.), (1., 0.), (1., 0.5), (0., 0.5))
        parent_points = ((0., 0.), (1., 0.), (1., 1.), (0., 1.))
        parent = tuple((i+1, x, y, (1.+x, 2.-y, 0.)) for i, (x, y) in enumerate(parent_points))
        cpp = CFD.TwoFluidPhaseVelocitySampler([(polygon, parent, "gap")], "water", 1e-10)
        def sampler(x, y, phase):
            self.assertEqual(phase, 0)
            return cpp.Sample(x, y)
        sampler.cpp_sampler = cpp
        with self.assertRaisesRegex(RuntimeError, "No physical water velocity support"):
            cpp.Sample(0.5, 0.52)
        extension = WaterNormalVelocityExtension([(0., 0.5), (1., 0.5)], sampler,
                                                  (10., 1.), part, water_only=True)
        diagnostics = extension.diagnostics(part, 1e-10)
        self.assertTrue(diagnostics["samples"])
        for sample in diagnostics["samples"]:
            self.assertAlmostEqual(sample["point"][1], 0.5)
        actual = extension.sample_nodes(part, 1e-10)
        for node, velocity in zip(part.Nodes, actual):
            y = node.Y if node.GetSolutionStepValue(KM.DISTANCE) <= 1e-10 else 0.5
            self.assertVectorAlmostEqual(velocity, (1.+node.X, 2.-y, 0.0), places=12)
        # Missing support remains a hard error, including in the batch path.
        unsupported_model = KM.Model()
        unsupported = unsupported_model.CreateModelPart("Unsupported")
        unsupported.AddNodalSolutionStepVariable(KM.DISTANCE)
        node = unsupported.CreateNewNode(1, 0.5, 0.6, 0.)
        node.SetSolutionStepValue(KM.DISTANCE, -0.1)
        with self.assertRaisesRegex(RuntimeError, "No physical water velocity support"):
            extension.sample_nodes(unsupported, 1e-10)

    def test_lifecycle_reuses_contour_used_to_build_geometry(self):
        lifecycle = TwoFluidMovingGapLifecycle.__new__(TwoFluidMovingGapLifecycle)
        lifecycle.level_set_velocity_strategy = "water_normal_extension"
        lifecycle.fluid_model = "one_phase"
        lifecycle.transport = mock.Mock()
        lifecycle.transport.fixed_solids = []
        lifecycle.water, lifecycle.air = object(), object()
        lifecycle._accepted_contour = ((0., 0.5), (1., 0.51))
        lifecycle.tolerance = 1e-10
        with mock.patch.object(moving_lifecycle, "phase_densities", return_value=(10., 1.)), \
                mock.patch.object(moving_lifecycle, "WaterNormalVelocityExtension") as extension:
            lifecycle._interface_velocity_extension(object())
        lifecycle.transport.extract_contour.assert_not_called()
        self.assertEqual(extension.call_args.args[0], lifecycle._accepted_contour)

    def test_water_normal_batch_matches_point_sampling_and_diagnostics(self):
        model = KM.Model()
        part = create_transport_mesh(model, "BatchExtension", (0.0, 0.0), (1.0, 1.0), (8, 8))
        for node in part.Nodes:
            node.SetSolutionStepValue(KM.DISTANCE, node.Y-0.5)
        polygon = ((0., 0.), (1., 0.), (1., 1.), (0., 1.))
        parent = tuple((i+1, x, y, (1.0+x, 2.0-y, 0.0)) for i, (x, y) in enumerate(polygon))
        cpp = CFD.TwoFluidPhaseVelocitySampler([(polygon, parent, "bulk")], "water", 1e-10)
        def sampler(x, y, phase):
            return cpp.Sample(x, y)
        sampler.cpp_sampler = cpp
        reference_sampler = lambda x, y, phase: cpp.Sample(x, y)
        contour = [(0.0, 0.5), (1.0, 0.5)]
        optimized = WaterNormalVelocityExtension(contour, sampler, (10.0, 1.0), part, water_only=True)
        reference = WaterNormalVelocityExtension(contour, reference_sampler, (10.0, 1.0), part, water_only=True)
        expected_diagnostics = reference.diagnostics(part, 1e-10)
        actual_diagnostics = optimized.diagnostics(part, 1e-10)
        self.assertEqual(len(expected_diagnostics["samples"]), len(actual_diagnostics["samples"]))
        for key in ("interface_length", "max_extension_error", "l2_extension_error",
                    "max_normal_extension_error", "l2_normal_extension_error"):
            self.assertAlmostEqual(expected_diagnostics[key], actual_diagnostics[key], places=12)
        for expected_sample, actual_sample in zip(expected_diagnostics["samples"], actual_diagnostics["samples"]):
            for key, expected_value in expected_sample.items():
                if isinstance(expected_value, tuple):
                    self.assertVectorAlmostEqual(expected_value, actual_sample[key], places=12)
                else:
                    self.assertAlmostEqual(expected_value, actual_sample[key], places=12)
        self.assertEqual(optimized.sampling_statistics["interface_search_calls"], 1)
        self.assertEqual(optimized.sampling_statistics["diagnostic_batch_calls"], 1)
        self.assertLess(optimized.sampling_statistics["diagnostic_batch_nodes"], part.NumberOfNodes())
        actual = optimized.sample_nodes(part, 1e-10)
        for node, value in zip(part.Nodes, actual):
            phi = node.GetSolutionStepValue(KM.DISTANCE)
            phases = (0, 1) if abs(phi) <= 1e-10 else ((0,) if phi < 0 else (1,))
            traces = [reference(node.X, node.Y, phase) for phase in phases]
            expected = [sum(trace[d] for trace in traces)/len(traces) for d in range(2)] + [0.0]
            self.assertVectorAlmostEqual(value, expected, places=12)
        self.assertEqual(optimized.sampling_statistics["batch_nodes"], part.NumberOfNodes())

    def test_harmonic_sampler_receives_layers(self):
        import KratosMultiphysics.FluidDynamicsApplication.water_harmonic_extension as harmonic
        lifecycle = TwoFluidMovingGapLifecycle.__new__(TwoFluidMovingGapLifecycle)
        lifecycle.level_set_velocity_strategy = "water_harmonic_extension"
        lifecycle.harmonic_extension_type = "gap_sbm"
        lifecycle.harmonic_extension_layers = 5
        lifecycle.harmonic_solid_walls = ("left", "right")
        lifecycle.transport = mock.Mock()
        lifecycle.transport.fixed_solids = []
        lifecycle.water = object()
        lifecycle.tolerance = 1e-10
        sampler = object()
        contour = [(0.0, 0.5), (1.0, 0.5)]
        lifecycle.transport.extract_contour.return_value = contour
        with mock.patch.object(harmonic, "WaterHarmonicVelocityExtension") as extension:
            lifecycle._interface_velocity_extension(sampler)
        extension.assert_called_once_with(lifecycle.transport.part, contour, sampler, lifecycle.water,
                                          lifecycle.tolerance, solid_walls=("left", "right"),
                                          harmonic_extension_layers=5)

    def test_water_only_extension_does_not_read_mesh_elements(self):
        class NoMeshAccess:
            @property
            def Elements(self):
                raise AssertionError("Water-only extension must not construct mesh spacing")

        extension = WaterNormalVelocityExtension([(0.0, 0.5), (1.0, 0.5)],
            lambda x, y, phase: (x, y), (10.0, 1.0), NoMeshAccess(), water_only=True)
        self.assertVectorAlmostEqual(extension(0.25, 0.75, 1), (0.25, 0.5))

    def test_indexed_closest_matches_exhaustive_search(self):
        class NoMesh:
            Elements = ()

        rng = random.Random(1749)
        contours = [
            [(i / 60, 0.5 + 0.2 * math.sin(i * math.pi / 15)) for i in range(61)],
            [(i * i / 400, 2.0 * math.sin(i * 1.7)) for i in range(21)],
            [(i / 8, 0.0) for i in range(9)],
        ]
        for contour in contours:
            extension = WaterNormalVelocityExtension(contour, lambda x, y, phase: (x, y),
                                                       (10.0, 1.0), NoMesh(), water_only=True)
            points = [(rng.uniform(-1.0, 2.0), rng.uniform(-3.0, 3.0)) for _ in range(200)]
            points.extend(contour)
            points.extend([(-10.0, 0.0), (10.0, 0.0), (0.5, 50.0), (0.5, -50.0)])
            for x, y in points:
                expected_distance, expected_point = closest_point_on_segments((x, y), extension.segments)
                distance, point = extension.closest(x, y)
                self.assertAlmostEqual(distance, expected_distance, places=12)
                self.assertVectorAlmostEqual(point, expected_point, places=12)

    def test_water_only_extension_never_samples_air(self):
        model = KM.Model()
        part = create_transport_mesh(model, "LevelSet", (0.0, 0.0), (1.0, 1.0), (4, 4))
        def sample(x, y, phase):
            self.assertEqual(phase, 0)
            return (x + y, 2.0)
        extension = WaterNormalVelocityExtension(
            [(0.0, 0.25), (1.0, 0.25)], sample, (10.0, 1.0), part, water_only=True)
        for node in part.Nodes:
            node.SetSolutionStepValue(KM.DISTANCE, node.Y - 0.25)
        extension.diagnostics(part, 1e-10)
        for node in part.Nodes:
            phase = int(node.Y > 0.25)
            expected = (node.X + (0.25 if phase else node.Y), 2.0)
            self.assertVectorAlmostEqual(extension(node.X, node.Y, phase), expected)

    def test_water_normal_extension_and_band(self):
        model = KM.Model()
        part = create_transport_mesh(model, "LevelSet", (0.0, 0.0), (1.0, 1.0), (10, 10))
        sampler = lambda x, y, phase: ((x + 2.0 * y, 3.0 - y) if phase == 0 else (10.0, 20.0))
        extension = WaterNormalVelocityExtension([(0.0, 0.1), (1.0, 0.1)], sampler, (10.0, 1.0), part)
        nodes = {(round(n.X, 6), round(n.Y, 6)): n for n in part.Nodes}
        def sample(x, y, phase):
            node = nodes[(x, y)]
            return extension(node.X, node.Y, phase)
        self.assertVectorAlmostEqual(sample(0.5, 0.0, 0), (0.5, 3.0))
        for y in (0.1, 0.2, 0.4, 0.6):
            self.assertVectorAlmostEqual(sample(0.5, y, 1), (0.7, 2.9))
        self.assertVectorAlmostEqual(sample(0.5, 0.7, 1), (10.0, 20.0))

    def test_water_normal_extension_constant_field(self):
        model = KM.Model()
        part = create_transport_mesh(model, "LevelSet", (0.0, 0.0), (1.0, 1.0), (4, 4))
        extension = WaterNormalVelocityExtension([(0.0, 0.5), (1.0, 0.5)],
            lambda x, y, phase: (2.0, -3.0), (10.0, 1.0), part)
        for node in part.Nodes:
            self.assertVectorAlmostEqual(extension(node.X, node.Y, int(node.Y > 0.5)), (2.0, -3.0))

    def test_closest_point_on_polygonal_circle(self):
        points = [(math.cos(i * math.pi / 4), math.sin(i * math.pi / 4)) for i in range(8)]
        segments = list(zip(points, points[1:] + points[:1]))
        midpoint = tuple((points[0][d] + points[1][d]) / 2 for d in range(2))
        point = tuple(1.4 * value for value in midpoint)
        distance, projection = closest_point_on_segments(point, segments)
        self.assertVectorAlmostEqual(projection, midpoint)
        self.assertAlmostEqual(distance, 0.4 * math.hypot(*midpoint))

    def test_default_uses_original_sampler_without_extension(self):
        lifecycle = TwoFluidMovingGapLifecycle.__new__(TwoFluidMovingGapLifecycle)
        lifecycle.level_set_velocity_strategy = "phase_specific"
        lifecycle.histories, lifecycle.tolerance = (None, None), 1e-10
        original = lambda x, y, phase: (x, y, phase)
        with mock.patch.object(moving_lifecycle, "make_current_phase_velocity_sampler", return_value=original), \
                mock.patch.object(lifecycle, "_interface_velocity_extension") as extension:
            sampler = lifecycle.make_level_set_velocity_sampler()
        self.assertIs(sampler, original)
        extension.assert_not_called()
    def test_interface_strategies_use_configured_densities(self):
        water, air = (1.0, 2.0), (3.0, 4.0)
        self.assertVectorAlmostEqual(select_interface_velocity("density_weighted", water, air, (10.0, 1.0)),
                                     (13.0 / 11.0, 24.0 / 11.0))
        self.assertVectorAlmostEqual(select_interface_velocity("water_sided", water, air, (10.0, 1.0)), water)
        self.assertVectorAlmostEqual(select_interface_velocity("phase_specific", water, air, (10.0, 1.0)), (2.0, 3.0))

    def test_extension_is_single_valued_and_returns_to_bulk(self):
        sampler = lambda x, y, phase: ((1.0, 2.0) if phase == 0 else (3.0, 4.0))
        extension = InterfaceVelocityExtension([(0.0, 0.5), (1.0, 0.5)], sampler,
                                                "water_sided", (10.0, 1.0), 0.4)
        self.assertVectorAlmostEqual(extension(0.4, 0.5, 0), (1.0, 2.0))
        self.assertVectorAlmostEqual(extension(0.4, 0.5, 1), (1.0, 2.0))
        self.assertVectorAlmostEqual(extension(0.4, 0.7, 1), (1.0, 2.0))
        self.assertVectorAlmostEqual(extension(0.4, 0.8, 1), (1.5, 2.5))
        self.assertVectorAlmostEqual(extension(0.4, 1.0, 1), (3.0, 4.0))
        self.assertLess(abs(extension(0.4, 0.500001, 1)[1] - 2.0), 1e-5)

    def test_diagnostics_measure_interpolated_extension(self):
        model = KM.Model()
        part = create_transport_mesh(model, "LevelSet", (0.0, 0.0), (1.0, 1.0), (2, 2))
        for node in part.Nodes:
            node.SetSolutionStepValue(KM.DISTANCE, node.Y - 0.37)
        sampler = lambda x, y, phase: ((1.0, 2.0) if phase == 0 else (3.0, 4.0))
        extension = InterfaceVelocityExtension([(0.0, 0.37), (1.0, 0.37)], sampler,
                                                "water_sided", (10.0, 1.0), 0.15)
        result = extension.diagnostics(part, 1e-10)
        self.assertAlmostEqual(result["interface_length"], 1.0)
        self.assertGreater(result["max_extension_error"], 0.0)
        self.assertGreater(result["l2_extension_error"], 0.0)
        for sample in result["samples"]:
            self.assertAlmostEqual(sample["water_normal_velocity"], 2.0)
            self.assertAlmostEqual(sample["air_normal_velocity"], 4.0)
            self.assertAlmostEqual(sample["interface_normal_velocity"], 2.0)

    def test_cut_cell_interpolation_preserves_constant_interface_trace(self):
        model = KM.Model()
        part = create_transport_mesh(model, "LevelSet", (0.0, 0.0), (1.0, 1.0), (2, 2))
        for node in part.Nodes:
            node.SetSolutionStepValue(KM.DISTANCE, node.Y - 0.37)
        sampler = lambda x, y, phase: ((1.0, 2.0) if phase == 0 else (3.0, 4.0))
        extension = InterfaceVelocityExtension([(0.0, 0.37), (1.0, 0.37)], sampler,
                                                "water_sided", (10.0, 1.0), 1.5)
        result = extension.diagnostics(part, 1e-10)
        self.assertLess(result["max_extension_error"], 1e-12)

    def test_diagnostic_node_samples_are_reused_for_transport(self):
        model = KM.Model()
        part = create_transport_mesh(model, "LevelSet", (0.0, 0.0), (1.0, 1.0), (2, 2))
        for node in part.Nodes:
            node.SetSolutionStepValue(KM.DISTANCE, node.Y - 0.5)
        sampler = mock.Mock(side_effect=lambda x, y, phase: (x + phase, y - phase))
        extension = InterfaceVelocityExtension([(0.0, 0.5), (1.0, 0.5)], sampler,
                                                "density_weighted", (10.0, 1.0), 0.75)
        extension.diagnostics(part, 1e-10)
        sampler.reset_mock()
        for node in part.Nodes:
            distance = node.GetSolutionStepValue(KM.DISTANCE)
            phases = (0, 1) if abs(distance) <= 1e-10 else ((0,) if distance < 0 else (1,))
            for phase in phases:
                cached = extension(node.X, node.Y, phase)
                self.assertEqual(sampler.call_count, 0)
                reference = InterfaceVelocityExtension([(0.0, 0.5), (1.0, 0.5)],
                    lambda x, y, p: (x + p, y - p), "density_weighted", (10.0, 1.0), 0.75)
                self.assertVectorAlmostEqual(cached, reference(node.X, node.Y, phase))

    def test_densities_read_from_properties(self):
        model = KM.Model()
        parts = []
        for i, density in enumerate((900.0, 3.0)):
            part = model.CreateModelPart(f"Phase{i}")
            for node_id, point in enumerate(((0, 0), (1, 0), (0, 1)), 1):
                part.CreateNewNode(node_id, *point, 0.0)
            prop = part.CreateNewProperties(1)
            prop[KM.DENSITY] = density
            part.CreateNewElement("Element2D3N", 1, [1, 2, 3], prop)
            parts.append(part)
        self.assertEqual(phase_densities(parts), (900.0, 3.0))
        parts[0].GetProperties()[1][KM.DENSITY] = math.nan
        with self.assertRaises(ValueError):
            phase_densities(parts)

    def test_physical_support_filter_matches_original_polygon_test(self):
        tolerance = 1e-6
        parent = tuple((i + 1, x, y, (0.0, 0.0, 0.0)) for i, (x, y) in enumerate(
            ((0.0, 0.0), (1.0, 0.0), (1.0, 1.0), (0.0, 1.0))))
        polygons = [((0.0, 0.0), (1.0, 0.0), (1.0, 1.0), (0.0, 1.0)),
                    ((0.0, 0.0), (1.0, 0.0), (0.3, 0.7)),
                    ((0.0, 0.0), (1e-8, 0.0), (0.0, 1e-8))]
        index = _HistoryCellIndex([(polygon, parent, "gap") for polygon in polygons])
        # Include seams, near-boundary points, distant points, and a tiny
        # triangle where the original signed-area tolerance exceeds its area.
        points = [(0.0, 0.0), (0.4, 0.2), (1.0 + tolerance / 2, 0.5),
                  (1.0 + 2 * tolerance, 0.5), (-0.01, 0.01), (2.0, 2.0)]
        for polygon in polygons:
            for x, y in points:
                expected = _distance_to_polygon(polygon, x, y, tolerance * tolerance) <= tolerance
                self.assertEqual(index.contains(polygon, x, y, tolerance), expected)

    def test_physical_support_filter_rejects_degenerate_edges(self):
        parent = tuple((i + 1, x, y, (0.0, 0.0, 0.0)) for i, (x, y) in enumerate(
            ((0.0, 0.0), (1.0, 0.0), (1.0, 1.0), (0.0, 1.0))))
        polygon = ((0.0, 0.0), (1.0, 0.0), (1.0, 0.0), (0.0, 1.0))
        index = _HistoryCellIndex([(polygon, parent, "gap")])
        with self.assertRaisesRegex(RuntimeError, "Degenerate historical phase polygon"):
            index.contains(polygon, 2.0, 2.0, 1e-10)

    def test_seam_averages_unique_parent_traces(self):
        def parent(first_id, xmin, xmax, value):
            return tuple((first_id + i, x, y, (value, 0.0, 0.0))
                         for i, (x, y) in enumerate(((xmin, 0.0), (xmax, 0.0),
                                                      (xmax, 1.0), (xmin, 1.0))))

        left, right = parent(1, 0.0, 1.0, 2.0), parent(5, 1.0, 2.0, 6.0)
        left_support = ((0.0, 0.0), (1.0, 0.0), (1.0, 1.0), (0.0, 1.0))
        right_support = ((1.0, 0.0), (2.0, 0.0), (2.0, 1.0), (1.0, 1.0))
        water, air = PhaseHistory("water"), PhaseHistory("air")
        water.slots[0] = (0.0, [(left_support, left, "bulk"),
                                (left_support, left, "gap"),
                                (right_support, right, "bulk")])
        air.slots[0] = (0.0, [(right_support, right, "bulk")])
        sampler = make_current_phase_velocity_sampler(water, air)
        self.assertVectorAlmostEqual(sampler(1.0, 0.5, 0), (4.0, 0.0, 0.0))
        self.assertVectorAlmostEqual(sampler(0.5, 0.5, 0), (2.0, 0.0, 0.0))
        with self.assertRaisesRegex(RuntimeError, "No physical air velocity support"):
            sampler(0.1, 0.5, 1)

    def test_cpp_sampler_matches_python_reference(self):
        def parent(first_id, xmin, xmax, phase):
            coordinates = ((xmin, 0.0), (xmax, 0.0), (xmax, 1.0), (xmin, 1.0))
            return tuple((first_id + i, x, y, (x * y + phase, x - 2 * y, x + y))
                         for i, (x, y) in enumerate(coordinates))

        histories = (PhaseHistory("water"), PhaseHistory("air"))
        for phase, history in enumerate(histories):
            left, right = parent(1 + 20 * phase, 0.0, 1.0, phase), parent(5 + 20 * phase, 1.0, 2.0, phase)
            square = ((0., 0.), (1., 0.), (1., 1.), (0., 1.))
            adjacent = ((1., 0.), (2., 0.), (2., 1.), (1., 1.))
            # This gap extends outside its parent. Duplicate support must not
            # give that parent extra weight on the shared seam.
            triangle = ((0.5, 1.0), (1.0, 1.0), (0.8, 1.2))
            history.slots[0] = (2.0, [(square, left, "bulk"), (triangle, left, "gap"),
                                      (adjacent, right, "bulk"), (square, left, "gap")])
        cpp = make_current_phase_velocity_sampler(*histories)
        reference = _make_current_phase_velocity_sampler_python(*histories)
        rng = random.Random(1847)
        points = [(0., 0.), (1., 0.5), (1. + 5e-11, 0.5), (0.8, 1.1),
                  (2., 1.), (2.1, 0.5), (-0.1, 0.5)]
        points += [(rng.uniform(-0.05, 2.05), rng.uniform(-0.05, 1.22)) for _ in range(400)]
        for phase in (0, 1):
            for x, y in points:
                try:
                    expected = reference(x, y, phase)
                except RuntimeError:
                    with self.assertRaisesRegex(RuntimeError, "No physical"):
                        cpp(x, y, phase)
                else:
                    self.assertVectorAlmostEqual(cpp(x, y, phase), expected, places=12)

    def test_cpp_batch_matches_python_phase_selection_and_is_read_only(self):
        histories = (PhaseHistory("water"), PhaseHistory("air"))
        polygon = ((0., 0.), (1., 0.), (1., 1.), (0., 1.))
        for phase, history in enumerate(histories):
            parent = tuple((i + 1 + 10 * phase, x, y, (x + phase, y - phase, 7.0))
                           for i, (x, y) in enumerate(polygon))
            history.slots[0] = (0.0, [(polygon, parent, "bulk")])
        cpp = make_current_phase_velocity_sampler(*histories)
        reference = _make_current_phase_velocity_sampler_python(*histories)
        model = KM.Model()
        part = create_transport_mesh(model, "LevelSet", (0.0, 0.0), (1.0, 1.0), (4, 4))
        for node in part.Nodes:
            node.SetSolutionStepValue(KM.DISTANCE, node.Y - 0.5)
            node.SetSolutionStepValue(KM.VELOCITY, [10.0, 20.0, 30.0])
        result = cpp.sample_nodes(part, 1e-10)
        self.assertEqual(len(result), part.NumberOfNodes())
        for node, actual in zip(part.Nodes, result):
            distance = node.GetSolutionStepValue(KM.DISTANCE)
            phases = (0, 1) if abs(distance) <= 1e-10 else ((0,) if distance < 0 else (1,))
            traces = [reference(node.X, node.Y, phase) for phase in phases]
            expected = [sum(trace[d] for trace in traces) / len(traces) for d in range(2)] + [0.0]
            self.assertVectorAlmostEqual(actual, expected, places=12)
            self.assertVectorAlmostEqual(node.GetSolutionStepValue(KM.VELOCITY), [10.0, 20.0, 30.0])

    def test_transport_batch_and_python_path_sample_identically(self):
        polygon = ((0., 0.), (1., 0.), (1., 1.), (0., 1.))
        histories = (PhaseHistory("water"), PhaseHistory("air"))
        for phase, history in enumerate(histories):
            parent = tuple((i + 1 + 10 * phase, x, y, (x + phase, y - phase, 0.0))
                           for i, (x, y) in enumerate(polygon))
            history.slots[0] = (0.0, [(polygon, parent, "bulk")])
        samplers = (make_current_phase_velocity_sampler(*histories),
                    _make_current_phase_velocity_sampler_python(*histories))
        velocity_fields = []
        for sampler in samplers:
            model = KM.Model()
            transport = TwoFluidLevelSetTransport.__new__(TwoFluidLevelSetTransport)
            transport.model = model
            transport.part = create_transport_mesh(model, "LevelSet", (0., 0.), (1., 1.), (4, 4))
            transport.part.ProcessInfo[KM.TIME] = 0.0
            transport.tolerance = 1e-10
            transport._failed = False
            transport._initialized = True
            transport._distance_revision = 0
            transport._convection = mock.Mock()
            for node in transport.part.Nodes:
                for step in range(3):
                    node.SetSolutionStepValue(KM.DISTANCE, step, node.Y - 0.5)
            # The mock convection leaves the contour untouched, isolating the
            # transport sampling paths while exercising advance() itself.
            transport.advance(0.01, sampler, redistance=False)
            transport._convection.Execute.assert_called_once_with()
            velocity_fields.append([list(node.GetSolutionStepValue(KM.VELOCITY))
                                    for node in transport.part.Nodes])
        for actual, expected in zip(*velocity_fields):
            self.assertVectorAlmostEqual(actual, expected, places=12)

    def test_cpp_sampler_matches_tiny_triangle_tolerance(self):
        tolerance = 1e-6
        polygon = ((0.0, 0.0), (1e-8, 0.0), (0.0, 1e-8))
        parent = tuple((i + 1, x, y, (1.0 + x, 2.0 + y, 0.0))
                       for i, (x, y) in enumerate(((0., 0.), (1., 0.), (1., 1.), (0., 1.))))
        histories = (PhaseHistory("water"), PhaseHistory("air"))
        for history in histories:
            history.slots[0] = (0.0, [(polygon, parent, "gap")])
        cpp = make_current_phase_velocity_sampler(*histories, tolerance=tolerance)
        reference = _make_current_phase_velocity_sampler_python(*histories, tolerance=tolerance)
        for point in ((0., 0.), (-1e-5, 1e-5), (1e-4, -1e-4), (0.1, 0.1)):
            try:
                expected = reference(*point, 0)
            except RuntimeError:
                with self.assertRaises(RuntimeError):
                    cpp(*point, 0)
            else:
                self.assertVectorAlmostEqual(cpp(*point, 0), expected, places=12)

    def test_cpp_batch_missing_support_does_not_modify_nodes(self):
        polygon = ((0., 0.), (0.4, 0.), (0.4, 1.), (0., 1.))
        parent = tuple((i + 1, x, y, (1., 2., 0.)) for i, (x, y) in enumerate(
            ((0., 0.), (1., 0.), (1., 1.), (0., 1.))))
        histories = (PhaseHistory("water"), PhaseHistory("air"))
        for history in histories:
            history.slots[0] = (0.0, [(polygon, parent, "bulk")])
        sampler = make_current_phase_velocity_sampler(*histories)
        model = KM.Model()
        part = create_transport_mesh(model, "LevelSet", (0., 0.), (1., 1.), (2, 2))
        for node in part.Nodes:
            node.SetSolutionStepValue(KM.DISTANCE, -1.0)
            node.SetSolutionStepValue(KM.VELOCITY, [10.0, 20.0, 30.0])
        with self.assertRaisesRegex(RuntimeError, "No physical water velocity support"):
            sampler.sample_nodes(part, 1e-10)
        for node in part.Nodes:
            self.assertVectorAlmostEqual(node.GetSolutionStepValue(KM.VELOCITY), [10.0, 20.0, 30.0])

    def test_cpp_sampler_matches_reference_for_invalid_geometry(self):
        histories = (PhaseHistory("water"), PhaseHistory("air"))
        parent = tuple((i + 1, x, y, (0., 0., 0.)) for i, (x, y) in enumerate(
            ((0., 0.), (1., 0.), (1., 1.), (0., 1.))))
        polygon = ((0., 0.), (1., 0.), (1., 0.), (0., 1.))
        for history in histories:
            history.slots[0] = (0.0, [(polygon, parent, "gap")])
        for factory in (make_current_phase_velocity_sampler, _make_current_phase_velocity_sampler_python):
            sampler = factory(*histories)
            with self.assertRaisesRegex(RuntimeError, "Degenerate historical phase polygon"):
                sampler(0.2, 0.2, 0)

    def test_interface_traces_use_both_reconstructed_phase_parents(self):
        histories = (PhaseHistory("water"), PhaseHistory("air"))
        parent_coordinates = ((0, 0), (1, 0), (1, 1), (0, 1))
        for phase, history in enumerate(histories):
            velocity = (1.0, 2.0, 0.0) if phase == 0 else (3.0, 4.0, 0.0)
            parent = tuple((i + 1, x, y, velocity) for i, (x, y) in enumerate(parent_coordinates))
            polygon = ((0, 0), (1, 0), (1, 0.5), (0, 0.5)) if phase == 0 else (
                (0, 0.5), (1, 0.5), (1, 1), (0, 1))
            history.slots[0] = (0.0, [(polygon, parent, "gap")])
        sampler = make_current_phase_velocity_sampler(*histories)
        extension = InterfaceVelocityExtension([(0.0, 0.5), (1.0, 0.5)], sampler,
                                                "density_weighted", (10.0, 1.0), 0.2)
        self.assertVectorAlmostEqual(extension(0.4, 0.5, 0), (13.0 / 11.0, 24.0 / 11.0))
        self.assertVectorAlmostEqual(extension(0.4, 0.5, 1), (13.0 / 11.0, 24.0 / 11.0))


if __name__ == "__main__":
    KratosUnittest.main()
