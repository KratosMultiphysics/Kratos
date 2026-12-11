"""Accepted P1 harmonic history transfer for the one-phase predictor."""
from types import SimpleNamespace
from unittest import mock
import os
from pathlib import Path

import KratosMultiphysics as KM
import KratosMultiphysics.KratosUnittest as KratosUnittest
from KratosMultiphysics.FluidDynamicsApplication.standard_p1_harmonic_extension import (
    P1HistoryInterpolator, StandardP1HarmonicExtension)
from KratosMultiphysics.FluidDynamicsApplication.two_fluid_phase_history import (
    PhaseHistory, transfer_phase_histories)
from KratosMultiphysics.FluidDynamicsApplication.two_fluid_moving_gap_lifecycle import _MovingGapLifecycleBase
from KratosMultiphysics.FluidDynamicsApplication.two_fluid_interface_time_coupling import TwoFluidInterfaceTimeCoupling
from test_one_phase_moving_gap import make_lifecycle


class TestAcceptedP1HarmonicHistory(KratosUnittest.TestCase):
    def setUp(self):
        self.model = KM.Model()
        self.part = self.model.CreateModelPart("transport")
        self.part.AddNodalSolutionStepVariable(KM.DISTANCE)
        for node_id, x, y in ((1, 0., 0.), (2, 1., 0.), (3, 1., 1.),
                              (4, 0., 1.), (5, .5, .5)):
            node = self.part.CreateNewNode(node_id, x, y, 0.)
            node.SetSolutionStepValue(KM.DISTANCE, 1. if node_id == 5 else -1.)
        properties = self.part.CreateNewProperties(1)
        for element_id, nodes in enumerate(((1, 2, 5), (2, 3, 5), (3, 4, 5), (4, 1, 5)), 1):
            self.part.CreateNewElement("Element2D3N", element_id, nodes, properties)

    def test_constant_and_affine_harmonic_fields(self):
        extension = StandardP1HarmonicExtension(self.part, [], (), "slip", 1e-10)
        locator = P1HistoryInterpolator(self.part)
        for field in (lambda x, y: (2., -3.), lambda x, y: (1. + 2*x-y, x+3*y)):
            result = extension.solve(lambda x, y, phase: field(x, y))
            snapshot = result.nodal_values()
            for x, y in ((.25, .1), (.5, .5), (.75, .75)):
                self.assertVectorAlmostEqual(locator.sample(snapshot, x, y), [*field(x, y), 0.], places=7)
            with self.assertRaisesRegex(RuntimeError, "outside the transport mesh"):
                locator.sample(snapshot, 2., 2.)

    @staticmethod
    def _physical_sampler(height, velocity):
        import KratosMultiphysics.FluidDynamicsApplication as CFD
        corners = ((0., 0.), (1., 0.), (1., 1.), (0., 1.))
        parent = [(i+1, x, y, velocity[i]) for i, (x, y) in enumerate(corners)]
        water = [(0., 0.), (1., 0.), (1., height), (0., height)]
        cpp_sampler = CFD.TwoFluidPhaseVelocitySampler([(water, parent, "gap")], "water", 1e-10)

        def sample(x, y, phase):
            return cpp_sampler.Sample(x, y)
        sample.cpp_sampler = cpp_sampler
        return sample

    def test_physical_projection_captures_dry_dofs_and_reuses_geometry(self):
        for node in self.part.Nodes:
            node.SetSolutionStepValue(KM.DISTANCE, node.Y - .4)
        source = self._physical_sampler(.4, [[0., 0., 0.]] * 3 + [[0., 1., 0.]])
        extension = StandardP1HarmonicExtension(self.part, [], (), "slip", 1e-10)
        key = object()
        projected = extension.solve(source, geometry_key=key)
        self.assertGreater(projected(0., 1., 0)[1], 0.)
        self.assertGreater(projected(.5, .5, 0)[1], 0.)
        self.assertFalse(projected.transfer_diagnostics["reused_weights"])
        self.assertAlmostEqual(projected.transfer_diagnostics["water_area"], .4)
        # A predictor snapshot uses the same weights and its own velocity values.
        constant = self._physical_sampler(.4, [[2., -3., 0.]] * 4)
        predictor = extension.solve(constant, geometry_key=key)
        self.assertTrue(predictor.transfer_diagnostics["reused_weights"])
        for value in predictor.nodal_values().values():
            self.assertVectorAlmostEqual(value, [2., -3.], places=10)
        changed_basis = extension.solve(constant, geometry_key=key, basis_key=(True, 1., .5))
        self.assertFalse(changed_basis.transfer_diagnostics["reused_weights"])
        changed = extension.solve(self._physical_sampler(.2, [[1., 2., 0.]] * 4), geometry_key=object())
        self.assertFalse(changed.transfer_diagnostics["reused_weights"])
        self.assertAlmostEqual(changed.transfer_diagnostics["water_area"], .2)

    def test_projected_values_obey_slip_and_no_slip_constraints(self):
        source = self._physical_sampler(.4, [[2., 3., 0.]] * 4)
        slip = StandardP1HarmonicExtension(self.part, [], ("bottom",), "slip", 1e-10)
        projected = slip.solve(source)
        self.assertVectorAlmostEqual(projected(0., 0., 0), [2., 0.], places=12)
        self.assertVectorAlmostEqual(projected(1., 0., 0), [2., 0.], places=12)
        # The obstacle lies below the transport mesh and shares its bottom edge.
        solid = [[(0., -1.), (1., -1.), (1., 0.), (0., 0.)]]
        no_slip = StandardP1HarmonicExtension(self.part, solid, (), "no_slip", 1e-10)
        projected = no_slip.solve(source)
        self.assertVectorAlmostEqual(projected(0., 0., 0), [0., 0.], places=12)
        self.assertVectorAlmostEqual(projected(1., 0., 0), [0., 0.], places=12)

    def test_saved_run208_dry_node_mode_enters_transport(self):
        import json
        import numpy as np
        import KratosMultiphysics.FluidDynamicsApplication as CFD
        from KratosMultiphysics.FluidDynamicsApplication.two_fluid_level_set_geometry import (
            body_fitted_rectilinear_topology, create_body_fitted_transport_mesh)

        run = Path(os.environ.get("GINO_RUN208_DIR", ""))
        path = run / "snapshots" / "snapshot_004981.npz"
        if not path.is_file():
            self.skipTest("Set GINO_RUN208_DIR to the saved run 208 directory")
        project = json.loads((run / "ProjectParameters_snapshot.json").read_text())
        obstacle = project["benchmark_settings"]["obstacle"]
        a, b, height = obstacle["x_min"], obstacle["x_max"], obstacle["height"]
        solids = [[(a, 0.), (b, 0.), (b, height), (a, height)]]
        topology = body_fitted_rectilinear_topology((0., 0.), (.584, .584), (40, 40), solids)
        model = KM.Model()
        part = create_body_fitted_transport_mesh(
            model, "Run208", (0., 0.), (.584, .584), (40, 40), solids, topology=topology)
        parent_ids = topology[1][156]  # The source of node 206's sole physical support.
        points = {i: (x, y) for i, x, y in topology[0]}
        lower, upper = np.array(points[parent_ids[0]]), np.array(points[parent_ids[2]])
        parent = [(i, *points[i], [0., float(i == 206), 0.]) for i in parent_ids]
        self.assertIn(206, parent_ids)
        with np.load(path) as saved:
            triangles = saved["water_gap_triangles"]
            inside = np.all((triangles >= lower-1e-14) & (triangles <= upper+1e-14), axis=(1, 2))
            physical = triangles[inside]
        self.assertGreater(len(physical), 0)
        cpp_sampler = CFD.TwoFluidPhaseVelocitySampler(
            [(triangle.tolist(), parent, "gap") for triangle in physical], "water", 1e-10)

        def sample(x, y, phase):
            return cpp_sampler.Sample(x, y)
        sample.cpp_sampler = cpp_sampler
        # Existing wet-vertex samples miss this field.
        self.assertVectorAlmostEqual(sample(*points[parent_ids[0]], 0), [0., 0., 0.], places=12)
        extension = StandardP1HarmonicExtension(
            part, solids, ("left", "right", "bottom", "top"), "no_slip", 1e-10)
        projected = extension.solve(sample)
        self.assertGreater(projected(*points[206], 0)[1], 0.)
        interpolator = P1HistoryInterpolator(part)
        nodal_values = projected.nodal_values()
        expected_area = 0.
        source_norm, projected_norm = 0., 0.
        # Positive tensor-product quadrature also checks the physical energy bound.
        roots, weights = np.polynomial.legendre.leggauss(3)
        for triangle in physical:
            a, ab, ac = triangle[0], triangle[1]-triangle[0], triangle[2]-triangle[0]
            determinant = abs(ab[0]*ac[1]-ab[1]*ac[0])
            expected_area += .5*determinant
            for xi, wx in zip(roots, weights):
                s = .5*(1.+xi)
                for eta, wy in zip(roots, weights):
                    t = .5*(1.-s)*(1.+eta)
                    point = a+s*ab+t*ac
                    weight = .25*determinant*(1.-s)*wx*wy
                    source_norm += weight*sample(*point, 0)[1]**2
                    velocity = interpolator.sample(nodal_values, *point)
                    projected_norm += weight*velocity[1]**2
        self.assertAlmostEqual(projected.transfer_diagnostics["water_area"], expected_area, places=13)
        self.assertGreater(projected_norm, 0.)
        self.assertLessEqual(projected_norm, source_norm+1e-12)

    def test_boundary_fallback_interpolates_without_extrapolation(self):
        interpolator = P1HistoryInterpolator(self.part)
        interpolator.locator = mock.Mock()
        interpolator.locator.FindPointOnMesh.return_value = (False, [], None)
        fields = (lambda x, y: (2., -3.), lambda x, y: (1.+2*x-y, x+3*y))
        # Exterior faces and corners, an interior shared edge and an interior vertex.
        for field in fields:
            values = {node.Id: field(node.X, node.Y) for node in self.part.Nodes}
            for x, y in ((0., .3), (1., .6), (.3, 0.), (.6, 1.),
                         (0., 0.), (1., 1.), (.25, .25), (.5, .5)):
                self.assertVectorAlmostEqual(interpolator.sample(values, x, y), [*field(x, y), 0.], places=12)
            for x, y in ((-1e-10, .3), (1.+1e-10, .6), (.3, -1e-10), (2., 2.)):
                with self.assertRaisesRegex(RuntimeError, "outside the transport mesh"):
                    interpolator.sample(values, x, y)

    def test_run85_exact_obstacle_boundary_point(self):
        # Exact adjacent triangle and query coordinates from the saved failure.
        model = KM.Model()
        part = model.CreateModelPart("run85_triangle")
        for node_id, x, y in ((235, .28835, .0036923076923076922),
                              (236, .292, .0036923076923076922),
                              (391, .292, .0073846153846153844)):
            part.CreateNewNode(node_id, x, y, 0.)
        part.CreateNewElement("Element2D3N", 465, [235, 236, 391], part.CreateNewProperties(1))
        interpolator = P1HistoryInterpolator(part)
        interpolator.locator = mock.Mock()
        interpolator.locator.FindPointOnMesh.return_value = (False, [], None)
        x, y = .292, .006857142857142858
        for field in (lambda x, y: (2., -3.), lambda x, y: (1.+2*x-y, x+3*y)):
            values = {node.Id: field(node.X, node.Y) for node in part.Nodes}
            self.assertVectorAlmostEqual(interpolator.sample(values, x, y), [*field(x, y), 0.], places=12)
            with self.assertRaisesRegex(RuntimeError, "outside the transport mesh"):
                interpolator.sample(values, x+1e-10, y)

    def test_fast_locator_tolerance_does_not_extrapolate(self):
        interpolator = P1HistoryInterpolator(self.part)
        interpolator.locator = mock.Mock()
        interpolator.locator.FindPointOnMesh.return_value = (True, [0.5, 0.5000000001, -1e-10],
                                                           self.part.GetElement(4))
        values = {node.Id: (1., 2.) for node in self.part.Nodes}
        with self.assertRaisesRegex(RuntimeError, "outside the transport mesh"):
            interpolator.sample(values, -1e-10, .5)

    def test_fast_locator_can_select_wrong_side_of_shared_edge(self):
        interpolator = P1HistoryInterpolator(self.part)
        interpolator.locator = mock.Mock()
        interpolator.locator.FindPointOnMesh.return_value = (True, [-2e-7, 0.5 + 2e-7, 0.5],
                                                           self.part.GetElement(2))
        x, y = 0.75, 0.7500002
        values = {node.Id: (node.X + 2 * node.Y, node.Y - node.X) for node in self.part.Nodes}
        self.assertVectorAlmostEqual(interpolator.sample(values, x, y), [x + 2 * y, y - x, 0.], places=12)

    def test_saved_run85_point_locator_fallback(self):
        run = Path(os.environ.get("GINO_RUN85_DIR", ""))
        if not (run / "failure_level_set.npz").is_file():
            self.skipTest("Set GINO_RUN85_DIR to the saved debug_convection_predictor_run85 directory")
        import numpy as np
        model = KM.Model()
        part = model.CreateModelPart("saved_run85")
        props = part.CreateNewProperties(1)
        with np.load(run / "failure_level_set.npz") as data:
            for node_id, (x, y) in zip(data["node_ids"], data["coordinates"]):
                part.CreateNewNode(int(node_id), float(x), float(y), 0.)
            for i, triangle in enumerate(data["triangle_node_ids"], 1):
                part.CreateNewElement("Element2D3N", i, [int(n) for n in triangle], props)
        interpolator = P1HistoryInterpolator(part)
        x, y = .292, .006857142857142858
        for field in (lambda x, y: (2., -3.), lambda x, y: (1.+2*x-y, x+3*y)):
            values = {node.Id: field(node.X, node.Y) for node in part.Nodes}
            self.assertVectorAlmostEqual(interpolator.sample(values, x, y), [*field(x, y), 0.], places=12)
            with self.assertRaisesRegex(RuntimeError, "outside the transport mesh"):
                interpolator.sample(values, x+1e-10, y)

    def test_nodal_priority_and_two_historical_times(self):
        history = PhaseHistory("water")
        parent = ((11, .1, .2, (9., 8., 0.)), (12, .2, .2, (9., 8., 0.)),
                  (13, .2, .3, (9., 8., 0.)), (14, .1, .3, (9., 8., 0.)))
        polygon = tuple((n[1], n[2]) for n in parent)
        history.slots[1] = (1., [(polygon, parent, "gap")])
        history.slots[2] = (.9, [(polygon, parent, "gap")])
        class Node:
            def __init__(self, node_id, x, y):
                self.Id, self.X, self.Y, self.values = node_id, x, y, {}
            def SetSolutionStepValue(self, variable, slot, value):
                self.values[slot] = value
        exact, new = Node(11, .1, .2), Node(1268, .5074285714285715, .19418181818181818)
        sampler = mock.Mock(side_effect=lambda slot, time, node: [time, slot, 0.])
        counts = transfer_phase_histories(history, [exact, new], 1.1, .1, (1, 2),
                                          [set(), set(), set()], accepted_p1_sampler=sampler)
        self.assertEqual(exact.values[1], [9., 8., 0.])
        self.assertEqual(exact.values[2], [9., 8., 0.])
        self.assertVectorAlmostEqual(new.values[1], [1., 1., 0.])
        self.assertVectorAlmostEqual(new.values[2], [.9, 2., 0.])
        self.assertEqual(counts["accepted_p1_harmonic"], 2)
        self.assertEqual(sampler.call_count, 2)
        with self.assertRaisesRegex(RuntimeError, "time mismatch"):
            transfer_phase_histories(history, [new], 1.2, .1, (1,),
                                     [set(), set(), set()], accepted_p1_sampler=sampler)

    def test_variable_step_history_uses_explicit_times(self):
        history = PhaseHistory("water")
        parent = ((11, .1, .2, (9., 8., 0.)), (12, .2, .2, (9., 8., 0.)),
                  (13, .2, .3, (9., 8., 0.)), (14, .1, .3, (9., 8., 0.)))
        polygon = tuple((n[1], n[2]) for n in parent)
        history.slots[1] = (1.0, [(polygon, parent, "gap")])
        history.slots[2] = (.94, [(polygon, parent, "gap")])
        node = mock.Mock(Id=100, X=.7, Y=.8)
        sampler = mock.Mock(side_effect=lambda slot, time, target: [time, slot, 0.])
        transfer_phase_histories(history, [node], 1.1, .1, (1, 2), [set(), set(), set()],
                                 accepted_p1_sampler=sampler, historical_times={1: 1.0, 2: .94})
        self.assertEqual([call.args[1] for call in sampler.call_args_list], [1.0, .94])

    def test_fixed_geometry_predictor_transfers_computing_only_node(self):
        lifecycle = make_lifecycle()
        bulk_ids = {node.Id for node in lifecycle.phases[0].Nodes}
        extra = next(node for node in lifecycle.water.Nodes if node.Id not in bulk_ids)
        lifecycle.computing.AddNode(extra)
        lifecycle.history_transfer_strategy = "phase_specific_extension"
        with mock.patch("KratosMultiphysics.FluidDynamicsApplication.two_fluid_moving_gap_lifecycle.transfer_phase_histories",
                        return_value={"weighted_transfers": []}) as transfer:
            lifecycle.prepare_fixed_geometry_predictor(0.1)
        self.assertIn(extra.Id, {node.Id for node in transfer.call_args.args[1]})

    def test_moving_step_seeds_new_cut_parent_node_from_transferred_history(self):
        lifecycle = make_lifecycle(height=0.62)
        lifecycle.history_transfer_strategy = "accepted_p1_harmonic"
        lifecycle._interface_time_coupling = "convection_predictor"
        lifecycle.allow_partially_filled_parents = True
        lifecycle.minimum_parent_water_fraction = 0.5
        lifecycle.transport.fixed_solids = [[(0., .875), (.25, .875), (.25, 1.), (0., 1.)]]
        lifecycle.transport.band_diagnostics = {}
        level_set = lifecycle.transport.part
        expected = [0.4, -0.2, 0.0]
        lifecycle.cache_accepted_p1_extension(
            SimpleNamespace(nodal_values=lambda: {node.Id: expected[:2] for node in level_set.Nodes}))

        node = next(node for node in lifecycle.water.Nodes if (node.X, node.Y) == (0.5, 0.75))
        self.assertNotIn(node.Id, {n.Id for n in lifecycle.computing.Nodes})
        node.SetSolutionStepValue(KM.VELOCITY, [9.0, 8.0, 0.0])

        def advance_interface(time, sampler):
            height = 0.6875
            for level_node in level_set.Nodes:
                level_node.SetSolutionStepValue(KM.DISTANCE, level_node.Y - height)
            return [(0., height), (1., height)]

        lifecycle.transport.advance = advance_interface
        computing, counts = lifecycle.prepare_solution_step(lifecycle.dt, convection_velocity_sampler=lambda *_: expected)

        self.assertIn(node.Id, {n.Id for n in computing.Nodes})
        self.assertNotIn(node.Id, {n.Id for n in lifecycle.phases[0].Nodes})
        transfers = counts["1"]["water"]["weighted_transfers"]
        self.assertTrue(any(record["node_id"] == node.Id for record in transfers))
        self.assertVectorAlmostEqual(node.GetSolutionStepValue(KM.VELOCITY, 1), expected)
        self.assertVectorAlmostEqual(node.GetSolutionStepValue(KM.VELOCITY), expected)

    def test_timestamped_snapshots_are_independent(self):
        lifecycle = SimpleNamespace(history_transfer_strategy="accepted_p1_harmonic", _failed=False,
                                    _pending=False, _last_time=0., _accepted_p1_history=[],
                                    _accepted_p1_interpolator=P1HistoryInterpolator(self.part))
        values = {node.Id: (1., 2.) for node in self.part.Nodes}
        extension = SimpleNamespace(nodal_values=lambda: dict(values))
        _MovingGapLifecycleBase.cache_accepted_p1_extension(lifecycle, extension)
        values = {node.Id: (3., 4.) for node in self.part.Nodes}
        lifecycle._last_time = .1
        _MovingGapLifecycleBase.cache_accepted_p1_extension(lifecycle, extension)
        point = SimpleNamespace(X=.25, Y=.25)
        self.assertVectorAlmostEqual(_MovingGapLifecycleBase._sample_accepted_p1_history(lifecycle, 2, 0., point),
                                     [1., 2., 0.])
        self.assertVectorAlmostEqual(_MovingGapLifecycleBase._sample_accepted_p1_history(lifecycle, 1, .1, point),
                                     [3., 4., 0.])
        with self.assertRaisesRegex(RuntimeError, "Missing accepted P1 history"):
            _MovingGapLifecycleBase._sample_accepted_p1_history(lifecycle, 2, -.1, point)

    def test_conflicting_parent_extensions_use_p1_history(self):
        left = ((0., 0.), (.5, 0.), (.5, .4), (0., .4))
        right = ((.5, 0.), (1., 0.), (1., .4), (.5, .4))
        def parent(polygon, first_id, velocity):
            return tuple((first_id+i, x, y, (velocity, 0., 0.))
                         for i, (x, y) in enumerate(polygon))
        history = PhaseHistory("water")
        history.slots[2] = (.285, [(left, parent(left, 1, 2.42787), "gap"),
                                    (right, parent(right, 5, 2.48060), "gap")])
        node = mock.Mock(Id=1268, X=.5, Y=.8)
        region = [((.4, .7), (.6, .7), (.6, .9), (.4, .9))]
        with self.assertRaisesRegex(RuntimeError, "conflicting closest support traces"):
            history.sample_general(2, .285, node, region)
        values = {n.Id: (1. + n.X, n.Y) for n in self.part.Nodes}
        locator = P1HistoryInterpolator(self.part)
        counts = transfer_phase_histories(
            history, [node], .295, .005, (2,), [set(), set(), set()],
            destination_regions={1268: region},
            accepted_p1_sampler=lambda slot, time, point: locator.sample(values, point.X, point.Y))
        node.SetSolutionStepValue.assert_called_once()
        variable, slot, velocity = node.SetSolutionStepValue.call_args.args
        self.assertEqual((variable, slot), (KM.VELOCITY, 2))
        self.assertVectorAlmostEqual(velocity, [1.5, .8, 0.])
        self.assertEqual(counts["accepted_p1_harmonic"], 1)

    def test_checkpoint_preserves_cleanup_area_factor(self):
        lifecycle = make_lifecycle(contour_mode="general")
        lifecycle.transport.cleanup_area_factor = 1.0
        state = lifecycle.export_lifecycle_state()
        self.assertEqual(state["cleanup_area_factor"], 1.0)
        restored = make_lifecycle(contour_mode="general")
        restored.transport.cleanup_area_factor = 1.0
        restored.restore_lifecycle_state(state)
        restored.transport.cleanup_area_factor = 2.0
        with self.assertRaises(ValueError):
            restored.restore_lifecycle_state(state)
        # Older checkpoints used the default pi*h^2 cutoff.
        original = make_lifecycle(contour_mode="general")
        legacy = original.export_lifecycle_state()
        legacy.pop("cleanup_area_factor")
        original.restore_lifecycle_state(legacy)

    def test_checkpoint_round_trip_and_missing_history(self):
        lifecycle = make_lifecycle(contour_mode="general")
        lifecycle.history_transfer_strategy = "accepted_p1_harmonic"
        values = {node.Id: (node.X, node.Y) for node in lifecycle.transport.part.Nodes}
        lifecycle._accepted_p1_history = [(0., values)]
        state = lifecycle.export_lifecycle_state()
        restored = make_lifecycle(contour_mode="general")
        restored.history_transfer_strategy = "accepted_p1_harmonic"
        restored.restore_lifecycle_state(state)
        self.assertEqual(restored._accepted_p1_history, [(0., values)])
        state["accepted_p1_history"][0][1].clear()
        self.assertEqual(restored._accepted_p1_history, [(0., values)])
        state = lifecycle.export_lifecycle_state()
        state["step"] = 1
        state["accepted_p1_history"] = []
        another = make_lifecycle(contour_mode="general")
        another.history_transfer_strategy = "accepted_p1_harmonic"
        with self.assertRaisesRegex(ValueError, "missing accepted P1 history"):
            another.restore_lifecycle_state(state)

    def test_predictor_cache_receives_only_accepted_extension(self):
        accepted_extension = mock.Mock(return_value=(1., 2.))
        predicted_extension = mock.Mock(return_value=(5., 6.))
        state = SimpleNamespace(fluid_model="one_phase", fluid_element="qsvms", tolerance=1e-10,
                                history_transfer_strategy="accepted_p1_harmonic", transport_diagnostics=None)
        state.make_level_set_velocity_sampler = mock.Mock(return_value=accepted_extension)
        state.cache_accepted_p1_extension = mock.Mock()
        state._interface_velocity_extension = mock.Mock(return_value=predicted_extension)
        state.prepare_solution_step = mock.Mock(return_value=(None, {}))
        state.solve_solution_step = mock.Mock(return_value=0.)
        with mock.patch("KratosMultiphysics.FluidDynamicsApplication.one_phase_convection_predictor.calculate_predictor",
                        return_value=(object(), {})):
            TwoFluidInterfaceTimeCoupling(state, "convection_predictor").advance(.1, object(), object())
        state.make_level_set_velocity_sampler.assert_called_once()
        state.cache_accepted_p1_extension.assert_called_once_with(accepted_extension)
        state._interface_velocity_extension.assert_called_once()
        with self.assertRaisesRegex(ValueError, "convection_predictor"):
            TwoFluidInterfaceTimeCoupling(state, "staggered")

    def test_adaptive_predictor_reuses_accepted_transport_extension(self):
        from KratosMultiphysics.FluidDynamicsApplication.adaptive_transport_time_step import (
            P1TransportCFL, select_time_step)
        from KratosMultiphysics.FluidDynamicsApplication.two_fluid_level_set_transport import (
            TwoFluidLevelSetTransport)

        def step_inputs(recompute):
            state = make_lifecycle(contour_mode="general")
            state.harmonic_extension_type = "standard_p1"
            state.level_set_velocity_strategy = "water_harmonic_extension"
            state.history_transfer_strategy = "projected_accepted_p1_harmonic"
            stepper = TwoFluidInterfaceTimeCoupling(state, "convection_predictor")
            transport = state.transport
            transport.tolerance = state.tolerance
            extension = StandardP1HarmonicExtension(transport.part, [], (), "slip", state.tolerance)

            def accepted_velocity(x, y, phase):
                return (0.25 + x, y)

            def fractional_velocity(x, y, phase):
                return (2.0 + x, -y)

            state._current_velocity_sampler = mock.Mock(return_value=accepted_velocity)
            state._interface_velocity_extension = mock.Mock(side_effect=extension.solve)
            state.prepare_solution_step = mock.Mock(return_value=(None, {}))
            state.solve_solution_step = mock.Mock(return_value=0.0)

            accepted = state.make_level_set_velocity_sampler()
            velocities = TwoFluidLevelSetTransport.sample_transport_velocity(transport, accepted)
            rate = P1TransportCFL(transport.part).rate(velocities)
            state.dt = select_time_step(rate, 0.1, 1.0, maximum_dt=0.1)
            if recompute:
                state._accepted_p1_transport_cache = None
            with mock.patch(
                    "KratosMultiphysics.FluidDynamicsApplication.one_phase_convection_predictor.calculate_predictor",
                    return_value=(fractional_velocity, {})):
                stepper.advance(state.dt, object(), object())

            expected_calls = [mock.call(accepted_velocity), mock.call(fractional_velocity)]
            if recompute:
                expected_calls.insert(0, mock.call(accepted_velocity))
            self.assertEqual(state._interface_velocity_extension.call_args_list, expected_calls)
            sampler = state.prepare_solution_step.call_args.kwargs["convection_velocity_sampler"]
            midpoint = TwoFluidLevelSetTransport.sample_transport_velocity(transport, sampler)
            return state.dt, midpoint, state._accepted_p1_history

        self.assertEqual(step_inputs(recompute=False), step_inputs(recompute=True))

    def test_accepted_transport_cache_refreshes_after_state_changes(self):
        state = make_lifecycle(contour_mode="general")
        state.harmonic_extension_type = "standard_p1"
        state.level_set_velocity_strategy = "water_harmonic_extension"
        TwoFluidInterfaceTimeCoupling(state, "convection_predictor")
        state._current_velocity_sampler = mock.Mock()
        state._interface_velocity_extension = mock.Mock(side_effect=lambda sampler: mock.Mock())

        initial = state.make_level_set_velocity_sampler()
        self.assertIs(state.make_level_set_velocity_sampler(), initial)
        state._capture(state._last_time)
        recaptured = state.make_level_set_velocity_sampler()
        self.assertIsNot(recaptured, initial)
        state._build_geometry(state._accepted_contour)
        rebuilt = state.make_level_set_velocity_sampler()
        self.assertIsNot(rebuilt, recaptured)
        state.gap_basis_regularization_settings["decay_length_factor"] *= 2.0
        self.assertIsNot(state.make_level_set_velocity_sampler(), rebuilt)
        self.assertEqual(state._interface_velocity_extension.call_count, 4)


if __name__ == "__main__":
    KratosUnittest.main()
