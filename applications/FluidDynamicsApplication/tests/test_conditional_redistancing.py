"""Gradient-based redistancing decisions and restart compatibility."""
from types import SimpleNamespace
from unittest import mock

import KratosMultiphysics as KM
import KratosMultiphysics.FluidDynamicsApplication as CFD
import KratosMultiphysics.KratosUnittest as KratosUnittest
from KratosMultiphysics.FluidDynamicsApplication.two_fluid_level_set_transport import TwoFluidLevelSetTransport
from test_one_phase_moving_gap import make_lifecycle


class TestConditionalRedistancing(KratosUnittest.TestCase):
    def make_transport(self, strategy):
        model = KM.Model()
        transport = TwoFluidLevelSetTransport(
            model, "Conditional", (0., 0.), (1., 1.), (12, 60), KM.SkylineLUFactorizationSolver(),
            redistancing_strategy=strategy)
        transport.initialize(lambda x, y: y-0.43)
        self.addCleanup(transport.close)
        return transport

    def test_linear_gradient_and_area(self):
        transport = self.make_transport("never")
        part = transport.part
        for node in part.Nodes:
            node.SetSolutionStepValue(KM.DISTANCE, 2.0*(node.Y-0.43))
        maximum, mean, count, touches = CFD.LevelSetGradientDiagnostics.Calculate(part, 3, [])
        self.assertGreater(count, 0)
        self.assertFalse(touches)
        self.assertAlmostEqual(maximum, 1.0, places=10)
        self.assertAlmostEqual(mean, 1.0, places=10)
        self.assertAlmostEqual(CFD.LevelSetGradientDiagnostics.WaterArea(part), 0.43, places=10)

    def test_area_weighted_gradient_deviation(self):
        model = KM.Model()
        part = model.CreateModelPart("UnequalTriangles")
        part.AddNodalSolutionStepVariable(KM.DISTANCE)
        for node_id, x, y, value in ((1, 0., 0., -0.5), (2, 1., 0., 0.5), (3, 0., 1., -0.5),
                                     (4, 2., 0., -1.), (5, 4., 0., 3.), (6, 2., 2., -1.)):
            node = part.CreateNewNode(node_id, x, y, 0.)
            node.SetSolutionStepValue(KM.DISTANCE, value)
        properties = part.CreateNewProperties(1)
        part.CreateNewElement("Element2D3N", 1, [1, 2, 3], properties)
        part.CreateNewElement("Element2D3N", 2, [4, 5, 6], properties)
        maximum, mean, count, _ = CFD.LevelSetGradientDiagnostics.Calculate(part, 3, [])
        self.assertEqual(count, 2)
        self.assertAlmostEqual(maximum, 1.0)
        self.assertAlmostEqual(mean, 0.8)

    def test_decisions_and_skipped_field(self):
        for strategy, scale, expected in (("conditional", 1., False), ("conditional", 1.3, True),
                                          ("always", 1., True), ("never", 1.3, False)):
            transport = self.make_transport(strategy)
            for node in transport.part.Nodes:
                for slot in range(3):
                    node.SetSolutionStepValue(KM.DISTANCE, slot, scale*(node.Y-0.43))
            before = {node.Id: node.GetSolutionStepValue(KM.DISTANCE) for node in transport.part.Nodes}
            transport._convection = mock.Mock()
            transport._redistance = mock.Mock()
            transport.advance(0.01, lambda x, y, phase: (0., 0.))
            self.assertEqual(transport.band_diagnostics["redistance_applied"], expected)
            self.assertEqual(transport._redistance.Execute.call_count, int(expected))
            if not expected:
                self.assertEqual(before, {node.Id: node.GetSolutionStepValue(KM.DISTANCE)
                                          for node in transport.part.Nodes})
                self.assertEqual(transport.band_diagnostics["redistancing_water_area_change"], 0.0)

    def test_stage_diagnostics_separate_cleanup_from_redistancing(self):
        transport = self.make_transport("always")
        transport.remove_small_isolated_water = True
        stages = {}

        def shift(amount):
            for node in transport.part.Nodes:
                node.SetSolutionStepValue(KM.DISTANCE, node.GetSolutionStepValue(KM.DISTANCE) + amount)

        transport._convection = mock.Mock()
        transport._convection.Execute.side_effect = lambda: shift(0.01)
        transport._redistance = mock.Mock()
        transport._redistance.Execute.side_effect = lambda: shift(0.03)

        def cleanup(**kwargs):
            before = transport._water_area()
            shift(0.02)
            return [], transport._water_area() - before

        with mock.patch.object(transport, "cleanup_isolated_water", side_effect=cleanup):
            transport.advance(0.01, lambda x, y, phase: (0., 0.),
                              stage_callback=lambda name, part: stages.__setitem__(name, transport._water_area()))
        self.assertAlmostEqual(stages["after_advection"] - stages["before_advection"], -0.01)
        self.assertAlmostEqual(stages["after_advection_cleanup"] - stages["after_advection"], -0.02)
        self.assertAlmostEqual(stages["after_redistancing"] - stages["after_advection_cleanup"], -0.03)
        self.assertAlmostEqual(stages["after_redistancing_cleanup"] - stages["after_redistancing"], -0.02)
        self.assertAlmostEqual(transport.band_diagnostics["disconnected_component_area_change"], -0.04)

    def test_full_flat_interface(self):
        transport = self.make_transport("conditional")
        contour = transport.advance(0.01, lambda x, y, phase: (0., 0.))
        self.assertFalse(transport.band_diagnostics["redistance_applied"])
        self.assertAlmostEqual(contour[0][0][1], 0.43, delta=1e-8)
        self.assertLess(transport.band_diagnostics["gradient_max_deviation"], 0.1)
        self.assertEqual(transport.band_diagnostics["redistancing_water_area_change"], 0.0)


    def test_explicit_override_and_distorted_field(self):
        transport = self.make_transport("never")
        transport._convection = mock.Mock()
        transport._redistance = mock.Mock()
        transport.advance(0.01, lambda x, y, phase: (0., 0.), redistance=True)
        transport._redistance.Execute.assert_called_once()
        transport = self.make_transport("conditional")
        for node in transport.part.Nodes:
            for slot in range(3):
                node.SetSolutionStepValue(KM.DISTANCE, slot, 1.3*(node.Y-0.43))
        transport.advance(0.01, lambda x, y, phase: (0., 0.))
        self.assertTrue(transport.band_diagnostics["redistance_applied"])


    def test_configuration_and_checkpoint(self):
        for kwargs in ({"redistancing_strategy": "unknown"},
                       {"redistancing_gradient_tolerance": float("nan")},
                       {"redistancing_neighborhood_elements": 0}):
            with self.assertRaises(ValueError):
                TwoFluidLevelSetTransport(KM.Model(), "Invalid", (0., 0.), (1., 1.), (2, 2),
                                          KM.SkylineLUFactorizationSolver(), **kwargs)
        source = make_lifecycle()
        source.transport = SimpleNamespace(redistancing_strategy="conditional",
                                           redistancing_gradient_tolerance=0.2,
                                           redistancing_neighborhood_elements=3)
        state = source.export_lifecycle_state()
        target = make_lifecycle()
        target.transport = SimpleNamespace(redistancing_strategy="conditional",
                                           redistancing_gradient_tolerance=0.2,
                                           redistancing_neighborhood_elements=3)
        target.restore_lifecycle_state(state)
        target = make_lifecycle()
        target.transport = SimpleNamespace(redistancing_strategy="always",
                                           redistancing_gradient_tolerance=0.2,
                                           redistancing_neighborhood_elements=3)
        with self.assertRaisesRegex(ValueError, "checkpoint"):
            target.restore_lifecycle_state(state)

    def test_obstacle_requires_body_fitted_transport_mesh(self):
        solids = [[(0.25, 0.0), (0.5, 0.0), (0.5, 0.25), (0.25, 0.25)]]
        with self.assertRaisesRegex(ValueError, "body-fitted level-set mesh"):
            TwoFluidLevelSetTransport(
                KM.Model(), "Obstacle", (0., 0.), (1., 1.), (4, 4),
                KM.SkylineLUFactorizationSolver(), fixed_solids=solids,
                level_set_mesh_type="cartesian")


if __name__ == "__main__":
    KratosUnittest.main()
