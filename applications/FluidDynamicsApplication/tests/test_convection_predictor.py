"""One-phase Q1 convection-predictor integration tests."""
import copy
from types import SimpleNamespace
from unittest import mock

import KratosMultiphysics as KM
import KratosMultiphysics.FluidDynamicsApplication as CFD
import KratosMultiphysics.KratosUnittest as KratosUnittest
from KratosMultiphysics.FluidDynamicsApplication.one_phase_convection_predictor import calculate_predictor
from KratosMultiphysics.FluidDynamicsApplication.two_fluid_interface_time_coupling import TwoFluidInterfaceTimeCoupling
import KratosMultiphysics.FluidDynamicsApplication.two_fluid_interface_time_coupling as coupling
from test_one_phase_moving_gap import make_lifecycle


def predictor_settings():
    return KM.Parameters('''{"relative_tolerance":1e-8,"absolute_tolerance":1e-10,
        "maximum_iterations":50,"maximum_free_dof_residual":1e-7,"echo_level":0}''')


class TestConvectionPredictor(KratosUnittest.TestCase):
    def test_extended_wall_weak_term(self):
        from KratosMultiphysics.FluidDynamicsApplication.one_phase_convection_predictor import _fitted_face
        model = KM.Model()
        part = model.CreateModelPart("Predictor", 3)
        for variable in (KM.VELOCITY, KM.MESH_VELOCITY, CFD.FRACTIONAL_VELOCITY):
            part.AddNodalSolutionStepVariable(variable)
        part.ProcessInfo[KM.BDF_COEFFICIENTS] = KM.Vector([2.0, -2.0, 0.0])
        props = part.CreateNewProperties(1)
        for i, (x, y) in enumerate(((0., 0.), (1., 0.), (1., 1.), (0., 1.)), 1):
            node = part.CreateNewNode(i, x, y, 0.)
            node.AddDof(CFD.FRACTIONAL_VELOCITY_X)
            node.AddDof(CFD.FRACTIONAL_VELOCITY_Y)
            node.SetSolutionStepValue(CFD.FRACTIONAL_VELOCITY, [1., 2., 0.])
        parent = part.CreateNewElement("Element2D4N", 1, [1, 2, 3, 4], props)
        self.assertFalse(_fitted_face(parent, (.25, .2), (.75, .2), 1e-10))
        self.assertTrue(_fitted_face(parent, (.25, 0.), (.75, 0.), 1e-10))
        self.assertFalse(_fitted_face(parent, (1.1, 0.), (1.2, 0.), 1e-10))
        condition = CFD.CreateConvectionGapCondition(part, 1, parent, None, ((.25, .2), (.75, .2)))
        condition.SetValue(KM.PENALTY_COEFFICIENT, 1.0)
        lhs, rhs = KM.Matrix(), KM.Vector()
        condition.CalculateLocalSystem(lhs, rhs, part.ProcessInfo)
        self.assertAlmostEqual(sum(rhs[2*i] for i in range(4)), -2.0)
        self.assertAlmostEqual(sum(rhs[2*i+1] for i in range(4)), -4.0)
        for node in part.Nodes:
            node.SetSolutionStepValue(CFD.FRACTIONAL_VELOCITY, [0., 0., 0.])
        condition.CalculateLocalSystem(lhs, rhs, part.ProcessInfo)
        self.assertTrue(all(abs(rhs[i]) < 1e-12 for i in range(rhs.Size())))

    def test_weak_no_slip_checkpoint_compatibility(self):
        lifecycle = make_lifecycle()
        lifecycle.convection_predictor_weak_no_slip = True
        state = lifecycle.export_lifecycle_state()
        restored = make_lifecycle()
        with self.assertRaisesRegex(ValueError, "checkpoint"):
            restored.restore_lifecycle_state(state)
        restored.convection_predictor_weak_no_slip = True
        restored.restore_lifecycle_state(state)

    def test_predicted_transport_uses_point_and_batch_values(self):
        state = SimpleNamespace(fluid_model="one_phase", fluid_element="qsvms", tolerance=1e-10,
                                transport_diagnostics=None)
        previous = mock.Mock(return_value=(2.0, 4.0))
        previous.sample_nodes = mock.Mock(return_value=[[2.0, 4.0, 0.0]])
        predicted = mock.Mock(return_value=(4.0, 8.0))
        predicted.sample_nodes = mock.Mock(return_value=[[4.0, 8.0, 0.0]])
        state.make_level_set_velocity_sampler = lambda: previous
        state._interface_velocity_extension = lambda sampler: predicted
        received = []
        def prepare(time, convection_velocity_sampler):
            received.append(convection_velocity_sampler(0.0, 0.0, 0))
            received.append(convection_velocity_sampler.sample_nodes(object(), state.tolerance))
            return None, {}
        state.prepare_solution_step = prepare
        state.solve_solution_step = lambda linear_solver, settings, callback: 0.0
        with mock.patch("KratosMultiphysics.FluidDynamicsApplication.one_phase_convection_predictor.calculate_predictor",
                        return_value=(object(), {})):
            stepper = TwoFluidInterfaceTimeCoupling(state, "convection_predictor",
                                                     convection_predictor_transport="predicted")
            stepper.advance(0.1, object(), object())
        self.assertEqual(received, [(4.0, 8.0), [[4.0, 8.0, 0.0]]])
        previous.assert_not_called()
        previous.sample_nodes.assert_not_called()
        self.assertEqual(stepper.diagnostics["convection_predictor_transport"], "predicted")

    def test_predicted_transport_checkpoint_mode(self):
        lifecycle = make_lifecycle()
        TwoFluidInterfaceTimeCoupling(lifecycle, "convection_predictor", convection_predictor_transport="predicted")
        state = lifecycle.export_lifecycle_state()
        self.assertEqual(state["convection_predictor_transport"], "predicted")
        restored = make_lifecycle()
        restored.restore_lifecycle_state(state)
        with self.assertRaisesRegex(ValueError, "checkpoint"):
            TwoFluidInterfaceTimeCoupling(restored, "convection_predictor")
        TwoFluidInterfaceTimeCoupling(restored, "convection_predictor", convection_predictor_transport="predicted")
        old_state = dict(state)
        old_state.pop("convection_predictor_transport")
        old = make_lifecycle()
        old.restore_lifecycle_state(old_state)
        with self.assertRaisesRegex(ValueError, "checkpoint"):
            TwoFluidInterfaceTimeCoupling(old, "convection_predictor", convection_predictor_transport="predicted")
        TwoFluidInterfaceTimeCoupling(old, "convection_predictor")

    def test_midpoint_is_sent_to_transport_once(self):
        node = SimpleNamespace(X=0.0, Y=0.0, GetSolutionStepValue=lambda variable: -1.0)
        state = SimpleNamespace(fluid_model="one_phase", fluid_element="qsvms", tolerance=1e-10,
                                transport=SimpleNamespace(part=SimpleNamespace(Nodes=[node])),
                                transport_diagnostics=None)
        state._interface_velocity_extension = lambda sampler: sampler
        state.make_level_set_velocity_sampler = lambda: (lambda x, y, phase: (2.0, 4.0))
        received = []
        state.prepare_solution_step = lambda time, convection_velocity_sampler: (
            received.append(convection_velocity_sampler(0.0, 0.0, 0)), {})
        state.solve_solution_step = lambda linear_solver, settings, callback: 0.0
        with mock.patch("KratosMultiphysics.FluidDynamicsApplication.one_phase_convection_predictor.calculate_predictor",
                        return_value=(lambda x, y, phase: (4.0, 8.0), {})):
            stepper = TwoFluidInterfaceTimeCoupling(state, "convection_predictor")
            stepper.advance(0.1, object(), object())
        self.assertEqual(received, [(3.0, 6.0)])

    def test_midpoint_batch_is_averaged_once(self):
        state = SimpleNamespace(fluid_model="one_phase", fluid_element="qsvms", tolerance=1e-10,
                                transport_diagnostics=None)
        previous = mock.Mock(return_value=(2.0, 4.0))
        previous.sample_nodes = mock.Mock(return_value=[[2.0, 4.0, 0.0]])
        predicted = mock.Mock(return_value=(4.0, 8.0))
        predicted.sample_nodes = mock.Mock(return_value=[[4.0, 8.0, 0.0]])
        state.make_level_set_velocity_sampler = lambda: previous
        state._interface_velocity_extension = lambda sampler: predicted
        received = []
        state.prepare_solution_step = lambda time, convection_velocity_sampler: (
            received.append(convection_velocity_sampler.sample_nodes(object(), state.tolerance)), {})
        state.solve_solution_step = lambda linear_solver, settings, callback: 0.0
        with mock.patch("KratosMultiphysics.FluidDynamicsApplication.one_phase_convection_predictor.calculate_predictor",
                        return_value=(object(), {})):
            TwoFluidInterfaceTimeCoupling(state, "convection_predictor").advance(0.1, object(), object())
        self.assertEqual(received, [[[3.0, 6.0, 0.0]]])

    def test_constant_field_and_state_isolation(self):
        lifecycle = make_lifecycle()
        for node in lifecycle.water.Nodes:
            node.Free(KM.VELOCITY_X)
            node.Free(KM.VELOCITY_Y)
            for slot in range(3):
                node.SetSolutionStepValue(KM.VELOCITY, slot, [0.2, 0.0, 0.0])
        lifecycle._capture(0.0)
        before = copy.deepcopy(lifecycle.export_lifecycle_state())
        velocities = [tuple(node.GetSolutionStepValue(KM.VELOCITY)) for node in lifecycle.water.Nodes]
        sampler, report = calculate_predictor(lifecycle, 0.1, predictor_settings())
        self.assertVectorAlmostEqual(sampler(0.5, 0.25, 0)[:2], [0.2, 0.0], places=7)
        self.assertEqual(lifecycle.export_lifecycle_state(), before)
        self.assertEqual(velocities, [tuple(node.GetSolutionStepValue(KM.VELOCITY)) for node in lifecycle.water.Nodes])
        self.assertGreater(report["predictor_conditions"], 0)

    def test_cut_parent_fluid_and_predictor_quadrature(self):
        from KratosMultiphysics.FluidDynamicsApplication.one_phase_gap_geometry import build_fixed_solid_geometry
        for enabled in (False, True):
            lifecycle = make_lifecycle(height=.6875)
            lifecycle._remove_generated()
            (lifecycle.computing, lifecycle.phases, _, lifecycle._general_overlay,
             lifecycle._general_ownership) = build_fixed_solid_geometry(
                lifecycle.water, lifecycle.transport.part, [], [[(0., .6875), (1., .6875)]],
                lifecycle.root.GetProperties()[10], "CutTestCoupling", "CutTestComputing", 1e-10,
                allow_partially_filled_parents=enabled)
            lifecycle._accepted_contour = (((0., .6875), (1., .6875)),)
            for node in lifecycle.water.Nodes:
                node.Free(KM.VELOCITY_X)
                node.Free(KM.VELOCITY_Y)
                for slot in range(3):
                    node.SetSolutionStepValue(KM.VELOCITY, slot, [0.2, 0., 0.])
            lifecycle._capture(0.)
            def points(part):
                return sorted((round(p[0], 12), round(p[1], 12), round(w, 12))
                              for _, p, w in KM.FemMultipatchUtilities.GetGaussPointsWithWeights(part))
            fluid_points = points(lifecycle.computing)
            strategy_factory = KM.ResidualBasedNewtonRaphsonStrategy
            captured = []
            def factory(part, *args):
                captured.extend(points(part))
                return strategy_factory(part, *args)
            with mock.patch.object(KM, "ResidualBasedNewtonRaphsonStrategy", side_effect=factory):
                sampler, _ = calculate_predictor(lifecycle, .1, predictor_settings())
            self.assertEqual(fluid_points, captured)
            self.assertVectorAlmostEqual(sampler(.5, .5, 0)[:2], [.2, 0.], places=7)

    def test_bdf2_uses_previous_accepted_acceleration(self):
        lifecycle = make_lifecycle()
        for node in lifecycle.water.Nodes:
            node.Free(KM.VELOCITY_X)
            node.Free(KM.VELOCITY_Y)
            node.SetSolutionStepValue(KM.VELOCITY, 0, [1.0, 0.0, 0.0])
            node.SetSolutionStepValue(KM.VELOCITY, 1, [0.9, 0.0, 0.0])
        lifecycle._step = 1
        sampler, _ = calculate_predictor(lifecycle, 0.2, predictor_settings())
        self.assertAlmostEqual(sampler(0.5, 0.25, 0)[0], 1.1, places=7)

    def test_normal_and_harmonic_extensions_accept_fractional_field(self):
        for extension_strategy in ("water_normal_extension", "water_harmonic_extension"):
            lifecycle = make_lifecycle()
            lifecycle.level_set_velocity_strategy = extension_strategy
            sampler, _ = calculate_predictor(lifecycle, 0.1, predictor_settings())
            extension = lifecycle._interface_velocity_extension(sampler)
            self.assertVectorAlmostEqual(extension(0.5, 0.75, 1), [0.0, 0.0], places=7)

    def test_rejects_unsupported_and_preserves_mode_on_restart(self):
        with self.assertRaisesRegex(ValueError, "one_phase and qsvms"):
            TwoFluidInterfaceTimeCoupling(make_lifecycle("two_phase"), "convection_predictor")
        with self.assertRaisesRegex(ValueError, "one_phase and qsvms"):
            TwoFluidInterfaceTimeCoupling(SimpleNamespace(fluid_model="one_phase", fluid_element="dvms"),
                                          "convection_predictor")
        lifecycle = make_lifecycle()
        TwoFluidInterfaceTimeCoupling(lifecycle, "convection_predictor")
        restored = make_lifecycle()
        restored.restore_lifecycle_state(lifecycle.export_lifecycle_state())
        with self.assertRaisesRegex(ValueError, "checkpoint"):
            TwoFluidInterfaceTimeCoupling(restored, "staggered")


if __name__ == "__main__":
    KratosUnittest.main()
