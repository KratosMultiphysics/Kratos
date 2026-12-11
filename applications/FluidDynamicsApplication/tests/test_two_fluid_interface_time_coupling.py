"""Orchestration tests using isolated stand-ins; no fluid solve is performed."""
import copy
from types import SimpleNamespace
from unittest import mock

import KratosMultiphysics as KM
import KratosMultiphysics.KratosUnittest as KratosUnittest
import KratosMultiphysics.FluidDynamicsApplication.two_fluid_interface_time_coupling as coupling
from KratosMultiphysics.FluidDynamicsApplication.two_fluid_moving_gap_lifecycle import TwoFluidMovingGapLifecycle


class _Settings:
    def WriteJsonString(self):
        return '{}'


class _Lifecycle:
    def __init__(self, height=0.5, velocity=0.0):
        self.height = height
        self.velocity = velocity
        self.transport = SimpleNamespace(part=self)
        self.tolerance = 1e-10
        self.time = 0.0
        self.history = [velocity, velocity, velocity]
        self.solved_velocity = velocity
        self.prepare_from = []
        self.solve_histories = []
        self._transport_diagnostics = None
        self._diagnostic_cumulative = {"steps": 0}
        self.level_set_velocity_strategy = "phase_specific"
        self.level_set_velocity_diagnostics = {"strategy": "phase_specific"}

    @property
    def transport_diagnostics(self):
        return copy.deepcopy(self._transport_diagnostics)

    def prepare_solution_step(self, time, *, convection_velocity_sampler=None):
        self.prepare_from.append(self.height)
        velocity = (self.velocity if convection_velocity_sampler is None else
                    convection_velocity_sampler(0.0, 0.0, 0)[1])
        self.height += (time - self.time) * velocity
        self.time = time
        self._diagnostic_cumulative["steps"] += 1
        self._transport_diagnostics = {"steps": self._diagnostic_cumulative["steps"]}
        return None, {"history": tuple(self.history)}

    def solve_solution_step(self, linear_solver, settings, before_solve=None):
        self.solve_histories.append(tuple(self.history))
        if before_solve:
            before_solve(None, self.time)
        self.history = [self.velocity, *self.history[:2]]
        self.velocity = self.solved_velocity
        return 0.0

    def prepare_fixed_geometry_predictor(self, time):
        self.prepare_from.append(self.height)
        self.time = time
        return None, {"history": tuple(self.history)}


class TestTwoFluidInterfaceTimeCoupling(KratosUnittest.TestCase):
    def setUp(self):
        self.accepted = _Lifecycle()
        self.predictors = []
        self.patches = [
            mock.patch.object(coupling, "_validate_predictor"),
            mock.patch.object(coupling, "_contour",
                              side_effect=lambda lifecycle: [(0.0, lifecycle.height), (1.0, lifecycle.height)]),
            mock.patch.object(coupling, "_sample_nodes",
                              side_effect=lambda lifecycle: {(0.0, 0.0): (0.0, lifecycle.velocity)}),
            mock.patch.object(coupling, "_areas",
                              side_effect=lambda lifecycle: {"water": lifecycle.height, "air": 1 - lifecycle.height}),
        ]
        for patch in self.patches:
            patch.start()
            self.addCleanup(patch.stop)

    def factory(self, accepted):
        predictor = copy.deepcopy(accepted)
        self.predictors.append(predictor)
        return coupling.PredictorContext(predictor, object(), _Settings())

    def test_staggered_does_not_create_predictor(self):
        stepper = coupling.TwoFluidInterfaceTimeCoupling(self.accepted)
        stepper.advance(0.1, object(), object())
        self.assertEqual(len(self.predictors), 0)
        self.assertEqual(stepper.diagnostics["fluid_solves"], 1)
        self.assertEqual(self.accepted.prepare_from, [0.5])

    def test_one_phase_predicted_velocity_preserves_accepted_state(self):
        accepted = _Lifecycle(velocity=0.2)
        accepted.fluid_model = "one_phase"
        accepted.level_set_velocity_strategy = "water_normal_extension"
        accepted.history = [4.0, 3.0, 2.0]

        def factory(current):
            context = self.factory(current)
            context.lifecycle.solved_velocity = 0.6
            return context

        stepper = coupling.TwoFluidInterfaceTimeCoupling(accepted, "predicted_velocity", factory)
        stepper.advance(0.1, object(), _Settings())
        self.assertEqual(accepted.solve_histories, [(4.0, 3.0, 2.0)])
        self.assertEqual(self.predictors[-1].solve_histories, [(4.0, 3.0, 2.0)])
        self.assertAlmostEqual(self.predictors[-1].height, 0.5)
        self.assertAlmostEqual(accepted.height, 0.56)
        self.assertEqual(stepper.diagnostics["level_set_velocity_strategy"], "water_normal_extension")
        self.assertEqual(stepper.diagnostics["transport_velocity_strategy"], "predicted_velocity")

    def test_zero_and_uniform_velocity(self):
        for velocity in (0.0, 0.2):
            accepted = _Lifecycle(velocity=velocity)
            stepper = coupling.TwoFluidInterfaceTimeCoupling(accepted, "predictor_corrector", self.factory)
            stepper.advance(0.1, object(), _Settings())
            expected = 0.5 + velocity * 0.1
            self.assertAlmostEqual(accepted.height, expected)
            self.assertAlmostEqual(self.predictors[-1].height, expected)
            self.assertAlmostEqual(stepper.diagnostics["interface_displacement"][0]["corrected_minus_predicted"], 0.0)
            self.assertEqual(stepper.diagnostics["fluid_solves"], 2)

    def test_predictor_does_not_change_accepted_history_or_start_position(self):
        self.accepted.velocity = 0.2
        self.accepted.history = [4.0, 3.0, 2.0]
        stepper = coupling.TwoFluidInterfaceTimeCoupling(self.accepted, "predictor_corrector", self.factory)
        stepper.advance(0.1, object(), _Settings())
        predictor = self.predictors[-1]
        self.assertIsNot(predictor, self.accepted)
        self.assertEqual(predictor.solve_histories, [(4.0, 3.0, 2.0)])
        self.assertEqual(self.accepted.solve_histories, [(4.0, 3.0, 2.0)])
        self.assertEqual(self.accepted.prepare_from, [0.5])
        self.assertEqual(self.accepted._diagnostic_cumulative, {"steps": 1})
        self.assertEqual(stepper.diagnostics["predictor_transport"], {"steps": 1})

    def test_feedback_state_is_isolated_for_both_predictor_modes(self):
        class FeedbackLifecycle(_Lifecycle):
            def __init__(self):
                super().__init__(velocity=0.2)
                self.feedback = {"reference": 0.5, "accepted_solves": 0}
            def solve_solution_step(self, linear_solver, settings, before_solve=None):
                result = super().solve_solution_step(linear_solver, settings, before_solve)
                self.feedback["accepted_solves"] += 1
                return result

        for mode in ("predictor_corrector", "predicted_velocity"):
            with self.subTest(mode=mode):
                accepted = FeedbackLifecycle()
                stepper = coupling.TwoFluidInterfaceTimeCoupling(accepted, mode, self.factory)
                stepper.advance(0.1, object(), _Settings())
                predictor = self.predictors[-1]
                self.assertEqual(accepted.feedback, {"reference": 0.5, "accepted_solves": 1})
                predictor.feedback["reference"] = 9.0
                self.assertEqual(accepted.feedback["reference"], 0.5)
                stepper.advance(0.2, object(), _Settings())
                self.assertEqual(accepted.feedback["accepted_solves"], 2)
                self.assertEqual(self.predictors[-1].feedback["accepted_solves"], 2)

    def test_midpoint_corrector_starts_at_previous_interface(self):
        self.accepted.velocity = 0.2

        def factory(accepted):
            context = self.factory(accepted)
            context.lifecycle.solved_velocity = 0.6
            return context

        stepper = coupling.TwoFluidInterfaceTimeCoupling(self.accepted, "predictor_corrector", factory)
        stepper.advance(0.1, object(), _Settings())
        self.assertAlmostEqual(self.predictors[-1].height, 0.52)
        self.assertAlmostEqual(self.accepted.height, 0.54)
        self.assertEqual(self.accepted.prepare_from, [0.5])
        self.assertAlmostEqual(stepper.diagnostics["max_midpoint_velocity_change"], 0.2)
        self.assertAlmostEqual(stepper.diagnostics["interface_displacement"][0]["corrected_minus_predicted"], 0.02)

    def test_predicted_velocity_uses_selected_sample_and_preserves_history(self):
        for strategy, offset in (("phase_specific", 0.0), ("density_weighted", 0.1), ("water_sided", 0.2),
                                 ("water_harmonic_extension", 0.3)):
            with self.subTest(strategy=strategy):
                accepted = _Lifecycle(velocity=0.2)
                accepted.history = [4.0, 3.0, 2.0]
                accepted.level_set_velocity_strategy = strategy
                def factory(original):
                    context = self.factory(original)
                    context.lifecycle.solved_velocity = 0.6
                    return context
                def selected_sample(lifecycle):
                    return {(0.0, 0.0): (0.0, lifecycle.velocity + offset)}
                with mock.patch.object(coupling, "_sample_nodes", side_effect=selected_sample):
                    stepper = coupling.TwoFluidInterfaceTimeCoupling(accepted, "predicted_velocity", factory)
                    stepper.advance(0.1, object(), _Settings(), energy_diagnostics=lambda state: state.height)
                predictor = self.predictors[-1]
                self.assertAlmostEqual(predictor.height, 0.52)
                self.assertAlmostEqual(accepted.height, 0.5 + 0.1 * (0.6 + offset))
                self.assertEqual(accepted.prepare_from, [0.5])
                self.assertEqual(predictor.solve_histories, [(4.0, 3.0, 2.0)])
                self.assertEqual(accepted.solve_histories, [(4.0, 3.0, 2.0)])
                self.assertEqual(accepted._diagnostic_cumulative, {"steps": 1})
                self.assertEqual(stepper.diagnostics["fluid_solves"], 2)
                self.assertAlmostEqual(stepper.diagnostics["accepted_energy"], accepted.height)
                self.assertAlmostEqual(stepper.diagnostics["max_transport_velocity_change"], 0.4)
                self.assertAlmostEqual(stepper.diagnostics["max_midpoint_velocity_change"], 0.2)

    def test_predicted_velocity_predictor_failure_does_not_prepare_accepted(self):
        def factory(accepted):
            context = self.factory(accepted)
            context.lifecycle.solve_solution_step = mock.Mock(side_effect=RuntimeError("predictor failed"))
            return context
        stepper = coupling.TwoFluidInterfaceTimeCoupling(self.accepted, "predicted_velocity", factory)
        with self.assertRaisesRegex(RuntimeError, "predictor failed"):
            stepper.advance(0.1, object(), _Settings())
        self.assertEqual(self.accepted.prepare_from, [])
        self.assertEqual(self.accepted.history, [0.0, 0.0, 0.0])
        self.assertEqual(self.accepted._diagnostic_cumulative, {"steps": 0})

    def test_predicted_velocity_requires_independent_predictor(self):
        with self.assertRaisesRegex(ValueError, "independent predictor"):
            coupling.TwoFluidInterfaceTimeCoupling(self.accepted, "predicted_velocity")

    def test_predicted_velocity_uniform_and_restart(self):
        self.accepted.velocity = 0.2
        self.accepted.solved_velocity = 0.2
        stepper = coupling.TwoFluidInterfaceTimeCoupling(self.accepted, "predicted_velocity", self.factory)
        stepper.advance(0.1, object(), _Settings())
        self.assertAlmostEqual(self.accepted.height, 0.52)
        self.assertAlmostEqual(stepper.diagnostics["max_transport_velocity_change"], 0.0)
        restarted = copy.deepcopy(self.accepted)
        restart_stepper = coupling.TwoFluidInterfaceTimeCoupling(restarted, "predicted_velocity", self.factory)
        stepper.advance(0.2, object(), _Settings())
        restart_stepper.advance(0.2, object(), _Settings())
        self.assertAlmostEqual(self.accepted.height, restarted.height)
        self.assertEqual(self.accepted.history, restarted.history)
        self.assertEqual(stepper.diagnostics["corrected_areas"], restart_stepper.diagnostics["corrected_areas"])

    def test_failed_predictor_leaves_accepted_unprepared(self):
        closed = []

        def factory(accepted):
            context = self.factory(accepted)
            context.close = lambda: closed.append(True)
            context.lifecycle.solve_solution_step = mock.Mock(side_effect=RuntimeError("predictor failed"))
            return context

        stepper = coupling.TwoFluidInterfaceTimeCoupling(self.accepted, "predictor_corrector", factory)
        with self.assertRaisesRegex(RuntimeError, "predictor failed"):
            stepper.advance(0.1, object(), _Settings())
        self.assertEqual(self.accepted.prepare_from, [])
        self.assertEqual(self.accepted.time, 0.0)
        self.assertEqual(self.accepted._diagnostic_cumulative, {"steps": 0})
        self.assertEqual(closed, [True])

    def test_restart_matches_uninterrupted_orchestration(self):
        self.accepted.velocity = 0.2
        stepper = coupling.TwoFluidInterfaceTimeCoupling(self.accepted, "predictor_corrector", self.factory)
        stepper.advance(0.1, object(), _Settings())
        restarted = copy.deepcopy(self.accepted)
        restart_stepper = coupling.TwoFluidInterfaceTimeCoupling(restarted, "predictor_corrector", self.factory)
        stepper.advance(0.2, object(), _Settings())
        restart_stepper.advance(0.2, object(), _Settings())
        self.assertAlmostEqual(self.accepted.height, restarted.height)
        self.assertEqual(self.accepted.history, restarted.history)
        self.assertEqual(stepper.diagnostics["corrected_areas"], restart_stepper.diagnostics["corrected_areas"])

class TestPhaseSampling(KratosUnittest.TestCase):
    def test_lifecycle_checkpoint_restores_bdf_history_metadata(self):
        def lifecycle(step):
            instance = TwoFluidMovingGapLifecycle.__new__(TwoFluidMovingGapLifecycle)
            model = KM.Model()
            instance.model = model
            instance.root = model.CreateModelPart("Fluid")
            instance.dt, instance._last_time, instance._step = 0.1, 0.5, step
            instance.history_transfer_strategy = "phase_specific_extension"
            instance.level_set_velocity_strategy = "phase_specific"
            instance._failed = instance._pending = False
            instance.histories = [SimpleNamespace(slots=[(0.5, [(i,)]), None, None], _indices={},
                                                  general_geometry_slots=[None, None, None])
                                  for i in range(2)]
            instance._valid_velocity_history = [[{i}, set(), set()] for i in range(2)]
            instance._diagnostic_cumulative = None
            instance._transport_diagnostics = None
            instance.mass_source = True
            instance._mass_source_diagnostics = {"mass_source_reference_water_area": 0.53,
                                                 "mass_source_water_rate": -0.2}
            instance._mass_source_tank_area = 1.0
            instance._pending_mass_source = None
            return instance

        accepted, restored = lifecycle(2), lifecycle(0)
        accepted.histories[0].slots[1] = (0.4, [(10,)])
        accepted._valid_velocity_history[0][1] = {10}
        state = accepted.export_lifecycle_state()
        restored.restore_lifecycle_state(state)
        self.assertEqual(restored._step, 2)
        self.assertEqual(restored.histories[0].slots[1], (0.4, [(10,)]))
        self.assertEqual(restored._valid_velocity_history[0][1], {10})
        self.assertVectorAlmostEqual(restored.root.ProcessInfo[KM.BDF_COEFFICIENTS], [15.0, -20.0, 5.0])
        state["valid_velocity_history"][0][1].add(99)
        self.assertEqual(restored._valid_velocity_history[0][1], {10})
        state["mass_source_diagnostics"]["mass_source_water_rate"] = 100.0
        self.assertEqual(restored.mass_source_diagnostics["mass_source_water_rate"], -0.2)
        self.assertEqual(accepted.mass_source_diagnostics["mass_source_water_rate"], -0.2)
        first_step, first_restore = lifecycle(1), lifecycle(0)
        first_restore.restore_lifecycle_state(first_step.export_lifecycle_state())
        self.assertVectorAlmostEqual(first_restore.root.ProcessInfo[KM.BDF_COEFFICIENTS], [10.0, -10.0, 0.0])

    def test_shared_model_is_rejected(self):
        accepted = SimpleNamespace(model=object(), root=object(), transport=object())
        with self.assertRaisesRegex(ValueError, "independent"):
            coupling._validate_predictor(accepted, accepted, object(), object())

    def test_phase_selection_uses_each_configuration(self):
        class Node:
            X, Y = 0.25, 0.5

            def __init__(self, distance):
                self.distance = distance

            def GetSolutionStepValue(self, variable):
                return self.distance

        def lifecycle(distance):
            return SimpleNamespace(make_level_set_velocity_sampler=lambda: lambda x, y, phase: (float(phase), 0.0, 0.0), tolerance=1e-10,
                                   transport=SimpleNamespace(part=SimpleNamespace(Nodes=[Node(distance)])))

        previous = coupling._sample_nodes(lifecycle(-0.1))
        predicted = coupling._sample_nodes(lifecycle(0.1))
        interface = coupling._sample_nodes(lifecycle(0.0))
        self.assertEqual(previous[(0.25, 0.5)], (0.0, 0.0))
        self.assertEqual(predicted[(0.25, 0.5)], (1.0, 0.0))
        self.assertEqual(interface[(0.25, 0.5)], (0.5, 0.0))

    def test_predictor_checkpoint_validation_on_independent_models(self):
        def create_lifecycle():
            model = KM.Model()
            root = model.CreateModelPart("Fluid")
            root.AddNodalSolutionStepVariable(KM.VELOCITY)
            root.AddNodalSolutionStepVariable(KM.PRESSURE)
            root.SetBufferSize(3)
            root.ProcessInfo[KM.TIME] = 1.0
            root.ProcessInfo[KM.DELTA_TIME] = 0.1
            root.ProcessInfo[KM.BDF_COEFFICIENTS] = KM.Vector([15.0, -20.0, 5.0])
            parts = [root.CreateSubModelPart(name) for name in ("Water", "Air")]
            for i, part in enumerate(parts):
                node = part.CreateNewNode(i + 1, 0.0, float(i), 0.0)
                for variable in (KM.VELOCITY_X, KM.VELOCITY_Y, KM.PRESSURE):
                    node.AddDof(variable)
                for step in range(3):
                    node.SetSolutionStepValue(KM.VELOCITY, step, [i, step, 0.0])
                    node.SetSolutionStepValue(KM.PRESSURE, step, float(step))
            level = model.CreateModelPart("LevelSet")
            level.AddNodalSolutionStepVariable(KM.VELOCITY)
            level.AddNodalSolutionStepVariable(KM.DISTANCE)
            level.SetBufferSize(3)
            level.ProcessInfo[KM.TIME] = 1.0
            level.ProcessInfo[KM.DELTA_TIME] = 0.1
            level.CreateNewNode(1, 0.0, 0.5, 0.0)
            return SimpleNamespace(model=model, root=root, water=parts[0], air=parts[1],
                                   phases=parts, transport=SimpleNamespace(part=level),
                                   _diagnostic_settings=None, export_lifecycle_state=lambda: {"step": 2})

        accepted, predictor = create_lifecycle(), create_lifecycle()
        coupling._validate_predictor(accepted, predictor, object(), object())
        predictor.water.GetNode(1).SetSolutionStepValue(KM.PRESSURE, 1, 42.0)
        with self.assertRaisesRegex(ValueError, "nodal histories"):
            coupling._validate_predictor(accepted, predictor, object(), object())


if __name__ == "__main__":
    KratosUnittest.main()
