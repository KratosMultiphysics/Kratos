"""Arc continuation, immutable histories, load rollback, paired restart and post-pi work."""
import json
from unittest.mock import patch

import numpy as np
import KratosMultiphysics as KM
import KratosMultiphysics.IgaApplication as IGA
import KratosMultiphysics.KratosUnittest as KratosUnittest
from KratosMultiphysics.IgaApplication.timoshenko_beam_arc_length_controller import TimoshenkoBeamArcLengthController
from benchmark8b_vo_rollup_incremental import build_problem, committed_states, check_so3, snapshot, M_SINGLE
import test_timoshenko_beam_rotation_update as history

METRICS = {}


def make_arc(part, radius=0.02, max_iteration=60, initial=0.0, maximum_radius=None,
             maximum_cutbacks=12, controller_type=TimoshenkoBeamArcLengthController):
    strategy = IGA.TimoshenkoBeamArcLengthStrategy(
        part, KM.SkylineLUFactorizationSolver(),
        KM.Parameters(json.dumps({"relative_tolerance": 1e-10, "absolute_tolerance": 1e-8,
                                 "max_iteration": max_iteration, "compute_reactions": True})),
        KM.Parameters(json.dumps({"length_scale": 10.0, "radius": radius,
                                 "initial_load_factor": initial,
                                 "reference_loads": [{"condition_id": 1, "variable": "MOMENT",
                                                      "value": [0, 0, M_SINGLE]}]})))
    strategy.Initialize()
    return controller_type(strategy, maximum_radius=maximum_radius or radius,
                           maximum_cutbacks=maximum_cutbacks)


def arc_problem(spans=1, **settings):
    model, part, curve, unused = build_problem(spans)
    return model, part, curve, make_arc(part, **settings)


def advance_to(controller, target):
    count = 0
    while controller.strategy.GetLoadFactor() + 1.25 * controller.next_radius < target:
        if not controller.solve_step():
            raise AssertionError("Arc continuation failed: " + controller.strategy.GetFailureReason())
        check_so3(controller.model_part)
        count += 1
        if count > 20000:
            raise AssertionError("Arc path did not approach requested endpoint")
    if not controller.solve_at_load_factor(target):
        raise AssertionError("Explicit nearby endpoint did not converge")
    check_so3(controller.model_part)
    return snapshot(controller.model_part, target)


class FinalizationFault(TimoshenkoBeamArcLengthController):
    def _finalize_solution_step(self):
        super()._finalize_solution_step()
        raise RuntimeError("injected arc finalization exception")


class TestTimoshenkoArcLength(KratosUnittest.TestCase):
    def test_arc_rollup_exceeds_pi_in_equilibrium(self):
        model, part, curve, controller = arc_problem()
        result = advance_to(controller, 0.8)
        self.assertGreater(result["omega"], np.pi)
        self.assertTrue(any(x['mode'] == 'arc' for x in controller.attempts))
        for attempt in controller.attempts:
            if not attempt['accepted']:
                continue
            self.assertTrue(attempt['trace'][-1][11])
            self.assertLess(abs(attempt['arc_trace'][-1][2]), 1e-10)
            self.assertTrue(all(row[9] == 0.0 for row in attempt['trace']))
        METRICS['post_pi_arc_rollup'] = result

    def test_nonconvergence_rolls_back_loads_history_and_retry(self):
        model, part, curve, limited = arc_problem(radius=0.2, max_iteration=1, maximum_cutbacks=0)
        before = committed_states(part).copy()
        self.assertFalse(limited.solve_step())
        np.testing.assert_array_equal(committed_states(part), before)
        self.assertEqual(limited.strategy.GetLoadFactor(), 0.0)
        self.assertEqual(list(part.GetCondition(1).GetValue(KM.MOMENT)), [0, 0, 0])
        for node in part.Nodes:
            np.testing.assert_array_equal(node.GetSolutionStepValue(KM.DISPLACEMENT), [0, 0, 0])
            np.testing.assert_array_equal(node.GetSolutionStepValue(KM.ROTATION), [0, 0, 0])
        retry = make_arc(part)
        self.assertTrue(retry.solve_step())
        check_so3(part)
        METRICS['rollback_retry'] = {'failed_attempts': limited.attempts, 'retry_lambda': retry.strategy.GetLoadFactor()}

    def test_exception_after_finalization_is_atomic(self):
        model, part, curve, controller = arc_problem(controller_type=FinalizationFault)
        before = committed_states(part).copy()
        with self.assertRaisesRegex(RuntimeError, 'injected arc'):
            controller.solve_step()
        np.testing.assert_array_equal(committed_states(part), before)
        self.assertEqual(list(part.GetCondition(1).GetValue(KM.MOMENT)), [0, 0, 0])
        self.assertEqual(controller.strategy.GetLoadFactor(), 0.0)
        check_so3(part)

    def test_serialized_restart_continues_identically(self):
        model, part, curve, controller = arc_problem()
        advance_to(controller, 0.6)
        before = committed_states(part).copy()
        state = json.loads(json.dumps(controller.get_state()))
        serializer = KM.StreamSerializer()
        serializer.Save('Model', model)
        continuous = advance_to(controller, 1.0)
        restarted_model = KM.Model()
        serializer.Load('Model', restarted_model)
        restarted_part = restarted_model.GetModelPart(part.Name)
        np.testing.assert_array_equal(committed_states(restarted_part), before)
        restart = make_arc(restarted_part, initial=0.6)
        restart.set_state(state)
        resumed = advance_to(restart, 1.0)
        errors = {}
        for key in ('tip_coordinates', 'directors', 'curvature', 'strain_energy'):
            errors[key] = float(np.max(np.abs(np.array(continuous[key]) - np.array(resumed[key]))))
            np.testing.assert_allclose(continuous[key], resumed[key], atol=1e-10, rtol=1e-10)
        errors['history'] = float(np.max(np.abs(committed_states(part)-committed_states(restarted_part))))
        self.assertLess(errors['history'], 1e-10)
        METRICS['restart_errors'] = errors

    def test_reused_jet_and_moment_verification_with_arc_prehistory(self):
        saved_metrics = dict(history.METRICS)

        def arc_advance(part, controller, fractions):
            return [advance_to(controller, float(fractions[-1]))]

        try:
            with patch.object(history, 'build_problem', arc_problem), patch.object(history, 'advance', arc_advance):
                case = history.TestTimoshenkoBeamRotationUpdate()
                try:
                    case.test_jet_tangent_and_immutable_line_search_probes_before_after_pi()
                    case.test_dead_spatial_moment_work_tangent_and_reaction_after_pi()
                finally:
                    case.doCleanups()
            for key in ('tangent_relative_error_at_fraction_0.0', 'tangent_relative_error_at_fraction_0.8',
                        'post_pi_moment_work_error', 'post_pi_moment_tangent_error'):
                METRICS['arc_' + key] = history.METRICS[key]
        finally:
            history.METRICS.clear()
            history.METRICS.update(saved_metrics)

    def test_prescribed_nonzero_arc_rotation_is_rejected_and_restored(self):
        model, part, curve, controller = arc_problem()
        before = committed_states(part).copy()
        controller.strategy.BeginStep()
        part.GetNode(1).SetSolutionStepValue(KM.ROTATION_Z, 0.1)
        with self.assertRaisesRegex(RuntimeError, 'nonzero prescribed rotational'):
            controller.strategy.InitializeSolutionStep()
        self.assertFalse(controller.strategy.IsStepActive())
        self.assertEqual(part.GetNode(1).GetSolutionStepValue(KM.ROTATION_Z), 0.0)
        np.testing.assert_array_equal(committed_states(part), before)
        self.assertTrue(controller.solve_step())
        self.assertEqual(part.GetNode(1).GetSolutionStepValue(KM.ROTATION_Z), 0.0)

    def test_controller_checkpoint_and_callback_guards(self):
        model, part, curve, controller = arc_problem()
        with self.assertRaisesRegex(RuntimeError, 'unchecked'):
            controller.strategy.Solve()
        with self.assertRaisesRegex(ValueError, 'callbacks'):
            controller.solve_step(lambda _: None)
        controller.strategy.BeginStep()
        try:
            with self.assertRaisesRegex(RuntimeError, 'accepted step boundary'):
                controller.get_state()
        finally:
            controller.strategy.RollbackStep()
        self.assertTrue(controller.solve_step())
        # Unsupported load channels must not silently enter the reference vector.
        part.GetCondition(1).SetValue(IGA.LINE_LOAD, [0.0, 1.0, 0.0])
        with self.assertRaisesRegex(RuntimeError, 'registered point-load pattern'):
            controller.solve_step()
        part.GetCondition(1).SetValue(IGA.LINE_LOAD, [0.0, 0.0, 0.0])
        with self.assertRaisesRegex(RuntimeError, 'condition type'):
            IGA.TimoshenkoBeamArcLengthStrategy(part, KM.SkylineLUFactorizationSolver(),
                KM.Parameters('{}'), KM.Parameters('{"reference_loads":[{"condition_id":1,"variable":"POINT_LOAD","value":[0,0,1]}]}'))
        state = controller.get_state()
        state['model_fingerprint'] = 'mismatched'
        with self.assertRaisesRegex(ValueError, 'rotation history'):
            controller.set_state(state)


if __name__ == '__main__':
    KratosUnittest.main()
