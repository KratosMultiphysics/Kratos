"""Explicit alpha acceptance, probe immutability and no-fallback rollback."""
import json

import numpy as np
import KratosMultiphysics as KM
import KratosMultiphysics.IgaApplication as IGA
import KratosMultiphysics.KratosUnittest as KratosUnittest
from KratosMultiphysics.IgaApplication.timoshenko_beam_step_controller import TimoshenkoBeamStepController
from benchmark8b_vo_rollup_incremental import build_problem, advance, committed_states, M_SINGLE

METRICS = {}


def line_search_controller(part, max_probes=30, max_iteration=200):
    strategy = IGA.TimoshenkoBeamNewtonRaphsonStrategy(part, KM.SkylineLUFactorizationSolver(),
        KM.Parameters(json.dumps({"relative_tolerance": 1e-10, "absolute_tolerance": 1e-8,
                                 "max_iteration": max_iteration, "compute_reactions": True,
                                 "line_search": {"enabled": True, "max_probes": max_probes}})))
    return TimoshenkoBeamStepController(strategy)


class TestTimoshenkoLineSearch(KratosUnittest.TestCase):
    def test_accepted_line_search_step_after_physical_rotation_exceeds_pi(self):
        model, part, curve, newton = build_problem()
        advance(part, newton, np.arange(1, 41) / 50.0)
        controller = line_search_controller(part)
        result = advance(part, controller, [0.802])[-1]
        self.assertGreater(result["omega"], np.pi)
        probes = np.array(controller.strategy.GetLineSearchHistory())
        self.assertTrue(np.all(probes[:, 8:11] == 0.0))
        self.assertTrue(np.array(controller.strategy.GetIterationHistory())[-1, 11])
        METRICS["post_pi_accepted_step"] = result
        METRICS["post_pi_probe_trace"] = probes.tolist()

    def test_rejected_probes_are_immutable_and_only_explicit_alpha_is_published(self):
        model, part, curve, unused = build_problem()
        controller = line_search_controller(part)
        advance(part, controller, [0.02])
        probes = np.array(controller.strategy.GetLineSearchHistory())
        self.assertTrue(np.any(probes[:, 6] == 0.0))
        self.assertTrue(np.all(probes[:, 8:11] == 0.0))
        trace = np.array(controller.strategy.GetIterationHistory())
        for iteration in np.unique(probes[:, 0]):
            group = probes[probes[:, 0] == iteration]
            self.assertEqual(np.sum(group[:, 6]), 1.0)
            self.assertEqual(group[-1, 6], 1.0)
            self.assertTrue(np.all(group[:, 7] == group[0, 7]))
            self.assertLessEqual(group[-1, 4]**2, group[-1, 5])
            rebuilt = trace[(trace[:, 0] == iteration) & (trace[:, 12] == 1)][0]
            self.assertEqual(rebuilt[1], group[-1, 2])
            self.assertEqual(rebuilt[8], group[-1, 7] + 1)
        self.assertTrue(trace[-1, 11])
        METRICS["accepted_trial_trace"] = probes.tolist()

    def test_probe_exhaustion_does_not_accept_last_alpha_and_retry_restores_state(self):
        model, part, curve, unused = build_problem()
        before = committed_states(part)
        limited = line_search_controller(part, max_probes=1)
        part.GetCondition(1).SetValue(KM.MOMENT, [0.0, 0.0, 0.02 * M_SINGLE])
        self.assertFalse(limited.solve_step())
        probes = np.array(limited.strategy.GetLineSearchHistory())
        self.assertEqual(probes.shape[0], 1)
        self.assertEqual(probes[0, 6], 0.0)
        np.testing.assert_array_equal(committed_states(part), before)
        for node in part.Nodes:
            np.testing.assert_array_equal(node.GetSolutionStepValue(KM.DISPLACEMENT), np.zeros(3))
            np.testing.assert_array_equal(node.GetSolutionStepValue(KM.ROTATION), np.zeros(3))
        controller = line_search_controller(part)
        self.assertTrue(controller.solve_step())
        reference = build_problem()
        advance(reference[1], line_search_controller(reference[1]), [0.02])
        np.testing.assert_array_equal(committed_states(part), committed_states(reference[1]))
        METRICS["exhausted_probe_trace"] = probes.tolist()


if __name__ == "__main__":
    KratosUnittest.main()
