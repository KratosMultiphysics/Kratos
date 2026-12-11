"""Regression tests for explicitly relaxed moving-gap acceptance."""
from unittest import mock

import KratosMultiphysics as KM
import KratosMultiphysics.KratosUnittest as KratosUnittest
from test_one_phase_moving_gap import assemble_residual, make_lifecycle


class TestRelaxedGapConvergence(KratosUnittest.TestCase):
    def settings(self, enabled):
        return KM.Parameters('''{"relative_tolerance": 1e-10, "absolute_tolerance": 1e-12,
          "maximum_iterations": 50, "maximum_free_dof_residual": 1e-9, "echo_level": 0,
          "relaxed_convergence": {"enabled": %s, "maximum_free_dof_residual": 1e-5,
                                  "maximum_displacement_ratio": 1e-7}}''' % str(enabled).lower())

    def run_candidate(self, enabled, ratio=6.2e-10, iteration=50, force=None):
        lifecycle = make_lifecycle()
        lifecycle._pending = True
        lifecycle._step = 1
        lifecycle._pending_history_transfer_diagnostics = []
        assemble_residual(lifecycle.computing)
        if force is not None:
            for node in lifecycle.water.Nodes:
                node.SetSolutionStepValue(KM.BODY_FORCE, [0., force, 0.])
        strategy = mock.Mock()
        strategy.SolveSolutionStep.return_value = False
        diagnostics = {"nonlinear_iterations": iteration, "displacement_ratio": ratio,
                       "displacement_absolute_norm": 1e-7, "displacement_converged": False,
                       "picard_free_residual": 1.67e-7, "free_residual_converged": False}
        path = "KratosMultiphysics.FluidDynamicsApplication.two_fluid_moving_gap_lifecycle."
        with mock.patch(path+"create_qsvms_picard_strategy", return_value=strategy), \
             mock.patch(path+"qsvms_picard_convergence_diagnostics", return_value=diagnostics):
            value = lifecycle.solve_solution_step(KM.SkylineLUFactorizationSolver(), self.settings(enabled))
        return lifecycle, value, strategy

    def test_strict_failure_is_preserved(self):
        with self.assertRaisesRegex(RuntimeError, "did not converge"):
            self.run_candidate(False)

    def test_accepts_only_with_independent_residual_and_logs(self):
        lifecycle, residual, strategy = self.run_candidate(True)
        self.assertLess(residual, 1e-5)
        self.assertTrue(lifecycle.convergence_diagnostics["relaxed_acceptance"])
        self.assertAlmostEqual(lifecycle.convergence_diagnostics["independent_free_residual"], residual)
        strategy.FinalizeSolutionStep.assert_called_once()

    def test_rejects_bad_ratio_iteration_and_independent_residual(self):
        for ratio, iteration in ((1.1e-7, 50), (float("nan"), 50), (1e-9, 49)):
            with self.assertRaisesRegex(RuntimeError, "did not converge"):
                self.run_candidate(True, ratio, iteration)
        with self.assertRaisesRegex(RuntimeError, "free residual"):
            self.run_candidate(True, force=0.)


if __name__ == "__main__":
    KratosUnittest.main()
