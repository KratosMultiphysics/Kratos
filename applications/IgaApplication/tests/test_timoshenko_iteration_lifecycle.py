"""Guards that make the Newton chart, reference residual and commit order explicit."""
import json

import numpy as np
import KratosMultiphysics as KM
import KratosMultiphysics.IgaApplication as IGA
import KratosMultiphysics.KratosUnittest as KratosUnittest
from KratosMultiphysics.IgaApplication.timoshenko_beam_step_controller import TimoshenkoBeamStepController
from test_isogeometric_timoshenko_beam import create_beam, DOFS
from test_timoshenko_beam_rotation_update import FaultController
from benchmark8b_vo_rollup_incremental import build_problem, committed_states, check_so3

METRICS = {}


def independent_rhs(part):
    result = np.zeros(6 * part.NumberOfNodes())
    for entity in list(part.Elements) + list(part.Conditions):
        local = KM.Vector()
        entity.CalculateRightHandSide(local, part.ProcessInfo)
        result[np.array(entity.EquationIdVector(part.ProcessInfo), dtype=int)] += np.array(local)
    return result


def prescribed_problem():
    model, part, curve, nodes, properties = create_beam(spans=8)
    for variable in DOFS:
        nodes[0].Fix(variable)
    nodes[len(nodes) - 1].Fix(KM.ROTATION_Z)
    strategy = IGA.TimoshenkoBeamNewtonRaphsonStrategy(part, KM.SkylineLUFactorizationSolver(), KM.Parameters('''{
        "relative_tolerance": 1e-10, "absolute_tolerance": 1e-8,
        "max_iteration": 50, "planar_rotation_axis": 2, "move_mesh": true
    }'''))
    strategy.Initialize()
    return model, part, curve, nodes, strategy


class ObserveReference(TimoshenkoBeamStepController):
    def _solve_solution_step(self):
        self.test.assertEqual(self.strategy.GetCriterionInitializationCount(), 0)
        free = [n.GetDof(v).EquationId for n in self.model_part.Nodes for v in DOFS if not n.IsFixed(v)]
        expected = np.linalg.norm(independent_rhs(self.model_part)[free])
        self.test.assertGreater(expected, 1.0)
        for node in self.model_part.Nodes:
            np.testing.assert_array_equal(node.GetSolutionStepValue(KM.ROTATION), np.zeros(3))
            np.testing.assert_allclose([node.X, node.Y, node.Z],
                                      np.array([node.X0, node.Y0, node.Z0]) + node.GetSolutionStepValue(KM.DISPLACEMENT),
                                      atol=0, rtol=0)
        result = super()._solve_solution_step()
        self.test.assertEqual(self.strategy.GetCriterionInitializationCount(), 1)
        self.test.assertAlmostEqual(self.strategy.GetInitialResidualNorm(), expected, delta=1e-9)
        self.test.assertEqual(self.strategy.GetBoundaryLiftCount(), 1)
        self.test.assertEqual(self.strategy.GetNonzeroBoundaryLiftCount(), 1)
        METRICS["reference_after_lift_and_prediction"] = float(expected)
        return result


class TestTimoshenkoIterationLifecycle(KratosUnittest.TestCase):
    def test_uncomputed_reactions_are_not_published_as_physical_moments(self):
        model, part, curve, unused = build_problem()
        strategy = IGA.TimoshenkoBeamNewtonRaphsonStrategy(
            part, KM.SkylineLUFactorizationSolver(), KM.Parameters('{"compute_reactions": false}'))
        controller = TimoshenkoBeamStepController(strategy)
        self.assertTrue(controller.solve_step())
        with self.assertRaisesRegex(RuntimeError, "compute_reactions=true"):
            controller.spatial_reaction_moment(part.GetNode(1))

    def test_one_reference_after_lift_prediction_and_move_mesh(self):
        model, part, curve, nodes, strategy = prescribed_problem()
        controller = ObserveReference(strategy)
        controller.test = self

        def apply(_):
            nodes[0].SetSolutionStepValue(KM.DISPLACEMENT_X, 0.01)
            nodes[len(nodes) - 1].SetSolutionStepValue(KM.ROTATION_Z, 0.1)

        self.assertTrue(controller.solve_step(apply))
        trace = np.array(strategy.GetIterationHistory())
        self.assertTrue(np.all(trace[:, 2] == strategy.GetInitialResidualNorm()))
        self.assertTrue(np.all(trace[:, 9] == 0.0))
        self.assertTrue(np.all(trace[:, 10] == 1.0))
        self.assertEqual(nodes[0].GetSolutionStepValue(KM.DISPLACEMENT_X), 0.01)
        check_so3(part)

    def test_failed_prescribed_lift_retry_matches_single_application(self):
        model, part, curve, nodes, strategy = prescribed_problem()
        before = committed_states(part)
        apply = lambda _: nodes[len(nodes) - 1].SetSolutionStepValue(KM.ROTATION_Z, 0.1)
        failed = FaultController(strategy, "false")
        self.assertFalse(failed.solve_step(apply))
        np.testing.assert_array_equal(committed_states(part), before)
        self.assertEqual(nodes[len(nodes) - 1].GetSolutionStepValue(KM.ROTATION_Z), 0.0)
        self.assertTrue(TimoshenkoBeamStepController(strategy).solve_step(apply))
        self.assertEqual(strategy.GetNonzeroBoundaryLiftCount(), 1)
        reference = prescribed_problem()
        tip = reference[3][len(reference[3]) - 1]
        self.assertTrue(TimoshenkoBeamStepController(reference[4]).solve_step(
            lambda _: tip.SetSolutionStepValue(KM.ROTATION_Z, 0.1)))
        np.testing.assert_array_equal(committed_states(part), committed_states(reference[1]))
        for left, right in zip(part.Nodes, reference[1].Nodes):
            np.testing.assert_array_equal(left.GetSolutionStepValue(KM.DISPLACEMENT),
                                          right.GetSolutionStepValue(KM.DISPLACEMENT))

    def test_stiffness_reuse_and_uncontrolled_lifecycle_are_rejected(self):
        model, part, curve, controller = build_problem()
        for option, value in (("rebuild_level", 1), ("use_old_stiffness_in_first_iteration", True),
                              ("keep_system_constant_during_iterations", True)):
            with self.assertRaisesRegex(RuntimeError, "fresh tangent"):
                IGA.TimoshenkoBeamNewtonRaphsonStrategy(
                    part, KM.SkylineLUFactorizationSolver(), KM.Parameters(json.dumps({option: value})))
        for method in (controller.strategy.InitializeSolutionStep, controller.strategy.Predict,
                       controller.strategy.SolveSolutionStep, controller.strategy.FinalizeSolutionStep,
                       controller.strategy.CommitSolutionStep, controller.strategy.Solve):
            with self.assertRaisesRegex(RuntimeError, "TimoshenkoBeamStepController"):
                method()
        controller.strategy.SetRebuildLevel(1)
        with self.assertRaisesRegex(RuntimeError, "fresh tangent"):
            controller.solve_step()
        self.assertFalse(controller.strategy.IsStepActive())

    def test_partial_spatial_rotation_constraints_are_rejected(self):
        model, part, curve, controller = build_problem()
        part.GetNode(part.NumberOfNodes()).Fix(KM.ROTATION_X)
        with self.assertRaisesRegex(RuntimeError, "[Pp]artial"):
            controller.solve_step()
        self.assertFalse(controller.strategy.IsStepActive())

    def test_post_finalization_mutation_rolls_back_accepted_history(self):
        model, part, curve, controller = build_problem()
        before = committed_states(part)

        class MutateAfterFinalize(TimoshenkoBeamStepController):
            def _finalize_solution_step(self):
                super()._finalize_solution_step()
                self.model_part.GetNode(self.model_part.NumberOfNodes()).SetSolutionStepValue(KM.DISPLACEMENT_Y, 0.01)

        with self.assertRaisesRegex(RuntimeError, "equilibrium|changed"):
            MutateAfterFinalize(controller.strategy).solve_step()
        np.testing.assert_array_equal(committed_states(part), before)
        for node in part.Nodes:
            np.testing.assert_array_equal(node.GetSolutionStepValue(KM.DISPLACEMENT), np.zeros(3))
        self.assertTrue(controller.solve_step())


if __name__ == "__main__":
    KratosUnittest.main()
