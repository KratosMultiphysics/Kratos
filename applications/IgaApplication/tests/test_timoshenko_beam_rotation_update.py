"""Rotation history, acceptance, interface and restart verification of compiled C++."""
import math

import numpy as np
import KratosMultiphysics as KM
import KratosMultiphysics.IgaApplication as IGA
import KratosMultiphysics.KratosUnittest as KratosUnittest
from KratosMultiphysics.IgaApplication.timoshenko_beam_step_controller import TimoshenkoBeamStepController
from test_isogeometric_timoshenko_beam import (
    create_beam, static_strategy, assemble, set_values, rotation_matrix, DOFS)
from benchmark8b_vo_rollup_incremental import (
    build_problem, advance, committed_states, check_so3, snapshot, run)

METRICS = {}


def prescribed_transaction(part, values):
    """Use the supported lifecycle for a fully prescribed kinematic test fixture."""
    nodes = list(part.Nodes)
    old_dofs = [(node, v, node.IsFixed(v), node.GetDof(v).EquationId)
                for node in nodes for v in DOFS]
    controller = static_strategy(part)

    def apply_step(_):
        for node in nodes:
            for variable in DOFS:
                node.Fix(variable)
        set_values(nodes, values)

    try:
        if not controller.solve_step(apply_step):
            raise AssertionError("Fully prescribed kinematic fixture did not converge")
    finally:
        for node, variable, fixed, equation_id in old_dofs:
            if fixed:
                node.Fix(variable)
            else:
                node.Free(variable)
            node.GetDof(variable).EquationId = equation_id
    check_so3(part)


class FaultController(TimoshenkoBeamStepController):
    """Inject failure after a real solve or finalization, so rollback is exercised."""
    def __init__(self, strategy, failure):
        super().__init__(strategy)
        self.failure = failure

    def _solve_solution_step(self):
        result = super()._solve_solution_step()
        if self.failure == "false":
            return False
        if self.failure == "solve_exception":
            raise RuntimeError("injected solve failure")
        return result

    def _finalize_solution_step(self):
        super()._finalize_solution_step()
        if self.failure == "finalize_exception":
            raise RuntimeError("injected finalize failure")


class TestTimoshenkoBeamRotationUpdate(KratosUnittest.TestCase):
    def test_controller_is_mandatory_before_and_after_commit(self):
        model, part, curve, controller = build_problem()
        with self.assertRaisesRegex(RuntimeError, "TimoshenkoBeamStepController"):
            controller.strategy.Solve()
        advance(part, controller, [0.01])
        with self.assertRaisesRegex(RuntimeError, "TimoshenkoBeamStepController"):
            controller.strategy.Solve()
        for node in part.Nodes:
            self.assertEqual(list(node.GetSolutionStepValue(KM.ROTATION)), [0.0] * 3)

    def test_failed_steps_exceptions_and_retry_are_atomic(self):
        for failure in ("false", "solve_exception", "finalize_exception"):
            model, part, curve, controller = build_problem()
            advance(part, controller, [0.01, 0.02])
            before = committed_states(part)
            nodal = [(list(node.GetSolutionStepValue(KM.DISPLACEMENT)),
                      list(node.GetSolutionStepValue(KM.REACTION_MOMENT))) for node in part.Nodes]
            faulty = FaultController(controller.strategy, failure)
            from benchmark8b_vo_rollup_incremental import M_SINGLE
            part.GetCondition(1).SetValue(KM.MOMENT, [0.0, 0.0, 0.03 * M_SINGLE])
            if failure == "false":
                self.assertFalse(faulty.solve_step())
            else:
                with self.assertRaisesRegex(RuntimeError, "injected"):
                    faulty.solve_step()
            np.testing.assert_array_equal(committed_states(part), before)
            for node, (displacement, reaction) in zip(part.Nodes, nodal):
                np.testing.assert_array_equal(node.GetSolutionStepValue(KM.DISPLACEMENT), displacement)
                np.testing.assert_array_equal(node.GetSolutionStepValue(KM.REACTION_MOMENT), reaction)
                self.assertEqual(list(node.GetSolutionStepValue(KM.ROTATION)), [0.0] * 3)
            self.assertTrue(controller.solve_step())
            check_so3(part)

    def test_newton_nonconvergence_preserves_history_and_retry(self):
        model, part, curve, controller = build_problem()
        advance(part, controller, [0.01])
        history = committed_states(part)
        displacement = [list(node.GetSolutionStepValue(KM.DISPLACEMENT)) for node in part.Nodes]
        strategy = IGA.TimoshenkoBeamNewtonRaphsonStrategy(
            part, KM.SkylineLUFactorizationSolver(), KM.Parameters('''{
                "relative_tolerance": 1e-14, "absolute_tolerance": 1e-14,
                "max_iteration": 1, "compute_reactions": true
            }'''))
        strategy.SetEchoLevel(0)
        limited = TimoshenkoBeamStepController(strategy)
        from benchmark8b_vo_rollup_incremental import M_SINGLE
        part.GetCondition(1).SetValue(KM.MOMENT, [0.0, 0.0, 0.1 * M_SINGLE])
        self.assertFalse(limited.solve_step())
        np.testing.assert_array_equal(committed_states(part), history)
        for node, value in zip(part.Nodes, displacement):
            np.testing.assert_array_equal(node.GetSolutionStepValue(KM.DISPLACEMENT), value)
        self.assertTrue(controller.solve_step())
        check_so3(part)

    def test_nonzero_prescribed_rotation_is_a_step_increment(self):
        model, part, curve, nodes, prop = create_beam(spans=8)
        for variable in DOFS:
            nodes[0].Fix(variable)
        tip = nodes[len(nodes) - 1]
        tip.Fix(KM.ROTATION_Z)
        controller = static_strategy(part, planar_rotation_axis=2)
        for step in range(1, 21):
            part.CloneTimeStep(float(step))
            self.assertTrue(controller.solve_step(
                lambda _: tip.SetSolutionStepValue(KM.ROTATION_Z, 0.2)))
            self.assertEqual(controller.strategy.GetBoundaryLiftCount(), 1)
            self.assertEqual(controller.strategy.GetNonzeroBoundaryLiftCount(), 1)
            check_so3(part)
            self.assertEqual(tip.GetSolutionStepValue(KM.ROTATION_Z), 0.0)
            expected_moment = prop[KM.YOUNG_MODULUS] * prop[IGA.I_V] * (0.2 * step) / 2.0
            self.assertAlmostEqual(abs(controller.spatial_reaction_moment(tip)[2]) / expected_moment,
                                   1.0, delta=2e-4)
        expected = [2.0 * math.sin(4.0) / 4.0 - 2.0, 2.0 * (1.0 - math.cos(4.0)) / 4.0, 0.0]
        self.assertLess(np.linalg.norm(np.array(tip.GetSolutionStepValue(KM.DISPLACEMENT)) - expected), 2e-4)
        previous = committed_states(part)
        # Fixed zero means preserve the accepted tip orientation, not reset it to identity.
        self.assertTrue(controller.solve_step())
        self.assertLess(np.linalg.norm(committed_states(part) - previous), 2e-5)
        tip.SetSolutionStepValue(KM.ROTATION_Z, 0.2)
        with self.assertRaisesRegex(RuntimeError, "apply_step callback"):
            controller.solve_step()

    def test_shared_nodes_and_rotational_constraints_are_rejected(self):
        model, part, curve, controller = build_problem()
        part.CreateNewElement("Element3D2N", 999, [1, 2], part.GetProperties()[1])
        with self.assertRaisesRegex(RuntimeError, "Unsupported shared beam node"):
            controller.solve_step()
        part.RemoveElement(999)
        part.CreateNewCondition("PointCondition3D1N", 999, [2], part.GetProperties()[1])
        with self.assertRaisesRegex(RuntimeError, "Unsupported shared beam node"):
            controller.solve_step()
        part.RemoveCondition(999)
        part.CreateNewMasterSlaveConstraint("LinearMasterSlaveConstraint", 1,
            part.GetNode(1), KM.ROTATION_Z, part.GetNode(2), KM.ROTATION_Z, 1.0, 0.0)
        with self.assertRaisesRegex(RuntimeError, "Rotational master/slave"):
            controller.solve_step()

    def test_curved_pretwisted_rigid_updates_do_not_add_reference_curvature(self):
        points = np.array([[0., 0., 0.], [.6, .2, .3], [1.3, -.3, .8], [2., .5, 1.]])
        model, part, curve, nodes, prop = create_beam(points=points.tolist(), weights=[1., .7, 1.3, 1.])
        prop.SetValue(IGA.LOCAL_AXIS_ORIENTATION, KM.Matrix(
            np.array([[0., 0., 1., .1], [0.5, .1, .8, .5], [1., .3, .4, .9]])))
        total = np.eye(3)
        for increment in ([.8, -.2, .1], [.7, .1, -.2], [.9, -.3, .1], [.8, .2, .3], [.7, -.1, .1]):
            total = rotation_matrix(increment) @ total
            values = np.zeros((4, 6))
            values[:, :3] = (total @ points.T).T - points
            values[:, 3:] = increment
            prescribed_transaction(part, values.ravel())
            for element in part.Elements:
                strains = element.CalculateOnIntegrationPoints(IGA.TIMOSHENKO_GENERALIZED_STRAIN, part.ProcessInfo)[0]
                self.assertLess(np.linalg.norm(strains), 5e-14)
            self.assertLess(np.linalg.norm(assemble(part)[1]), 2e-7)

    def test_rotation_derivative_matches_spatial_finite_difference(self):
        points = np.array([[0., 0., 0.], [.6, .2, .3], [1.3, -.3, .8], [2., .5, 1.]])
        weights = np.array([1., .7, 1.3, 1.])
        model, part, curve, nodes, prop = create_beam(points=points.tolist(), weights=weights.tolist())
        prop.SetValue(IGA.LOCAL_AXIS_ORIENTATION, KM.Matrix(
            np.array([[0., 0., 1., .1], [1., .3, .4, .9]])))
        initial = [np.array(e.CalculateOnIntegrationPoints(KM.LOCAL_AXES_MATRIX, part.ProcessInfo)[0])
                   for e in part.Elements]
        rng = np.random.default_rng(59)
        increments = [rng.normal(size=(4, 3)) * .15 + [.8, 0., 0.] for _ in range(5)]

        def basis(x):
            b = np.array([(1-x)**3, 3*x*(1-x)**2, 3*x*x*(1-x), x**3]) * weights
            return b / b.sum()

        def orientation(x):
            result = np.eye(3)
            for increment in increments:
                result = rotation_matrix(basis(x) @ increment) @ result
            return result

        for increment in increments:
            values = np.zeros((4, 6))
            values[:, 3:] = increment
            prescribed_transaction(part, values.ravel())
        eps = 1e-6
        errors = []
        for i, x in enumerate((np.polynomial.legendre.leggauss(3)[0] + 1.0) / 2.0):
            state = committed_states(part)[i]
            jacobian = np.linalg.norm(((basis(x + eps) - basis(x - eps)) / (2 * eps)) @ points)
            derivative = (orientation(x + eps) - orientation(x - eps)) / (2 * eps * jacobian)
            np.testing.assert_allclose(state[:3], orientation(x), atol=3e-15, rtol=0)
            error = np.linalg.norm(state[3:] - derivative)
            errors.append(float(error))
            self.assertLess(error, 1e-9)
            spin = state[:3].T @ derivative
            curvature = initial[i].T @ np.array([spin[2, 1], spin[0, 2], spin[1, 0]])
            actual = list(part.Elements)[i].CalculateOnIntegrationPoints(
                IGA.TIMOSHENKO_GENERALIZED_STRAIN, part.ProcessInfo)[0]
            np.testing.assert_allclose(actual[3:], curvature, atol=1e-9, rtol=0)
        METRICS["rotation_derivative_fd_errors"] = errors

    def test_jet_tangent_and_immutable_line_search_probes_before_after_pi(self):
        model, part, curve, controller = build_problem()
        records = advance(part, controller, np.arange(1, 41) / 50.0)
        self.assertGreater(records[-1]["omega"], math.pi)
        rng = np.random.default_rng(98)
        for fraction in (0.0, 0.8):
            if fraction == 0.0:
                holders = build_problem()
                test_part = holders[1]
                test_strategy = holders[3].strategy
            else:
                test_part = part
                test_strategy = controller.strategy
            test_strategy.BeginStep()
            self.addCleanup(test_strategy.RollbackStep)
            test_strategy.InitializeSolutionStep()
            test_strategy.Predict()
            working = np.array([np.array(IGA.TimoshenkoBeamRotationStateUtility.GetWorkingState(e, 0))
                                for e in test_part.Elements])
            nodes = list(test_part.Nodes)
            values = np.array([[*n.GetSolutionStepValue(KM.DISPLACEMENT),
                                *n.GetSolutionStepValue(KM.ROTATION)] for n in nodes]).ravel()
            values += rng.normal(size=len(values)) * 0.03
            history = committed_states(test_part)
            set_values(nodes, values)
            # Reset equation IDs explicitly: the strategy reorders free/fixed DOFs.
            for i, node in enumerate(nodes):
                for a, variable in enumerate(DOFS):
                    node.GetDof(variable).EquationId = 6*i+a
            lhs, _ = assemble(test_part)
            fd = np.empty_like(lhs)
            eps = 2e-6
            for j in range(len(values)):
                delta = np.zeros(len(values)); delta[j] = eps
                set_values(nodes, values + delta)
                positive = assemble(test_part)[1]
                set_values(nodes, values - delta)
                negative = assemble(test_part)[1]
                fd[:, j] = -(positive - negative) / (2*eps)
                np.testing.assert_array_equal(committed_states(test_part), history)
                np.testing.assert_array_equal(
                    [np.array(IGA.TimoshenkoBeamRotationStateUtility.GetWorkingState(e, 0))
                     for e in test_part.Elements], working)
            relative = np.linalg.norm(lhs-fd) / np.linalg.norm(lhs)
            self.assertLess(relative, 2e-8)
            self.assertLess(np.linalg.norm(lhs-lhs.T) / np.linalg.norm(lhs), 1e-13)
            METRICS[f"tangent_relative_error_at_fraction_{fraction}"] = float(relative)
            set_values(nodes, values)
            test_part.ProcessInfo[IGA.BUILD_LEVEL] = 1
            material = assemble(test_part)[0]
            test_part.ProcessInfo[IGA.BUILD_LEVEL] = 2
            geometric = assemble(test_part)[0]
            self.assertLess(np.linalg.norm(lhs-material-geometric) / np.linalg.norm(lhs), 1e-13)
            test_part.ProcessInfo[IGA.BUILD_LEVEL] = 0
            check_so3(test_part)
            test_strategy.RollbackStep()

    def test_dead_spatial_moment_work_tangent_and_reaction_after_pi(self):
        model, part, curve, controller = build_problem()
        advance(part, controller, np.arange(1, 41) / 50.0)
        history = committed_states(part)
        qc = np.array(list(part.Elements)[-1].CalculateOnIntegrationPoints(KM.LOCAL_AXES_MATRIX, part.ProcessInfo)[0])
        theta = np.array([.3, -.4, .2])
        moment = np.array([1.2, .3, -.7])
        condition, node = part.GetCondition(1), part.GetNode(part.NumberOfNodes())
        condition.SetValue(KM.MOMENT, moment)
        node.SetSolutionStepValue(KM.ROTATION, theta)
        lhs, rhs = KM.Matrix(), KM.Vector()
        condition.CalculateLocalSystem(lhs, rhs, part.ProcessInfo)
        work, fd = np.zeros(3), np.zeros((3, 3))
        eps = 1e-6
        q = rotation_matrix(theta) @ qc
        for j in range(3):
            delta = np.eye(3)[j] * eps
            dq = ((rotation_matrix(theta+delta) @ qc - rotation_matrix(theta-delta) @ qc) / (2*eps))
            spin = dq @ q.T
            work[j] = moment @ np.array([spin[2, 1], spin[0, 2], spin[1, 0]])
            node.SetSolutionStepValue(KM.ROTATION, theta+delta)
            positive = KM.Vector(); condition.CalculateRightHandSide(positive, part.ProcessInfo)
            node.SetSolutionStepValue(KM.ROTATION, theta-delta)
            negative = KM.Vector(); condition.CalculateRightHandSide(negative, part.ProcessInfo)
            fd[:, j] = -(np.array(positive)-np.array(negative))/(2*eps)
        self.assertLess(np.linalg.norm(np.array(rhs)-work), 1e-9)
        self.assertLess(np.linalg.norm(np.array(lhs)-fd), 1e-9)
        # Reactions were assembled in the accepted zero chart, before the local probes.
        root = part.GetNode(1)
        from benchmark8b_vo_rollup_incremental import M_SINGLE
        np.testing.assert_array_equal(controller.spatial_reaction_moment(root),
                                      root.GetSolutionStepValue(KM.REACTION_MOMENT))
        self.assertAlmostEqual(controller.spatial_reaction_moment(root)[2],
                               -0.8 * M_SINGLE, delta=1e-7)
        node.SetSolutionStepValue(KM.ROTATION, [0.0, 0.0, 0.0])
        np.testing.assert_array_equal(committed_states(part), history)
        METRICS["post_pi_moment_work_error"] = float(np.linalg.norm(np.array(rhs)-work))
        METRICS["post_pi_moment_tangent_error"] = float(np.linalg.norm(np.array(lhs)-fd))

    def test_restart_continuation_matches_uninterrupted(self):
        uninterrupted, restarted = run(100)[-1], run(100, restart_at=60)[-1]
        for name in ("tip_coordinates", "directors", "curvature", "strain_energy"):
            difference = np.max(np.abs(np.array(uninterrupted[name])-np.array(restarted[name])))
            self.assertLess(difference, 2e-10)
            METRICS[f"restart_{name}_difference"] = float(difference)

    def test_rollup_two_pi_increment_count_independence(self):
        results = {n: run(n)[-1] for n in (50, 100, 200)}
        for n, result in results.items():
            # Keep the eight-control-point mesh fixed as the load increment count varies.
            METRICS[f"rollup_{n}"] = result
        for name in ("tip_coordinates", "directors", "curvature", "strain_energy"):
            differences = [float(np.max(np.abs(np.array(results[a][name])-np.array(results[b][name]))))
                           for a, b in ((50, 100), (100, 200))]
            METRICS[f"increment_count_{name}_differences"] = differences
            # Differences above solver tolerance must decrease as the load step is refined.
            self.assertTrue(max(differences) < 2e-7 or differences[1] < 0.65*differences[0])
            self.assertLess(differences[1], 2e-5)

    def test_rollup_checkpoints_and_four_pi(self):
        model, part, curve, controller = build_problem()
        fractions = sorted(set([i/100.0 for i in range(1, 201)] + [0.501]))
        records = advance(part, controller, fractions)
        for fraction in (0.501, 0.6, 0.8, 1.0, 2.0):
            result = next(r for r in records if r["fraction"] == fraction)
            METRICS[f"checkpoint_{fraction}"] = result
            self.assertTrue(np.isfinite(result["strain_energy"]))
            if fraction == 0.501:
                self.assertLess(result["tip_relative_error"], 1e-5)
        # Check the coarse mesh retains bending curvature after two full turns.
        self.assertGreater(abs(np.mean(np.array(records[-1]["curvature"])[:, 1])), math.pi/10)

    def test_rollup_spatial_refinement_recovers_analytic_tip(self):
        # Refine the mesh at fixed spline degree, material and Gauss rule.
        coarse = run(100, spans=8)[-1]
        fine = run(100, turns=2.0, spans=16)
        self.assertLess(fine[99]["tip_relative_error"], coarse["tip_relative_error"])
        self.assertLess(coarse["tip_relative_error"], 1e-7)
        self.assertLess(fine[99]["tip_relative_error"], 1e-8)
        self.assertLess(fine[-1]["tip_relative_error"], 2e-8)
        METRICS["refined_two_pi_8_spans"] = coarse
        METRICS["refined_two_pi_16_spans"] = fine[99]
        METRICS["refined_four_pi_16_spans"] = fine[-1]

    def test_restart_mid_transaction_is_rejected(self):
        model, part, curve, controller = build_problem()
        controller.strategy.BeginStep()
        try:
            with self.assertRaisesRegex(RuntimeError, "between accepted"):
                KM.StreamSerializer().Save("Model", model)
        finally:
            controller.strategy.RollbackStep()


if __name__ == "__main__":
    KratosUnittest.main()
