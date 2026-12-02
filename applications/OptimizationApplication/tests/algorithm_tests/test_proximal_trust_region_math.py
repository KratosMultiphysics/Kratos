import math
import numpy

import KratosMultiphysics.KratosUnittest as kratos_unittest

try:
    import scipy.linalg
    import KratosMultiphysics.OptimizationApplication.algorithms.proximal_trust_region_math as ptr
    scipy_available = True
except ImportError:
    scipy_available = False

if scipy_available:
    class WeightedL1Regularizer(ptr.Regularizer):
        """Test-only nonzero regularizer R(x) = sum_i beta_i Omega_i |x_i| for the generic proximal machinery.

        R* is the indicator of |mu_i| <= beta_i, so prox_{gamma R*} is a clip. With G = I and a diagonal
        metric the primal prox is an exact soft threshold.
        """
        def __init__(self, operator, weights, beta) -> None:
            super().__init__(operator, weights)
            self.beta = numpy.broadcast_to(numpy.asarray(beta, dtype=numpy.float64), self.weights.shape).copy()

        def Value(self, x: numpy.ndarray) -> float:
            return float(numpy.dot(self.beta * self.weights, numpy.abs(x)))

        def ConjugateValue(self, mu: numpy.ndarray) -> float:
            tolerance = 1e-12 * (1.0 + self.beta)
            return 0.0 if numpy.all(numpy.abs(mu) <= self.beta + tolerance) else math.inf

        def ProxConjugate(self, mu: numpy.ndarray, gamma: float) -> numpy.ndarray:
            return numpy.clip(mu, -self.beta, self.beta)


def GridGraph(n: int):
    """P0 face graph of an n x n grid of unit-square cells on (0, 1)^2."""
    index = numpy.arange(n * n).reshape(n, n)
    first = numpy.concatenate([index[:, :-1].ravel(), index[:-1, :].ravel()])
    second = numpy.concatenate([index[:, 1:].ravel(), index[1:, :].ravel()])
    h = 1.0 / n
    return first, second, numpy.full(first.size, h), numpy.full(first.size, h), numpy.full(n * n, h * h)


def SoftThreshold(q: numpy.ndarray, threshold: numpy.ndarray) -> numpy.ndarray:
    return numpy.sign(q) * numpy.maximum(numpy.abs(q) - threshold, 0.0)


@kratos_unittest.skipIf(not scipy_available, "scipy is not available")
class TestProximalTrustRegionMath(kratos_unittest.TestCase):
    def setUp(self) -> None:
        self.rng = numpy.random.default_rng(42)
        self.n = 6
        first, second, face_measures, distances, self.element_measures = GridGraph(self.n)
        self.G, self.omega = ptr.JumpGradientOperator(first, second, face_measures, distances, self.n * self.n)
        self.beta = 0.05
        self.regularizer = WeightedL1Regularizer(self.G, self.omega, self.beta)
        self.metrics = {
            "euclidean": (ptr.DiagonalMetric(numpy.ones(self.n * self.n)), ptr.GershgorinOperatorNormSquaredBound(self.G, self.omega, numpy.ones(self.n * self.n))),
            "lumped_mass": (ptr.DiagonalMetric(self.element_measures), ptr.GershgorinOperatorNormSquaredBound(self.G, self.omega, self.element_measures)),
            "h1": (ptr.H1Metric(self.element_measures, self.G, self.omega, 0.3), 1.0 / 0.3 ** 2)
        }

    def __Feasible(self, size: int) -> numpy.ndarray:
        return numpy.clip(self.rng.standard_normal(size), -self.beta, self.beta)

    def __ExactProx(self, w, riesz_gradient, t, metric, bound) -> numpy.ndarray:
        problem = ptr.CompositeQuadraticProblem(ptr.ScaledMetricOperator(metric, t), w - t * riesz_gradient, self.regularizer)
        y = w
        for _, y, _, gap in ptr.DualProximalGradientPairs(problem, self.regularizer.InitialMultiplier(), ptr.DualStepSize(t, bound), 2000, 200000):
            if gap < 1e-15:
                break
        return y

    def test_JumpGradientOperator(self):
        # step field z = 1 on the left half: TV = beta * interface length = beta * 1
        z = numpy.zeros((self.n, self.n))
        z[:, : self.n // 2] = 1.0
        self.assertAlmostEqual(self.regularizer.ValueAt(z.ravel()), self.beta * 1.0, 12)
        # G^T Omega G is the two-point Laplacian: zero row sums, |F|/d on the off-diagonals
        laplacian = (self.G.T @ scipy.sparse.diags(self.omega) @ self.G).toarray()
        self.assertVectorAlmostEqual(laplacian.sum(axis=1), numpy.zeros(self.n * self.n), 12)
        self.assertAlmostEqual(laplacian[0, 1], -1.0, 12)

    def test_OperatorNormBounds(self):
        for name, (metric, bound) in self.metrics.items():
            estimate = ptr.PowerIterationOperatorNormSquared(self.G, self.omega, metric, 500)
            self.assertLessEqual(estimate, bound * (1.0 + 1e-10), msg=name)
            self.assertGreater(estimate, 0.3 * bound, msg=name)

    def test_GapIdentityAndWeakDuality(self):
        size = self.n * self.n
        for name, (metric, _) in self.metrics.items():
            for t in [0.01, 1.0]:
                problem = ptr.CompositeQuadraticProblem(ptr.ScaledMetricOperator(metric, t), self.rng.standard_normal(size), self.regularizer)
                for _ in range(5):
                    y, mu = self.rng.standard_normal(size), self.__Feasible(self.G.shape[0])
                    gap = problem.Gap(y, mu)
                    self.assertGreaterEqual(gap, 0.0)
                    self.assertAlmostEqual(gap, problem.PrimalValue(y) - problem.DualValue(mu), delta=1e-10 * (1.0 + abs(gap)), msg=name)
                    recovered = problem.RecoveredPoint(mu)
                    self.assertAlmostEqual(problem.Gap(recovered, mu, recovered=True), problem.Gap(recovered, mu), delta=1e-10)
                self.assertTrue(math.isinf(problem.Gap(y, numpy.full(self.G.shape[0], 2.0 * self.beta))))

    def test_ErrorBoundsAgainstExactProx(self):
        # G = I gives a weighted l1 norm with an exact soft-threshold prox for a diagonal metric
        size = 20
        m = self.rng.uniform(0.5, 2.0, size)
        omega = self.rng.uniform(0.5, 2.0, size)
        regularizer = WeightedL1Regularizer(scipy.sparse.identity(size), omega, 0.7)
        metric = ptr.DiagonalMetric(m)
        t = 0.4
        q = self.rng.standard_normal(size)
        problem = ptr.CompositeQuadraticProblem(ptr.ScaledMetricOperator(metric, t), q, regularizer)
        y_star = SoftThreshold(q, t * 0.7 * omega / m)
        psi_star = problem.PrimalValue(y_star)
        for _ in range(20):
            y = y_star + 0.3 * self.rng.standard_normal(size)
            mu = numpy.clip(self.rng.standard_normal(size), -0.7, 0.7)
            gap = problem.Gap(y, mu)
            error = metric.Norm(y - y_star) ** 2
            # (3.3)
            self.assertLessEqual(error / (2.0 * t), problem.PrimalValue(y) - psi_star + 1e-12)
            self.assertLessEqual(problem.PrimalValue(y) - psi_star, gap + 1e-12)
            # (3.4)
            recovered = problem.RecoveredPoint(mu)
            self.assertLessEqual(error / (2.0 * t) + metric.Norm(recovered - y_star) ** 2 / (2.0 * t), gap + 1e-12)
            # (3.5)
            self.assertLessEqual(metric.Norm(recovered - y_star) ** 2, t * problem.Gap(recovered, mu, recovered=True) + 1e-12)

    def test_DualIterationGapsVanish(self):
        size = self.n * self.n
        lipschitz = self.beta * math.sqrt(numpy.sum(self.omega))   # |R(x) - R(x')| <= L_R ||x - x'||_X
        for name, (metric, bound) in self.metrics.items():
            t = 0.5
            problem = ptr.CompositeQuadraticProblem(ptr.ScaledMetricOperator(metric, t), self.rng.standard_normal(size), self.regularizer)
            gamma = ptr.DualStepSize(t, bound)
            mu_previous, gaps = None, []
            for j, _, mu, gap in ptr.DualProximalGradientPairs(problem, self.regularizer.InitialMultiplier(), gamma, 0, 3000):
                if mu_previous is not None:
                    # (5.6)
                    self.assertLessEqual(gap, 2.0 * lipschitz / gamma * math.sqrt(self.regularizer.InnerX(mu - mu_previous, mu - mu_previous)) + 1e-12, msg=f"{name}, j = {j}")
                mu_previous = mu
                gaps.append(gap)
            self.assertLess(gaps[-1], 1e-3 * gaps[0], msg=name)

            # FISTA followed by the plain iteration reaches a smaller gap with the same budget
            accelerated = [gap for _, _, _, gap in ptr.DualProximalGradientPairs(problem, self.regularizer.InitialMultiplier(), gamma, 500, 3000)]
            self.assertLessEqual(accelerated[-1], gaps[-1] + 1e-12, msg=name)

    def test_StationarityTest(self):
        size = self.n * self.n
        sigma, tau, eps = 0.5, 1.0, 1e-6
        settings = ptr.InnerSolverSettings(1000, 100000)
        w = numpy.zeros(size)
        w[: size // 2] = 1.0
        x = self.G @ w
        mu_star = numpy.where(x > 0.0, self.beta, numpy.where(x < 0.0, -self.beta, 0.3 * self.beta))
        for name, (metric, bound) in self.metrics.items():
            # stationary point: -df = G^T Omega mu_star is a subgradient of R(G .) at w
            df = -self.regularizer.ApplyAdjointOperator(mu_star)
            riesz_gradient = metric.Solve(df)
            certificate = ptr.CertifyProximalStep(w, riesz_gradient, tau, metric, self.regularizer, sigma, bound, mu_star, settings, eps)
            self.assertEqual(certificate.status, "stationary", msg=name)
            self.assertEqual(certificate.dual_iterations, 0, msg=name)
            certificate = ptr.CertifyProximalStep(w, riesz_gradient, tau, metric, self.regularizer, sigma, bound, self.regularizer.InitialMultiplier(), settings, eps)
            self.assertEqual(certificate.status, "stationary", msg=name)
            self.assertLessEqual(certificate.stationarity_bound, eps)

            # non-stationary point: relative certificate with (3.10), (3.11) and (3.15)
            df = self.rng.standard_normal(size)
            riesz_gradient = metric.Solve(df)
            certificate = ptr.CertifyProximalStep(w, riesz_gradient, tau, metric, self.regularizer, sigma, bound, self.regularizer.InitialMultiplier(), settings, eps)
            self.assertEqual(certificate.status, "certified", msg=name)
            p = self.__ExactProx(w, riesz_gradient, tau, metric, bound) - w
            p_norm, s = metric.Norm(p), certificate.step
            self.assertLessEqual(metric.Norm(s - p), sigma * certificate.step_norm + 1e-9, msg=name)
            self.assertLessEqual(p_norm / (1.0 + sigma), certificate.step_norm + 1e-9)
            self.assertLessEqual(certificate.step_norm, p_norm / (1.0 - sigma) + 1e-9)
            decrease = float(numpy.dot(df, s)) + self.regularizer.ValueAt(w + s) - self.regularizer.ValueAt(w)
            self.assertLessEqual(decrease, -(1.0 - sigma) / tau * certificate.step_norm ** 2 + 1e-12, msg=name)
            self.assertGreater(p_norm / tau, (1.0 - sigma) / (1.0 + sigma) * eps)

    def test_CauchyDecrease(self):
        size = self.n * self.n
        sigma, tau, zeta = 0.5, 1.0, 0.5
        settings = ptr.InnerSolverSettings(1000, 100000)
        kappa_c = (1.0 - sigma) * min(tau, zeta * (1.0 - sigma)) / (2.0 * (1.0 + sigma) ** 2)  # (4.3)
        for name, (metric, bound) in self.metrics.items():
            model = ptr.LBFGSModel(metric, 3, 1e-10, 1e8)
            spd = numpy.diag(self.rng.uniform(0.5, 5.0, size))
            for _ in range(3):
                s = self.rng.standard_normal(size)
                model.Update(s, metric.Apply(spd @ s))
            for model_case in [ptr.ZeroModel(), model]:
                b = model_case.NormBounds()[1]
                for radius in [1e-3, 1e-1, 10.0]:
                    w, df = self.rng.standard_normal(size), self.rng.standard_normal(size)
                    riesz_gradient = metric.Solve(df)
                    result = ptr.CauchySearch(w, riesz_gradient, metric, self.regularizer, radius, b, tau, sigma, zeta, bound, self.regularizer.InitialMultiplier(), settings)
                    self.assertEqual(result.status, "certified")
                    self.assertLessEqual(result.certificate.step_norm, radius * (1.0 + 1e-12))
                    chi = metric.Norm(self.__ExactProx(w, riesz_gradient, tau, metric, bound) - w) / tau
                    pred = ptr.PredictedReduction(w, result.certificate.step, df, model_case, self.regularizer, self.regularizer.ValueAt(w))
                    self.assertGreaterEqual(pred, kappa_c * chi * min(chi / (1.0 + b), radius) * (1.0 - 1e-9), msg=f"{name}, radius = {radius}") # (4.2)

    def test_LBFGSModel(self):
        size = self.n * self.n
        for name, (metric, _) in self.metrics.items():
            dense_metric = metric.GetMatrix().toarray()
            model = ptr.LBFGSModel(metric, 4, 1e-10, 1e8)
            self.assertFalse(model.HasCurvature())
            A = self.rng.standard_normal((size, size))
            hessian = A @ A.T + size * numpy.eye(size)
            for _ in range(6):
                s = self.rng.standard_normal(size)
                self.assertTrue(model.Update(s, hessian @ s))
            self.assertEqual(model.NumberOfPairs(), 4)
            # a pair with negative curvature is skipped
            self.assertFalse(model.Update(s, -hessian @ s))
            self.assertEqual(model.NumberOfPairs(), 4)

            v = self.rng.standard_normal(size)
            self.assertVectorAlmostEqual(model.ApplyH(model.SolveH(v)), v, 8)
            s = self.rng.standard_normal(size)
            model.Update(s, hessian @ s)
            self.assertVectorAlmostEqual(model.ApplyH(s) / numpy.linalg.norm(hessian @ s), hessian @ s / numpy.linalg.norm(hessian @ s), 10)

            H = model.ApplyH(numpy.eye(size))
            eigenvalues = scipy.linalg.eigh(0.5 * (H + H.T), dense_metric, eigvals_only=True)
            lambda_min, lambda_max = model.NormBounds()
            self.assertAlmostEqual(lambda_min / eigenvalues.min(), 1.0, 8, msg=name)
            self.assertAlmostEqual(lambda_max / eigenvalues.max(), 1.0, 8, msg=name)

            # oldest pairs are dropped until ||B||_W <= max_curvature
            capped = ptr.LBFGSModel(metric, 4, 1e-10, 0.5 * lambda_max)
            for _ in range(4):
                s = self.rng.standard_normal(size)
                capped.Update(s, hessian @ s)
            self.assertLessEqual(capped.NormBounds()[1], 0.5 * lambda_max)

    def test_ModelStep(self):
        size = self.n * self.n
        for name, (metric, bound) in self.metrics.items():
            model = ptr.LBFGSModel(metric, 5, 1e-10, 1e8)
            hessian = numpy.diag(self.rng.uniform(1e-3, 3.0, size))   # ill conditioned
            for _ in range(5):
                s = self.rng.standard_normal(size)
                model.Update(s, metric.Apply(hessian @ s))
            w, df = self.rng.standard_normal(size), self.rng.standard_normal(size)
            loose = ptr.ModelStep(w, df, model, self.regularizer, metric, bound, self.regularizer.InitialMultiplier(), 200, 1e-2)
            accurate = ptr.ModelStep(w, df, model, self.regularizer, metric, bound, self.regularizer.InitialMultiplier(), 1000, 1e-10)
            pred = ptr.PredictedReduction(w, loose.step, df, model, self.regularizer, self.regularizer.ValueAt(w))
            pred_star = ptr.PredictedReduction(w, accurate.step, df, model, self.regularizer, self.regularizer.ValueAt(w))
            self.assertGreater(pred, 0.0, msg=name)
            self.assertGreaterEqual(pred, 0.99 * pred_star, msg=name)
            self.assertLessEqual(pred, pred_star * (1.0 + 1e-6), msg=name)

            # optimality of the accurate step: -(df + H d) is a subgradient of R(G .) at w + d,
            # so the proximal-gradient map of the model vanishes there
            y = w + accurate.step
            model_gradient = df + model.ApplyH(accurate.step)
            certificate = ptr.CertifyProximalStep(y, metric.Solve(model_gradient), 1.0, metric, self.regularizer, 0.5, bound, accurate.multiplier, ptr.InnerSolverSettings(1000, 100000), 1e-5)
            self.assertEqual(certificate.status, "stationary", msg=name)

        # R = 0: the model step is the quasi-Newton step -H^{-1} df
        metric = self.metrics["h1"][0]
        model = ptr.LBFGSModel(metric, 3, 1e-10, 1e8)
        for _ in range(3):
            s = self.rng.standard_normal(size)
            model.Update(s, metric.Apply(s))
        df = self.rng.standard_normal(size)
        result = ptr.ModelStep(numpy.zeros(size), df, model, ptr.ZeroRegularizer(size), metric, 0.0, numpy.zeros(0), 10, 1e-8)
        self.assertVectorAlmostEqual(result.step, -model.SolveH(df), 8)

    def test_UpdateRadius(self):
        settings = ptr.TrustRegionSettings(0.1, 0.75, 0.5, 2.0, 3.0)
        self.assertEqual(ptr.UpdateRadius(0.05, 2.0, settings), (False, 1.0))
        self.assertEqual(ptr.UpdateRadius(0.5, 2.0, settings), (True, 2.0))
        self.assertEqual(ptr.UpdateRadius(0.9, 2.0, settings), (True, 3.0))

@kratos_unittest.skipIf(not scipy_available, "scipy is not available")
class TestGraphDifferenceOperator(kratos_unittest.TestCase):
    # path graph 0-1-2 plus the edge 1-3, 4 vertices, 3 components, edge weights 2, 0.5, 3
    first = numpy.array([0, 1, 1])
    second = numpy.array([1, 2, 3])
    weights = numpy.array([2.0, 0.5, 3.0])

    def test_Layout(self):
        # entity-major [F1x, F1y, F1z, F2x, ...]: row (edge e, component k) differences F_i^k - F_j^k
        G, omega = ptr.GraphDifferenceOperator(self.first, self.second, self.weights, 4, 3)
        self.assertEqual(G.shape, (9, 12))
        self.assertVectorAlmostEqual(omega, numpy.repeat(self.weights, 3))
        F = numpy.arange(12, dtype=float) ** 2
        expected = numpy.concatenate([F.reshape(4, 3)[i] - F.reshape(4, 3)[j] for i, j in zip(self.first, self.second)])
        self.assertVectorAlmostEqual(G @ F, expected, 12)

    def test_TotalVariationValue(self):
        G, omega = ptr.GraphDifferenceOperator(self.first, self.second, self.weights, 4, 3)
        F = numpy.array([[1.0, -2.0, 0.0], [0.5, 1.0, 0.0], [0.5, 4.0, -1.0], [3.0, 1.0, 0.0]])
        beta = 0.3
        by_hand = beta * sum(w * numpy.abs(F[i] - F[j]).sum() for i, j, w in zip(self.first, self.second, self.weights))
        self.assertAlmostEqual(WeightedL1Regularizer(G, omega, beta).ValueAt(F.ravel()), by_hand, 12)
        # a field that is constant over the vertices has zero value
        self.assertAlmostEqual(WeightedL1Regularizer(G, omega, beta).ValueAt(numpy.tile([1.0, 2.0, 3.0], 4)), 0.0, 14)

    def test_GershgorinBound(self):
        for components in [1, 3]:
            G, omega = ptr.GraphDifferenceOperator(self.first, self.second, self.weights, 4, components)
            weights = numpy.full(4 * components, 0.8)
            bound = ptr.GershgorinOperatorNormSquaredBound(G, omega, weights)
            exact = numpy.linalg.eigvalsh((G.T @ scipy.sparse.diags(omega) @ G).toarray() / 0.8).max()
            self.assertGreaterEqual(bound, exact - 1e-12)
            self.assertGreaterEqual(bound, ptr.PowerIterationOperatorNormSquared(G, omega, ptr.DiagonalMetric(weights)) - 1e-12)
            # components are decoupled: the bound equals the scalar-field bound
            G1, omega1 = ptr.GraphDifferenceOperator(self.first, self.second, self.weights, 4, 1)
            self.assertAlmostEqual(bound, ptr.GershgorinOperatorNormSquaredBound(G1, omega1, numpy.full(4, 0.8)), 12)

    def test_TwoVertexClosedForm(self):
        # min 1/2 ||y - q||^2 + beta w sum_k |y1^k - y2^k|: per component, move each vertex by beta w if |q1 - q2| > 2 beta w, else the mean
        w, beta = 1.7, 0.4
        G, omega = ptr.GraphDifferenceOperator(numpy.array([0]), numpy.array([1]), numpy.array([w]), 2, 3)
        regularizer = WeightedL1Regularizer(G, omega, beta)
        q = numpy.array([[2.0, 0.3, -1.0], [0.0, -0.1, 3.0]])  # differences 2.0 (active), 0.4 (inactive), -4.0 (active)
        metric = ptr.DiagonalMetric(numpy.ones(6))
        problem = ptr.CompositeQuadraticProblem(ptr.ScaledMetricOperator(metric, 1.0), q.ravel(), regularizer)
        bound = ptr.GershgorinOperatorNormSquaredBound(G, omega, numpy.ones(6))
        self.assertAlmostEqual(bound, 2.0 * w, 12)
        y = q.ravel()
        for _, y, _, gap in ptr.DualProximalGradientPairs(problem, regularizer.InitialMultiplier(), ptr.DualStepSize(1.0, bound), 5000, 200000):
            if gap < 1e-14:
                break
        expected = numpy.zeros((2, 3))
        for k in range(3):
            d = q[0, k] - q[1, k]
            if abs(d) > 2.0 * beta * w:
                shift = numpy.sign(d) * beta * w
                expected[:, k] = [q[0, k] - shift, q[1, k] + shift]
            else:
                expected[:, k] = 0.5 * (q[0, k] + q[1, k])
        self.assertVectorAlmostEqual(y, expected.ravel(), 9)

    def test_InvalidInput(self):
        with self.assertRaises(RuntimeError):
            ptr.GraphDifferenceOperator(numpy.array([0]), numpy.array([2]), numpy.array([1.0]), 2)
        with self.assertRaises(RuntimeError):
            ptr.GraphDifferenceOperator(numpy.array([0]), numpy.array([1]), numpy.array([1.0, 1.0]), 2)


if __name__ == "__main__":
    kratos_unittest.main()
