"""Worked examples and estimates of H. Antil, arXiv:2609.27348 (Sections 3 and 5)."""
import math
import numpy

import KratosMultiphysics.KratosUnittest as kratos_unittest

try:
    import scipy.sparse
    import KratosMultiphysics.OptimizationApplication.algorithms.proximal_trust_region_math as ptr
    scipy_available = True
except ImportError:
    scipy_available = False


if scipy_available:
    class NegativeSquareRootRegularizer(ptr.Regularizer):
        """R(x) = -sqrt(x) for x >= 0, +inf otherwise; R*(mu) = -1/(4 mu) for mu < 0, +inf otherwise (Section 3.1)."""
        def __init__(self, operator) -> None:
            super().__init__(operator, numpy.ones(operator.shape[0]))

        def InitialMultiplier(self) -> numpy.ndarray:
            return -numpy.ones(self.NumberOfRows())

        def Value(self, x: numpy.ndarray) -> float:
            return -float(numpy.sum(numpy.sqrt(x))) if numpy.all(x >= 0.0) else math.inf

        def ConjugateValue(self, mu: numpy.ndarray) -> float:
            return float(numpy.sum(-0.25 / mu)) if numpy.all(mu < 0.0) else math.inf

        def ProxConjugate(self, mu: numpy.ndarray, gamma: float) -> numpy.ndarray:
            # stationarity of -1/(4 nu) + (nu - mu)^2 / (2 gamma) on nu < 0: 4 nu^3 - 4 mu nu^2 + gamma = 0
            result = numpy.empty_like(mu)
            for i, m in enumerate(mu):
                roots = numpy.roots([4.0, -4.0 * m, 0.0, gamma])
                candidates = [r.real for r in roots if abs(r.imag) < 1e-12 and r.real < 0.0]
                result[i] = min(candidates, key=lambda nu: -0.25 / nu + (nu - m) ** 2 / (2.0 * gamma))
            return result


def SoftThreshold(q: numpy.ndarray, threshold: 'numpy.ndarray | float') -> numpy.ndarray:
    return numpy.sign(q) * numpy.maximum(numpy.abs(q) - threshold, 0.0)


@kratos_unittest.skipIf(not scipy_available, "scipy is not available")
class TestProximalTrustRegionPaperExamples(kratos_unittest.TestCase):
    def setUp(self) -> None:
        self.rng = numpy.random.default_rng(7)
        self.metric_1d = ptr.DiagonalMetric(numpy.ones(1))
        self.abs_1d = ptr.TotalVariationRegularizer(scipy.sparse.identity(1), numpy.ones(1), 1.0)

    def __Problem1D(self, q: float, t: float) -> 'ptr.CompositeQuadraticProblem':
        return ptr.CompositeQuadraticProblem(ptr.ScaledMetricOperator(self.metric_1d, t), numpy.array([q]), self.abs_1d)

    def __WeightedL1(self, size: int):
        """W = (R^n, diag m), X = (R^n, diag Omega), T = I, R = beta sum Omega |x|: exact prox by soft thresholding."""
        m = self.rng.uniform(0.5, 2.0, size)
        omega = self.rng.uniform(0.5, 2.0, size)
        beta = 0.6
        return ptr.DiagonalMetric(m), ptr.TotalVariationRegularizer(scipy.sparse.identity(size), omega, beta), lambda q, t: SoftThreshold(q, t * beta * omega / m)

    def test_RecoveryBoundIsSharp(self):
        # after (3.6): T = I, R = |x|, q = t, mu = -1 gives y = 2t, y* = 0 and gap 4t = |y - y*|^2 / t
        for t in [0.1, 1.0, 3.0]:
            problem = self.__Problem1D(t, t)
            mu = numpy.array([-1.0])
            y = problem.RecoveredPoint(mu)
            self.assertAlmostEqual(y[0], 2.0 * t)
            gap = problem.Gap(y, mu)
            self.assertAlmostEqual(gap, 4.0 * t)
            self.assertAlmostEqual(gap, (y[0] - 0.0) ** 2 / t)   # equality in (3.5)

    def test_AbsoluteTestWithoutZeroGapPair(self):
        # Section 3.1: T = 0, f = 0, R = -sqrt(x); every point is stationary but no finite pair has zero gap
        regularizer = NegativeSquareRootRegularizer(scipy.sparse.csr_matrix((1, 1)))
        w, tau = numpy.array([0.7]), 1.0
        problem = ptr.CompositeQuadraticProblem(ptr.ScaledMetricOperator(self.metric_1d, tau), w, regularizer)
        for j in [1, 4, 100]:
            mu = numpy.array([-float(j)])
            gap = problem.Gap(w, mu)
            self.assertAlmostEqual(gap, 1.0 / (4.0 * j))
            self.assertAlmostEqual(math.sqrt(2.0 * gap / tau), (2.0 * tau * j) ** -0.5)

        # Algorithm 3.7 on the inner procedure (w, -j), j >= 1: the absolute test stops at the first
        # j with (2 tau j)^(-1/2) <= eps, the relative test (3.9) never passes (s = 0 with a positive gap)
        pairs = lambda count: ((j, w, numpy.array([-float(j)]), 1.0 / (4.0 * j)) for j in range(1, count + 1))
        for eps in [1e-1, 1e-2]:
            certificate = ptr.TestProximalPairs(w, tau, self.metric_1d, 0.5, pairs(10 ** 6), eps)
            self.assertEqual(certificate.status, "stationary")
            self.assertEqual(certificate.dual_iterations, math.ceil(1.0 / (2.0 * tau * eps * eps) - 1e-9))
            self.assertGreater(certificate.gap, 0.0)
        self.assertEqual(ptr.TestProximalPairs(w, tau, self.metric_1d, 0.5, pairs(10 ** 4)).status, "failed")

        # the dual iteration (5.2) only produces this kind of sequence slowly (R is not Lipschitz,
        # Assumption 5.1 fails), but its gaps still decrease monotonically towards zero
        gaps = [gap for _, _, _, gap in ptr.DualProximalGradientPairs(problem, regularizer.InitialMultiplier(), 1.0, 0, 200)]
        self.assertTrue(all(b < a for a, b in zip(gaps[:-1], gaps[1:])))

    def test_AveragedCandidateExample(self):
        # Section 5.1: q = 2, t = 1, gamma = 1/2, mu0 = 0 gives y0 = 2, mu1 = 1 and the averaged pair (2, 1)
        # with zero Fenchel defect, residual r = 1 and gap 1/2: both terms of (3.2) are needed
        problem = self.__Problem1D(2.0, 1.0)
        j, y_bar, mu, gap = next(ptr.AveragedPrimalCandidates(problem, numpy.zeros(1), 0.5, 1))
        self.assertEqual(j, 1)
        self.assertAlmostEqual(y_bar[0], 2.0)
        self.assertAlmostEqual(mu[0], 1.0)
        self.assertAlmostEqual(problem.FenchelDefect(y_bar, mu), 0.0)
        self.assertAlmostEqual(problem.Residual(y_bar, mu)[0], 1.0)
        self.assertAlmostEqual(gap, 0.5)

    def test_DualIterationRates(self):
        # Theorems 5.3 and 5.4 for the plain iteration (5.2) with gamma t ||T||^2 = 1
        size = 30
        metric, regularizer, exact_prox = self.__WeightedL1(size)
        t = 0.8
        q = 2.0 * self.rng.standard_normal(size)
        problem = ptr.CompositeQuadraticProblem(ptr.ScaledMetricOperator(metric, t), q, regularizer)
        gamma = ptr.DualStepSize(t, ptr.GershgorinOperatorNormSquaredBound(regularizer.G, regularizer.weights, metric.weights))
        lipschitz = float(numpy.max(regularizer.beta)) * math.sqrt(numpy.sum(regularizer.weights))   # L_R in the X norm
        y_star = exact_prox(q, t)
        mu0 = regularizer.InitialMultiplier()
        distance_bound = 2.0 * lipschitz                                                        # ||mu0 - mu*||_X <= 2 L_R
        for j, y, _, gap in ptr.DualProximalGradientPairs(problem, mu0, gamma, 0, 300):
            if j >= 1:
                self.assertLessEqual(metric.Norm(y - y_star), math.sqrt(t / (gamma * j)) * distance_bound + 1e-12)   # (5.5)
            if j >= 2:
                self.assertLessEqual(gap, 4.0 * lipschitz * distance_bound / (gamma * (j - 1)) + 1e-12)               # (5.7)
        for j, _, _, gap in ptr.AveragedPrimalCandidates(problem, mu0, gamma, 300):
            self.assertLessEqual(gap, (math.sqrt(regularizer.InnerX(mu0, mu0)) + lipschitz) ** 2 / (2.0 * gamma * j) + 1e-12)  # (5.11)

    def test_SufficientIterationCounts(self):
        # Corollary 5.5: the a priori counts (5.13)/(5.14) guarantee the relative test (3.9)
        size = 25
        metric, regularizer, exact_prox = self.__WeightedL1(size)
        sigma, t = 0.5, 0.5
        w, riesz_gradient = self.rng.standard_normal(size), self.rng.standard_normal(size)
        q = w - t * riesz_gradient
        problem = ptr.CompositeQuadraticProblem(ptr.ScaledMetricOperator(metric, t), q, regularizer)
        gamma = ptr.DualStepSize(t, ptr.GershgorinOperatorNormSquaredBound(regularizer.G, regularizer.weights, metric.weights))
        lipschitz = float(numpy.max(regularizer.beta)) * math.sqrt(numpy.sum(regularizer.weights))
        p_norm = metric.Norm(exact_prox(q, t) - w)
        eps_gap = sigma ** 2 * p_norm ** 2 / (8.0 * t)

        j_recovered = max(2, math.ceil(1.0 + 4.0 * lipschitz * 2.0 * lipschitz / (gamma * eps_gap)))
        for j, y, _, gap in ptr.DualProximalGradientPairs(problem, regularizer.InitialMultiplier(), gamma, 0, j_recovered):
            pass
        self.assertEqual(j, j_recovered)
        self.assertLessEqual(gap, eps_gap)
        self.assertLessEqual(gap, sigma ** 2 / (2.0 * t) * metric.Norm(y - w) ** 2)

        j_averaged = max(1, math.ceil(2.0 * lipschitz ** 2 / (gamma * eps_gap)))
        for j, y_bar, _, gap in ptr.AveragedPrimalCandidates(problem, regularizer.InitialMultiplier(), gamma, j_averaged):
            pass
        self.assertLessEqual(gap, eps_gap)
        self.assertLessEqual(gap, sigma ** 2 / (2.0 * t) * metric.Norm(y_bar - w) ** 2)

    def test_StationaryGapImpliesAbsoluteTest(self):
        # after Corollary 5.5: at a stationary point a gap <= tau eps^2 / 8 gives U_tau <= eps
        size = 10
        metric, regularizer, _ = self.__WeightedL1(size)
        tau, eps = 1.0, 1e-3
        w = numpy.where(numpy.arange(size) % 2 == 0, 1.0, 0.0)
        mu_star = numpy.where(w > 0.0, regularizer.beta, 0.5 * regularizer.beta)
        riesz_gradient = metric.Solve(-regularizer.ApplyAdjointOperator(mu_star))
        problem = ptr.CompositeQuadraticProblem(ptr.ScaledMetricOperator(metric, tau), w - tau * riesz_gradient, regularizer)
        gamma = ptr.DualStepSize(tau, ptr.GershgorinOperatorNormSquaredBound(regularizer.G, regularizer.weights, metric.weights))
        for _, y, _, gap in ptr.DualProximalGradientPairs(problem, regularizer.InitialMultiplier(), gamma, 0, 100000):
            if gap <= tau * eps ** 2 / 8.0:
                self.assertLessEqual(metric.Norm(y - w) / tau + math.sqrt(2.0 * gap / tau), eps)
                break
        else:
            self.fail("gap tolerance not reached")

    def test_RefinedEstimatesForRecoveredPairs(self):
        # (3.7), Remark 3.5 and the sharper bounds (3.13) after Theorem 3.4
        size = 15
        metric, regularizer, exact_prox = self.__WeightedL1(size)
        sigma, t = 0.5, 0.7
        for _ in range(10):
            w, df = self.rng.standard_normal(size), self.rng.standard_normal(size)
            riesz_gradient = metric.Solve(df)
            q = w - t * riesz_gradient
            problem = ptr.CompositeQuadraticProblem(ptr.ScaledMetricOperator(metric, t), q, regularizer)
            y_star = exact_prox(q, t)

            y, mu = w + self.rng.standard_normal(size), numpy.clip(self.rng.standard_normal(size), -regularizer.beta, regularizer.beta)
            gap, r = problem.Gap(y, mu), problem.Residual(y, mu)
            r_dual = float(numpy.dot(r, metric.Solve(r)))
            self.assertLessEqual(metric.Norm(y - 0.5 * t * metric.Solve(r) - y_star) ** 2, t * gap - 0.25 * t * t * r_dual + 1e-10)   # (3.7)
            s = y - w
            lhs = metric.Norm(s + t * riesz_gradient + t * metric.Solve(regularizer.ApplyAdjointOperator(mu))) ** 2 + 2.0 * t * problem.FenchelDefect(y, mu)
            self.assertAlmostEqual(lhs <= sigma ** 2 * metric.Norm(s) ** 2, gap <= sigma ** 2 / (2.0 * t) * metric.Norm(s) ** 2)    # Remark 3.5

            certificate = ptr.CertifyProximalStep(w, riesz_gradient, t, metric, regularizer, sigma, ptr.GershgorinOperatorNormSquaredBound(regularizer.G, regularizer.weights, metric.weights), regularizer.InitialMultiplier(), ptr.InnerSolverSettings(0, 100000))
            self.assertEqual(certificate.status, "certified")
            s = certificate.step
            self.assertLessEqual(metric.Norm(s - (y_star - w)), sigma / math.sqrt(2.0) * certificate.step_norm + 1e-12)
            decrease = float(numpy.dot(df, s)) + regularizer.ValueAt(w + s) - regularizer.ValueAt(w)
            self.assertLessEqual(decrease, -(1.0 - sigma ** 2 / 2.0) / t * certificate.step_norm ** 2 + 1e-12)   # (3.13)


if __name__ == "__main__":
    kratos_unittest.main()
