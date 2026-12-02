"""Numerics of the proximal trust-region method with relative primal-dual gap certificates.

H. Antil, "Relative Primal-Dual Gap Certificates for Operator-Composite Trust-Region Methods",
arXiv:2609.27348. Equation and algorithm numbers below refer to that paper.

The problem is min_w f(w) + R(G w) on R^n with a metric M (SPD, ||v||_W^2 = v^T M v) and a
regularizer space X = R^m carrying the weighted inner product (x, y)_X = sum_i Omega_i x_i y_i.
Gradients df passed in here are Euclidean (dual) vectors; the Riesz gradient is M^{-1} df.

Uses only numpy/scipy (no Kratos objects), so the numerics can be tested on synthetic problems
without a model part or FE solve.
"""
import itertools
import math
import typing
from dataclasses import dataclass, field

import numpy
import scipy.sparse
import scipy.sparse.linalg


# ---------------------------------------------------------------------------------------------
# Metrics (Riesz maps of W)
# ---------------------------------------------------------------------------------------------
def _ColumnScale(weights: numpy.ndarray, v: numpy.ndarray) -> numpy.ndarray:
    return weights.reshape((-1,) + (1,) * (v.ndim - 1))


class DiagonalMetric:
    """M = diag(weights). Ones give the Euclidean metric, element measures the lumped L2 metric."""
    def __init__(self, weights: numpy.ndarray) -> None:
        self.weights = numpy.asarray(weights, dtype=numpy.float64).ravel()
        if numpy.any(self.weights <= 0.0):
            raise RuntimeError("DiagonalMetric requires strictly positive weights.")

    def Size(self) -> int:
        return self.weights.size

    def Apply(self, v: numpy.ndarray) -> numpy.ndarray:
        return _ColumnScale(self.weights, v) * v

    def Solve(self, v: numpy.ndarray) -> numpy.ndarray:
        return v / _ColumnScale(self.weights, v)

    def Inner(self, a: numpy.ndarray, b: numpy.ndarray) -> float:
        return float(numpy.dot(a, self.weights * b))

    def Norm(self, v: numpy.ndarray) -> float:
        return math.sqrt(max(self.Inner(v, v), 0.0))

    def GetMatrix(self) -> scipy.sparse.csc_matrix:
        return scipy.sparse.diags(self.weights).tocsc()


class SparseMetric:
    """General sparse SPD metric, factorized once (used for the discrete H1 metric)."""
    def __init__(self, matrix: scipy.sparse.spmatrix) -> None:
        self.matrix = scipy.sparse.csc_matrix(matrix)
        self.__lu = scipy.sparse.linalg.splu(self.matrix)

    def Size(self) -> int:
        return self.matrix.shape[0]

    def Apply(self, v: numpy.ndarray) -> numpy.ndarray:
        return self.matrix @ v

    def Solve(self, v: numpy.ndarray) -> numpy.ndarray:
        return self.__lu.solve(numpy.ascontiguousarray(v))

    def Inner(self, a: numpy.ndarray, b: numpy.ndarray) -> float:
        return float(numpy.dot(a, self.matrix @ b))

    def Norm(self, v: numpy.ndarray) -> float:
        return math.sqrt(max(self.Inner(v, v), 0.0))

    def GetMatrix(self) -> scipy.sparse.csc_matrix:
        return self.matrix


def JumpGradientOperator(first: numpy.ndarray, second: numpy.ndarray, face_measures: numpy.ndarray, centroid_distances: numpy.ndarray, number_of_elements: int) -> 'tuple[scipy.sparse.csr_matrix, numpy.ndarray]':
    """Two-point gradient of an element-wise (P0) field across interior faces.

    (G z)_F = (z_K - z_L) / d_KL with weights Omega_F = |F| d_KL, so that
    sum_F Omega_F |(G z)_F| = sum_F |F| |z_K - z_L| (the P0 total variation) and
    G^T Omega G is the two-point finite-volume Laplacian.
    """
    m = first.size
    rows = numpy.repeat(numpy.arange(m), 2)
    cols = numpy.column_stack([first, second]).ravel()
    inv_d = 1.0 / centroid_distances
    vals = numpy.column_stack([inv_d, -inv_d]).ravel()
    G = scipy.sparse.csr_matrix((vals, (rows, cols)), shape=(m, number_of_elements))
    return G, face_measures * centroid_distances


def GraphDifferenceOperator(first: numpy.ndarray, second: numpy.ndarray, edge_weights: numpy.ndarray, number_of_vertices: int, number_of_components: int = 1) -> 'tuple[scipy.sparse.csr_matrix, numpy.ndarray]':
    """Differences of a vertex field across the edges of a graph, per component.

    For the vertex field F with number_of_components = c stored entity-major
    [F_1^1, .., F_1^c, F_2^1, ..], G = kron(D, I_c) with D the edge-vertex incidence (+1 at
    "first", -1 at "second"), and Omega = repeat(edge_weights, c). Then
    sum Omega |G F| = sum_edges w_e sum_k |F_i^k - F_j^k| (anisotropic graph total variation) and
    G^T Omega G is the weighted graph Laplacian acting on each component.
    """
    first = numpy.asarray(first, dtype=numpy.int64).ravel()
    second = numpy.asarray(second, dtype=numpy.int64).ravel()
    edge_weights = numpy.asarray(edge_weights, dtype=numpy.float64).ravel()
    m = first.size
    if second.size != m or edge_weights.size != m:
        raise RuntimeError("GraphDifferenceOperator requires equally sized edge arrays.")
    if number_of_components < 1:
        raise RuntimeError("GraphDifferenceOperator requires at least one component.")
    if m > 0 and (min(first.min(), second.min()) < 0 or max(first.max(), second.max()) >= number_of_vertices):
        raise RuntimeError("GraphDifferenceOperator found vertex indices out of range.")
    rows = numpy.repeat(numpy.arange(m), 2)
    cols = numpy.column_stack([first, second]).ravel()
    vals = numpy.tile(numpy.array([1.0, -1.0]), m)
    D = scipy.sparse.csr_matrix((vals, (rows, cols)), shape=(m, number_of_vertices))
    G = scipy.sparse.csr_matrix(scipy.sparse.kron(D, scipy.sparse.identity(number_of_components), format="csr"))
    return G, numpy.repeat(edge_weights, number_of_components)


def H1Metric(element_measures: numpy.ndarray, G: scipy.sparse.spmatrix, omega: numpy.ndarray, length_scale: float) -> SparseMetric:
    """M = diag|K| + l^2 G^T Omega G. By construction ||G||_{W->X}^2 <= 1/l^2."""
    stiffness = G.T @ scipy.sparse.diags(omega) @ G
    return SparseMetric(scipy.sparse.diags(element_measures) + (length_scale ** 2) * stiffness)


def GershgorinOperatorNormSquaredBound(G: scipy.sparse.spmatrix, omega: numpy.ndarray, metric_weights: numpy.ndarray) -> float:
    """Rigorous upper bound of lambda_max(M^{-1} G^T Omega G) for a diagonal metric M.

    Row sums of D^{-1/2} |G|^T Omega |G| D^{-1/2} bound the spectral radius (Gershgorin),
    which keeps the dual step gamma = 1/(t ||T||^2) admissible without an eigen solve.
    """
    if G.shape[0] == 0:
        return 0.0
    abs_G = abs(scipy.sparse.csr_matrix(G))
    inv_sqrt_d = 1.0 / numpy.sqrt(metric_weights)
    row_sums = inv_sqrt_d * (abs_G.T @ (omega * (abs_G @ inv_sqrt_d)))
    return float(numpy.max(row_sums))


def PowerIterationOperatorNormSquared(G: scipy.sparse.spmatrix, omega: numpy.ndarray, metric, iterations: int = 200, seed: int = 0) -> float:
    """Estimate (from below) of lambda_max(M^{-1} G^T Omega G). Used for checks, not for step sizes."""
    if G.shape[0] == 0:
        return 0.0
    v = numpy.random.default_rng(seed).standard_normal(G.shape[1])
    v /= metric.Norm(v)
    estimate = 0.0
    for _ in range(iterations):
        Gv = G @ v
        estimate = float(numpy.dot(Gv, omega * Gv))
        v = metric.Solve(G.T @ (omega * Gv))
        norm = metric.Norm(v)
        if norm == 0.0:
            return 0.0
        v /= norm
    return estimate


# ---------------------------------------------------------------------------------------------
# Regularizers R on X with the operator G: W -> X
# ---------------------------------------------------------------------------------------------
class Regularizer:
    """R(G w) with X = R^m and (x, y)_X = sum Omega x y. Subclasses give R, R* and prox_{gamma R*}."""
    def __init__(self, operator: scipy.sparse.spmatrix, weights: numpy.ndarray) -> None:
        self.G = scipy.sparse.csr_matrix(operator)
        self.weights = numpy.asarray(weights, dtype=numpy.float64).ravel()
        if self.weights.size != self.G.shape[0]:
            raise RuntimeError("Regularizer weights must match the number of operator rows.")

    def NumberOfRows(self) -> int:
        return self.G.shape[0]

    def ApplyOperator(self, w: numpy.ndarray) -> numpy.ndarray:
        return self.G @ w

    def ApplyAdjointOperator(self, mu: numpy.ndarray) -> numpy.ndarray:
        """The dual vector G^T Omega mu (Banach adjoint T* mu, before the Riesz map)."""
        return self.G.T @ (self.weights * mu)

    def InnerX(self, a: numpy.ndarray, b: numpy.ndarray) -> float:
        return float(numpy.dot(a, self.weights * b))

    def InitialMultiplier(self) -> numpy.ndarray:
        return numpy.zeros(self.NumberOfRows())

    def ValueAt(self, w: numpy.ndarray) -> float:
        return self.Value(self.ApplyOperator(w))

    def Value(self, x: numpy.ndarray) -> float:
        raise NotImplementedError

    def ConjugateValue(self, mu: numpy.ndarray) -> float:
        raise NotImplementedError

    def ProxConjugate(self, mu: numpy.ndarray, gamma: float) -> numpy.ndarray:
        raise NotImplementedError


class ZeroRegularizer(Regularizer):
    """R = 0: the proximal step is exact and every gap vanishes."""
    def __init__(self, size: int) -> None:
        super().__init__(scipy.sparse.csr_matrix((0, size)), numpy.zeros(0))

    def Value(self, x: numpy.ndarray) -> float:
        return 0.0

    def ConjugateValue(self, mu: numpy.ndarray) -> float:
        return 0.0

    def ProxConjugate(self, mu: numpy.ndarray, gamma: float) -> numpy.ndarray:
        return mu


class TotalVariationRegularizer(Regularizer):
    """R(x) = sum_i beta_i Omega_i |x_i|; with the jump operator this is the P0 total variation.

    R* is the indicator of |mu_i| <= beta_i (6.8), hence prox_{gamma R*} is a clip (6.9).
    With G = I it is a weighted l1 norm with the exact soft-threshold prox (used in tests).
    """
    def __init__(self, operator: scipy.sparse.spmatrix, weights: numpy.ndarray, beta: 'typing.Union[float, numpy.ndarray]') -> None:
        super().__init__(operator, weights)
        self.beta = numpy.broadcast_to(numpy.asarray(beta, dtype=numpy.float64), self.weights.shape).copy()
        if numpy.any(self.beta < 0.0):
            raise RuntimeError("Total variation weights must be non-negative.")

    def Value(self, x: numpy.ndarray) -> float:
        return float(numpy.dot(self.beta * self.weights, numpy.abs(x)))

    def ConjugateValue(self, mu: numpy.ndarray) -> float:
        tolerance = 1e-12 * (1.0 + self.beta)
        return 0.0 if numpy.all(numpy.abs(mu) <= self.beta + tolerance) else math.inf

    def ProxConjugate(self, mu: numpy.ndarray, gamma: float) -> numpy.ndarray:
        return numpy.clip(mu, -self.beta, self.beta)


# ---------------------------------------------------------------------------------------------
# Composite quadratic subproblem min_y 1/2 ||y - q||_A^2 + R(G y) and its Fenchel dual
# ---------------------------------------------------------------------------------------------
class ScaledMetricOperator:
    """A = M / t, the quadratic of the proximal-gradient subproblem (2.1)."""
    def __init__(self, metric, t: float) -> None:
        self.metric = metric
        self.t = t

    def Apply(self, v: numpy.ndarray) -> numpy.ndarray:
        return self.metric.Apply(v) / self.t

    def Solve(self, v: numpy.ndarray) -> numpy.ndarray:
        return self.t * self.metric.Solve(v)


class CompositeQuadraticProblem:
    """Primal Psi(y) = 1/2 ||y - q||_A^2 + R(G y), dual D(mu) = (mu, G q)_X - 1/2 ||G^T Omega mu||_{A^{-1}}^2 - R*(mu).

    With A = M/t this is (3.1); with A = H_k it is the model subproblem. Only A v and A^{-1} v are needed.
    """
    def __init__(self, A, q: numpy.ndarray, regularizer: Regularizer) -> None:
        self.A = A
        self.q = q
        self.regularizer = regularizer

    def RecoveredPoint(self, mu: numpy.ndarray) -> numpy.ndarray:
        return self.q - self.A.Solve(self.regularizer.ApplyAdjointOperator(mu))

    def PrimalValue(self, y: numpy.ndarray) -> float:
        d = y - self.q
        return 0.5 * float(numpy.dot(d, self.A.Apply(d))) + self.regularizer.ValueAt(y)

    def DualValue(self, mu: numpy.ndarray) -> float:
        v = self.regularizer.ApplyAdjointOperator(mu)
        return self.regularizer.InnerX(mu, self.regularizer.ApplyOperator(self.q)) - 0.5 * float(numpy.dot(v, self.A.Solve(v))) - self.regularizer.ConjugateValue(mu)

    def FenchelDefect(self, y: numpy.ndarray, mu: numpy.ndarray) -> float:
        """eps_R = R(G y) + R*(mu) - (mu, G y)_X >= 0, see (3.2) and (3.8)."""
        conjugate = self.regularizer.ConjugateValue(mu)
        if math.isinf(conjugate):
            return math.inf
        x = self.regularizer.ApplyOperator(y)
        return max(self.regularizer.Value(x) + conjugate - self.regularizer.InnerX(mu, x), 0.0)

    def Residual(self, y: numpy.ndarray, mu: numpy.ndarray) -> numpy.ndarray:
        """r = A (y - q) + G^T Omega mu, the dual vector in (3.2); zero for recovered pairs."""
        return self.A.Apply(y - self.q) + self.regularizer.ApplyAdjointOperator(mu)

    def Gap(self, y: numpy.ndarray, mu: numpy.ndarray, recovered: bool = False) -> float:
        """Primal-dual gap (3.2) = eps_R + 1/2 ||r||_{A^{-1}}^2. Set recovered=True only if y = RecoveredPoint(mu)."""
        defect = self.FenchelDefect(y, mu)
        if recovered or math.isinf(defect):
            return defect
        r = self.Residual(y, mu)
        return defect + 0.5 * max(float(numpy.dot(r, self.A.Solve(r))), 0.0)


def DualProximalGradientPairs(problem: CompositeQuadraticProblem, mu0: numpy.ndarray, gamma: float, max_accelerated_iterations: int, max_iterations: int) -> 'typing.Iterator[tuple[int, numpy.ndarray, numpy.ndarray, float]]':
    """Yields (j, y^j, mu^j, gap) for the recovered pairs of the dual proximal-gradient iteration (5.2).

    The first max_accelerated_iterations updates use FISTA extrapolation (Beck-Teboulle, as in
    Section 7.1); later updates are the plain iteration (5.2) for which Theorem 5.3 holds.
    The gaps are a-posteriori certificates, so the acceleration never invalidates a test.
    y is affine in mu, so the extrapolated recovered point costs no extra A^{-1} solve.
    """
    regularizer = problem.regularizer
    mu = regularizer.ProxConjugate(numpy.asarray(mu0, dtype=numpy.float64), gamma)
    y = problem.RecoveredPoint(mu)
    yield 0, y, mu, problem.Gap(y, mu, recovered=True)

    theta = 1.0
    nu, y_nu = mu, y
    for j in range(1, max_iterations + 1):
        accelerated = j <= max_accelerated_iterations
        base_mu, base_y = (nu, y_nu) if accelerated else (mu, y)
        mu_new = regularizer.ProxConjugate(base_mu + gamma * regularizer.ApplyOperator(base_y), gamma)
        y_new = problem.RecoveredPoint(mu_new)
        if j < max_accelerated_iterations:
            theta_new = 0.5 * (1.0 + math.sqrt(1.0 + 4.0 * theta * theta))
            c = (theta - 1.0) / theta_new
            nu, y_nu = mu_new + c * (mu_new - mu), y_new + c * (y_new - y)
            theta = theta_new
        mu, y = mu_new, y_new
        yield j, y, mu, problem.Gap(y, mu, recovered=True)


def AveragedPrimalCandidates(problem: CompositeQuadraticProblem, mu0: numpy.ndarray, gamma: float, max_iterations: int) -> 'typing.Iterator[tuple[int, numpy.ndarray, numpy.ndarray, float]]':
    """Yields (j, ybar^j, mu^j, gap) for the averaged candidate (5.10) of the plain iteration (5.2), j >= 1.

    The residual r of these pairs need not vanish, so the full gap (3.2) is used (Theorem 5.4).
    """
    regularizer = problem.regularizer
    mu = regularizer.ProxConjugate(numpy.asarray(mu0, dtype=numpy.float64), gamma)
    y = problem.RecoveredPoint(mu)
    y_sum = numpy.zeros_like(y)
    for j in range(1, max_iterations + 1):
        y_sum += y
        mu = regularizer.ProxConjugate(mu + gamma * regularizer.ApplyOperator(y), gamma)
        y = problem.RecoveredPoint(mu)
        y_bar = y_sum / j
        yield j, y_bar, mu, problem.Gap(y_bar, mu)


# ---------------------------------------------------------------------------------------------
# Certificates: Algorithm 3.7 and the relative test (3.9)
# ---------------------------------------------------------------------------------------------
@dataclass
class InnerSolverSettings:
    max_accelerated_iterations: int = 1000
    max_iterations: int = 100000


@dataclass
class ProximalCertificate:
    status: str                      # "stationary", "certified" or "failed"
    t: float
    step: numpy.ndarray              # s = y - w
    step_norm: float
    multiplier: numpy.ndarray
    gap: float
    stationarity_bound: float        # U_tau (3.14), only meaningful for the reference call
    dual_iterations: int


def DualStepSize(t: float, operator_norm_squared: float) -> float:
    """gamma with gamma t ||T||^2 <= 1 (Section 5)."""
    return 1.0 / (t * operator_norm_squared) if operator_norm_squared > 0.0 else 1.0


def TestProximalPairs(w: numpy.ndarray, t: float, metric, sigma: float, pairs: 'typing.Iterable[tuple[int, numpy.ndarray, numpy.ndarray, float]]', stationarity_tolerance: 'typing.Optional[float]' = None) -> ProximalCertificate:
    """Tests of Algorithm 3.7 on the pairs (j, y, mu, gap) of any inner procedure (Assumption 3.6).

    With a stationarity tolerance each pair is first tested with the absolute bound U_t (3.14);
    otherwise (and if that fails) with the relative test (3.9) for s = y - w.
    """
    relative_factor = sigma * sigma / (2.0 * t)
    j, y, mu, gap, bound = 0, w, None, math.inf, math.inf
    for j, y, mu, gap in pairs:
        step = y - w
        step_norm = metric.Norm(step)
        if stationarity_tolerance is not None:
            bound = step_norm / t + math.sqrt(2.0 * gap / t)
            if bound <= stationarity_tolerance:
                return ProximalCertificate("stationary", t, step, step_norm, mu, gap, bound, j)
        if step_norm > 0.0 and gap <= relative_factor * step_norm * step_norm:
            return ProximalCertificate("certified", t, step, step_norm, mu, gap, bound, j)
    return ProximalCertificate("failed", t, y - w, metric.Norm(y - w), mu, gap, bound, j)


def CertifyProximalStep(w: numpy.ndarray, riesz_gradient: numpy.ndarray, t: float, metric, regularizer: Regularizer, sigma: float, operator_norm_squared: float, mu0: numpy.ndarray, inner_settings: InnerSolverSettings, stationarity_tolerance: 'typing.Optional[float]' = None) -> ProximalCertificate:
    """Relative certificate (3.9) for p(w; t) from the dual proximal-gradient pairs (5.2).

    With a stationarity tolerance this is Algorithm 3.7 (t = tau), which first tests the pair
    (w, mu0) with its full gap, so a good multiplier certifies stationarity without dual updates.
    """
    problem = CompositeQuadraticProblem(ScaledMetricOperator(metric, t), w - t * riesz_gradient, regularizer)
    gamma = DualStepSize(t, operator_norm_squared)
    pairs = DualProximalGradientPairs(problem, mu0, gamma, inner_settings.max_accelerated_iterations, inner_settings.max_iterations)
    if stationarity_tolerance is not None:
        mu_start = regularizer.ProxConjugate(numpy.asarray(mu0, dtype=numpy.float64), gamma)
        pairs = itertools.chain([(0, w, mu_start, problem.Gap(w, mu_start))], pairs)
    return TestProximalPairs(w, t, metric, sigma, pairs, stationarity_tolerance)


@dataclass
class CauchyResult:
    status: str                      # "certified" or "failed"
    certificate: 'typing.Optional[ProximalCertificate]'
    prox_calls: int
    dual_iterations: int


def CauchySearch(w: numpy.ndarray, riesz_gradient: numpy.ndarray, metric, regularizer: Regularizer, radius: float, curvature_bound: float, tau: float, sigma: float, zeta: float, operator_norm_squared: float, mu0: numpy.ndarray, inner_settings: InnerSolverSettings, reference_certificate: 'typing.Optional[ProximalCertificate]' = None, max_reductions: int = 100) -> CauchyResult:
    """Geometric Cauchy search (Algorithm 4.1).

    Starts at t = min(tau, (1-sigma)/(1+b_k)) and reduces t by zeta until the certified step lies in
    the trust region. The tau-certificate of Algorithm 3.7 is reused when the first t equals tau.
    """
    t = min(tau, (1.0 - sigma) / (1.0 + curvature_bound))
    prox_calls, dual_iterations = 0, 0
    mu = mu0
    certificate = None
    for _ in range(max_reductions):
        if reference_certificate is not None and reference_certificate.status == "certified" and t == reference_certificate.t:
            certificate = reference_certificate
        else:
            certificate = CertifyProximalStep(w, riesz_gradient, t, metric, regularizer, sigma, operator_norm_squared, mu, inner_settings)
            prox_calls += 1
            dual_iterations += certificate.dual_iterations
        if certificate.status != "certified":
            return CauchyResult("failed", certificate, prox_calls, dual_iterations)
        mu = certificate.multiplier
        if certificate.step_norm <= radius:
            return CauchyResult("certified", certificate, prox_calls, dual_iterations)
        t *= zeta
    return CauchyResult("failed", certificate, prox_calls, dual_iterations)


# ---------------------------------------------------------------------------------------------
# Models B_k (as coordinate matrices H = M B, self-adjoint in W)
#
# A model provides HasCurvature(), ApplyH(v), NormBounds() -> (lambda_min, lambda_max) of B (an upper
# bound b_k >= ||B_k|| is enough for lambda_max), Update(s, dy) with the accepted step and the change of
# the Euclidean gradient, NewIterate(w, df) at every new iterate, and GetRepresentation(), which returns
# H = S + U C U^T (S sparse SPD, C small and invertible) for the model step.
# ---------------------------------------------------------------------------------------------
@dataclass
class ModelRepresentation:
    S: scipy.sparse.spmatrix
    U: numpy.ndarray
    C_inverse: numpy.ndarray


class ZeroModel:
    def HasCurvature(self) -> bool:
        return False

    def ApplyH(self, v: numpy.ndarray) -> numpy.ndarray:
        return numpy.zeros_like(v)

    def NormBounds(self) -> 'tuple[float, float]':
        return 0.0, 0.0

    def Update(self, s: numpy.ndarray, dy: numpy.ndarray) -> bool:
        return False

    def NewIterate(self, w: numpy.ndarray, gradient: numpy.ndarray) -> None:
        pass


class LBFGSModel:
    """Compact limited-memory BFGS model in the W metric (Byrd, Nocedal, Schnabel 1994).

    Secant pairs (s, dy) with dy the change of the Euclidean gradient satisfy H s = dy for
    H = M B, starting from H0 = delta M. "secant" scaling uses delta = s^T dy / ||s||_W^2 of the
    newest pair (long steps in unexplored directions), "inverse_secant" ||dy||_{W*}^2 / s^T dy.
    Pairs with s^T dy <= min_curvature ||s||_W^2 are skipped (H stays SPD) and the oldest pairs are
    dropped while ||B||_W > max_curvature (uniform b_max of Section 4).
    """
    def __init__(self, metric, memory: int, min_curvature: float, max_curvature: float, initial_scaling: str = "secant") -> None:
        if initial_scaling not in ["secant", "inverse_secant"]:
            raise RuntimeError(f"Unsupported L-BFGS initial scaling \"{initial_scaling}\". Supported: secant, inverse_secant.")
        self.metric = metric
        self.memory = memory
        self.min_curvature = min_curvature
        self.max_curvature = max_curvature
        self.initial_scaling = initial_scaling
        self.__pairs: 'list[tuple[numpy.ndarray, numpy.ndarray, numpy.ndarray]]' = [] # (s, dy, M^{-1} dy)
        self.__bounds = (0.0, 0.0)

    def HasCurvature(self) -> bool:
        return len(self.__pairs) > 0

    def NumberOfPairs(self) -> int:
        return len(self.__pairs)

    def NormBounds(self) -> 'tuple[float, float]':
        return self.__bounds

    def NewIterate(self, w: numpy.ndarray, gradient: numpy.ndarray) -> None:
        pass

    def Update(self, s: numpy.ndarray, dy: numpy.ndarray) -> bool:
        ss = self.metric.Inner(s, s)
        sy = float(numpy.dot(s, dy))
        if ss <= 0.0 or sy <= self.min_curvature * ss:
            return False
        self.__pairs.append((s.copy(), dy.copy(), self.metric.Solve(dy)))
        if len(self.__pairs) > self.memory:
            self.__pairs.pop(0)
        self.__Rebuild()
        while self.__pairs and self.__bounds[1] > self.max_curvature:
            self.__pairs.pop(0)
            self.__Rebuild()
        return self.HasCurvature()

    def ApplyH(self, v: numpy.ndarray) -> numpy.ndarray:
        if not self.__pairs:
            return numpy.zeros_like(v)
        return self.__delta * self.metric.Apply(v) - self.__Psi @ numpy.linalg.solve(self.__N, self.__Psi.T @ v)

    def SolveH(self, v: numpy.ndarray) -> numpy.ndarray:
        """H^{-1} v by the two-loop recursion with H0^{-1} = M^{-1}/delta."""
        q = numpy.array(v, dtype=numpy.float64, copy=True)
        alphas = []
        for s, dy, _ in reversed(self.__pairs):
            rho = 1.0 / float(numpy.dot(s, dy))
            alpha = rho * float(numpy.dot(s, q))
            q -= alpha * dy
            alphas.append((rho, alpha))
        r = self.metric.Solve(q) / self.__delta
        for (s, dy, _), (rho, alpha) in zip(self.__pairs, reversed(alphas)):
            beta = rho * float(numpy.dot(dy, r))
            r += s * (alpha - beta)
        return r

    def GetRepresentation(self) -> ModelRepresentation:
        return ModelRepresentation(self.__delta * self.metric.GetMatrix(), self.__Psi, -self.__N)

    def __Rebuild(self) -> None:
        if not self.__pairs:
            self.__bounds = (0.0, 0.0)
            return
        S = numpy.column_stack([p[0] for p in self.__pairs])
        Y = numpy.column_stack([p[1] for p in self.__pairs])
        YW = numpy.column_stack([p[2] for p in self.__pairs])
        s_last, y_last, yw_last = self.__pairs[-1]
        if self.initial_scaling == "secant":
            delta = float(numpy.dot(s_last, y_last)) / self.metric.Inner(s_last, s_last)
        else:
            delta = float(numpy.dot(y_last, yw_last)) / float(numpy.dot(s_last, y_last))
        self.__delta = min(max(delta, self.min_curvature), self.max_curvature)

        MS = self.metric.Apply(S)
        SY = S.T @ Y
        L = numpy.tril(SY, -1)
        self.__N = numpy.block([[self.__delta * (S.T @ MS), L], [L.T, -numpy.diag(numpy.diag(SY))]])
        self.__Psi = numpy.hstack([self.__delta * MS, Y])

        # H - delta M has its range in M span[S, M^{-1}Y], so Rayleigh-Ritz on that span is exact.
        Z = numpy.hstack([S, YW])
        gram = Z.T @ numpy.hstack([MS, Y])
        gram = 0.5 * (gram + gram.T)
        evals, evecs = numpy.linalg.eigh(gram)
        keep = evals > 1e-12 * max(evals.max(), 1e-300)
        Q = Z @ (evecs[:, keep] / numpy.sqrt(evals[keep]))
        small = Q.T @ self.ApplyH(Q)
        ritz = numpy.linalg.eigvalsh(0.5 * (small + small.T))
        if Q.shape[1] < S.shape[0]:
            ritz = numpy.append(ritz, self.__delta)
        self.__bounds = (float(ritz.min()), float(ritz.max()))


def PredictedReduction(w: numpy.ndarray, d: numpy.ndarray, gradient: numpy.ndarray, model, regularizer: Regularizer, regularizer_value_at_w: float) -> float:
    """pred_k(d) = m_k(0) - m_k(d) of (4.1); gradient is the Euclidean df, so (grad f, d)_W = df . d."""
    return -(float(numpy.dot(gradient, d)) + 0.5 * float(numpy.dot(d, model.ApplyH(d))) + regularizer.ValueAt(w + d) - regularizer_value_at_w)


@dataclass
class ModelStepResult:
    step: numpy.ndarray
    multiplier: numpy.ndarray
    iterations: int


class _SparseLowRankSolver:
    """Solves (A + U C U^T) x = r for sparse SPD-like A and small invertible C^{-1} (sparse LU + Woodbury)."""
    def __init__(self, A: scipy.sparse.spmatrix, U: numpy.ndarray, C_inverse: numpy.ndarray) -> None:
        self.U = U
        self.lu = scipy.sparse.linalg.splu(A.tocsc())
        if U.shape[1] > 0:
            self.A_inv_U = self.lu.solve(numpy.ascontiguousarray(U))
            self.capacitance = C_inverse + U.T @ self.A_inv_U

    def Solve(self, r: numpy.ndarray) -> numpy.ndarray:
        z = self.lu.solve(r)
        if self.U.shape[1] > 0:
            z -= self.A_inv_U @ numpy.linalg.solve(self.capacitance, self.U.T @ z)
        return z


def ModelStep(w: numpy.ndarray, gradient: numpy.ndarray, model, regularizer: Regularizer, metric, operator_norm_squared: float, mu0: numpy.ndarray, max_iterations: int, relative_tolerance: float) -> ModelStepResult:
    """Approximate minimizer d of the convex model m_k(d) = df.d + 1/2 d^T H d + sum_F c_F |x_F|, x = G(w + d).

    Primal barrier (interior-point) method on the equivalent QP with t_F >= |x_F|: for a barrier
    parameter kappa the optimal t_F is explicit, so the barrier problem is a smooth convex problem in d
    with h'(x) = c x / t and h''(x) = c^2 kappa / ((kappa + r) r), r = sqrt(kappa^2 + c^2 x^2).
    Each Newton system H + G^T diag(h'') G is sparse plus the low-rank part of H (sparse LU +
    Woodbury), so ill conditioned models (e.g. H ~ alpha I + low rank) are handled robustly, which
    first-order splittings are not. kappa is reduced until the duality gap 2 m kappa is at most
    relative_tolerance times the model reduction (cf. the conic solve in Section 7.1).
    mu = beta x / t is a strictly feasible dual estimate. No certificate is needed because (4.5)
    only compares predicted reductions.
    """
    representation = model.GetRepresentation()
    U = representation.U
    C = numpy.linalg.inv(representation.C_inverse) if U.shape[1] > 0 else numpy.zeros((0, 0))
    G, omega = regularizer.G, regularizer.weights
    beta = getattr(regularizer, "beta", numpy.zeros(G.shape[0]))
    c = beta * omega
    active = c > 0.0
    number_of_inequalities = 2 * int(numpy.count_nonzero(active))
    Gw = G @ w

    def ApplyH(v: numpy.ndarray) -> numpy.ndarray:
        return representation.S @ v + (U @ (C @ (U.T @ v)) if U.shape[1] > 0 else 0.0)

    def Barrier(d: numpy.ndarray, kappa: float) -> 'tuple[float, numpy.ndarray, numpy.ndarray, numpy.ndarray]':
        x = Gw + G @ d
        r = numpy.sqrt(kappa * kappa + (c * x) ** 2)
        t = numpy.where(active, (kappa + r) / numpy.where(active, c, 1.0), numpy.abs(x))
        value = float(numpy.dot(gradient, d)) + 0.5 * float(numpy.dot(d, ApplyH(d)))
        value += float(numpy.sum(c[active] * t[active] - kappa * numpy.log(2.0 * kappa * t[active] / c[active])))
        first = numpy.where(active, c * x / numpy.where(active, t, 1.0), 0.0)
        second = numpy.where(active, c * c * kappa / ((kappa + r) * r), 0.0)
        return value, x, first, second

    def ModelValue(d: numpy.ndarray) -> float:
        return float(numpy.dot(gradient, d)) + 0.5 * float(numpy.dot(d, ApplyH(d))) + float(numpy.dot(c, numpy.abs(Gw + G @ d)))

    d = numpy.zeros_like(w)
    model_at_zero = ModelValue(d)
    # initial kappa from the size of the nonsmooth term and of the quadratic decrease
    newton_decrease = 0.5 * float(numpy.dot(gradient, _SparseLowRankSolver(representation.S, U, representation.C_inverse).Solve(gradient)))
    kappa = max(float(numpy.dot(c, numpy.abs(Gw))), abs(newton_decrease), 1e-300) / max(number_of_inequalities, 1)
    newton_iterations = 0
    while newton_iterations < max_iterations:
        value, x, first, second = Barrier(d, kappa)
        for _ in range(50):
            residual = gradient + ApplyH(d) + G.T @ first
            solver = _SparseLowRankSolver(representation.S + G.T @ scipy.sparse.diags(second) @ G, U, representation.C_inverse)
            direction = -solver.Solve(residual)
            newton_iterations += 1
            decrement = -float(numpy.dot(residual, direction))
            if decrement <= 1e-3 * max(number_of_inequalities * kappa, 1e-14 * abs(value)) or newton_iterations >= max_iterations:
                break
            step = 1.0
            while True:
                trial_value, trial_x, trial_first, trial_second = Barrier(d + step * direction, kappa)
                if trial_value <= value - 0.25 * step * decrement or step < 1e-12:
                    break
                step *= 0.5
            d = d + step * direction
            value, x, first, second = trial_value, trial_x, trial_first, trial_second
        reduction = model_at_zero - ModelValue(d)
        if number_of_inequalities * kappa <= relative_tolerance * max(reduction, 0.0) or number_of_inequalities == 0:
            break
        kappa *= 0.2

    t = numpy.where(active, (kappa + numpy.sqrt(kappa * kappa + (c * x) ** 2)) / numpy.where(active, c, 1.0), 1.0)
    return ModelStepResult(d, numpy.where(active, beta * x / t, 0.0), newton_iterations)


# ---------------------------------------------------------------------------------------------
# Trust region
# ---------------------------------------------------------------------------------------------
@dataclass
class TrustRegionSettings:
    eta_1: float = 0.1
    eta_2: float = 0.75
    gamma_c: float = 0.5
    gamma_e: float = 2.0
    max_radius: float = 1e3


def UpdateRadius(rho: float, radius: float, settings: TrustRegionSettings) -> 'tuple[bool, float]':
    """Step 4 of Algorithm 4.3. Returns (accepted, new radius)."""
    if rho < settings.eta_1:
        return False, settings.gamma_c * radius
    if rho < settings.eta_2:
        return True, radius
    return True, min(settings.gamma_e * radius, settings.max_radius)


@dataclass
class ProximalTrustRegionSettings:
    tau: float = 1.0
    sigma: float = 0.5
    zeta: float = 0.5
    stationarity_tolerance: float = 1e-6
    inner: InnerSolverSettings = field(default_factory=InnerSolverSettings)
    model_step_enabled: bool = True
    model_step_max_iterations: int = 200
    model_step_relative_tolerance: float = 1e-2


@dataclass
class DualWarmStart:
    proximal: numpy.ndarray
    model: numpy.ndarray


@dataclass
class TrialStep:
    status: str                      # "ok" or "failed"
    step: numpy.ndarray
    predicted_reduction: float
    cauchy_t: float
    prox_calls: int
    dual_iterations: int
    model_step_used: bool
    model_step_iterations: int


def ComputeTrialStep(w: numpy.ndarray, gradient: numpy.ndarray, riesz_gradient: numpy.ndarray, metric, regularizer: Regularizer, model, radius: float, operator_norm_squared: float, settings: ProximalTrustRegionSettings, warm_start: DualWarmStart, reference_certificate: 'typing.Optional[ProximalCertificate]' = None, model_step_cache: 'typing.Optional[dict]' = None) -> TrialStep:
    """Step 2 of Algorithm 4.3: Cauchy step (Algorithm 4.1), optionally replaced by the scaled
    model step when it predicts at least the same reduction (4.5) with nu = 1.

    The unscaled model step depends only on the iterate and the model, so a dict passed as
    model_step_cache (one per iterate) avoids solving the model again after a rejected trial."""
    _, curvature_bound = model.NormBounds()
    regularizer_value = regularizer.ValueAt(w)
    cauchy = CauchySearch(w, riesz_gradient, metric, regularizer, radius, curvature_bound, settings.tau, settings.sigma, settings.zeta, operator_norm_squared, warm_start.proximal, settings.inner, reference_certificate)
    if cauchy.status != "certified":
        return TrialStep("failed", numpy.zeros_like(w), 0.0, math.nan, cauchy.prox_calls, cauchy.dual_iterations, False, 0)
    warm_start.proximal = cauchy.certificate.multiplier

    step = cauchy.certificate.step
    pred = PredictedReduction(w, step, gradient, model, regularizer, regularizer_value)
    model_step_used, model_step_iterations = False, 0
    if settings.model_step_enabled and model.HasCurvature():
        if model_step_cache is not None and "result" in model_step_cache:
            result = model_step_cache["result"]
        else:
            result = ModelStep(w, gradient, model, regularizer, metric, operator_norm_squared, warm_start.model, settings.model_step_max_iterations, settings.model_step_relative_tolerance)
            warm_start.model = result.multiplier
            model_step_iterations = result.iterations
            if model_step_cache is not None:
                model_step_cache["result"] = result
        model_norm = metric.Norm(result.step)
        if model_norm > 0.0:
            scaled = result.step * min(1.0, radius / model_norm)
            scaled_pred = PredictedReduction(w, scaled, gradient, model, regularizer, regularizer_value)
            if scaled_pred >= pred:
                step, pred, model_step_used = scaled, scaled_pred, True

    return TrialStep("ok", step, pred, cauchy.certificate.t, cauchy.prox_calls, cauchy.dual_iterations, model_step_used, model_step_iterations)
