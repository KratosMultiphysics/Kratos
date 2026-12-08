import KratosMultiphysics as KM
import KratosMultiphysics.KratosUnittest as KratosUnittest

from KratosMultiphysics.CoSimulationApplication.convergence_accelerators import aitken_complex_two_fields
from KratosMultiphysics.CoSimulationApplication.convergence_accelerators import aitken_complex_modulus
from KratosMultiphysics.CoSimulationApplication.convergence_accelerators import iqnils_complex_two_fields
from KratosMultiphysics.CoSimulationApplication.convergence_accelerators import iqn_imvj_complex_two_fields

import numpy as np


def _Parameters(**values):
    settings = KM.Parameters('{"type" : "dummy"}')
    for key, value in values.items():
        if isinstance(value, bool):
            settings.AddEmptyValue(key).SetBool(value)
        elif isinstance(value, int):
            settings.AddEmptyValue(key).SetInt(value)
        else:
            settings.AddEmptyValue(key).SetDouble(value)
    return settings


def _AffineSequence(n, num_steps, seed=0):
    """Slowly varying complex affine maps x -> J_s x + b_s with a few large
    (non-contractive) eigenvalues, mimicking a harmonic frequency sweep."""
    rng = np.random.default_rng(seed)
    Q, _ = np.linalg.qr(rng.standard_normal((n, n)) + 1j * rng.standard_normal((n, n)))
    lam = np.concatenate([2.0 * np.exp(1j * rng.uniform(0.0, 2.0 * np.pi, 8)) * rng.uniform(0.3, 1.0, 8),
                          0.05 * rng.standard_normal(n - 8)])
    b = rng.standard_normal(n) + 1j * rng.standard_normal(n)
    maps = []
    for s in range(num_steps):
        J = Q @ np.diag(lam * (1.0 + 0.02 * s) * np.exp(0.03j * s)) @ Q.conj().T
        maps.append((J, b * (1.0 + 0.01j * s)))
    return maps


def _Solve(accelerator, maps, rel_tol=1e-10, max_iterations=200):
    """Fixed-point iteration x <- x + dx, dx from the accelerator; returns iterations per step."""
    n = maps[0][1].size
    x = np.zeros(n, dtype=complex)
    iterations = []
    for J, b in maps:
        r_0 = None
        for k in range(max_iterations):
            r = J @ x + b - x
            r_0 = np.linalg.norm(r) if r_0 is None else r_0
            if np.linalg.norm(r) < rel_tol * r_0:
                break
            dx_real, dx_imag = accelerator.UpdateSolution((r.real, r.imag), (x.real, x.imag))
            x = x + dx_real + 1j * dx_imag
        iterations.append(k + 1)
        accelerator.FinalizeSolutionStep()
    return iterations


# 2-dof fixed-point problems G(x) = A x + c x*x + b, with b chosen such that
# x_exact is a fixed point by construction: b = x_exact - A x_exact - c x_exact*x_exact
X_EXACT = np.array([1.0 + 2.0j, -0.5 + 1.0j])

# |eig| = 0.69, 0.75: plain fixed-point iteration converges
A_CONTRACTIVE = np.array([[0.6 + 0.3j, -0.4j],
                          [0.5, -0.2 + 0.5j]])
# |eig| = 1.54, 1.29: plain fixed-point iteration diverges
A_DIVERGENT = np.array([[1.5 + 0.5j, 0.3],
                        [-0.2j, 0.8 - 1.0j]])
# real spectrum: the residual keeps its phase per dof
A_REAL_DIAGONAL = np.diag([0.5, 0.8]).astype(complex)
# weaker coupling for the nonlinear problem, |eig| = 0.42, 0.38
A_NONLINEAR = np.array([[0.4 + 0.2j, 0.1],
                        [-0.1j, 0.3 - 0.2j]])


def _FixedPointMap(A, x_exact, c=0.0):
    b = x_exact - A @ x_exact - c * x_exact**2
    return lambda x: A @ x + c * x**2 + b


def _SolveFixedPoint(accelerator, G, x_exact, x_0=None, rel_tol=1e-12, max_iterations=200):
    """Solves x = G(x) for one solution step; returns the solution and the number of updates."""
    x = np.zeros(x_exact.size, dtype=complex) if x_0 is None else x_0
    accelerator.InitializeSolutionStep()
    for k in range(max_iterations):
        r = G(x) - x
        if np.linalg.norm(r) < rel_tol * np.linalg.norm(x_exact):
            break
        dx_real, dx_imag = accelerator.UpdateSolution((r.real, r.imag), (x.real, x.imag))
        x = x + dx_real + 1j * dx_imag
    accelerator.FinalizeSolutionStep()
    return x, k


class TestComplexConvergenceAccelerators(KratosUnittest.TestCase):

    def test_imvj_first_step_equals_iqnils(self):
        maps = _AffineSequence(40, 1)
        J, b = maps[0]
        ils = iqnils_complex_two_fields.Create(_Parameters(iteration_horizon=50, alpha_real=0.1, alpha_imag=0.1))
        imvj = iqn_imvj_complex_two_fields.Create(_Parameters(iteration_horizon=50, alpha_real=0.1, alpha_imag=0.1))
        x = np.zeros(b.size, dtype=complex)
        for _ in range(10):
            r = J @ x + b - x
            d_ils = ils.UpdateSolution((r.real, r.imag), (x.real, x.imag))
            d_imvj = imvj.UpdateSolution((r.real, r.imag), (x.real, x.imag))
            self.assertVectorAlmostEqual(d_ils[0], d_imvj[0], 12)
            self.assertVectorAlmostEqual(d_ils[1], d_imvj[1], 12)
            x = x + d_ils[0] + 1j * d_ils[1]

    def test_imvj_without_reuse_equals_iqnils(self):
        maps = _AffineSequence(40, 4, seed=1)
        ils = iqnils_complex_two_fields.Create(_Parameters(iteration_horizon=50, alpha_real=0.1, alpha_imag=0.1))
        imvj = iqn_imvj_complex_two_fields.Create(_Parameters(iteration_horizon=50, alpha_real=0.1, alpha_imag=0.1,
                                                              reuse_jacobian=False))
        self.assertEqual(_Solve(ils, maps), _Solve(imvj, maps))

    def test_imvj_reuse_reduces_iterations(self):
        maps = _AffineSequence(60, 6, seed=2)
        ils = iqnils_complex_two_fields.Create(_Parameters(iteration_horizon=50, alpha_real=0.1, alpha_imag=0.1))
        imvj = iqn_imvj_complex_two_fields.Create(_Parameters(iteration_horizon=50, alpha_real=0.1, alpha_imag=0.1))
        iterations_ils = _Solve(ils, maps)
        iterations_imvj = _Solve(imvj, maps)
        self.assertTrue(all(k < 200 for k in iterations_imvj))
        self.assertEqual(iterations_ils[0], iterations_imvj[0])
        self.assertLess(sum(iterations_imvj[1:]), 0.6 * sum(iterations_ils[1:]))

    def test_imvj_size_checks(self):
        imvj = iqn_imvj_complex_two_fields.Create(_Parameters())
        with self.assertRaisesRegex(Exception, "residual fields have different sizes"):
            imvj.UpdateSolution((np.zeros(3), np.zeros(4)), (np.zeros(3), np.zeros(3)))
        with self.assertRaisesRegex(Exception, "residual and solution sizes do not match"):
            imvj.UpdateSolution((np.zeros(3), np.zeros(3)), (np.zeros(4), np.zeros(4)))

    def _CheckSolution(self, x, x_exact, places=10):
        self.assertVectorAlmostEqual(x.real, x_exact.real, places)
        self.assertVectorAlmostEqual(x.imag, x_exact.imag, places)

    def test_2dof_linear_iqn(self):
        # linear problem with n = 2 dofs: IQN recovers the exact Jacobian after
        # one relaxation step and n secant pairs, i.e. converges in n + 1 = 3 updates
        G = _FixedPointMap(A_DIVERGENT, X_EXACT)
        for name, module in [("iqnils", iqnils_complex_two_fields), ("imvj", iqn_imvj_complex_two_fields)]:
            with self.subTest(name):
                x, num_updates = _SolveFixedPoint(module.Create(_Parameters(alpha_real=0.1)), G, X_EXACT)
                self.assertEqual(num_updates, 3)
                self._CheckSolution(x, X_EXACT)

    def test_2dof_linear_imvj_reuses_exact_jacobian(self):
        # the inverse Jacobian from the first step is exact, hence IMVJ solves
        # the second step in a single update while IQN-ILS starts from scratch
        x_exact_steps = [X_EXACT, np.array([-2.0 + 0.5j, 3.0 - 1.0j])]
        ils = iqnils_complex_two_fields.Create(_Parameters(alpha_real=0.1))
        imvj = iqn_imvj_complex_two_fields.Create(_Parameters(alpha_real=0.1))
        x_ils = x_imvj = None
        for x_exact, num_updates_ils, num_updates_imvj in zip(x_exact_steps, [3, 3], [3, 1]):
            G = _FixedPointMap(A_DIVERGENT, x_exact)
            x_ils, k_ils = _SolveFixedPoint(ils, G, x_exact, x_ils)
            x_imvj, k_imvj = _SolveFixedPoint(imvj, G, x_exact, x_imvj)
            self.assertEqual(k_ils, num_updates_ils)
            self.assertEqual(k_imvj, num_updates_imvj)
            self._CheckSolution(x_ils, x_exact)
            self._CheckSolution(x_imvj, x_exact)

    def test_2dof_linear_aitken_two_fields(self):
        G = _FixedPointMap(A_CONTRACTIVE, X_EXACT)
        aitken = aitken_complex_two_fields.Create(_Parameters(init_alpha_real=0.1))
        x, num_updates = _SolveFixedPoint(aitken, G, X_EXACT)
        self.assertLess(num_updates, 200)
        self._CheckSolution(x, X_EXACT)

    def test_2dof_linear_aitken_modulus(self):
        # the modulus-based Aitken only sees |r|, so it is tested on a real
        # spectrum where the phase of the residual does not change
        G = _FixedPointMap(A_REAL_DIAGONAL, X_EXACT)
        aitken = aitken_complex_modulus.Create(_Parameters(init_alpha=0.1))
        x, num_updates = _SolveFixedPoint(aitken, G, X_EXACT)
        self.assertLess(num_updates, 200)
        self._CheckSolution(x, X_EXACT)

    def test_2dof_nonlinear(self):
        G = _FixedPointMap(A_NONLINEAR, X_EXACT, c=0.05)
        accelerators = [
            ("aitken", aitken_complex_two_fields.Create(_Parameters(init_alpha_real=0.1))),
            ("iqnils", iqnils_complex_two_fields.Create(_Parameters(alpha_real=0.1))),
            ("imvj", iqn_imvj_complex_two_fields.Create(_Parameters(alpha_real=0.1)))]
        for name, accelerator in accelerators:
            with self.subTest(name):
                x, num_updates = _SolveFixedPoint(accelerator, G, X_EXACT)
                self.assertLess(num_updates, 200)
                self._CheckSolution(x, X_EXACT)

    def test_2dof_nonlinear_divergent_iqn(self):
        # plain fixed-point iteration diverges, IQN still finds the fixed point
        G = _FixedPointMap(A_DIVERGENT, X_EXACT, c=0.05)
        for name, module in [("iqnils", iqnils_complex_two_fields), ("imvj", iqn_imvj_complex_two_fields)]:
            with self.subTest(name):
                x, num_updates = _SolveFixedPoint(module.Create(_Parameters(alpha_real=0.1)), G, X_EXACT)
                self.assertLess(num_updates, 30)
                self._CheckSolution(x, X_EXACT)


if __name__ == '__main__':
    KratosUnittest.main()
