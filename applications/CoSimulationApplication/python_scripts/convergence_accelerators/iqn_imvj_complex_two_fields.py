import KratosMultiphysics as KM

from KratosMultiphysics.CoSimulationApplication.base_classes.co_simulation_convergence_accelerator import CoSimulationConvergenceAccelerator

from KratosMultiphysics.CoSimulationApplication.co_simulation_tools import (
    cs_print_info,
    SettingsTypeCheck
)

import numpy as np
from collections import deque


def Create(settings):
    SettingsTypeCheck(settings)
    return IQNIMVJComplexTwoFieldsConvergenceAccelerator(settings)


class IQNIMVJComplexTwoFieldsConvergenceAccelerator(CoSimulationConvergenceAccelerator):
    """
    IQN-IMVJ (interface quasi-Newton, inverse multi-vector Jacobian; Lindner et al. 2015)
    for two real Kratos fields treated internally as one complex field.
    Same interface as IQNILSComplexTwoFieldsConvergenceAccelerator.

    Within a step (r = x_tilde - x):
        V  = [r_k - r_{k-1}, ...],  W = [x~_k - x~_{k-1}, ...],  dX = W - V
        c  = lstsq(V, -r_k)                               (as IQN-ILS)
        dx = -B0 r_k + (dX - B0 V) c
    i.e. the inverse-Jacobian approximation B = B0 + (dX - B0 V) V^+.
    B0 = -I gives exactly IQN-ILS (dx = W c + r_k). IMVJ keeps the B of the previous
    step as B0 of the next one, so secant information is carried over steps (e.g.
    frequencies of a harmonic sweep) without choosing a timestep horizon.

    First iteration of a step: dx = alpha r (no previous B) or dx = -B0 r.
    B0 is stored as a dense complex n x n matrix: suited to moderate interface sizes.
    """

    def __init__(self, settings):
        super().__init__(settings)

        iteration_horizon = self.settings["iteration_horizon"].GetInt()

        self.alpha = complex(
            self.settings["alpha_real"].GetDouble(),
            self.settings["alpha_imag"].GetDouble()
        )
        self.reuse_jacobian = self.settings["reuse_jacobian"].GetBool()

        self.R = deque(maxlen=iteration_horizon)
        self.X = deque(maxlen=iteration_horizon)

        self.B0 = None  # inverse-Jacobian approximation of the previous step (None = -I)

    def UpdateSolution(self, r_pair, x_pair):
        r_real = np.asarray(r_pair[0], dtype=float)
        r_imag = np.asarray(r_pair[1], dtype=float)

        x_real = np.asarray(x_pair[0], dtype=float)
        x_imag = np.asarray(x_pair[1], dtype=float)

        if r_real.shape != r_imag.shape:
            raise Exception(
                "IQNIMVJComplexTwoFieldsConvergenceAccelerator: "
                f"residual fields have different sizes: {r_real.shape} and {r_imag.shape}"
            )

        if x_real.shape != x_imag.shape:
            raise Exception(
                "IQNIMVJComplexTwoFieldsConvergenceAccelerator: "
                f"solution fields have different sizes: {x_real.shape} and {x_imag.shape}"
            )

        if r_real.shape != x_real.shape:
            raise Exception(
                "IQNIMVJComplexTwoFieldsConvergenceAccelerator: residual and solution sizes do not match."
            )

        delta_complex = self._ComputeIQNIMVJUpdate(r_real + 1j * r_imag, x_real + 1j * x_imag)

        return np.real(delta_complex), np.imag(delta_complex)

    def _ComputeIQNIMVJUpdate(self, r, x):
        self.R.appendleft(r.copy())
        self.X.appendleft(x + r)  # r = x_tilde - x

        if len(self.R) == 1:
            if self.B0 is None:
                if self.echo_level > 3:
                    cs_print_info(self._ClassName(), "Doing complex relaxation in first iteration with alpha = ", str(self.alpha))
                return self.alpha * r
            if self.echo_level > 3:
                cs_print_info(self._ClassName(), "Using the inverse Jacobian of the previous step")
            return -(self.B0 @ r)

        V, W = self._BuildDifferenceMatrices()

        if self.echo_level > 3:
            cs_print_info(self._ClassName(), "Doing complex IQN-IMVJ update, number of new modes: ", V.shape[1])

        c = np.linalg.lstsq(V, -r, rcond=None)[0]

        if self.B0 is None:
            return W @ c + r  # IQN-ILS

        return -(self.B0 @ r) + (W - V - self.B0 @ V) @ c

    def _BuildDifferenceMatrices(self):
        k = len(self.R) - 1
        V = np.array([self.R[i] - self.R[i + 1] for i in range(k)]).T
        W = np.array([self.X[i] - self.X[i + 1] for i in range(k)]).T
        return V, W

    def FinalizeSolutionStep(self):
        if self.reuse_jacobian and len(self.R) >= 2:
            V, W = self._BuildDifferenceMatrices()
            V_pinv = np.linalg.pinv(V)

            if self.B0 is None:
                if self.echo_level > 0:
                    n = V.shape[0]
                    cs_print_info(self._ClassName(), f"Storing a dense {n} x {n} complex inverse Jacobian ({n * n * 16 / 1e6:.0f} MB)")
                self.B0 = -np.eye(V.shape[0], dtype=complex) + W @ V_pinv
            else:
                self.B0 = self.B0 + (W - V - self.B0 @ V) @ V_pinv

        if self.R and self.X:
            if self.echo_level > 3:
                cs_print_info(self._ClassName(), "Cleaning")
            self.R.clear()
            self.X.clear()

    @classmethod
    def _GetDefaultParameters(cls):
        this_defaults = KM.Parameters("""{
            "iteration_horizon" : 20,
            "alpha_real"        : 0.01,
            "alpha_imag"        : 0.0,
            "reuse_jacobian"    : true
        }""")
        this_defaults.AddMissingParameters(super()._GetDefaultParameters())
        return this_defaults
