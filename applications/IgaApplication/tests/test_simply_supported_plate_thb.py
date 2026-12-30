import KratosMultiphysics as KM
import KratosMultiphysics.KratosUnittest as KratosUnittest

from thb_test_utilities import RefinementInputs, RunAnalysis

import numpy as np

# Simply supported square plate [0, a]^2 under uniform load q (Kirchhoff plate, Navier solution).
# Two cubic patches (x < 2.5 and x > 2.5) coupled weakly by CouplingPenaltyCondition (displacement
# and rotation); all four edges are supported weakly by SupportPenaltyCondition (u = 0, which equals
# the simple support since the in-plane displacements vanish for transverse loading).
# The local refinement follows the supported edges with changing levels along each edge, and the
# two patches meet with non-matching refinements at the interface.
A = 10.0
X_INTERFACE = 2.5
E = 1.0e6
NU = 0.3
THICKNESS = 0.1
Q = 1.0
D = E * THICKNESS**3 / (12 * (1 - NU**2))

FOLDER = "simply_supported_plate_thb_test/"
PROJECT_PARAMETERS = FOLDER + "simply_supported_plate_thb_project_parameters.json"
# the only refinement input: both patches, levels 1 and 2 along the supported edges; all regions
# lie on the base knots, so that they mean the same for h, p and k (p adds no knots)
LOCAL_REFINEMENT = FOLDER + "simply_supported_plate_thb_local_refinement.json"

# sample points, symmetric w.r.t. y = a / 2
SAMPLE_X = (0.5, 1.0, 2.5, 4.0, 5.0, 8.0, 9.5)
SAMPLE_Y = (0.3, 1.0, 3.0, 5.0, 7.0, 9.0, 9.7)
SUPPORT_POINTS = [(0.0, 3.0), (0.0, 9.5), (1.0, 0.0), (5.0, 0.0), (9.9, 10.0), (10.0, 4.0), (10.0, 9.8)]


def NavierDeflection(x, y, number_of_terms=401):
    m = np.arange(1, number_of_terms + 1, 2)
    M, N = np.meshgrid(m, m, indexing="ij")
    terms = np.sin(M * np.pi * x / A) * np.sin(N * np.pi * y / A) / (M * N * ((M / A)**2 + (N / A)**2)**2)
    return -16 * Q / (np.pi**6 * D) * terms.sum()


def _Deflection(model, brep_id, u, v):
    model_part = model["IgaModelPart"]
    node_ids, N = model_part.GetGeometry(brep_id).EvaluateShapeFunctionsAtLocalCoordinates(KM.Array3([u, v, 0.0]), 0)
    return sum(N_i * model_part.GetNode(node_id).GetSolutionStepValue(KM.DISPLACEMENT_Z) for N_i, node_id in zip(N, node_ids))


def _DeflectionAt(model, x, y):
    if x <= X_INTERFACE:
        return _Deflection(model, 2, x / X_INTERFACE, y / A)
    return _Deflection(model, 3, (x - X_INTERFACE) / (A - X_INTERFACE), y / A)


def _Results(model):
    return {
        "field": {(x, y): _DeflectionAt(model, x, y) for x in SAMPLE_X for y in SAMPLE_Y},
        "supports": [_DeflectionAt(model, x, y) for x, y in SUPPORT_POINTS],
        # deflection on both sides of the interface
        "interface": [(_Deflection(model, 2, 1.0, y / A), _Deflection(model, 3, 0.0, y / A)) for y in SAMPLE_Y]}


class _SimplySupportedPlateTHBTests:
    """Checks for one THB refinement method ("h", "p" or "k"), see the subclasses below."""

    refinement_method = None

    @classmethod
    def setUpClass(cls):
        inputs = RefinementInputs(LOCAL_REFINEMENT)
        try:
            m = cls.refinement_method
            cls.uniform = _Results(RunAnalysis(PROJECT_PARAMETERS, refinements_file_name=inputs.UniformRefinement(m, 1)))
            cls.thb_full = _Results(RunAnalysis(PROJECT_PARAMETERS, local_ref_file_name=inputs.FullRefinement(m, 1)))
            cls.thb_local = _Results(RunAnalysis(PROJECT_PARAMETERS, local_ref_file_name=inputs.LocalRefinement(m)))
        finally:
            inputs.Cleanup()
        cls.w_max = abs(NavierDeflection(A / 2, A / 2))

    def test_thb_full_refinement_equals_uniform_refinement(self):
        # same spline space on both patches, including the weak supports and the coupling
        for key, w_uniform in self.uniform["field"].items():
            self.assertAlmostEqual(self.thb_full["field"][key], w_uniform, delta=1e-6 * self.w_max)

    def test_thb_local_refinement_navier(self):
        for (x, y), w in self.thb_local["field"].items():
            self.assertAlmostEqual(w, NavierDeflection(x, y), delta=1e-3 * self.w_max)

    def test_thb_local_refinement_weak_supports(self):
        for w in self.thb_local["supports"]:
            self.assertLess(abs(w), 1e-6 * self.w_max)

    def test_thb_local_refinement_weak_coupling(self):
        for w_left, w_right in self.thb_local["interface"]:
            self.assertAlmostEqual(w_left, w_right, delta=1e-6 * self.w_max)

    def test_thb_local_refinement_symmetry(self):
        # geometry, load and refinement are symmetric w.r.t. y = a / 2 (round-off amplified by the penalty factors)
        field = self.thb_local["field"]
        for (x, y), w in field.items():
            self.assertAlmostEqual(w, field[x, SAMPLE_Y[len(SAMPLE_Y) - 1 - SAMPLE_Y.index(y)]], delta=1e-7 * self.w_max)


@KratosUnittest.skipIfApplicationsNotAvailable("LinearSolversApplication")
class TestSimplySupportedPlateTHBHRefinement(_SimplySupportedPlateTHBTests, KratosUnittest.TestCase):
    refinement_method = "h"


@KratosUnittest.skipIfApplicationsNotAvailable("LinearSolversApplication")
class TestSimplySupportedPlateTHBPRefinement(_SimplySupportedPlateTHBTests, KratosUnittest.TestCase):
    refinement_method = "p"


@KratosUnittest.skipIfApplicationsNotAvailable("LinearSolversApplication")
class TestSimplySupportedPlateTHBKRefinement(_SimplySupportedPlateTHBTests, KratosUnittest.TestCase):
    refinement_method = "k"


if __name__ == '__main__':
    KratosUnittest.main()
