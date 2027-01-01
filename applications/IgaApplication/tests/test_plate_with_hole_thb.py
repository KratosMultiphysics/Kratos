import KratosMultiphysics as KM
import KratosMultiphysics.KratosUnittest as KratosUnittest

from thb_test_utilities import RefinementInputs, RunAnalysis

import numpy as np

# Square plate [-L, L]^2 with a central circular hole of radius R under uniaxial tension:
# line load q on the right edge, roller on the left edge. The hole is a trimming curve
# (exact rational circle), the base patch is cubic with 4 x 4 spans and x, y linear in u, v.
# Plane stress (Shell3p, in-plane loading only), E = 1e5, nu = 0.3, t = 1.
L = 10.0
R = 1.0
E = 1.0e5
NU = 0.3
LINE_LOAD = 1.0
# Stress concentration factor sigma_xx / sigma at the top and bottom of the hole: 3 for the
# infinite plate (Kirsch); 3.05 is the converged value of this finite plate (h- and k-THB).
REFERENCE_SCF = 3.05

# sample points in the material (outside the hole u, v in [0.45, 0.55]), symmetric w.r.t. v = 0.5
V_COORDINATES = (0.0, 0.1, 0.3, 0.7, 0.9, 1.0)
SAMPLE_COORDINATES = [(u, v) for u in (0.0, 0.2, 0.5, 0.7, 1.0) for v in V_COORDINATES]

FOLDER = "plate_with_hole_thb_test/"
PROJECT_PARAMETERS = FOLDER + "plate_with_hole_thb_project_parameters.json"
# the only refinement input: 5 levels of graded squares around the hole
LOCAL_REFINEMENT = FOLDER + "plate_with_hole_thb_local_refinement.json"


def _Displacement(model, u, v):
    model_part = model["IgaModelPart"]
    node_ids, N = model_part.GetGeometry(2).EvaluateShapeFunctionsAtLocalCoordinates(KM.Array3([u, v, 0.0]), 0)
    return sum(N_i * np.array(model_part.GetNode(node_id).GetSolutionStepValue(KM.DISPLACEMENT))
               for N_i, node_id in zip(N, node_ids))


def _StressXX(model, u, v, direction):
    """Plane stress sigma_xx from the displacement gradient (x = -L + 2L u, y = -L + 2L v);
    one-sided second order difference in v, pointing into the material."""
    h = 1e-5
    du_x = (_Displacement(model, u + h, v)[0] - _Displacement(model, u - h, v)[0]) / (2 * h * 2 * L)
    f0, f1, f2 = (_Displacement(model, u, v + direction * k * h)[1] for k in range(3))
    du_y = direction * (-3 * f0 + 4 * f1 - f2) / (2 * h * 2 * L)
    return E / (1 - NU**2) * (du_x + NU * du_y)


def _Results(model):
    r = R / (2 * L)
    # remote stress sigma = LINE_LOAD / thickness, thickness = 1
    return {
        "displacements": [_Displacement(model, u, v) for u, v in SAMPLE_COORDINATES],
        "scf_top": _StressXX(model, 0.5, 0.5 + r, +1) / LINE_LOAD,
        "scf_bottom": _StressXX(model, 0.5, 0.5 - r, -1) / LINE_LOAD,
        "reaction": sum(node.GetSolutionStepValue(KM.REACTION_X) for node in model["IgaModelPart.Support_left"].Nodes)}


class _PlateWithHoleTHBTests:
    """Checks for one THB refinement method ("h", "p" or "k") on a trimmed geometry, see the subclasses."""

    refinement_method = None
    local_levels = None  # number of levels of LOCAL_REFINEMENT used by this method
    check_stress_concentration = True
    check_against_uniform = True

    @classmethod
    def setUpClass(cls):
        inputs = RefinementInputs(LOCAL_REFINEMENT)
        try:
            m = cls.refinement_method
            cls.uniform = _Results(RunAnalysis(PROJECT_PARAMETERS, refinements_file_name=inputs.UniformRefinement(m, 2)))
            cls.thb_full = _Results(RunAnalysis(PROJECT_PARAMETERS, local_ref_file_name=inputs.FullRefinement(m, 2)))
            cls.thb_local = _Results(RunAnalysis(PROJECT_PARAMETERS, local_ref_file_name=inputs.LocalRefinement(m, cls.local_levels)))
        finally:
            inputs.Cleanup()

    def test_thb_full_refinement_equals_uniform_refinement(self):
        # same spline space (identical to round-off without the hole); the cut cells at the hole
        # are integrated through different brep classes (NURBS / THB), which tessellate the hole
        # slightly differently
        if not self.check_against_uniform:
            self.skipTest("the degree-elevated uniform NURBS reference is not symmetric with the hole (u_x ~1e-4)")
        scale = max(np.abs(d).max() for d in self.uniform["displacements"])
        for d_thb, d_uniform in zip(self.thb_full["displacements"], self.uniform["displacements"]):
            self.assertLess(np.abs(d_thb - d_uniform).max(), 1e-4 * scale)

    def test_thb_equilibrium(self):
        # the reactions at the left edge balance the line load on the right edge (length 2L)
        for results in [self.thb_full, self.thb_local]:
            self.assertAlmostEqual(results["reaction"], -LINE_LOAD * 2 * L, delta=1e-4 * LINE_LOAD * 2 * L)

    def test_thb_symmetry(self):
        # symmetric w.r.t. y = 0: u_x is even (u_y is odd up to the rigid shift of the corner support)
        n_v = len(V_COORDINATES)
        for results in [self.thb_full, self.thb_local]:
            d = results["displacements"]
            scale = max(np.abs(d_i).max() for d_i in d)
            for i in range(0, len(d), n_v):
                for j in range(n_v):
                    self.assertLess(abs(d[i + j][0] - d[i + n_v - 1 - j][0]), 1e-8 * scale)
            self.assertAlmostEqual(results["scf_top"], results["scf_bottom"], delta=1e-3 * abs(results["scf_top"]))

    def test_thb_stress_concentration(self):
        if not self.check_stress_concentration:
            self.skipTest("p-refinement keeps the base knots (span 5 >> R) and cannot resolve the hole")
        self.assertAlmostEqual(self.thb_local["scf_top"], REFERENCE_SCF, delta=0.02 * REFERENCE_SCF)


# local refinement: graded squares around the hole (h: 5 levels, k: 3 levels, p: 2 levels)
@KratosUnittest.skipIfApplicationsNotAvailable("LinearSolversApplication")
class TestPlateWithHoleTHBHRefinement(_PlateWithHoleTHBTests, KratosUnittest.TestCase):
    refinement_method = "h"
    local_levels = 5


@KratosUnittest.skipIfApplicationsNotAvailable("LinearSolversApplication")
class TestPlateWithHoleTHBPRefinement(_PlateWithHoleTHBTests, KratosUnittest.TestCase):
    refinement_method = "p"
    local_levels = 2
    check_stress_concentration = False
    check_against_uniform = False


@KratosUnittest.skipIfApplicationsNotAvailable("LinearSolversApplication")
class TestPlateWithHoleTHBKRefinement(_PlateWithHoleTHBTests, KratosUnittest.TestCase):
    refinement_method = "k"
    local_levels = 3


if __name__ == '__main__':
    KratosUnittest.main()
