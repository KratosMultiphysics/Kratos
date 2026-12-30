import KratosMultiphysics as KM
import KratosMultiphysics.KratosUnittest as KratosUnittest

from thb_test_utilities import RefinementInputs, RunAnalysis

import numpy as np

# Scordelis-Lo roof (R = 25, L = 50, 40 deg half angle, t = 0.25, E = 4.32e8, nu = 0, q = 90)
# discretized with a cubic 4x4-span NURBS patch. u runs along the roof axis (rigid diaphragms
# at u = 0 and u = 1), v along the arc (free edges at v = 0 and v = 1).
RADIUS = 25.0
LENGTH = 50.0
# Kirchhoff-Love reference for the vertical displacement at the midpoint of the free edge
REFERENCE_FREE_EDGE_DISPLACEMENT = 0.3006
# discretization error of the coarse locally refined test meshes w.r.t. that reference (h: 1.35 %, p: 0.91 %, k: 0.61 %)
REFERENCE_TOLERANCE = 0.015
# free-edge displacement of the local refinement of each method (regression values)
FREE_EDGE_DISPLACEMENT = {"h": 0.2965313722, "p": 0.2978757460, "k": 0.2987802610}

# symmetric sample grid in the parameter space; results are stored by grid index (i, j)
SAMPLE_COORDINATES = [0.0, 0.1, 0.25, 0.4, 0.5, 0.6, 0.75, 0.9, 1.0]
LAST = len(SAMPLE_COORDINATES) - 1
MIDDLE = LAST // 2

FOLDER = "scordelis_roof_thb_test/"
PROJECT_PARAMETERS = FOLDER + "scordelis_roof_thb_project_parameters.json"
GEOMETRY = FOLDER + "scordelis_roof_thb_geometry.cad.json"
# the only refinement input: level 1 along both free edges, level 2 around the free-edge midpoints
LOCAL_REFINEMENT = FOLDER + "scordelis_roof_thb_local_refinement.json"


def _EvaluateSolution(model):
    """Evaluates x(u,v) = sum N_i X_i and d(u,v) = sum N_i d_i on the sample grid of the roof surface."""
    model_part = model["IgaModelPart"]
    brep = model_part.GetGeometry(2)
    coordinates, displacements = {}, {}
    for i, u in enumerate(SAMPLE_COORDINATES):
        for j, v in enumerate(SAMPLE_COORDINATES):
            node_ids, N = brep.EvaluateShapeFunctionsAtLocalCoordinates(KM.Array3([u, v, 0.0]), 0)
            nodes = [model_part.GetNode(node_id) for node_id in node_ids]
            coordinates[i, j] = sum(N_i * np.array([node.X0, node.Y0, node.Z0]) for N_i, node in zip(N, nodes))
            displacements[i, j] = sum(N_i * np.array(node.GetSolutionStepValue(KM.DISPLACEMENT)) for N_i, node in zip(N, nodes))
    return coordinates, displacements


class _ScordelisRoofTHBTests:
    """Checks for one THB refinement method ("h", "p" or "k"), see the subclasses below.
    Each method is run three times: THB refined locally (LOCAL_REFINEMENT with this method),
    THB refined over the whole domain (one level) and the equivalent uniform refinement of
    the NURBS patch through the RefinementModeler."""

    refinement_method = None
    surface_settings = {}

    @classmethod
    def setUpClass(cls):
        inputs = RefinementInputs(LOCAL_REFINEMENT)
        try:
            m = cls.refinement_method
            geometry = inputs.Geometry(GEOMETRY, **cls.surface_settings) if cls.surface_settings else None
            run = lambda **kwargs: _EvaluateSolution(RunAnalysis(PROJECT_PARAMETERS, geometry_file_name=geometry, **kwargs))
            cls.uniform = run(refinements_file_name=inputs.UniformRefinement(m, 1))
            cls.thb_full = run(local_ref_file_name=inputs.FullRefinement(m, 1))
            cls.thb_local = run(local_ref_file_name=inputs.LocalRefinement(m))
            if cls.surface_settings:
                cls.thb_local_reference = _EvaluateSolution(RunAnalysis(
                    PROJECT_PARAMETERS, local_ref_file_name=inputs.LocalRefinement(m)))
        finally:
            inputs.Cleanup()
        cls.scale = max(np.abs(d).max() for d in cls.thb_local[1].values())

    def _CheckDisplacement(self, value, reference, rel_tol=1e-8):
        self.assertLess(np.abs(np.asarray(value) - np.asarray(reference)).max(), rel_tol * self.scale)

    def test_thb_geometry(self):
        # the THB basis has to reproduce the exact cylinder: x linear in u, radius 25
        for coordinates in [self.thb_full[0], self.thb_local[0]]:
            for (i, j), x in coordinates.items():
                self.assertAlmostEqual(x[0], LENGTH * (SAMPLE_COORDINATES[i] - 0.5), 10)
                self.assertAlmostEqual(np.hypot(x[1], x[2]), RADIUS, 10)

    def test_thb_full_refinement_equals_uniform_refinement(self):
        # one THB level over the whole domain spans the same space as the uniform
        # refinement of the NURBS patch, hence the solutions have to coincide
        for key, d_uniform in self.uniform[1].items():
            self.assertVectorAlmostEqual(self.thb_full[0][key], self.uniform[0][key], 10)
            self._CheckDisplacement(self.thb_full[1][key], d_uniform)

    def test_thb_local_refinement_supports(self):
        # rigid diaphragms: u_y = u_z = 0 along the curved edges
        for j in range(LAST + 1):
            for i in [0, LAST]:
                self._CheckDisplacement(self.thb_local[1][i, j][1:], [0.0, 0.0])

    def test_thb_local_refinement_symmetry(self):
        # geometry, load and refinement are symmetric w.r.t. midspan and crown
        # (u_x is skipped, it contains the rigid body motion fixed at one corner)
        d = self.thb_local[1]
        for i in range(LAST + 1):
            for j in range(LAST + 1):
                self._CheckDisplacement(d[i, j][1:], d[LAST - i, j][1:])
                self._CheckDisplacement(d[i, j][1:], [-d[i, LAST - j][1], d[i, LAST - j][2]])

    def test_thb_local_refinement_free_edge_displacement(self):
        for j in [0, LAST]:
            displacement = -self.thb_local[1][MIDDLE, j][2]
            # close to the Kirchhoff-Love reference (up to the discretization error of the coarse mesh) ...
            self.assertAlmostEqual(displacement, REFERENCE_FREE_EDGE_DISPLACEMENT,
                delta=REFERENCE_TOLERANCE * REFERENCE_FREE_EDGE_DISPLACEMENT)
            # ... and exactly the result of this discretization
            expected = FREE_EDGE_DISPLACEMENT[self.refinement_method]
            self.assertAlmostEqual(displacement, expected, delta=1e-6 * expected)


# h: knot bisection, p: degree elevation, k: degree elevation + knot bisection
@KratosUnittest.skipIfApplicationsNotAvailable("LinearSolversApplication")
class TestScordelisRoofTHBHRefinement(_ScordelisRoofTHBTests, KratosUnittest.TestCase):
    refinement_method = "h"


@KratosUnittest.skipIfApplicationsNotAvailable("LinearSolversApplication")
class TestScordelisRoofTHBPRefinement(_ScordelisRoofTHBTests, KratosUnittest.TestCase):
    refinement_method = "p"


@KratosUnittest.skipIfApplicationsNotAvailable("LinearSolversApplication")
class TestScordelisRoofTHBKRefinement(_ScordelisRoofTHBTests, KratosUnittest.TestCase):
    refinement_method = "k"


class _ScordelisRoofTHBTrimmedTests(_ScordelisRoofTHBTests):
    """Same checks with the surface flagged as trimmed (the trimming loop is the patch boundary),
    so that the integration goes through the trimming utilities of the THB surface."""

    surface_settings = {"is_trimmed": True}

    def test_thb_trimmed_equals_untrimmed(self):
        # the trimming loop is the patch boundary: the trimmed path integrates every active
        # cell with the Gauss rule of its level, exactly like the untrimmed one
        for key, d_untrimmed in self.thb_local_reference[1].items():
            self._CheckDisplacement(self.thb_local[1][key], d_untrimmed)


@KratosUnittest.skipIfApplicationsNotAvailable("LinearSolversApplication")
class TestScordelisRoofTHBHRefinementTrimmed(_ScordelisRoofTHBTrimmedTests, KratosUnittest.TestCase):
    refinement_method = "h"


@KratosUnittest.skipIfApplicationsNotAvailable("LinearSolversApplication")
class TestScordelisRoofTHBPRefinementTrimmed(_ScordelisRoofTHBTrimmedTests, KratosUnittest.TestCase):
    refinement_method = "p"


@KratosUnittest.skipIfApplicationsNotAvailable("LinearSolversApplication")
class TestScordelisRoofTHBKRefinementTrimmed(_ScordelisRoofTHBTrimmedTests, KratosUnittest.TestCase):
    refinement_method = "k"


class _ScordelisRoofTHBGlobalRefinementTests:
    """Global knot insertion (RefinementModeler) on a THB surface built with one refinement method: the
    hierarchy is rebuilt from the refined level 0, so THB over the whole patch + global h-refinement
    equals the uniform refinement h, then the method, and local hierarchies keep the exact geometry."""

    refinement_method = None

    @classmethod
    def setUpClass(cls):
        inputs = RefinementInputs(LOCAL_REFINEMENT)
        try:
            m = cls.refinement_method
            global_h = inputs.UniformRefinement("h")
            cls.uniform = _EvaluateSolution(RunAnalysis(PROJECT_PARAMETERS, refinements_file_name=inputs.UniformRefinement(["h", m])))
            cls.thb_full = _EvaluateSolution(RunAnalysis(
                PROJECT_PARAMETERS, local_ref_file_name=inputs.FullRefinement(m, 1), refinements_file_name=global_h))
            cls.thb_local = _EvaluateSolution(RunAnalysis(
                PROJECT_PARAMETERS, local_ref_file_name=inputs.LocalRefinement(m), refinements_file_name=global_h))
        finally:
            inputs.Cleanup()
        cls.scale = max(np.abs(d).max() for d in cls.thb_local[1].values())

    def test_thb_global_refinement_equals_uniform_refinement(self):
        for key, d_uniform in self.uniform[1].items():
            self.assertLess(np.abs(self.thb_full[1][key] - d_uniform).max(), 1e-8 * self.scale)

    def test_thb_local_and_global_refinement(self):
        for (i, j), x in self.thb_local[0].items():
            self.assertAlmostEqual(np.hypot(x[1], x[2]), RADIUS, 10)
        d = self.thb_local[1]
        for i in range(LAST + 1):
            for j in range(LAST + 1):
                self.assertLess(np.abs(d[i, j][1:] - d[LAST - i, j][1:]).max(), 1e-8 * self.scale)
        self.assertAlmostEqual(-d[MIDDLE, 0][2], REFERENCE_FREE_EDGE_DISPLACEMENT, delta=0.02 * REFERENCE_FREE_EDGE_DISPLACEMENT)


@KratosUnittest.skipIfApplicationsNotAvailable("LinearSolversApplication")
class TestScordelisRoofTHBHRefinementGlobal(_ScordelisRoofTHBGlobalRefinementTests, KratosUnittest.TestCase):
    refinement_method = "h"


@KratosUnittest.skipIfApplicationsNotAvailable("LinearSolversApplication")
class TestScordelisRoofTHBPRefinementGlobal(_ScordelisRoofTHBGlobalRefinementTests, KratosUnittest.TestCase):
    refinement_method = "p"


@KratosUnittest.skipIfApplicationsNotAvailable("LinearSolversApplication")
class TestScordelisRoofTHBKRefinementGlobal(_ScordelisRoofTHBGlobalRefinementTests, KratosUnittest.TestCase):
    refinement_method = "k"


if __name__ == '__main__':
    KratosUnittest.main()
