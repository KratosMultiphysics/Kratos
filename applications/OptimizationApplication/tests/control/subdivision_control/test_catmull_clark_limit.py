"""
Tests of the OpenSubdiv based limit evaluation (needs the compiled CatmullClarkLimitCore:
either the OptimizationApplication built with OPTIMIZATION_APPLICATION_USE_OPENSUBDIV=ON, or a standalone build
providing the module `_subd_core_standalone`). The tests are skipped if it is not available.
Independent references: the uniform cubic B-spline (regular patches), and the closed form Catmull-Clark rules
(vertex limit mask, one subdivision step) for the extraordinary vertices of a cube.
"""
import os, sys, unittest
HERE = os.path.dirname(os.path.abspath(__file__))
APP = os.path.dirname(os.path.dirname(HERE))
sys.path[:0] = [HERE, os.path.join(APP, "python_scripts", "utilities")]
import numpy as np
from subd_shape import CatmullClarkLimit, build_mapping, map_gradient
from subd_shape.cc_limit import _core_class

try:
    _core_class()
    CORE = True
except ImportError as e:
    CORE, WHY = False, str(e)

CUBE_V = np.array([[x, y, z] for x in (-1, 1) for y in (-1, 1) for z in (-1, 1)], float)
CUBE_F = [[0, 1, 3, 2], [4, 6, 7, 5], [0, 4, 5, 1], [2, 3, 7, 6], [0, 2, 6, 4], [1, 5, 7, 3]]


def cubic_bspline(u):
    return np.array([(1 - u) ** 3 / 6, (3 * u ** 3 - 6 * u ** 2 + 4) / 6, (-3 * u ** 3 + 3 * u ** 2 + 3 * u + 1) / 6, u ** 3 / 6])


def vertex_limit(v, edge_nbrs, opposite_corners):
    n = len(edge_nbrs)
    return (n * n * v + 4 * np.sum(edge_nbrs, axis=0) + np.sum(opposite_corners, axis=0)) / (n * (n + 5))


@unittest.skipUnless(CORE, "CatmullClarkLimitCore not available")
class TestCatmullClarkLimit(unittest.TestCase):
    def test_version_and_availability(self):
        core = _core_class()
        self.assertTrue(core.IsAvailable())
        self.assertRegex(core.GetOpenSubdivVersion(), r"^\d+\.\d+\.\d+$")

    def test_regular_patch_is_the_uniform_cubic_bspline(self):
        n = 6                                                                  # n x n faces, interior faces are regular
        rng = np.random.default_rng(1)
        C = np.array([[i, j, rng.uniform(-1, 1)] for i in range(n + 1) for j in range(n + 1)], float)
        v = lambda i, j: i * (n + 1) + j
        faces = [[v(i, j), v(i + 1, j), v(i + 1, j + 1), v(i, j + 1)] for i in range(n) for j in range(n)]
        ls = CatmullClarkLimit(faces, len(C))
        i0, j0 = 2, 3                                                          # an interior face
        f = i0 * n + j0
        pts = [(0.5, 0.5), (0.2, 0.7), (0.9, 0.1)]
        W, _, _ = ls.eval_batch([f] * len(pts), [p[0] for p in pts], [p[1] for p in pts])
        G = C.reshape(n + 1, n + 1, 3)[i0 - 1:i0 + 3, j0 - 1:j0 + 3]           # 4x4 control points around the face
        for k, (s, t) in enumerate(pts):
            ref_ij = np.einsum("a,b,abx->x", cubic_bspline(s), cubic_bspline(t), G)      # s along the first face edge
            ref_ji = np.einsum("a,b,abx->x", cubic_bspline(t), cubic_bspline(s), G)      # s along the second face edge
            got = W[k] @ C
            self.assertLess(min(np.abs(got - ref_ij).max(), np.abs(got - ref_ji).max()), 1e-6, (s, t))
        # the orientation convention the rest of the code relies on is documented by this assertion:
        s, t = 0.2, 0.7
        got = (ls.eval_batch([f], [s], [t])[0] @ C)[0]
        ref_ij = np.einsum("a,b,abx->x", cubic_bspline(s), cubic_bspline(t), G)
        self.assertLess(np.abs(got - ref_ij).max(), 1e-6, "s runs along the first edge (vertex 0 -> 1) of the face")

    def test_partition_of_unity_and_derivative_consistency_on_cube(self):
        ls = CatmullClarkLimit(CUBE_F, 8)
        f, s, t = ls.face_samples(9)
        W, Wu, Wv = ls.eval_batch(f, s, t)
        np.testing.assert_allclose(np.asarray(W.sum(axis=1)).ravel(), 1.0, atol=1e-6)
        np.testing.assert_allclose(np.asarray(Wu.sum(axis=1)).ravel(), 0.0, atol=1e-5)
        np.testing.assert_allclose(np.asarray(Wv.sum(axis=1)).ravel(), 0.0, atol=1e-5)
        # derivative weights = derivative of the position weights (central differences, interior samples)
        h = 1e-3
        for (ds, dt, Wd) in [(h, 0, Wu), (0, h, Wv)]:
            Wp = ls.eval_batch(f, s + ds, t + dt)[0]; Wm = ls.eval_batch(f, s - ds, t - dt)[0]
            fd = (Wp - Wm) @ CUBE_V / (2 * h)
            np.testing.assert_allclose(fd, Wd @ CUBE_V, atol=5e-3)

    def test_extraordinary_vertices_corner_limits_and_orientation(self):
        ls = CatmullClarkLimit(CUBE_F, 8)
        # valence 3 corner of the cube: limit = (9 v + 4 sum(edge nbrs) + sum(opposite corners)) / 24 = v / 2
        for f, face in enumerate(CUBE_F):
            for k, (s, t) in enumerate([(0, 0), (1, 0), (1, 1), (0, 1)]):
                got = ls.eval_batch([f], [s], [t])[0] @ CUBE_V
                np.testing.assert_allclose(got[0], 0.5 * CUBE_V[face[k]], atol=1e-5,
                                           err_msg=f"face {f} corner {k} (s,t)=({s},{t}) should be vertex {face[k]}")

    def test_face_center_limit_of_the_cube_from_one_subdivision_step(self):
        # independent reference: one Catmull-Clark step on the cube; the limit of the new face point (valence 4)
        # with the closed form vertex mask is the limit surface at the parametric center of the face.
        def face_point(f): return CUBE_V[CUBE_F[f]].mean(axis=0)
        top = CUBE_F.index([2, 3, 7, 6])                                       # the face y = +1
        Fp = face_point(top)
        # edge points of the 4 edges of the face: (edge midpoint + 2 adjacent face points + ... ) / 4
        edge_pts, vertex_pts = [], []
        face = CUBE_F[top]
        for k in range(4):
            a, b = face[k], face[(k + 1) % 4]
            adj = [f for f, fv in enumerate(CUBE_F) if a in fv and b in fv]
            edge_pts.append((CUBE_V[a] + CUBE_V[b] + sum(face_point(f) for f in adj)) / 4)
        for vtx in face:
            adj = [f for f, fv in enumerate(CUBE_F) if vtx in fv]
            nbrs = {w for f in adj for w in CUBE_F[f] if w != vtx and sum(1 for g in adj if w in CUBE_F[g]) == 2 and np.sum(np.abs(CUBE_V[w] - CUBE_V[vtx])) == 2}
            Q = np.mean([face_point(f) for f in adj], axis=0)
            R = np.mean([(CUBE_V[vtx] + CUBE_V[w]) / 2 for w in nbrs], axis=0)
            n = len(adj)
            vertex_pts.append((Q + 2 * R + (n - 3) * CUBE_V[vtx]) / n)
        expected = vertex_limit(Fp, np.array(edge_pts), np.array(vertex_pts))
        ls = CatmullClarkLimit(CUBE_F, 8)
        got = (ls.eval_batch([top], [0.5], [0.5])[0] @ CUBE_V)[0]
        np.testing.assert_allclose(got, expected, atol=1e-5)
        self.assertAlmostEqual(expected[1], (16 + 12 + 20 / 9) / 36, places=9)   # hand computed value 0.8395...
        np.testing.assert_allclose(expected[[0, 2]], 0.0, atol=1e-12)

    def test_mixed_polygon_mesh_ptex_layout_and_partition_of_unity(self):
        # a quad base with 4 triangles (closed pyramid): triangles are split into 3 ptex faces by OpenSubdiv
        V = np.array([[0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0], [0.5, 0.5, 1]], float)
        faces = [[0, 3, 2, 1], [0, 1, 4], [1, 2, 4], [2, 3, 4], [3, 0, 4]]
        ls = CatmullClarkLimit(faces, 5)
        self.assertEqual(ls.n_ptex, 1 + 4 * 3)
        np.testing.assert_array_equal(ls.face_to_ptex, [0, 1, 4, 7, 10])
        f, s, t = ls.face_samples(5)
        W, Wu, Wv = ls.eval_batch(f, s, t)
        np.testing.assert_allclose(np.asarray(W.sum(axis=1)).ravel(), 1.0, atol=1e-6)

    def test_anchoring_adjoint_and_mapping_on_cube(self):
        ls = CatmullClarkLimit(CUBE_F, 8)
        rng = np.random.default_rng(0)
        pf, ps, pt = ls.face_samples(12)
        X0 = ls.points(CUBE_V, pf, ps, pt) + 1e-3 * rng.standard_normal((len(pf), 3))
        P, anchors, D, dist = build_mapping(ls, CUBE_V, X0)
        self.assertLess(dist.max(), 5e-3)
        np.testing.assert_allclose(np.asarray(P.sum(axis=1)).ravel(), 1.0, atol=1e-6)
        T = rng.standard_normal(X0.shape)
        J = lambda C: 0.5 * np.sum((P @ C + D - T) ** 2)
        G = map_gradient(P, P @ CUBE_V + D - T)
        for j, d in [(3, 1), (0, 0), (7, 2)]:
            Cp, Cm = CUBE_V.copy(), CUBE_V.copy(); Cp[j, d] += 1e-6; Cm[j, d] -= 1e-6
            self.assertAlmostEqual((J(Cp) - J(Cm)) / 2e-6, G[j, d], delta=1e-5 * max(1.0, abs(G[j, d])))

    def test_errors_are_python_exceptions(self):
        with self.assertRaises(Exception):
            CatmullClarkLimit([[0, 1, 2, 9]], 4)                                # vertex index out of range
        with self.assertRaises(ValueError):
            CatmullClarkLimit(CUBE_F, 8, boundary="bogus")
        ls = CatmullClarkLimit(CUBE_F, 8)
        with self.assertRaises(Exception):
            ls.eval_batch([99], [0.5], [0.5])                                   # ptex out of range


if __name__ == "__main__":
    unittest.main(verbosity=2)
