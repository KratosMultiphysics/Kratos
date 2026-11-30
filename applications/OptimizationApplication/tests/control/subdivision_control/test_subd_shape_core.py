import os, sys, unittest
HERE = os.path.dirname(os.path.abspath(__file__))
APP = os.path.dirname(os.path.dirname(HERE))                                   # .../applications/OptimizationApplication
sys.path[:0] = [HERE, os.path.join(APP, "python_scripts", "utilities")]        # `import subd_shape` without Kratos
import numpy as np
from mock_surface import make_case
from subd_shape import SubdivisionShapeMapper, WeightingConfig


class TestSubdShapeCore(unittest.TestCase):
    def test_linear_map_and_adjoint(self):
        ls, C0, X0, cells = make_case(4, 4)
        m = SubdivisionShapeMapper(ls, C0, X0, cells, WeightingConfig(False, False))
        rng = np.random.default_rng(0); T = rng.standard_normal(X0.shape); dC = 1e-2*rng.standard_normal(C0.shape)
        # X_new - X_old = P dC and X_new = P C_new + D
        np.testing.assert_allclose(m.control_to_physical(dC), m.P @ (C0 + dC) + (X0 - m.P @ C0) - X0, atol=1e-14)
        J = lambda C: 0.5*np.sum((m.P @ C + (X0 - m.P @ C0) - T)**2)
        Gc, _ = m.map_gradient(m.P @ C0 + (X0 - m.P @ C0) - T)
        j, d, e = 7, 1, 1e-6; Cp, Cm = C0.copy(), C0.copy(); Cp[j, d] += e; Cm[j, d] -= e
        self.assertAlmostEqual((J(Cp) - J(Cm))/(2*e), Gc[j, d], places=6)

    def test_switches_and_mesh_independence(self):
        dens = lambda x, y: np.cos(0.7*x) + 0.5*y
        probe = lambda ncp: (ncp//2)*(ncp+1) + ncp//2           # control point at (2,2)
        vals = {}
        for ncp, mfe in [(4, 4), (4, 8), (8, 4), (8, 8)]:
            ls, C0, X0, cells = make_case(ncp, mfe)
            Gdens = np.zeros_like(X0); Gdens[:, 2] = dens(X0[:, 0], X0[:, 1])
            # (a) density input: stage 1 ON turns it into an integrated quantity, stage 2 removes the cp dependence
            m = SubdivisionShapeMapper(ls, C0, X0, cells, WeightingConfig(True, True, "lumped"))
            vals[(ncp, mfe, "density")] = m.map_gradient(Gdens)[0][probe(ncp), 2]
            # (b) already integrated input (what a Kratos adjoint delivers): stage 1 OFF, stage 2 ON
            Gint = m.mp.area[:, None] * Gdens
            m2 = SubdivisionShapeMapper(ls, C0, X0, cells, WeightingConfig(False, True, "lumped"))
            vals[(ncp, mfe, "integrated")] = m2.map_gradient(Gint)[0][probe(ncp), 2]
            # (c) stage 2 OFF: control point gradient scales with the control mesh -> must differ across meshes
            m3 = SubdivisionShapeMapper(ls, C0, X0, cells, WeightingConfig(False, False))
            vals[(ncp, mfe, "raw")] = m3.map_gradient(Gint)[0][probe(ncp), 2]
        ref = dens(2.0, 2.0)
        for k, v in vals.items():
            if k[2] != "raw":
                self.assertLess(abs(v/ref - 1), 0.05, k)
        # density-with-area and integrated input are the same thing
        for (ncp, mfe, kind), v in vals.items():
            if kind == "density": self.assertAlmostEqual(v, vals[(ncp, mfe, "integrated")], places=10)
        self.assertGreater(vals[(4, 4, "raw")]/vals[(8, 4, "raw")], 3.0)   # unweighted: depends on cp mesh

    def test_fixed_nodes(self):
        ls, C0, X0, cells = make_case(6, 3)
        edge = np.flatnonzero(X0[:, 0] < 1e-9)                  # FE nodes on the support edge x = 0
        rng = np.random.default_rng(1)
        for cfg in (WeightingConfig(False, False), WeightingConfig(False, True, "lumped"),
                    WeightingConfig(False, True, "consistent")):
            m = SubdivisionShapeMapper(ls, C0, X0, cells, cfg, fixed_nodes=edge)
            G = rng.standard_normal(X0.shape)
            Gc, res = m.map_gradient(G)
            self.assertLess(m.fixed_node_motion(Gc), 1e-10)                 # supports do not move
            self.assertGreater(np.sum(res.Gc_unweighted * Gc), 0.0)         # still a descent direction
            # regression: geometry refresh (new nodal areas) between two projections must not crash
            m.apply_control_update(1e-3*rng.standard_normal(C0.shape))
            Gc2, _ = m.map_gradient(G)
            self.assertLess(m.fixed_node_motion(Gc2), 1e-10)
            # physical check: after a full step the fixed nodes are exactly where they were
            X_before = m.mp.X.copy()
            dX = m.control_to_physical(-0.1*Gc2)
            self.assertLess(np.abs(dX[edge]).max(), 1e-10)
            self.assertGreater(np.abs(dX).max(), 1e-6)                      # the rest of the surface moves

    def test_unconstrained_equals_constrained_without_fixed_nodes(self):
        ls, C0, X0, cells = make_case(4, 4)
        a = SubdivisionShapeMapper(ls, C0, X0, cells, WeightingConfig(False, True, "lumped"))
        b = SubdivisionShapeMapper(ls, C0, X0, cells, WeightingConfig(False, True, "lumped"), fixed_nodes=[])
        G = np.random.default_rng(2).standard_normal(X0.shape)
        np.testing.assert_allclose(a.map_gradient(G)[0], b.map_gradient(G)[0])

    def test_per_node_dofs_and_fixed_control_points(self):
        ls, C0, X0, cells = make_case(5, 3)
        edge = np.flatnonzero(X0[:, 1] < 1e-9)
        m = SubdivisionShapeMapper(ls, C0, X0, cells, WeightingConfig(False, True, "lumped"),
                                   fixed_nodes=edge, fixed_dofs={int(n): (2,) for n in edge}, fixed_ctrl=[0])
        G = np.random.default_rng(3).standard_normal(X0.shape)
        Gc, _ = m.map_gradient(G)
        dX = m.control_to_physical(Gc)
        self.assertLess(np.abs(dX[edge, 2]).max(), 1e-10)                   # z fixed on the edge
        self.assertGreater(np.abs(dX[edge, :2]).max(), 1e-6)                # x,y still free there
        self.assertLess(np.abs(Gc[0]).max(), 1e-12)                         # frozen control point

    def test_anchor_distance_guard(self):
        ls, C0, X0, cells = make_case(4, 4)
        X_bad = X0.copy(); X_bad[5, 2] += 0.5
        with self.assertRaises(RuntimeError):
            SubdivisionShapeMapper(ls, C0, X_bad, cells, max_anchor_distance=1e-3)

class TestInspector(unittest.TestCase):
    def test_freedom_and_mobility_match_dense_projector_and_html_is_written(self):
        import json, re, tempfile, os
        from subd_shape import write_inspector_html, build_inspector_data
        ls, C0, X0, cells = make_case(4, 6)
        fixed = [i for i, x in enumerate(X0) if x[0] < 1e-9]
        mapper = SubdivisionShapeMapper(ls, C0, X0, cells, WeightingConfig(False, True, "lumped"),
                                        fixed_nodes=fixed, fixed_dofs={i: ((2,) if i % 2 else (0, 1, 2)) for i in fixed},
                                        fixed_ctrl=[len(C0) - 1])
        data = build_inspector_data(mapper, ls.faces)
        P = mapper.P.toarray(); m = P.shape[1]
        for d in range(3):
            rows = [P[mapper.constraint.nodes_d[d]]] if len(mapper.constraint.nodes_d[d]) else []
            rows.append(np.eye(m)[[len(C0) - 1]])
            B = np.vstack(rows); u, sv, vt = np.linalg.svd(B); r = int((sv > 1e-9 * sv.max()).sum())
            Pi = np.eye(m) - vt[:r].T @ vt[:r]                                   # dense null-space projector
            np.testing.assert_allclose(np.array(data["cpFreedom"])[:, d], np.linalg.norm(Pi, axis=0), atol=1e-4)
            mob = np.linalg.norm(P @ Pi, axis=1) / np.linalg.norm(P, axis=1)
            np.testing.assert_allclose(np.array(data["feMobility"])[:, d], mob, atol=1e-4)
        self.assertEqual(sum(1 for v in data["feFixed"] if v), len(fixed))
        self.assertEqual(sum(data["cpFixed"]), 1)
        self.assertTrue(all(v == 0 for v in np.array(data["feMobility"])[mapper.constraint.nodes_d[2], 2]))
        path = os.path.join(tempfile.mkdtemp(), "insp.html")
        write_inspector_html(path, mapper, ls.faces, title="t")
        html = open(path, encoding="utf-8").read()
        self.assertNotIn("/*DATA*/null", html)
        payload = re.search(r"const D=(\{.*?\});\nconst n=", html, re.S).group(1)
        self.assertEqual(len(json.loads(payload)["X"]), len(X0))

    def test_no_constraint_everything_free(self):
        from subd_shape import build_inspector_data
        ls, C0, X0, cells = make_case(3, 4)
        data = build_inspector_data(SubdivisionShapeMapper(ls, C0, X0, cells), ls.faces)
        self.assertTrue(np.all(np.array(data["cpFreedom"]) == 1.0) and np.all(np.array(data["feMobility"]) == 1.0))


if __name__ == "__main__":
    unittest.main(verbosity=2)
