"""
Catmull-Clark limit surface (OpenSubdiv) as shape parameterization for FE shape optimization.

Model:   X = P C + D        P: (n_nodes x n_ctrl) sparse, rows = limit-surface weights at the anchors
Gradient: dJ/dC = P^T dJ/dX   (exact for the stored P and D)

Face indexing: all (face, s, t) arguments use PTEX face indices. For an all-quad control mesh
ptex index == face index. For an n-gon (n != 4) face, OpenSubdiv creates n ptex sub-faces
(indices face_to_ptex[f] ... face_to_ptex[f]+n-1), each with its own (s,t) in [0,1]^2.
"""
import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import splu
from scipy.spatial import cKDTree
import time

from _osd_cc import CCLimitCore

_BOUNDARY = {"none": 0, "edge_only": 1, "edge_and_corner": 2}


class CatmullClarkLimit:
    def __init__(self, faces, n_verts, creases=None, boundary="edge_and_corner", isolation=3):
        """
        faces     : list of vertex-index lists (or (nf,k) int array) of the control polygon
        creases   : optional list of (v0, v1, sharpness) semi-sharp / infinitely sharp (use 10) edges
        boundary  : 'none' | 'edge_only' | 'edge_and_corner'  (open control meshes)
        isolation : adaptive refinement depth for patch construction (3 is a good default)
        """
        print("+++ CatmullClarkLimit :: Constructing CatmullClarkLimit instance ...")
        start = time.time()
        counts = np.array([len(f) for f in faces], dtype=np.int32)
        flat = np.concatenate([np.asarray(f, dtype=np.int32) for f in faces])
        if creases:
            cp = np.array([[a, b] for a, b, _ in creases], dtype=np.int32).ravel()
            cw = np.array([w for *_, w in creases], dtype=np.float64)
        else:
            cp, cw = np.zeros(0, np.int32), np.zeros(0)
        self._core = CCLimitCore(counts, flat, int(n_verts), cp, cw,
                                 _BOUNDARY[boundary], int(isolation))
        self.n_ctrl = self._core.n_ctrl
        self.n_ptex = self._core.n_ptex
        self.face_to_ptex = np.concatenate([[0], np.cumsum(np.where(counts == 4, 1, counts))[:-1]])
        self._S = self._compose_point_matrix()      # (n_points x n_ctrl)
        print(f"+++ CatmullClarkLimit :: Finished constructing CatmullClarkLimit instance! Time passed: {round(time.time() - start, 1)}")

    def _compose_point_matrix(self):
        """Matrix expressing every OpenSubdiv point (control | refined | local) via control vertices."""
        nC = self.n_ctrl
        nRef, rp, ri, rw, nLoc, lp, li, lw = self._core.stencils()
        A = sp.vstack([sp.identity(nC, format="csr"),
                       sp.csr_matrix((rw, ri, rp), shape=(nRef, nC))]).tocsr()
        blocks = [A]
        if nLoc > 0:
            L = sp.csr_matrix((lw, li, lp), shape=(nLoc, nC + nRef))   # local pts from ctrl+refined pts
            blocks.append(L @ A)
        S = sp.vstack(blocks).tocsr()
        assert S.shape[0] == self._core.n_points
        return S

    # ---------------------------------------------------------------- evaluation
    def eval_batch(self, ptex, s, t):
        """-> W, Wu, Wv : CSR (n x n_ctrl). Position = W@C, tangents = Wu@C, Wv@C."""
        ptex = np.ascontiguousarray(ptex, dtype=np.int32)
        s = np.ascontiguousarray(s, dtype=np.float64)
        t = np.ascontiguousarray(t, dtype=np.float64)
        indptr, ind, w, wu, wv = self._core.eval(ptex, s, t)
        shp = (len(ptex), self._S.shape[0])
        out = []
        for vals in (w, wu, wv):
            B = sp.csr_matrix((vals, ind, indptr), shape=shp)
            M = (B @ self._S).tocsr()
            M.eliminate_zeros()
            out.append(M)
        return tuple(out)

    def eval(self, f, u, v):
        """Single-point interface: -> idx, w, wu, wv (dense lists over the stencil support)."""
        W, Wu, Wv = self.eval_batch([f], [u], [v])
        return W.indices, W.data, Wu.data, Wv.data

    def face_samples(self, n=4):
        """Interior grid of n x n samples per ptex face -> (ptex, s, t) arrays."""
        g = (np.arange(n) + 0.5) / n
        s, t = np.meshgrid(g, g, indexing="ij")
        s, t = s.ravel(), t.ravel()
        f = np.repeat(np.arange(self.n_ptex), n * n)
        return f, np.tile(s, self.n_ptex), np.tile(t, self.n_ptex)

    def points(self, C, ptex, s, t):
        return self.eval_batch(ptex, s, t)[0] @ C


# -------------------------------------------------------------------- anchoring
def project_nodes(ls, C, X, k_cand=4, iters=40, tol=1e-7, n_samples=4):
    """
    Batched closest-point projection of FE nodes X onto the limit surface S(C).
    Starts from the k_cand nearest surface samples and runs projected Gauss-Newton
    (u,v clamped to [0,1] of the candidate ptex face); the best candidate per node wins.
    tol is limited by OpenSubdiv's single-precision (s,t); 1e-7 is the practical floor.
    Returns ptex, s, t, dist  (all length n_nodes).
    """
    sf, ss, st = ls.face_samples(n_samples)
    tree = cKDTree(ls.points(C, sf, ss, st))
    K = min(k_cand, len(sf))
    _, nn = tree.query(X, k=K)
    nn = nn.reshape(len(X), K)
    f, u, v = sf[nn].ravel(), ss[nn].ravel(), st[nn].ravel()
    Xr = np.repeat(X, K, axis=0)

    def frames(f, u, v):
        W, Wu, Wv = ls.eval_batch(f, u, v)
        return W @ C, Wu @ C, Wv @ C

    for _ in range(iters):
        S, Su, Sv = frames(f, u, v)
        r = Xr - S
        a = np.einsum("ij,ij->i", Su, Su); b = np.einsum("ij,ij->i", Su, Sv)
        c = np.einsum("ij,ij->i", Sv, Sv)
        ra = np.einsum("ij,ij->i", Su, r); rb = np.einsum("ij,ij->i", Sv, r)
        det = a * c - b * b + 1e-14 * (a + c) ** 2
        du = np.clip((c * ra - b * rb) / det, -0.5, 0.5)
        dv = np.clip((a * rb - b * ra) / det, -0.5, 0.5)
        u = np.clip(u + du, 0.0, 1.0); v = np.clip(v + dv, 0.0, 1.0)
        if max(np.abs(du).max(), np.abs(dv).max()) < tol:
            break

    S = ls.eval_batch(f, u, v)[0] @ C
    dist = np.linalg.norm(Xr - S, axis=1).reshape(-1, K)
    best = dist.argmin(axis=1)
    sel = np.arange(len(X)) * K + best
    return f[sel], u[sel], v[sel], dist[np.arange(len(X)), best]


def build_mapping(ls, C0, X0, **kw):
    """Anchor FE nodes; return P (n x m), anchors (ptex,s,t), D, projection distances."""
    print("+++ Starting build_mapping ...")
    start = time.time()
    f, u, v, dist = project_nodes(ls, C0, X0, **kw)
    P = ls.eval_batch(f, u, v)[0]
    D = X0 - P @ C0              # constant offset, consistent with the stored (float32-accurate) P

    print(f"+++ Finished build_mapping! Time passed: {round(time.time() - start, 2)}")
    return P, (f, u, v), D, dist


# -------------------------------------------------------------------- gradients
def map_gradient(P, Gx):
    """dJ/dC = P^T dJ/dX for x = P C + D."""
    print("+++ Performing map_gradient ...")
    return P.T @ Gx


class RieszMap:
    """L2-consistent control point step: (P^T M P + reg I) dC = P^T g, factorized once."""
    def __init__(self, P, M, reg=1e-10, smoothing=None, alpha=0.0):
        A = P.T @ M @ P + reg * sp.identity(P.shape[1])
        if smoothing is not None and alpha > 0:       # e.g. control-polygon graph Laplacian
            A = A + alpha * smoothing
        self.P, self.lu = P, splu(A.tocsc())

    def __call__(self, Gx):
        R = self.P.T @ Gx
        return np.column_stack([self.lu.solve(R[:, d]) for d in range(R.shape[1])])


def map_gradient_normal_offset(ls, C, anchors, h, Gx):
    """
    Gradient for x_i = S(C; f,u,v) + h_i * n_hat_i, with anchors and signed heights h fixed
    (h_i = (x0_i - S_i) . n_hat_i at the reference configuration). Includes d n_hat / dC.
    Fully vectorized via the sparse tangent weight matrices.
    """
    f, u, v = anchors
    W, Wu, Wv = ls.eval_batch(f, u, v)
    Su, Sv = Wu @ C, Wv @ C
    N = np.cross(Su, Sv)
    nrm = np.linalg.norm(N, axis=1, keepdims=True)
    n = N / nrm
    y = (Gx - n * np.einsum("ij,ij->i", n, Gx)[:, None]) / nrm      # Pn g, Pn = (I - n n^T)/|N|
    hy = h[:, None]
    # dN = (-wu skew(Sv) + wv skew(Su)) dc   =>   A^T y = wu (Sv x y) - wv (Su x y)
    return W.T @ Gx + Wu.T @ (hy * np.cross(Sv, y)) - Wv.T @ (hy * np.cross(Su, y))


def normal_offset_heights(ls, C0, anchors, X0):
    f, u, v = anchors
    W, Wu, Wv = ls.eval_batch(f, u, v)
    S, Su, Sv = W @ C0, Wu @ C0, Wv @ C0
    n = np.cross(Su, Sv); n /= np.linalg.norm(n, axis=1, keepdims=True)
    return np.einsum("ij,ij->i", X0 - S, n)


# ------------------------------------------------------------------- self test
# if __name__ == "__main__":
#     # 4x4x6 cube-ish quad control mesh is enough to exercise extraordinary vertices.
#     cube_v = np.array([[x, y, z] for x in (-1, 1) for y in (-1, 1) for z in (-1, 1)], float)
#     cube_f = [[0, 1, 3, 2], [4, 6, 7, 5], [0, 4, 5, 1], [2, 3, 7, 6], [0, 2, 6, 4], [1, 5, 7, 3]]
#     # cube_v = np.array([[1,1,1],[-1,-1,1],[-1,1,-1],[1,-1,-1]], float)
#     # cube_f = [[0,2,1],[0,1,3],[0,3,2],[1,2,3]]
#     ls = CatmullClarkLimit(cube_f, len(cube_v))
#     # FE "mesh": dense samples on the limit surface, slightly perturbed off-surface
#     rng = np.random.default_rng(0)
#     pf, ps, pt = ls.face_samples(12)
#     X0 = ls.points(cube_v, pf, ps, pt) + 1e-3 * rng.standard_normal((len(pf), 3))
#     P, anchors, D, dist = build_mapping(ls, cube_v, X0)
#     print("max projection distance:", dist.max())

#     # FD check with J(X) = 0.5 * sum |X - T|^2
#     T = rng.standard_normal(X0.shape)
#     J = lambda C: 0.5 * np.sum((P @ C + D - T) ** 2)
#     G = map_gradient(P, P @ cube_v + D - T)
#     j, d, eps = 3, 1, 1e-6
#     Cp, Cm = cube_v.copy(), cube_v.copy(); Cp[j, d] += eps; Cm[j, d] -= eps
#     print("FD vs adjoint:", (J(Cp) - J(Cm)) / (2 * eps), G[j, d])

#     # FD check of the normal-offset gradient
#     h = normal_offset_heights(ls, cube_v, anchors, X0)
#     def Xn(C):
#         W, Wu, Wv = ls.eval_batch(*anchors)
#         N = np.cross(Wu @ C, Wv @ C); N /= np.linalg.norm(N, axis=1, keepdims=True)
#         return W @ C + h[:, None] * N
#     Jn = lambda C: 0.5 * np.sum((Xn(C) - T) ** 2)
#     Gn = map_gradient_normal_offset(ls, cube_v, anchors, h, Xn(cube_v) - T)
#     print("FD vs adjoint (normal offset):", (Jn(Cp) - Jn(Cm)) / (2 * eps), Gn[j, d])

#     # ---- VTU export for ParaView (demo: J(X) = 0.5 |X - T|^2)
#     from vtu_export import export_results
#     n = 12                                              # grid size used in face_samples(12)
#     quads = [[f*n*n + i*n + j, f*n*n + (i+1)*n + j, f*n*n + (i+1)*n + j + 1, f*n*n + i*n + j + 1]
#              for f in range(ls.n_ptex) for i in range(n - 1) for j in range(n - 1)]
#     Gx = P @ cube_v + D - T                             # nodal gradient dJ/dX
#     M_demo = sp.identity(P.shape[0]) * (24.0 / P.shape[0])   # demo lumped mass (replace with real FE mass)
#     Gr = RieszMap(P, M_demo)(Gx)
#     print("wrote", *export_results("results", X0, quads, cube_v, cube_f, Gx, G, Gr, dist))