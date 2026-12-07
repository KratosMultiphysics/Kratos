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

_BOUNDARIES = ("none", "edge_only", "edge_and_corner")


def _core_class():
    """
    The C++ evaluator (OpenSubdiv) compiled into the OptimizationApplication:
    KratosMultiphysics.OptimizationApplication.ControlUtils.CatmullClarkLimitCore.
    A developer build without Kratos may provide the same class as module `_subd_core_standalone`.
    """
    try:
        import KratosMultiphysics.OptimizationApplication as KratosOA
        core = KratosOA.ControlUtils.CatmullClarkLimitCore
    except (ImportError, AttributeError) as kratos_error:
        try:
            from _subd_core_standalone import CatmullClarkLimitCore as core
        except ImportError:
            raise ImportError("The Catmull-Clark limit evaluator (OpenSubdiv) is not available. Build the "
                              "OptimizationApplication with OPTIMIZATION_APPLICATION_USE_OPENSUBDIV=ON "
                              f"(see custom_external_libraries/README.md). [ original error: {kratos_error} ]") from None
    if not core.IsAvailable():
        raise ImportError("The OptimizationApplication was compiled with OPTIMIZATION_APPLICATION_USE_OPENSUBDIV=OFF, "
                          "so the Catmull-Clark limit evaluator is not available.")
    return core


class CatmullClarkLimit:
    def __init__(self, faces, n_verts, creases=None, boundary="edge_and_corner", isolation=3):
        """
        faces     : list of vertex-index lists (or (nf,k) int array) of the control polygon
        creases   : optional list of (v0, v1, sharpness) semi-sharp / infinitely sharp (use 10) edges
        boundary  : 'none' | 'edge_only' | 'edge_and_corner'  (open control meshes)
        isolation : adaptive refinement depth for patch construction (3 is a good default)
        """
        counts = np.array([len(f) for f in faces], dtype=np.int32)
        flat = np.concatenate([np.asarray(f, dtype=np.int32) for f in faces])
        if creases:
            cp = np.array([[a, b] for a, b, _ in creases], dtype=np.int32).ravel()
            cw = np.array([w for *_, w in creases], dtype=np.float64)
        else:
            cp, cw = np.zeros(0, np.int32), np.zeros(0)
        if boundary not in _BOUNDARIES:
            raise ValueError(f"boundary must be one of {_BOUNDARIES}, got {boundary!r}")
        self._core = _core_class()(counts, flat, int(n_verts), cp, cw, boundary, int(isolation))
        self.n_ctrl = self._core.GetNumberOfControlVertices()
        self.n_ptex = self._core.GetNumberOfPtexFaces()
        self.face_to_ptex = np.concatenate([[0], np.cumsum(np.where(counts == 4, 1, counts))[:-1]])
        self._S = self._compose_point_matrix()      # (n_points x n_ctrl)

    def _compose_point_matrix(self):
        """Matrix expressing every OpenSubdiv point (control | refined | local) via control vertices."""
        nC = self.n_ctrl
        nRef, rp, ri, rw = self._core.GetRefinementStencils()
        nLoc, lp, li, lw = self._core.GetLocalPointStencils()
        A = sp.vstack([sp.identity(nC, format="csr"),
                       sp.csr_matrix((rw, ri, rp), shape=(nRef, nC))]).tocsr()
        blocks = [A]
        if nLoc > 0:
            L = sp.csr_matrix((lw, li, lp), shape=(nLoc, nC + nRef))   # local pts from ctrl+refined pts
            blocks.append(L @ A)
        S = sp.vstack(blocks).tocsr()
        assert S.shape[0] == self._core.GetNumberOfPoints()
        return S

    # ---------------------------------------------------------------- evaluation
    def eval_batch(self, ptex, s, t):
        """-> W, Wu, Wv : CSR (n x n_ctrl). Position = W@C, tangents = Wu@C, Wv@C."""
        ptex = np.ascontiguousarray(ptex, dtype=np.int32)
        s = np.ascontiguousarray(s, dtype=np.float64)
        t = np.ascontiguousarray(t, dtype=np.float64)
        indptr, ind, w, wu, wv = self._core.EvaluateBasis(ptex, s, t)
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
def _project(ls, C, X, k_cand, iters, tol, n_samples):
    """One projection pass: projected Gauss-Newton from the k_cand nearest samples, best candidate wins."""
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


def _noise_floor(X):
    """Distances below this are float noise of the single precision evaluation (relative 1e-6 of the model size)."""
    X = np.asarray(X, float)
    return 1e-6 * max(np.linalg.norm(X.max(axis=0) - X.min(axis=0)), 1e-300)


def _stuck_on_border(ls, C, X, f, u, v, dist, tangential_tol=0.05, floor=None):
    """
    Nodes whose foot point is clamped on a ptex border while the residual X - S still has a tangential part:
    the true closest point lies on another face that was not among the candidates.
    """
    on_border = (u <= 0.0) | (u >= 1.0) | (v <= 0.0) | (v >= 1.0)
    if not on_border.any():
        return on_border
    W, Wu, Wv = ls.eval_batch(f, u, v)
    Su, Sv = Wu @ C, Wv @ C
    n = np.cross(Su, Sv); n /= np.maximum(np.linalg.norm(n, axis=1, keepdims=True), 1e-300)
    r = X - W @ C
    tang = np.linalg.norm(r - np.einsum("ij,ij->i", r, n)[:, None] * n, axis=1)
    floor = _noise_floor(X) if floor is None else floor
    return on_border & (dist > floor) & (tang > tangential_tol * dist)


def project_nodes(ls, C, X, k_cand=4, iters=40, tol=1e-7, n_samples=4, retry_k_cand=32, retry_n_samples=8,
                  retry_distance_factor=100.0, verify_n_samples=8, return_info=False):
    """
    Batched closest-point projection of FE nodes X onto the limit surface S(C).
    Starts from the k_cand nearest surface samples and runs projected Gauss-Newton
    (u,v clamped to [0,1] of the candidate ptex face); the best candidate per node wins.
    Nodes that end clamped on a ptex border although the closest point lies beyond it (none of the
    candidates was on the right face) are projected again with retry_k_cand / retry_n_samples
    Nodes farther from the surface than retry_distance_factor * the median distance (and above the float noise
    floor) are projected again as well: they may have converged on a wrong face away from its border.
    Finally every node is checked against a denser sampling (verify_n_samples per ptex face side): a surface
    sample closer than the foot point proves that the foot point is not the closest point (a local minimum
    on a wrong face), and such nodes are projected again too.
    (retry_k_cand = 0 switches the retry off). Without the retry such nodes get the weights of a wrong
    surface point, which shows as jumps / zig-zags at the margin of control point supports.
    tol is limited by OpenSubdiv's single-precision (s,t); 1e-7 is the practical floor.
    Returns ptex, s, t, dist  (all length n_nodes) [, info dict].
    """
    X = np.asarray(X, float)
    f, u, v, dist = _project(ls, C, X, k_cand, iters, tol, n_samples)
    info = {"n_stuck": 0, "n_retried_improved": 0, "n_still_stuck": 0}
    if retry_k_cand and retry_k_cand > 0:
        floor = _noise_floor(X)
        outlier = dist > max(floor, retry_distance_factor * np.median(dist))
        flagged = _stuck_on_border(ls, C, X, f, u, v, dist, floor=floor) | outlier
        if verify_n_samples and verify_n_samples > 0:
            vf, vs, vt = ls.face_samples(max(verify_n_samples, n_samples))
            d_sample, _ = cKDTree(ls.points(C, vf, vs, vt)).query(X, k=1)
            flagged |= d_sample < dist - floor                  # a sample is closer: not the closest point
        stuck = np.flatnonzero(flagged)
        info["n_stuck"] = len(stuck)
        if len(stuck):
            f2, u2, v2, d2 = _project(ls, C, X[stuck], max(retry_k_cand, k_cand), iters, tol,
                                      max(retry_n_samples, n_samples))
            better = d2 < dist[stuck]
            idx = stuck[better]
            f[idx], u[idx], v[idx], dist[idx] = f2[better], u2[better], v2[better], d2[better]
            info["n_retried_improved"] = int(better.sum())
            still = _stuck_on_border(ls, C, X[stuck], f[stuck], u[stuck], v[stuck], dist[stuck], floor=floor)
            if verify_n_samples and verify_n_samples > 0:
                still |= d_sample[stuck] < dist[stuck] - floor
            info["n_still_stuck"] = int(still.sum())
    return (f, u, v, dist, info) if return_info else (f, u, v, dist)


def build_mapping(ls, C0, X0, return_info=False, **kw):
    """Anchor FE nodes; return P (n x m), anchors (ptex,s,t), D, projection distances [, projection info]."""
    f, u, v, dist, info = project_nodes(ls, C0, X0, return_info=True, **kw)
    P = ls.eval_batch(f, u, v)[0]
    D = X0 - P @ C0              # constant offset, consistent with the stored (float32-accurate) P
    return (P, (f, u, v), D, dist, info) if return_info else (P, (f, u, v), D, dist)


# -------------------------------------------------------------------- gradients
def map_gradient(P, Gx):
    """dJ/dC = P^T dJ/dX for x = P C + D."""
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
