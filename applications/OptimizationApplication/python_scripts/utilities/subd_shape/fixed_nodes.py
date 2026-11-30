"""
Fixed FE nodes (supports) with control points as design variables.

Because X = P C + D is linear in C, a node i stays exactly in place iff  P_i dC = 0  (per coordinate).
Zeroing the nodal gradient of a fixed node does NOT achieve this: neighbouring control points still move it.
The constraint therefore acts on the control point update. With metric K (the matrix that turns the
unweighted control point gradient r = P^T g_int into the weighted step: K dC = r) the constrained step is

        [ K   Q^T ] [dC]   [ r ]
        [ Q    0  ] [lam] = [ 0 ]          Q dC = 0  <=>  P_F dC = 0

K = I            : cp_weighting off  -> Euclidean projection of P^T g_int
K = diag(int N)  : lumped Kiendl weighting
K = P^T M P + ...: consistent weighting
Many fixed nodes along a boundary depend on the same few control points, so P_F is rank deficient. Q is therefore
an orthonormal basis of the row space of P_F (from an eigendecomposition of the small Gram matrix P_F^T P_F on the
involved control points), which keeps the KKT matrix non-singular.

Per-node degrees of freedom are supported (e.g. a roller support: only the normal direction fixed), and control points
can additionally be frozen directly (corner / boundary control points).
"""
import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import splu


def _constraint_matrix(P, nodes, fixed_ctrl, tol):
    m = P.shape[1]
    blocks = []
    if len(nodes):
        blocks.append(P[nodes])
    if fixed_ctrl is not None and len(fixed_ctrl):
        fc = np.asarray(fixed_ctrl, dtype=int)
        blocks.append(sp.csr_matrix((np.ones(len(fc)), (np.arange(len(fc)), fc)), shape=(len(fc), m)))
    if not blocks:
        return None, 0, 0
    B = sp.vstack(blocks).tocsr()
    cols = np.unique(B.nonzero()[1])
    Bs = B[:, cols]
    G = (Bs.T @ Bs).toarray()
    w, V = np.linalg.eigh(G)
    keep = w > tol * w.max()
    Qs = V[:, keep].T                                   # (r x k) orthonormal rows
    r = Qs.shape[0]
    Q = sp.csr_matrix((Qs.ravel(), (np.repeat(np.arange(r), len(cols)), np.tile(cols, r))), shape=(r, m))
    return Q, r, len(cols)


class FixedNodeConstraint:
    def __init__(self, mapper, fixed_nodes, dofs=(0, 1, 2), fixed_ctrl=None, rank_tol=1e-10):
        """
        mapper      : SensitivityMapper
        fixed_nodes : indices of FE nodes (rows of X0) that must not move
        dofs        : coordinate directions held fixed. Tuple, e.g. (0,1,2) -> all fixed nodes;
                      or dict {node: tuple} for per-node directions (e.g. {17: (2,)} fixes only z).
        fixed_ctrl  : optional control point indices that are frozen in all directions
        """
        self.mp = mapper
        P = mapper.P.tocsr()
        m = P.shape[1]
        fixed_nodes = np.asarray(fixed_nodes, dtype=int)
        if isinstance(dofs, dict):
            per_node = {int(n): tuple(dofs[n]) for n in fixed_nodes}
        else:
            per_node = {int(n): tuple(dofs) for n in fixed_nodes}
        self.fixed_ctrl = np.asarray(fixed_ctrl if fixed_ctrl is not None else [], dtype=int)
        self.nodes_d = [np.array([n for n, ds in per_node.items() if d in ds], dtype=int) for d in range(3)]
        self.Q, self.info = [], []
        for d in range(3):
            Q, r, k = _constraint_matrix(P, self.nodes_d[d], fixed_ctrl, rank_tol)
            self.Q.append(Q)
            self.info.append({"dof": d, "fixed_nodes": len(self.nodes_d[d]), "rank": r,
                              "involved_ctrl": k, "free_ctrl_dofs": m - r})
            if r >= m:
                print(f"WARNING: coordinate {d}: constraints remove ALL {m} design degrees of freedom")
        self._lu, self._key = [None] * 3, None

    # ---- metric K matching the active weighting switches
    def _metric(self, cfg):
        mp, m = self.mp, self.mp.P.shape[1]
        if not cfg.cp_weighting:
            return sp.identity(m, format="csc")
        if cfg.cp_weighting_type == "lumped":
            w = np.maximum(mp.cp_weight, cfg.cp_weight_floor * mp.cp_weight.max())
            return sp.diags(w).tocsc()
        K = mp.P.T @ sp.diags(mp.area) @ mp.P + cfg.reg * sp.identity(m)
        if cfg.smoothing is not None and cfg.smoothing_alpha > 0:
            K = K + cfg.smoothing_alpha * cfg.smoothing
        return K.tocsc()

    def _signature(self, cfg):
        """Cheap, array-free cache key: mapper geometry version + the switches that enter the metric K."""
        return (self.mp.version, cfg.cp_weighting, cfg.cp_weighting_type, cfg.reg,
                cfg.smoothing_alpha, cfg.cp_weight_floor)

    def _factorize(self, cfg):
        m = self.mp.P.shape[1]
        K = self._metric(cfg)
        for d in range(3):
            if self.Q[d] is None:
                self._lu[d] = splu(K)
            else:
                r = self.Q[d].shape[0]
                self._lu[d] = splu(sp.bmat([[K, self.Q[d].T], [self.Q[d], None]]).tocsc())
        self._key = self._signature(cfg)

    def project(self, res, cfg=None):
        """
        Constrained control point gradient (same sign as the gradient: update C <- C - alpha * result).
        res: SensitivityResult from mapper.map(); its Gc_unweighted (= P^T g_int) is the right hand side.
        """
        cfg = cfg or self.mp.cfg
        if self._key != self._signature(cfg):
            self._factorize(cfg)                          # geometry changed (refresh) or switches changed
        r_all = res.Gc_unweighted
        m = r_all.shape[0]
        out = np.zeros_like(r_all)
        for d in range(3):
            rhs = r_all[:, d]
            if self.Q[d] is not None:
                rhs = np.concatenate([rhs, np.zeros(self.Q[d].shape[0])])
            out[:, d] = self._lu[d].solve(rhs)[:m]
        return out

    def null_project(self, V):
        """
        Euclidean projection of the control point increment V (m x 3) onto {P_F V = 0} (per coordinate):  V - Q^T Q V.
        Q has orthonormal rows, so this is a symmetric projector. Used when a reparametrization (cage filter) sits
        between the design variables and the control points: dC = Pi F dz with the adjoint g_z = F^T Pi g_C.
        """
        V = np.asarray(V, float)
        out = V.copy()
        for d in range(3):
            if self.Q[d] is not None:
                out[:, d] -= self.Q[d].T @ (self.Q[d] @ V[:, d])
        return out

    def violation(self, dC):
        """max |P_F dC| : how far fixed nodes would move for the control point increment dC (should be ~0)."""
        v = 0.0
        for d in range(3):
            if len(self.nodes_d[d]):
                v = max(v, np.abs(self.mp.P[self.nodes_d[d]] @ dC[:, d]).max())
        return v
