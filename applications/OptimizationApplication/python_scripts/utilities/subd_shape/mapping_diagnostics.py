"""
Diagnostics for the FE-node -> limit-surface mapping X = P C + D.

Finds out why FE elements distort under a cage update dC. Three candidate causes are
measured separately, so the worst elements can be attributed to one of them:

1. Projection jump   neighbouring FE nodes are anchored to distant or unrelated foot points
                     (foot_ratio far from 1, no shared support, foot point stuck on a ptex border)
2. Frozen offset     D is a constant vector; when the surface bends, offset nodes are sheared
                     (offset * curvature large; strain drops when the offset is rotated with the normal)
3. The update itself the surface really stretches there (strain also present on the limit surface)

Usage
-----
    from subd_shape.mapping_diagnostics import diagnose_mapping
    rep = diagnose_mapping(ls, C0, X0, fe_cells, P, anchors, D, ctrl_faces, dC=dC)   # prints a summary
    rep["point"], rep["cell"], rep["ctrl"]: {field name: array} per FE node / FE cell / control point.
    Inside Kratos the control writes them with Kratos' VtuOutput ("mapping_diagnostics_output_prefix").

ls        CatmullClarkLimit
C0        (n_ctrl, 3) cage the mapping was built with
X0        (n_fe, 3)   FE node coordinates the mapping was built with
fe_cells  list of node-index lists (tri / quad / polygon)
P, anchors, D   as returned by build_mapping (anchors = (ptex, s, t))
ctrl_faces      cage faces (for the local cage size)
dC        optional (n_ctrl, 3) cage update, e.g. the one of the iteration that distorted the mesh
"""
import numpy as np
import scipy.sparse as sp

from .sensitivity_workflow import nodal_areas


class _Topology:
    """Edges of the FE surface mesh and cell -> edge / node maps as flat arrays (vectorized reductions per cell)."""

    def __init__(self, cells, n_nodes):
        lengths = np.fromiter((len(c) for c in cells), dtype=np.int64, count=len(cells))
        self.starts = np.concatenate(([0], np.cumsum(lengths)[:-1]))
        self.flat_nodes = np.fromiter((int(i) for c in cells for i in c), dtype=np.int64, count=int(lengths.sum()))
        nxt = np.arange(1, len(self.flat_nodes) + 1)
        nxt[self.starts + lengths - 1] = self.starts                      # last node of a cell -> first node
        a, b = self.flat_nodes, self.flat_nodes[nxt]
        key = np.minimum(a, b) * n_nodes + np.maximum(a, b)
        keys, self.flat_edges = np.unique(key, return_inverse=True)       # sorted like (min, max) pairs
        self.edges = np.stack((keys // n_nodes, keys % n_nodes), axis=1)

    def cell_max_of_edges(self, edge_vals):
        return np.maximum.reduceat(np.asarray(edge_vals)[self.flat_edges], self.starts)

    def cell_min_of_edges(self, edge_vals):
        return np.minimum.reduceat(np.asarray(edge_vals)[self.flat_edges], self.starts)

    def cell_max_of_nodes(self, node_vals):
        return np.maximum.reduceat(np.asarray(node_vals)[self.flat_nodes], self.starts)

    def cell_min_of_nodes(self, node_vals):
        return np.minimum.reduceat(np.asarray(node_vals)[self.flat_nodes], self.starts)


def _local_cage_size(ls, ptex, C0, ctrl_faces):
    face_to_ptex = getattr(ls, "face_to_ptex", None)
    if face_to_ptex is None:                       # evaluator without n-gon splitting: ptex == face
        face_to_ptex = np.arange(len(ctrl_faces))
    face = np.searchsorted(face_to_ptex, ptex, side="right") - 1
    size = np.empty(len(ctrl_faces))
    for f, verts in enumerate(ctrl_faces):
        v = C0[np.asarray(verts)]
        size[f] = np.linalg.norm(np.roll(v, -1, axis=0) - v, axis=1).mean()
    return size[face], face


def control_point_coverage(ls, C0, P, X0, fe_cells, n_samples=8, foot_points=None):
    """
    coverage_j = int_FE N_j dA / int_limit N_j dA   (1 = support fully on the FE mesh, ~0 = only a margin).
    Both integrals are taken on the limit surface: the FE cells are placed at their foot points (P C0).
    Control points with small coverage get their weighted sensitivity from a few margin nodes (lumped)
    or make the consistent system (P^T A P) nearly singular.
    """
    S = np.asarray(sp.csr_matrix(P) @ C0) if foot_points is None else foot_points
    area, _ = nodal_areas(S, fe_cells)
    w_fe = np.asarray(sp.csr_matrix(P).T @ area).ravel()
    f, u, v = ls.face_samples(n_samples)
    W, Wu, Wv = ls.eval_batch(f, u, v)
    jac = np.linalg.norm(np.cross(Wu @ C0, Wv @ C0), axis=1) / n_samples ** 2
    w_lim = np.asarray(W.T @ jac).ravel()
    return w_fe / np.maximum(w_lim, 1e-300), w_fe, w_lim


def diagnose_mapping(ls, C0, X0, fe_cells, P, anchors, D, ctrl_faces, dC=None, n_worst=15, verbose=True):
    C0 = np.asarray(C0, float); X0 = np.asarray(X0, float); D = np.asarray(D, float)
    P = sp.csr_matrix(P)
    ptex, s, t = (np.asarray(a) for a in anchors)
    n = len(X0)

    # ---------------- foot points and local frame
    W, Wu, Wv = ls.eval_batch(ptex, s, t)
    S, Su, Sv = W @ C0, Wu @ C0, Wv @ C0
    cr = np.cross(Su, Sv)
    jac = np.linalg.norm(cr, axis=1)
    nrm = cr / np.maximum(jac, 1e-300)[:, None]

    off = np.linalg.norm(D, axis=1)
    off_n = np.einsum("ij,ij->i", D, nrm)                         # signed normal offset
    tang = D - off_n[:, None] * nrm
    tang_frac = np.linalg.norm(tang, axis=1) / np.maximum(off, 1e-300)  # 0 for a true closest point
    floor = 1e-6 * np.linalg.norm(X0.max(axis=0) - X0.min(axis=0))   # float noise of the evaluation
    tang_frac[off < 10 * floor] = 0.0                              # direction of a noise-level offset is meaningless
    on_border = (s <= 1e-9) | (s >= 1 - 1e-9) | (t <= 1e-9) | (t >= 1 - 1e-9)
    h_cage, cage_face = _local_cage_size(ls, ptex, C0, ctrl_faces)

    # ---------------- edge measures
    topo = _Topology(fe_cells, n)
    E = topo.edges
    a, b = E[:, 0], E[:, 1]
    le = np.linalg.norm(X0[b] - X0[a], axis=1)
    foot_ratio = np.linalg.norm(S[b] - S[a], axis=1) / np.maximum(le, 1e-300)
    kappa = np.linalg.norm(nrm[b] - nrm[a], axis=1) / np.maximum(np.linalg.norm(S[b] - S[a], axis=1), 1e-3 * le)
    ck_edge = np.maximum(off[a], off[b]) * kappa                   # offset * curvature
    B = sp.csr_matrix((np.ones_like(P.data), P.indices, P.indptr), shape=P.shape)    # support pattern
    common = np.asarray(B[a].multiply(B[b]).sum(axis=1)).ravel()
    nnz = np.diff(P.indptr)
    overlap = common / np.maximum(1, nnz[a] + nnz[b] - common)
    row_jump = np.asarray(abs(P[a] - P[b]).sum(axis=1)).ravel()

    cell = {
        "foot_ratio_max": topo.cell_max_of_edges(np.where(le > 0, foot_ratio, 1.0)),
        "foot_ratio_min": topo.cell_min_of_edges(foot_ratio),
        "support_overlap_min": topo.cell_min_of_edges(overlap),
        "row_jump_max": topo.cell_max_of_edges(row_jump),
        "offset_x_curvature": topo.cell_max_of_edges(ck_edge),
    }
    coverage, w_fe, w_lim = control_point_coverage(ls, C0, P, X0, fe_cells, foot_points=S)
    # per node: lowest coverage among its control points with a weight above 1% of the row maximum
    row_max = np.maximum.reduceat(np.abs(P.data), P.indptr[:-1]) if P.nnz else np.zeros(n)
    relevant = np.abs(P.data) > 0.01 * np.repeat(row_max, nnz)
    node_cov = np.minimum.reduceat(np.where(relevant, coverage[P.indices], np.inf), P.indptr[:-1])
    node_cov[(nnz == 0) | ~np.isfinite(node_cov)] = 1.0
    cell["min_cp_coverage"] = topo.cell_min_of_nodes(node_cov)
    cell["tangential_offset_max"] = topo.cell_max_of_nodes(tang_frac)
    cell["offset_rel_cage_max"] = topo.cell_max_of_nodes(off / h_cage)

    # ---------------- strain under the update dC
    if dC is not None:
        dC = np.asarray(dC, float)
        dX = P @ dC
        dS, dSu, dSv = W @ dC, Wu @ dC, Wv @ dC
        dcr = np.cross(dSu, Sv) + np.cross(Su, dSv)
        dn = (dcr - np.einsum("ij,ij->i", dcr, nrm)[:, None] * nrm) / np.maximum(jac, 1e-300)[:, None]
        dX_rot = dX + off_n[:, None] * dn                          # offset rotated with the normal (linearized)
        # linearized edge strain e . de / |e|^2 (rigid rotations do not count); for triangles the three edge
        # strains determine the in-plane strain completely
        def edge_strain(Y, dY):
            e = Y[b] - Y[a]
            return np.abs(np.einsum("ij,ij->i", e, dY[b] - dY[a])) / np.maximum(np.einsum("ij,ij->i", e, e), 1e-300)
        strain = edge_strain(X0, dX)
        strain_rot = edge_strain(X0, dX_rot)
        strain_surf = edge_strain(S, dS)
        cell["strain"] = topo.cell_max_of_edges(strain)
        cell["strain_rotated_offset"] = topo.cell_max_of_edges(strain_rot)
        cell["strain_on_limit_surface"] = topo.cell_max_of_edges(strain_surf)

    # ---------------- flags per element
    jump = (cell["foot_ratio_max"] > 3.0) | (cell["support_overlap_min"] < 0.25) | (cell["tangential_offset_max"] > 0.1)
    frozen = cell["offset_x_curvature"] > 0.5
    low_cov = cell["min_cp_coverage"] < 0.3
    cell["flag_projection_jump"] = jump.astype(np.uint8)
    cell["flag_frozen_offset_risk"] = frozen.astype(np.uint8)
    cell["flag_low_cp_coverage"] = low_cov.astype(np.uint8)

    point = {"offset": off, "offset_normal": off_n, "offset_rel_cage": off / h_cage,
             "tangential_offset_fraction": tang_frac, "foot_on_ptex_border": on_border.astype(np.uint8),
             "ptex_face": ptex.astype(np.int32), "cage_face": cage_face.astype(np.int32),
             "support_size": np.diff(P.indptr).astype(np.int32), "foot_point": S,
             "node_min_cp_coverage": node_cov}
    if dC is not None:
        point["dX"] = dX
        point["dX_rotated_offset"] = dX_rot

    ctrl = {"coverage": coverage, "int_N_fe": w_fe, "int_N_limit": w_lim}
    if dC is not None:
        ctrl["dC"] = dC
    report = {"point": point, "cell": cell, "ctrl": ctrl, "edges": E}
    if verbose:
        print(summary_text(report, n_worst))
    return report


def _q(x):
    return "  ".join(f"{p}%={np.percentile(x, p):.3g}" for p in (50, 90, 99, 100))


def summary_text(rep, n_worst=15):
    """Text summary of a diagnose_mapping report (also printed when verbose=True)."""
    pt, ce = rep["point"], rep["cell"]
    L = ["== mapping diagnostics ==",
         f"FE nodes {len(pt['offset'])}, elements {len(ce['foot_ratio_max'])}",
         f"offset |D| / local cage edge : {_q(pt['offset_rel_cage'])}",
         f"tangential offset fraction   : {_q(pt['tangential_offset_fraction'])}   (0 = true closest point)",
         f"foot points on a ptex border : {int(pt['foot_on_ptex_border'].sum())}",
         f"foot ratio max per element   : {_q(ce['foot_ratio_max'])}   (~1 = continuous anchoring)",
         f"support overlap min / elem.  : {_q(ce['support_overlap_min'])}   (0 = neighbours share no control point)",
         f"offset x curvature / elem.   : {_q(ce['offset_x_curvature'])}   (>0.5 shear risk, >=1 offset folds)",
         f"control point coverage      : {_q(rep['ctrl']['coverage'])}   (int_FE N / int_limit N; <0.3 = only a margin on the mesh)",
         f"elements flagged: projection jump {int(ce['flag_projection_jump'].sum())}, "
         f"frozen-offset risk {int(ce['flag_frozen_offset_risk'].sum())}, low cp coverage {int(ce['flag_low_cp_coverage'].sum())}"]
    if "strain" in ce:
        st, sr, ss = ce["strain"], ce["strain_rotated_offset"], ce["strain_on_limit_surface"]
        L.append(f"edge strain e.de/|e|^2 / elem.: {_q(st)}")
        k = max(1, len(st) // 100)
        worst = np.argsort(st)[::-1][:k]
        L.append(f"worst 1% elements ({k}): jump-flagged {ce['flag_projection_jump'][worst].mean():.0%}, "
                 f"low-coverage-flagged {ce['flag_low_cp_coverage'][worst].mean():.0%}, "
                 f"mean strain {st[worst].mean():.3g} -> with rotated offset {sr[worst].mean():.3g}, "
                 f"on limit surface {ss[worst].mean():.3g}")
        L.append("verdict: " + _verdict(ce, worst))
        L.append(f"{'elem':>7} {'strain':>9} {'rot.off':>9} {'surface':>9} {'footmax':>8} {'overlap':>8} {'tang':>6} {'c*kappa':>8} {'mincov':>7}")
        for e in np.argsort(st)[::-1][:n_worst]:
            L.append(f"{e:7d} {st[e]:9.3g} {sr[e]:9.3g} {ss[e]:9.3g} {ce['foot_ratio_max'][e]:8.3g} "
                     f"{ce['support_overlap_min'][e]:8.2f} {ce['tangential_offset_max'][e]:6.2f} {ce['offset_x_curvature'][e]:8.3g} {ce['min_cp_coverage'][e]:7.2f}")
    return "\n".join(L)


def _verdict(ce, worst):
    st = ce["strain"][worst].mean()
    if st < 1e-5:
        return "no distortion: the worst strain is at round-off level"
    jump = ce["flag_projection_jump"][worst].mean()
    rot_gain = 1 - ce["strain_rotated_offset"][worst].mean() / max(st, 1e-300)
    surf = ce["strain_on_limit_surface"][worst].mean() / max(st, 1e-300)
    cov = ce["flag_low_cp_coverage"][worst].mean()
    parts = []
    if cov > 0.5:
        parts.append(f"{cov:.0%} of the worst elements are seen by control points whose support lies mostly off the FE mesh "
                     "-> sensitivity weighting / update of partly covered control points")
    if jump > 0.5:
        parts.append("most worst elements sit on projection jumps -> fix the anchoring (seeded projection, cage fit)")
    if rot_gain > 0.3:
        parts.append(f"rotating the offset removes {rot_gain:.0%} of the strain -> frozen offset D (cage fit, normal-rotating offset)")
    if surf > 0.7 and jump <= 0.5 and cov <= 0.5:
        parts.append("the limit surface itself stretches as much -> the update dC is the cause (step size, filter)")
    return "; ".join(parts) if parts else "no single dominant cause; inspect the VTU fields"
