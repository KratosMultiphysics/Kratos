"""
Interactive inspector of the FE-node <-> control-point mapping P  (X = P C + D).

write_inspector_html(path, mapper, cage_faces, ...) writes ONE self-contained html file (no internet, no server):

    * click a control point -> the FE nodes in its column of P are highlighted (colour = weight)
    * click an FE node      -> the control points in its row of P are highlighted
    * fixed FE nodes / fixed control points from the settings are marked, and so is what the constraint implies:
        - "effective freedom" of a control point  = |Pi e_j|          (1 = free, 0 = cannot move)
        - "mobility" of an FE node                = |P_i Pi| / |P_i|  (1 = free, 0 = cannot move)
      with Pi the projector onto the update space that keeps the fixed nodes / points in place (the same Pi the
      control uses with the cage filter), evaluated per coordinate direction.
    * a spy plot of P with the selected row / column highlighted (click = select, shift-click = select FE node)
"""
import json
import numpy as np
import scipy.sparse as sp

from .inspector_template import TEMPLATE


def _freedom_and_mobility(mapper):
    """Per coordinate direction: control point freedom (m,3) and FE node mobility (n,3)."""
    P = mapper.P.tocsr()
    n, m = P.shape
    freedom = np.ones((m, 3))
    mobility = np.ones((n, 3))
    con = mapper.constraint
    if con is None:
        return freedom, mobility
    row_norm = np.sqrt(np.asarray(P.multiply(P).sum(axis=1)).ravel())
    for d in range(3):
        Q = con.Q[d]
        if Q is None:
            continue
        Q = sp.csr_matrix(Q)
        qcol2 = np.asarray(Q.multiply(Q).sum(axis=0)).ravel()           # |Q[:, j]|^2
        freedom[:, d] = np.sqrt(np.clip(1.0 - qcol2, 0.0, 1.0))        # |Pi e_j|
        PQ = (P @ Q.T).tocsr()
        PPi = (P - PQ @ Q).tocsr()                                      # P Pi
        pn = np.sqrt(np.asarray(PPi.multiply(PPi).sum(axis=1)).ravel())
        mobility[:, d] = np.where(row_norm > 0, pn / np.maximum(row_norm, 1e-300), 1.0)
    return freedom, mobility


def build_inspector_data(mapper, cage_faces, fe_ids=None, cp_ids=None, title="Subdivision shape mapping", fixed_ctrl=None):
    mp = mapper.mp
    P = mapper.P.tocsr()
    n, m = P.shape
    C, X = np.asarray(mp.C, float), np.asarray(mp.X, float)
    freedom, mobility = _freedom_and_mobility(mapper)

    fe_fixed = np.zeros(n, dtype=int)                                   # bit d set: coordinate d fixed by the settings
    cp_fixed = np.zeros(m, dtype=int)
    con = mapper.constraint
    if con is not None:
        for d in range(3):
            fe_fixed[con.nodes_d[d]] |= (1 << d)
        if fixed_ctrl is None:                                           # older FixedNodeConstraint without the attribute
            fixed_ctrl = getattr(con, "fixed_ctrl", [])
    if fixed_ctrl is not None and len(fixed_ctrl):
        cp_fixed[np.asarray(fixed_ctrl, dtype=int)] = 1

    r = lambda a, k=6: np.round(np.asarray(a, float), k).tolist()
    return {
        "title": title,
        "C": r(C, 6), "X": r(X, 6),
        "cageFaces": [list(map(int, f)) for f in cage_faces],
        "feCells": [list(map(int, c)) for c in mp.cells],
        "P": {"indptr": P.indptr.tolist(), "indices": P.indices.tolist(), "data": r(P.data, 6), "shape": [n, m]},
        "feIds": [int(i) for i in (fe_ids if fe_ids is not None else range(1, n + 1))],
        "cpIds": [int(i) for i in (cp_ids if cp_ids is not None else range(1, m + 1))],
        "feFixed": fe_fixed.tolist(), "cpFixed": cp_fixed.tolist(),
        "cpFreedom": r(freedom, 4), "feMobility": r(mobility, 4),
        "anchorDist": r(mp.dist, 8),
    }


def write_inspector_html(path, mapper, cage_faces, fe_ids=None, cp_ids=None, title="Subdivision shape mapping", fixed_ctrl=None):
    data = build_inspector_data(mapper, cage_faces, fe_ids, cp_ids, title, fixed_ctrl)
    payload = json.dumps(data, separators=(",", ":")).replace("</", "<\\/")
    with open(path, "w", encoding="utf-8") as f:
        f.write(TEMPLATE.replace("/*DATA*/null", payload, 1).replace("__TITLE__", title))
    return path
