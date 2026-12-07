"""
Kratos-free core of the subdivision shape control.

Bundles the pieces developed so far behind one small interface:

    X = P C + D                       (anchors / limit surface weights, constant offsets D)
    Gc = W^-1 P^T (A g)               (switchable stages: fe_area_weighting, cp_weighting)
    Gc <- K-orthogonal projection     (fixed FE nodes / fixed control points)

Everything is plain numpy / scipy, so the logic is unit-testable without a Kratos build.
The Kratos Control (subdivision_shape_control.py) is a thin adapter around this class.
"""
import numpy as np

from .sensitivity_workflow import SensitivityMapper, WeightingConfig
from .fixed_nodes import FixedNodeConstraint


class SubdivisionShapeMapper:
    def __init__(self, ls, C0, X0, fe_cells, weighting=None, fixed_nodes=None, fixed_dofs=(0, 1, 2),
                 fixed_ctrl=None, anchor_kwargs=None, max_anchor_distance=None):
        """
        ls          : CatmullClarkLimit (anything providing eval_batch / face_samples / points)
        C0, X0      : reference control points (m,3) and FE surface nodes (n,3)
        fe_cells    : FE surface cells as lists of 0-based row indices into X0 (for nodal areas)
        weighting   : WeightingConfig with the on/off switches
        fixed_nodes : FE node rows that must not move (in the directions given by fixed_dofs, which may also
                      be a dict {row: (dofs...)})
        fixed_ctrl  : control point rows that are frozen
        max_anchor_distance : raise if an FE node is farther than this from the limit surface at anchoring
        """
        self.cfg = weighting or WeightingConfig()
        self.mp = SensitivityMapper(ls, np.asarray(C0, float), np.asarray(X0, float), fe_cells,
                                    self.cfg, **(anchor_kwargs or {}))
        dist = self.mp.dist
        self.anchor_report = {"max": float(dist.max()), "mean": float(dist.mean()),
                              "worst_node": int(dist.argmax()), **self.mp.anchor_info}
        if max_anchor_distance is not None and dist.max() > max_anchor_distance:
            raise RuntimeError(f"FE node {self.anchor_report['worst_node']} is {dist.max():.3e} away from the limit "
                               f"surface (allowed {max_anchor_distance:.3e}). Check that the control polygon "
                               f"describes the FE surface.")
        has_fixed = (fixed_nodes is not None and len(fixed_nodes) > 0) or \
                    (fixed_ctrl is not None and len(fixed_ctrl) > 0)
        self.constraint = None
        if has_fixed:
            self.constraint = FixedNodeConstraint(self.mp, np.asarray(fixed_nodes if fixed_nodes is not None else [], dtype=int),
                                                  dofs=fixed_dofs, fixed_ctrl=fixed_ctrl)

    # ---- properties
    @property
    def P(self):
        return self.mp.P

    @property
    def n_ctrl(self):
        return self.mp.P.shape[1]

    @property
    def control_points(self):
        return self.mp.C

    # ---- forward map: control update -> FE node displacement (exact, the map is linear)
    def control_to_physical(self, dC):
        return self.mp.P @ np.asarray(dC, float)

    def apply_control_update(self, dC):
        """Move the control polygon and refresh the geometry dependent weights (areas, shape function integrals)."""
        self.mp.refresh(self.mp.C + np.asarray(dC, float))

    # ---- backward map: integrated / density FE gradient -> control point gradient
    def map_gradient(self, Gx, constrained=True):
        """
        constrained=True : fixed nodes / control points handled by the K-orthogonal KKT projection (design variables
                           are the control points).
        constrained=False: weighted control point gradient WITHOUT constraint handling. Use together with
                           project_update / null_project when a cage filter sits between design variables and
                           control points (the constraint is then enforced on the filtered update).
        """
        res = self.mp.map(np.asarray(Gx, float), self.cfg)
        if constrained and self.constraint is not None:
            Gc = self.constraint.project(res, self.cfg)
        else:
            Gc = res.Gc
        return Gc, res

    def null_project(self, V):
        """Euclidean projection of a control point field onto the space that keeps fixed nodes/points in place."""
        return np.asarray(V, float).copy() if self.constraint is None else self.constraint.null_project(V)

    def fixed_node_motion(self, dC):
        """max displacement the control update dC would cause at the fixed nodes (should be ~0)."""
        return 0.0 if self.constraint is None else self.constraint.violation(np.asarray(dC, float))
