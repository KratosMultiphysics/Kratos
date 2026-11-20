"""
Consistent sensitivity workflow:  nodal FE gradient  ->  control point gradient

    stage 1 (FE discretization):   g_int = A g            A = diag(nodal areas)   [switch: fe_area_weighting]
    stage 2 (control polygon):     g_c   = W^-1 P^T g_int                          [switch: cp_weighting]
                                   W = diag(P^T a)   with  (P^T a)_j = sum_i N_j(x_i) a_i ~ int N_j dGamma

Stage 1 turns a nodal sensitivity DENSITY (per unit area) into an integrated nodal quantity, which removes
the dependence on the FE mesh density. Skip it (switch off) if the solver already delivers integrated nodal
sensitivities, e.g. a discrete adjoint that contains the nodal areas.

Stage 2 is the sensitivity weighting after Kiendl, Schmidt, Wuechner, Bletzinger (isogeometric shape
optimization of shells, CMAME 2014): a control point sensitivity grows or shrinks with the size of its area of
influence, so it is divided by the integral of its shape function over the surface. Result: a local
(N-weighted) average of the density, independent of control mesh refinement.
Two variants:
    "lumped"     : divide by int N_j dGamma  (diagonal weighting matrix, cheap)
    "consistent" : solve (P^T M P + reg I + alpha K) dC = P^T g_int,  M = diag(a) (L2 projection).
                   The row sums of P^T M P equal P^T a (partition of unity), so "lumped" is the
                   row-sum lumped version of "consistent".

The weighting matrices depend on the current geometry (nodal areas): call refresh(C) after each design update.
"""
from dataclasses import dataclass
import numpy as np
import scipy.sparse as sp

# from cc_limit import build_mapping, RieszMap
# from vtu_export import export_results
from controls.shape.subdivision_limit_surface.cc_limit import build_mapping, RieszMap

import KratosMultiphysics as Kratos
from KratosMultiphysics.OptimizationApplication.utilities.union_utilities import SupportedSensitivityFieldVariableTypes

def Factory(model: Kratos.Model, filtering_model_part_name: str, filtering_variable: SupportedSensitivityFieldVariableTypes, data_location: Kratos.Globals.DataLocation, parameters: Kratos.Parameters) -> Filter:
    return SensitivityMapper(model, filtering_model_part_name, filtering_variable, data_location, parameters)


# ----------------------------------------------------------------------------- FE nodal areas
def nodal_areas(X, cells):
    """
    Lumped nodal areas of a surface mesh with triangles, quads and polygons.
    Every cell area (fan around the cell centroid, valid for non-planar cells) is split equally over its nodes.
    Returns (node_area (n,), cell_area (m,)).
    """
    X = np.asarray(X, float)
    node_area = np.zeros(len(X))
    cell_area = np.zeros(len(cells))
    lens = np.array([len(c) for c in cells])
    for k in np.unique(lens):
        sel = np.flatnonzero(lens == k)
        idx = np.array([cells[i] for i in sel])                 # (m,k)
        V = X[idx]                                              # (m,k,3)
        c = V.mean(axis=1, keepdims=True)
        D = V - c
        A = 0.5 * np.linalg.norm(np.cross(D, np.roll(D, -1, axis=1)), axis=2).sum(axis=1)
        cell_area[sel] = A
        np.add.at(node_area, idx.ravel(), np.repeat(A / k, k))
    return node_area, cell_area


# ----------------------------------------------------------------------------- configuration
@dataclass
class WeightingConfig:
    fe_area_weighting: bool = True        # stage 1 on/off (multiply nodal density by nodal area)
    cp_weighting: bool = True             # stage 2 on/off (Kiendl sensitivity weighting)
    cp_weighting_type: str = "lumped"     # "lumped" | "consistent"
    cp_weight_floor: float = 1e-8         # control points with int N dGamma below floor*max get zero sensitivity
    reg: float = 1e-10                    # consistent variant: Tikhonov term
    smoothing: object = None              # consistent variant: optional sparse SPD matrix K (e.g. graph Laplacian + I)
    smoothing_alpha: float = 0.0


@dataclass
class SensitivityResult:
    Gx_input: np.ndarray        # nodal gradient as given
    Gx_integrated: np.ndarray   # after stage 1
    Gc_unweighted: np.ndarray   # P^T Gx_integrated (no stage 2)
    Gc: np.ndarray              # final control point gradient
    node_area: np.ndarray
    cp_weight: np.ndarray       # int N_j dGamma
    n_uncovered: int            # control points without (sufficient) FE support


# ----------------------------------------------------------------------------- mapper
class SensitivityMapper:
    def __init__(self, ls, C0, X0, fe_cells, config=None, **anchor_kwargs):
        """
        ls        : CatmullClarkLimit (or anything with eval_batch / face_samples / points)
        C0, X0    : reference control points and FE surface nodes
        fe_cells  : FE surface cells (tri / quad / polygon index lists) -> used for nodal areas
        """
        self.ls, self.cells = ls, [np.asarray(c) for c in fe_cells]
        self.cfg = config or WeightingConfig()
        self.P, self.anchors, self.D, self.dist = build_mapping(ls, C0, X0, **anchor_kwargs)
        self._riesz = None
        self.refresh(C0)

    def refresh(self, C):
        """Update geometry dependent quantities (nodal areas, shape function integrals) for control points C."""
        self.C = np.asarray(C, float)
        self.X = self.P @ self.C + self.D
        self.area, _ = nodal_areas(self.X, self.cells)
        self.cp_weight = self.P.T @ self.area
        self._riesz = None                                 # factorization rebuilt lazily

    def _get_riesz(self, cfg):
        if self._riesz is None:
            self._riesz = RieszMap(self.P, sp.diags(self.area), reg=cfg.reg,
                                   smoothing=cfg.smoothing, alpha=cfg.smoothing_alpha)
        return self._riesz

    def map(self, Gx, config=None):
        """Map the nodal gradient Gx (n_nodes x 3) to control points; `config` overrides the stored switches."""
        cfg = config or self.cfg
        Gx = np.asarray(Gx, float)
        g_int = self.area[:, None] * Gx if cfg.fe_area_weighting else Gx
        Gc_raw = self.P.T @ g_int

        valid = self.cp_weight > cfg.cp_weight_floor * self.cp_weight.max()
        if not cfg.cp_weighting:
            Gc = Gc_raw
        elif cfg.cp_weighting_type == "lumped":
            Gc = np.zeros_like(Gc_raw)
            Gc[valid] = Gc_raw[valid] / self.cp_weight[valid, None]
        elif cfg.cp_weighting_type == "consistent":
            Gc = self._get_riesz(cfg)(g_int)
        else:
            raise ValueError("cp_weighting_type must be 'lumped' or 'consistent'")
        return SensitivityResult(Gx, g_int, Gc_raw, Gc, self.area, self.cp_weight, int((~valid).sum()))

    
    def MapBackward(self, Gx, config=None):
        """Perform backward mapping of FEM gradients with the map function."""
        sens_result = self.map(Gx, config=config)

        return sens_result.Gc

    def MapForward(self, Dc, config=None):
        """Perform forward mapping of CP updates."""
        cfg = config or self.cfg
        Dc = np.asarray(Dc, float)
        d_int = self.area[:, None] * Dc if cfg.fe_area_weighting else Dc
        Dx_raw = self.P @ d_int

        valid = self.cp_weight > cfg.cp_weight_floor * self.cp_weight.max()
        if not cfg.cp_weighting:
            Dx = Dx_raw
        elif cfg.cp_weighting_type == "lumped":
            Dx = np.zeros_like(Dx_raw)
            Dx[valid] = Dx_raw[valid] / self.cp_weight[valid, None]
        elif cfg.cp_weighting_type == "consistent":
            Dx = self._get_riesz(cfg)(d_int)
        else:
            raise ValueError("cp_weighting_type must be 'lumped' or 'consistent'")
        return Dx

    # def export_vtu(self, prefix, res, ctrl_faces, **kw):
    #     """Write <prefix>_fem.vtu / <prefix>_control.vtu including all weighting stages."""
    #     extra_fe = {"nodal_area": res.node_area,
    #                 "gradient_fe_integrated": res.Gx_integrated}
    #     extra_cp = {"cp_shape_function_integral": res.cp_weight,
    #                 "gradient_ctrl_unweighted": res.Gc_unweighted}
    #     return export_results(prefix, self.X, self.cells, self.C, ctrl_faces,
    #                           res.Gx_input, res.Gc, None, self.dist,
    #                           extra_fe=extra_fe, extra_ctrl=extra_cp, **kw)
