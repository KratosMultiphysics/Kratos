"""Laminate section: unidirectional plies and classical laminate theory (CLT), vectorized over load cases.

Conventions:
    - Plies are listed from top (z = +h/2, along the component z-axis) to bottom, as in SHELL_ORTHOTROPIC_LAYERS,
      so ply indices in the results match the material input. FromAngles takes the usual stacking notation
      (first angle = bottom ply) and reverses it.
    - Ply angle [deg]: from the component x-axis to the fibre direction (1-axis), counter-clockwise about z.
    - Strains use engineering shear strains (gamma = 2 epsilon). Vectors: [x, y, xy] or [1, 2, 12].
    - One consistent unit system throughout (e.g. N, mm, MPa).
"""
from dataclasses import dataclass
from functools import cached_property

import numpy as np

from KratosMultiphysics.StructuralMechanicsApplication.sections.material import Material, PlyStrength
from KratosMultiphysics.StructuralMechanicsApplication.sections.ply import Ply


@dataclass(frozen=True)
class Laminate:
    """Classical laminate theory about the mid-plane; plies from top to bottom (see module docstring).

    Loads are running loads N = [N_x, N_y, N_xy], M = [M_x, M_y, M_xy] in the component frame, shape (n, 3)
    for n load points (elements, load cases). Ply results have shape (n, ply, face, 3), face 0 = top, 1 = bottom.
    """
    plies: tuple[Ply, ...]

    def __post_init__(self):
        object.__setattr__(self, "plies", tuple(self.plies))       # frozen: accept any sequence of plies
        if not self.plies:
            raise ValueError("Laminate: at least one ply is needed.")

    # --- construction ----------------------------------------------------------------------------------------------
    @classmethod
    def FromIsotropic(cls, E: float, nu: float, thickness: float) -> "Laminate":
        return cls([Ply(Material.Isotropic(E, nu), thickness, 0.0)])

    @classmethod
    def FromOrthotropicLayers(cls, layers: np.ndarray, angle_offset: float) -> "Laminate":
        """layers: rows of SHELL_ORTHOTROPIC_LAYERS (top to bottom)
        [t, angle, density, E1, E2, nu12, G12, G13, G23, T1, C1, T2, C2, S12, S13, S23];
        angle_offset [deg]: material axis offset of the component."""
        return cls([Ply(Material(E1=row[3], E2=row[4], G12=row[6], nu12=row[5], G13=row[7], G23=row[8],
                                 strength=PlyStrength(*row[9:14])),
                        thickness=row[0], angle=row[1] + angle_offset)
                    for row in layers])

    @classmethod
    def FromAngles(cls, material, thickness, angles, symmetric: bool = False) -> "Laminate":
        """Laminate from stacking notation: angles from bottom to top, e.g. [0, 45, -45, 90] with symmetric=True
        for [0/45/-45/90]s. material and thickness: one value for all plies or one per angle."""
        n = len(angles)
        materials = material if isinstance(material, (list, tuple)) else [material] * n
        thicknesses = thickness if isinstance(thickness, (list, tuple)) else [thickness] * n
        plies = [Ply(m, t, a) for m, t, a in zip(materials, thicknesses, angles, strict=True)]
        if symmetric:
            plies += plies[::-1]
        return cls(plies[::-1])                                     # stacking notation is bottom-up

    # --- geometry --------------------------------------------------------------------------------------------------
    @cached_property
    def thickness(self) -> float:
        return float(sum(ply.thickness for ply in self.plies))

    @cached_property
    def z(self) -> np.ndarray:
        """Interface coordinates from top to bottom, shape (n_plies + 1,); ply k spans z[k] (top) to z[k+1]."""
        return self.thickness / 2.0 - np.cumsum([0.0] + [ply.thickness for ply in self.plies])

    @property
    def z_top(self) -> np.ndarray:
        return self.z[:-1]

    @property
    def z_bottom(self) -> np.ndarray:
        return self.z[1:]

    # --- stiffness -------------------------------------------------------------------------------------------------
    def _Integrate(self, power: int) -> np.ndarray:
        """sum_k Q_bar_k (z_top^p - z_bottom^p) / p."""
        weights = (self.z_top**power - self.z_bottom**power) / power
        return np.einsum("k,kij->ij", weights, self._Q_bar)

    @cached_property
    def A(self) -> np.ndarray:
        return self._Integrate(1)

    @cached_property
    def B(self) -> np.ndarray:
        return self._Integrate(2)

    @cached_property
    def D(self) -> np.ndarray:
        return self._Integrate(3)

    @cached_property
    def ABD(self) -> np.ndarray:
        return np.block([[self.A, self.B], [self.B, self.D]])

    def IsSymmetric(self, rtol: float = 1e-8) -> bool:
        """B = 0 within tolerance (B scales with A * thickness)."""
        return bool(np.linalg.norm(self.B) <= rtol * np.linalg.norm(self.A) * self.thickness)

    # --- response, vectorized over load points ---------------------------------------------------------------------
    def MidPlaneStrains(self, N: np.ndarray, M: np.ndarray) -> np.ndarray:
        """[eps_x0, eps_y0, gamma_xy0, kappa_x, kappa_y, kappa_xy] from N, M (n, 3); shape (n, 6)."""
        loads = np.hstack((np.atleast_2d(N), np.atleast_2d(M)))
        return np.linalg.solve(self.ABD, loads.T).T

    def PlyStrains(self, N: np.ndarray, M: np.ndarray, axes: str = "12") -> np.ndarray:
        """Strains at the top and bottom face of each ply, (n, ply, face, 3), in material ("12") or component
        ("xy") axes."""
        strains = self.MidPlaneStrains(N, M)
        z = np.stack((self.z_top, self.z_bottom), axis=1)                          # (ply, face)
        eps_xy = strains[:, None, None, :3] + z[None, :, :, None] * strains[:, None, None, 3:]
        if axes == "xy":
            return eps_xy
        if axes == "12":
            return np.einsum("kij,nkfj->nkfi", self._T_strain, eps_xy)
        raise ValueError(f'Laminate: axes must be "12" or "xy", got {axes!r}.')

    def PlyStresses(self, N: np.ndarray, M: np.ndarray, axes: str = "12") -> np.ndarray:
        """Stresses at the top and bottom face of each ply, (n, ply, face, 3), in material ("12") or component
        ("xy") axes."""
        if axes == "xy":
            return np.einsum("kij,nkfj->nkfi", self._Q_bar, self.PlyStrains(N, M, "xy"))
        if axes == "12":
            return np.einsum("kij,nkfj->nkfi", self._Q, self.PlyStrains(N, M, "12"))
        raise ValueError(f'Laminate: axes must be "12" or "xy", got {axes!r}.')

    # --- per-ply arrays (ply, 3, 3) for vectorized evaluation --------------------------------------------------------
    @cached_property
    def _Q(self) -> np.ndarray:
        return np.array([ply.Q for ply in self.plies])

    @cached_property
    def _Q_bar(self) -> np.ndarray:
        return np.array([ply.Q_bar for ply in self.plies])

    @cached_property
    def _T_strain(self) -> np.ndarray:
        return np.array([ply.T_strain for ply in self.plies])
