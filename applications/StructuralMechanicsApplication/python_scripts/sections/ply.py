"""A ply of a laminate: material, thickness and fibre angle, with the transformations between component (x, y)
and material (1, 2) axes. Engineering shear strains (gamma = 2 epsilon)."""
from dataclasses import dataclass
from functools import cached_property

import numpy as np

from KratosMultiphysics.StructuralMechanicsApplication.sections.material import Material


@dataclass(frozen=True)
class Ply:
    """A ply of the laminate: material, thickness and fibre angle [deg] in the component frame.

    T_stress, T_strain transform from component (x, y) to material (1, 2) axes; their inverses follow from
    energy invariance (sigma . eps is frame independent): T_stress^-1 = T_strain^T, T_strain^-1 = T_stress^T.
    """
    material: Material
    thickness: float
    angle: float # measured from the x-axis to the 1-axis (counter-clockwise positive)

    def __post_init__(self):
        if self.thickness <= 0.0:
            raise ValueError(f"Ply: thickness must be positive, got {self.thickness}.")

    @cached_property
    def _mn(self) -> tuple[float, float]:
        """m = cos(theta), n = sin(theta) (Datoo notation)."""
        theta = np.radians(self.angle)
        return np.cos(theta), np.sin(theta)

    @cached_property
    def T_stress(self) -> np.ndarray:
        """sigma_12 = T_stress @ sigma_xy."""
        m, n = self._mn
        return np.array([[m * m,  n * n,  2.0 * m * n],
                         [n * n,  m * m, -2.0 * m * n],
                         [-m * n, m * n,  m * m - n * n]])

    @cached_property
    def T_strain(self) -> np.ndarray:
        """eps_12 = T_strain @ eps_xy."""
        m, n = self._mn
        return np.array([[m * m,        n * n,        m * n],
                         [n * n,        m * m,       -m * n],
                         [-2.0 * m * n, 2.0 * m * n,  m * m - n * n]])

    @property
    def Q(self) -> np.ndarray:
        return self.material.Q

    @cached_property
    def Q_bar(self) -> np.ndarray:
        """Reduced stiffness in component axes: sigma_xy = Q_bar @ eps_xy, Q_bar = T_strain^T Q T_strain."""
        return self.T_strain.T @ self.material.Q @ self.T_strain

    @cached_property
    def S_bar(self) -> np.ndarray:
        """Compliance in component axes: eps_xy = S_bar @ sigma_xy, S_bar = T_stress^T S T_stress."""
        return self.T_stress.T @ self.material.S @ self.T_stress
