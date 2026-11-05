"""Material data of a section: elastic constants and strengths, built from the Kratos Properties by the
component's material extractor (sections never read Kratos Properties themselves)."""
from dataclasses import dataclass
from functools import cached_property

import numpy as np


@dataclass(frozen=True)
class PlyStrength:
    """Strengths of a unidirectional ply (Puck notation; pa = parallel, tr = transverse to the fibres)."""
    R_pa_t: float       # X_t: tension parallel to the fibres
    R_pa_c: float       # X_c: compression parallel to the fibres
    R_tr_t: float       # Y_t: tension transverse to the fibres
    R_tr_c: float       # Y_c: compression transverse to the fibres
    R_trpa: float       # S_12: in-plane shear

    def __post_init__(self):
        for name, value in vars(self).items():
            if value <= 0.0:
                raise ValueError(f"PlyStrength: {name} must be positive (magnitude), got {value}.")


@dataclass(frozen=True)
class Material:
    """Elastic constants of a unidirectional ply (1 = fibre direction, 2 = transverse in-plane, 3 = thickness).

    nu12: major Poisson's ratio, -eps_2 / eps_1 under uniaxial sigma_1.
    G13, G23: transverse shear moduli, only needed for first-order shear deformation theory (FSDT).
    strength: None for materials without failure data (e.g. isotropic metals).
    """
    E1: float
    E2: float
    G12: float
    nu12: float
    G13: float | None = None
    G23: float | None = None
    strength: PlyStrength | None = None

    def __post_init__(self):
        for name in ("E1", "E2", "G12", "G13", "G23"):
            value = getattr(self, name)
            if value is not None and value <= 0.0:
                raise ValueError(f"Material: {name} must be positive, got {value}.")
        if self.nu12 * self.nu21 >= 1.0:
            raise ValueError(f"Material: nu12 = {self.nu12} is not admissible, nu12**2 must be less than "
                             f"E1/E2 = {self.E1 / self.E2}.")

    @classmethod
    def Isotropic(cls, E: float, nu: float, strength: PlyStrength | None = None) -> "Material":
        G = E / (2.0 * (1.0 + nu))
        return cls(E1=E, E2=E, G12=G, nu12=nu, G13=G, G23=G, strength=strength)

    @property
    def nu21(self) -> float:
        """Minor Poisson's ratio from the symmetry of the compliance: nu21 / E2 = nu12 / E1."""
        return self.nu12 * self.E2 / self.E1

    @cached_property
    def Q(self) -> np.ndarray:
        """Reduced (plane-stress) stiffness in material axes: sigma_12 = Q @ eps_12."""
        d = 1.0 - self.nu12 * self.nu21
        Q11 = self.E1 / d
        Q12 = self.nu12 * self.E2 / d
        Q22 = self.E2 / d
        Q66 = self.G12
        return np.array([[Q11, Q12, 0.0],
                         [Q12, Q22, 0.0],
                         [0.0, 0.0, Q66]])

    @cached_property
    def S(self) -> np.ndarray:
        """Compliance in material axes from the engineering constants: eps_12 = S @ sigma_12."""
        return np.array([[1.0 / self.E1,       -self.nu12 / self.E1, 0.0],
                         [-self.nu12 / self.E1, 1.0 / self.E2,       0.0],
                         [0.0,                  0.0,                 1.0 / self.G12]])
