#  ____             _       |
# |  _ \ _   _  ___| | __   |
# | |_) | | | |/ __| |/ /   |
# |  __/| |_| | (__|   <    |
# |_|    \__,_|\___|_|\_\   ANALYSIS
#
#  Authors:         Tobias Siemer
#                   Lucas Rimpl
#

#The current test model using these material data does not produce a fiber failure in the “First Fiber Fracture” degradation analysis. 
#Therefore, this is not fully covered by the test

import dataclasses
import numpy as np
import KratosMultiphysics
from KratosMultiphysics.StructuralMechanicsApplication.verification_methods.analysis_result import AnalysisResult
from KratosMultiphysics.StructuralMechanicsApplication.verification_methods.method_base import VerificationMethod
from KratosMultiphysics.StructuralMechanicsApplication.verification_methods.puck_criteria import (FibreFracture,
                                                                                               InterFibreFracture,
                                                                                               ReserveFactor)
from KratosMultiphysics.StructuralMechanicsApplication.sections.laminate import Laminate


class PuckAnalysis(VerificationMethod):
    """Puck failure analysis of a laminate, with progressive degradation after inter-fibre fracture.

    Ply stresses from CLT (panel.laminate, panel.loads), evaluated per element at the top and bottom face of
    each ply. Results are flat arrays in the order element, ply (top to bottom), face (top, bottom).

    Degradation per element: plies with inter-fibre fracture in Mode A or B get reduced transverse and shear
    moduli (degradation_factors in the settings); the stresses are recalculated with the degraded laminate until
    no further ply fails. Degradation is irreversible. Mode C (risk of delamination) stops the degradation.

    settings:
        criterion:               "first_ply_failure", "first_fiber_failure" or "last_ply_failure"
        inclination_parameters:  {"p_trpa_t": ..., "p_trpa_c": ...}
        fibre_parameters:        {"E_pa_f": ..., "nu_trpa_f": ..., "m_sigma_f": ...}  (required, no defaults)
        degradation_factors:     {"E_tr_A": ..., "G_patr_A": ..., "E_tr_B": ..., "G_patr_B": ...}
    """
    name = "puck"
    category = "strength"
    criteria = ("first_ply_failure", "first_fiber_failure", "last_ply_failure")
    default_inclinations = {"p_trpa_t": 0.25, "p_trpa_c": 0.25}
    fibre_parameters = ("E_pa_f", "nu_trpa_f", "m_sigma_f")             # required, no defaults
    default_degradation_factors = {"E_tr_A": 0.0, "G_patr_A": 0.0, "E_tr_B": 0.5, "G_patr_B": 0.5}
    singular_tolerance = 1e10

    def __init__(self, settings):
        """Reads and checks the settings once; errors are configuration errors."""
        super().__init__(settings)
        if not self.settings.Has("criterion"):
            raise ValueError(f"{self.name}: settings need 'criterion', one of {self.criteria}.")
        self.criterion = self.settings["criterion"].GetString()
        if self.criterion not in self.criteria:
            raise ValueError(f"{self.name}: unknown failure criterion '{self.criterion}', expected one of {self.criteria}.")
        self.inclinations = self._Values("inclination_parameters", self.default_inclinations)
        self.factors = self._Values("degradation_factors", self.default_degradation_factors)
        self.fibre = self._RequiredValues("fibre_parameters", self.fibre_parameters)

    def CheckCompatibility(self, structural_component) -> None:
        """Puck needs ply data: only for composite components."""
        if structural_component.material_type != "composite":
            raise ValueError(f"{self.name}: only for composite components, "
                             f"'{structural_component.name}' is {structural_component.material_type}.")

    def Evaluate(self, structural_component) -> AnalysisResult:
        laminate, loads = structural_component.laminate, structural_component.loads
        stresses = laminate.PlyStresses(loads.N, loads.M)                       # (element, ply, face, 3)
        f_E_FF, mode_FF, f_E_IFF, mode_IFF, theta_fp = self._Criteria(laminate, stresses)
        RF_FF, RF_IFF = ReserveFactor(f_E_FF), ReserveFactor(f_E_IFF)

        RF_FF_degraded = np.zeros_like(RF_FF)                                   # 0: no degradation step performed
        RF_IFF_degraded = np.zeros_like(RF_IFF)
        for element in range(len(loads.element_ids)):
            result = self._DegradeElement(laminate, loads.N[element], loads.M[element], RF_FF[element],
                                          RF_IFF[element], mode_IFF[element])
            if result is not None:
                RF_FF_degraded[element], RF_IFF_degraded[element] = result

        metadata = {"RF_FF": RF_FF.ravel(), "RF_IFF": RF_IFF.ravel(),
                    "Puck_DegradationFF": RF_FF_degraded.ravel(), "Puck_DegradationIFF": RF_IFF_degraded.ravel(),
                    "failure_mode_FF": mode_FF.ravel(), "failure_mode_IFF": mode_IFF.ravel(), "theta_fp": theta_fp.ravel()}
        return AnalysisResult(self.name, self.category, float(np.nanmin(RF_IFF)), metadata=metadata)

    def _Criteria(self, laminate, stresses):
        """Puck criteria for stresses (..., ply, face, 3) of the given laminate (plane stress: sigma_3 = 0)."""
        def PerPly(source, name):
            return np.array([getattr(source(ply), name) for ply in laminate.plies])[:, None]   # broadcasts to (ply, face)
        def Strength(name):
            return PerPly(lambda ply: ply.material.strength, name)
        def Elastic(name):
            return PerPly(lambda ply: ply.material, name)
        f_E_FF, mode_FF = FibreFracture(stresses[..., 0], stresses[..., 1], 0.0, Strength("R_pa_t"), Strength("R_pa_c"),
                                        Elastic("nu12"), Elastic("E1"),
                                        self.fibre["nu_trpa_f"], self.fibre["E_pa_f"], self.fibre["m_sigma_f"])
        f_E_IFF, mode_IFF, theta_fp = InterFibreFracture(stresses[..., 1], stresses[..., 2],
                                                         Strength("R_tr_t"), Strength("R_tr_c"), Strength("R_trpa"),
                                                         self.inclinations["p_trpa_t"], self.inclinations["p_trpa_c"])
        return f_E_FF, mode_FF, f_E_IFF, mode_IFF, theta_fp

    def _DegradeElement(self, laminate, N, M, RF_FF, RF_IFF, mode_IFF):
        """Progressive degradation of one element. RF_* and mode_IFF: (ply, face).

        Returns (RF_FF, RF_IFF), each (ply, face), after the last degradation step, or None if no step was performed.
        """
        degradation = [None] * len(laminate.plies)          # per ply: None (intact), "A" or "B"
        result = None
        while True:
            if np.max(RF_IFF) < 1.0 or np.min(RF_IFF) >= 1.0:       # all faces failed, or nothing to degrade
                break
            if self.criterion == "first_fiber_failure" and np.any(RF_FF < 1.0):
                break
            if self.criterion == "first_ply_failure" and np.any(RF_IFF < 1.0):
                break

            critical_face = np.argmin(RF_IFF, axis=1)
            plies = range(len(laminate.plies))
            ply_RF = RF_IFF[plies, critical_face]
            ply_mode = mode_IFF[plies, critical_face]
            if np.any((ply_RF < 1.0) & (ply_mode == "IFF Mode C")):
                break                                               # delamination risk: not allowed

            new_degradation = [state if state is not None or rf >= 1.0 else mode[-1]
                               for state, rf, mode in zip(degradation, ply_RF, ply_mode)]
            if new_degradation == degradation:
                break                                               # no further ply failed
            degradation = new_degradation

            degraded = self._DegradedLaminate(laminate, degradation)
            if not self._IsLoadCarrying(degraded, self.singular_tolerance):
                KratosMultiphysics.Logger.PrintWarning("Puck", "Degraded laminate has no stiffness left in some "
                                                       "deformation mode: total failure of the element.")
                failed = np.zeros_like(RF_IFF)
                return failed, failed
            stresses = degraded.PlyStresses(N[None, :], M[None, :])[0]
            f_E_FF, _, f_E_IFF, mode_IFF, _ = self._Criteria(degraded, stresses)
            RF_FF, RF_IFF = ReserveFactor(f_E_FF), ReserveFactor(f_E_IFF)
            result = (RF_FF, RF_IFF)
        return result

    def _DegradedLaminate(self, laminate, degradation) -> Laminate:
        """Laminate with reduced E2 and G12 in the cracked plies (degradation per ply: None, "A" or "B")."""
        plies = []
        for ply, state in zip(laminate.plies, degradation):
            if state is not None:
                material = dataclasses.replace(ply.material, E2=self.factors[f"E_tr_{state}"] * ply.material.E2,
                                               G12=self.factors[f"G_patr_{state}"] * ply.material.G12)
                ply = dataclasses.replace(ply, material=material)
            plies.append(ply)
        return Laminate(plies)

    def _Values(self, group: str, defaults: dict) -> dict:
        """Values of a settings group; missing keys keep their default."""
        values = dict(defaults)
        if self.settings.Has(group):
            for key in values:
                if self.settings[group].Has(key):
                    values[key] = self.settings[group][key].GetDouble()
        return values

    def _RequiredValues(self, group: str, keys: tuple) -> dict:
        """Values without defaults (material data): all keys of the group must be given."""
        if not self.settings.Has(group):
            raise ValueError(f"{self.name}: settings need '{group}' with {list(keys)}.")
        missing = [key for key in keys if not self.settings[group].Has(key)]
        if missing:
            raise ValueError(f"{self.name}: '{group}' needs {missing}.")
        return {key: self.settings[group][key].GetDouble() for key in keys}

    @staticmethod
    def _IsLoadCarrying(laminate, tolerance: float) -> bool:
        """False if the laminate has (almost) no stiffness left in some deformation mode.

        A and D are normalized with the thickness (A / h, 12 D / h^3), so that the condition number
        compares stiffnesses of the same unit instead of membrane against bending stiffness.
        """
        h = laminate.thickness
        W = np.diag([h**-0.5] * 3 + [np.sqrt(12.0 / h**3)] * 3)
        return np.linalg.cond(W @ laminate.ABD @ W) < tolerance
