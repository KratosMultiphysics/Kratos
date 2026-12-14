import numpy as np

def FibreFracture(sigma_1, sigma_2, sigma_3, R_pa_t, R_pa_c, nu_trpa, E_pa, nu_trpa_f, E_pa_f, m_sigma_f):
    """
    @brief Evaluates the analytical 3D Puck fibre fracture (FF) criterion.

    @details Computes the stress exposure factor for fibre fracture under
    a three-dimensional stress state. The effective longitudinal stress
    accounts for the influence of transverse normal stresses on the fibres.

    Fibre failure is distinguished between tension and compression based
    on the sign of the effective longitudinal stress.

    @param sigma_1     Normal stress parallel to the fibres.
    @param sigma_2     Normal stress transverse to the fibres in direction 2.
    @param sigma_3     Normal stress transverse to the fibres in direction 3.
    @param R_pa_t      Longitudinal tensile strength of the ply.
    @param R_pa_c      Longitudinal compressive strength of the ply.
    @param nu_trpa     Major Poisson's ratio of the unidirectional ply.
    @param E_pa        Longitudinal Young's modulus of the ply.
    @param nu_trpa_f   Major Poisson's ratio of the fibres.
    @param E_pa_f      Longitudinal Young's modulus of the fibres.
    @param m_sigma_f   Magnification factor accounting for the transverse
                        stress concentration in the fibres.

    @return Tuple containing:
        - f_E: Fibre fracture stress exposure factor (dimensionless).
        - mode: Governing fibre fracture mode ("FF Tension" or
        "FF Compression").

    @note All stresses must be expressed in the local material coordinate
    system, with direction 1 aligned with the fibres.

    @note Tensile stresses are positive and compressive stresses are
    negative. All strengths and Young's moduli must be positive.
    Stresses, strengths and Young's moduli must use consistent units.

    @note Supports scalar and broadcast-compatible NumPy array inputs.
    """
    sigma_1_effective = sigma_1 - (nu_trpa - nu_trpa_f * m_sigma_f * E_pa / E_pa_f) * (sigma_2 + sigma_3)
    compression = sigma_1_effective < 0.0
    f_E = np.abs(sigma_1_effective) / np.where(compression, R_pa_c, R_pa_t)
    mode = np.where(compression, "FF Compression", "FF Tension")
    return f_E, mode

def InterFibreFracture(sigma_2, tau_21, R_tr_t, R_tr_c, R_trpa, p_trpa_t, p_trpa_c):
    """
    @brief Evaluates the analytical 2D Puck IFF criterion.

    @param sigma_2 Transverse normal stress.
    @param tau_21 In-plane shear stress.
    @param R_tr_t Transverse tensile strength.
    @param R_tr_c Transverse compressive strength.
    @param R_trpa_par Longitudinal shear strength.
    @param p_trpa_t Tensile inclination parameter.
    @param p_trpa_c Compressive inclination parameter.

    @return Stress exposure factor, failure mode and
            fracture-plane angle in degrees.

    @note Supports scalar and NumPy array inputs.
    """
    root = np.sqrt(1.0 + 2.0 * p_trpa_c * R_tr_c / R_trpa)
    R_trtr_A = R_trpa / (2.0 * p_trpa_c) * (root - 1.0)
    p_trtr_c = 0.5 * (root - 1.0)
    tau_21_c = R_trpa * np.sqrt(1.0 + 2.0 * p_trtr_c)

    with np.errstate(divide="ignore", invalid="ignore"):
        mode_A = sigma_2 >= 0.0
        mode_B = (sigma_2 < 0.0) & (np.abs(sigma_2 / tau_21) <= R_trtr_A / np.abs(tau_21_c))
        mode_C = (sigma_2 < 0.0) & (np.abs(tau_21 / sigma_2) <= np.abs(tau_21_c) / R_trtr_A)

        f_E_A = (np.sqrt((tau_21 / R_trpa)**2 + (1.0 - p_trpa_t * R_tr_t / R_trpa)**2 * (sigma_2 / R_tr_t)**2)
                    + p_trpa_t * sigma_2 / R_trpa)
        f_E_B = (np.sqrt(tau_21**2 + (p_trpa_c * sigma_2)**2) + p_trpa_c * sigma_2) / R_trpa
        f_E_C = ((tau_21 / (2.0 * (1.0 + p_trtr_c) * R_trpa))**2 + (sigma_2 / R_tr_c)**2) * R_tr_c / -sigma_2

        theta_fp = np.degrees(np.arccos(np.sqrt(np.clip(
            (((R_trtr_A * tau_21) / (R_trpa * sigma_2))**2 + 1.0) / (2.0 * (1.0 + p_trtr_c)), 0.0, 1.0))))

        f_E = np.where(mode_A, f_E_A, np.where(mode_B, f_E_B, np.where(mode_C, f_E_C, np.nan)))
        mode = np.where(mode_A, "IFF Mode A", np.where(mode_B, "IFF Mode B", np.where(mode_C, "IFF Mode C", "NO IFF Mode")))
        theta_fp = np.where(mode_C, theta_fp, 0.0)
        return f_E, mode, theta_fp


def ReserveFactor(f_E):
    """RF = 1 / f_E; inf for an unloaded point (f_E = 0)."""
    with np.errstate(divide="ignore"):
        return 1.0 / f_E

#TODO: Some tests, remove later
if __name__ == "__main__":
    iff_fe, iff_mode, theta_fp = InterFibreFracture(1.543, -2.323, 40, 246, 68, 0.35, 0.30)
    print("Element 40, Ply 1:")
    print(iff_mode)
    print(iff_fe)

    iff_fe, iff_mode, theta_fp = InterFibreFracture(-2.009, -0.155, 40, 246, 68, 0.35, 0.30)
    print("Element 40, Ply 9:")
    print(iff_mode)
    print(iff_fe)

    iff_fe, iff_mode, theta_fp = InterFibreFracture(-2.927, -5.505, 40, 246, 68, 0.35, 0.30)
    print("Element 40, Ply 10:")
    print(iff_mode)
    print(iff_fe)

    iff_fe, iff_mode, theta_fp = InterFibreFracture(-18.083, -1.394, 40, 246, 68, 0.35, 0.30)
    print("Element 40, Ply 13:")
    print(iff_mode)
    print(iff_fe)
    print(theta_fp)