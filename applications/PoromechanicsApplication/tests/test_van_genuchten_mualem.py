import math
import json
import os
import tempfile
import numpy as np

import KratosMultiphysics as KM
import KratosMultiphysics.KratosUnittest as KratosUnittest
import KratosMultiphysics.PoromechanicsApplication as KP
from KratosMultiphysics.PoromechanicsApplication.poromechanics_analysis import PoromechanicsAnalysis


class TestVanGenuchtenMualemElement(KratosUnittest.TestCase):
    """Verifies UPlPgSmallStrainElement2D4N van Genuchten-Mualem krw, krn, dSl/dpc,
    previous-step saturation (Sl_old_nodal), and Jacobian consistency against Eq. 6.7."""

    def _build_single_element_analysis(self, tmpdir):
        dx = 0.5
        dy = 1.0
        mdpa_path = os.path.join(tmpdir, "vg_unit.mdpa")
        with open(mdpa_path, "w") as f:
            f.write(
                "Begin ModelPartData\nEnd ModelPartData\n\n"
                "Begin Properties 1\nEnd Properties\n\n"
                "Begin Nodes\n"
                f"  1 0.0 0.0 0.0\n"
                f"  2 {dx} 0.0 0.0\n"
                f"  3 {dx} {dy} 0.0\n"
                f"  4 0.0 {dy} 0.0\n"
                "End Nodes\n\n"
                "Begin Elements UPlPgSmallStrainElement2D4N\n"
                "  1 1 1 2 3 4\n"
                "End Elements\n\n"
                "Begin SubModelPart Body\n"
                "  Begin SubModelPartNodes\n    1\n    2\n    3\n    4\n  End SubModelPartNodes\n"
                "  Begin SubModelPartElements\n    1\n  End SubModelPartElements\n"
                "  Begin SubModelPartConditions\n  End SubModelPartConditions\n"
                "End SubModelPart\n"
            )

        mat_path = os.path.join(tmpdir, "PoroMaterials.json")
        materials = {
            "properties": [
                {
                    "model_part_name": "PorousModelPart.Body",
                    "properties_id": 1,
                    "Material": {
                        "constitutive_law": {"name": "LinearElasticPlaneStrainSolid2DLaw"},
                        "Variables": {
                            "SATURATION_LAW_NAME": "VanGenuchtenLaw",
                            "YOUNG_MODULUS": 3.0e7,
                            "POISSON_RATIO": 0.2,
                            "DENSITY_SOLID": 2000.0,
                            "DENSITY_LIQUID": 1000.0,
                            "DENSITY_GAS": 832.0,
                            "POROSITY": 0.2,
                            "BULK_MODULUS_SOLID": 1.0e25,
                            "BULK_MODULUS_LIQUID": 1.0e25,
                            "BULK_MODULUS_GAS": 1.0e25,
                            "PERMEABILITY_XX": 1.0e-10,
                            "PERMEABILITY_YY": 1.0e-10,
                            "PERMEABILITY_ZZ": 1.0e-10,
                            "PERMEABILITY_XY": 0.0,
                            "PERMEABILITY_YZ": 0.0,
                            "PERMEABILITY_ZX": 0.0,
                            "DYNAMIC_VISCOSITY_LIQUID": 1.0e-3,
                            "DYNAMIC_VISCOSITY_GAS": 2.0e-2,
                            "BIOT_COEFFICIENT": 1.0,
                            "RESIDUAL_LIQUID_SATURATION": 0.0,
                            "RESIDUAL_GAS_SATURATION": 0.0,
                            "PORE_SIZE_FACTOR": 2.0 / 3.0,
                            "GAS_ENTRY_PRESSURE": 1.0e4,
                            "MINIMUM_RELATIVE_PERMEABILITY": 1.0e-6,
                            "GAS_HENRY_SOLUBILITY_COEFF": 0.0,
                            "GAS_MOLAR_WEIGHT": 0.0,
                            "TEMPERATURE": 0.0,
                            "TORTUOSITY_COEFF": 0.0,
                            "GAS_DIFFUSION_COEFF": 0.0,
                            "LIQUID_DENSITY_REF_PRESSURE": 0.0,
                            "THICKNESS": 1.0,
                        },
                        "Tables": {},
                    },
                }
            ]
        }
        with open(mat_path, "w") as f:
            json.dump(materials, f, indent=2)

        params_dict = {
            "problem_data": {
                "problem_name": "vg_unit",
                "start_time": 0.0,
                "end_time": 1.0,
                "echo_level": 0,
                "parallel_type": "OpenMP",
            },
            "solver_settings": {
                "solver_type": "poromechanics_U_Pl_Pg_solver",
                "model_part_name": "PorousModelPart",
                "domain_size": 2,
                "start_time": 0.0,
                "time_step": 1.0,
                "model_import_settings": {"input_type": "mdpa", "input_filename": "vg_unit"},
                "material_import_settings": {"materials_filename": "PoroMaterials.json"},
                "buffer_size": 2,
                "echo_level": 0,
                "clear_storage": False,
                "compute_reactions": False,
                "move_mesh_flag": False,
                "reform_dofs_at_each_step": False,
                "nodal_smoothing": False,
                "block_builder": False,
                "solution_type": "implicit_quasi_static",
                "scheme_type": "Newmark",
                "newmark_beta": 0.25,
                "newmark_gamma": 0.5,
                "newmark_theta_u": 1.0,
                "newmark_theta_pl": 1.0,
                "newmark_theta_pg": 1.0,
                "strategy_type": "newton_raphson",
                "convergence_criterion": "And_criterion",
                "displacement_relative_tolerance": 1.0e-6,
                "displacement_absolute_tolerance": 1.0e-8,
                "residual_relative_tolerance": 1.0e-6,
                "residual_absolute_tolerance": 1.0e-8,
                "max_iteration": 20,
                "linear_solver_settings": {"solver_type": "LinearSolversApplication.sparse_lu"},
                "problem_domain_sub_model_part_list": ["Body"],
                "processes_sub_model_part_list": [],
                "body_domain_sub_model_part_list": ["Body"],
            },
            "processes": {
                "constraints_process_list": [],
                "loads_process_list": [],
                "auxiliar_process_list": [],
            },
        }
        model = KM.Model()
        KM.Logger.GetDefaultOutput().SetSeverity(KM.Logger.Severity.WARNING)
        analysis = PoromechanicsAnalysis(model, KM.Parameters(json.dumps(params_dict)))
        analysis.Initialize()
        return analysis, dx, dy

    def test_van_genuchten_mualem_relative_permeabilities_and_storage(self):
        pb = 1.0e4
        m = 2.0 / 3.0
        n = 1.0 / (1.0 - m)
        krmin = 1.0e-6
        mu_l = 1.0e-3
        mu_g = 2.0e-2
        K_xx = 1.0e-10
        phi = 0.2

        orig_cwd = os.getcwd()
        with tempfile.TemporaryDirectory() as tmpdir:
            os.chdir(tmpdir)
            try:
                analysis, dx, dy = self._build_single_element_analysis(tmpdir)
                mp = analysis._GetSolver().GetComputingModelPart()
                elem = mp.Elements[1]
                geom = elem.GetGeometry()
                pinfo = mp.ProcessInfo
                pinfo[KM.DELTA_TIME] = 1.0

                K_geom_01 = K_xx * (-dy / (3.0 * dx) + dx / (6.0 * dy))
                c_fact = (phi * dx * dy / 1.0) / 4.0

                test_pcs = [-50.0, 100.0, 774.3, 5994.8, 16681.0, 129155.0, 1.0e6]
                for pc in test_pcs:
                    pg = 1.0e6
                    pl = pg - pc
                    for nd in geom:
                        nd.SetSolutionStepValue(KP.GAS_PRESSURE, 0, pg)
                        nd.SetSolutionStepValue(KP.GAS_PRESSURE, 1, pg)
                        nd.SetSolutionStepValue(KP.LIQUID_PRESSURE, 0, pl)
                        nd.SetSolutionStepValue(KP.LIQUID_PRESSURE, 1, pl)

                    lhs = KM.Matrix()
                    rhs = KM.Vector()
                    elem.CalculateLocalSystem(lhs, rhs, pinfo)

                    krw_elem = lhs[2, 6] * mu_l / K_geom_01
                    krn_elem = lhs[3, 7] * mu_g / K_geom_01
                    dSl_dpc_elem = lhs[2, 3] / c_fact

                    if pc <= 0.0:
                        krw_ref = 1.0
                        krn_ref = krmin
                        dSl_dpc_ref = 0.0
                    else:
                        x = pc / pb
                        inner = 1.0 + x**n
                        Se = inner**(-m)
                        dSl_dpc_ref = -m * (inner**(-(m + 1.0))) * n * (x**(n - 1.0)) / pb
                        term = 1.0 - Se**(1.0 / m)
                        krw_ref = max(krmin, math.sqrt(Se) * (1.0 - term**m)**2)
                        krn_ref = max(krmin, ((1.0 - Se)**(1.0 / 3.0)) * (term**(2.0 * m)))

                    self.assertAlmostEqual(krw_elem, krw_ref, delta=1.0e-12)
                    self.assertAlmostEqual(krn_elem, krn_ref, delta=1.0e-12)
                    self.assertAlmostEqual(dSl_dpc_elem, dSl_dpc_ref, delta=1.0e-12)

                # Verify previous-step saturation Sl_old_nodal uses Van Genuchten
                pc_old = 5994.8
                pc_new = 16681.0
                for nd in geom:
                    nd.SetSolutionStepValue(KP.GAS_PRESSURE, 0, 1.0e6)
                    nd.SetSolutionStepValue(KP.LIQUID_PRESSURE, 0, 1.0e6 - pc_new)
                    nd.SetSolutionStepValue(KP.GAS_PRESSURE, 1, 1.0e6)
                    nd.SetSolutionStepValue(KP.LIQUID_PRESSURE, 1, 1.0e6 - pc_old)
                lhs = KM.Matrix()
                rhs = KM.Vector()
                elem.CalculateLocalSystem(lhs, rhs, pinfo)
                dSl_elem = -rhs[2] / c_fact
                dSl_ref = (1.0 + (pc_new / pb)**n)**(-m) - (1.0 + (pc_old / pb)**n)**(-m)
                self.assertAlmostEqual(dSl_elem, dSl_ref, delta=1.0e-12)
            finally:
                os.chdir(orig_cwd)


if __name__ == "__main__":
    KratosUnittest.main()
