import os

import KratosMultiphysics as Kratos
import KratosMultiphysics.KratosUnittest as KratosUnittest
import KratosMultiphysics.GeoMechanicsApplication as KratosGeo
import KratosMultiphysics.GeoMechanicsApplication.context_managers as context_managers
from KratosMultiphysics.GeoMechanicsApplication.geomechanics_analysis import GeoMechanicsAnalysis

import test_helper


class KratosGeoMechanicsMultiStageNodalConcentratedElementTests(KratosUnittest.TestCase):
    """
    Tests a staged analysis of a truss in parallel with a NodalConcentratedElement (spring)
    """

    def test_multi_stage_nodal_concentrated_element(self):
        """
        stage 1: load F is applied
        stage 2: load F is kept constant
        stage 3: load is doubled to 2F
        stage 4: load is completely removed
        """
        project_path = test_helper.get_file_path("nodal_concentrated_element_multi_stage")
        n_stages = 4

        model = Kratos.Model()
        stage_displacements = []
        total_displacements = []
        with context_managers.set_cwd_to(project_path):
            for stage_nr in range(1, n_stages + 1):
                with open(f"ProjectParameters_stage{stage_nr}.json", "r") as parameter_file:
                    stage_parameters = Kratos.Parameters(parameter_file.read())
                GeoMechanicsAnalysis(model, stage_parameters).Run()

                loaded_node = model.GetModelPart("PorousDomain").GetNode(2)
                stage_displacements.append(loaded_node.GetSolutionStepValue(Kratos.DISPLACEMENT_X))
                total_displacements.append(loaded_node.GetSolutionStepValue(KratosGeo.TOTAL_DISPLACEMENT_X))

        F = -1.0e8  # [N]
        E = 1.0e10  # [N/m2]
        A = 1.0     # [m2]
        L = 1.0     # [m]
        k = 1.0e10  # [N/m]
        u = F / (E * A / L + k)

        # The truss and the spring both have to keep their internal forces between stages
        expected_stage_displacements = [u, 0.0, u, -2.0 * u]
        expected_total_displacements = [u, u, 2.0 * u, 0.0]

        tolerance = 1.0e-6 * abs(u)
        for stage_nr in range(1, n_stages + 1):
            self.assertAlmostEqual(stage_displacements[stage_nr - 1], expected_stage_displacements[stage_nr - 1],
                                   delta=tolerance, msg=f"DISPLACEMENT_X of node 2 in stage {stage_nr}")
            self.assertAlmostEqual(total_displacements[stage_nr - 1], expected_total_displacements[stage_nr - 1],
                                   delta=tolerance, msg=f"TOTAL_DISPLACEMENT_X of node 2 in stage {stage_nr}")


if __name__ == "__main__":
    KratosUnittest.main()
