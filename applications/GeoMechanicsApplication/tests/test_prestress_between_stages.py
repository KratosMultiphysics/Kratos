import os

import KratosMultiphysics as Kratos
import KratosMultiphysics.KratosUnittest as KratosUnittest
import KratosMultiphysics.GeoMechanicsApplication.geomechanics_analysis as analysis
import test_helper

APPLY_FINAL_STRESSES_PROCESS = """{
    "python_module" : "apply_final_stresses_of_previous_stage_to_initial_state",
    "kratos_module" : "KratosMultiphysics.GeoMechanicsApplication",
    "process_name"  : "ApplyFinalStressesOfPreviousStageToInitialState",
    "Parameters"    : {
        "model_part_name": "PorousDomain.Truss-auto-1"
    }
}"""


class KratosGeoMechanicsPrestressBetweenStagesTests(KratosUnittest.TestCase):
    """
    A truss (L = 1 m, A = 1 m2) is fixed at x = 0 and loaded by a constant axial point load at x = 1
    in two stages. Displacements are reset at the start of stage 2, and
    ApplyFinalStressesOfPreviousStageToInitialState carries the stresses of stage 1 over to stage 2.
    Since TRUSS_PRESTRESS_PK2 is the prestress in force in the current stage, the stage-2 strain
    increment is (P_1 - P_2) / E_2.
    """

    young_modulus = 2069.0e8

    def _run_two_stages(self, stage_1_materials, stage_2_materials, carry_over_from_stage_1=False):
        project_path = test_helper.get_file_path("truss_with_prestress_between_stages")
        stage_parameters = []
        for stage_nr, materials_filename in enumerate([stage_1_materials, stage_2_materials], start=1):
            with open(os.path.join(project_path, f"ProjectParameters_stage{stage_nr}.json"), "r") as parameter_file:
                parameters = Kratos.Parameters(parameter_file.read())
            parameters["solver_settings"]["material_import_settings"]["materials_filename"].SetString(materials_filename)
            stage_parameters.append(parameters)

        if carry_over_from_stage_1:
            stage_parameters[0]["processes"]["constraints_process_list"].Append(
                Kratos.Parameters(APPLY_FINAL_STRESSES_PROCESS))

        model = Kratos.Model()
        cwd = os.getcwd()
        os.chdir(project_path)
        try:
            for parameters in stage_parameters:
                stage = analysis.GeoMechanicsAnalysis(model, parameters)
                stage.Run()
        finally:
            os.chdir(cwd)

        return test_helper.get_displacement(stage), test_helper.get_nodal_coordinates(stage)

    def _assert_stage_2_displacements(self, displacements, coordinates, expected_strain_increment):
        for node_index, (displacement, coordinate) in enumerate(zip(displacements, coordinates)):
            self.assertAlmostEqual(displacement[0], expected_strain_increment * coordinate[0],
                                   msg=f"u_x at node {node_index + 1}")

    def test_unchanged_prestress_is_not_applied_twice(self):
        displacements, coordinates = self._run_two_stages("MaterialParameters_prestress_1e9.json",
                                                          "MaterialParameters_prestress_1e9.json")

        self._assert_stage_2_displacements(displacements, coordinates, expected_strain_increment=0.0)

    def test_changed_prestress_replaces_prestress_of_previous_stage(self):
        prestress_stage_1 = 1.0e9
        prestress_stage_2 = 3.0e9

        displacements, coordinates = self._run_two_stages("MaterialParameters_prestress_1e9.json",
                                                          "MaterialParameters_prestress_3e9.json")

        self._assert_stage_2_displacements(displacements, coordinates,
                                           expected_strain_increment=(prestress_stage_1 - prestress_stage_2) / self.young_modulus)

    def test_changed_young_modulus_keeps_stresses_of_previous_stage(self):
        displacements, coordinates = self._run_two_stages("MaterialParameters_prestress_1e9.json",
                                                          "MaterialParameters_prestress_1e9_half_stiffness.json",
                                                          carry_over_from_stage_1=True)

        self._assert_stage_2_displacements(displacements, coordinates, expected_strain_increment=0.0)


if __name__ == '__main__':
    KratosUnittest.main()
