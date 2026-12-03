import os

import KratosMultiphysics as Kratos
import KratosMultiphysics.KratosUnittest as KratosUnittest
from KratosMultiphysics.GeoMechanicsApplication.gid_output_file_reader import (
    GiDOutputFileReader,
)
import test_helper
from helper_utilities import run_orchestrator


class KratosGeoMechanicsStructuralMaterialSwitchTestt(KratosUnittest.TestCase):
    """
    Two truss (or beam) elements in series (fixed at both ends) of which the first one is
    prestressed in the first stage. The second stage has no changes, so the results should
    be unchanged.
    """

    def test_structural_material_switch(self):
        expected_displacements = {
            1.0: [[0.0, 0.0, 0.0], [-0.5, 0.0, 0.0], [0.0, 0.0, 0.0]],
            2.0: [[0.0, 0.0, 0.0], [0.0, 0.0, 0.0], [0.0, 0.0, 0.0]],
            3.0: [[0.0, 0.0, 0.0], [0.5, 0.0, 0.0], [1.0, 0.0, 0.0]],
        }
        expected_total_displacements = {
            1.0: [[0.0, 0.0, 0.0], [-0.5, 0.0, 0.0], [0.0, 0.0, 0.0]],
            2.0: [[0.0, 0.0, 0.0], [-0.5, 0.0, 0.0], [0.0, 0.0, 0.0]],
            3.0: [[0.0, 0.0, 0.0], [0.0, 0.0, 0.0], [1.0, 0.0, 0.0]],
        }
        expected_axial_forces_by_name = {
            "two_truss_prestress": {1.0: 0.5, 2.0: 0.125, 3.0: 0.25},
            "two_truss_young_modulus_change": {1.0: 0.5, 2.0: 0.5, 3.0: 0.625},
        }
        for name, expected_axial_forces in expected_axial_forces_by_name.items():
            with self.subTest(name=name):
                project_path = test_helper.get_file_path(
                    os.path.join("structural_material_switch", name)
                )

                with open(
                    os.path.join(project_path, "ProjectParameters.json"), "r"
                ) as parameter_file:
                    project_parameters = Kratos.Parameters(parameter_file.read())

                cwd = os.getcwd()
                os.chdir(project_path)
                try:
                    run_orchestrator(project_parameters)
                finally:
                    os.chdir(cwd)

                reader = GiDOutputFileReader()
                stages = [
                    (f"{name}_1_prestress_stage.post.res", 1.0),
                    (f"{name}_2_no_change_stage.post.res", 2.0),
                    (f"{name}_3_extension.post.res", 3.0),
                ]
                for file_name, time in stages:
                    output_data = reader.read_output_from(
                        os.path.join(project_path, file_name)
                    )
                    for variable, expected_values in (
                        ("DISPLACEMENT", expected_displacements),
                        ("TOTAL_DISPLACEMENT", expected_total_displacements),
                    ):
                        actual_values = GiDOutputFileReader.nodal_values_at_time(
                            variable, time, output_data
                        )
                        self.assertEqual(len(actual_values), 3)
                        for actual, expected in zip(
                            actual_values, expected_values[time]
                        ):
                            self.assertVectorAlmostEqual(actual, expected)

                    axial_forces = (
                        GiDOutputFileReader.element_integration_point_values_at_time(
                            "AXIAL_FORCE", time, output_data
                        )
                    )
                    self.assertEqual(len(axial_forces), 2)
                    for element_axial_forces in axial_forces:
                        for axial_force in element_axial_forces:
                            self.assertAlmostEqual(
                                axial_force, expected_axial_forces[time]
                            )


if __name__ == "__main__":
    KratosUnittest.main()
