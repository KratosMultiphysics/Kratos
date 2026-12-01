import os

import KratosMultiphysics as Kratos
import KratosMultiphysics.KratosUnittest as KratosUnittest
from KratosMultiphysics.GeoMechanicsApplication.gid_output_file_reader import (
    GiDOutputFileReader,
)
import test_helper
from helper_utilities import run_orchestrator


class KratosGeoMechanicsTwoTrussPrestressTests(KratosUnittest.TestCase):
    """
    Two truss elements in series (fixed at both ends) of which the first one is prestressed
    in the first stage. The second stage has no changes, so the results should be unchanged.
    """

    def test_two_truss_prestress(self):
        project_path = test_helper.get_file_path("two_truss_prestress")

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
            ("two_truss_prestress_1_prestress_stage.post.res", 1.0),
            ("two_truss_prestress_2_no_change_stage.post.res", 2.0),
        ]
        for file_name, time in stages:
            output_data = reader.read_output_from(os.path.join(project_path, file_name))
            displacements = GiDOutputFileReader.nodal_values_at_time(
                "DISPLACEMENT", time, output_data
            )
            print(file_name, displacements)

    def test_two_beam_prestress(self):
        project_path = test_helper.get_file_path("two_beam_prestress")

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
            ("two_beam_prestress_1_prestress_stage.post.res", 1.0),
            ("two_beam_prestress_2_no_change_stage.post.res", 2.0),
        ]
        for file_name, time in stages:
            output_data = reader.read_output_from(os.path.join(project_path, file_name))
            displacements = GiDOutputFileReader.nodal_values_at_time(
                "DISPLACEMENT", time, output_data
            )
            print(file_name, displacements)


if __name__ == "__main__":
    KratosUnittest.main()
