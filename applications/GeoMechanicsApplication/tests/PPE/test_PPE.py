import KratosMultiphysics as Kratos
import KratosMultiphysics.KratosUnittest as KratosUnittest
import KratosMultiphysics.GeoMechanicsApplication.context_managers as context_managers

import helper_utilities
import test_helper


class KratosGeoMechanicsPPETests(KratosUnittest.TestCase):
    def test_ppe(self):
        file_path = test_helper.get_file_path("PPE")

        with context_managers.set_cwd_to(file_path):
            with open("ProjectParameters.json", "r") as parameter_file:
                project_parameters = Kratos.Parameters(parameter_file.read())

            helper_utilities.run_orchestrator(project_parameters)


if __name__ == "__main__":
    KratosUnittest.main()
