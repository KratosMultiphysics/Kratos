import KratosMultiphysics as Kratos
import KratosMultiphysics.KratosUnittest as KratosUnittest
from KratosMultiphysics.GeoMechanicsApplication.geomechanics_analysis import GeoMechanicsAnalysis
from KratosMultiphysics.GeoMechanicsApplication.gid_output_file_reader import GiDOutputFileReader
import test_helper
import os.path


class KratosGeoMechanicsApplyInitialUniformStressFieldTests(KratosUnittest.TestCase):
    """
    This test applies an initial uniform stress field to a single three dimensional, linear hexahedron (3D8N)
    `UPwSmallStrainElement` using the `ApplyInitialUniformStressField` process.
    The test checks that the initial stress field is applied correctly,
    while all DoF are fixed (i.e. all displacements and water pressures).
    """

    def test_application_of_uniform_stress_field(self):
        output = self.run_simulation("apply_initial_uniform_stress_field")
        stress_vectors = (
            GiDOutputFileReader.element_integration_point_values_at_time(
                "CAUCHY_STRESS_VECTOR", 1.0, output, [1]
            )[0]
        )
        expected_stress_vector = [1.0, 2.0, 3.0, 4.0, 5.0, 6.0]
        for stress_vector_at_integration_point in stress_vectors:
            self.assertVectorAlmostEqual(
                stress_vector_at_integration_point, expected_stress_vector, 6
            )

    def test_initial_stress_outside_problem_domain(self):
        with self.assertRaisesRegex(
            RuntimeError,
            r"ApplyInitialUniformStressField.*'PorousDomain\.Outside'.*element 2.*problem_domain_sub_model_part_list",
        ):
            self._initialize_with_stress_target("PorousDomain.Outside")

    def test_initial_stress_on_partially_covered_model_part(self):
        with self.assertRaisesRegex(
            RuntimeError,
            r"ApplyInitialUniformStressField.*'PorousDomain'.*element 2.*problem_domain_sub_model_part_list",
        ):
            self._initialize_with_stress_target("PorousDomain", use_full_module_name=True)

    def test_initial_stress_on_nested_part_with_boundary_constraints(self):
        model = self._initialize_with_stress_target("PorousDomain.Soil.Layer")
        layer = model["PorousDomain.Soil.Layer"]
        stresses = layer.GetElement(1).CalculateOnIntegrationPoints(Kratos.CAUCHY_STRESS_VECTOR, layer.ProcessInfo)
        self.assertVectorAlmostEqual(stresses[0], [1.0, 2.0, 3.0, 4.0, 5.0, 6.0], 6)
        self.assertTrue(model["PorousDomain.Boundary"].GetNode(1).IsFixed(Kratos.WATER_PRESSURE))

    @staticmethod
    def _initialize_with_stress_target(target_name, use_full_module_name=False):
        with KratosUnittest.WorkFolderScope("apply_initial_uniform_stress_field", __file__):
            model = Kratos.Model()
            root = model.CreateModelPart("PorousDomain")
            root.ProcessInfo[Kratos.DOMAIN_SIZE] = 3
            with open("ProjectParameters.json") as parameter_file:
                parameters = Kratos.Parameters(parameter_file.read())
            parameters.RemoveValue("output_processes")
            processes = parameters["processes"]
            stress_process = processes["loads_process_list"][0]
            stress_process["Parameters"]["model_part_name"].SetString(target_name)
            if use_full_module_name:
                module = stress_process["kratos_module"].GetString() + "." + stress_process["python_module"].GetString()
                stress_process["python_module"].SetString(module)
                stress_process.RemoveValue("kratos_module")
            pressure = processes["constraints_process_list"][1]["Parameters"]
            pressure["model_part_name"].SetString("PorousDomain.Boundary")
            analysis = GeoMechanicsAnalysis(model, parameters)

            Kratos.ModelPartIO("single_element").ReadModelPart(root)
            root.GetSubModelPart("Soil").CreateSubModelPart("Layer").AddElements([1])
            root.CreateSubModelPart("Boundary").AddNodes([1, 2, 3, 4])
            # The extra element shares the domain's nodes and material, but is outside Soil.
            outside = root.CreateSubModelPart("Outside")
            node_ids = [node.Id for node in root.GetElement(1).GetNodes()]
            outside.AddNodes(node_ids)
            outside.CreateNewElement(
                "UPwSmallStrainElement3D8N", 2, node_ids, root.GetElement(1).Properties
            )

            analysis.Initialize()
            return model

    @staticmethod
    def run_simulation(test_name):
        file_path = test_helper.get_file_path(test_name)
        test_helper.run_kratos(file_path)
        output_file_path = os.path.join(file_path, "output.post.res")
        output_reader = GiDOutputFileReader()
        return output_reader.read_output_from(output_file_path)


if __name__ == "__main__":
    KratosUnittest.main()
