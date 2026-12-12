
from pathlib import Path
from tempfile import TemporaryDirectory

import KratosMultiphysics as Kratos
from KratosMultiphysics.GeoMechanicsApplication import geomechanics_solver
from KratosMultiphysics.GeoMechanicsApplication.geomechanics_analysis import GeoMechanicsAnalysis

import KratosMultiphysics.KratosUnittest as KratosUnittest
import test_helper


class KratosGeoMechanicsSolverTests(KratosUnittest.TestCase):
    """
    This class contains the tests for the geomechanics solver.
    """

    @staticmethod
    def create_solver(model, parameters):
        """
        Creates the geomechanics solver in a function, which is required for assertRaises
        """
        geomechanics_solver.CreateSolver(model, parameters)

    def test_validate_settings(self):
        """
        Tests if the settings are validated correctly and if the correct exceptions are thrown
        """

        # initialize parameters
        parameters = geomechanics_solver.GeoMechanicalSolver.GetDefaultParameters()

        # set scaling on true and rebuild level on 1, such that an exception is thrown
        parameters["linear_solver_settings"]["scaling"].SetBool(True)
        parameters["rebuild_level"].SetInt(1)

        with self.assertRaises(ValueError) as context:
            self.create_solver(Kratos.Model(), parameters)
        self.assertTrue("Scaling can only be used if rebuild level is at least equal to 2" in str(context.exception))

        # reinitialize parameters
        parameters = geomechanics_solver.GeoMechanicalSolver.GetDefaultParameters()
        # set scaling on true and prebuild_dynamics on true, such that an exception is thrown
        parameters["linear_solver_settings"]["scaling"].SetBool(True)
        parameters["prebuild_dynamics"].SetBool(True)

        with self.assertRaises(ValueError) as context:
            self.create_solver(Kratos.Model(), parameters)
        self.assertTrue("Scaling can not be used if prebuild dynamics is true" in str(context.exception))

    def test_creating_residual_subcriterion_preserves_composite_criterion_setting(self):
        parameters = geomechanics_solver.GeoMechanicalSolver.GetDefaultParameters()
        parameters["convergence_criterion"].SetString("and_criterion")
        solver = geomechanics_solver.CreateSolver(Kratos.Model(), parameters)

        solver._MakeResidualCriterion()

        self.assertEqual(solver.settings["convergence_criterion"].GetString(), "and_criterion")

    def test_aggregate_soil_membership_across_stages(self):
        with KratosUnittest.WorkFolderScope("UPw_interface/column_vertical_interface", __file__):
            model = Kratos.Model()
            parameters = Kratos.Parameters(Path("../common/ProjectParameters_interface_stage1.json").read_text())
            solver = geomechanics_solver.CreateSolver(model, parameters["solver_settings"])
            solver.AddVariables()
            solver.ImportModelPart()
            root = model["PorousDomain"]
            solver.settings["processes_sub_model_part_list"].SetStringArray([])
            solver.PrepareModelPart()
            self.assertFalse(root.HasSubModelPart("aggregate_soil"))

            layer = root.CreateSubModelPart("Clay")
            layer.AddNodes([1, 2, 3, 4, 5, 7, 8])
            layer.AddElements([1, 3])
            layer.CreateNewElement("UPwSmallStrainInterfaceElement2D4N", 5, [1, 4, 8, 7], root.Properties[2])
            solver.settings["soil_domain_sub_model_part_list"].SetStringArray(["Soil", "Clay"])
            solver.PrepareModelPart()
            aggregate = root.GetSubModelPart("aggregate_soil")
            self.assertEqual([e.Id for e in aggregate.Elements], [1, 2])

            solver.settings["soil_domain_sub_model_part_list"].SetStringArray(["Clay"])
            solver.PrepareModelPart()
            self.assertEqual([n.Id for n in aggregate.Nodes], [1, 2, 3, 4, 5, 7, 8])
            self.assertEqual([e.Id for e in aggregate.Elements], [1])
            self.assertEqual([e.Id for e in layer.Elements], [1, 3, 5])
            self.assertEqual([e.Id for e in root.GetSubModelPart("Soil").Elements], [1, 2])
            self.assertEqual([e.Id for e in solver.GetComputingModelPart().Elements], [1, 2, 3, 4])

            solver.settings["soil_domain_sub_model_part_list"].SetStringArray(["aggregate_soil"])
            with self.assertRaisesRegex(ValueError, "aggregate_soil"):
                solver.PrepareModelPart()
            self.assertEqual([e.Id for e in aggregate.Elements], [1])

    def test_vtk_output_for_two_soil_layers_sharing_nodes(self):
        case = "UPw_interface/column_vertical_interface"
        with KratosUnittest.WorkFolderScope(case, __file__), TemporaryDirectory() as tmp:
            parameters = Kratos.Parameters(Path("../common/ProjectParameters_interface_stage2.json").read_text())
            settings = parameters["solver_settings"]
            settings.AddStringArray("soil_domain_sub_model_part_list", ["Clay", "Sand"])
            parameters["problem_data"]["end_time"].SetDouble(settings["time_stepping"]["time_step"].GetDouble())
            outputs = parameters["output_processes"]
            outputs["gid_output"][0]["Parameters"]["output_name"].SetString(str(Path(tmp) / "mixed"))
            vtk = Kratos.Parameters("""[{
                "python_module": "vtk_output_process",
                "kratos_module": "KratosMultiphysics",
                "process_name": "VtkOutputProcess",
                "Parameters": {
                    "model_part_name": "PorousDomain.aggregate_soil",
                    "file_format": "ascii",
                    "write_ids": true,
                    "nodal_solution_step_data_variables": ["DISPLACEMENT", "WATER_PRESSURE"],
                    "gauss_point_variables_in_elements": ["CAUCHY_STRESS_VECTOR"]
                }
            }]""")
            output = Path(tmp) / "vtk"
            vtk[0]["Parameters"].AddString("output_path", str(output))
            outputs.AddValue("vtk_output", vtk)

            model = Kratos.Model()
            analysis = GeoMechanicsAnalysis(model, parameters)
            root = model["PorousDomain"]
            Kratos.ModelPartIO("column").ReadModelPart(root)
            clay = root.CreateSubModelPart("Clay")
            clay.AddNodes([1, 2, 3, 4])
            clay.AddElements([1])
            sand = root.CreateSubModelPart("Sand")
            sand.AddNodes([3, 4, 5, 6])
            sand.AddElements([2])

            analysis.Run()

            self.assertEqual([n.Id for n in clay.Nodes], [1, 2, 3, 4])
            self.assertEqual([n.Id for n in sand.Nodes], [3, 4, 5, 6])
            self.assertEqual([e.Id for e in root.GetSubModelPart("Interface").Elements], [3, 4])
            self.assertTrue((Path(tmp) / "mixed.post.res").is_file())
            files = list(output.glob("*.vtk"))
            self.assertEqual(len(files), 1)
            data = files[0].read_text().split()

        def check_field(name, components, expected):
            start = data.index(name)
            self.assertEqual(data[start + 1:start + 3], [str(components), str(len(expected) // components)])
            for i, value in enumerate(expected):
                self.assertAlmostEqual(float(data[start + 4 + i]), value, delta=test_helper.calculate_delta(value))

        soil = root.GetSubModelPart("Soil")
        check_field("KRATOS_NODE_ID", 1, [1, 2, 3, 4, 5, 6])
        check_field("KRATOS_ELEMENT_ID", 1, [1, 2])
        displacements = [v for n in soil.Nodes for v in n.GetSolutionStepValue(Kratos.DISPLACEMENT)]
        check_field("DISPLACEMENT", 3, displacements)
        check_field("WATER_PRESSURE", 1, [n.GetSolutionStepValue(Kratos.WATER_PRESSURE) for n in soil.Nodes])
        stresses = []
        for element in soil.Elements:
            values = element.CalculateOnIntegrationPoints(Kratos.CAUCHY_STRESS_VECTOR, root.ProcessInfo)
            stresses.extend(sum(component) / len(values) for component in zip(*values))
        check_field("CAUCHY_STRESS_VECTOR", 4, stresses)

