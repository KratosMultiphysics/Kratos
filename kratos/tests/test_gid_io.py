import KratosMultiphysics
import KratosMultiphysics.KratosUnittest as KratosUnittest

import KratosMultiphysics.kratos_utilities as kratos_utils
from KratosMultiphysics.gid_output_process import GiDOutputProcess
from KratosMultiphysics.compare_two_files_check_process import CompareTwoFilesCheckProcess

import gzip
import os
import tempfile

def GetFilePath(fileName):
    return os.path.join(os.path.dirname(os.path.realpath(__file__)), fileName)

def check_gid_output(test_case, output_file, reference_file):
    with open(reference_file) as reference:
        expected = reference.readlines()
    # GiD requires the results file signature to remain on the first line.
    index = 1 if output_file.endswith(".post.res") else 0
    expected.insert(index, f"# Kratos version: {KratosMultiphysics.Kernel.Version()}\n")
    with open(output_file) as output:
        test_case.assertEqual(output.readlines(), expected)


class TestGidIO(KratosUnittest.TestCase):

    def __WriteOutput(self, model_part, output_file):

        gid_output = GiDOutputProcess(model_part,
                                    output_file,
                                    KratosMultiphysics.Parameters("""
                                        {
                                            "result_file_configuration": {
                                                "gidpost_flags": {
                                                    "GiDPostMode": "GiD_PostAscii",
                                                    "WriteDeformedMeshFlag": "WriteUndeformed",
                                                    "WriteConditionsFlag": "WriteConditions",
                                                    "MultiFileFlag": "SingleFile"
                                                },
                                                "file_label": "time",
                                                "output_control_type": "step",
                                                "output_interval": 1.0,
                                                "body_output": true,
                                                "node_output": false,
                                                "skin_output": false,
                                                "plane_output": [],
                                                "nodal_results": ["DISPLACEMENT","VISCOSITY"],
                                                "nodal_nonhistorical_results": ["TEMPERATURE","INERTIA","ELEMENTAL_DISTANCES"],
                                                "nodal_flags_results": ["ISOLATED"],
                                                "gauss_point_results": [],
                                                "additional_list_files": []
                                            }
                                        }
                                        """)
                                    )

        gid_output.ExecuteInitialize()
        gid_output.ExecuteBeforeSolutionLoop()
        gid_output.ExecuteInitializeSolutionStep()
        gid_output.PrintOutput()
        gid_output.ExecuteFinalizeSolutionStep()
        gid_output.ExecuteFinalize()

    def __InitialRead(self, current_model):
        model_part = current_model.CreateModelPart("Main")
        model_part.AddNodalSolutionStepVariable(KratosMultiphysics.DISPLACEMENT)
        model_part.AddNodalSolutionStepVariable(KratosMultiphysics.VISCOSITY)
        model_part.AddNodalSolutionStepVariable(KratosMultiphysics.VELOCITY)
        KratosMultiphysics.ModelPartIO(GetFilePath("auxiliar_files_for_python_unittest/mdpa_files/test_model_part_io_read")).ReadModelPart(model_part)
        model_part.SetBufferSize(2)
        return model_part

    def test_gid_binary_version(self):
        model = KratosMultiphysics.Model()
        model_part = self.__InitialRead(model)
        flags = KratosMultiphysics.MultiFileFlag
        for flag, suffix in ((flags.SingleFile, ""), (flags.MultipleFiles, "_1")):
            with self.subTest(flag=flag), tempfile.TemporaryDirectory() as directory:
                name = os.path.join(directory, "output")
                gid_io = KratosMultiphysics.GidIO(
                    name, KratosMultiphysics.GiDPostMode.GiD_PostBinary, flag,
                    KratosMultiphysics.WriteDeformedMeshFlag.WriteUndeformed,
                    KratosMultiphysics.WriteConditionsFlag.WriteConditions)
                gid_io.InitializeMesh(1)
                gid_io.WriteMesh(model_part.GetMesh())
                gid_io.FinalizeMesh()
                gid_io.InitializeResults(1, model_part.GetMesh())
                gid_io.WriteNodalResults(KratosMultiphysics.DISPLACEMENT, model_part.Nodes, 1, 0)
                gid_io.FinalizeResults()
                gid_io.CloseResultFile()
                with gzip.open(name + suffix + ".post.bin", "rb") as output:
                    data = output.read()
                version = f"# Kratos version: {KratosMultiphysics.Kernel.Version()}\0".encode()
                self.assertEqual(data.count(version), 1)
                self.assertLess(data.index(b"GiDPostEx"), data.index(version))
                self.assertLess(data.index(version), data.index(b"MESH "))

    def test_gid_io_all(self):
        current_model = KratosMultiphysics.Model()

        model_part = self.__InitialRead(current_model)

        self.__WriteOutput(model_part,"all_active_out")

        check_gid_output(self, "all_active_out.post.msh", GetFilePath("auxiliar_files_for_python_unittest/reference_files/all_active_ref.ref"))

    def test_gid_io_deactivation(self):
        current_model = KratosMultiphysics.Model()

        model_part = self.__InitialRead(current_model)

        model_part.Elements[3].Set(KratosMultiphysics.ACTIVE,False)
        model_part.Elements[1796].Set(KratosMultiphysics.ACTIVE,False)

        model_part.Conditions[1947].Set(KratosMultiphysics.ACTIVE,False)
        model_part.Conditions[1948].Set(KratosMultiphysics.ACTIVE,False)

        self.__WriteOutput(model_part,"deactivated_out")

        check_gid_output(self, "deactivated_out.post.msh", GetFilePath("auxiliar_files_for_python_unittest/reference_files/deactivated_ref.ref"))

    def test_gid_io_results(self):
        current_model = KratosMultiphysics.Model()

        model_part = self.__InitialRead(current_model)

        # Initialize flag
        for node in model_part.Nodes:
            node.Set(KratosMultiphysics.ISOLATED, False)

        model_part.Nodes[1].Set(KratosMultiphysics.ISOLATED, True)
        model_part.Nodes[2].Set(KratosMultiphysics.ISOLATED, True)
        model_part.Nodes[973].Set(KratosMultiphysics.ISOLATED, True)
        model_part.Nodes[974].Set(KratosMultiphysics.ISOLATED, True)

        # Initialize value
        for node in model_part.Nodes:
            node.SetValue(KratosMultiphysics.TEMPERATURE, 0.0)

        model_part.Nodes[1].SetValue(KratosMultiphysics.TEMPERATURE, 100.0)
        model_part.Nodes[2].SetValue(KratosMultiphysics.TEMPERATURE, 200.0)
        model_part.Nodes[973].SetValue(KratosMultiphysics.TEMPERATURE, 300.0)
        model_part.Nodes[974].SetValue(KratosMultiphysics.TEMPERATURE, 400.0)

        vector = KratosMultiphysics.Vector(3)
        vector[0] = 0.0
        vector[1] = 0.0
        vector[2] = 0.0
        # Initialize value
        for node in model_part.Nodes:
            node.SetValue(KratosMultiphysics.ELEMENTAL_DISTANCES, vector)

        vector[0] = 1.0
        vector[1] = 1.0
        model_part.Nodes[1].SetValue(KratosMultiphysics.ELEMENTAL_DISTANCES, vector)
        model_part.Nodes[2].SetValue(KratosMultiphysics.ELEMENTAL_DISTANCES, vector)
        model_part.Nodes[973].SetValue(KratosMultiphysics.ELEMENTAL_DISTANCES, vector)
        model_part.Nodes[974].SetValue(KratosMultiphysics.ELEMENTAL_DISTANCES, vector)

        matrix = KratosMultiphysics.Matrix(2, 2)
        matrix[0, 0] = 0.0
        matrix[0, 1] = 0.0
        matrix[1, 0] = 0.0
        matrix[1, 1] = 0.0
        # Initialize value
        for node in model_part.Nodes:
            node.SetValue(KratosMultiphysics.INERTIA, matrix)

        matrix[0, 0] = 1.0
        matrix[1, 1] = 1.0
        model_part.Nodes[1].SetValue(KratosMultiphysics.INERTIA, matrix)
        model_part.Nodes[2].SetValue(KratosMultiphysics.INERTIA, matrix)
        model_part.Nodes[973].SetValue(KratosMultiphysics.INERTIA, matrix)
        model_part.Nodes[974].SetValue(KratosMultiphysics.INERTIA, matrix)

        self.__WriteOutput(model_part,"results_out")

        reference = GetFilePath("auxiliar_files_for_python_unittest/reference_files/results_out_ref.ref")
        check_gid_output(self, "results_out.post.res", reference)

        # The results comparator also accepts reference files without version metadata.
        settings = KratosMultiphysics.Parameters("{}")
        settings.AddString("reference_file_name", reference)
        settings.AddString("output_file_name", "results_out.post.res")
        settings.AddString("comparison_type", "post_res_file")
        CompareTwoFilesCheckProcess(settings).Execute()

    def test_DoubleFreeError(self):
        current_model = KratosMultiphysics.Model()

        output_file_1 = "outFile"
        output_file_2 = "otherFile"

        gid_mode = KratosMultiphysics.GiDPostMode.GiD_PostAscii
        multifile = KratosMultiphysics.MultiFileFlag.MultipleFiles
        deformed_mesh_flag = KratosMultiphysics.WriteDeformedMeshFlag.WriteUndeformed
        write_conditions = KratosMultiphysics.WriteConditionsFlag.WriteConditions

        gid_io_1 = KratosMultiphysics.GidIO(output_file_1, gid_mode, multifile,
                         deformed_mesh_flag, write_conditions)

        gid_io_2 = KratosMultiphysics.GidIO(output_file_2, gid_mode, multifile,
                         deformed_mesh_flag, write_conditions)

        gid_io_1 = None
        gid_io_2 = None

    def tearDown(self):
        kratos_utils.DeleteFileIfExisting("all_active_out.post.msh")
        kratos_utils.DeleteFileIfExisting("all_active_out.post.res")
        kratos_utils.DeleteFileIfExisting("deactivated_out.post.msh")
        kratos_utils.DeleteFileIfExisting("deactivated_out.post.res")
        kratos_utils.DeleteFileIfExisting("results_out.post.msh")
        kratos_utils.DeleteFileIfExisting("results_out.post.res")
        kratos_utils.DeleteFileIfExisting("python_scripts.post.lst")
        kratos_utils.DeleteFileIfExisting("tests.post.lst")


if __name__ == '__main__':
    KratosUnittest.main()
