import KratosMultiphysics as Kratos
import KratosMultiphysics.KratosUnittest as kratos_unittest

from KratosMultiphysics.kratos_utilities import DeleteFileIfExisting
from KratosMultiphysics.OptimizationApplication.optimization_analysis import OptimizationAnalysis
from KratosMultiphysics.compare_two_files_check_process import CompareTwoFilesCheckProcess

try:
    import scipy
    scipy_available = True
except ImportError:
    scipy_available = False

@kratos_unittest.skipIf(not scipy_available, "scipy is not available")
class TestProximalTrustRegionAnalysis(kratos_unittest.TestCase):
    def test_proximal_trust_region_analysis(self):
        with kratos_unittest.WorkFolderScope(".", __file__):
            with open("optimization_parameters.json", "r") as file_input:
                parameters = Kratos.Parameters(file_input.read())

            # the reference values depend on the OpenMP reduction order
            number_of_threads = Kratos.ParallelUtilities.GetNumThreads()
            Kratos.ParallelUtilities.SetNumThreads(1)
            try:
                model = Kratos.Model()
                analysis = OptimizationAnalysis(model, parameters)
                analysis.Run()
            finally:
                Kratos.ParallelUtilities.SetNumThreads(number_of_threads)

            CompareTwoFilesCheckProcess(Kratos.Parameters("""
            {
                "reference_file_name"   : "summary_orig.csv",
                "output_file_name"      : "summary.csv",
                "remove_output_file"    : true,
                "comparison_type"       : "csv_file",
                "tolerance"             : 1e-10,
                "relative_tolerance"    : 1e-5
            }""")).Execute()

    @classmethod
    def tearDownClass(cls) -> None:
        with kratos_unittest.WorkFolderScope(".", __file__):
            DeleteFileIfExisting("Structure.time")

if __name__ == "__main__":
    kratos_unittest.main()
