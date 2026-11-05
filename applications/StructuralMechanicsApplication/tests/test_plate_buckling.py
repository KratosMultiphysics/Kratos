"""Plate buckling of SSSS composite plates against Mittelstedt, Mechanics of Composite Structures, ch. 14.

Cross-ply [0/90/0/90]s, h = 1 mm, E11 = 135 GPa, E22 = 10 GPa, G12 = 5 GPa, nu12 = 0.27, b = 200 mm.
The running load is 1 N/mm, so the reserve factor equals the critical running load in N/mm.
"""
import KratosMultiphysics
import KratosMultiphysics.KratosUnittest as KratosUnittest

from KratosMultiphysics.StructuralMechanicsApplication.structural_mechanics_analysis import StructuralMechanicsAnalysis
from KratosMultiphysics.StructuralMechanicsApplication.structural_verification_process import StructuralVerificationProcess


class TestPlateBuckling(KratosUnittest.TestCase):

    def _RunCase(self, case):
        with KratosUnittest.WorkFolderScope(f"plate_buckling_test/{case}", __file__):
            with open("ProjectParameters.json") as parameter_file:
                parameters = KratosMultiphysics.Parameters(parameter_file.read())
            simulation = StructuralMechanicsAnalysis(KratosMultiphysics.Model(), parameters)
            simulation.Run()
        process = next(p for p in simulation._GetListOfProcesses() if isinstance(p, StructuralVerificationProcess))
        return process.results[("Shell_Auto1", "plate_buckling")]

    def _CheckResult(self, result, book_value, tolerance, solution, m, n):
        """Book value within the relative tolerance (FE loads and Ritz truncation), buckling mode exact."""
        self.assertAlmostEqual(result.value / book_value, 1.0, delta=tolerance)
        self.assertEqual(result.metadata["solution"], solution)
        self.assertEqual((result.metadata["m"], result.metadata["n"]), (m, n))

    def test_Shear(self):
        """Mittelstedt 14.6: positive shear, a = 400 mm."""
        self._CheckResult(self._RunCase("shear_14_6"), 5.64, 0.005, "ritz", 1, 1)

    def test_UniformCompression(self):
        """Mittelstedt 14.7: uniaxial compression (psi = 1), a = 800 mm; Navier solution m = 3, n = 1."""
        self._CheckResult(self._RunCase("compression_14_7"), 3.44, 0.005, "navier", 3, 1)

    def test_InPlaneBending(self):
        """Mittelstedt 14.7: in-plane bending (psi = -1), a = 800 mm."""
        self._CheckResult(self._RunCase("inplane_bending_14_7"), 21.74, 0.005, "ritz", 5, 1)


if __name__ == "__main__":
    KratosMultiphysics.Logger.GetDefaultOutput().SetSeverity(KratosMultiphysics.Logger.Severity.WARNING)
    KratosUnittest.main()
