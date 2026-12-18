import math

import KratosMultiphysics as KM
import KratosMultiphysics.KratosUnittest as KratosUnittest
import KratosMultiphysics.StructuralMechanicsApplication as SMA
from KratosMultiphysics.StructuralMechanicsApplication.structural_mechanics_analysis import StructuralMechanicsAnalysis


@KratosUnittest.skipIfApplicationsNotAvailable("LinearSolversApplication")
class TestEigenSolverWithPrestress(KratosUnittest.TestCase):
    def test_unloaded_tetrahedron(self):
        self._check_transverse_frequency(stretch=1.0)

    def test_tetrahedron_with_centrifugal_preload(self):
        self._check_transverse_frequency(stretch=1.02)

    def _check_transverse_frequency(self, stretch):
        static_parameters = KM.Parameters("""{
            "problem_data": {
                "parallel_type": "OpenMP", "echo_level": 0,
                "start_time": 0.0, "end_time": 1.0
            },
            "solver_settings": {
                "solver_type": "static", "analysis_type": "non_linear",
                "model_part_name": "Structure", "domain_size": 3,
                "model_import_settings": {"input_type": "use_input_model_part"},
                "time_stepping": {"time_step": 1.0},
                "move_mesh_flag": true,
                "residual_relative_tolerance": 1e-12
            }
        }""")
        modal_parameters = static_parameters.Clone()
        modal_settings = modal_parameters["solver_settings"]
        modal_settings["solver_type"].SetString("eigen_value")
        modal_settings.AddValue("eigensolver_settings", KM.Parameters("""{
            "solver_type": "eigen_eigensystem", "number_of_eigenvalues": 1, "echo_level": 0
        }"""))

        model = KM.Model()
        static = StructuralMechanicsAnalysis(model, static_parameters)
        part = model["Structure"]
        part.CreateNewNode(1, 0.0, 0.0, 0.0)
        tip = part.CreateNewNode(2, 1.0, 0.0, 0.0)
        part.CreateNewNode(3, 0.0, 1.0, 0.0)
        part.CreateNewNode(4, 0.0, 0.0, 1.0)

        young_modulus = 1000.0
        density = 2.0
        properties = part.CreateNewProperties(1)
        properties[KM.YOUNG_MODULUS] = young_modulus
        properties[KM.POISSON_RATIO] = 0.0
        properties[KM.DENSITY] = density
        properties[KM.CONSTITUTIVE_LAW] = SMA.LinearElastic3DLaw()
        properties[SMA.INTEGRATION_ORDER] = 2  # Integrate the linearly varying body force.
        element = part.CreateNewElement("TotalLagrangianElement3D4N", 1, [1, 2, 3, 4], properties)
        static.Initialize()

        # Rotation about z gives a fixed load in the reference configuration.
        # With N_tip = X and Poisson ratio zero, axial equilibrium requires
        # rho * omega^2 * V/10 = stretch * Sxx * V, where Sxx is the PK2 stress.
        stress = young_modulus * (stretch**2 - 1.0) / 2.0
        omega_squared = 10.0 * stretch * stress / density
        for node in part.Nodes:
            acceleration = [omega_squared * node.X0, omega_squared * node.Y0, 0.0]
            node.SetSolutionStepValue(KM.VOLUME_ACCELERATION, acceleration)

            # Clamp the X=0 face, leaving only axial and transverse tip motion.
            node.Fix(KM.DISPLACEMENT_Y)
            if node.X0 == 0.0:
                node.Fix(KM.DISPLACEMENT_X)
                node.Fix(KM.DISPLACEMENT_Z)

        static.RunSolutionLoop()
        static.Finalize()
        displacement = tip.GetSolutionStepValue(KM.DISPLACEMENT_X)
        self.assertAlmostEqual(stretch - 1.0, displacement)

        # For the transverse mode, only geometric stiffness changes.
        # Tip z is local DOF 5. Kzz = (G + Sxx)*V and Mzz = rho*V/10.
        shear_modulus = young_modulus / 2.0
        tangent = KM.Matrix()
        element.CalculateLeftHandSide(tangent, part.ProcessInfo)
        self.assertAlmostEqual((shear_modulus + stress) / 6.0, tangent[5, 5])

        modal = StructuralMechanicsAnalysis(model, modal_parameters)
        modal.Run()
        modal_part = modal.GetComputingModelPart()
        modal_tip = modal_part.GetNode(tip.Id)
        self.assertAlmostEqual(displacement, modal_tip.GetSolutionStepValue(KM.DISPLACEMENT_X))
        self.assertAlmostEqual(stretch, modal_tip.X)

        eigenvalue = modal_part.ProcessInfo[SMA.EIGENVALUE_VECTOR][0]
        expected_frequency = math.sqrt(10.0 * (shear_modulus + stress) / density) / (2.0 * math.pi)
        self.assertAlmostEqual(expected_frequency, math.sqrt(eigenvalue) / (2.0 * math.pi))


if __name__ == "__main__":
    KratosUnittest.main()
