
import KratosMultiphysics as Kratos
from KratosMultiphysics.GeoMechanicsApplication import geomechanics_solver, geomechanics_U_Pw_solver

import KratosMultiphysics.KratosUnittest as KratosUnittest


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

    def test_prebuild_dynamics_rejects_quasi_static_solutions(self):
        for solution_type, rayleigh_m in (("quasi_static", 0.0), ("quasi-static", 0.1)):
            with self.subTest(solution_type=solution_type, rayleigh_m=rayleigh_m):
                parameters = geomechanics_U_Pw_solver.UPwSolver.GetDefaultParameters()
                parameters["prebuild_dynamics"].SetBool(True)
                parameters["solution_type"].SetString(solution_type)
                parameters["rayleigh_m"].SetDouble(rayleigh_m)
                solver = geomechanics_U_Pw_solver.CreateSolver(Kratos.Model(), parameters)
                solver.linear_solver = solver._ConstructLinearSolver()

                with self.assertRaisesRegex(RuntimeError, "prebuild_dynamics requires a dynamic solution"):
                    solver._CreateBuilderAndSolver()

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

