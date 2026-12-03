
import KratosMultiphysics as Kratos
import KratosMultiphysics.GeoMechanicsApplication as GeoMechanicsApplication
from KratosMultiphysics.GeoMechanicsApplication import geomechanics_solver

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

    def create_residual_criterion(self, strategy_type, representation=""):
        parameters = geomechanics_solver.GeoMechanicalSolver.GetDefaultParameters()
        parameters["strategy_type"].SetString(strategy_type)
        parameters["residual_representation"].SetString(representation)
        solver = geomechanics_solver.CreateSolver(Kratos.Model(), parameters)
        return solver._MakeResidualCriterion()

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

    def test_residual_representation_setting(self):
        criterion = self.create_residual_criterion("line_search", "constraint_reduced")

        self.assertEqual(
            criterion.GetResidualRepresentation(),
            GeoMechanicsApplication.GeoMechanicsResidualRepresentation.ConstraintReduced,
        )

    def test_creating_residual_subcriterion_preserves_composite_criterion_setting(self):
        parameters = geomechanics_solver.GeoMechanicalSolver.GetDefaultParameters()
        parameters["convergence_criterion"].SetString("and_criterion")
        solver = geomechanics_solver.CreateSolver(Kratos.Model(), parameters)

        solver._MakeResidualCriterion()

        self.assertEqual(solver.settings["convergence_criterion"].GetString(), "and_criterion")

    def test_non_quasi_newton_defaults_to_raw_residuals(self):
        criterion = self.create_residual_criterion("line_search")

        self.assertEqual(
            criterion.GetResidualRepresentation(),
            GeoMechanicsApplication.GeoMechanicsResidualRepresentation.Raw,
        )

    def test_quasi_newton_defaults_to_constraint_reduced_residuals(self):
        criterion = self.create_residual_criterion("quasi_newton")

        self.assertEqual(
            criterion.GetResidualRepresentation(),
            GeoMechanicsApplication.GeoMechanicsResidualRepresentation.ConstraintReduced,
        )

    def test_invalid_residual_representation_raises(self):
        parameters = geomechanics_solver.GeoMechanicalSolver.GetDefaultParameters()
        parameters["residual_representation"].SetString("unknown")
        solver = geomechanics_solver.CreateSolver(Kratos.Model(), parameters)

        with self.assertRaisesRegex(RuntimeError, "supported values are: raw, constraint_reduced"):
            solver._MakeResidualCriterion()

