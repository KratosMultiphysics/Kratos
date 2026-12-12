
import KratosMultiphysics as Kratos
from KratosMultiphysics.GeoMechanicsApplication import geomechanics_solver

import KratosMultiphysics.KratosUnittest as KratosUnittest
import KratosMultiphysics.GeoMechanicsApplication as KratosGeo
from KratosMultiphysics.GeoMechanicsApplication import geomechanics_solvers_wrapper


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

    def test_solver_specific_convergence_criteria(self):
        common = {
            "residual_criterion": KratosGeo.GeoMechanicsResidualCriteria,
            "and_criterion": Kratos.AndCriteria,
            "or_criterion": Kratos.OrCriteria,
        }
        supported = {
            "U_Pw": {
                **common,
                "displacement_criterion": Kratos.DisplacementCriteria,
                "water_pressure_criterion": Kratos.MixedGenericCriteria,
                "displacement_and_water_pressure_criterion": Kratos.AndCriteria,
            },
            "Pw": {**common, "water_pressure_criterion": Kratos.MixedGenericCriteria},
            "T": {**common, "temperature_criterion": Kratos.MixedGenericCriteria},
        }
        all_names = set().union(*supported.values())
        for solver_type, criteria in supported.items():
            settings = Kratos.Parameters()
            settings.AddString("solver_type", solver_type)
            solver = geomechanics_solvers_wrapper.CreateSolverByParameters(Kratos.Model(), settings, "OpenMP")
            for name, expected_type in criteria.items():
                with self.subTest(solver=solver_type, criterion=name):
                    solver.settings["convergence_criterion"].SetString(name.upper())
                    criterion = solver._ConstructConvergenceCriterion()
                    self.assertIsInstance(criterion, expected_type)
                    self.assertEqual(solver.settings["convergence_criterion"].GetString(), name.upper())

            expected_options = "supported criteria are: " + ", ".join(sorted(criteria))
            for name in sorted(all_names - criteria.keys()):
                with self.subTest(solver=solver_type, unsupported=name):
                    solver.settings["convergence_criterion"].SetString(name)
                    with self.assertRaisesRegex(RuntimeError, expected_options):
                        solver._ConstructConvergenceCriterion()

    def test_creating_residual_subcriterion_preserves_composite_criterion_setting(self):
        parameters = geomechanics_solver.GeoMechanicalSolver.GetDefaultParameters()
        parameters["convergence_criterion"].SetString("and_criterion")
        criterion = KratosGeo.CreateGeoMechanicsResidualCriterion(parameters)

        self.assertIsInstance(criterion, KratosGeo.GeoMechanicsResidualCriteria)
        self.assertEqual(parameters["convergence_criterion"].GetString(), "and_criterion")

