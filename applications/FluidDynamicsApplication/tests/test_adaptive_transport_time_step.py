"""Focused checks for variable-step BDF and P1 transport CFL helpers."""
import KratosMultiphysics as KM
import KratosMultiphysics.KratosUnittest as KratosUnittest
from KratosMultiphysics.FluidDynamicsApplication.adaptive_transport_time_step import (
    bdf_coefficients, maximum_cfl_rate, select_time_step)


class TestAdaptiveTransportTimeStep(KratosUnittest.TestCase):
    def test_variable_bdf_reproduces_quadratic(self):
        dt, previous = .1, .2
        coefficients = bdf_coefficients(dt, previous)
        self.assertAlmostEqual(sum(coefficients), 0.)
        self.assertAlmostEqual(sum(a*t*t for a, t in zip(coefficients, (1., 1.-dt, 1.-dt-previous))), 2.)
        self.assertEqual(bdf_coefficients(.1), [10., -10., 0.])

    def test_p1_cfl_and_minimum_step(self):
        model = KM.Model()
        part = model.CreateModelPart("P1")
        for i, x, y in ((1, 0., 0.), (2, 1., 0.), (3, 0., 1.)):
            part.CreateNewNode(i, x, y, 0.)
        part.CreateNewElement("Element2D3N", 1, [1, 2, 3], part.CreateNewProperties(1))
        rate = maximum_cfl_rate(part, {1: (1., 0.), 2: (1., 0.), 3: (1., 0.)})
        self.assertAlmostEqual(rate, 2.**.5)
        self.assertAlmostEqual(select_time_step(rate, .1, 1., .5, .01, 1., 1.2), .12)
        self.assertAlmostEqual(select_time_step(0., .1, .21, .5, .1, 1., 2.), .105)
        with self.assertRaisesRegex(RuntimeError, "below the permitted minimum"):
            select_time_step(100., .1, 1., .5, .01, 1., 1.2)


if __name__ == "__main__":
    KratosUnittest.main()
