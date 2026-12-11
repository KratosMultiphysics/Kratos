"""Unit checks for gap volume feedback; no fluid simulation is run."""
from types import SimpleNamespace

import KratosMultiphysics.KratosUnittest as KratosUnittest
from KratosMultiphysics.FluidDynamicsApplication.volume_feedback import (
    advance_water_target, accumulate_source_work, calculate_feedback, calculate_one_phase_feedback,
    parse_mass_source_relaxation_time)
from KratosMultiphysics.FluidDynamicsApplication.two_fluid_moving_gap_lifecycle import TwoFluidMovingGapLifecycle


class TestVolumeFeedback(KratosUnittest.TestCase):
    def test_cleanup_adjustment_is_pending_and_corrects_only_numerical_error(self):
        class Element:
            Properties = SimpleNamespace(Id=1)
            def SetValue(self, variable, value):
                self.value = value
        bulk, gap = Element(), Element()
        lifecycle = TwoFluidMovingGapLifecycle.__new__(TwoFluidMovingGapLifecycle)
        lifecycle.fluid_model = "one_phase"
        lifecycle.phases = (SimpleNamespace(Elements=[bulk]), None)
        lifecycle.root = SimpleNamespace(GetSubModelPart=lambda name: SimpleNamespace(
            GetSubModelPart=lambda name: SimpleNamespace(Elements=[gap])))
        lifecycle._names = ("coupling",)
        lifecycle.dt, lifecycle._mass_source_tank_area = .1, 1.
        lifecycle._pending_water_target = (.5, 0., 0.)
        lifecycle._mass_source_diagnostics = {"mass_source_reference_water_area": .5}
        lifecycle.compensate_cleanup_mass_loss = False
        records = [{"phase": "water", "water_area_change": -.02},
                   {"phase": "air", "water_area_change": .01},
                   {"stage": "geometry_rebuild", "water_area_change": -.01}]
        for distribution in ("gap_only", "full_domain"):
            for strategy in ("instantaneous", "relaxed"):
                lifecycle.mass_source_distribution = distribution
                lifecycle.mass_source_strategy = strategy
                lifecycle.mass_source_relaxation_time = .05
                lifecycle._mass_source_areas = lambda: (.48, .1, 0.)
                lifecycle._prepare_mass_source(records)
                pending = lifecycle._pending_mass_source
                self.assertAlmostEqual(pending["current_target_water_area"], .48)
                self.assertAlmostEqual(pending["mass_source_water_rate"], 0.)
                self.assertAlmostEqual(pending["cumulative_water_removed"], .03)
                self.assertAlmostEqual(pending["cumulative_air_filled"], .01)
                self.assertEqual(lifecycle._mass_source_diagnostics["mass_source_reference_water_area"], .5)
                lifecycle._mass_source_areas = lambda: (.47, .1, 0.)
                lifecycle._prepare_mass_source(records)
                self.assertAlmostEqual(lifecycle._pending_mass_source["mass_source_integral"],
                                       .01/(.05 if strategy == "relaxed" else .1))
        lifecycle.compensate_cleanup_mass_loss = True
        lifecycle._mass_source_areas = lambda: (.48, .1, 0.)
        lifecycle._prepare_mass_source(records)
        self.assertAlmostEqual(lifecycle._pending_mass_source["current_target_water_area"], .5)

    def test_one_phase_distributions_have_same_integral(self):
        for dt in (0.01, 0.1):
            for correction_time in (None, 0.05):
                gap = calculate_one_phase_feedback(.5, .51, .02, dt, correction_time=correction_time)
                full = calculate_one_phase_feedback(.5, .51, .02, dt, correction_time=correction_time,
                                                    distribution="full_domain")
                self.assertAlmostEqual(gap["mass_source_water_integral"], full["mass_source_water_integral"])
                self.assertAlmostEqual(full["mass_source_support_area"], .51)
                self.assertAlmostEqual(full["mass_source_water_rate"], -.01/(.51*(correction_time or dt)))
                self.assertEqual(calculate_one_phase_feedback(.5, .5, .02, dt,
                                 distribution="full_domain")["mass_source_water_rate"], 0.)

    def test_accepted_source_work_uses_trapezoidal_rule(self):
        prior = {"mass_source_cumulative_work": 1.0, "mass_source_discrete_power": 2.0}
        self.assertAlmostEqual(accumulate_source_work(prior, 4.0, 0.1), 1.3)
        self.assertEqual(prior["mass_source_cumulative_work"], 1.0)

    def test_relaxed_rates_are_independent_of_time_step(self):
        for area in (0.49, 0.5, 0.51):
            for dt in (0.01, 0.2):
                one = calculate_one_phase_feedback(0.5, area, 0.02, dt, correction_time=0.05)
                two = calculate_feedback(0.5, area, 0.02, 0.04, dt, 1.0, correction_time=0.05)
                expected = -(area - 0.5) / 0.05
                self.assertAlmostEqual(one["mass_source_water_integral"], expected)
                self.assertAlmostEqual(two["mass_source_water_integral"], expected)
                self.assertAlmostEqual(two["mass_source_air_integral"], -expected)
                self.assertAlmostEqual(two["mass_source_integral"], 0.0)
        self.assertEqual(calculate_feedback(0.5, 0.51, 0.02, 0.04, 0.1, 1.0),
                         calculate_feedback(0.5, 0.51, 0.02, 0.04, 0.1, 1.0, correction_time=0.1))
        for bad in (0.0, -1.0, float("nan"), float("inf")):
            with self.assertRaisesRegex(ValueError, "correction time"):
                calculate_one_phase_feedback(0.5, 0.51, 0.02, 0.1, correction_time=bad)

    def test_step_based_relaxation_time(self):
        self.assertEqual(parse_mass_source_relaxation_time(" 10.0xtime-step "), "10xtime-step")
        self.assertEqual(parse_mass_source_relaxation_time("0.005"), 0.005)
        for value in ("0xtime-step", "-2xtime-step", "inftime-step", "nanxtime-step", "10dt", True):
            with self.subTest(value=value), self.assertRaises(ValueError):
                parse_mass_source_relaxation_time(value)
        for dt in (0.0005, 0.00025):
            for result in (
                calculate_one_phase_feedback(.5, .51, .02, dt, correction_time="10xtime-step",
                                             distribution="full_domain"),
                calculate_feedback(.5, .51, .02, .04, dt, 1., correction_time="10xtime-step"),
            ):
                self.assertAlmostEqual(result["mass_source_correction_time"], 10 * dt)
                self.assertAlmostEqual(dt * result["mass_source_water_integral"], -.001)

    def test_one_phase_source_sign_and_integral(self):
        for area in (0.49, 0.5, 0.51):
            result = calculate_one_phase_feedback(0.5, area, 0.02, 0.1)
            self.assertAlmostEqual(result["mass_source_water_rate"], -(area - 0.5) / 0.002)
            self.assertAlmostEqual(result["mass_source_water_integral"], -(area - 0.5) / 0.1)
            self.assertNotIn("mass_source_air_rate", result)

    def test_one_phase_closed_and_open_targets(self):
        target, cumulative = advance_water_target(0.5, 0.0, 0.0, 0.1, 1.0)
        self.assertEqual((target, cumulative), (0.5, 0.0))
        target, cumulative = advance_water_target(target, cumulative, -0.2, 0.1, 1.0)
        target, cumulative = advance_water_target(target, cumulative, 0.1, 0.1, 1.0)
        self.assertAlmostEqual(target, 0.51)
        self.assertAlmostEqual(cumulative, -0.01)

    def test_one_phase_assigns_only_water_gap(self):
        class Element:
            Properties = SimpleNamespace(Id=1)
            def __init__(self):
                self.values = []
            def SetValue(self, variable, value):
                self.values.append(value)
        water_parent, water_gap = Element(), Element()
        lifecycle = TwoFluidMovingGapLifecycle.__new__(TwoFluidMovingGapLifecycle)
        lifecycle.fluid_model = "one_phase"
        lifecycle.phases = (SimpleNamespace(Elements=[water_parent]), SimpleNamespace(Elements=[]))
        lifecycle.root = SimpleNamespace(GetSubModelPart=lambda name: SimpleNamespace(
            GetSubModelPart=lambda name: SimpleNamespace(Elements=[water_gap])))
        lifecycle._names = ("coupling",)
        lifecycle.dt, lifecycle._mass_source_tank_area = 0.1, 1.0
        lifecycle._mass_source_diagnostics = {"mass_source_reference_water_area": 0.5}
        lifecycle._pending_water_target = (0.49, -0.01, 0.1)
        lifecycle._mass_source_areas = lambda: (0.51, 0.02, 0.04)
        lifecycle._prepare_mass_source()
        self.assertAlmostEqual(water_gap.values[0], -10.0)
        self.assertEqual(water_parent.values, [])
        self.assertAlmostEqual(lifecycle._pending_mass_source["mass_source_water_integral"], -0.2)
        self.assertAlmostEqual(lifecycle._pending_mass_source["mass_source_water_boundary_flux"], 0.1)

    def test_water_target_tracks_signed_boundary_flux(self):
        target, cumulative = advance_water_target(0.5, 0.0, 0.2, 0.1, 1.0)
        self.assertAlmostEqual(target, 0.48)
        self.assertAlmostEqual(cumulative, 0.02)
        target, cumulative = advance_water_target(target, cumulative, -0.3, 0.1, 1.0)
        self.assertAlmostEqual(target, 0.51)
        self.assertAlmostEqual(cumulative, -0.01)
        with self.assertRaisesRegex(ValueError, "outside the tank area"):
            advance_water_target(0.5, 0.0, 10.0, 0.1, 1.0)

    def test_opposite_sign_rates_and_zero_integral(self):
        for water in (0.51, 0.49):
            result = calculate_feedback(0.5, water, 0.02, 0.04, 0.1, 1.0)
            error = water - 0.5
            self.assertAlmostEqual(result["mass_source_water_rate"], -error / 0.002)
            self.assertAlmostEqual(result["mass_source_air_rate"], error / 0.004)
            self.assertAlmostEqual(result["mass_source_water_integral"], -error / 0.1)
            self.assertAlmostEqual(result["mass_source_air_integral"], error / 0.1)
            self.assertAlmostEqual(result["mass_source_integral"], 0.0)

    def test_zero_and_vanishing_gap(self):
        result = calculate_feedback(0.5, 0.5, 0.0, 0.02, 0.1, 1.0)
        self.assertEqual(result["mass_source_water_rate"], 0.0)
        self.assertEqual(result["mass_source_integral"], 0.0)
        for water_gap, air_gap in ((0.0, 0.02), (0.02, 0.0)):
            with self.assertRaisesRegex(ValueError, "gap area is too small"):
                calculate_feedback(0.5, 0.51, water_gap, air_gap, 0.1, 1.0)
        tiny = calculate_feedback(0.5, 0.5 + 5e-13, 0.0, 0.02, 0.1, 1.0)
        self.assertEqual(tiny["mass_source_water_rate"], 0.0)
        self.assertEqual(tiny["mass_source_air_rate"], 0.0)
        self.assertEqual(tiny["mass_source_integral"], 0.0)

    def test_gap_only_and_pending_diagnostics(self):
        class Element:
            def __init__(self, material):
                self.Properties = SimpleNamespace(Id=material)
                self.values = []
            def SetValue(self, variable, value):
                self.values.append(value)

        water_parent, air_parent = Element(1), Element(2)
        water_gap, air_gap = Element(1), Element(2)
        gap_part = SimpleNamespace(Elements=[water_gap, air_gap])
        coupling = SimpleNamespace(GetSubModelPart=lambda name: gap_part)
        lifecycle = TwoFluidMovingGapLifecycle.__new__(TwoFluidMovingGapLifecycle)
        lifecycle.phases = (SimpleNamespace(Elements=[water_parent]), SimpleNamespace(Elements=[air_parent]))
        lifecycle.root = SimpleNamespace(GetSubModelPart=lambda name: coupling)
        lifecycle._names = ("coupling",)
        lifecycle.dt, lifecycle._mass_source_tank_area = 0.1, 1.0
        lifecycle._mass_source_diagnostics = {"mass_source_reference_water_area": 0.5}
        lifecycle._mass_source_areas = lambda: (0.51, 0.02, 0.04)
        lifecycle._prepare_mass_source()
        self.assertAlmostEqual(water_gap.values[0], -5.0)
        self.assertAlmostEqual(air_gap.values[0], 2.5)
        self.assertEqual(water_parent.values, [])
        self.assertEqual(air_parent.values, [])
        self.assertEqual(lifecycle.mass_source_diagnostics, {"mass_source_reference_water_area": 0.5})
        self.assertAlmostEqual(lifecycle._pending_mass_source["mass_source_integral"], 0.0)
        lifecycle.mass_source_strategy = "relaxed"
        lifecycle.mass_source_relaxation_time = 0.05
        lifecycle._prepare_mass_source()
        self.assertAlmostEqual(water_gap.values[-1], -10.0)
        self.assertAlmostEqual(air_gap.values[-1], 5.0)
        self.assertAlmostEqual(lifecycle._pending_mass_source["mass_source_water_integral"], -0.2)
        self.assertAlmostEqual(lifecycle._pending_mass_source["mass_source_air_integral"], 0.2)


if __name__ == "__main__":
    KratosUnittest.main()
