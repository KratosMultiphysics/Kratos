"""Verify physical capillary loads and pressure balance on body-fitted Gap-SBM."""
import math

import KratosMultiphysics as KM
import KratosMultiphysics.FluidDynamicsApplication as CFD
import KratosMultiphysics.KratosUnittest as KratosUnittest
from KratosMultiphysics.FluidDynamicsApplication.one_phase_moving_gap_lifecycle import OnePhaseMovingGapLifecycle
from KratosMultiphysics.FluidDynamicsApplication.two_fluid_interface_time_coupling import TwoFluidInterfaceTimeCoupling
from KratosMultiphysics.FluidDynamicsApplication.two_fluid_level_set_geometry import body_fitted_rectilinear_topology
from KratosMultiphysics.FluidDynamicsApplication.two_fluid_level_set_transport import TwoFluidLevelSetTransport


class TestOnePhaseSurfaceTension(KratosUnittest.TestCase):
    def _case(self, distance, divisions, enabled=True, coefficient=0.073):
        bounds = (0.0, 0.0), (1.0, 1.0)
        solids = [[(0.4375, 0.0), (0.5625, 0.0), (0.5625, 0.25), (0.4375, 0.25)]]
        nodes, cells = body_fitted_rectilinear_topology(*bounds, (divisions, divisions), solids)
        model = KM.Model()
        root = model.CreateModelPart("Tank")
        for variable in (KM.VELOCITY, KM.PRESSURE, KM.ACCELERATION, KM.BODY_FORCE,
                         KM.MESH_VELOCITY, KM.ADVPROJ, KM.DIVPROJ, KM.NODAL_AREA):
            root.AddNodalSolutionStepVariable(variable)
        root.SetBufferSize(3)
        dt = 0.001
        info = root.ProcessInfo
        info[KM.DOMAIN_SIZE], info[KM.TIME], info[KM.DELTA_TIME] = 2, 0.0, dt
        info[KM.DYNAMIC_TAU], info[KM.OSS_SWITCH] = 1.0, 0
        water = root.CreateSubModelPart("Water")
        props = root.CreateNewProperties(1)
        props[KM.DENSITY], props[KM.DYNAMIC_VISCOSITY] = 1000.0, 0.001
        props[KM.CONSTITUTIVE_LAW] = CFD.Newtonian2DLaw()
        root.CreateNewProperties(3)[KM.PENALTY_COEFFICIENT] = 40.0
        for node_id, x, y in nodes:
            node = water.CreateNewNode(node_id, x, y, 0.0)
            for variable in (KM.VELOCITY_X, KM.VELOCITY_Y, KM.PRESSURE):
                node.AddDof(variable)
            on_obstacle = CFD.FixedSolidContainsPoint(solids, (x, y))
            if x in (0.0, 1.0) or on_obstacle:
                node.Fix(KM.VELOCITY_X)
            if y == 0.0 or on_obstacle:
                node.Fix(KM.VELOCITY_Y)
        for element_id, cell in enumerate(cells, 1):
            water.CreateNewElement("TimeIntegratedQSVMS2D4N", element_id, list(cell), props)
        solver = KM.SkylineLUFactorizationSolver()
        transport = TwoFluidLevelSetTransport(
            model, "LevelSet", *bounds, (divisions, divisions), solver,
            contour_mode="general", fixed_solids=solids,
            level_set_mesh_type="body_fitted", redistancing_strategy="never",
            remove_small_isolated_water=False, remove_small_enclosed_air=False)
        self.addCleanup(transport.close)
        transport.initialize(distance)
        return OnePhaseMovingGapLifecycle(
            model, water, transport, dt, 3, solid_mesh_type="body_fitted",
            harmonic_extension_type="standard_p1", allow_partially_filled_parents=True,
            minimum_parent_water_fraction=0.5, adaptive_parent_eligibility=True,
            gap_basis_regularization_settings={"enabled": True, "decay_length_factor": 0.5},
            surface_tension_enabled=enabled, surface_tension_coefficient=coefficient)

    def test_flat_surface_meets_obstacle_with_zero_capillary_load(self):
        lifecycle = self._case(lambda x, y: y - 0.14, 8)
        coupling = lifecycle.root.GetSubModelPart(lifecycle._names[0])
        conditions = coupling.GetSubModelPart("CapillaryInterface").Conditions
        self.assertGreater(len(conditions), 0)
        self.assertTrue(any(point[0] == 0.4375 for _, start, end in
                            lifecycle._general_ownership["physical_interface"] for point in (start, end)))
        self.assertTrue(math.isfinite(lifecycle.surface_tension_time_step))
        rhs = KM.Vector()
        for condition in conditions:
            condition.CalculateRightHandSide(rhs, lifecycle.computing.ProcessInfo)
            self.assertEqual(len(rhs), 12)
            self.assertLess(max(map(abs, rhs)), 1e-14)

    def test_disabled_and_zero_coefficient_have_no_conditions_or_time_step_limit(self):
        for enabled, coefficient in ((False, 0.073), (True, 0.0)):
            with self.subTest(enabled=enabled, coefficient=coefficient):
                lifecycle = self._case(lambda x, y: y - 0.14, 8, enabled, coefficient)
                coupling = lifecycle.root.GetSubModelPart(lifecycle._names[0])
                self.assertFalse(coupling.HasSubModelPart("CapillaryInterface"))
                self.assertEqual(lifecycle.surface_tension_time_step, math.inf)

    def test_detached_drop_balances_laplace_pressure(self):
        radius = 0.25
        lifecycle = self._case(lambda x, y: math.hypot(x - 0.503, y - 0.595) - radius, 32)
        altitude = 1.0 / (32 * math.sqrt(2.0))
        capillary_limit = 0.5 * math.sqrt(1000.0 * altitude**3 / (4.0 * math.pi * 0.073))
        self.assertAlmostEqual(lifecycle.surface_tension_time_step, capillary_limit)
        stepper = TwoFluidInterfaceTimeCoupling(lifecycle, "convection_predictor")
        solver = KM.SkylineLUFactorizationSolver()
        settings = KM.Parameters('''{"relative_tolerance": 1e-8, "absolute_tolerance": 1e-10,
            "maximum_iterations": 50, "maximum_free_dof_residual": 1e-9, "echo_level": 0}''')
        for step in (1, 2):
            residual, _ = stepper.advance(step * lifecycle.dt, solver, settings)
            self.assertLess(residual, 1e-9)
        pressures = [node.GetSolutionStepValue(KM.PRESSURE) for node in lifecycle.computing.Nodes
                     if math.hypot(node.X - 0.503, node.Y - 0.595) < 0.15]
        expected = 0.073 / radius
        self.assertAlmostEqual(sum(pressures) / len(pressures), expected, delta=0.05 * expected)
        reference_speed = math.sqrt(0.073 / (1000.0 * radius))
        self.assertLess(max(math.hypot(*list(node.GetSolutionStepValue(KM.VELOCITY))[:2])
                            for node in lifecycle.computing.Nodes), 0.05 * reference_speed)
