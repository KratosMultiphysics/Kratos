import types

import KratosMultiphysics as KM
import KratosMultiphysics.FluidDynamicsApplication as CFD
import KratosMultiphysics.KratosUnittest as KratosUnittest
from KratosMultiphysics.FluidDynamicsApplication.two_fluid_level_set_geometry import create_transport_mesh
from KratosMultiphysics.FluidDynamicsApplication.two_fluid_moving_gap_lifecycle import TwoFluidMovingGapLifecycle
from KratosMultiphysics.FluidDynamicsApplication.two_fluid_phase_history import PhaseHistory, transfer_phase_histories


def make_lifecycle(fluid_model="one_phase", height=0.62, pressure_pin=False, mass_source=False,
                   fluid_element="qsvms", mass_source_strategy="instantaneous",
                   mass_source_relaxation_time=0.05, gap_basis_regularization_settings=None,
                   regularize_gap_transport_velocity=False, contour_mode="general"):
    model = KM.Model()
    root = model.CreateModelPart("Fluid")
    for variable in (KM.VELOCITY, KM.MESH_VELOCITY, KM.ACCELERATION, KM.PRESSURE,
                     KM.BODY_FORCE, KM.ADVPROJ, KM.DIVPROJ, KM.NODAL_AREA):
        root.AddNodalSolutionStepVariable(variable)
    root.SetBufferSize(3)
    info = root.ProcessInfo
    info[KM.DOMAIN_SIZE] = 2
    info[KM.TIME] = 0.0
    info[KM.DELTA_TIME] = 0.1
    info[KM.DYNAMIC_TAU] = 1.0
    info[KM.OSS_SWITCH] = 0
    n = 4
    patches = []
    for phase in range(2):
        part = root.CreateSubModelPart(("Water", "Air")[phase])
        properties = root.CreateNewProperties(phase + 1)
        properties[KM.DENSITY] = (2.0, 0.1)[phase]
        properties[KM.DYNAMIC_VISCOSITY] = 1.0
        properties[KM.CONSTITUTIVE_LAW] = CFD.Newtonian2DLaw()
        offset = phase * (n + 1) ** 2
        for j in range(n + 1):
            for i in range(n + 1):
                node = part.CreateNewNode(offset + j * (n + 1) + i + 1, i / n, j / n, 0.0)
                for variable in (KM.VELOCITY_X, KM.VELOCITY_Y, KM.PRESSURE):
                    node.AddDof(variable)
                if i in (0, n):
                    node.Fix(KM.VELOCITY_X)
                if j == 0:
                    node.Fix(KM.VELOCITY_Y)
                for step in range(3):
                    node.SetSolutionStepValue(KM.BODY_FORCE, step, [0.0, -9.81, 0.0])
                    node.SetSolutionStepValue(KM.PRESSURE, step, 2.0 * 9.81 * (height - node.Y))
        for j in range(n):
            for i in range(n):
                a = offset + j * (n + 1) + i + 1
                name = "TimeIntegratedQSVMS2D4N"
                part.CreateNewElement(name, phase * n * n + j * n + i + 1,
                                      [a, a + 1, a + n + 2, a + n + 1], properties)
        patches.append(part)
    if pressure_pin:
        # This node belongs to the active water patch.
        patches[0].GetNode(1).Fix(KM.PRESSURE)
    if fluid_model in ("two_phase", "default"):
        patches[1].GetNode(2 * (n + 1) ** 2).Fix(KM.PRESSURE)
    coupling = root.CreateNewProperties(10)
    coupling[KM.PENALTY_COEFFICIENT] = 40.0
    transport_part = create_transport_mesh(model, "LevelSet", (0.0, 0.0), (1.0, 1.0), (n, n))
    transport_part.ProcessInfo[KM.TIME] = 0.0
    for node in transport_part.Nodes:
        for step in range(3):
            node.SetSolutionStepValue(KM.DISTANCE, step, node.Y - height)
    transport = types.SimpleNamespace(part=transport_part, contour_mode=contour_mode)
    options = {"mass_source": mass_source, "fluid_element": fluid_element,
               "mass_source_strategy": mass_source_strategy,
               "mass_source_relaxation_time": mass_source_relaxation_time,
               "gap_basis_regularization_settings": gap_basis_regularization_settings,
               "regularize_gap_transport_velocity": regularize_gap_transport_velocity}
    if fluid_model != "default":
        options["fluid_model"] = fluid_model
    lifecycle = TwoFluidMovingGapLifecycle(model, *patches, transport, 0.1, 10, **options)
    return lifecycle


def assemble_residual(part):
    residual = {node.Id: [0.0, 0.0, 0.0] for node in part.Nodes}
    for entity in (*part.Elements, *part.Conditions):
        entity.Initialize(part.ProcessInfo)
        lhs, rhs = KM.Matrix(), KM.Vector()
        entity.CalculateLocalSystem(lhs, rhs, part.ProcessInfo)
        for i, node in enumerate(entity.GetGeometry()):
            for d in range(3):
                residual[node.Id][d] += rhs[3 * i + d]
    return max(abs(residual[node.Id][d]) for node in part.Nodes
               for d, variable in enumerate((KM.VELOCITY_X, KM.VELOCITY_Y, KM.PRESSURE))
               if not node.IsFixed(variable))


class TestOnePhaseMovingGap(KratosUnittest.TestCase):
    def test_free_surface_flux_in_empty_destination_reuses_parent_nodes(self):
        from KratosMultiphysics.FluidDynamicsApplication.one_phase_gap_geometry import (
            add_free_surface_advective_flux)
        from KratosMultiphysics.FluidDynamicsApplication.standard_p1_harmonic_extension import (
            P1HistoryInterpolator)

        model = KM.Model()
        root = model.CreateModelPart("Fluid")
        root.AddNodalSolutionStepVariable(KM.VELOCITY)
        root.AddNodalSolutionStepVariable(KM.PRESSURE)
        water = root.CreateSubModelPart("Water")
        properties = root.CreateNewProperties(1)
        properties[KM.DENSITY] = 1000.0
        node_ids = [777, 778, 819, 818]
        for node_id, (x, y) in zip(node_ids, ((0., 0.), (.25, 0.), (.25, .25), (0., .25))):
            node = water.CreateNewNode(node_id, x, y, 0.)
            for variable in (KM.VELOCITY_X, KM.VELOCITY_Y, KM.PRESSURE):
                node.AddDof(variable)
        parent = water.CreateNewElement("Element2D4N", 1, node_ids, properties)
        coupling = root.CreateSubModelPart("Coupling")
        destination = coupling.CreateSubModelPart("PhysicalInterfaces")
        computing = root.CreateSubModelPart("Computing")
        computing.AddNodes(node_ids)
        level = create_transport_mesh(model, "LevelSet", (0., 0.), (1., 1.), (4, 4))
        for node in level.Nodes:
            node.SetSolutionStepValue(KM.VELOCITY, [1. + node.X, -2. + node.Y, 0.])
        self.assertEqual(destination.NumberOfNodes(), 0)
        self.assertEqual(coupling.NumberOfNodes(), 0)
        ids = add_free_surface_advective_flux(
            water, destination, [(parent.Id, (0., .125), (.25, .125))],
            P1HistoryInterpolator(level))
        computing.AddConditions(ids)

        self.assertEqual(len(ids), 1)
        self.assertTrue(root.HasCondition(ids[0]))
        self.assertTrue(coupling.HasCondition(ids[0]))
        self.assertTrue(computing.HasCondition(ids[0]))
        self.assertEqual({node.Id for node in destination.Nodes}, set(node_ids))
        self.assertEqual({node.Id for node in coupling.Nodes}, set(node_ids))
        self.assertEqual(root.NumberOfNodes(), 4)
        condition = destination.GetCondition(ids[0])
        self.assertEqual([node.Id for node in condition.GetGeometry()], node_ids)
        # The condition and its parent share the actual nodal solution values.
        water.GetNode(777).SetSolutionStepValue(KM.VELOCITY_X, 3.0)
        self.assertEqual(condition.GetGeometry()[0].GetSolutionStepValue(KM.VELOCITY_X), 3.0)
        rule = condition.GetValue(KM.SURROGATE_BOUNDARY_PROJECTION)
        velocity = condition.GetValue(CFD.SBM_BOUNDARY_VELOCITIES)
        self.assertAlmostEqual(sum(rule[g, 6] for g in range(3)), .25)
        for g in range(3):
            self.assertAlmostEqual(velocity[g, 0], 1. + rule[g, 0])
            self.assertAlmostEqual(velocity[g, 1], -2. + rule[g, 1])

    def test_full_domain_source_on_physical_bulk_and_cut_gap(self):
        from KratosMultiphysics.FluidDynamicsApplication.one_phase_gap_geometry import build_fixed_solid_geometry
        lifecycle = make_lifecycle(height=.6875, mass_source=True)
        lifecycle._remove_generated()
        lifecycle.computing, lifecycle.phases, _, lifecycle._general_overlay, lifecycle._general_ownership = (
            build_fixed_solid_geometry(lifecycle.water, lifecycle.transport.part, [], [[(0., .6875), (1., .6875)]],
                                       lifecycle.root.GetProperties()[10], lifecycle._names[0], lifecycle._names[2],
                                       1e-10, allow_partially_filled_parents=True))
        lifecycle._mass_source_diagnostics["mass_source_reference_water_area"] = .68
        cut_ids = set(lifecycle._general_ownership["parents"].values()) - lifecycle._general_ownership["bulk_cells"]
        self.assertTrue(cut_ids)
        lifecycle.mass_source_distribution = "full_domain"
        lifecycle._prepare_mass_source()
        full = lifecycle._pending_mass_source
        self.assertAlmostEqual(full["mass_source_support_area"], .6875)
        self.assertAlmostEqual(full["mass_source_integral"], (.68-.6875)/lifecycle.dt)
        self.assertTrue(all(e.GetValue(CFD.CONTINUITY_SOURCE) == full["mass_source_water_rate"]
                            for e in lifecycle.computing.Elements))
        self.assertTrue(all(lifecycle.water.GetElement(i).GetValue(CFD.CONTINUITY_SOURCE) == 0. for i in cut_ids))
        lifecycle.mass_source_distribution = "gap_only"
        lifecycle._prepare_mass_source()
        self.assertAlmostEqual(lifecycle._pending_mass_source["mass_source_integral"], full["mass_source_integral"])
        self.assertTrue(all(e.GetValue(CFD.CONTINUITY_SOURCE) == 0. for e in lifecycle.phases[0].Elements))
        lifecycle._mass_source_diagnostics["mass_source_reference_water_area"] = .6875
        for distribution in ("gap_only", "full_domain"):
            lifecycle.mass_source_distribution = distribution
            lifecycle._prepare_mass_source()
            self.assertAlmostEqual(lifecycle._pending_mass_source["mass_source_water_rate"], 0.)
            self.assertLess(assemble_residual(lifecycle.computing), 1e-8)

    def test_gap_basis_configuration_and_checkpoint(self):
        settings = {"enabled": True, "onset_distance_factor": 0.0, "decay_length_factor": 0.5}
        lifecycle = make_lifecycle(gap_basis_regularization_settings=settings)
        state = lifecycle.export_lifecycle_state()
        self.assertEqual(state["gap_basis_regularization_settings"]["decay_length_factor"], 0.5)
        coupling = lifecycle.root.GetSubModelPart(lifecycle._names[0])
        self.assertTrue(all(element.Has(CFD.GAP_BASIS_REGULARIZATION_SETTINGS) for element in coupling.Elements))
        self.assertTrue(all(not element.Has(CFD.GAP_BASIS_REGULARIZATION_SETTINGS)
                            for element in lifecycle.phases[0].Elements))
        restored = make_lifecycle(gap_basis_regularization_settings=settings)
        restored.restore_lifecycle_state(state)
        with self.assertRaisesRegex(ValueError, "checkpoint"):
            make_lifecycle().restore_lifecycle_state(state)
        for invalid in ({"enabled": True, "onset_distance_factor": -1.0},
                        {"enabled": True, "decay_length_factor": 0.0},
                        {"enabled": True, "strategy": "unknown"}):
            with self.assertRaises(ValueError):
                make_lifecycle(gap_basis_regularization_settings=invalid)
        with self.assertRaisesRegex(ValueError, "cannot both"):
            make_lifecycle(gap_basis_regularization_settings=settings, regularize_gap_transport_velocity=True)

    def test_gap_basis_zero_state_stokes_residual(self):
        lifecycle = make_lifecycle(gap_basis_regularization_settings={
            "enabled": True, "onset_distance_factor": 0.0, "decay_length_factor": 0.5})
        for node in lifecycle.root.Nodes:
            for slot in range(3):
                node.SetSolutionStepValue(KM.VELOCITY, slot, [0., 0., 0.])
                node.SetSolutionStepValue(KM.BODY_FORCE, slot, [0., 0., 0.])
                node.SetSolutionStepValue(KM.PRESSURE, slot, 0.)
        self.assertLess(assemble_residual(lifecycle.computing), 1e-10)

    def test_relaxed_configuration_and_restart(self):
        for strategy, timescale in (("unknown", 0.05), ("relaxed", 0.0),
                                    ("relaxed", float("nan")), ("relaxed", True)):
            with self.assertRaises(ValueError):
                make_lifecycle(mass_source_strategy=strategy, mass_source_relaxation_time=timescale)
        lifecycle = make_lifecycle(mass_source=True, mass_source_strategy="relaxed",
                                   mass_source_relaxation_time=0.2)
        lifecycle._prepare_mass_source()
        self.assertEqual(lifecycle._pending_mass_source["mass_source_water_integral"], 0.0)
        state = lifecycle.export_lifecycle_state()
        self.assertEqual(state["mass_source_strategy"], "relaxed")
        self.assertEqual(state["mass_source_relaxation_time"], 0.2)
        other = make_lifecycle(mass_source=True, mass_source_strategy="relaxed",
                               mass_source_relaxation_time=0.2)
        other.restore_lifecycle_state(state)
        self.assertEqual(other.mass_source_diagnostics["mass_source_cumulative_work"], 0.0)
        with self.assertRaisesRegex(ValueError, "checkpoint"):
            make_lifecycle(mass_source=True).restore_lifecycle_state(state)

    def test_step_based_relaxation_uses_current_dt_after_restore(self):
        settings = {"mass_source": True, "mass_source_strategy": "relaxed",
                    "mass_source_relaxation_time": "10xtime-step"}
        lifecycle = make_lifecycle(**settings)
        state = lifecycle.export_lifecycle_state()
        self.assertEqual(state["mass_source_relaxation_time"], "10xtime-step")
        restored = make_lifecycle(**settings)
        restored.restore_lifecycle_state(state)
        for dt in (0.0005, 0.00025):
            restored.dt = dt
            restored._prepare_mass_source()
            self.assertAlmostEqual(restored._pending_mass_source["mass_source_correction_time"], 10 * dt)

    def test_source_power_includes_both_phase_gaps(self):
        lifecycle = make_lifecycle("two_phase", mass_source=True, mass_source_strategy="relaxed")
        gap = lifecycle.root.GetSubModelPart("TwoFluidGapCoupling").GetSubModelPart("GapVolumes")
        expected = 0.0
        for element in gap.Elements:
            source = 0.4 if element.Properties.Id == 1 else -0.2
            element.SetValue(CFD.CONTINUITY_SOURCE, source)
            lhs, with_source, without_source = KM.Matrix(), KM.Vector(), KM.Vector()
            element.Initialize(lifecycle.computing.ProcessInfo)
            element.CalculateLocalSystem(lhs, with_source, lifecycle.computing.ProcessInfo)
            element.SetValue(CFD.CONTINUITY_SOURCE, 0.0)
            element.CalculateLocalSystem(lhs, without_source, lifecycle.computing.ProcessInfo)
            element.SetValue(CFD.CONTINUITY_SOURCE, source)
            for i, node in enumerate(element.GetGeometry()):
                velocity = node.GetSolutionStepValue(KM.VELOCITY)
                expected += sum(velocity[d] * (with_source[3*i+d] - without_source[3*i+d]) for d in range(2))
                expected += node.GetSolutionStepValue(KM.PRESSURE) * (with_source[3*i+2] - without_source[3*i+2])
        self.assertAlmostEqual(lifecycle._source_power(), expected)
        self.assertNotEqual(expected, 0.0)

    def test_fixed_geometry_predictor_preserves_accepted_state(self):
        accepted = make_lifecycle(mass_source=True)
        predictor = make_lifecycle(mass_source=True)
        state = accepted.export_lifecycle_state()
        geometry = {element.Id for element in accepted.computing.Elements}
        distances = [node.GetSolutionStepValue(KM.DISTANCE) for node in accepted.transport.part.Nodes]
        predictor.prepare_fixed_geometry_predictor(0.1)
        self.assertEqual({element.Id for element in predictor.computing.Elements}, geometry)
        self.assertEqual(predictor.transport.part.ProcessInfo[KM.TIME], 0.0)
        self.assertEqual(accepted.export_lifecycle_state(), state)
        self.assertEqual([node.GetSolutionStepValue(KM.DISTANCE) for node in accepted.transport.part.Nodes], distances)
        self.assertEqual(predictor._pending_mass_source["mass_source_water_rate"], 0.0)
        self.assertEqual(list(predictor.root.ProcessInfo[KM.BDF_COEFFICIENTS]), [10.0, -10.0, 0.0])

    def test_transport_uses_only_water_history(self):
        lifecycle = make_lifecycle()
        for node in lifecycle.water.Nodes:
            node.SetSolutionStepValue(KM.VELOCITY, [1.0, 2.0, 0.0])
        for node in lifecycle.air.Nodes:
            node.SetSolutionStepValue(KM.VELOCITY, [50.0, 60.0, 0.0])
        lifecycle._capture(0.0)
        self.assertIsNone(lifecycle.histories[1].slots[0])
        sampler = lifecycle.make_level_set_velocity_sampler()
        for node in lifecycle.transport.part.Nodes:
            phase = int(node.GetSolutionStepValue(KM.DISTANCE) > 0.0)
            self.assertVectorAlmostEqual(sampler(node.X, node.Y, phase), [1.0, 2.0])
        self.assertVectorAlmostEqual(next(iter(lifecycle.air.Nodes)).GetSolutionStepValue(KM.VELOCITY),
                                     [50.0, 60.0, 0.0])

    def test_water_geometry_and_natural_surface(self):
        lifecycle = make_lifecycle()
        coupling = lifecycle.root.GetSubModelPart("TwoFluidGapCoupling")
        water = {node.Id for node in lifecycle.water.Nodes}
        air = {node.Id for node in lifecycle.air.Nodes}
        self.assertGreater(lifecycle.phases[0].NumberOfElements(), 0)
        self.assertGreater(coupling.GetSubModelPart("GapVolumes").NumberOfElements(), 0)
        self.assertGreater(coupling.GetSubModelPart("GapInterfaces").NumberOfConditions(), 0)
        self.assertEqual(coupling.GetSubModelPart("PhysicalInterfaces").NumberOfConditions(), 0)
        self.assertTrue({node.Id for node in lifecycle.computing.Nodes} <= water)
        self.assertFalse({node.Id for node in lifecycle.computing.Nodes} & air)
        self.assertEqual(sum(node.IsFixed(KM.PRESSURE) for node in lifecycle.computing.Nodes), 0)
        self.assertEqual(lifecycle.computing.NumberOfConditions(),
                         coupling.GetSubModelPart("GapInterfaces").NumberOfConditions())
        for element in coupling.GetSubModelPart("GapVolumes").Elements:
            self.assertEqual(element.Properties.Id, 1)
        for node in lifecycle.computing.Nodes:
            node.SetSolutionStepValue(KM.BODY_FORCE, [0.0, 0.0, 0.0])
            node.SetSolutionStepValue(KM.PRESSURE, 0.0)
        self.assertLess(assemble_residual(lifecycle.computing), 1e-10)

    def test_hydrostatic_equilibrium(self):
        lifecycle = make_lifecycle()
        self.assertLess(assemble_residual(lifecycle.computing), 1e-8)
        solver = KM.ResidualBasedLinearStrategy(
            lifecycle.computing, KM.ResidualBasedIncrementalUpdateStaticScheme(),
            KM.ResidualBasedBlockBuilderAndSolver(KM.SkylineLUFactorizationSolver()),
            False, False, False, False)
        solver.SetEchoLevel(0)
        try:
            solver.Initialize()
            solver.Check()
            solver.Solve()
            for node in lifecycle.computing.Nodes:
                self.assertAlmostEqual(node.GetSolutionStepValue(KM.PRESSURE), 2.0 * 9.81 * (0.62 - node.Y),
                                       delta=1e-7)
                self.assertLess(abs(node.GetSolutionStepValue(KM.VELOCITY)[0]), 1e-8)
                self.assertLess(abs(node.GetSolutionStepValue(KM.VELOCITY)[1]), 1e-8)
            self.assertLess(assemble_residual(lifecycle.computing), 1e-8)
        finally:
            solver.Clear()

    def test_fixed_overlay_cut_parent_hydrostatic_residual(self):
        from KratosMultiphysics.FluidDynamicsApplication.one_phase_gap_geometry import build_fixed_solid_geometry
        height = 0.6875  # Three quarters of the top cut cell is water.
        for enabled in (False, True):
            lifecycle = make_lifecycle(height=height)
            lifecycle._remove_generated()
            computing, _, _, overlay, ownership = build_fixed_solid_geometry(
                lifecycle.water, lifecycle.transport.part, [], [[(0., height), (1., height)]],
                lifecycle.root.GetProperties()[10], "CutTestCoupling", "CutTestComputing", 1e-10,
                allow_partially_filled_parents=enabled)
            cut_parents = set(ownership["parents"].values()) - ownership["bulk_cells"]
            self.assertEqual(bool(cut_parents), enabled)
            self.assertAlmostEqual(overlay["water_area"], height, places=12)
            self.assertLess(assemble_residual(computing), 1e-8)

    def test_slip_wall_can_reuse_a_better_supported_parent(self):
        from KratosMultiphysics.FluidDynamicsApplication.one_phase_gap_geometry import build_fixed_solid_geometry
        from KratosMultiphysics.FluidDynamicsApplication.two_fluid_level_set_geometry import (
            extract_fixed_solid_contour_components)

        tolerance = 1e-10
        for wall, expected_parent in (("slip", 3), ("no_slip", 2)):
            with self.subTest(wall=wall):
                lifecycle = make_lifecycle()
                lifecycle._remove_generated()
                level = lifecycle.transport.part
                for node in level.Nodes:
                    node.SetSolutionStepValue(KM.DISTANCE, node.Y - 0.7 * (node.X - 0.32))
                if wall == "no_slip":
                    for node in lifecycle.water.Nodes:
                        if node.Y == 0.0:
                            node.Fix(KM.VELOCITY_X)
                contour = extract_fixed_solid_contour_components(level, [], tolerance)
                raw_overlay = CFD.BuildFixedSolidPhaseOverlay(
                    lifecycle.water, level, [], tolerance, False, False)
                computing, _, coupling, overlay, ownership = build_fixed_solid_geometry(
                    lifecycle.water, level, [], contour, lifecycle.root.GetProperties()[10],
                    "WallCoupling", "WallComputing", tolerance, fluid_body_fitted=True,
                    tank_wall_conditions=("open", "open", wall, "open"),
                    allow_partially_filled_parents=True, minimum_parent_water_fraction=0.5,
                    adaptive_parent_eligibility=True, physical_overlay=raw_overlay)

                # The wetted tip starts in cell 2. Both candidate parents
                # lie on the bottom wall, so the normal trace stays fitted.
                parents = {ownership["parents"][i] for i, (cell, _) in enumerate(ownership["pieces"])
                           if cell == 2}
                self.assertEqual(parents, {expected_parent})
                self.assertEqual(computing.HasNode(7), wall == "no_slip")
                self.assertEqual(coupling.GetSubModelPart("SolidBoundary").NumberOfConditions(), 0)
                self.assertAlmostEqual(overlay["water_area"], 0.7 * (1.0 - 0.32)**2 / 2.0, places=12)

    def test_fixed_geometry_reuses_current_physical_overlay(self):
        from unittest import mock
        import KratosMultiphysics.FluidDynamicsApplication as CFD
        from KratosMultiphysics.FluidDynamicsApplication.one_phase_gap_geometry import build_fixed_solid_geometry
        lifecycle = make_lifecycle(height=.6875)
        lifecycle._remove_generated()
        raw = CFD.BuildFixedSolidPhaseOverlay(lifecycle.water, lifecycle.transport.part, [], 1e-10, False, False)
        with mock.patch.object(CFD, "BuildFixedSolidPhaseOverlay", side_effect=AssertionError("unexpected overlay rebuild")):
            computing, _, _, overlay, ownership = build_fixed_solid_geometry(
                lifecycle.water, lifecycle.transport.part, [], [[(0., .6875), (1., .6875)]],
                lifecycle.root.GetProperties()[10], "ReuseCoupling", "ReuseComputing", 1e-10,
                allow_partially_filled_parents=True, physical_overlay=raw)
        self.assertAlmostEqual(overlay["water_area"], .6875, places=12)
        self.assertEqual(overlay["physical_overlay"], raw)
        self.assertTrue(ownership["parents"])
        self.assertLess(assemble_residual(computing), 1e-8)

    def test_fixed_overlay_inclined_zero_state(self):
        from KratosMultiphysics.FluidDynamicsApplication.one_phase_gap_geometry import build_fixed_solid_geometry
        for enabled in (False, True):
            lifecycle = make_lifecycle()
            lifecycle._remove_generated()
            for node in lifecycle.transport.part.Nodes:
                node.SetSolutionStepValue(KM.DISTANCE, node.Y-0.64-0.1*node.X)
            for node in lifecycle.water.Nodes:
                for slot in range(3):
                    node.SetSolutionStepValue(KM.VELOCITY, slot, [0., 0., 0.])
                    node.SetSolutionStepValue(KM.BODY_FORCE, slot, [0., 0., 0.])
                    node.SetSolutionStepValue(KM.PRESSURE, slot, 0.)
            computing, _, _, overlay, ownership = build_fixed_solid_geometry(
                lifecycle.water, lifecycle.transport.part, [], [[(0., .64), (1., .74)]],
                lifecycle.root.GetProperties()[10], "CutTestCoupling", "CutTestComputing", 1e-10,
                allow_partially_filled_parents=enabled)
            self.assertAlmostEqual(overlay["water_area"], .69, places=12)
            if enabled:
                self.assertTrue(set(ownership["parents"].values()) - ownership["bulk_cells"])
            self.assertLess(assemble_residual(computing), 1e-10)

    def test_hydrostatic_zero_feedback(self):
        lifecycle = make_lifecycle(mass_source=True)
        lifecycle._prepare_mass_source()
        self.assertEqual(lifecycle._pending_mass_source["mass_source_water_rate"], 0.0)
        self.assertLess(assemble_residual(lifecycle.computing), 1e-8)

    def test_bdf2_history_activation_and_deactivation(self):
        lifecycle = make_lifecycle()
        history = PhaseHistory("water")
        polygon = ((0., 0.), (1., 0.), (1., 0.5), (0., 0.5))
        for slot, step in ((1, 1), (2, 2)):
            parent = tuple((i + 1, x, y, (x + step, y - step, 0.0))
                           for i, (x, y) in enumerate(((0., 0.), (1., 0.), (1., 1.), (0., 1.))))
            history.slots[slot] = (1.0 - slot * 0.1, [(polygon, parent, "gap")])
        for level_node in lifecycle.transport.part.Nodes:
            level_node.SetSolutionStepValue(KM.DISTANCE, level_node.Y - 0.38)
        lifecycle._build_geometry([(0.0, 0.38), (1.0, 0.38)])
        low_nodes = {node.Id for node in lifecycle.phases[0].Nodes}
        for level_node in lifecycle.transport.part.Nodes:
            level_node.SetSolutionStepValue(KM.DISTANCE, level_node.Y - 0.62)
        lifecycle._build_geometry([(0.0, 0.62), (1.0, 0.62)])
        high_nodes = {node.Id for node in lifecycle.phases[0].Nodes}
        self.assertTrue(high_nodes - low_nodes)
        node = lifecycle.water.GetNode(min(high_nodes - low_nodes))
        transfer_phase_histories(history, [node], 1.0, 0.1, (1, 2), [set(), set(), set()])
        for slot in (1, 2):
            self.assertVectorAlmostEqual(node.GetSolutionStepValue(KM.VELOCITY, slot),
                                         [node.X + slot, node.Y - slot, 0.0])
        for level_node in lifecycle.transport.part.Nodes:
            level_node.SetSolutionStepValue(KM.DISTANCE, level_node.Y - 0.38)
        lifecycle._build_geometry([(0.0, 0.38), (1.0, 0.38)])
        self.assertNotIn(node.Id, {item.Id for item in lifecycle.phases[0].Nodes})
        # Deactivated nodes are not targets; reactivation with valid histories preserves them.
        transfer_phase_histories(history, [], 1.0, 0.1, (1, 2), [set(), set(), set()])
        transfer_phase_histories(history, [node], 1.0, 0.1, (1, 2),
                                 [set(), {node.Id}, {node.Id}])
        self.assertAlmostEqual(node.GetSolutionStepValue(KM.VELOCITY, 2)[0], node.X + 2)

    def test_checkpoint_constraints_and_two_phase_default(self):
        with self.assertRaisesRegex(ValueError, "no fixed pressure"):
            make_lifecycle(pressure_pin=True)
        one = make_lifecycle()
        self.assertEqual(one.level_set_velocity_strategy, "water_normal_extension")
        state = one.export_lifecycle_state()
        one.restore_lifecycle_state(state)
        self.assertIsNone(state["harmonic_extension_layers"])
        old_state = dict(state)
        old_state.pop("harmonic_extension_layers")
        one.restore_lifecycle_state(old_state)
        wrong_layers = dict(state)
        wrong_layers["harmonic_extension_layers"] = 5
        with self.assertRaisesRegex(ValueError, "checkpoint"):
            one.restore_lifecycle_state(wrong_layers)
        state["fluid_model"] = "two_phase"
        with self.assertRaisesRegex(ValueError, "checkpoint"):
            one.restore_lifecycle_state(state)
        two = make_lifecycle("default")
        self.assertEqual(two.fluid_model, "two_phase")
        self.assertEqual(two.level_set_velocity_strategy, "phase_specific")
        self.assertGreater(two.root.GetSubModelPart("TwoFluidGapCoupling").GetSubModelPart(
            "PhysicalInterfaces").NumberOfConditions(), 0)
        self.assertTrue({node.Id for node in two.computing.Nodes} & {node.Id for node in two.air.Nodes})
        old_state = two.export_lifecycle_state()
        del old_state["fluid_model"]
        two.restore_lifecycle_state(old_state)


if __name__ == "__main__":
    KratosUnittest.main()
