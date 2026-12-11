"""Full-domain one-phase general-contour lifecycle integration checks."""
import math
from unittest import mock
import KratosMultiphysics as KM
import KratosMultiphysics.KratosUnittest as KratosUnittest
from KratosMultiphysics.FluidDynamicsApplication.two_fluid_level_set_transport import TwoFluidLevelSetTransport
from KratosMultiphysics.FluidDynamicsApplication.two_fluid_level_set_geometry import _distance_to_chain
from KratosMultiphysics.FluidDynamicsApplication.two_fluid_interface_time_coupling import (
    PredictorContext, TwoFluidInterfaceTimeCoupling)
from KratosMultiphysics.FluidDynamicsApplication.one_phase_moving_gap_lifecycle import OnePhaseMovingGapLifecycle
from test_convection_predictor import predictor_settings
from test_one_phase_moving_gap import make_lifecycle, assemble_residual


def make_general_lifecycle(gap_basis_regularization_settings=None):
    lifecycle = make_lifecycle(gap_basis_regularization_settings=gap_basis_regularization_settings,
                               contour_mode="general")
    transport = TwoFluidLevelSetTransport(lifecycle.model, "GeneralLevelSet", (0., 0.), (1., 1.),
                                         (8, 8), KM.SkylineLUFactorizationSolver(), contour_mode="general")
    contour = transport.initialize(lambda x, y: y-0.62)
    lifecycle.transport = transport
    lifecycle.contour_mode = "general"
    lifecycle._build_geometry(contour)
    lifecycle._capture(0.)
    lifecycle._valid_velocity_history[0][0] = {node.Id for node in lifecycle.phases[0].Nodes}
    return lifecycle


def make_general_two_phase_lifecycle(mass_source=False):
    lifecycle = make_lifecycle(fluid_model="two_phase", mass_source=mass_source, contour_mode="general")
    for node in lifecycle.root.Nodes:
        for slot in range(3):
            node.SetSolutionStepValue(KM.BODY_FORCE, slot, [0., 0., 0.])
            node.SetSolutionStepValue(KM.PRESSURE, slot, 0.)
    transport = TwoFluidLevelSetTransport(lifecycle.model, "GeneralTwoPhase", (0., 0.), (1., 1.),
                                         (8, 8), KM.SkylineLUFactorizationSolver(), contour_mode="general")
    contour = transport.initialize(lambda x, y: y-0.62)
    lifecycle.transport = transport
    lifecycle.contour_mode = "general"
    lifecycle._build_geometry(contour)
    lifecycle._capture(0.)
    for phase, valid in zip(lifecycle.phases, lifecycle._valid_velocity_history):
        valid[0] = {node.Id for node in phase.Nodes}
    return lifecycle


class TestGeneralContourLifecycle(KratosUnittest.TestCase):
    def test_cleanup_mass_target_checkpoint(self):
        lifecycle = make_lifecycle(mass_source=True)
        lifecycle.compensate_cleanup_mass_loss = False
        lifecycle._mass_source_diagnostics["mass_source_reference_water_area"] -= .001
        lifecycle._mass_source_diagnostics["cumulative_water_removed"] = .001
        state = lifecycle.export_lifecycle_state()
        restored = make_lifecycle(mass_source=True)
        restored.compensate_cleanup_mass_loss = False
        restored.restore_lifecycle_state(state)
        self.assertAlmostEqual(restored.mass_source_diagnostics["mass_source_reference_water_area"],
                               lifecycle.mass_source_diagnostics["mass_source_reference_water_area"])
        self.assertAlmostEqual(restored.mass_source_diagnostics["cumulative_water_removed"], .001)
        incompatible = make_lifecycle(mass_source=True)
        with self.assertRaisesRegex(ValueError, "checkpoint"):
            incompatible.restore_lifecycle_state(state)

    def test_isolated_water_cleanup_checkpoint_compatibility(self):
        lifecycle = make_lifecycle(contour_mode="general")
        lifecycle.transport.remove_small_isolated_water = True
        state = lifecycle.export_lifecycle_state()
        self.assertTrue(state["remove_small_isolated_water"])
        restored = make_lifecycle(contour_mode="general")
        restored.transport.remove_small_isolated_water = True
        restored.restore_lifecycle_state(state)
        incompatible = make_lifecycle(contour_mode="general")
        with self.assertRaisesRegex(ValueError, "checkpoint"):
            incompatible.restore_lifecycle_state(state)

    def test_wall_cleanup_checkpoint_configuration(self):
        lifecycle = make_lifecycle(contour_mode="general")
        lifecycle.transport.remove_small_isolated_water = True
        lifecycle.transport.remove_small_wall_attached_water = True
        state = lifecycle.export_lifecycle_state()
        restored = make_lifecycle(contour_mode="general")
        restored.transport.remove_small_isolated_water = True
        restored.transport.remove_small_wall_attached_water = True
        restored.restore_lifecycle_state(state)
        incompatible = make_lifecycle(contour_mode="general")
        incompatible.transport.remove_small_isolated_water = True
        incompatible.transport.remove_small_wall_attached_water = True
        incompatible.minimum_parent_water_fraction = .2
        with self.assertRaisesRegex(ValueError, "checkpoint"):
            incompatible.restore_lifecycle_state(state)

    def test_adaptive_parent_checkpoint_configuration(self):
        lifecycle = make_lifecycle(contour_mode="general")
        lifecycle.adaptive_parent_eligibility = True
        state = lifecycle.export_lifecycle_state()
        restored = make_lifecycle(contour_mode="general")
        with self.assertRaisesRegex(ValueError, "checkpoint"):
            restored.restore_lifecycle_state(state)

    def make_one_phase_without_air(self, **settings):
        previous = make_lifecycle(contour_mode="general")
        previous._remove_generated()
        previous.root.RemoveSubModelPart("Air")
        transport = TwoFluidLevelSetTransport(previous.model, "OnePhaseLevelSet", (0., 0.), (1., 1.),
                                              (8, 8), KM.SkylineLUFactorizationSolver(), contour_mode="general")
        transport.initialize(lambda x, y: y - 0.62)
        self.addCleanup(transport.close)
        lifecycle = OnePhaseMovingGapLifecycle(previous.model, previous.water, transport, 0.1, 10, **settings)
        self.assertFalse(previous.root.HasSubModelPart("Air"))
        return lifecycle

    def test_one_phase_lifecycle_without_air_patch(self):
        lifecycle = self.make_one_phase_without_air(mass_source=True)
        self.assertIsNone(lifecycle.air)
        self.assertIsNone(lifecycle.phases[1])
        self.assertEqual(len(lifecycle._accepted_contour), 1)
        self.assertAlmostEqual(lifecycle._general_overlay["water_area"], 0.62)
        lifecycle.prepare_solution_step(0.1)
        residual = lifecycle.solve_solution_step(KM.SkylineLUFactorizationSolver(), predictor_settings())
        self.assertLess(residual, 1e-7)

    def test_basic_and_detailed_transport_diagnostics_preserve_solution(self):
        cases = []
        for level in ("basic", "detailed"):
            lifecycle = self.make_one_phase_without_air(
                mass_source=True, transport_diagnostics={"densities": (1000., 1.),
                                                         "gravity": 9.81, "level": level})
            lifecycle.prepare_solution_step(0.1)
            residual = lifecycle.solve_solution_step(KM.SkylineLUFactorizationSolver(), predictor_settings())
            self.assertLess(residual, 1e-7)
            cases.append(lifecycle)
        basic, detailed = cases
        self.assertEqual(basic.transport_diagnostics["level"], "basic")
        self.assertNotIn("stages", basic.transport_diagnostics)
        self.assertIn("after_advection", detailed.transport_diagnostics["stages"])
        for first, second in zip(basic.transport.part.Nodes, detailed.transport.part.Nodes):
            self.assertAlmostEqual(first.GetSolutionStepValue(KM.DISTANCE),
                                   second.GetSolutionStepValue(KM.DISTANCE), places=12)
        for first, second in zip(basic.computing.Nodes, detailed.computing.Nodes):
            self.assertVectorAlmostEqual(first.GetSolutionStepValue(KM.VELOCITY),
                                         second.GetSolutionStepValue(KM.VELOCITY))
            self.assertAlmostEqual(first.GetSolutionStepValue(KM.PRESSURE),
                                   second.GetSolutionStepValue(KM.PRESSURE))
        self.assertEqual(basic.stage_timings["geometry_reconstruction"]["calls"], 1)
        self.assertGreater(basic.stage_timings["qsvms_assembly"]["calls"], 0)

    def test_one_phase_without_air_with_convection_predictor(self):
        lifecycle = self.make_one_phase_without_air(mass_source=True,
                                                    level_set_velocity_strategy="water_harmonic_extension")
        stepper = TwoFluidInterfaceTimeCoupling(lifecycle, "convection_predictor")
        residual, _ = stepper.advance(0.1, KM.SkylineLUFactorizationSolver(), predictor_settings())
        self.assertLess(residual, 1e-7)
        self.assertEqual(stepper.diagnostics["convection_solves"], 1)

    def test_one_phase_without_air_matches_legacy_assembly(self):
        legacy = make_general_lifecycle()
        self.addCleanup(legacy.transport.close)
        one_phase = self.make_one_phase_without_air()
        legacy_elements = {element.Id: element for element in legacy.computing.Elements}
        one_phase_elements = {element.Id: element for element in one_phase.computing.Elements}
        self.assertEqual(legacy_elements.keys(), one_phase_elements.keys())
        for element_id, legacy_element in legacy_elements.items():
            element = one_phase_elements[element_id]
            legacy_element.Initialize(legacy.root.ProcessInfo)
            element.Initialize(one_phase.root.ProcessInfo)
            legacy_lhs, legacy_rhs = KM.Matrix(), KM.Vector()
            lhs, rhs = KM.Matrix(), KM.Vector()
            legacy_element.CalculateLocalSystem(legacy_lhs, legacy_rhs, legacy.root.ProcessInfo)
            element.CalculateLocalSystem(lhs, rhs, one_phase.root.ProcessInfo)
            self.assertMatrixAlmostEqual(lhs, legacy_lhs)
            self.assertVectorAlmostEqual(rhs, legacy_rhs)
        legacy_conditions = {condition.Id: condition for condition in legacy.computing.Conditions}
        one_phase_conditions = {condition.Id: condition for condition in one_phase.computing.Conditions}
        self.assertEqual(legacy_conditions.keys(), one_phase_conditions.keys())
        for condition_id, legacy_condition in legacy_conditions.items():
            condition = one_phase_conditions[condition_id]
            legacy_condition.Initialize(legacy.root.ProcessInfo)
            condition.Initialize(one_phase.root.ProcessInfo)
            legacy_lhs, legacy_rhs = KM.Matrix(), KM.Vector()
            lhs, rhs = KM.Matrix(), KM.Vector()
            legacy_condition.CalculateLocalSystem(legacy_lhs, legacy_rhs, legacy.root.ProcessInfo)
            condition.CalculateLocalSystem(lhs, rhs, one_phase.root.ProcessInfo)
            self.assertMatrixAlmostEqual(lhs, legacy_lhs)
            self.assertVectorAlmostEqual(rhs, legacy_rhs)

    def test_wall_air_pocket_rebuild_and_transport(self):
        lifecycle = make_general_lifecycle()
        self.addCleanup(lifecycle.transport.close)
        for node in lifecycle.root.Nodes:
            for slot in range(3):
                node.SetSolutionStepValue(KM.VELOCITY, slot, [0., 0., 0.])
                node.SetSolutionStepValue(KM.BODY_FORCE, slot, [0., 0., 0.])
                node.SetSolutionStepValue(KM.PRESSURE, slot, 0.)
        for node in lifecycle.transport.part.Nodes:
            value = max(node.Y - 0.62, 0.09 - math.hypot(node.X, node.Y - 0.35))
            for slot in range(3):
                node.SetSolutionStepValue(KM.DISTANCE, slot, value)
        contour = lifecycle.transport.extract_contour()
        self.assertEqual(len(contour), 2)
        lifecycle._build_geometry(contour)
        lifecycle._capture(0.)
        lifecycle._valid_velocity_history[0][0] = {node.Id for node in lifecycle.phases[0].Nodes}
        from KratosMultiphysics.FluidDynamicsApplication.general_level_set_overlay import water_physical_segments
        physical = water_physical_segments(contour, lifecycle._general_ownership, lifecycle.tolerance)
        physical_length = sum(math.dist(a, b) for _, a, b in physical)
        sampler = lifecycle.make_level_set_velocity_sampler()
        diagnostics = sampler.diagnostics(lifecycle.transport.part, lifecycle.tolerance)
        expected = sum(math.dist(a, b) for chain in contour for a, b in zip(chain, chain[1:]))
        self.assertAlmostEqual(physical_length, expected)
        self.assertAlmostEqual(diagnostics["interface_length"], expected)
        lifecycle.prepare_solution_step(0.1)
        self.assertEqual(len(lifecycle._accepted_contour), 2)
        residual = lifecycle.solve_solution_step(KM.SkylineLUFactorizationSolver(), predictor_settings())
        self.assertLess(residual, 1e-7)

    def test_disconnected_water_without_parent_uses_fallback(self):
        lifecycle = make_general_lifecycle()
        self.addCleanup(lifecycle.transport.close)
        for node in lifecycle.transport.part.Nodes:
            value = min(node.Y - 0.40, math.hypot(node.X - 0.5, node.Y - 0.8) - 0.09)
            node.SetSolutionStepValue(KM.DISTANCE, value)
        contour = lifecycle.transport.extract_contour()
        self.assertEqual(len(contour), 2)
        lifecycle._build_geometry(contour)
        self.assertGreater(lifecycle.computing.GetSubModelPart("GapVolumes").NumberOfElements(), 0)

    def test_wall_pocket_harmonic_extension(self):
        lifecycle = make_general_lifecycle()
        self.addCleanup(lifecycle.transport.close)
        for node in lifecycle.root.Nodes:
            for slot in range(3):
                node.SetSolutionStepValue(KM.VELOCITY, slot, [0., 0., 0.])
        for node in lifecycle.transport.part.Nodes:
            value = max(node.Y - 0.82, 0.19 - math.hypot(node.X, node.Y - 0.45))
            node.SetSolutionStepValue(KM.DISTANCE, value)
        contour = lifecycle.transport.extract_contour()
        self.assertEqual(len(contour), 2)
        lifecycle._build_geometry(contour)
        lifecycle._capture(0.)
        lifecycle.level_set_velocity_strategy = "water_harmonic_extension"
        sampler = lifecycle.make_level_set_velocity_sampler()
        self.assertVectorAlmostEqual(sampler(0., 0.5, 1), (0., 0.))

    def test_harmonic_extension_parentless_air_pocket(self):
        from KratosMultiphysics.FluidDynamicsApplication import general_level_set_overlay as overlay_module
        from KratosMultiphysics.FluidDynamicsApplication.water_harmonic_extension import WaterHarmonicVelocityExtension

        lifecycle = make_general_lifecycle()
        self.addCleanup(lifecycle.transport.close)
        for node in lifecycle.transport.part.Nodes:
            node.SetSolutionStepValue(KM.DISTANCE,
                max(node.Y - 0.62, 0.055 - math.hypot(node.X - 0.5, node.Y - 0.25)))
        contour = lifecycle.transport.extract_contour()
        self.assertEqual(len(contour), 2)
        assignments = []
        original = overlay_module.assign_water_parents

        def record_assignment(*args, **kwargs):
            self.assertTrue(kwargs["allow_disconnected"])
            ownership = original(*args, **kwargs)
            assignments.append((args[0], ownership))
            return ownership

        with mock.patch.object(overlay_module, "assign_water_parents", side_effect=record_assignment):
            extension = WaterHarmonicVelocityExtension(
                lifecycle.transport.part, contour, lambda x, y, phase: (0.2, -0.1),
                lifecycle.water, lifecycle.tolerance)

        patch, ownership = assignments[0]
        adjacency = [[] for _ in ownership["pieces"]]
        for first, second, _ in ownership["shared_edges"]:
            adjacency[first].append(second)
            adjacency[second].append(first)
        unseen = set(range(len(adjacency)))
        parentless = []
        while unseen:
            pending = [unseen.pop()]
            component = []
            while pending:
                index = pending.pop()
                component.append(index)
                for neighbor in adjacency[index]:
                    if neighbor in unseen:
                        unseen.remove(neighbor)
                        pending.append(neighbor)
            if not any(ownership["pieces"][index][0] in ownership["bulk_cells"] for index in component):
                parentless.extend(component)
        self.assertTrue(parentless)
        for index in parentless:
            polygon = ownership["pieces"][index][1]
            center = tuple(sum(point[d] for point in polygon) / len(polygon) for d in range(2))

            def distance_key(parent_id):
                geometry = patch.GetElement(parent_id).GetGeometry()
                xmin, xmax = min(n.X for n in geometry), max(n.X for n in geometry)
                ymin, ymax = min(n.Y for n in geometry), max(n.Y for n in geometry)
                def distance(point):
                    return math.hypot(max(xmin - point[0], 0.0, point[0] - xmax),
                                      max(ymin - point[1], 0.0, point[1] - ymax))
                return max(distance(point) for point in polygon), distance(center), parent_id

            self.assertEqual(ownership["parents"][index], min(ownership["bulk_cells"], key=distance_key))
        pocket_velocity = extension(0.5, 0.25, 1)
        self.assertTrue(all(math.isfinite(value) for value in pocket_velocity))
        self.assertGreater(math.hypot(*pocket_velocity), 0.0)

    def test_general_two_phase_geometry_and_histories(self):
        lifecycle = make_general_two_phase_lifecycle()
        self.addCleanup(lifecycle.transport.close)
        self.assertAlmostEqual(lifecycle._general_overlay["water_area"], 0.62, places=10)
        self.assertAlmostEqual(lifecycle._general_air_overlay["water_area"], 0.38, places=10)
        coupling = lifecycle.root.GetSubModelPart(lifecycle._names[0])
        self.assertGreater(coupling.GetSubModelPart("PhysicalInterfaces").NumberOfConditions(), 0)
        self.assertTrue(all(history.slots[0][1] for history in lifecycle.histories))
        self.assertTrue(all(history.general_geometry_slots[0] is not None for history in lifecycle.histories))
        self.assertEqual(sum(node.IsFixed(KM.PRESSURE) for node in lifecycle.computing.Nodes), 1)
        _, water_gap, air_gap = lifecycle._mass_source_areas()
        self.assertGreater(water_gap, 0.)
        self.assertGreater(air_gap, 0.)

    def test_general_two_phase_left_to_bottom_interface(self):
        lifecycle = make_general_two_phase_lifecycle()
        self.addCleanup(lifecycle.transport.close)
        for node in lifecycle.transport.part.Nodes:
            node.SetSolutionStepValue(KM.DISTANCE, max(node.X - 0.32, node.Y - 0.62))
        contour = lifecycle.transport.extract_contour()
        lifecycle._build_geometry(contour)
        self.assertAlmostEqual(lifecycle._general_overlay["water_area"], 0.32 * 0.62, delta=0.01)
        self.assertEqual(len(lifecycle._accepted_contour), 1)
        self.assertTrue(all(isinstance(point, tuple) for point in lifecycle._accepted_contour[0]))
        physical = lifecycle.root.GetSubModelPart(lifecycle._names[0]).GetSubModelPart("PhysicalInterfaces")
        self.assertGreater(physical.NumberOfConditions(), 0)

    def test_general_two_phase_rejects_air_pocket_without_complete_parent(self):
        lifecycle = make_general_two_phase_lifecycle()
        self.addCleanup(lifecycle.transport.close)
        for node in lifecycle.transport.part.Nodes:
            node.SetSolutionStepValue(KM.DISTANCE,
                max(node.Y - 0.72, 0.22 - math.hypot(node.X - 0.5, node.Y - 0.32)))
        contour = lifecycle.transport.extract_contour()
        self.assertEqual(len(contour), 2)
        with self.assertRaisesRegex(ValueError, "no complete parent"):
            lifecycle._build_geometry(contour)

    def test_general_two_phase_rejects_water_island_without_complete_parent(self):
        lifecycle = make_general_two_phase_lifecycle()
        self.addCleanup(lifecycle.transport.close)
        for node in lifecycle.transport.part.Nodes:
            node.SetSolutionStepValue(KM.DISTANCE,
                min(node.Y - 0.35, math.hypot(node.X - 0.5, node.Y - 0.8) - 0.09))
        contour = lifecycle.transport.extract_contour()
        self.assertEqual(len(contour), 2)
        with self.assertRaisesRegex(ValueError, "no complete parent"):
            lifecycle._build_geometry(contour)

    def test_general_two_phase_zero_state_coupling(self):
        for mode in ("staggered", "predicted_velocity"):
            for strategy in ("phase_specific", "density_weighted", "water_sided"):
                with self.subTest(mode=mode, strategy=strategy):
                    lifecycle = make_general_two_phase_lifecycle()
                    self.addCleanup(lifecycle.transport.close)
                    lifecycle.level_set_velocity_strategy = strategy
                    def factory(accepted):
                        candidate = make_general_two_phase_lifecycle()
                        candidate.level_set_velocity_strategy = strategy
                        return PredictorContext(candidate, KM.SkylineLUFactorizationSolver(), predictor_settings(),
                                                close=candidate.transport.close)
                    stepper = TwoFluidInterfaceTimeCoupling(lifecycle, mode, factory)
                    residual, _ = stepper.advance(0.1, KM.SkylineLUFactorizationSolver(), predictor_settings())
                    self.assertLess(residual, 1e-7)
                    self.assertAlmostEqual(lifecycle._mass_source_areas()[0], 0.62, delta=1e-8)

    def test_general_two_phase_mass_source_both_gaps(self):
        lifecycle = make_general_two_phase_lifecycle(mass_source=True)
        self.addCleanup(lifecycle.transport.close)
        lifecycle._mass_source_diagnostics["mass_source_reference_water_area"] = 0.60
        lifecycle._prepare_mass_source()
        pending = lifecycle._pending_mass_source
        self.assertLess(pending["mass_source_water_rate"], 0.)
        self.assertGreater(pending["mass_source_air_rate"], 0.)
        _, water_gap, air_gap = lifecycle._mass_source_areas()
        self.assertAlmostEqual(pending["mass_source_water_rate"]*water_gap, -0.2, places=9)
        self.assertAlmostEqual(pending["mass_source_air_rate"]*air_gap, 0.2, places=9)

    def test_general_two_phase_bdf_history_keeps_phases_separate(self):
        lifecycle = make_general_two_phase_lifecycle()
        self.addCleanup(lifecycle.transport.close)
        for phase_index, patch in enumerate((lifecycle.water, lifecycle.air)):
            for node in patch.Nodes:
                node.SetSolutionStepValue(KM.VELOCITY, [float(phase_index+1), 0., 0.])
        lifecycle._capture(0.)
        for history in lifecycle.histories:
            history.advance()
        for phase_index, history in enumerate(lifecycle.histories):
            bulk = next(iter(lifecycle.phases[phase_index].Elements))
            node = bulk.GetGeometry()[0]
            options = lifecycle._general_history_transfer_options(phase_index)
            value, source = history.sample_general(1, 0., node,
                options["destination_regions"][node.Id], parent_element_ids=options["parent_element_ids"])
            self.assertEqual(source, "existing")
            self.assertAlmostEqual(value[0], phase_index+1.)

    def test_general_two_phase_hydrostatic_residual(self):
        lifecycle = make_general_two_phase_lifecycle()
        self.addCleanup(lifecycle.transport.close)
        height, gravity = 0.62, 9.81
        for phase_index, patch in enumerate((lifecycle.water, lifecycle.air)):
            for node in patch.Nodes:
                pressure = (0.1*gravity*(1.-height) + 2.*gravity*(height-node.Y)
                            if phase_index == 0 else 0.1*gravity*(1.-node.Y))
                for slot in range(3):
                    node.SetSolutionStepValue(KM.PRESSURE, slot, pressure)
                    node.SetSolutionStepValue(KM.BODY_FORCE, slot, [0., -gravity, 0.])
        self.assertLess(assemble_residual(lifecycle.computing), 1e-7)

    def test_exponential_gap_basis_hydrostatic_coupling(self):
        settings = {"enabled": True, "onset_distance_factor": 1.0, "decay_length_factor": 1.0}
        for extension in ("water_normal_extension", "water_harmonic_extension"):
            for mode in ("staggered", "predicted_velocity", "convection_predictor", "predictor_corrector"):
                with self.subTest(extension=extension, mode=mode):
                    lifecycle = make_general_lifecycle(settings)
                    self.addCleanup(lifecycle.transport.close)
                    lifecycle.level_set_velocity_strategy = extension
                    def factory(accepted):
                        candidate = make_general_lifecycle(settings)
                        candidate.level_set_velocity_strategy = extension
                        return PredictorContext(candidate, KM.SkylineLUFactorizationSolver(), predictor_settings(),
                                                close=candidate.transport.close)
                    stepper = TwoFluidInterfaceTimeCoupling(lifecycle, mode, factory,
                        convection_solver_factory=lambda: KM.SkylineLUFactorizationSolver())
                    residual, _ = stepper.advance(0.1, KM.SkylineLUFactorizationSolver(), predictor_settings())
                    self.assertLess(residual, 1e-7)
                    self.assertAlmostEqual(lifecycle._mass_source_areas()[0], 0.62, delta=1e-8)

    def test_regularized_transport_coupling_and_checkpoint(self):
        for extension in ("water_normal_extension", "water_harmonic_extension"):
            for mode in ("staggered", "predicted_velocity", "convection_predictor", "predictor_corrector"):
                with self.subTest(extension=extension, mode=mode):
                    lifecycle = make_general_lifecycle()
                    self.addCleanup(lifecycle.transport.close)
                    lifecycle.level_set_velocity_strategy = extension
                    lifecycle.regularize_gap_transport_velocity = True
                    def factory(accepted):
                        candidate = make_general_lifecycle()
                        candidate.level_set_velocity_strategy = extension
                        candidate.regularize_gap_transport_velocity = True
                        return PredictorContext(candidate, KM.SkylineLUFactorizationSolver(), predictor_settings(),
                                                close=candidate.transport.close)
                    state = lifecycle.export_lifecycle_state()
                    self.assertTrue(state["regularize_gap_transport_velocity"])
                    stepper = TwoFluidInterfaceTimeCoupling(lifecycle, mode, factory,
                        convection_solver_factory=lambda: KM.SkylineLUFactorizationSolver())
                    residual, _ = stepper.advance(0.1, KM.SkylineLUFactorizationSolver(), predictor_settings())
                    self.assertLess(residual, 1e-7)
                    self.assertTrue(stepper.diagnostics["transport_regularization"]["accepted"])
                    if mode != "staggered":
                        self.assertTrue(stepper.diagnostics["transport_regularization"]["predicted"])

    def test_general_harmonic_extension_preserves_water_state(self):
        lifecycle = make_general_lifecycle()
        self.addCleanup(lifecycle.transport.close)
        lifecycle.level_set_velocity_strategy = "water_harmonic_extension"
        before = {node.Id: (tuple(node.GetSolutionStepValue(KM.VELOCITY)),
                            node.GetSolutionStepValue(KM.PRESSURE)) for node in lifecycle.root.Nodes}
        extension = lifecycle.make_level_set_velocity_sampler()
        for node in lifecycle.transport.part.Nodes:
            if node.GetSolutionStepValue(KM.DISTANCE) > lifecycle.tolerance:
                self.assertVectorAlmostEqual(extension(node.X, node.Y, 1), (0., 0.))
        self.assertEqual(before, {node.Id: (tuple(node.GetSolutionStepValue(KM.VELOCITY)),
                                            node.GetSolutionStepValue(KM.PRESSURE)) for node in lifecycle.root.Nodes})

    def test_general_harmonic_coupling_at_rest(self):
        for mode in ("staggered", "predicted_velocity", "convection_predictor"):
            lifecycle = make_general_lifecycle()
            self.addCleanup(lifecycle.transport.close)
            lifecycle.level_set_velocity_strategy = "water_harmonic_extension"
            def factory(accepted):
                candidate = make_general_lifecycle()
                candidate.level_set_velocity_strategy = "water_harmonic_extension"
                return PredictorContext(candidate, KM.SkylineLUFactorizationSolver(), predictor_settings(),
                                        close=candidate.transport.close)
            stepper = TwoFluidInterfaceTimeCoupling(lifecycle, mode, factory,
                convection_solver_factory=lambda: KM.SkylineLUFactorizationSolver())
            residual, _ = stepper.advance(0.1, KM.SkylineLUFactorizationSolver(), predictor_settings())
            self.assertLess(residual, 1e-7)
            self.assertAlmostEqual(lifecycle._mass_source_areas()[0], 0.62, delta=1e-8)

    def test_general_harmonic_rejects_truncated_domain(self):
        lifecycle = make_general_lifecycle()
        self.addCleanup(lifecycle.transport.close)
        lifecycle.level_set_velocity_strategy = "water_harmonic_extension"
        lifecycle.harmonic_extension_layers = 3
        with self.assertRaisesRegex(ValueError, "full air domain"):
            lifecycle.make_level_set_velocity_sampler()

    def test_overhang_zero_state_assembles(self):
        contour = [(0., 0.35), (0.60, 0.35), (0.60, 0.65), (0.40, 0.65), (1., 0.75)]
        polygon = contour + [(1., 0.), (0., 0.)]
        def signed_distance(x, y):
            query_x = math.nextafter(x, 0.5) if x in (0., 1.) else x
            query_y = math.nextafter(y, 0.5) if y in (0., 1.) else y
            inside = False
            for a, b in zip(polygon, polygon[1:]+polygon[:1]):
                if (a[1] > query_y) != (b[1] > query_y):
                    if a[0]+(query_y-a[1])*(b[0]-a[0])/(b[1]-a[1]) > query_x:
                        inside = not inside
            distance = _distance_to_chain(x, y, contour)
            return -distance if inside else distance
        lifecycle = make_lifecycle(contour_mode="general")
        transport = TwoFluidLevelSetTransport(lifecycle.model, "OverhangLevelSet", (0., 0.), (1., 1.),
                                             (16, 16), KM.SkylineLUFactorizationSolver(), contour_mode="general")
        self.addCleanup(transport.close)
        reconstructed = transport.initialize(signed_distance)
        self.assertTrue(any(b[0] <= a[0] for chain in reconstructed for a, b in zip(chain, chain[1:])))
        lifecycle.transport, lifecycle.contour_mode = transport, "general"
        lifecycle._build_geometry(reconstructed)
        for node in lifecycle.root.Nodes:
            node.SetSolutionStepValue(KM.PRESSURE, 0.0)
            for slot in range(3):
                node.SetSolutionStepValue(KM.VELOCITY, slot, [0., 0., 0.])
                node.SetSolutionStepValue(KM.BODY_FORCE, slot, [0., 0., 0.])
        lifecycle._capture(0.)
        self.assertLess(assemble_residual(lifecycle.computing), 1e-9)

    def test_hydrostatic_geometry_and_checkpoint(self):
        lifecycle = make_general_lifecycle()
        self.addCleanup(lifecycle.transport.close)
        self.assertLess(assemble_residual(lifecycle.computing), 1e-8)
        self.assertAlmostEqual(lifecycle._mass_source_areas()[0], 0.62, places=10)
        state = lifecycle.export_lifecycle_state()
        self.assertEqual(state["contour_mode"], "general")
        other = make_general_lifecycle()
        self.addCleanup(other.transport.close)
        other.restore_lifecycle_state(state)
        state["contour_mode"] = "height"
        with self.assertRaisesRegex(ValueError, "checkpoint"):
            make_general_lifecycle().restore_lifecycle_state(state)

    def test_regularization_checkpoint_compatibility(self):
        original = make_general_lifecycle()
        self.addCleanup(original.transport.close)
        state = original.export_lifecycle_state()
        state.pop("regularize_gap_transport_velocity")
        state.pop("max_transport_extrapolation_distance")
        restored = make_general_lifecycle()
        self.addCleanup(restored.transport.close)
        restored.restore_lifecycle_state(state)
        other = make_general_lifecycle()
        self.addCleanup(other.transport.close)
        other.regularize_gap_transport_velocity = True
        with self.assertRaisesRegex(ValueError, "checkpoint"):
            other.restore_lifecycle_state(state)

    def test_three_coupling_strategies_at_hydrostatic_rest(self):
        for mode in ("staggered", "predicted_velocity", "convection_predictor"):
            lifecycle = make_general_lifecycle()
            self.addCleanup(lifecycle.transport.close)
            def factory(accepted):
                candidate = make_general_lifecycle()
                return PredictorContext(candidate, KM.SkylineLUFactorizationSolver(), predictor_settings(),
                                        close=candidate.transport.close)
            stepper = TwoFluidInterfaceTimeCoupling(lifecycle, mode, factory,
                convection_solver_factory=lambda: KM.SkylineLUFactorizationSolver())
            residual, _ = stepper.advance(0.1, KM.SkylineLUFactorizationSolver(), predictor_settings())
            self.assertLess(residual, 1e-7)
            self.assertAlmostEqual(lifecycle._mass_source_areas()[0], 0.62, delta=1e-8)
            self.assertEqual(lifecycle._step, 1)


    def test_failed_rebuild_clears_deleted_submodelpart_references(self):
        lifecycle = make_general_lifecycle()
        self.addCleanup(lifecycle.transport.close)
        contour = lifecycle._accepted_contour
        target = "KratosMultiphysics.FluidDynamicsApplication.general_level_set_overlay.assemble_water_overlay"
        with mock.patch(target, side_effect=ValueError("rebuild failed")):
            with self.assertRaisesRegex(ValueError, "rebuild failed"):
                lifecycle._build_geometry(contour)
        self.assertEqual(lifecycle.phases, (None, None))
        self.assertEqual(lifecycle.geometry, (None, None))
        self.assertIsNone(lifecycle.computing)


if __name__ == "__main__":
    KratosUnittest.main()
