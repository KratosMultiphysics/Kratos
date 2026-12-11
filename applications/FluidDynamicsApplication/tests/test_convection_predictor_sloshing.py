"""Short moving-interface BDF1/BDF2 convection-predictor smoke test."""
import math
import time

import KratosMultiphysics as KM
import KratosMultiphysics.KratosUnittest as KratosUnittest
from KratosMultiphysics.FluidDynamicsApplication.two_fluid_interface_time_coupling import (
    PredictorContext, TwoFluidInterfaceTimeCoupling)
from KratosMultiphysics.FluidDynamicsApplication.two_fluid_level_set_transport import TwoFluidLevelSetTransport
from test_convection_predictor import predictor_settings
from test_one_phase_moving_gap import make_lifecycle


class TestConvectionPredictorSloshing(KratosUnittest.TestCase):
    def test_variable_step_predictor_transport_and_fluid(self):
        from KratosMultiphysics.FluidDynamicsApplication.adaptive_transport_time_step import (
            P1TransportCFL, bdf_coefficients, select_time_step)
        lifecycle = make_lifecycle(mass_source=True)
        transport = TwoFluidLevelSetTransport(lifecycle.model, "AdaptiveLevelSet", (0., 0.), (1., 1.),
                                              (8, 8), KM.SkylineLUFactorizationSolver())
        contour = transport.initialize(lambda x, y: y-(.62+.02*math.cos(math.pi*x)))
        lifecycle.transport = transport
        transport._cfl_estimator = P1TransportCFL(transport.part)
        lifecycle._build_geometry(contour)
        lifecycle._capture(0.)
        lifecycle._valid_velocity_history[0][0] = {node.Id for node in lifecycle.phases[0].Nodes}
        stepper = TwoFluidInterfaceTimeCoupling(lifecycle, "convection_predictor")
        time_value = 0.
        try:
            for requested_dt in (.01, .006):
                previous = lifecycle._previous_dt
                accepted = lifecycle.make_level_set_velocity_sampler()
                samples = transport.sample_transport_velocity(accepted)
                rate = transport._cfl_estimator.rate(samples)
                dt = select_time_step(rate, requested_dt, requested_dt, target_cfl=1e6,
                                      minimum_dt=1e-5, maximum_dt=.02, maximum_growth=1.2)
                lifecycle.dt = dt
                time_value += dt
                residual, _ = stepper.advance(time_value, KM.SkylineLUFactorizationSolver(), predictor_settings())
                self.assertLess(residual, 1e-7)
                self.assertAlmostEqual(lifecycle.root.ProcessInfo[KM.DELTA_TIME], dt)
                self.assertAlmostEqual(transport.part.ProcessInfo[KM.DELTA_TIME], dt)
                self.assertGreaterEqual(transport.band_diagnostics["maximum_transport_cfl"], 0.)
                self.assertVectorAlmostEqual(list(lifecycle.root.ProcessInfo[KM.BDF_COEFFICIENTS]),
                                             bdf_coefficients(dt, None if lifecycle._step == 1 else previous))
            self.assertAlmostEqual(lifecycle._last_time, .016)
            self.assertAlmostEqual(lifecycle.histories[0].slots[1][0], .01)
            self.assertAlmostEqual(lifecycle.histories[0].slots[2][0], 0.)
        finally:
            transport.close()

    def test_two_moving_steps(self):
        lifecycle = make_lifecycle(mass_source=True)
        lifecycle.dt = 0.01
        lifecycle.root.ProcessInfo[KM.DELTA_TIME] = lifecycle.dt
        lifecycle.root.ProcessInfo[KM.BDF_COEFFICIENTS] = KM.Vector([100.0, -100.0, 0.0])
        transport = TwoFluidLevelSetTransport(lifecycle.model, "ConvectionSloshingLevelSet", (0.0, 0.0),
                                              (1.0, 1.0), (8, 8), KM.SkylineLUFactorizationSolver())
        contour = transport.initialize(lambda x, y: y - (0.62 + 0.02*math.cos(math.pi*x)))
        lifecycle.transport = transport
        lifecycle._build_geometry(contour)
        lifecycle._capture(0.0)
        lifecycle._valid_velocity_history[0][0] = {node.Id for node in lifecycle.phases[0].Nodes}
        stepper = TwoFluidInterfaceTimeCoupling(lifecycle, "convection_predictor")
        try:
            for step in (1, 2):
                residual, _ = stepper.advance(step*lifecycle.dt, KM.SkylineLUFactorizationSolver(),
                                              predictor_settings())
                self.assertLess(residual, 1e-7)
                self.assertEqual(stepper.diagnostics["convection_solves"], 1)
                self.assertEqual(stepper.diagnostics["fluid_solves"], 1)
                self.assertGreater(stepper.diagnostics["predictor_elements"], 0)
                self.assertTrue(math.isfinite(lifecycle._mass_source_areas()[0]))
                print("convection predictor step", step, stepper.diagnostics)
            self.assertEqual(list(lifecycle.root.ProcessInfo[KM.BDF_COEFFICIENTS]), [150.0, -200.0, 50.0])
        finally:
            transport.close()

    def test_short_comparison_with_full_qsvms_predictor(self):
        def clone_info(info):
            model = KM.Model()
            part = model.CreateModelPart("Info")
            part.ProcessInfo = info
            serializer = KM.StreamSerializer()
            serializer.Save("Info", part)
            restored_model = KM.Model()
            restored = restored_model.CreateModelPart("Info")
            serializer.Load("Info", restored)
            return restored.ProcessInfo

        def make_transport(lifecycle, initial_time, distances):
            transport = TwoFluidLevelSetTransport(lifecycle.model, "ComparisonLevelSet", (0.0, 0.0),
                                                  (1.0, 1.0), (8, 8), KM.SkylineLUFactorizationSolver())
            transport.initialize(lambda x, y: distances[(x, y)], initial_time=initial_time)
            lifecycle.transport = transport
            return transport

        def make_predictor(accepted):
            candidate = make_lifecycle()
            candidate.dt = accepted.dt
            for source in accepted.root.Nodes:
                target = candidate.root.GetNode(source.Id)
                for variable in (KM.VELOCITY, KM.MESH_VELOCITY, KM.ACCELERATION, KM.BODY_FORCE,
                                 KM.PRESSURE, KM.ADVPROJ, KM.DIVPROJ, KM.NODAL_AREA):
                    for slot in range(3):
                        target.SetSolutionStepValue(variable, slot, source.GetSolutionStepValue(variable, slot))
                for variable in (KM.VELOCITY_X, KM.VELOCITY_Y, KM.PRESSURE):
                    if source.IsFixed(variable): target.Fix(variable)
                    else: target.Free(variable)
            candidate.root.ProcessInfo = clone_info(accepted.root.ProcessInfo)
            values = {(node.X, node.Y): node.GetSolutionStepValue(KM.DISTANCE)
                      for node in accepted.transport.part.Nodes}
            transport = make_transport(candidate, accepted._last_time, values)
            source_nodes = {(node.X, node.Y): node for node in accepted.transport.part.Nodes}
            for node in transport.part.Nodes:
                source = source_nodes[(node.X, node.Y)]
                for variable in (KM.DISTANCE, KM.VELOCITY):
                    for slot in range(3):
                        node.SetSolutionStepValue(variable, slot, source.GetSolutionStepValue(variable, slot))
            transport.part.ProcessInfo = clone_info(accepted.transport.part.ProcessInfo)
            for name in ("ComparisonLevelSet_Convection", "ComparisonLevelSet_Redistance"):
                if candidate.model.HasModelPart(name):
                    candidate.model.GetModelPart(name).ProcessInfo = transport.part.ProcessInfo
            candidate._last_time = accepted._last_time
            candidate._build_geometry(transport.extract_contour())
            candidate._capture(candidate._last_time)
            candidate.restore_lifecycle_state(accepted.export_lifecycle_state())
            return PredictorContext(candidate, KM.SkylineLUFactorizationSolver(), predictor_settings(),
                                    close=transport.close)

        results = {}
        for mode in ("convection_predictor", "predicted_velocity"):
            lifecycle = make_lifecycle()
            lifecycle.dt = 0.01
            lifecycle.root.ProcessInfo[KM.DELTA_TIME] = lifecycle.dt
            lifecycle.root.ProcessInfo[KM.BDF_COEFFICIENTS] = KM.Vector([100.0, -100.0, 0.0])
            values = {(i/8.0, j/8.0): j/8.0-(0.62+0.02*math.cos(math.pi*i/8.0))
                      for j in range(9) for i in range(9)}
            transport = make_transport(lifecycle, 0.0, values)
            lifecycle._build_geometry(transport.extract_contour())
            lifecycle._capture(0.0)
            lifecycle._valid_velocity_history[0][0] = {node.Id for node in lifecycle.phases[0].Nodes}
            stepper = TwoFluidInterfaceTimeCoupling(lifecycle, mode, make_predictor)
            initial_area = lifecycle._mass_source_areas()[0]
            started = time.perf_counter()
            try:
                for step in (1, 2):
                    residual, _ = stepper.advance(step*lifecycle.dt, KM.SkylineLUFactorizationSolver(),
                                                  predictor_settings())
                    self.assertLess(residual, 1e-7)
                elapsed = time.perf_counter()-started
                energy = 0.0
                for eid, point, weight in KM.FemMultipatchUtilities.GetGaussPointsWithWeights(lifecycle.computing):
                    element = lifecycle.computing.GetElement(eid)
                    geometry = element.GetGeometry()
                    a, b, _, d = geometry
                    xi = (point[0]-a.X)/(b.X-a.X)
                    eta = (point[1]-a.Y)/(d.Y-a.Y)
                    shape = ((1-xi)*(1-eta), xi*(1-eta), xi*eta, (1-xi)*eta)
                    velocity = [sum(shape[i]*geometry[i].GetSolutionStepValue(KM.VELOCITY)[j] for i in range(4))
                                for j in range(2)]
                    energy += weight*element.Properties[KM.DENSITY]*(
                        0.5*(velocity[0]**2+velocity[1]**2) + 9.81*point[1])
                results[mode] = {"seconds": elapsed,
                                 "water_area_change": lifecycle._mass_source_areas()[0]-initial_area,
                                 "mechanical_energy": energy,
                                 "max_pressure": max(abs(n.GetSolutionStepValue(KM.PRESSURE))
                                                     for n in lifecycle.computing.Nodes)}
                print(mode, results[mode], stepper.diagnostics)
            finally:
                transport.close()
        for result in results.values():
            self.assertTrue(all(math.isfinite(value) for value in result.values()))


if __name__ == "__main__":
    KratosUnittest.main()
