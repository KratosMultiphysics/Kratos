import math

import KratosMultiphysics as KM
import KratosMultiphysics.FluidDynamicsApplication as FluidDynamics
import KratosMultiphysics.KratosUnittest as KratosUnittest
from KratosMultiphysics.FluidDynamicsApplication.apply_outlet_process import ApplyOutletProcess
from KratosMultiphysics.FluidDynamicsApplication.apply_slip_process import ApplySlipProcess
from KratosMultiphysics.FluidDynamicsApplication.apply_wall_law_process import ApplyWallLawProcess
from KratosMultiphysics.FluidDynamicsApplication.navier_stokes_monolithic_solver import CreateSolver


def _make_pipe(pipe):
    """Extrude a fan of eight triangles along z, splitting each prism into three tetrahedra."""
    fluid = pipe.CreateSubModelPart("Fluid")
    inlet = pipe.CreateSubModelPart("Inlet")
    outlet = pipe.CreateSubModelPart("Outlet")
    wall = pipe.CreateSubModelPart("Wall")
    water = pipe.CreateNewProperties(1)
    water[KM.DENSITY] = 1000.0
    water[KM.DYNAMIC_VISCOSITY] = 0.001
    water.SetValue(KM.CONSTITUTIVE_LAW, FluidDynamics.Newtonian3DLaw())

    def add_face(part, nodes):
        part.CreateNewCondition("SurfaceCondition3D3N", pipe.NumberOfConditions() + 1, nodes, water)

    for layer in range(7):
        center = 9 * layer + 1
        z = 0.05 * layer
        fluid.CreateNewNode(center, 0.0, 0.0, z)
        for i in range(8):
            angle = i * math.pi / 4
            fluid.CreateNewNode(center + i + 1, 0.05 * math.cos(angle), 0.05 * math.sin(angle), z)
        wall.AddNodes(list(range(center + 1, center + 9)))
        if layer == 0:
            inlet.AddNodes(list(range(center, center + 9)))
        if layer == 6:
            outlet.AddNodes(list(range(center, center + 9)))

        for i in range(8):
            a, b, c = center, center + i + 1, center + (i + 1) % 8 + 1
            if layer == 0:
                add_face(inlet, [a, c, b])
                continue
            if layer == 6:
                add_face(outlet, [a, b, c])
            # Use the same diagonal on each wall panel, including the closing panel.
            p, q, r = a - 9, b - 9, c - 9
            for nodes in ([p, q, r, c], [p, q, c, b], [p, a, b, c]):
                fluid.CreateNewElement("Element3D4N", pipe.NumberOfElements() + 1, nodes, water)
            add_face(wall, [q, r, c])
            add_face(wall, [q, c, b])


class TestQSVMSPipe(KratosUnittest.TestCase):
    def _run_pipe(self, speed, pressure, linear_log=True, steps=10):
        model = KM.Model()
        settings = KM.Parameters("""{
            "model_part_name": "Pipe",
            "domain_size": 3,
            "volume_model_part_name": "Pipe.Fluid",
            "skin_parts": ["Pipe.Inlet", "Pipe.Outlet", "Pipe.Wall"],
            "formulation": {"element_type": "qsvms", "dynamic_tau": 1.0},
            "linear_solver_settings": {"solver_type": "skyline_lu_factorization"},
            "relative_velocity_tolerance": 1e-9,
            "absolute_velocity_tolerance": 1e-11,
            "relative_pressure_tolerance": 1e-12,
            "absolute_pressure_tolerance": 1e-7,
            "maximum_iterations": 20,
            "time_stepping": {"automatic_time_step": true, "CFL_number": 1.0, "minimum_delta_time": 1e-4}
        }""")
        dt = 0.01 / steps
        settings["time_stepping"].AddDouble("maximum_delta_time", dt)
        solver = CreateSolver(model, settings)
        solver.AddVariables()
        pipe = model["Pipe"]
        _make_pipe(pipe)
        # Start from plug flow with a compatible pressure throughout the domain.
        for node in pipe.Nodes:
            node.SetSolutionStepValue(KM.VELOCITY_Z, speed)
            node.SetSolutionStepValue(KM.PRESSURE, pressure)
        solver.PrepareModelPart()
        solver.AddDofs()
        for node in model["Pipe.Inlet"].Nodes:
            for component in (KM.VELOCITY_X, KM.VELOCITY_Y, KM.VELOCITY_Z):
                node.Fix(component)

        outlet_settings = KM.Parameters('{"model_part_name": "Pipe.Outlet"}')
        outlet_settings.AddDouble("value", pressure)
        outlet = ApplyOutletProcess(model, outlet_settings)
        if linear_log:
            wall = ApplyWallLawProcess(model, KM.Parameters("""{
                "model_part_name": "Pipe.Wall",
                "wall_model_name": "linear_log",
                "wall_model_settings": {"y_wall": 0.001}
            }"""))
        else:
            wall = ApplySlipProcess(model, KM.Parameters('{"model_part_name": "Pipe.Wall"}'))
        wall.ExecuteInitialize()
        solver.Initialize()
        solver.Check()

        flow_rate = FluidDynamics.FluidAuxiliaryUtilities.CalculateFlowRate
        free_wall = [node for node in model["Pipe.Wall"].Nodes if node.Z > 0.0]
        outlet_rim = next(node for node in free_wall if node.Is(KM.OUTLET))
        inlet_area = sum(face.GetGeometry().Area() for face in model["Pipe.Inlet"].Conditions)
        history = []
        time = 0.0
        for step in range(steps):
            time = solver.AdvanceInTime(time)
            self.assertAlmostEqual(time, (step + 1) * dt)
            outlet.ExecuteInitializeSolutionStep()
            wall.ExecuteInitializeSolutionStep()
            self.assertTrue(outlet_rim.IsFixed(KM.PRESSURE))
            self.assertEqual(outlet_rim.GetSolutionStepValue(KM.EXTERNAL_PRESSURE), pressure)
            solver.InitializeSolutionStep()
            solver.Predict()
            self.assertTrue(solver.SolveSolutionStep())
            solver.FinalizeSolutionStep()
            outlet.ExecuteFinalizeSolutionStep()

            velocities = [node.GetSolutionStepValue(KM.VELOCITY) for node in free_wall]
            inlet_flux = -flow_rate(model["Pipe.Inlet"])
            outlet_flux = flow_rate(model["Pipe.Outlet"])
            self.assertAlmostEqual(inlet_flux, inlet_area * speed, places=12)
            # Ignore the fixed inlet ring. Track the first two free rings separately.
            inlet_peak = max(math.hypot(*v) for node, v in zip(free_wall, velocities) if node.Z <= 0.1)
            history.append((min(v[2] for v in velocities) / speed,
                            max(math.hypot(*v) for v in velocities) / speed,
                            inlet_peak / speed,
                            (outlet_flux - inlet_flux) / inlet_flux))
        solver.Finalize()
        return history

    def test_pressurized_pipe(self):
        # With fixed inlet velocity, an outlet pressure offset cannot drive a jet.
        for speed, linear_log in [(10.0, True), (0.05, True), (0.05, False)]:
            with self.subTest(speed=speed, linear_log=linear_log):
                reference = self._run_pipe(speed, 0.0, linear_log)
                pressurized = self._run_pipe(speed, 1e5, linear_log)
                if linear_log:
                    self.assertLess(reference[-1][0], 1.0)  # Wall friction slows the plug.
                else:
                    self.assertVectorAlmostEqual(reference[-1], (1.0, 1.0, 1.0, 0.0), places=8)
                for expected, actual in zip(reference, pressurized):
                    self.assertVectorAlmostEqual(expected, actual, places=6)
                    min_axial, max_speed, _, imbalance = actual
                    self.assertGreater(min_axial, 0.9)
                    self.assertLess(max_speed, 1.1)
                    self.assertLess(abs(imbalance), 0.01)

    def test_time_step_sensitivity(self):
        for speed in (10.0, 0.05):
            with self.subTest(speed=speed):
                coarse = self._run_pipe(speed, 1e5)
                fine = self._run_pipe(speed, 1e5, steps=20)
                for expected, actual in zip(coarse, fine[1::2]):
                    self.assertVectorAlmostEqual(expected, actual, delta=0.001)


if __name__ == "__main__":
    KratosUnittest.main()
