# Importing the Kratos Library
import KratosMultiphysics as KM

# Import KratosUnittest
import KratosMultiphysics.KratosUnittest as KratosUnittest

# Analysis stage used by the model (same as the reference GID GUI project)
from KratosMultiphysics.StructuralMechanicsApplication.structural_mechanics_analysis import StructuralMechanicsAnalysis

# Python stdlib
import ctypes
import numpy as np
import os
import re
import tempfile


class controlledExecutionScope:
    # Same helper as contact_structural_mechanics_test_factory.py
    def __init__(self, scope):
        self.currentPath = os.getcwd()
        self.scope = scope

    def __enter__(self):
        os.chdir(self.scope)

    def __exit__(self, type, value, traceback):
        os.chdir(self.currentPath)


class TestMixedULMRigidBodyPinning(KratosUnittest.TestCase):
    '''Runs a static frictionless mortar-ALM contact problem (two tetrahedralized
    elastic blocks, constant normal pressure) solved with the MixedULMLinearSolver
    wrapping a RigidBodyModePinningSolver, mirroring the reference GID project.

    The test checks three things:
    1. the solver wiring: a FallbackLinearSolver is created whose first branch is
       the MixedULMLinearSolver (condensation active),
    2. the rigid-body mode detection: every solve accepts and pins exactly 3 rigid
       body modes - the free body's sliding-x, sliding-z and twist-about-the-contact
       normal (y) modes - observed through the kernel echo,
    3. the physics of the converged result: the anchored body does not move and the
       rigid content of the free body's displacement field vanishes for exactly
       those three modes (rigid translations in x and z, rotation about y), while
       the elastic normal compression is present.
    '''

    file_name = "mixed_ulm_rigid_body_pinning_test/mixed_ulm_rigid_body_pinning"

    # Node ids of the reference model
    anchored_face_nodes = [1, 4, 12, 15]              # fully fixed face of the lower block
    free_body_nodes     = [3, 6, 7, 8, 9, 10, 11, 14] # nodes of the moving block
    loaded_face_nodes   = [7, 9, 11, 14]              # loaded face (normal compression, -Y)

    # The load is identical in every solution step, so every step converges to the
    # same static state: 11 steps x >= 1 Newton iteration = >= 11 solves.
    min_expected_solves = 11
    pinned_modes = 3

    def _read_initial_coordinates(self, mdpa_file_name):
        coords = {}
        with open(mdpa_file_name, 'r') as f:
            inside_nodes = False
            for line in f:
                if line.startswith('Begin Nodes'):
                    inside_nodes = True
                    continue
                if inside_nodes:
                    if line.startswith('End Nodes'):
                        break
                    parts = line.split()
                    coords[int(parts[0])] = np.array([float(parts[1]), float(parts[2]), float(parts[3])])
        return coords

    def _fit_rigid_field(self, coords, displacements):
        # Least-squares rigid fit u_i = t + omega x (x_i - x_c) over the given nodes.
        # Returns (t, omega, rms-of-elastic-part).
        center = coords.mean(axis=0)
        relative = coords - center
        A = np.zeros((3 * len(coords), 6))
        for i, r in enumerate(relative):
            A[3 * i:3 * i + 3, 0:3] = np.eye(3)
            A[3 * i:3 * i + 3, 3:6] = np.array([[0.0, -r[2], r[1]],
                                                [r[2], 0.0, -r[0]],
                                                [-r[1], r[0], 0.0]])
        solution, _, _, _ = np.linalg.lstsq(A, displacements.ravel(), rcond=None)
        rms = np.sqrt(np.mean((A @ solution - displacements.ravel())**2))
        return solution[0:3], solution[3:6], rms

    def test_mixed_ulm_pinning(self):
        with controlledExecutionScope(os.path.dirname(os.path.realpath(__file__))):
            with open(self.file_name + "_parameters.json", 'r') as parameter_file:
                parameters = KM.Parameters(parameter_file.read())

            initial_coords = self._read_initial_coordinates(self.file_name + ".mdpa")

            # The kernel reports mode detection through KRATOS_INFO: make sure the
            # logger severity allows it regardless of previously executed tests.
            default_output = KM.Logger.GetDefaultOutput()
            previous_severity = default_output.GetSeverity()
            default_output.SetSeverity(KM.Logger.Severity.INFO)

            # Capture C++ level stdout (std::cout) at the file-descriptor level to
            # observe the rigid-body mode detection of every individual linear solve.
            capture_file = tempfile.TemporaryFile(mode='w+')
            saved_stdout_fd = os.dup(1)
            os.dup2(capture_file.fileno(), 1)
            libc = ctypes.CDLL("libc.so.6", use_errno=True)
            try:
                model = KM.Model()
                analysis = StructuralMechanicsAnalysis(model, parameters)
                analysis.Run()   # includes Initialize()

                # 1) Solver wiring: FallbackLinearSolver[MixedULM, fresh user solver].
                linear_solver = analysis._GetSolver()._GetLinearSolver()
                self.assertEqual(type(linear_solver).__name__, "FallbackLinearSolver")
                solvers = linear_solver.GetSolvers()
                self.assertEqual(len(solvers), 2)
                self.assertEqual(type(solvers[0]).__name__, "MixedULMLinearSolver")
            finally:
                # The C++ logger writes through std::cout on top of the C stdout
                # stream; flush it while fd 1 still points to the capture file.
                libc.fflush(None)
                os.dup2(saved_stdout_fd, 1)
                os.close(saved_stdout_fd)
                default_output.SetSeverity(previous_severity)

            capture_file.seek(0)
            echo_output = capture_file.read()
            if isinstance(echo_output, bytes):
                echo_output = echo_output.decode()
            capture_file.close()

            # 2) Rigid-body mode detection: every pin pass must accept (and pin)
            #    exactly the three rigid-body modes of the free body.
            accepted = re.findall(r"accepted modes = (\d+)", echo_output)
            pinned = re.findall(r"Pinned (\d+) dofs", echo_output)
            self.assertGreaterEqual(len(accepted), self.min_expected_solves)
            self.assertEqual(len(pinned), len(accepted))
            for value in accepted:
                self.assertEqual(int(value), self.pinned_modes)
            for value in pinned:
                self.assertEqual(int(value), self.pinned_modes)

            # 3) Converged physics.
            displacements = {n.Id: n.GetSolutionStepValue(KM.DISPLACEMENT)
                             for n in model.GetModelPart("Structure").Nodes}

            # The anchored face is fully constrained: no motion at all.
            for node_id in self.anchored_face_nodes:
                u = displacements[node_id]
                for component in range(3):
                    self.assertAlmostEqual(abs(u[component]), 0.0, delta=1e-15)

            coords = np.array([initial_coords[n] for n in self.free_body_nodes])
            u_free = np.array([[displacements[n][0], displacements[n][1], displacements[n][2]]
                               for n in self.free_body_nodes])
            rigid_t, rigid_omega, rms = self._fit_rigid_field(coords, u_free)

            # There must be real (elastic) deformation: normal compression present.
            self.assertGreater(rms, 1e-11)
            mean_normal_disp = np.mean([displacements[n][1] for n in self.loaded_face_nodes])
            self.assertLess(mean_normal_disp, -1e-10)
            self.assertGreater(mean_normal_disp, -1e-7)

            # The three pinned rigid modes must be exactly zero: rigid x- and z-sliding
            # and rotation about the contact normal (y). The other rigid components
            # (normal translation, rotations about x/z) are elastic/loaded content and
            # are intentionally not asserted to vanish.
            self.assertAlmostEqual(abs(rigid_t[0]), 0.0, delta=1e-13)
            self.assertAlmostEqual(abs(rigid_t[2]), 0.0, delta=1e-13)
            self.assertAlmostEqual(abs(rigid_omega[1]), 0.0, delta=1e-13)


if __name__ == '__main__':
    KratosUnittest.main()
