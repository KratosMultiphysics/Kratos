import KratosMultiphysics
import KratosMultiphysics.LinearSolversApplication as LinearSolversApplication
import KratosMultiphysics.KratosUnittest as KratosUnittest
from KratosMultiphysics.kratos_utilities import DeleteFileIfExisting
from KratosMultiphysics.python_linear_solver_factory import ConstructSolver


def _IsAvailable(solver_type: str) -> bool:
    return KratosMultiphysics.LinearSolverFactory().Has(solver_type)


class SharedDirectSolverTestCase(KratosUnittest.TestCase):
    size = 50

    def _CreateSolver(self, solver_type: str, factorization_id: str) -> KratosMultiphysics.LinearSolver:
        parameters = KratosMultiphysics.Parameters("""{}""")
        parameters.AddString("solver_type", f"LinearSolversApplication.{solver_type}")
        if factorization_id != "":
            parameters.AddString("factorization_id", factorization_id)
        return ConstructSolver(parameters)

    def _CreateMatrix(self, factor: float = 1.0, size: int = 0, bandwidth: int = 2, skew: float = 0.0) -> KratosMultiphysics.CompressedMatrix:
        """Diagonally dominant banded matrix, symmetric if skew = 0. The transposed one is obtained with -skew."""
        n = size if size > 0 else self.size
        A = KratosMultiphysics.CompressedMatrix(n, n)
        for i in range(n):
            for j in range(max(0, i - bandwidth), min(n, i + bandwidth + 1)):
                if i == j:
                    A[i, j] = factor * (10.0 + i)
                else:
                    A[i, j] = -factor / abs(i - j) + (skew if j > i else -skew)
        return A

    def _CheckSolve(self, solver: KratosMultiphysics.LinearSolver, A: KratosMultiphysics.CompressedMatrix, expected_action: str, reference_solver_type: str = "pardiso_llt") -> None:
        n = A.Size1()
        b = KratosMultiphysics.Vector(n)
        for i in range(n):
            b[i] = 1.0 + (i * 7) % 11
        x = KratosMultiphysics.Vector(n, 0.0)
        x_ref = KratosMultiphysics.Vector(n, 0.0)
        self.assertTrue(solver.Solve(A, x, b))
        self.assertIn(expected_action, str(solver))

        self._CreateSolver(reference_solver_type, "").Solve(A, x_ref, b)
        self.assertVectorAlmostEqual(x, x_ref, 13)


class TestSharedDirectSolverTypes(SharedDirectSolverTestCase):
    """Checks which are done for all the available solver types."""

    # solver type: (action if only the values change, supports indefinite matrices, supports non-symmetric matrices)
    solver_types = {
        "pardiso_llt" : ("numeric factorization only", False, False),
        "pardiso_ldlt": ("numeric factorization only", True, False),
        "pardiso_lu"  : ("full factorization", True, True),
        "sparse_lu"   : ("numeric factorization only", True, True),
        "sparse_ldlt" : ("numeric factorization only", True, False),
        "cholmod"     : ("numeric factorization only", False, False),
        "umfpack"     : ("numeric factorization only", True, True)
    }

    def _ForEachSolverType(self):
        for solver_type, (action, supports_indefinite, supports_non_symmetric) in self.solver_types.items():
            self.assertEqual(_IsAvailable(solver_type), _IsAvailable(f"{solver_type}_shared"))
            if _IsAvailable(solver_type):
                with self.subTest(solver_type):
                    primal, adjoint = [self._CreateSolver(f"{solver_type}_shared", f"K_{solver_type}") for _ in range(2)]
                    yield solver_type, primal, adjoint, action, supports_indefinite, supports_non_symmetric

    def test_AvailableSolverTypes(self):
        # these do not need any external library
        for solver_type in ["sparse_lu", "sparse_ldlt"]:
            self.assertTrue(_IsAvailable(f"{solver_type}_shared"))

    def test_ReuseSameMatrix(self):
        for solver_type, primal, adjoint, *_ in self._ForEachSolverType():
            self._CheckSolve(primal, self._CreateMatrix(), "full factorization", solver_type)
            # a different matrix object with the same values
            self._CheckSolve(adjoint, self._CreateMatrix(), "reused", solver_type)
            self._CheckSolve(primal, self._CreateMatrix(), "reused", solver_type)

    def test_ChangedValues(self):
        for solver_type, primal, adjoint, action, *_ in self._ForEachSolverType():
            self._CheckSolve(primal, self._CreateMatrix(), "full factorization", solver_type)
            for factor in [2.0, 1e6, 1e-6]:
                self._CheckSolve(primal, self._CreateMatrix(factor), action, solver_type)
                self._CheckSolve(adjoint, self._CreateMatrix(factor), "reused", solver_type)

    def test_ChangedPattern(self):
        for solver_type, primal, adjoint, *_ in self._ForEachSolverType():
            self._CheckSolve(primal, self._CreateMatrix(), "full factorization", solver_type)
            self._CheckSolve(adjoint, self._CreateMatrix(bandwidth=3), "sparsity pattern is different", solver_type)
            self._CheckSolve(primal, self._CreateMatrix(size=70), "sparsity pattern is different", solver_type)
            self._CheckSolve(adjoint, self._CreateMatrix(size=70), "reused", solver_type)

    def test_Indefinite(self):
        for solver_type, primal, adjoint, action, supports_indefinite, _ in self._ForEachSolverType():
            if supports_indefinite:
                self._CheckSolve(primal, self._CreateMatrix(), "full factorization", solver_type)
                # signs of some of the pivots change, hence the pivoting may change as well
                A = self._CreateMatrix()
                for i in range(0, self.size, 3):
                    A[i, i] *= -1.0
                self._CheckSolve(primal, A, action, solver_type)
                self._CheckSolve(adjoint, A, "reused", solver_type)

    def test_NonSymmetricIsNotReusedForTransposed(self):
        for solver_type, primal, adjoint, _, _, supports_non_symmetric in self._ForEachSolverType():
            if supports_non_symmetric:
                self._CheckSolve(primal, self._CreateMatrix(skew=0.3), "full factorization", solver_type)
                self._CheckSolve(adjoint, self._CreateMatrix(skew=-0.3), "matrix values are different", solver_type)


@KratosUnittest.skipIf(not LinearSolversApplication.HasMKL(), "Kratos was compiled without MKL support.")
class TestSharedDirectSolver(SharedDirectSolverTestCase):
    def test_ValueTolerance(self):
        primal, adjoint = [self._CreateSolver("pardiso_llt_shared", "K") for _ in range(2)]
        self._CheckSolve(primal, self._CreateMatrix(), "full factorization")
        # round-off of the assembly
        self._CheckSolve(adjoint, self._CreateMatrix(1.0 + 4e-16), "reused")
        # a small but real change in all, in a single diagonal and in a single off-diagonal entry
        self._CheckSolve(adjoint, self._CreateMatrix(1.0 + 1e-8), "matrix values are different")
        for i, j in [(7, 7), (7, 8)]:
            self._CheckSolve(primal, self._CreateMatrix(), "numeric factorization only")
            A = self._CreateMatrix()
            A[i, j] += 1e-8
            A[j, i] = A[i, j]
            self._CheckSolve(adjoint, A, "1 of" if i == j else "2 of")

    def test_DifferentIds(self):
        solver_1 = self._CreateSolver("pardiso_llt_shared", "K1")
        solver_2 = self._CreateSolver("pardiso_llt_shared", "K2")
        self._CheckSolve(solver_1, self._CreateMatrix(), "full factorization")
        self._CheckSolve(solver_2, self._CreateMatrix(), "nothing is factorized yet")

    def test_DifferentSolverTypesDoNotShare(self):
        solver_1 = self._CreateSolver("pardiso_llt_shared", "K")
        solver_2 = self._CreateSolver("pardiso_lu_shared", "K")
        self._CheckSolve(solver_1, self._CreateMatrix(), "full factorization")
        self._CheckSolve(solver_2, self._CreateMatrix(), "nothing is factorized yet")

    def test_Lifetime(self):
        primal, adjoint = [self._CreateSolver("pardiso_llt_shared", "K") for _ in range(2)]
        self._CheckSolve(primal, self._CreateMatrix(), "full factorization")
        del primal
        self._CheckSolve(adjoint, self._CreateMatrix(), "reused")
        self._CheckSolve(adjoint, self._CreateMatrix(3.0), "numeric factorization only")
        del adjoint
        # nobody uses the factorization anymore, hence it is gone
        self._CheckSolve(self._CreateSolver("pardiso_llt_shared", "K"), self._CreateMatrix(3.0), "nothing is factorized yet")

    def test_FailedFactorizationIsNotReused(self):
        primal, adjoint = [self._CreateSolver("pardiso_llt_shared", "K") for _ in range(2)]
        self._CheckSolve(primal, self._CreateMatrix(), "full factorization")
        # not positive definite
        for solver in [primal, adjoint]:
            with self.assertRaisesRegex(RuntimeError, "Decomposition failed"):
                self._CheckSolve(solver, self._CreateMatrix(-1.0), "")
        self._CheckSolve(adjoint, self._CreateMatrix(), "full factorization")

    def test_Nan(self):
        primal, adjoint = [self._CreateSolver("pardiso_lu_shared", "K") for _ in range(2)]
        self._CheckSolve(primal, self._CreateMatrix(), "full factorization", "pardiso_lu")
        A = self._CreateMatrix()
        A[3, 3] = float("nan")
        b = KratosMultiphysics.Vector(self.size, 1.0)
        x = KratosMultiphysics.Vector(self.size, 0.0)
        try:
            adjoint.Solve(A, x, b)
        except RuntimeError:
            pass
        self.assertNotIn("reused", str(adjoint))
        self.assertIn("1 are NaN or infinite", str(adjoint))

    def test_InterleavedSteps(self):
        # the factorization of "primal" is replaced between its initialization and its solution
        primal, adjoint = [self._CreateSolver("pardiso_llt_shared", "K") for _ in range(2)]
        A, A_other = self._CreateMatrix(), self._CreateMatrix(2.0)
        b = KratosMultiphysics.Vector(self.size, 1.0)
        x, x_ref = KratosMultiphysics.Vector(self.size, 0.0), KratosMultiphysics.Vector(self.size, 0.0)
        primal.InitializeSolutionStep(A, x, b)
        adjoint.InitializeSolutionStep(A_other, x, b)
        primal.PerformSolutionStep(A, x, b)
        self._CreateSolver("pardiso_llt", "").Solve(A, x_ref, b)
        self.assertVectorAlmostEqual(x, x_ref, 13)

    def test_MatrixRightHandSide(self):
        primal, adjoint = [self._CreateSolver("pardiso_llt_shared", "K") for _ in range(2)]
        A = self._CreateMatrix()
        self._CheckSolve(primal, A, "full factorization")
        B = KratosMultiphysics.Matrix(self.size, 3)
        for i in range(self.size):
            for j in range(3):
                B[i, j] = 1.0 + (i * (j + 2)) % 7
        X, X_ref = KratosMultiphysics.Matrix(self.size, 3), KratosMultiphysics.Matrix(self.size, 3)
        self.assertTrue(adjoint.Solve(A, X, B))
        self.assertIn("reused", str(adjoint))
        self._CreateSolver("pardiso_llt", "").Solve(A, X_ref, B)
        self.assertMatrixAlmostEqual(X, X_ref, 13)

    def test_Warnings(self):
        def get_log(function) -> str:
            file_name = "test_shared_direct_solver.log"
            logger_output = KratosMultiphysics.FileLoggerOutput(file_name)
            KratosMultiphysics.Logger.AddOutput(logger_output)
            try:
                function()
                KratosMultiphysics.Logger.Flush()
                with open(file_name) as file:
                    return file.read()
            finally:
                KratosMultiphysics.Logger.RemoveOutput(logger_output)
                DeleteFileIfExisting(file_name)

        primal, adjoint = [self._CreateSolver("pardiso_llt_shared", "K") for _ in range(2)]
        # the first factorization, the reuse and a changed matrix of the owner are expected
        self.assertNotIn("CANNOT", get_log(lambda: self._CheckSolve(primal, self._CreateMatrix(), "full factorization")))
        self.assertNotIn("CANNOT", get_log(lambda: self._CheckSolve(adjoint, self._CreateMatrix(), "reused")))
        self.assertNotIn("CANNOT", get_log(lambda: self._CheckSolve(primal, self._CreateMatrix(2.0), "numeric factorization only")))
        # the others are expected to reuse
        self.assertIn("CANNOT REUSE the shared factorization: the matrix values are different [ max relative difference = 0.5",
            get_log(lambda: self._CheckSolve(adjoint, self._CreateMatrix(), "numeric factorization only")))
        self.assertIn("CANNOT REUSE the shared factorization: the sparsity pattern is different [ size = 70",
            get_log(lambda: self._CheckSolve(adjoint, self._CreateMatrix(size=70), "full factorization")))
        self.assertIn("CANNOT SHARE: the id is already used by a solver of type",
            get_log(lambda: self._CreateSolver("pardiso_lu_shared", "K")))

    def test_MissingId(self):
        with self.assertRaisesRegex(RuntimeError, "factorization_id"):
            self._CreateSolver("pardiso_llt_shared", "")


if __name__ == '__main__':
    KratosUnittest.main()
