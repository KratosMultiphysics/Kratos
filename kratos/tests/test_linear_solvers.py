import json
import KratosMultiphysics
import KratosMultiphysics.KratosUnittest as KratosUnittest
import os

def GetFilePath(fileName):
    return os.path.join(os.path.dirname(os.path.realpath(__file__)), fileName)


class TestLinearSolvers(KratosUnittest.TestCase):

    def _RunParametrized(self, my_params_string, matrix_name=None, rhs_scaling=1.0):
        all_settings = KratosMultiphysics.Parameters( my_params_string )

        for i in range(all_settings["test_list"].size()):
            settings = all_settings["test_list"][i]
            if matrix_name is None:
                self._auxiliary_test_function(settings, rhs_scaling=rhs_scaling)
            else:
                self._auxiliary_test_function(settings, matrix_name, rhs_scaling)

    def _auxiliary_test_function(self, settings, matrix_name="auxiliar_files_for_python_unittest/sparse_matrix_files/A.mm", rhs_scaling=1.0):
        space = KratosMultiphysics.SparseSpace()

        #read the matrices
        A = KratosMultiphysics.SparseMatrix()
        file_read = KratosMultiphysics.ReadMatrixMarketMatrix(GetFilePath(matrix_name),A)
        self.assertTrue(file_read, msg="The MatrixFile could not be read")

        Aoriginal = KratosMultiphysics.SparseMatrix(A) #create a copy of A

        n = A.Size1()
        b = KratosMultiphysics.SparseVector(n)
        space.SetToZeroVector(b)

        for i in range(n):
            b[i] = (i/n) * rhs_scaling

        x = KratosMultiphysics.SparseVector(n)
        #KratosMultiphysics.ReadMatrixMarketVector("b.mm",b)

        boriginal = KratosMultiphysics.SparseVector(n) #create a copy of b
        space.SetToZeroVector(boriginal)
        space.UnaliasedAdd(boriginal, 1.0, b)

        space.SetToZeroVector(x)

        #construct the solver
        from KratosMultiphysics import python_linear_solver_factory as linear_solver_factory
        linear_solver = linear_solver_factory.ConstructSolver(settings)

        #solve
        linear_solver.Solve(A,x,b)

        #test the results
        tmp = KratosMultiphysics.SparseVector(n)
        space.SetToZeroVector(tmp)
        space.Mult(Aoriginal,x,tmp)

        check = KratosMultiphysics.SparseVector(n)
        space.SetToZeroVector(check)
        space.UnaliasedAdd(check, 1.0, boriginal)
        space.UnaliasedAdd(check, -1.0, tmp)

        achieved_norm = space.TwoNorm(check)

        tolerance = 1e-9
        if(settings.Has("tolerance")):
            tolerance = settings["tolerance"].GetDouble()

        target_norm = tolerance*space.TwoNorm(boriginal)

        if(not (achieved_norm <= target_norm)):
            KratosMultiphysics.Logger.PrintInfo("Test linear solvers: ", "Echo of settings for failing test:\n", settings.PrettyPrintJsonString())
            KratosMultiphysics.Logger.PrintInfo("Test linear solvers: ", "Achieved_norm",achieved_norm, "\n", "Target_norm", target_norm)
        self.assertTrue(achieved_norm <= target_norm)


    def test_tfqmr_in_core(self):
        self._RunParametrized("""
            {
                "test_list" : [
                    {
                        "solver_type" : "tfqmr",
                        "tolerance" : 1.0e-6,
                        "max_iteration" : 500,
                        "preconditioner_type" : "ilu0"
                    },
                    {
                        "solver_type" : "tfqmr",
                        "tolerance" : 1.0e-6,
                        "max_iteration" : 500,
                        "preconditioner_type" : "diagonal"
                    },
                    {
                        "solver_type" : "tfqmr",
                        "tolerance" : 1.0e-6,
                        "max_iteration" : 1000,
                        "preconditioner_type" : "none"
                    }
                ]
            }
            """)

    def test_cg_in_core(self):
        self._RunParametrized("""
            {
                "test_list" : [
                    {
                        "solver_type" : "cg",
                        "tolerance" : 1.0e-6,
                        "max_iteration" : 500,
                        "preconditioner_type" : "diagonal"
                    },
                    {
                        "solver_type" : "cg",
                        "tolerance" : 1.0e-6,
                        "max_iteration" : 1000,
                        "preconditioner_type" : "none"
                    }
                ]
            }
            """)

    def test_deflated_cg_in_core(self):
        self._RunParametrized("""
            {
                "test_list" : [
                    {
                        "solver_type" : "deflated_cg"
                    }
                ]
            }
            """)

    def test_bicgstab_in_core(self):
        self._RunParametrized("""
            {
                "test_list" : [
                    {
                        "solver_type" : "bicgstab",
                        "tolerance" : 1.0e-6,
                        "max_iteration" : 500,
                        "preconditioner_type" : "ilu0",
                        "scaling": false
                    },
                    {
                        "solver_type" : "bicgstab",
                        "tolerance" : 1.0e-6,
                        "max_iteration" : 500,
                        "preconditioner_type" : "ilu0",
                        "scaling": false
                    },
                    {
                        "solver_type" : "bicgstab",
                        "tolerance" : 1.0e-6,
                        "max_iteration" : 500,
                        "preconditioner_type" : "diagonal"
                    },
                    {
                        "solver_type" : "bicgstab",
                        "tolerance" : 1.0e-6,
                        "max_iteration" : 500,
                        "preconditioner_type" : "none"
                    }
                ]
            }
            """)

    def test_scaling_solver_reuses_system(self):
        from KratosMultiphysics import python_linear_solver_factory

        settings = KratosMultiphysics.Parameters('''{
            "solver_type": "bicgstab",
            "preconditioner_type": "none",
            "scaling": true
        }''')
        solver = python_linear_solver_factory.ConstructSolver(settings)
        matrix = KratosMultiphysics.SparseMatrix(2, 2)
        matrix[0, 0] = 4.0
        matrix[1, 1] = 9.0
        matrix.Compress()
        rhs = KratosMultiphysics.Vector([4.0, 18.0])
        solution = KratosMultiphysics.Vector([0.0, 0.0])

        self.assertTrue(solver.Solve(matrix, solution, rhs))
        self.assertVectorAlmostEqual(solution, [1.0, 2.0])
        self.assertEqual((matrix[0, 0], matrix[1, 1]), (4.0, 9.0))
        self.assertEqual(list(rhs), [4.0, 18.0])

        # The previous solution is an exact initial guess for the reused system.
        self.assertTrue(solver.Solve(matrix, solution, rhs))
        self.assertVectorAlmostEqual(solution, [1.0, 2.0])
        self.assertEqual(solver.GetIterationsNumber(), 0)

    def test_bicgstab_exactly_preconditioned(self):
        """A tridiagonal system, on which ILU0 drops no fill-in and is therefore an exact
        factorization. The preconditioned Krylov iteration then reaches the solution within
        its first iteration, so the update it accumulated there is the whole answer: a solver
        that treats that degenerate case as a failure and leaves the unknowns untouched
        returns a zero correction, which no caller can distinguish from "nothing to do".

        Covered with scaling both off and on, since the scaled variant is what the
        GeoMechanics transient groundwater flow tests exercise.
        """
        self._RunParametrized("""
            {
                "test_list" : [
                    {
                        "solver_type" : "bicgstab",
                        "tolerance" : 1.0e-6,
                        "max_iteration" : 500,
                        "preconditioner_type" : "ilu0",
                        "scaling": false
                    },
                    {
                        "solver_type" : "bicgstab",
                        "tolerance" : 1.0e-6,
                        "max_iteration" : 500,
                        "preconditioner_type" : "ilu0",
                        "scaling": true
                    }
                ]
            }
            """,
            "auxiliar_files_for_python_unittest/sparse_matrix_files/tridiagonal_A.mm",
            rhs_scaling=1.0e-8)

    def test_skyline_lu(self):
        self._RunParametrized("""
            {
                "test_list" : [
                    {
                        "solver_type" : "skyline_lu_factorization",
                        "scaling": false
                    }
                ]
            }
            """)

    def test_bicgstab_iluk(self):
        self._RunParametrized("""
            {
                "test_list" : [
                    {

                        "solver_type" : "amgcl",
                        "smoother_type":"iluk",
                        "krylov_type": "bicgstab",
                        "coarsening_type": "aggregation",
                        "max_iteration": 100,
                        "provide_coordinates": false,
                        "gmres_krylov_space_dimension": 100,
                        "verbosity" : 0,
                        "tolerance": 1e-6,
                        "scaling": false,
                        "block_size": 1,
                        "use_block_matrices_if_possible" : true,
                        "coarse_enough" : 100
                    }
                ]
            }
            """)

    def test_lgmres_iluk(self):
        self._RunParametrized("""
            {
                "test_list" : [
                    {

                        "solver_type" : "amgcl",
                        "smoother_type":"iluk",
                        "krylov_type": "lgmres",
                        "coarsening_type": "aggregation",
                        "max_iteration": 300,
                        "provide_coordinates": false,
                        "gmres_krylov_space_dimension": 100,
                        "verbosity" : 0 ,
                        "tolerance": 1e-6,
                        "scaling": false,
                        "block_size": 1,
                        "use_block_matrices_if_possible" : true,
                        "coarse_enough" : 100
                    }
                ]
            }
            """)

    def test_amgcl_echo_level(self):
        from KratosMultiphysics import python_linear_solver_factory

        cases = (
            ({}, False),
            ({"echo_level": 0}, False),
            ({"verbosity": 0}, False),
            ({"echo_level": 1}, False),
            ({"echo_level": 2}, True),
            ({"verbosity": 2}, True),
            ({"echo_level": 0, "verbosity": 2}, False),
            ({"echo_level": 2, "verbosity": 0}, True),
            ({"echo_level": 0, "direct_settings": {"solver": {"verbose": True}}}, True),
        )
        for settings, expected_verbose in cases:
            with self.subTest(settings=settings):
                parameters = KratosMultiphysics.Parameters(json.dumps({"solver_type": "amgcl", **settings}))
                solver = python_linear_solver_factory.ConstructSolver(parameters)
                self._assert_amgcl_verbose(solver, expected_verbose)

    def test_amgcl_constructor_verbosity(self):
        solver = KratosMultiphysics.AMGCLSolver("ilu0", "gmres", 1e-6, 100, verbosity=2)
        self._assert_amgcl_verbose(solver, True)

    def _assert_amgcl_verbose(self, solver, expected_verbose):
        solver_data = str(solver)
        settings = json.loads(solver_data[solver_data.index("{"):])
        self.assertEqual(settings["solver"]["verbose"], str(expected_verbose).lower())

    def test_amgcl_unpreconditioned(self):
        self._RunParametrized("""
            {
                "test_list" : [
                    {
                        "solver_type" : "amgcl",
                        "krylov_type": "bicgstab",
                        "preconditioner_type": "dummy",
                        "verbosity" : 1
                    },
                    {
                        "solver_type" : "amgcl",
                        "krylov_type": "gmres",
                        "preconditioner_type": "dummy",
                        "verbosity" : 1
                    },
                    {
                        "solver_type" : "amgcl",
                        "krylov_type": "lgmres",
                        "preconditioner_type": "dummy",
                        "verbosity" : 1
                    }
                ]
            }
            """)

    def test_amgcl_no_amg_only_preconditioner(self):
        self._RunParametrized("""
            {
                "test_list" : [
                    {
                        "solver_type" : "amgcl",
                        "krylov_type": "lgmres",
                        "smoother_type":"ilu0",
                        "preconditioner_type": "relaxation",
                        "verbosity" : 1
                    },
                    {
                        "solver_type" : "amgcl",
                        "krylov_type": "lgmres",
                        "smoother_type":"ilu0",
                        "preconditioner_type": "relaxation",
                        "verbosity" : 1,
                        "block_size" : 2
                    },
                    {
                        "solver_type" : "amgcl",
                        "krylov_type": "lgmres",
                        "smoother_type":"iluk",
                        "preconditioner_type": "relaxation",
                        "verbosity" : 1
                    },
                    {
                        "solver_type" : "amgcl",
                        "krylov_type": "lgmres",
                        "smoother_type":"spai0",
                        "preconditioner_type": "relaxation",
                        "verbosity" : 1
                    },
                    {
                        "solver_type" : "amgcl",
                        "krylov_type": "lgmres",
                        "smoother_type":"damped_jacobi",
                        "preconditioner_type": "relaxation",
                        "verbosity" : 1
                    },
                    {
                        "solver_type" : "amgcl",
                        "krylov_type": "lgmres",
                        "smoother_type":"gauss_seidel",
                        "preconditioner_type": "relaxation",
                        "verbosity" : 1
                    },
                    {
                        "solver_type" : "amgcl",
                        "krylov_type": "lgmres",
                        "smoother_type":"chebyshev",
                        "preconditioner_type": "relaxation",
                        "verbosity" : 1
                    }
                ]
            }
            """)

    def test_amgcl_bicgstab_ilu0(self):
        self._RunParametrized("""
            {
                "test_list" : [
                    {
                        "solver_type" : "amgcl",
                        "smoother_type":"ilu0",
                        "krylov_type": "bicgstab",
                        "coarsening_type": "aggregation",
                        "max_iteration": 100,
                        "provide_coordinates": false,
                        "gmres_krylov_space_dimension": 100,
                        "verbosity" : 0,
                        "tolerance": 1e-6,
                        "scaling": false,
                        "block_size": 1,
                        "use_block_matrices_if_possible" : true,
                        "coarse_enough" : 100
                    }
                ]
            }
            """)

    def test_amgcl_idr_ilu0(self):
        self._RunParametrized("""
            {
                "test_list" : [
                    {
                        "solver_type" : "amgcl",
                        "smoother_type":"ilu0",
                        "krylov_type": "idrs",
                        "coarsening_type": "aggregation",
                        "max_iteration": 100,
                        "provide_coordinates": false,
                        "gmres_krylov_space_dimension": 100,
                        "verbosity" : 0,
                        "tolerance": 1e-6,
                        "scaling": false,
                        "block_size": 1,
                        "use_block_matrices_if_possible" : true,
                        "coarse_enough" : 100
                    }
                ]
            }
            """)

    def test_amgcl_bicgstab_spai0(self):
        self._RunParametrized("""
            {
                "test_list" : [
                    {
                        "solver_type" : "amgcl",
                        "smoother_type":"spai0",
                        "krylov_type": "bicgstab",
                        "coarsening_type": "aggregation",
                        "max_iteration": 100,
                        "provide_coordinates": false,
                        "gmres_krylov_space_dimension": 100,
                        "verbosity" : 1,
                        "tolerance": 1e-6,
                        "scaling": false,
                        "block_size": 1,
                        "use_block_matrices_if_possible" : true,
                        "coarse_enough" : 100
                    }
                ]
            }
            """)

    def test_cg_spai0(self):
        self._RunParametrized("""
            {
                "test_list" : [
                    {

                        "solver_type" : "amgcl",
                        "smoother_type":"spai0",
                        "krylov_type": "cg",
                        "coarsening_type": "ruge_stuben",
                        "max_iteration": 100,
                        "provide_coordinates": false,
                        "gmres_krylov_space_dimension": 100,
                        "verbosity" : 1,
                        "tolerance": 1e-6,
                        "scaling": false,
                        "block_size": 1,
                        "use_block_matrices_if_possible" : true,
                        "coarse_enough" : 100
                    }
                ]
            }
            """)


    def test_amgcl_bicgstabl(self):
        self._RunParametrized("""
            {
                "test_list" : [
                {

                        "solver_type" : "amgcl",
                        "smoother_type":"iluk",
                        "krylov_type": "bicgstabl",
                        "coarsening_type": "aggregation",
                        "max_iteration": 100,
                        "provide_coordinates": false,
                        "gmres_krylov_space_dimension": 100,
                        "verbosity" : 0,
                        "tolerance": 1e-6,
                        "scaling": false,
                        "block_size": 1,
                        "use_block_matrices_if_possible" : true,
                        "coarse_enough" : 100
                }]
            }
            """)

if __name__ == '__main__':
    KratosMultiphysics.Logger.GetDefaultOutput().SetSeverity(KratosMultiphysics.Logger.Severity.WARNING)
    KratosUnittest.main()
