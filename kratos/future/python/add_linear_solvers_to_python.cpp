
//    |  /           |
//    ' /   __| _` | __|  _ \   __|
//    . \  |   (   | |   (   |\__ `
//   _|\_\_|  \__,_|\__|\___/ ____/
//                   Multi-Physics
//
//  License:         BSD License
//                   Kratos default license: kratos/license.txt
//
//  Main authors:    Ruben Zorrilla
//
//

// System includes

// External includes

// Project includes
#include "includes/define_python.h"

// Future Extensions
#include "future/containers/define_linear_algebra_serial.h"
#include "future/containers/linear_system.h"
#include "future/python/add_linear_solvers_to_python.h"
#include "future/linear_solvers/amgcl_solver.h"
#include "future/linear_solvers/cg_solver.h"
#include "future/linear_solvers/eigen_sparse_lu_solver.h"
#include "future/linear_solvers/linear_solver.h"
#include "future/linear_solvers/iterative_solver.h"
#include "future/linear_solvers/rigid_body_mode_pinning_solver.h"
#include "future/linear_solvers/skyline_lu_factorization_solver.h"

namespace Kratos::Future::Python
{

namespace py = pybind11;

void AddLinearSolversToPython(py::module& m)
{
    using LinearSystemType = Future::LinearSystem<SerialLinearAlgebraTraits>;

    using LinearSolverType = Future::LinearSolver<SerialLinearAlgebraTraits>;
    py::class_<LinearSolverType, typename LinearSolverType::Pointer>(m, "LinearSolver")
        .def(py::init<>())
        .def("Initialize", py::overload_cast<LinearSystemType&>(&LinearSolverType::Initialize))
        .def("InitializeSolutionStep", &LinearSolverType::InitializeSolutionStep)
        .def("PerformSolutionStep", &LinearSolverType::PerformSolutionStep)
        .def("FinalizeSolutionStep", &LinearSolverType::FinalizeSolutionStep)
        .def("Clear", &LinearSolverType::Clear)
        // .def("__str__", PrintObject<LinearSolverType>)
        .def("PrepareAdditionalData", &LinearSolverType::PrepareAdditionalData)
        .def("RequiresAdditionalData", &LinearSolverType::RequiresAdditionalData)
        .def("GetTolerance", &LinearSolverType::GetTolerance)
        .def("GetIterationsNumber", &LinearSolverType::GetIterationsNumber)
    ;

    using DirectSolverType = Future::DirectSolver<SerialLinearAlgebraTraits>;
    py::class_<DirectSolverType, typename DirectSolverType::Pointer, LinearSolverType>(m, "DirectSolver")
        .def(py::init<>())
        // .def("__str__", PrintObject<DirectSolverType>)
    ;

    using IterativeSolverType = Future::IterativeSolver<SerialLinearAlgebraTraits>;
    py::class_<IterativeSolverType, typename IterativeSolverType::Pointer, LinearSolverType>(m, "IterativeSolver")
        .def(py::init<>())
        // .def("__str__", PrintObject<IterativeSolverType>)
    ;

    using SkylineLUFactorizationSolverType = Future::SkylineLUFactorizationSolver<SerialLinearAlgebraTraits>;
    py::class_<SkylineLUFactorizationSolverType, SkylineLUFactorizationSolverType::Pointer, DirectSolverType>(m, "SkylineLUFactorizationSolver")
        .def(py::init<>())
        .def(py::init<Parameters>())
        // .def("__str__", PrintObject<SkylineLUFactorizationSolverType>)
    ;

    using CGSolverType = Future::CGSolver<SerialLinearAlgebraTraits>;
    py::class_<CGSolverType, CGSolverType::Pointer, IterativeSolverType>(m, "CGSolver")
        .def(py::init<>())
        .def(py::init<Parameters>())
        // .def("__str__", PrintObject<CGSolverType>)
    ;

    using EigenSparseLUSolverType = Future::EigenSparseLUSolver<SerialLinearAlgebraTraits>;
    py::class_<EigenSparseLUSolverType, EigenSparseLUSolverType::Pointer, DirectSolverType>(m, "EigenSparseLUSolver")
        .def(py::init<>())
        .def(py::init<Parameters>())
        // .def("__str__", PrintObject<EigenSparseLUSolverType>)
    ;

    using RigidBodyModePinningSolverType = Future::RigidBodyModePinningSolver<SerialLinearAlgebraTraits>;
    py::class_<RigidBodyModePinningSolverType, RigidBodyModePinningSolverType::Pointer, LinearSolverType>(m, "RigidBodyModePinningSolver")
        .def(py::init<typename LinearSolverType::Pointer, double>(), py::arg("p_linear_solver"), py::arg("residual_tolerance") = 1.0e-8)
        .def(py::init<>())
        .def(py::init<Parameters>())
        // .def("__str__", PrintObject<RigidBodyModePinningSolverType>)
    ;

    py::enum_<Future::AMGCLSmoother>(m, "AMGCLSmoother")
        .value("SPAI0", SPAI0)
        .value("SPAI1", SPAI1)
        .value("ILU0", ILU0)
        .value("DAMPED_JACOBI", DAMPED_JACOBI)
        .value("GAUSS_SEIDEL", GAUSS_SEIDEL)
        .value("CHEBYSHEV", CHEBYSHEV)
    ;

    py::enum_<Future::AMGCLIterativeSolverType>(m, "AMGCLIterativeSolverType")
        .value("GMRES", GMRES)
        .value("LGMRES", LGMRES)
        .value("FGMRES", FGMRES)
        .value("BICGSTAB", BICGSTAB)
        .value("CG", CG)
        .value("BICGSTAB_WITH_GMRES_FALLBACK", BICGSTAB_WITH_GMRES_FALLBACK)
        .value("BICGSTAB2", BICGSTAB2)
    ;

    py::enum_<Future::AMGCLCoarseningType>(m, "AMGCLCoarseningType")
        .value("RUGE_STUBEN", RUGE_STUBEN)
        .value("AGGREGATION", AGGREGATION)
        .value("SA", SA)
        .value("SA_EMIN", SA_EMIN)
    ;

    using AMGCLSolverType = Future::AMGCLSolver<SerialLinearAlgebraTraits>;
    py::class_<AMGCLSolverType, typename AMGCLSolverType::Pointer, LinearSolverType>(m, "AMGCLSolver")
        .def(py::init<AMGCLSmoother, AMGCLIterativeSolverType, double, int, int, int>())
        .def(py::init<AMGCLSmoother, AMGCLIterativeSolverType, AMGCLCoarseningType, double, int, int, int, bool>())
        .def(py::init<>())
        .def(py::init<Parameters>())
        .def("GetResidualNorm", &AMGCLSolverType::GetResidualNorm)
    ;

}

}  // namespace Kratos::Future::Python.

