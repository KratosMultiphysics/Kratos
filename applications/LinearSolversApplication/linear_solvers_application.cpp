// KRATOS  _     _                       ____        _
//        | |   (_)_ __   ___  __ _ _ __/ ___|  ___ | |_   _____ _ __ ___
//        | |   | | '_ \ / _ \/ _` | '__\___ \ / _ \| \ \ / / _ \ '__/ __|
//        | |___| | | | |  __/ (_| | |   ___) | (_) | |\ V /  __/ |  \__ |
//        |_____|_|_| |_|\___|\__,_|_|  |____/ \___/|_| \_/ \___|_|  |___/ Application
//
//  Author: Thomas Oberbichler

// System includes

// External includes

// Project includes
#include "includes/define.h"
#include "includes/registry.h"
#include "linear_solvers_application.h"
#include "custom_factories/dense_linear_solver_factory.h"

#include "custom_solvers/eigen_sparse_cg_solver.h"
#include "custom_solvers/eigen_sparse_lu_solver.h"
#include "custom_solvers/eigen_sparse_ldlt_solver.h"
#include "custom_solvers/eigen_sparse_qr_solver.h"
#include "custom_solvers/eigen_direct_solver.h"
#include "custom_solvers/shared_eigen_direct_solver.h"
#include "custom_solvers/eigen_cholmod_solver.hpp" // EigenCholmodSolver
#include "custom_solvers/eigen_spqr_solver.hpp" // EigenSPQRSolver
#include "custom_solvers/eigen_umfpack_solver.hpp" // EigenUmfPackSolver

#if defined USE_EIGEN_MKL
#include "custom_solvers/eigen_pardiso_lu_solver.h"
#include "custom_solvers/eigen_pardiso_llt_solver.h"
#include "custom_solvers/eigen_pardiso_ldlt_solver.h"
#include "custom_solvers/mkl_ilu.hpp" // MKLILU0Smoother, MKLILUTSmoother
#include "mkl_service.h"
#endif

Kratos::KratosApplication* CreateApplication()
{
    return new Kratos::KratosLinearSolversApplication();
}

namespace Kratos
{

void KratosLinearSolversApplication::Register()
{
    KRATOS_INFO("") << "    Kratos  _     _                       ____        _\n"
                    << "           | |   (_)_ __   ___  __ _ _ __/ ___|  ___ | |_   _____ _ __ ___\n"
                    << "           | |   | | '_ \\ / _ \\/ _` | '__\\___ \\ / _ \\| \\ \\ / / _ \\ '__/ __|\n"
                    << "           | |___| | | | |  __/ (_| | |   ___) | (_) | |\\ V /  __/ |  \\__ \\\n"
                    << "           |_____|_|_| |_|\\___|\\__,_|_|  |____/ \\___/|_| \\_/ \\___|_|  |___/\n"
                    << "Initializing KratosLinearSolversApplication..." << std::endl;

    // Adding the eigen library to the list of registered libraries
    if (!Registry::HasItem("libraries.eigen")) {
        Registry::AddItem<std::string>("libraries.eigen");
    }

    RegisterDenseLinearSolvers();

    using complex = std::complex<double>;

    // Sparse LU Solver
    using SparseLUType = EigenDirectSolver<EigenSparseLUSolver<double>>;
    static auto SparseLUFactory = SparseLUType::Factory();
    KRATOS_REGISTER_LINEAR_SOLVER("sparse_lu", SparseLUFactory);

    using SharedSparseLUType = SharedEigenDirectSolver<EigenSparseLUSolver<double>>;
    static auto SharedSparseLUFactory = SharedSparseLUType::Factory();
    KRATOS_REGISTER_LINEAR_SOLVER("sparse_lu_shared", SharedSparseLUFactory);

    // Complex Sparse LU Solver
    using ComplexSparseLUType = EigenDirectSolver<EigenSparseLUSolver<complex>>;
    static auto ComplexSparseLUFactory = ComplexSparseLUType::Factory();
    KRATOS_REGISTER_COMPLEX_LINEAR_SOLVER("sparse_lu_complex", ComplexSparseLUFactory);

    // Sparse LDLT Solver
    using SparseLDLTType = EigenDirectSolver<EigenSparseLDLTSolver<double>>;
    static auto SparseLDLTFactory = SparseLDLTType::Factory();
    KRATOS_REGISTER_LINEAR_SOLVER("sparse_ldlt", SparseLDLTFactory);

    using SharedSparseLDLTType = SharedEigenDirectSolver<EigenSparseLDLTSolver<double>>;
    static auto SharedSparseLDLTFactory = SharedSparseLDLTType::Factory();
    KRATOS_REGISTER_LINEAR_SOLVER("sparse_ldlt_shared", SharedSparseLDLTFactory);

    // Complex Sparse LDLT Solver
    using ComplexSparseLDLTType = EigenDirectSolver<EigenSparseLDLTSolver<complex>>;
    static auto ComplexSparseLDLTFactory = ComplexSparseLDLTType::Factory();
    KRATOS_REGISTER_COMPLEX_LINEAR_SOLVER("sparse_ldlt_complex", ComplexSparseLDLTFactory);

    // Sparse QR Solver
    using SparseQRType = EigenDirectSolver<EigenSparseQRSolver<double>>;
    static auto SparseQRFactory = SparseQRType::Factory();
    KRATOS_REGISTER_LINEAR_SOLVER("sparse_qr", SparseQRFactory);

    // Sparse CG Solver
    using SparseCGType = EigenDirectSolver<EigenSparseCGSolver<double>>;
    static auto SparseCGFactory = SparseCGType::Factory();
    KRATOS_REGISTER_LINEAR_SOLVER("sparse_cg", SparseCGFactory);

#ifdef USE_EIGEN_MKL

    {
        MKLVersion mkl_version;
        mkl_get_version(&mkl_version);
        KRATOS_INFO("") << "Using Intel MKL version "
                        << mkl_version.MajorVersion << "." << mkl_version.MinorVersion << "." << mkl_version.UpdateVersion
                        << " build " << mkl_version.Build << std::endl
                        << "MKL processor: " << mkl_version.Processor << std::endl;
    }

    if (!Registry::HasItem("libraries.mkl")) {
        Registry::AddItem<std::string>("libraries.mkl");
    }

    // Pardiso LU Solver
    using PardisoLUType = EigenDirectSolver<EigenPardisoLUSolver<double>>;
    static auto PardisoLUFactory = PardisoLUType::Factory();
    KRATOS_REGISTER_LINEAR_SOLVER("pardiso_lu", PardisoLUFactory);

    // Pardiso LDLT Solver
    using PardisoLDLTType = EigenDirectSolver<EigenPardisoLDLTSolver<double>>;
    static auto PardisoLDLTFactory = PardisoLDLTType::Factory();
    KRATOS_REGISTER_LINEAR_SOLVER("pardiso_ldlt", PardisoLDLTFactory);

    // Pardiso LLT Solver
    using PardisoLLTType = EigenDirectSolver<EigenPardisoLLTSolver<double>>;
    static auto PardisoLLTFactory = PardisoLLTType::Factory();
    KRATOS_REGISTER_LINEAR_SOLVER("pardiso_llt", PardisoLLTFactory);

    // Pardiso solvers sharing the factorization between the solvers having the same "factorization_id"
    using SharedPardisoLUType = SharedEigenDirectSolver<EigenPardisoLUSolver<double>>;
    static auto SharedPardisoLUFactory = SharedPardisoLUType::Factory();
    KRATOS_REGISTER_LINEAR_SOLVER("pardiso_lu_shared", SharedPardisoLUFactory);

    using SharedPardisoLDLTType = SharedEigenDirectSolver<EigenPardisoLDLTSolver<double>>;
    static auto SharedPardisoLDLTFactory = SharedPardisoLDLTType::Factory();
    KRATOS_REGISTER_LINEAR_SOLVER("pardiso_ldlt_shared", SharedPardisoLDLTFactory);

    using SharedPardisoLLTType = SharedEigenDirectSolver<EigenPardisoLLTSolver<double>>;
    static auto SharedPardisoLLTFactory = SharedPardisoLLTType::Factory();
    KRATOS_REGISTER_LINEAR_SOLVER("pardiso_llt_shared", SharedPardisoLLTFactory);

    // Complex Pardiso LU Solver
    using ComplexPardisoLUType = EigenDirectSolver<EigenPardisoLUSolver<complex>>;
    static auto ComplexPardisoLUFactory = ComplexPardisoLUType::Factory();
    KRATOS_REGISTER_COMPLEX_LINEAR_SOLVER("pardiso_lu_complex", ComplexPardisoLUFactory);

    // Complex Pardiso LDLT Solver
    using ComplexPardisoLDLTType = EigenDirectSolver<EigenPardisoLDLTSolver<complex>>;
    static auto ComplexPardisoLDLTFactory = ComplexPardisoLDLTType::Factory();
    KRATOS_REGISTER_COMPLEX_LINEAR_SOLVER("pardiso_ldlt_complex", ComplexPardisoLDLTFactory);

    // Complex Pardiso LLT Solver
    using ComplexPardisoLLTType = EigenDirectSolver<EigenPardisoLLTSolver<complex>>;
    static auto ComplexPardisoLLTFactory = ComplexPardisoLLTType::Factory();
    KRATOS_REGISTER_COMPLEX_LINEAR_SOLVER("pardiso_llt_complex", ComplexPardisoLLTFactory);

    // MKL ILU smoothers: registered against the default (backend-selected)
    // space only — the linear-algebra backends are mutually exclusive.
    static auto mkl_ilu0_factory = StandardLinearSolverFactory<
        TDefaultSparseSpace<double>,
        TDefaultDenseSpace<double>,
        MKLILU0Smoother<TDefaultSparseSpace<double>,TDefaultDenseSpace<double>>
    >();
    KRATOS_REGISTER_LINEAR_SOLVER("mkl_ilu0", mkl_ilu0_factory);

    static auto mkl_ilut_factory = StandardLinearSolverFactory<
        TDefaultSparseSpace<double>,
        TDefaultDenseSpace<double>,
        MKLILUTSmoother<TDefaultSparseSpace<double>,TDefaultDenseSpace<double>>
    >();
    KRATOS_REGISTER_LINEAR_SOLVER("mkl_ilut", mkl_ilut_factory);

#endif // defined USE_EIGEN_MKL

#ifdef KRATOS_USE_EIGEN_SUITESPARSE
    // Real CHOLMOD.
    {
        static auto factory = EigenDirectSolver<EigenCholmodSolver<double>>::Factory();
        KRATOS_REGISTER_LINEAR_SOLVER("cholmod", factory);
    }

    // Real CHOLMOD sharing the factorization.
    {
        static auto factory = SharedEigenDirectSolver<EigenCholmodSolver<double>>::Factory();
        KRATOS_REGISTER_LINEAR_SOLVER("cholmod_shared", factory);
    }

    // Real SPQR.
    {
        static auto factory = EigenDirectSolver<EigenSPQRSolver<double>>::Factory();
        KRATOS_REGISTER_LINEAR_SOLVER("spqr", factory);
    }

    // Complex SPQR.
    {
        static auto factory = EigenDirectSolver<EigenSPQRSolver<complex>>::Factory();
        KRATOS_REGISTER_COMPLEX_LINEAR_SOLVER("spqr_complex", factory);
    }

    // Real UMFPACK.
    {
        static auto factory = EigenDirectSolver<EigenUmfPackSolver<double>>::Factory();
        KRATOS_REGISTER_LINEAR_SOLVER("umfpack", factory);
    }

    // Real UMFPACK sharing the factorization.
    {
        static auto factory = SharedEigenDirectSolver<EigenUmfPackSolver<double>>::Factory();
        KRATOS_REGISTER_LINEAR_SOLVER("umfpack_shared", factory);
    }

    // Complex UMFPACK.
    {
        static auto factory = EigenDirectSolver<EigenUmfPackSolver<complex>>::Factory();
        KRATOS_REGISTER_COMPLEX_LINEAR_SOLVER("umfpack_complex", factory);
    }
#endif // KRATOS_USE_EIGEN_SUITESPARSE
}

} // namespace Kratos