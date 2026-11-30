//    |  /           |
//    ' /   __| _` | __|  _ \   __|
//    . \  |   (   | |   (   |\__ `
//   _|\_\_|  \__,_|\__|\___/ ____/
//                   Multi-Physics
//
//  License:         BSD License
//                   Kratos default license: kratos/license.txt
//

#pragma once

// System includes
#include <sstream>

// Project includes
#include "factories/linear_solver_factory.h"
#include "linear_solvers/linear_solver.h"
#include "linear_solvers/rigid_body_mode_pinning_kernel.h"

namespace Kratos
{
///@name Kratos Classes
///@{

/**
 * @class RigidBodyModePinningSolver
 * @ingroup KratosCore
 * @brief Linear solver wrapper that removes the (effective) rigid body modes of the
 *        unconstrained components of the system (including frictionless contact sliding
 *        and coupled multi-body mechanisms) by pinning a minimal set of DOFs, and returns
 *        the minimum-norm solution.
 * @details The algorithm is implemented by RigidBodyModePinningKernel; this class only
 *          wires it into the linear solver interface:
 *            - ProvideAdditionalData   -> partitions element-topology bodies, builds Z and
 *                                         analytically Dirichlet-reduced per-body candidates Q_c
 *            - InitializeSolutionStep  -> runs local per-body (K @ R_c) deflation + coupled-cluster
 *                                         remainder SVD and pins A in place
 *            - PerformSolutionStep     -> inner solve + rigid body projection of rX
 *          Modes are accepted only if ||A z|| <= residual_tolerance * scale * ||z||, and the
 *          detection is recomputed at every solution step.
 * @note The rows of A are modified in place (as ScalingSolver does): the matrix must be
 *       re-assembled before the next call to InitializeSolutionStep.
 * @tparam TSparseSpaceType The sparse space definition
 * @tparam TDenseSpaceType The dense space definition
 * @tparam TReordererType The reorder considered
 */
template<class TSparseSpaceType, class TDenseSpaceType,
         class TReordererType = Reorderer<TSparseSpaceType, TDenseSpaceType> >
class RigidBodyModePinningSolver
    : public LinearSolver<TSparseSpaceType, TDenseSpaceType, TReordererType>
{
public:
    ///@name Type Definitions
    ///@{

    KRATOS_CLASS_POINTER_DEFINITION(RigidBodyModePinningSolver);

    using BaseType = LinearSolver<TSparseSpaceType, TDenseSpaceType, TReordererType>;
    using SparseMatrixType = typename TSparseSpaceType::MatrixType;
    using VectorType = typename TSparseSpaceType::VectorType;
    using LinearSolverFactoryType = LinearSolverFactory<TSparseSpaceType, TDenseSpaceType>;
    using IndexType = typename BaseType::IndexType;
    using KernelType = RigidBodyModePinningKernel<SparseMatrixType, VectorType>;

    ///@}
    ///@name Life Cycle
    ///@{

    /**
     * @brief Constructor without parameters
     * @param pLinearSolver The linear solver to be wrapped
     * @param Tolerance Legacy energy tolerance parameter (kept for API compatibility)
     * @param RankTolerance Legacy rank tolerance parameter (kept for API compatibility)
     * @param ResidualTolerance Relative RESIDUAL tolerance ||A z|| / (scale ||z||) used to accept modes
     * @param UseSvdDetection Legacy flag (residual SVD detection is now always active)
     */
    RigidBodyModePinningSolver(
        typename BaseType::Pointer pLinearSolver,
        const double Tolerance = 1.0e-6,
        const double RankTolerance = 1.0e-8,
        const double ResidualTolerance = 1.0e-8,
        const bool UseSvdDetection = true)
        : BaseType(),
          mpLinearSolver(pLinearSolver),
          mTolerance(Tolerance),
          mKernel(Tolerance, RankTolerance, ResidualTolerance, UseSvdDetection)
    {
        mEchoLevel = 0;
    }

    /**
     * @brief Constructor from parameters
     */
    RigidBodyModePinningSolver(Parameters ThisParameters = Parameters(R"({})"))
        : BaseType()
    {
        KRATOS_TRY

        Parameters default_parameters(R"({
            "solver_type"           : "rigid_body_mode_pinning",
            "inner_solver_settings" : {
                "solver_type" : "skyline_lu_factorization"
            },
            "tolerance"             : 1.0e-6,
            "rank_tolerance"        : 1.0e-8,
            "residual_tolerance"    : 1.0e-8,
            "use_svd_detection"     : true,
            "use_element_topology"  : true,
            "max_svd_candidates"    : 256,
            "echo_level"            : 0
        })");

        ThisParameters.ValidateAndAssignDefaults(default_parameters);

        mTolerance = ThisParameters["tolerance"].GetDouble();
        mKernel.SetTolerance(mTolerance);
        mKernel.SetRankTolerance(ThisParameters["rank_tolerance"].GetDouble());
        mKernel.SetResidualTolerance(ThisParameters["residual_tolerance"].GetDouble());
        mKernel.SetUseSvdDetection(ThisParameters["use_svd_detection"].GetBool());
        mKernel.SetUseElementTopology(ThisParameters["use_element_topology"].GetBool());
        mKernel.SetMaxSvdCandidates(static_cast<std::size_t>(ThisParameters["max_svd_candidates"].GetInt()));

        mEchoLevel = ThisParameters["echo_level"].GetInt();

        mpLinearSolver = LinearSolverFactoryType().Create(ThisParameters["inner_solver_settings"]);

        KRATOS_CATCH("")
    }

    RigidBodyModePinningSolver(const RigidBodyModePinningSolver& Other) = delete;

    ~RigidBodyModePinningSolver() override = default;

    ///@}
    ///@name Operators
    ///@{

    RigidBodyModePinningSolver& operator=(const RigidBodyModePinningSolver& Other) = delete;

    ///@}
    ///@name Operations
    ///@{

    void Initialize(SparseMatrixType& rA, VectorType& rX, VectorType& rB) override
    {
        mpLinearSolver->Initialize(rA, rX, rB);
    }

    /**
     * @brief Detects (or revalidates) and pins the rigid body modes in place, then
     *        delegates the initialization of the solution step to the wrapped solver.
     */
    void InitializeSolutionStep(SparseMatrixType& rA, VectorType& rX, VectorType& rB) override
    {
        if (this->IsConsistent(rA, rX, rB)) {
            mKernel.PinRigidBodyModes(rA, rX, rB, mEchoLevel);
        }
        mpLinearSolver->InitializeSolutionStep(rA, rX, rB);
    }

    /**
     * @brief Delegates the solution and removes the rigid body content of the solution,
     *        yielding the minimum-norm solution.
     */
    bool PerformSolutionStep(SparseMatrixType& rA, VectorType& rX, VectorType& rB) override
    {
        const bool success = mpLinearSolver->PerformSolutionStep(rA, rX, rB);
        if (success && mKernel.HasUnconstrainedModes()) {
            mKernel.FilterRigidBodyContent(rX);
        }
        return success;
    }

    void FinalizeSolutionStep(SparseMatrixType& rA, VectorType& rX, VectorType& rB) override
    {
        mpLinearSolver->FinalizeSolutionStep(rA, rX, rB);
    }

    void Clear() override
    {
        mpLinearSolver->Clear();
        mKernel.Clear();
    }

    /**
     * @brief Builds element-topology components, Z (n x M), and Dirichlet-reduced candidates.
     */
    void ProvideAdditionalData(
        SparseMatrixType& rA,
        VectorType& rX,
        VectorType& rB,
        typename ModelPart::DofsArrayType& rdof_set,
        ModelPart& r_model_part) override
    {
        mpLinearSolver->ProvideAdditionalData(rA, rX, rB, rdof_set, r_model_part);
        mKernel.BuildRigidBodyModes(rA, rdof_set, r_model_part);
    }

    bool AdditionalPhysicalDataIsNeeded() override
    {
        return true;
    }

    ///@}
    ///@name Access
    ///@{

    void SetTolerance(double NewTolerance) override
    {
        mTolerance = NewTolerance;
        mKernel.SetTolerance(NewTolerance);
    }

    double GetTolerance() override
    {
        return mTolerance;
    }

    void SetRankTolerance(double NewRankTolerance)
    {
        mKernel.SetRankTolerance(NewRankTolerance);
    }

    double GetRankTolerance() const
    {
        return mKernel.GetRankTolerance();
    }

    void SetResidualTolerance(double NewResidualTolerance)
    {
        mKernel.SetResidualTolerance(NewResidualTolerance);
    }

    double GetResidualTolerance() const
    {
        return mKernel.GetResidualTolerance();
    }

    void SetUseSvdDetection(bool UseSvdDetection)
    {
        mKernel.SetUseSvdDetection(UseSvdDetection);
    }

    bool GetUseSvdDetection() const
    {
        return mKernel.GetUseSvdDetection();
    }

    void SetUseElementTopology(bool UseElementTopology)
    {
        mKernel.SetUseElementTopology(UseElementTopology);
    }

    bool GetUseElementTopology() const
    {
        return mKernel.GetUseElementTopology();
    }

    KernelType& GetKernel() { return mKernel; }
    const KernelType& GetKernel() const { return mKernel; }

    ///@}
    ///@name Inquiry
    ///@{

    IndexType GetIterationsNumber() override
    {
        return mpLinearSolver->GetIterationsNumber();
    }

    ///@}
    ///@name Input and output
    ///@{

    std::string Info() const override
    {
        std::stringstream buffer;
        buffer << "Rigid body mode pinning solver. Uses internally the following linear solver "
               << mpLinearSolver->Info();
        return buffer.str();
    }

    void PrintInfo(std::ostream& rOStream) const override
    {
        rOStream << Info();
    }

    void PrintData(std::ostream& rOStream) const override
    {
        BaseType::PrintData(rOStream);
    }

    ///@}

private:
    ///@name Member Variables
    ///@{

    typename BaseType::Pointer mpLinearSolver;
    double mTolerance = 1.0e-6;
    int mEchoLevel = 0;
    KernelType mKernel;

    ///@}
}; // Class RigidBodyModePinningSolver

///@}
}  // namespace Kratos
