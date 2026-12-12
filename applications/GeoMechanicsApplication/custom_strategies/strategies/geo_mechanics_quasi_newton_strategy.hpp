// KRATOS___
//     //   ) )
//    //         ___      ___
//   //  ____  //___) ) //   ) )
//  //    / / //       //   / /
// ((____/ / ((____   ((___/ /  MECHANICS
//
//  License:         geo_mechanics_application/license.txt
//
//  Main authors:    Aron Noordam
//

#pragma once

// System includes
#include <algorithm>
#include <cmath>
#include <limits>
#include <vector>

// Project includes
#include "factories/linear_solver_factory.h"
#include "includes/define.h"
#include "includes/kratos_parameters.h"
#include "includes/model_part.h"
#include "linear_solvers/amgcl_solver.h"
#include "linear_solvers/direct_solver.h"
#include "solving_strategies/strategies/residualbased_newton_raphson_strategy.h"
#include "utilities/parallel_utilities.h"

// Application includes
#include "geo_mechanics_application_variables.h"

namespace Kratos
{

template <class TSparseSpace, class TDenseSpace, class TLinearSolver>
class GeoMechanicsQuasiNewtonStrategy
    : public ResidualBasedNewtonRaphsonStrategy<TSparseSpace, TDenseSpace, TLinearSolver>
{
public:
    KRATOS_CLASS_POINTER_DEFINITION(GeoMechanicsQuasiNewtonStrategy);

    /// The definition of the linear solver factory type
    using LinearSolverFactoryType = LinearSolverFactory<TSparseSpace, TDenseSpace>;
    using BaseType   = ImplicitSolvingStrategy<TSparseSpace, TDenseSpace, TLinearSolver>;
    using MotherType = ResidualBasedNewtonRaphsonStrategy<TSparseSpace, TDenseSpace, TLinearSolver>;
    using TConvergenceCriteriaType = ConvergenceCriteria<TSparseSpace, TDenseSpace>;
    using TBuilderAndSolverType    = typename BaseType::TBuilderAndSolverType;
    using TSchemeType              = typename BaseType::TSchemeType;
    using DofsArrayType            = typename BaseType::DofsArrayType;
    using TSystemMatrixType        = typename BaseType::TSystemMatrixType;
    using TSystemVectorType        = typename BaseType::TSystemVectorType;
    using MotherType::mCalculateReactionsFlag;
    using MotherType::mInitializeWasPerformed;
    using MotherType::mMaxIterationNumber;
    using MotherType::mpA; // Tangent matrix
    using MotherType::mpb; // Residual vector of iteration i
    using MotherType::mpBuilderAndSolver;
    using MotherType::mpConvergenceCriteria;
    using MotherType::mpDx; // Delta x of iteration i
    using MotherType::mpScheme;

    /**
     * @brief Default constructor
     * @param rModelPart The model part of the problem
     * @param pScheme The integration scheme
     * @param pNewConvergenceCriteria The convergence criteria employed
     * @param MaxIterations The maximum number of iterations
     * @param CalculateReactions The flag for the reaction calculation
     * @param ReformDofSetAtEachStep The flag that allows to compute the modification of the DOF
     * @param MoveMeshFlag The flag that allows to move the mesh
     */
    GeoMechanicsQuasiNewtonStrategy(ModelPart&                    rModelPart,
                                    typename TSchemeType::Pointer pScheme,
                                    typename TConvergenceCriteriaType::Pointer pNewConvergenceCriteria,
                                    typename TBuilderAndSolverType::Pointer pNewBuilderAndSolver,
                                    Parameters&                             rParameters,
                                    int                                     MaxIterations = 30,
                                    bool CalculateReactions                               = false,
                                    bool ReformDofSetAtEachStep                           = false,
                                    bool MoveMeshFlag                                     = false)
        : ResidualBasedNewtonRaphsonStrategy<TSparseSpace, TDenseSpace, TLinearSolver>(
              rModelPart, pScheme, pNewConvergenceCriteria, pNewBuilderAndSolver, MaxIterations, CalculateReactions, ReformDofSetAtEachStep, MoveMeshFlag)
    {
        // only include validation with c++11 since raw_literals do not exist in c++03
        Parameters default_parameters(R"(
                {
                    "quasi_newton_type": "lbfgs",
                    "quasi_newton_restart_interval": 100,
                    "quasi_newton_max_rank" : 10,
                    "linear_solver_settings" : {
                        "solver_type": "LinearSolversApplication.sparse_lu"
                    }
                }  )");

        // Validate against defaults -- this also ensures no type mismatch
        rParameters.ValidateAndAssignDefaults(default_parameters);

        // Select the quasi-Newton update scheme (low-rank secant approximation of the Jacobian/its inverse).
        if (const std::string quasi_newton_type = rParameters["quasi_newton_type"].GetString();
            quasi_newton_type == "lbfgs") {
            mQuasiNewtonType = QuasiNewtonType::LBFGS;
        } else if (quasi_newton_type == "broyden") {
            mQuasiNewtonType = QuasiNewtonType::Broyden;
        } else if (quasi_newton_type == "none") {
            mQuasiNewtonType = QuasiNewtonType::None;
        } else {
            KRATOS_ERROR << "Unknown 'quasi_newton_type': '" << quasi_newton_type
                         << "'. Valid options are 'broyden', 'lbfgs' and 'none'." << std::endl;
        }

        const auto restart_interval = rParameters["quasi_newton_restart_interval"].GetInt();
        KRATOS_ERROR_IF(restart_interval < 1)
            << "'quasi_newton_restart_interval' must be at least 1, but it is " << restart_interval
            << "." << std::endl;
        mRestartInterval = static_cast<unsigned int>(restart_interval);

        const auto max_rank = rParameters["quasi_newton_max_rank"].GetInt();
        KRATOS_ERROR_IF(max_rank < 1) << "'quasi_newton_max_rank' must be at least 1, but it is " << max_rank
                                      << ". Use 'quasi_newton_type': 'none' to apply no low-rank updates."
                                      << std::endl;
        mMaxRank = static_cast<unsigned int>(max_rank);

        // The solver is created without scaling, since the ScalingSolver scales rA_0 in place, which breaks
        // the reuse of rA_0; when "scaling" is enabled in the linear solver settings, the scaling is applied
        // by this strategy instead.
        auto linear_solver_settings = rParameters["linear_solver_settings"].Clone();
        if (linear_solver_settings.Has("scaling")) {
            mUseScaling = linear_solver_settings["scaling"].GetBool();
            linear_solver_settings["scaling"].SetBool(false);
        }
        mpLinearSolver    = LinearSolverFactoryType().Create(linear_solver_settings);
        mReuseSolverSetup = CanReuseSolverSetup(*mpLinearSolver);
    }

    /**
     * @brief Returns whether the linear solver can be set up once per rA_0 (InitializeSolutionStep, e.g. a
     *        factorization or an AMG hierarchy), and then solve repeatedly with that setup (PerformSolutionStep).
     * @details Other solvers (e.g. iterative solvers, and solvers that only implement Solve()) solve the full
     *          system each time rA_0^{-1} is applied.
     */
    static bool CanReuseSolverSetup(const TLinearSolver& rLinearSolver)
    {
        using DirectSolverType = DirectSolver<TSparseSpace, TDenseSpace>;
        using AMGCLSolverType  = AMGCLSolver<TSparseSpace, TDenseSpace>;
        return dynamic_cast<const DirectSolverType*>(&rLinearSolver) != nullptr ||
               dynamic_cast<const AMGCLSolverType*>(&rLinearSolver) != nullptr;
    }

    bool SolveSolutionStep() override
    {
        KRATOS_TRY

        ModelPart&                    r_model_part = BaseType::GetModelPart();
        typename TSchemeType::Pointer p_scheme     = MotherType::GetScheme();
        typename TBuilderAndSolverType::Pointer p_builder_and_solver = MotherType::GetBuilderAndSolver();
        auto& r_dof_set = p_builder_and_solver->GetDofSet();

        TSystemMatrixType& rA  = *mpA;
        TSystemVectorType& rDx = *mpDx;
        TSystemVectorType& rb  = *mpb;

        // Are there master-slave constraints active? If so, we must operate in the
        // reduced (constrained) space: A_hat = T^T A T, b_hat = T^T b, and recover dx = T dx_hat.
        const auto has_constraints = !r_model_part.MasterSlaveConstraints().empty();

        unsigned int iteration_number                      = 1;
        r_model_part.GetProcessInfo()[NL_ITERATION_NUMBER] = iteration_number;
        p_scheme->InitializeNonLinIteration(r_model_part, rA, rDx, rb);
        mpConvergenceCriteria->InitializeNonLinearIteration(r_model_part, r_dof_set, rA, rDx, rb);
        bool is_converged = mpConvergenceCriteria->PreCriteria(r_model_part, r_dof_set, rA, rDx, rb);

        TSparseSpace::SetToZero(rDx);
        TSparseSpace::SetToZero(rb);

        // Each step starts from rA_0 without rank updates.
        mBroydenRankStorage.Clear();
        mLbfgsRankStorage.Clear();

        bool rebuild_lhs = false;
        if (BaseType::mRebuildLevel > 0 || !BaseType::mStiffnessMatrixIsBuilt) {
            rebuild_lhs = true;
        } else {
            BuildReducedResidual(rb);
        }

        TSystemVectorType rb_new(rb.size());
        TSystemVectorType dx_reduced(rDx.size());

        for (; iteration_number <= mMaxIterationNumber; ++iteration_number) {
            r_model_part.GetProcessInfo()[NL_ITERATION_NUMBER] = iteration_number;
            if (iteration_number > 1) {
                p_scheme->InitializeNonLinIteration(r_model_part, rA, rDx, rb);
                mpConvergenceCriteria->InitializeNonLinearIteration(r_model_part, r_dof_set, rA, rDx, rb);
            }

            // Quasi-Newton solve: rDx = H_k * rb   (H_k approximates rA_k^{-1})
            this->QuasiNewtonSolve(rA, rDx, rb, iteration_number, rebuild_lhs);
            rebuild_lhs = false;

            // The rank updates use the reduced dx, the database, scheme and convergence criteria the full dx
            TSparseSpace::Copy(rDx, dx_reduced);
            UpdateDatabaseReduced(rA, rDx, rb, has_constraints);
            BuildReducedResidual(rb_new);

            TSystemVectorType delta_b = rb - rb_new;
            this->UpdateRankStorage(dx_reduced, delta_b);

            TSparseSpace::Copy(rb_new, rb);
            MotherType::EchoInfo(iteration_number);
            p_scheme->FinalizeNonLinIteration(r_model_part, rA, rDx, rb);
            mpConvergenceCriteria->FinalizeNonLinearIteration(r_model_part, r_dof_set, rA, rDx, rb);

            is_converged = mpConvergenceCriteria->PostCriteria(r_model_part, r_dof_set, rA, rDx, rb);
            if (is_converged) {
                break;
            }
        }

        if (!is_converged) {
            MotherType::MaxIterationsExceeded();
        } else {
            KRATOS_INFO_IF("GeoMechanicsQuasiNewtonStrategy", this->GetEchoLevel() > 0)
                << "Convergence achieved after " << iteration_number << " / " << mMaxIterationNumber
                << std::endl;
        }

        if (mCalculateReactionsFlag) {
            p_builder_and_solver->CalculateReactions(p_scheme, r_model_part, rA, rDx, rb);
        }

        return is_converged;

        KRATOS_CATCH("")
    }

private:
    /// The available quasi-Newton update schemes. 'None' applies no low-rank updates and only
    /// reuses the factorization of rA_0.
    enum class QuasiNewtonType { Broyden, LBFGS, None };

    struct RankStorage {
        virtual void Clear()   = 0;
        virtual ~RankStorage() = default;
    };

    /// Compact representation of Broyden's ("good") method (Byrd, Nocedal & Schnabel, 1994):
    ///   rA_k = rA_0 + (Y - rA_0 S) N^{-1} S^T,  with N = triu(S^T S),
    /// where the columns of S and Y are the stored steps s_i and residual changes y_i. This equals Broyden's
    /// method started from rA_0 with the stored pairs, so dropping the oldest pair keeps a consistent
    /// approximation.
    struct BroydenRankStorage : RankStorage {
        std::vector<TSystemVectorType> v_list; // v_i = s_i
        std::vector<TSystemVectorType> z_list; // z_i = rA_0^{-1} y_i - s_i
        Matrix m_matrix; // M = N + S^T Z, updated with the pairs
        bool   has_pending_step = false;
        TSystemVectorType pending_dx; // step of the last solve, completed to a pair at the next solve
        TSystemVectorType pending_w;  // rA_0^{-1} b of the last solve

        using RankStorage::Clear;

        void Clear() override
        {
            v_list.clear();
            z_list.clear();
            m_matrix.resize(0, 0, false);
            has_pending_step = false;
        }
    };

    struct LBFGSRankStorage : RankStorage {
        std::vector<TSystemVectorType> dx_list;  // step differences
        std::vector<TSystemVectorType> db_list;  // gradient/residual differences
        std::vector<double>            rho_list; // curvature scalars

        using RankStorage::Clear;

        void Clear() override
        {
            dx_list.clear();
            db_list.clear();
            rho_list.clear();
        }
    };

    QuasiNewtonType    mQuasiNewtonType = QuasiNewtonType::LBFGS;
    LBFGSRankStorage   mLbfgsRankStorage;
    BroydenRankStorage mBroydenRankStorage;
    unsigned int       mRestartInterval = 100; // rebuild K0 every N iterations to refresh curvature
    unsigned int mMaxRank = 10; // maximum number of low-rank updates to store (Broyden or BFGS)
    bool mUseScaling      = false; // symmetrically scale rA_0 before factorization
    bool mReuseSolverSetup = true; // set up the linear solver once per rA_0, instead of at every solve
    TSystemVectorType mScalingWeights; // w_i, such that the factorized matrix is W^{-1} rA_0 W^{-1}
    typename TLinearSolver::Pointer mpLinearSolver;

    /// Symmetrically scales rA_0 in place: rA_0 <- W^{-1} rA_0 W^{-1}, with w_i = sqrt(||row_i(rA_0)||_2),
    /// the same weights as used by the ScalingSolver.
    void ScaleA0(TSystemMatrixType& rA_0)
    {
        const auto& r_row_indices    = rA_0.index1_data();
        const auto& r_column_indices = rA_0.index2_data();
        auto&       r_values         = rA_0.value_data();

        mScalingWeights.resize(rA_0.size1(), false);
        IndexPartition<std::size_t>(rA_0.size1()).for_each([&](std::size_t Row) {
            double row_norm_squared = 0.0;
            for (auto k = r_row_indices[Row]; k < r_row_indices[Row + 1]; ++k) {
                row_norm_squared += r_values[k] * r_values[k];
            }
            mScalingWeights[Row] = std::sqrt(std::sqrt(row_norm_squared));
        });

        IndexPartition<std::size_t>(rA_0.size1()).for_each([&](std::size_t Row) {
            for (auto k = r_row_indices[Row]; k < r_row_indices[Row + 1]; ++k) {
                r_values[k] /= mScalingWeights[Row] * mScalingWeights[r_column_indices[k]];
            }
        });
    }

    /// Solves rA_0 rX = rB, where rA_0 is the unscaled initial matrix. When possible, the setup of the linear
    /// solver (e.g. the factorization) is reused.
    void SolveWithA0(TSystemMatrixType& rA_0, TSystemVectorType& rX, const TSystemVectorType& rB)
    {
        TSystemVectorType rhs(rB);
        if (mUseScaling) {
            IndexPartition<std::size_t>(rhs.size()).for_each(
                [&](std::size_t i) { rhs[i] /= mScalingWeights[i]; });
        }

        // rX is the initial guess of iterative solvers
        TSparseSpace::SetToZero(rX);
        const auto is_solved = mReuseSolverSetup ? mpLinearSolver->PerformSolutionStep(rA_0, rX, rhs)
                                                 : mpLinearSolver->Solve(rA_0, rX, rhs);
        KRATOS_WARNING_IF("GeoMechanicsQuasiNewtonStrategy", !is_solved)
            << "The linear solver did not converge when solving with the initial matrix." << std::endl;

        if (mUseScaling) {
            IndexPartition<std::size_t>(rX.size()).for_each(
                [&](std::size_t i) { rX[i] /= mScalingWeights[i]; });
        }
    }

    /// Adds the pair of step rDx and rA_0^{-1} y, where y is the resulting residual change.
    void UpdateBroydenRank(const TSystemVectorType& rDx, const TSystemVectorType& rA0InverseDb)
    {
        // ---- Append the new pair to the compact representation ----
        //   v_k = rDx
        //   z_k = rA_0^{-1} y_k - rDx
        //   M   = N + S^T Z, where the new column follows from s_k + z_k = rA_0^{-1} y_k and the new row
        //         has no contribution of N, since N is upper triangular

        const TSystemVectorType& v_col = rDx;
        if (TSparseSpace::Dot(v_col, rDx) <= 0.0) return; // a zero step carries no information

        auto& r_v_list   = mBroydenRankStorage.v_list;
        auto& r_z_list   = mBroydenRankStorage.z_list;
        auto& r_m_matrix = mBroydenRankStorage.m_matrix;

        // drop the oldest pair (the first row and column of M) when the maximum rank is reached
        std::size_t first = 0;
        if (r_v_list.size() >= mMaxRank) {
            r_v_list.erase(r_v_list.begin());
            r_z_list.erase(r_z_list.begin());
            first = 1;
        }

        const std::size_t k = r_v_list.size();
        Matrix            m_matrix(k + 1, k + 1);
        for (std::size_t i = 0; i < k; ++i) {
            for (std::size_t j = 0; j < k; ++j) {
                m_matrix(i, j) = r_m_matrix(i + first, j + first);
            }
            m_matrix(i, k) = TSparseSpace::Dot(r_v_list[i], rA0InverseDb);
            m_matrix(k, i) = TSparseSpace::Dot(v_col, r_z_list[i]);
        }
        m_matrix(k, k) = TSparseSpace::Dot(v_col, rA0InverseDb);

        r_m_matrix = m_matrix;
        r_v_list.push_back(v_col);
        r_z_list.push_back(rA0InverseDb - rDx);

        // M is singular if and only if the updated matrix is. In that (rare) case, restart from rA_0.
        Vector unused_solution;
        if (!SolveSmallDense(r_m_matrix, unused_solution, ZeroVector(k + 1))) {
            mBroydenRankStorage.Clear();
        }
    }

    void UpdateLBFGSRank(const TSystemVectorType& rDx, const TSystemVectorType& rDb)
    {
        // BFGS requires a positive curvature; the check is relative, such that it does not depend on units
        const double db_dot_dx = TSparseSpace::Dot(rDb, rDx);
        if (db_dot_dx > std::numeric_limits<double>::epsilon() * TSparseSpace::TwoNorm(rDb) *
                            TSparseSpace::TwoNorm(rDx)) {
            if (mLbfgsRankStorage.dx_list.size() >= mMaxRank) {
                mLbfgsRankStorage.dx_list.erase(mLbfgsRankStorage.dx_list.begin());
                mLbfgsRankStorage.db_list.erase(mLbfgsRankStorage.db_list.begin());
                mLbfgsRankStorage.rho_list.erase(mLbfgsRankStorage.rho_list.begin());
            }
            mLbfgsRankStorage.dx_list.push_back(rDx);
            mLbfgsRankStorage.db_list.push_back(rDb);
            mLbfgsRankStorage.rho_list.push_back(1.0 / db_dot_dx);
        }
    }

    /// Builds A and b, applies master-slave constraints
    /// Dirichlet conditions, then factorizes the resulting (reduced) rA_0.
    void BuildAndConstrainA0(TSystemMatrixType& rA_0, TSystemVectorType& rDx, TSystemVectorType& rb, RankStorage& rRankStorage)
    {
        rRankStorage.Clear();
        BuildAndConstrainA0(rA_0, rDx, rb);
    }

    /// Builds A and b, applies master-slave constraints
    /// Dirichlet conditions, then factorizes the resulting (reduced) rA_0.
    void BuildAndConstrainA0(TSystemMatrixType& rA_0, TSystemVectorType& rDx, TSystemVectorType& rb)
    {
        auto      p_builder_and_solver = MotherType::GetBuilderAndSolver();
        auto       p_scheme             = MotherType::GetScheme();
        ModelPart& r_model_part         = BaseType::GetModelPart();

        TSparseSpace::SetToZero(rA_0);
        TSparseSpace::SetToZero(rb);

        // Build raw A and b together (ApplyConstraints needs the raw b to form T^T b consistently).
        p_builder_and_solver->Build(p_scheme, r_model_part, rA_0, rb);

        if (!r_model_part.MasterSlaveConstraints().empty()) {
            p_builder_and_solver->ApplyConstraints(p_scheme, r_model_part, rA_0, rb); // A <- T^T A T ; b <- T^T b ; builds mT
        }
        p_builder_and_solver->ApplyDirichletConditions(p_scheme, r_model_part, rA_0, rDx, rb);

        if (mUseScaling) {
            ScaleA0(rA_0);
        }

        if (mpLinearSolver->AdditionalPhysicalDataIsNeeded()) {
            mpLinearSolver->ProvideAdditionalData(rA_0, rDx, rb, p_builder_and_solver->GetDofSet(), r_model_part);
        }

        if (mReuseSolverSetup) {
            mpLinearSolver->InitializeSolutionStep(rA_0, rDx, rb); // factorize rA_0 (scaled, if enabled)
        }

        BaseType::mStiffnessMatrixIsBuilt = true;
    }

    /// Builds the residual and reduces it to the constrained space: b_hat = T^T b (slaves zeroed).
    void BuildReducedResidual(TSystemVectorType& rb)
    {
        auto       p_builder_and_solver = MotherType::GetBuilderAndSolver();
        auto       p_scheme             = MotherType::GetScheme();
        ModelPart& r_model_part         = BaseType::GetModelPart();

        TSparseSpace::SetToZero(rb);

        // note that BuildRHS also applies the Dirichlet conditions on the RHS
        p_builder_and_solver->BuildRHS(p_scheme, r_model_part, rb);
        if (!r_model_part.MasterSlaveConstraints().empty()) {
            p_builder_and_solver->ApplyRHSConstraints(p_scheme, r_model_part, rb);
        }
    }

    /// Expands rDx from the reduced to the full space (dx = T dx_reduced), and updates the database with it.
    void UpdateDatabaseReduced(TSystemMatrixType& rA, TSystemVectorType& rDx, TSystemVectorType& rb, bool HasConstraints)
    {
        if (HasConstraints) {
            auto& rT = MotherType::GetBuilderAndSolver()->GetConstraintRelationMatrix();
            const TSystemVectorType dx_reduced = rDx;
            TSparseSpace::Mult(rT, dx_reduced, rDx); // dx_full = T * dx_reduced
        }
        MotherType::UpdateDatabase(rA, rDx, rb, BaseType::MoveMeshFlag());
    }

    void LBfgsSolve(TSystemMatrixType& rA_0, TSystemVectorType& rDx, TSystemVectorType& rb)
    {
        const std::size_t k = mLbfgsRankStorage.dx_list.size();
        Vector            alpha(k);

        TSystemVectorType q(rb.size());
        TSparseSpace::Copy(rb, q); // q = rb

        // First loop: newest to oldest
        for (auto i = k; i-- > 0;) {
            alpha[i] = mLbfgsRankStorage.rho_list[i] * TSparseSpace::Dot(mLbfgsRankStorage.dx_list[i], q);
            noalias(q) -= alpha[i] * mLbfgsRankStorage.db_list[i];
        }

        // Seed: rDx = H_0 * q = rA_0^{-1} q (reuses the cached factorization)
        TSparseSpace::SetToZero(rDx);
        SolveWithA0(rA_0, rDx, q);

        // Second loop: oldest to newest
        for (std::size_t i = 0; i < k; ++i) {
            const double beta =
                mLbfgsRankStorage.rho_list[i] * TSparseSpace::Dot(mLbfgsRankStorage.db_list[i], rDx);
            noalias(rDx) += (alpha[i] - beta) * mLbfgsRankStorage.dx_list[i];
        }
    }

    /// Solves rDx = rA_k^{-1} rb (Sherman-Morrison-Woodbury), where rA_k = rA_0 + (Y - rA_0 S) N^{-1} S^T:
    ///   rDx = w - Z M^{-1} (S^T w),  with w = rA_0^{-1} rb.
    /// Since y_k = b_k - b_{k+1}, rA_0^{-1} y_k = w_k - w_{k+1} follows from the solves that are done anyway,
    /// so the pair of the previous step is completed here, without an additional solve with rA_0.
    void ShermanMorrisSolve(TSystemMatrixType& rA_0, TSystemVectorType& rDx, TSystemVectorType& rb)
    {
        TSystemVectorType w(rb.size());
        SolveWithA0(rA_0, w, rb); // w = rA_0^{-1} rb

        if (mBroydenRankStorage.has_pending_step) {
            const TSystemVectorType a0_inverse_db = mBroydenRankStorage.pending_w - w;
            UpdateBroydenRank(mBroydenRankStorage.pending_dx, a0_inverse_db);
        }

        TSparseSpace::Copy(w, rDx);

        // add the low rank correction, rDx = rDx - Z * M^{-1} (S^T rDx)
        const std::size_t k = mBroydenRankStorage.v_list.size();
        if (k > 0) {
            Vector v_list_dot_dx(k);
            for (std::size_t i = 0; i < k; ++i) {
                v_list_dot_dx[i] = TSparseSpace::Dot(mBroydenRankStorage.v_list[i], rDx);
            }

            // Calculates: alpha = M^{-1} (S^T rDx)
            Vector     alpha;
            const auto is_solved = SolveSmallDense(mBroydenRankStorage.m_matrix, alpha, v_list_dot_dx);
            KRATOS_ERROR_IF_NOT(is_solved)
                << "Singular matrix in GeoMechanicsQuasiNewtonStrategy SolveSmallDense." << std::endl;
            for (std::size_t j = 0; j < k; ++j) {
                noalias(rDx) -= alpha[j] * mBroydenRankStorage.z_list[j];
            }
        }

        mBroydenRankStorage.pending_dx       = rDx;
        mBroydenRankStorage.pending_w        = w;
        mBroydenRankStorage.has_pending_step = true;
    }

    /**
     * @brief Solve a small dense k x k linear system M * x = b using
     *        Gaussian elimination with partial pivoting.
     *        Note: rM and rRhs are taken by value (mutated locally).
     * @return false when M is singular relative to its largest entry.
     */
    static bool SolveSmallDense(Matrix rM, Vector& rSolution, Vector rRhs)
    {
        const std::size_t k = rRhs.size();
        rSolution.resize(k, false);
        if (k == 0) return true;

        double largest_entry = 0.0;
        for (std::size_t i = 0; i < k; ++i) {
            for (std::size_t j = 0; j < k; ++j) {
                largest_entry = std::max(largest_entry, std::abs(rM(i, j)));
            }
        }
        const double tolerance = std::numeric_limits<double>::epsilon() * static_cast<double>(k) * largest_entry;

        for (std::size_t i = 0; i < k; ++i) {
            std::size_t pivot     = i;
            double      pivot_val = std::abs(rM(i, i));
            for (std::size_t r = i + 1; r < k; ++r) {
                const double v = std::abs(rM(r, i));
                if (v > pivot_val) {
                    pivot_val = v;
                    pivot     = r;
                }
            }
            if (pivot_val <= tolerance) {
                return false;
            }
            if (pivot != i) {
                for (std::size_t c = i; c < k; ++c)
                    std::swap(rM(i, c), rM(pivot, c));
                std::swap(rRhs[i], rRhs[pivot]);
            }
            const double diag = rM(i, i);
            for (std::size_t r = i + 1; r < k; ++r) {
                const double factor = rM(r, i) / diag;
                if (factor == 0.0) continue;
                for (std::size_t c = i; c < k; ++c) {
                    rM(r, c) -= factor * rM(i, c);
                }
                rRhs[r] -= factor * rRhs[i];
            }
        }
        for (std::ptrdiff_t i = static_cast<std::ptrdiff_t>(k) - 1; i >= 0; --i) {
            double s = rRhs[i];
            for (std::size_t c = i + 1; c < k; ++c) {
                s -= rM(i, c) * rSolution[c];
            }
            rSolution[i] = s / rM(i, i);
        }
        return true;
    }

    void QuasiNewtonSolve(TSystemMatrixType& rA_0,
                          TSystemVectorType& rDx,
                          TSystemVectorType& rb,
                          const unsigned int IterationNumber,
                          bool               RebuildLhs)
    {
        // rebuild the LHS if the restart interval is reached (to refresh curvature)
        if (IterationNumber > 1 && (IterationNumber - 1) % mRestartInterval == 0) {
            RebuildLhs = true;
        }

        if (mQuasiNewtonType == QuasiNewtonType::LBFGS) {
            if (RebuildLhs) {
                BuildAndConstrainA0(rA_0, rDx, rb, mLbfgsRankStorage);
            }
            LBfgsSolve(rA_0, rDx, rb);
        } else if (mQuasiNewtonType == QuasiNewtonType::Broyden) {
            if (RebuildLhs) {
                BuildAndConstrainA0(rA_0, rDx, rb, mBroydenRankStorage);
            }
            ShermanMorrisSolve(rA_0, rDx, rb);
        } else if (mQuasiNewtonType == QuasiNewtonType::None) {
            if (RebuildLhs) {
                BuildAndConstrainA0(rA_0, rDx, rb);
            }
            SolveWithA0(rA_0, rDx, rb);
        } else {
            KRATOS_ERROR << "Unknown 'quasi_newton_type'. Valid options are 'broyden', 'lbfgs' and 'none'."
                         << std::endl;
        }
    }

    void UpdateRankStorage(const TSystemVectorType& rDx, const TSystemVectorType& rDeltaB)
    {
        if (mQuasiNewtonType == QuasiNewtonType::LBFGS) {
            this->UpdateLBFGSRank(rDx, rDeltaB);

        } else if (mQuasiNewtonType == QuasiNewtonType::Broyden) {
            // the pair of this step is completed at the next solve, see ShermanMorrisSolve
        } else if (mQuasiNewtonType == QuasiNewtonType::None) {
            // no low-rank updates, only the factorization of rA_0 is reused
        } else {
            KRATOS_ERROR << "Unknown 'quasi_newton_type'. Valid options are 'broyden', 'lbfgs' and 'none'."
                         << std::endl;
        }
    }

}; // Class GeoMechanicsQuasiNewtonStrategy

} // namespace Kratos
