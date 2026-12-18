/* KRATOS  _     _                       ____        _
//        | |   (_)_ __   ___  __ _ _ __/ ___|  ___ | |_   _____ _ __ ___
//        | |   | | '_ \ / _ \/ _` | '__\___ \ / _ \| \ \ / / _ \ '__/ __|
//        | |___| | | | |  __/ (_| | |   ___) | (_) | |\ V /  __/ |  \__ |
//        |_____|_|_| |_|\___|\__,_|_|  |____/ \___/|_| \_/ \___|_|  |___/ Application
//
//  Author: Talhah Ansari
*/

#pragma once

// System includes
#include <cmath>
#include <map>
#include <string>
#include <tuple>
#include <vector>

// External includes
#include <Eigen/Sparse>

// Project includes
#include "custom_solvers/eigen_direct_solver.h"
#include "utilities/parallel_utilities.h"
#include "utilities/reduction_utilities.h"

namespace Kratos {

/// Type independent part of a shared factorization, used to find it by its id.
class SharedFactorizationBase
{
public:
    virtual ~SharedFactorizationBase() = default;

    virtual std::string SolverName() const = 0;

    /// The living factorizations by id. They are owned by the linear solvers using them.
    static std::map<std::string, Kratos::weak_ptr<SharedFactorizationBase>>& Registry()
    {
        static std::map<std::string, Kratos::weak_ptr<SharedFactorizationBase>> registry;
        return registry;
    }
};

/// A factorization with a copy of the matrix it belongs to.
template <class TSolverType>
class SharedFactorization : public SharedFactorizationBase
{
public:
    using SolverMatrixType = typename TSolverType::SparseMatrix;
    using StorageIndex = typename SolverMatrixType::StorageIndex;

    std::string SolverName() const override
    {
        return TSolverType::Name();
    }

    Eigen::Map<const SolverMatrixType> Matrix() const
    {
        return Eigen::Map<const SolverMatrixType>(
            mIndex1.size() - 1, mIndex1.size() - 1, mValues.size(), mIndex1.data(), mIndex2.data(), mValues.data());
    }

    TSolverType mSolver;
    std::vector<StorageIndex> mIndex1;
    std::vector<StorageIndex> mIndex2;
    std::vector<double> mValues;
    std::vector<double> mScales;        /// sqrt(|K_ii|), to compare the values independent of the units
    bool mIsFactorized = false;
    std::size_t mVersion = 0;           /// Incremented with every factorization
    const void* mpOwner = nullptr;      /// The first solver which factorized
};

/**
 * @class SharedEigenDirectSolver
 * @brief Direct solver sharing its factorization with all the solvers having the same "factorization_id".
 * @details Intended for solving several systems having the same matrix with different strategies, i.e. a (self-adjoint)
 * primal problem and its adjoint problem. Nothing is assumed about the matrices: the matrix to be solved is always
 * compared with the factorized one.
 *  - Same sparsity pattern and values (up to round-off): the factorization is reused.
 *  - Same sparsity pattern, different values: only the numeric factorization is done if TSolverType supports it.
 *  - Otherwise: full factorization.
 * The first solver which factorizes is the owner. It is expected to factorize again when its matrix changes. Any other
 * solver is expected to reuse, hence a warning with the reason is given if it cannot.
 */
template <class TSolverType>
class SharedEigenDirectSolver : public EigenDirectSolver<TSolverType>
{
public:
    KRATOS_CLASS_POINTER_DEFINITION(SharedEigenDirectSolver);

    using BaseType = EigenDirectSolver<TSolverType>;

    using SparseMatrixType = typename BaseType::SparseMatrixType;

    using VectorType = typename BaseType::VectorType;

    using FactorizationType = SharedFactorization<TSolverType>;

    /// Largest difference |A_ij - K_ij| / sqrt(|K_ii| |K_jj|) regarded as round-off of the (parallel) assembly.
    static constexpr double MatrixTolerance = 1e-12;

    /// Largest backward error |b - Ax| / (|A| |x| + |b|) accepted when the factorization or the analysis was reused.
    static constexpr double ResidualTolerance = 1e-12;

    explicit SharedEigenDirectSolver(Parameters Settings)
        : BaseType(Settings)
    {
        KRATOS_ERROR_IF_NOT(Settings.Has("factorization_id"))
            << "The shared direct solvers require a \"factorization_id\". Solvers with the same id share the factorization. Given settings:\n"
            << Settings << std::endl;

        mId = Settings["factorization_id"].GetString();

        auto& r_registered = SharedFactorizationBase::Registry()[mId];
        auto p_registered = r_registered.lock();
        mpFactorization = std::dynamic_pointer_cast<FactorizationType>(p_registered);

        if (!mpFactorization) {
            mpFactorization = Kratos::make_shared<FactorizationType>();
            mpFactorization->mSolver.Initialize(Settings);

            if (p_registered) {
                KRATOS_WARNING("SharedEigenDirectSolver")
                    << Label() << "CANNOT SHARE: the id is already used by a solver of type \"" << p_registered->SolverName()
                    << "\", this one is of type \"" << TSolverType::Name() << "\". Use the same \"solver_type\" to share."
                    << " This solver will use its own factorization." << std::endl;
            } else {
                r_registered = mpFactorization;
            }
        }
    }

    SharedEigenDirectSolver(const SharedEigenDirectSolver&) = delete;

    SharedEigenDirectSolver& operator=(const SharedEigenDirectSolver&) = delete;

    ~SharedEigenDirectSolver() override
    {
        if (mpFactorization->mpOwner == this) {
            mpFactorization->mpOwner = nullptr;
        }
    }

    void InitializeSolutionStep(SparseMatrixType& rA, VectorType& rX, VectorType& rB) override
    {
        KRATOS_TRY

        auto& r_factorization = *mpFactorization;

        std::stringstream reason;
        bool is_same_pattern = false;
        mIsReused = false;
        mIsNumericOnly = false;

        if (!r_factorization.mIsFactorized) {
            reason << "nothing is factorized yet";
        } else if (!IsSamePattern(rA)) {
            reason << "the sparsity pattern is different [ size = " << rA.size1() << ", non-zeros = " << rA.nnz()
                   << "; factorized: size = " << r_factorization.mIndex1.size() - 1 << ", non-zeros = " << r_factorization.mValues.size() << " ]";
        } else {
            is_same_pattern = true;
            const auto [max_difference, number_of_differences, number_of_non_finites] = CompareValues(rA);
            if (number_of_differences == 0) {
                mIsReused = true;
            } else {
                reason << "the matrix values are different [ max relative difference = " << max_difference << ", tolerance = " << MatrixTolerance
                       << ", " << number_of_differences << " of " << r_factorization.mValues.size() << " non-zeros above it";
                if (number_of_non_finites > 0) reason << ", " << number_of_non_finites << " are NaN or infinite";
                reason << " ]";
            }
        }

        if (mIsReused) {
            mAction = "reused the factorization";
        } else {
            const bool is_reuse_expected = r_factorization.mIsFactorized && r_factorization.mpOwner != nullptr && r_factorization.mpOwner != this;
            KRATOS_WARNING_IF("SharedEigenDirectSolver", is_reuse_expected)
                << Label() << "CANNOT REUSE the shared factorization: " << reason.str() << ". Factorizing again." << std::endl;

            Factorize(rA, is_same_pattern, reason.str());
        }

        mVersion = r_factorization.mVersion;

        KRATOS_INFO("SharedEigenDirectSolver") << Label() << mAction << "." << std::endl;

        KRATOS_CATCH("")
    }

    bool PerformSolutionStep(SparseMatrixType& rA, VectorType& rX, VectorType& rB) override
    {
        KRATOS_TRY

        // another solver may have factorized a different matrix in the mean time.
        if (mVersion != mpFactorization->mVersion || !mpFactorization->mIsFactorized) {
            InitializeSolutionStep(rA, rX, rB);
        }

        Solve(rX, rB);

        // neither the reused factorization nor a numeric factorization with the previous analysis is trusted blindly.
        if (mIsReused || mIsNumericOnly) {
            const double error = CalculateBackwardError(rA, rX, rB);
            if (!(error <= ResidualTolerance)) {
                KRATOS_WARNING("SharedEigenDirectSolver")
                    << Label() << "CANNOT REUSE the " << (mIsReused ? "shared factorization" : "previous analysis") << ": the solution is not accurate enough [ backward error = " << error
                    << ", tolerance = " << ResidualTolerance << " ]. Factorizing and solving again." << std::endl;

                Factorize(rA, false, "inaccurate solution with the previous one");
                mVersion = mpFactorization->mVersion;
                mIsReused = false;
                Solve(rX, rB);
            }
        }

        return true;

        KRATOS_CATCH("")
    }

    using BaseType::Solve;

    void PrintInfo(std::ostream& rOStream) const override
    {
        rOStream << "SharedEigenDirectSolver <" << TSolverType::Name() << "> " << Label() << mAction << ".";
    }

    static StandardLinearSolverFactory<typename SpaceType<double>::Global, typename SpaceType<double>::Local, SharedEigenDirectSolver> Factory()
    {
        return StandardLinearSolverFactory<typename SpaceType<double>::Global, typename SpaceType<double>::Local, SharedEigenDirectSolver>();
    }

private:
    std::string mId;

    Kratos::shared_ptr<FactorizationType> mpFactorization;

    std::size_t mVersion = 0;

    bool mIsReused = false;

    bool mIsNumericOnly = false;

    std::string mAction = "not used yet";

    std::string Label() const
    {
        return "[" + mId + "] ";
    }

    void Solve(VectorType& rX, const VectorType& rB)
    {
        Eigen::Map<Kratos::EigenDynamicVector<double>> x(rX.data().begin(), rX.size());
        Eigen::Map<const Kratos::EigenDynamicVector<double>> b(rB.data().begin(), rB.size());

        KRATOS_ERROR_IF_NOT(mpFactorization->mSolver.Solve(b, x))
            << Label() << "Solving failed!\n" << mpFactorization->mSolver.GetSolverErrorMessages() << std::endl;
    }

    void Factorize(const SparseMatrixType& rA, const bool IsSamePattern, const std::string& rReason)
    {
        auto& r_factorization = *mpFactorization;

        // in case of an exception, the factorization must not be used by the others.
        r_factorization.mIsFactorized = false;
        ++r_factorization.mVersion;

        if (!IsSamePattern) {
            r_factorization.mIndex1.assign(rA.index1_data().begin(), rA.index1_data().end());
            r_factorization.mIndex2.assign(rA.index2_data().begin(), rA.index2_data().begin() + rA.nnz());
            r_factorization.mValues.resize(rA.nnz());
            r_factorization.mScales.resize(rA.size1());
        }

        const auto it_values = rA.value_data().begin();
        IndexPartition<std::size_t>(r_factorization.mValues.size()).for_each([&](const std::size_t Index) {
            r_factorization.mValues[Index] = *(it_values + Index);
        });

        IndexPartition<std::size_t>(r_factorization.mScales.size()).for_each([&](const std::size_t Index) {
            double diagonal = 0.0;
            for (auto k = r_factorization.mIndex1[Index]; k < r_factorization.mIndex1[Index + 1]; ++k) {
                if (static_cast<std::size_t>(r_factorization.mIndex2[k]) == Index) diagonal = r_factorization.mValues[k];
            }
            r_factorization.mScales[Index] = std::sqrt(std::abs(diagonal));
        });

        bool is_successful = false;
        if constexpr (requires { r_factorization.mSolver.Factorize(r_factorization.Matrix()); }) {
            if (IsSamePattern) {
                is_successful = r_factorization.mSolver.Factorize(r_factorization.Matrix());
                mAction = "numeric factorization only (" + rReason + ")";
                KRATOS_WARNING_IF("SharedEigenDirectSolver", !is_successful)
                    << Label() << "The numeric factorization failed. Trying the full factorization." << std::endl;
            }
        }

        mIsNumericOnly = is_successful;

        if (!is_successful) {
            is_successful = r_factorization.mSolver.Compute(r_factorization.Matrix());
            mAction = "full factorization (" + rReason + ")";
        }

        KRATOS_ERROR_IF_NOT(is_successful) << Label() << "Decomposition failed!" << std::endl;

        r_factorization.mIsFactorized = true;
        if (r_factorization.mpOwner == nullptr) {
            r_factorization.mpOwner = this;
        }
    }

    bool IsSamePattern(const SparseMatrixType& rA) const
    {
        const auto& r_index1 = mpFactorization->mIndex1;
        const auto& r_index2 = mpFactorization->mIndex2;

        if (rA.size1() != r_index1.size() - 1 || rA.size2() != rA.size1() || rA.nnz() != r_index2.size()) {
            return false;
        }

        const auto count_differences = [](const auto& rIndices, const auto itIndices) {
            using IndexType = typename std::decay_t<decltype(rIndices)>::value_type;
            return IndexPartition<std::size_t>(rIndices.size()).template for_each<SumReduction<std::size_t>>([&](const std::size_t Index) -> std::size_t {
                return static_cast<IndexType>(*(itIndices + Index)) != rIndices[Index];
            });
        };

        return count_differences(r_index1, rA.index1_data().begin()) == 0 && count_differences(r_index2, rA.index2_data().begin()) == 0;
    }

    /// Returns the max (finite) relative difference, the number of entries with a difference above the tolerance, and the number of NaN or infinite entries.
    std::tuple<double, std::size_t, std::size_t> CompareValues(const SparseMatrixType& rA) const
    {
        const auto& r_factorization = *mpFactorization;
        const auto it_values = rA.value_data().begin();

        return IndexPartition<std::size_t>(r_factorization.mScales.size()).template for_each<CombinedReduction<MaxReduction<double>, SumReduction<std::size_t>, SumReduction<std::size_t>>>([&](const std::size_t Row) {
            double max_difference = 0.0;
            std::size_t number_of_differences = 0;
            std::size_t number_of_non_finites = 0;
            for (auto k = r_factorization.mIndex1[Row]; k < r_factorization.mIndex1[Row + 1]; ++k) {
                const double difference = std::abs(*(it_values + k) - r_factorization.mValues[k]);
                const double scale = r_factorization.mScales[Row] * r_factorization.mScales[r_factorization.mIndex2[k]];
                // written such that NaNs are counted as different
                if (!(difference <= MatrixTolerance * scale)) ++number_of_differences;
                if (!std::isfinite(difference)) ++number_of_non_finites;
                else if (difference > 0.0) max_difference = std::max(max_difference, difference / scale);
            }
            return std::make_tuple(max_difference, number_of_differences, number_of_non_finites);
        });
    }

    double CalculateBackwardError(const SparseMatrixType& rA, const VectorType& rX, const VectorType& rB) const
    {
        const auto it_index1 = rA.index1_data().begin();
        const auto it_index2 = rA.index2_data().begin();
        const auto it_values = rA.value_data().begin();

        const auto [residual_2, x_2, b_2, norm_a] = IndexPartition<std::size_t>(rA.size1()).template for_each<CombinedReduction<SumReduction<double>, SumReduction<double>, SumReduction<double>, MaxReduction<double>>>([&](const std::size_t Row) {
            double residual = rB[Row];
            double row_sum = 0.0;
            for (std::size_t k = *(it_index1 + Row); k < static_cast<std::size_t>(*(it_index1 + Row + 1)); ++k) {
                const double value = *(it_values + k);
                residual -= value * rX[*(it_index2 + k)];
                row_sum += std::abs(value);
            }
            return std::make_tuple(residual * residual, rX[Row] * rX[Row], rB[Row] * rB[Row], row_sum);
        });

        const double denominator = norm_a * std::sqrt(x_2) + std::sqrt(b_2);
        return residual_2 == 0.0 ? 0.0 : std::sqrt(residual_2) / denominator;
    }
}; // class SharedEigenDirectSolver

} // namespace Kratos
