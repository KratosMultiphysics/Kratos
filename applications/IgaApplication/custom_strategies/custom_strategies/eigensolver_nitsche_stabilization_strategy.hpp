//    |  /           |
//    ' /   __| _` | __|  _ \   __|
//    . \  |   (   | |   (   |\__ `
//   _|\_\_|  \__,_|\__|\___/ ____/
//                   Multi-Physics
//
//   License:        BSD License
//   Kratos default license: kratos/license.txt

#if !defined(KRATOS_EIGENSOLVER_NITSCHE_STABILIZATION_STRATEGY )
#define  KRATOS_EIGENSOLVER_NITSCHE_STABILIZATION_STRATEGY

// System includes
#include <algorithm>
#include <cmath>
#include <unordered_map>

// External includes

// Project includes
#include "solving_strategies/strategies/implicit_solving_strategy.h"
#include "utilities/builtin_timer.h"
#include "utilities/math_utils.h"
#include "spaces/ublas_space.h"

#include "containers/model.h"

// Application includes
#include "custom_utilities/iga_flags.h"
#include "iga_application_variables.h"

namespace Kratos
{

///@name Kratos Globals
///@{

///@}
///@name Type Definitions
///@{

///@}
///@name  Enum's
///@{

///@}
///@name  Functions
///@{

///@}
///@name Kratos Classes
///@{

/// Strategy for solving generalized eigenvalue problems to obtain Nitsche stabilization factor.
template<class TSparseSpace,
         class TDenseSpace,
         class TLinearSolver
         >
class EigensolverNitscheStabilizationStrategy
    : public ImplicitSolvingStrategy<TSparseSpace, TDenseSpace, TLinearSolver>
{
public:
    ///@name Type Definitions
    ///@{

    KRATOS_CLASS_POINTER_DEFINITION(EigensolverNitscheStabilizationStrategy);

    typedef ImplicitSolvingStrategy<TSparseSpace, TDenseSpace, TLinearSolver> BaseType;

    typedef typename BaseType::TSchemeType::Pointer SchemePointerType;

    typedef typename BaseType::TBuilderAndSolverType::Pointer BuilderAndSolverPointerType;

    typedef typename TDenseSpace::VectorType DenseVectorType;

    typedef typename TDenseSpace::MatrixType DenseMatrixType;

    typedef TSparseSpace SparseSpaceType;

    typedef typename TSparseSpace::VectorPointerType SparseVectorPointerType;

    typedef typename TSparseSpace::MatrixPointerType SparseMatrixPointerType;

    typedef typename TSparseSpace::MatrixType SparseMatrixType;

    typedef typename TSparseSpace::VectorType SparseVectorType;

    ///@}
    ///@name Life Cycle
    ///@{

    /// Constructor.
    EigensolverNitscheStabilizationStrategy(
        ModelPart& rModelPart,
        SchemePointerType pScheme,
        BuilderAndSolverPointerType pBuilderAndSolver
        )
        : BaseType(rModelPart),
            mpScheme(pScheme), mpBuilderAndSolver(pBuilderAndSolver)
    {
        KRATOS_TRY

        // ensure initialization of system matrices in InitializeSolutionStep()
        mpBuilderAndSolver->SetDofSetIsInitializedFlag(false);

        // default echo level (mute)
        this->SetEchoLevel(0);

        // default rebuild level (build at each solution step)
        this->SetRebuildLevel(1);

        SparseMatrixType* AuxStiffnessMatrix = new SparseMatrixType;
        mpStiffnessMatrix = Kratos::shared_ptr<SparseMatrixType>(AuxStiffnessMatrix);
        SparseMatrixType* AuxStabilizationMatrix = new SparseMatrixType;
        mpStabilizationMatrix = Kratos::shared_ptr<SparseMatrixType>(AuxStabilizationMatrix);

        KRATOS_CATCH("")
    }

    /// Deleted copy constructor.
    EigensolverNitscheStabilizationStrategy(const EigensolverNitscheStabilizationStrategy& Other) = delete;

    /// Destructor.
    ~EigensolverNitscheStabilizationStrategy() override
    {
        // Clear() controls order of deallocation to avoid invalid memory access
        // in some special cases.
        // warning: BaseType::GetModelPart() may be invalid here.
        this->Clear();
    }

    ///@}
    ///@name Operators
    ///@{

    ///@}
    ///@name Operations
    ///@{

    void SetIsInitialized(bool val)
    {
        mInitializeWasPerformed = val;
    }

    bool GetIsInitialized() const
    {
        return mInitializeWasPerformed;
    }

    void SetScheme(SchemePointerType pScheme)
    {
        mpScheme = pScheme;
    };

    SchemePointerType& pGetScheme()
    {
        return mpScheme;
    };

    void SetBuilderAndSolver(BuilderAndSolverPointerType pNewBuilderAndSolver)
    {
        mpBuilderAndSolver = pNewBuilderAndSolver;
    };

    BuilderAndSolverPointerType& pGetBuilderAndSolver()
    {
        return mpBuilderAndSolver;
    };

    SparseMatrixType& GetStiffnessMatrix()
    {
        return *mpStiffnessMatrix;
    }

    SparseMatrixType& GetStabilizationMatrix()
    {
        return *mpStabilizationMatrix;
    }

    SparseMatrixPointerType& pGetStiffnessMatrix()
    {
        return mpStiffnessMatrix;
    }

    SparseMatrixPointerType& pGetStabilizationMatrix()
    {
        return mpStabilizationMatrix;
    }

    void SetReformDofSetAtEachStepFlag(bool flag)
    {
        this->pGetBuilderAndSolver()->SetReshapeMatrixFlag(flag);
    }

    bool GetReformDofSetAtEachStepFlag() const
    {
        return this->pGetBuilderAndSolver()->GetReshapeMatrixFlag();
    }

    /// Set verbosity level of the solving strategy.
    /**
     * - 0 -> mute... no echo at all
     * - 1 -> print time and basic information
     * - 2 -> print linear solver data
     * - 3 -> print debug information
     */
    void SetEchoLevel(int Level) override
    {
        BaseType::SetEchoLevel(Level);
        this->pGetBuilderAndSolver()->SetEchoLevel(Level);
    }

    /**
     * Initialization to be performed once before using the strategy.
     */
    void Initialize() override
    {
        KRATOS_TRY

        ModelPart& rModelPart = BaseType::GetModelPart();
        const int rank = rModelPart.GetCommunicator().MyPID();

        KRATOS_INFO_IF("EigensolverNitscheStabilizationStrategy", BaseType::GetEchoLevel() > 2 && rank == 0)
            <<  "Entering Initialize" << std::endl;

        // The elements and conditions are not initialized here, since this would reset their reference configuration.

        KRATOS_INFO_IF("EigensolverNitscheStabilizationStrategy", BaseType::GetEchoLevel() > 2 && rank == 0)
            <<  "Exiting Initialize" << std::endl;

        KRATOS_CATCH("")
    }

    /**
     * Clears the internal storage
     */
    void Clear() override
    {
        KRATOS_TRY

        // if the preconditioner is saved between solves, it should be cleared here
        BuilderAndSolverPointerType& pBuilderAndSolver = this->pGetBuilderAndSolver();
        pBuilderAndSolver->GetLinearSystemSolver()->Clear();

        if (this->pGetStiffnessMatrix() != nullptr)
            this->pGetStiffnessMatrix() = nullptr;

        if (this->pGetStabilizationMatrix() != nullptr)
            this->pGetStabilizationMatrix() = nullptr;

        // Re-setting internal flag to ensure that the dof sets are recalculated
        pBuilderAndSolver->SetDofSetIsInitializedFlag(false);

        pBuilderAndSolver->Clear();

        this->pGetScheme()->Clear();

        mInitializeWasPerformed = false;

        KRATOS_CATCH("")
    }

    /**
     * Performs all the required operations that should be done (for each step)
     * before solving the solution step.
     * A member variable should be used as a flag to make sure this function is called only once per step.
     */
    void InitializeSolutionStep() override
    {
        KRATOS_TRY

        ModelPart& rModelPart = BaseType::GetModelPart();
        const int rank = rModelPart.GetCommunicator().MyPID();

        KRATOS_INFO_IF("EigensolverNitscheStabilizationStrategy", BaseType::GetEchoLevel() > 2 && rank == 0)
            <<  "Entering InitializeSolutionStep" << std::endl;

        BuilderAndSolverPointerType& pBuilderAndSolver = this->pGetBuilderAndSolver();
        SchemePointerType& pScheme = this->pGetScheme();
        SparseMatrixPointerType& pStabilizationMatrix = this->pGetStabilizationMatrix();
        SparseMatrixType& rStabilizationMatrix = this->GetStabilizationMatrix();

        // Initialize dummy vectors
        SparseVectorPointerType pDx = SparseSpaceType::CreateEmptyVectorPointer();
        SparseVectorPointerType pb = SparseSpaceType::CreateEmptyVectorPointer();
        auto& rDx = *pDx;
        auto& rb = *pb;

        // Reset solution dofs
        BuiltinTimer system_construction_time;
        if (pBuilderAndSolver->GetDofSetIsInitializedFlag() == false ||
            pBuilderAndSolver->GetReshapeMatrixFlag() == true)
        {
            // Set up list of dofs
            BuiltinTimer setup_dofs_time;
            pBuilderAndSolver->SetUpDofSet(pScheme, rModelPart);

            KRATOS_INFO_IF("Setup Dofs Time", BaseType::GetEchoLevel() > 0 && rank == 0)
                << setup_dofs_time.ElapsedSeconds() << std::endl;

            // Set global equation ids
            BuiltinTimer setup_system_time;
            pBuilderAndSolver->SetUpSystem(rModelPart);

            KRATOS_INFO_IF("Setup System Time", BaseType::GetEchoLevel() > 0 && rank == 0)
                << setup_system_time.ElapsedSeconds() << std::endl;

            // Resize and initialize system matrices
            BuiltinTimer system_matrix_resize_time;
            SparseMatrixPointerType& pStiffnessMatrix = this->pGetStiffnessMatrix();

            // Stiffness matrix
            pBuilderAndSolver->ResizeAndInitializeVectors(
                pScheme, pStiffnessMatrix, pDx, pb, rModelPart);

            // Stabilization matrix
            pBuilderAndSolver->ResizeAndInitializeVectors(
                pScheme, pStabilizationMatrix, pDx, pb, rModelPart);

            KRATOS_INFO_IF("System Matrix Resize Time", BaseType::GetEchoLevel() > 0 && rank == 0)
                << system_matrix_resize_time.ElapsedSeconds() << std::endl;
        }
        else
        {
            SparseSpaceType::Resize(rb, SparseSpaceType::Size1(rStabilizationMatrix));
            SparseSpaceType::Set(rb, 0.0);
            SparseSpaceType::Resize(rDx, SparseSpaceType::Size1(rStabilizationMatrix));
            SparseSpaceType::Set(rDx, 0.0);
        }

        KRATOS_INFO_IF("System Construction Time", BaseType::GetEchoLevel() > 0 && rank == 0)
            << system_construction_time.ElapsedSeconds() << std::endl;

        // Initial operations ... things that are constant over the solution
        // step
        pBuilderAndSolver->InitializeSolutionStep(BaseType::GetModelPart(),
                                                  rStabilizationMatrix, rDx, rb);

        // Initial operations ... things that are constant over the solution
        // step
        pScheme->InitializeSolutionStep(BaseType::GetModelPart(), rStabilizationMatrix, rDx, rb);

        KRATOS_INFO_IF("EigensolverNitscheStabilizationStrategy", BaseType::GetEchoLevel() > 2 && rank == 0)
            <<  "Exiting InitializeSolutionStep" << std::endl;

        KRATOS_CATCH("")
    }

    /**
     * Solve all the required operations that should be done (for each step).
     * Solve for eigenvalues for the Nitsche stabilization factor.
     */
    bool SolveSolutionStep() override
    {
        ModelPart& rModelPart = BaseType::GetModelPart();

        SchemePointerType& pScheme = this->pGetScheme();
        SparseMatrixType& rStiffnessMatrix = this->GetStiffnessMatrix();
        SparseMatrixType& rStabilizationMatrix = this->GetStabilizationMatrix();

        // Initialize dummy rhs vector
        SparseVectorType b;
        SparseSpaceType::Resize(b,SparseSpaceType::Size1(rStiffnessMatrix));
        SparseSpaceType::Set(b,0.0);

        // stiffness matrix
        rModelPart.GetProcessInfo()[BUILD_LEVEL] = 1;
        TSparseSpace::SetToZero(rStiffnessMatrix);
        this->pGetBuilderAndSolver()->Build(pScheme,rModelPart,rStiffnessMatrix,b);

        if (BaseType::GetEchoLevel() == 4) {
            TSparseSpace::WriteMatrixMarketMatrix("StiffnessMatrix.mm", rStiffnessMatrix, false);
        }

        // the eigenvalue problems are solved on the dofs of the boundary
        const std::vector<IndexType> equation_ids = GetBoundaryEquationIds(rModelPart);
        SparseMatrixType reduced_stiffness_matrix;
        ReduceMatrix(rStiffnessMatrix, equation_ids, reduced_stiffness_matrix);

        // largest eigenvalue for the stabilization matrix of the given build level
        auto calculate_eigenvalues = [&](const int BuildLevel, const char* pFileName) {
            rModelPart.GetProcessInfo()[BUILD_LEVEL] = BuildLevel;
            TSparseSpace::SetToZero(rStabilizationMatrix);
            this->pGetBuilderAndSolver()->Build(pScheme,rModelPart,rStabilizationMatrix,b);

            if (BaseType::GetEchoLevel() == 4) {
                TSparseSpace::WriteMatrixMarketMatrix(pFileName, rStabilizationMatrix, false);
            }

            SparseMatrixType reduced_stabilization_matrix;
            ReduceMatrix(rStabilizationMatrix, equation_ids, reduced_stabilization_matrix);
            return SolveEigenvalueProblem(reduced_stabilization_matrix, reduced_stiffness_matrix);
        };
        const DenseVectorType no_stabilization(1, 0.0);

        // displacement
        rModelPart.GetProcessInfo()[EIGENVALUE_NITSCHE_STABILIZATION_VECTOR] = calculate_eigenvalues(2, "StabilizationMatrix.mm");

        // rotation
        rModelPart.GetProcessInfo()[EIGENVALUE_NITSCHE_STABILIZATION_ROTATION_VECTOR] = rModelPart.ConditionsBegin()->Is(IgaFlags::FIX_ROTATION_X)
            ? calculate_eigenvalues(3, "StabilizationRotationMatrix.mm") : no_stabilization;

        // out-of-plane displacement, only for the support condition
        rModelPart.GetProcessInfo()[EIGENVALUE_NITSCHE_STABILIZATION_T3_VECTOR] = rModelPart.ConditionsBegin()->GetGeometry().NumberOfGeometryParts() == 0
            ? calculate_eigenvalues(4, "StabilizationT3Matrix.mm") : no_stabilization;

        return true;
    }

    void FinalizeSolutionStep() override
    {
        KRATOS_TRY;

        const int rank = BaseType::GetModelPart().GetCommunicator().MyPID();
        KRATOS_INFO_IF("EigensolverNitscheStabilizationStrategy", BaseType::GetEchoLevel() > 2 && rank == 0)
            <<  "Entering FinalizeSolutionStep" << std::endl;

        SparseMatrixType& rStabilizationMatrix = this->GetStabilizationMatrix();
        SparseVectorPointerType pDx = SparseSpaceType::CreateEmptyVectorPointer();
        SparseVectorPointerType pb = SparseSpaceType::CreateEmptyVectorPointer();
        pGetBuilderAndSolver()->FinalizeSolutionStep(
            BaseType::GetModelPart(), rStabilizationMatrix, *pDx, *pb);
        pGetScheme()->FinalizeSolutionStep(BaseType::GetModelPart(),
                                           rStabilizationMatrix, *pDx, *pb);
        KRATOS_INFO_IF("EigensolverNitscheStabilizationStrategy", BaseType::GetEchoLevel() > 2 && rank == 0)
            <<  "Exiting FinalizeSolutionStep" << std::endl;

        KRATOS_CATCH("");
    }

    /**
     * Function to perform expensive checks.
     * It is designed to be called ONCE to verify that the input is correct.
     */
    int Check() override
    {
        KRATOS_TRY

        ModelPart& rModelPart = BaseType::GetModelPart();
        const int rank = rModelPart.GetCommunicator().MyPID();

        KRATOS_INFO_IF("EigensolverNitscheStabilizationStrategy", BaseType::GetEchoLevel() > 2 && rank == 0)
            <<  "Entering Check" << std::endl;

        // check the model part
        BaseType::Check();

        // check the scheme
        this->pGetScheme()->Check(rModelPart);

        // check the builder and solver
        this->pGetBuilderAndSolver()->Check(rModelPart);

        KRATOS_INFO_IF("EigensolverNitscheStabilizationStrategy", BaseType::GetEchoLevel() > 2 && rank == 0)
            <<  "Exiting Check" << std::endl;

        return 0;

        KRATOS_CATCH("")
    }

    ///@}

private:
    ///@name Static Member Variables
    ///@{

    ///@}
    ///@name Member Variables
    ///@{

    SchemePointerType mpScheme;

    BuilderAndSolverPointerType mpBuilderAndSolver;

    SparseMatrixPointerType mpStiffnessMatrix;

    SparseMatrixPointerType mpStabilizationMatrix;

    bool mInitializeWasPerformed = false;

    ///@}
    ///@name Private Operators
    ///@{

    ///@}
    ///@name Private Operations
    ///@{

    /// Equation ids of the control points with a nonzero shape function on the boundary (coupling: master, then slave).
    std::vector<IndexType> GetBoundaryEquationIds(ModelPart& rModelPart) const
    {
        const IndexType number_of_parts = rModelPart.ConditionsBegin()->GetGeometry().NumberOfGeometryParts();

        std::vector<IndexType> equation_ids;
        for (IndexType part = 0; part < std::max<IndexType>(number_of_parts, 1); ++part) {
            Model reduced_model;
            ModelPart& r_reduced_model_part = reduced_model.CreateModelPart("new_model");

            for (auto& r_cond : rModelPart.Conditions()) {
                auto& r_geometry = (number_of_parts == 0) ? r_cond.GetGeometry() : r_cond.GetGeometry().GetGeometryPart(part);
                const auto& r_N = r_geometry.ShapeFunctionsValues();

                for (IndexType i = 0; i < r_N.size2(); ++i) {
                    if (r_N(0, i) > 1e-6) {
                        r_reduced_model_part.AddNode(r_geometry.pGetPoint(i));
                    }
                }
            }

            for (auto& r_node : r_reduced_model_part.Nodes()) {
                equation_ids.push_back(r_node.GetDof(DISPLACEMENT_X).EquationId());
                equation_ids.push_back(r_node.GetDof(DISPLACEMENT_Y).EquationId());
                equation_ids.push_back(r_node.GetDof(DISPLACEMENT_Z).EquationId());
            }
        }
        return equation_ids;
    }

    /// Extracts the rows and columns rEquationIds of a symmetric matrix.
    void ReduceMatrix(
        const SparseMatrixType& rMatrix,
        const std::vector<IndexType>& rEquationIds,
        SparseMatrixType& rReducedMatrix) const
    {
        rReducedMatrix = ZeroMatrix(rEquationIds.size(), rEquationIds.size());

        std::unordered_map<IndexType, IndexType> local_ids;
        for (IndexType i = 0; i < rEquationIds.size(); ++i) {
            local_ids[rEquationIds[i]] = i;
        }

        for (auto it_i = rMatrix.begin1(); it_i != rMatrix.end1(); ++it_i) {
            const auto it_local_i = local_ids.find(it_i.index1());
            if (it_local_i == local_ids.end()) continue;
            const IndexType local_i = it_local_i->second;

            for (auto it_j = it_i.begin(); it_j != it_i.end(); ++it_j) {
                const auto it_local_j = local_ids.find(it_j.index2());
                if (it_local_j == local_ids.end()) continue;
                const IndexType local_j = it_local_j->second;

                if (local_i >= local_j) {
                    rReducedMatrix(local_i, local_j) = *it_j;
                    if (local_i != local_j) {
                        rReducedMatrix(local_j, local_i) = *it_j;
                    }
                }
            }
        }
    }

    /// Eigenvalues of Q x = lambda K x (Q: stabilization matrix, K: stiffness matrix), depending on STABILIZATION_METHOD:
    /// 1: largest eigenvalue by power iteration, 2: ratio of the matrix norms as an estimate, 3: eigenvalue solver
    DenseVectorType SolveEigenvalueProblem(
        SparseMatrixType& rStabilizationMatrix,
        SparseMatrixType& rStiffnessMatrix)
    {
        DenseVectorType eigenvalues;
        const int method = BaseType::GetModelPart().GetProcessInfo()[STABILIZATION_METHOD];

        if (method == 1)
        {
            const IndexType size = rStiffnessMatrix.size1();
            DenseVectorType x(size, 1.0);
            DenseVectorType y(size);
            DenseVectorType Qx(size);
            DenseVectorType Kx(size);
            const DenseMatrixType stiffness_dense = rStiffnessMatrix;

            double lambda_max = 0.0;
            for (IndexType iter = 0; iter < 100; ++iter) {
                TSparseSpace::Mult(rStabilizationMatrix, x, Qx);
                TSparseSpace::Mult(rStiffnessMatrix, x, Kx);
                MathUtils<double>::Solve(stiffness_dense, y, Qx); // y = K^{-1} Q x

                const double lambda_old = lambda_max;
                lambda_max = TSparseSpace::Dot(x, Qx) / TSparseSpace::Dot(x, Kx);

                TSparseSpace::Assign(x, 1.0 / std::sqrt(TSparseSpace::Dot(y, y)), y);

                if (std::abs(lambda_max - lambda_old) < 1e-8) {
                    break;
                }
            }

            eigenvalues.resize(1);
            eigenvalues[0] = lambda_max;
        }
        else if (method == 2)
        {
            eigenvalues.resize(1);
            eigenvalues[0] = norm_frobenius(rStabilizationMatrix) / norm_frobenius(rStiffnessMatrix);
        }
        else if (method == 3)
        {
            BuiltinTimer system_solve_time;
            DenseMatrixType eigenvectors;
            this->pGetBuilderAndSolver()->GetLinearSystemSolver()->Solve(
                rStabilizationMatrix,
                rStiffnessMatrix,
                eigenvalues,
                eigenvectors);

            KRATOS_INFO_IF("System Solve Time", BaseType::GetEchoLevel() > 0)
                << system_solve_time.ElapsedSeconds() << std::endl;
        }
        return eigenvalues;
    }

    ///@}
    ///@name Private  Access
    ///@{

    ///@}
    ///@name Private Inquiry
    ///@{

    ///@}

}; /* Class EigensolverNitscheStabilizationStrategy */

///@}

///@name Type Definitions
///@{


///@}

} /* namespace Kratos */

#endif /* KRATOS_EIGENSOLVER_NITSCHE_STABILIZATION_STRATEGY  defined */

