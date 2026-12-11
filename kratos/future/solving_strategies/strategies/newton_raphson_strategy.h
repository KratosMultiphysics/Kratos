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
//                   Riccardo Rossi
//

#pragma once

// System includes

// External includes

// Project includes
#include "utilities/builtin_timer.h"

#ifdef KRATOS_USE_FUTURE
#include "future/linear_operators/sparse_matrix_linear_operator.h"
#include "future/linear_solvers/linear_solver.h"
#include "future/solving_strategies/convergence_criteria/convergence_criteria.h"
#include "future/solving_strategies/schemes/implicit_scheme.h"
#include "future/solving_strategies/strategies/implicit_strategy.h"
#endif

namespace Kratos::Future
{
///@name Kratos Globals
///@{

///@}
///@name Type Definitions
///@{

///@}
///@name Enum's
///@{

///@}
///@name Functions
///@{

///@}
///@name Kratos Classes
///@{

/**
 * @class NewtonRaphsonStrategy
 * @ingroup KratosCore
 * @brief This is a Newton-Raphson strategy for the solution of non-linear problems.
 * @details //TODO: Add more details about the class
 * @tparam TLinearAlgebra The linear algebra type
 * @author Ruben Zorrilla
 * @author Riccardo Rossi
 */
template <class TLinearAlgebra>
class NewtonRaphsonStrategy : public ImplicitStrategy<TLinearAlgebra>
{
public:
    ///@name Type Definitions */
    ///@{

    /** Counted pointer of NewtonRaphsonStrategy */
    KRATOS_CLASS_POINTER_DEFINITION(NewtonRaphsonStrategy);

    /// The definition of the current class base type
    using BaseType = ImplicitStrategy<TLinearAlgebra>;

    // Scheme pointer type definition
    using SchemePointerType = typename BaseType::SchemePointerType;

    // Linear solver pointer definition
    using LinearSolverPointerType = typename BaseType::LinearSolverPointerType;

    // Convergence criteria pointer definition
    using ConvergenceCriteriaPointerType = typename BaseType::ConvergenceCriteriaPointerType;

    /// Dense vector tag type definition
    using DenseVectorTag = typename LinearSystemTags::DenseVectorTag;

    /// Sparse matrix tag type definition
    using SparseMatrixTag = typename LinearSystemTags::SparseMatrixTag;

    /// Matrix type definition
    using MatrixType = typename TLinearAlgebra::MatrixType;

    /// Vector type definition
    using VectorType = typename TLinearAlgebra::VectorType;

    ///@}
    ///@name Life Cycle
    ///@{

    /**
     * @brief Default constructor
     */
    explicit NewtonRaphsonStrategy() = default;

    /**
     * @brief Default constructor. (with parameters)
     * @param rModelPart The model part of the problem
     * @param ThisParameters The configuration parameters
     */
    explicit NewtonRaphsonStrategy(
        ModelPart& rModelPart,
        Parameters ThisParameters)
        : BaseType(rModelPart, ThisParameters)
    {
        // Validate and assign defaults
        ThisParameters.ValidateAndAssignDefaults(GetDefaultParameters());
        this->AssignSettings(ThisParameters);

        //TODO: In here we should leverage the Registry to construct the scheme and linear solver from the json input settings
    }

    /**
     * @brief Model - Parameters constructor
     * @param rModel The model container of the problem
     * @param ThisParameters The configuration parameters
     */
    explicit NewtonRaphsonStrategy(
        Model &rModel,
        Parameters ThisParameters)
        : BaseType(rModel, ThisParameters)
    {
        // Validate and assign defaults
        ThisParameters.ValidateAndAssignDefaults(GetDefaultParameters());
        this->AssignSettings(ThisParameters);

        //TODO: In here we should leverage the Registry to construct the scheme and linear solver from the json input settings
    }

    //TODO: Temporary constructor to be used until we fix the registry stuff
    /**
     * @brief Default constructor
     * @param rModelPart The model part of the problem
     * @param pScheme The integration scheme
     * @param pNewLinearSolver The linear solver employed
     * @param pNewConvergenceCriteria The convergence criteria employed
     * @param MaxIterations The maximum number of iterations
     * @param CalculateReactionFlag The flag for the reaction calculation
     * @param ReformDofsAtEachStep The flag that allows to compute the modification of the DOF
     */
    explicit NewtonRaphsonStrategy(
        ModelPart& rModelPart,
        SchemePointerType pScheme,
        LinearSolverPointerType pLinearSolver,
        ConvergenceCriteriaPointerType pConvergenceCriteria,
        unsigned int MaxIterations = 30,
        bool CalculateReactions = false,
        bool ReformDofsAtEachStep = false)
        : BaseType(rModelPart, pScheme, pLinearSolver, pConvergenceCriteria, CalculateReactions, ReformDofsAtEachStep)
        , mMaxIteration(MaxIterations)
    {
        KRATOS_TRY

        KRATOS_CATCH("")
    }

    /** Copy constructor.
     */
    NewtonRaphsonStrategy(const NewtonRaphsonStrategy &Other) = delete;

    /**
     * @brief Destructor.
     * @details In trilinos third party library, the linear solver's preconditioner should be freed before the system matrix. We control the deallocation order with Clear().
     */
    ~NewtonRaphsonStrategy() override
    {
        // Clear current class
        this->Clear();
    }

    ///@}
    ///@name Operators
    ///@{

    ///@}
    ///@name Operations
    ///@{

    typename Strategy::Pointer Create(
        ModelPart& rModelPart,
        Parameters ThisParameters) const override
    {
        return Kratos::make_shared<NewtonRaphsonStrategy<TLinearAlgebra>>(rModelPart, ThisParameters);
    }

    void Initialize() override
    {
        // Call base class Initialize
        // Note that this calls the Initialize of the scheme
        BaseType::Initialize();

        // Initialize convergence criteria
        this->pGetConvergenceCriteria()->Initialize(this->GetImplicitStrategyData());
    }

    void InitializeSolutionStep() override
    {
        // Call base class InitializeSolutionStep
        // Note that this calls the InitializeSolutionStep of the scheme
        BaseType::InitializeSolutionStep();

        //FIXME: I think we should build the constraints here (once if the effective dof set doesn't change or at every time step)
        //FIXME: Indeed, I think we are building the constraints twice (one in the predict and then here)

        // If required by the convergence criteria, perform a build of the residual vector
        // Note that the linear system constraints are not built again as they are not expected to change during the solution step
        auto p_scheme = this->pGetScheme();
        auto& r_strategy_data_container = this->GetImplicitStrategyData();
        if (this->pGetConvergenceCriteria()->RequiresBuild()) {
            auto p_rhs = r_strategy_data_container.pGetLinearSystem()->pGetVector(DenseVectorTag::RHS);
            p_rhs->SetValue(0.0);
            p_scheme->Build(*p_rhs);
            p_scheme->BuildLinearSystemConstraints(r_strategy_data_container); //TODO: Indicate if the constraints are built in here
            p_scheme->ApplyLinearSystemConstraints(r_strategy_data_container, true); // The true flag skips the LHS application
        }

        // Initialize convergence criteria step
        this->pGetConvergenceCriteria()->InitializeSolutionStep(this->GetImplicitStrategyData());
    }

    bool SolveSolutionStep() override
    {
        // Get scheme and convergence criteria pointers
        auto p_scheme = this->pGetScheme();
        auto p_conv_crit = this->pGetConvergenceCriteria();

        // Get system data
        auto& r_dof_set = this->GetDofSet();
        auto& r_eff_dof_set = this->GetEffectiveDofSet();
        auto& r_strategy_data_container = this->GetImplicitStrategyData();

        // Get system arrays
        auto p_linear_system = r_strategy_data_container.pGetLinearSystem();
        auto& r_dx = *(p_linear_system->pGetVector(DenseVectorTag::Dx));
        auto& r_lhs = *(p_linear_system->pGetMatrix(SparseMatrixTag::LHS));
        auto& r_rhs = *(p_linear_system->pGetVector(DenseVectorTag::RHS));

        // Build the linear system constraints
        // Note that the constraints are built once as they are not expected to change during the solution step
        p_scheme->BuildLinearSystemConstraints(r_strategy_data_container); //TODO: this can be skipped if the constraints have been already built in the InitializeSolutionStep (see the convergence build). Create a mBuildConstraints internal flag

        // Newton-Raphson cycle
        bool is_converged = false;
        unsigned int iteration_number = 0;
        while (!is_converged && iteration_number < mMaxIteration) {

            // Initialize current iteration
            ++iteration_number;
            this->GetModelPart().GetProcessInfo()[NL_ITERATION_NUMBER] = iteration_number;
            p_scheme->InitializeNonLinIteration(r_strategy_data_container);
            p_conv_crit->InitializeNonLinearIteration(r_strategy_data_container);

            // Build the system
            if (iteration_number == 1 && mUseOldStiffnessInFirstIteration) {
                // Initialize values
                r_dx.SetValue(0.0);

                // Linearize the system on the previous step's converged configuration and apply the constraints
                this->BuildLinearizedOnPreviousIteration();
                p_scheme->ApplyLinearSystemConstraints(r_strategy_data_container);

            } else if (!(this->GetStiffnessMatrixIsBuilt())) {
                // Initialize values
                r_lhs.SetValue(0.0);
                r_rhs.SetValue(0.0);
                r_dx.SetValue(0.0);

                // Build the local system and apply the constraints
                p_scheme->Build(r_lhs, r_rhs);
                p_scheme->ApplyLinearSystemConstraints(r_strategy_data_container);

                // Mark the stiffness matrix as built so that it is not rebuilt at the next iteration
                this->SetStiffnessMatrixIsBuilt(true);

            } else {
                // Initialize values
                r_rhs.SetValue(0.0);
                r_dx.SetValue(0.0);

                // Build the residual and apply the constraints
                // Note that the LHS is kept from the previous iteration (constant stiffness)
                p_scheme->Build(r_rhs);
                p_scheme->ApplyLinearSystemConstraints(r_strategy_data_container, true); // The true flag skips the LHS application

            }

            // Get the effective linear system to solve the system
            auto p_eff_lin_sys = r_strategy_data_container.pGetEffectiveLinearSystem();

            // Solve the system
            const auto& rp_linear_solver = this->pGetLinearSolver();
            if (rp_linear_solver->RequiresAdditionalData()) {
                p_eff_lin_sys->SetAdditionalData(this->GetModelPart(), r_eff_dof_set);
                rp_linear_solver->PrepareAdditionalData(*p_eff_lin_sys);
            }
            rp_linear_solver->Initialize(*p_eff_lin_sys); //TODO: Check if this is needed at each iteration (only if the effective linear system changes the size, e.g., changing the Dirichlet BCs in elimination or the constraints set)
            rp_linear_solver->InitializeSolutionStep(*p_eff_lin_sys); //TODO: Check if this is needed at each iteration (only if the effective linear system changes the size, e.g., changing the Dirichlet BCs in elimination or the constraints set)
            rp_linear_solver->PerformSolutionStep(*p_eff_lin_sys);
            rp_linear_solver->FinalizeSolutionStep(*p_eff_lin_sys); //TODO: Check if this is needed at each iteration (only if the effective linear system changes the size, e.g., changing the Dirichlet BCs in elimination or the constraints set)

            // Update results (note that this also updates the mesh if needed)
            p_scheme->Update(r_strategy_data_container);

            // Debugging info
            this->EchoInfo();

            // Finalize current (unique) non linear iteration
            p_scheme->FinalizeNonLinIteration(r_strategy_data_container);
            p_conv_crit->FinalizeNonLinearIteration(r_strategy_data_container);

            // Check convergence
            if (p_conv_crit->RequiresBuild()) {
                r_rhs.SetValue(0.0);
                p_scheme->Build(r_rhs);
                p_scheme->ApplyLinearSystemConstraints(r_strategy_data_container, true); // The true flag skips the LHS application
            }
            is_converged = p_conv_crit->IsConverged(r_strategy_data_container);

            // Set the stiffness matrix built flag
            // Note that when the stiffness matrix is not updated at each iteration, the matrix
            // built at the first iteration (i.e., on the previous step's converged state when the
            // old-stiffness option is enabled) is kept for the rest of the solution step
            if (mUpdateStiffnessAtEachIteration) {
                this->SetStiffnessMatrixIsBuilt(false);
            } else {
                this->SetStiffnessMatrixIsBuilt(true);
            }
        }

        // Plots a warning if the maximum number of iterations is exceeded
        if (!is_converged) {
            KRATOS_WARNING_IF("NewtonRaphsonStrategy", this->GetEchoLevel() > 0)
                << "Maximum iterations (" << mMaxIteration << ") reached without convergence" << std::endl;
        } else {
            KRATOS_INFO_IF("NewtonRaphsonStrategy", this->GetEchoLevel() > 0)
                << "Convergence achieved after " << iteration_number << " / " << mMaxIteration << " iterations" << std::endl;
        }

        // Calculate reactions if required //TODO: Think on the constraints in here!!!
        if (this->GetComputeReactions()) {
            p_scheme->CalculateReactions(r_dof_set, r_rhs);
        }

        //FIXME: Free the effective arrays memory if p_lhs != p_eff_lhs

        return is_converged;
    }

    void FinalizeSolutionStep() override
    {
        // Call base class FinalizeSolutionStep
        // Note that this calls the FinalizeSolutionStep of the scheme
        BaseType::FinalizeSolutionStep();

        // Finalize convergence criteria step
        this->pGetConvergenceCriteria()->FinalizeSolutionStep(this->GetImplicitStrategyData());
    }

    int Check() override
    {
        KRATOS_TRY

        // Base implicit stategy check
        int check = BaseType::Check();

        // If required, check that the buffer size is large enough to linearize on the previous step's converged configuration
        const auto& r_model_part = this->GetModelPart();
        KRATOS_ERROR_IF(r_model_part.GetBufferSize() < 2 && mUseOldStiffnessInFirstIteration)
            << "To use the 'use_old_stiffness_in_first_iteration' option a minimum buffer size of 2 is required. Current buffer size is: " << r_model_part.GetBufferSize() << std::endl;

        return check;

        KRATOS_CATCH("")
    }

    Parameters GetDefaultParameters() const override
    {
        // Current class default parameters
        Parameters default_parameters = Parameters(R"({
            "name" : "newton_raphson_strategy",
            "max_iteration" : 10,
            "update_stiffness_at_each_iteration" : true,
            "use_old_stiffness_in_first_iteration" : false
        })");

        // Add base class default parameters
        default_parameters.RecursivelyAddMissingParameters(BaseType::GetDefaultParameters());

        return default_parameters;
    }

    /**
     * @brief Returns the name of the class as used in the settings (snake_case format)
     * @return The name of the class
     */
    static std::string Name()
    {
        return "newton_raphson_strategy";
    }

    ///@}
    ///@name Access
    ///@{

    /**
     * @brief This method sets the MaxIteration number
     * @param MaxIteration The max iteration number to be used in the solution step
     */
    void SetMaxIteration(const unsigned int MaxIteration)
    {
        mMaxIteration = MaxIteration;
    }

    /**
     * @brief This method returns the MaxIteration number
     * @return The max iteration number to be used in the solution step
     */
    unsigned int GetMaxIteration() const
    {
        return mMaxIteration;
    }

    /**
     * @brief This method sets the flag mUpdateStiffnessAtEachIteration
     * @param UpdateStiffnessAtEachIteration The flag that tells if the stiffness matrix is rebuilt at each iteration
     */
    void SetUpdateStiffnessAtEachIteration(const bool UpdateStiffnessAtEachIteration)
    {
        mUpdateStiffnessAtEachIteration = UpdateStiffnessAtEachIteration;
    }

    /**
     * @brief This method returns the flag mUpdateStiffnessAtEachIteration
     * @return The flag that tells if the stiffness matrix is rebuilt at each iteration
     */
    bool GetUpdateStiffnessAtEachIteration() const
    {
        return mUpdateStiffnessAtEachIteration;
    }

    /**
     * @brief This method sets the flag mUseOldStiffnessInFirstIteration
     * @param UseOldStiffnessInFirstIteration The flag that tells if the first iteration of the solution step
     *        is linearized on the previous step's converged configuration
     */
    void SetUseOldStiffnessInFirstIteration(const bool UseOldStiffnessInFirstIteration)
    {
        mUseOldStiffnessInFirstIteration = UseOldStiffnessInFirstIteration;
    }

    /**
     * @brief This method returns the flag mUseOldStiffnessInFirstIteration
     * @return The flag that tells if the first iteration of the solution step is linearized on the previous step's converged configuration
     */
    bool GetUseOldStiffnessInFirstIteration() const
    {
        return mUseOldStiffnessInFirstIteration;
    }

    ///@}
    ///@name Inquiry
    ///@{

    ///@}
    ///@name Input and output
    ///@{

    std::string Info() const override
    {
        return "NewtonRaphsonStrategy";
    }

    void PrintInfo(std::ostream& rOStream) const override
    {
        rOStream << Info();
    }

    void PrintData(std::ostream& rOStream) const override
    {
        rOStream << Info();
    }

    ///@}
    ///@name Friends
    ///@{

    ///@}
protected:
    ///@name Protected static Member Variables
    ///@{

    ///@}
    ///@name Protected member Variables
    ///@{

    ///@}
    ///@name Protected Operators
    ///@{

    ///@}
    ///@name Protected Operations
    ///@{

    /**
     * @brief This method assigns settings to member variables
     * @param ThisParameters Parameters that are assigned to the member variables
     */
    void AssignSettings(const Parameters ThisParameters) override
    {
        // Call base class AssignSettings
        BaseType::AssignSettings(ThisParameters);

        // Assign current Newton-Raphson settings
        mMaxIteration = ThisParameters["max_iteration"].GetInt();
        mUpdateStiffnessAtEachIteration = ThisParameters["update_stiffness_at_each_iteration"].GetBool();
        mUseOldStiffnessInFirstIteration = ThisParameters["use_old_stiffness_in_first_iteration"].GetBool();
    }

    ///@}
    ///@name Protected  Access
    ///@{

    ///@}
    ///@name Protected LifeCycle
    ///@{

    ///@}
private:
    ///@name Static Member Variables
    ///@{

    ///@}
    ///@name Member Variables
    ///@{

    unsigned int mMaxIteration = 10; // Maximum number of iterations

    bool mUpdateStiffnessAtEachIteration = true; // Indicates if the stiffness matrix is updated at each iteration

    bool mUseOldStiffnessInFirstIteration = false; // Indicates if the first iteration is linearized on the previous time step solution

    ///@}
    ///@name Private Operators
    ///@{

    ///@}
    ///@name Private Operations
    ///@{

    /**
     * @brief Builds the linear system linearized on the previous step's converged configuration
     * @details This method implements the "use old stiffness in first iteration" capability:
     * - The database is rolled back to the previous step's converged state and the local system is built in there
     * - The database is restored to the current (predicted) state
     * - The RHS is corrected with the LHS times the increment applied between the old and the current states
     * Note that all DOFs are directly assigned (i.e., free, fixed and slave standard DOFs together with the
     * effective-only DOFs, regardless of their fixity) so the previous state is exactly recovered in both the
     * standard and the effective DOF sets. The prediction is assumed to be constraint-consistent.
     * Note that the LHS and the RHS are left ready to be solved (i.e., with the constraints applied)
     */
    void BuildLinearizedOnPreviousIteration()
    {
        auto p_scheme = this->pGetScheme();
        auto& r_dof_set = this->GetDofSet();
        auto& r_eff_dof_set = this->GetEffectiveDofSet();
        auto& r_strategy_data_container = this->GetImplicitStrategyData();

        // Check that the buffer size is large enough to access the previous step's values
        const auto& r_model_part = this->GetModelPart();
        KRATOS_ERROR_IF(r_model_part.GetBufferSize() < 2)
            << "To use the 'use_old_stiffness_in_first_iteration' option a minimum buffer size of 2 is required. Current buffer size is: " << r_model_part.GetBufferSize() << std::endl;

        // Get the standard and effective solution increment vectors
        auto& r_dx = *(r_strategy_data_container.pGetLinearSystem()->pGetVector(DenseVectorTag::Dx));
        auto& r_eff_dx = *(r_strategy_data_container.pGetEffectiveLinearSystem()->pGetVector(DenseVectorTag::Dx));

        // Compute the increment applied between the previous step's converged state and the current (predicted) state
        // Note that all standard DOFs (free, fixed and slave) are considered as the correction below is done in the standard system
        VectorType dx_prediction(r_dx.size());
        block_for_each(r_dof_set, [&](Dof<double>& rDof){
            dx_prediction[rDof.EquationId()] = rDof.GetSolutionStepValue() - rDof.GetSolutionStepValue(1);
        });

        // Compute the same increment for all effective DOFs
        // Note that this includes the constraint-only DOFs (i.e., those not present in the standard DOF set) and
        // the fixed effective DOFs, which cannot be stored in the effective solution increment vector
        VectorType eff_dx_prediction(r_eff_dof_set.size());
        block_for_each(r_eff_dof_set, [&](Dof<double>& rEffDof){
            eff_dx_prediction[rEffDof.EffectiveEquationId()] = rEffDof.GetSolutionStepValue() - rEffDof.GetSolutionStepValue(1);
        });

        // Rollback the database to the previous step's converged state
        // Note that all DOFs are directly assigned as the scheme's Update skips the fixed ones, so the effective
        // DOFs (including the constraint-only and the fixed ones) are explicitly recovered from their history
        // The zeroed increments make the scheme's Update only refresh its internal data (e.g., derivatives or mesh)
        r_dx.SetValue(0.0);
        r_eff_dx.SetValue(0.0);
        block_for_each(r_eff_dof_set, [](Dof<double>& rEffDof){
            rEffDof.GetSolutionStepValue() = rEffDof.GetSolutionStepValue(1);
        });
        block_for_each(r_dof_set, [](Dof<double>& rDof){
            rDof.GetSolutionStepValue() = rDof.GetSolutionStepValue(1);
        });
        p_scheme->Update(r_strategy_data_container);

        // Get the local system LHS and RHS references
        // Note that the previous step linearization is stored in the main linear system
        auto p_linear_system = r_strategy_data_container.pGetLinearSystem();
        auto& r_lhs = *(p_linear_system->pGetMatrix(SparseMatrixTag::LHS));
        auto& r_rhs = *(p_linear_system->pGetVector(DenseVectorTag::RHS));

        // Build the local system at the previous step's converged state
        r_lhs.SetValue(0.0);
        r_rhs.SetValue(0.0);
        p_scheme->Build(r_lhs, r_rhs);

        // Restore the database to the current (predicted) state
        // Note that the effective DOFs are restored first, and then the standard ones overwrite the shared ones
        // with the same value, so the effective-only DOFs are also brought back to their current value
        r_dx.SetValue(0.0);
        r_eff_dx.SetValue(0.0);
        block_for_each(r_eff_dof_set, [&eff_dx_prediction](Dof<double>& rEffDof){
            rEffDof.GetSolutionStepValue() = rEffDof.GetSolutionStepValue(1) + eff_dx_prediction[rEffDof.EffectiveEquationId()];
        });
        block_for_each(r_dof_set, [&dx_prediction](Dof<double>& rDof){
            rDof.GetSolutionStepValue() = rDof.GetSolutionStepValue(1) + dx_prediction[rDof.EquationId()];
        });
        p_scheme->Update(r_strategy_data_container);

        // Correct the RHS with the LHS times the applied increment (i.e., rb -= A*dx_prediction)
        r_lhs.SpMV(-1.0, dx_prediction, 1.0, r_rhs);
    }

    ///@}
    ///@name Private  Access
    ///@{

    ///@}
    ///@name Private Inquiry
    ///@{

    ///@}
    ///@name Un accessible methods
    ///@{

    ///@}
}; /* Class NewtonRaphsonStrategy */

///@}
///@name Type Definitions */
///@{

///@}
} // namespace Kratos::Future

