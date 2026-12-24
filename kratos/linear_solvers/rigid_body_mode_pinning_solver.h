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
 *            - InitializeSolutionStep  -> runs local per-body (A * Z_c * Q_c) deflation + coupled-cluster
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
     * @param ResidualTolerance Relative RESIDUAL tolerance ||A z|| / (scale ||z||) used to accept modes
     */
    RigidBodyModePinningSolver(
        typename BaseType::Pointer pLinearSolver,
        const double ResidualTolerance = 1.0e-6)
        : BaseType(),
          mpLinearSolver(pLinearSolver),
          mKernel(ResidualTolerance)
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
            "residual_tolerance"    : 1.0e-6,
            "use_element_topology"  : true,
            "max_svd_candidates"    : 256,
            "echo_level"            : 0
        })");

        ThisParameters.ValidateAndAssignDefaults(default_parameters);

        mKernel.SetResidualTolerance(ThisParameters["residual_tolerance"].GetDouble());
        mKernel.SetUseElementTopology(ThisParameters["use_element_topology"].GetBool());
        mKernel.SetMaxSvdCandidates(static_cast<std::size_t>(ThisParameters["max_svd_candidates"].GetInt()));

        mEchoLevel = ThisParameters["echo_level"].GetInt();

        mpLinearSolver = LinearSolverFactoryType().Create(ThisParameters["inner_solver_settings"]);

        KRATOS_CATCH("")
    }

    RigidBodyModePinningSolver(const RigidBodyModePinningSolver& Other) = delete;

    ~RigidBodyModePinningSolver() override = default;

    /**
     * @brief Returns the JSON schema of the 'linear_solver_settings' block accepted by this class.
     */
    static std::string GetSchemaString()
    {
        return R"schema({
            "$schema": "https://json-schema.org/draft/2020-12/schema#",
            "title": "RigidBodyModePinningSolver",
            "description": "Schema for the settings of the rigid-body-mode-pinning wrapper solver ('rigid_body_mode_pinning').",
            "type": "object",
            "properties": {
                "solver_type": {
                    "const": "rigid_body_mode_pinning"
                },
                "inner_solver_settings": {
                    "description": "Settings of the wrapped linear solver, passed to the linear solver factory as is.",
                    "allOf": [
                        {"$ref": "linear_solvers.json"}
                    ],
                    "default": {
                        "solver_type": "skyline_lu_factorization"
                    }
                },
                "tolerance": {
                    "type": "number",
                    "description": "Tolerance used to detect unconstrained (rigid body) components.",
                    "default": 1.0e-6
                },
                "echo_level": {
                    "type": "integer",
                    "description": "Verbosity level (0: no output).",
                    "default": 0
                }
            },
            "required": ["solver_type"]
        })schema";
    }

    virtual Parameters GetSchema() const
    {
        return Parameters(GetSchemaString());
    }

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
     * @brief Detects and pins the rigid body modes in place, then delegates the
     *        initialization of the solution step to the wrapped solver.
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

    void SetResidualTolerance(double NewResidualTolerance)
    {
        mKernel.SetResidualTolerance(NewResidualTolerance);
    }

    double GetResidualTolerance() const
    {
        return mKernel.GetResidualTolerance();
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
    int mEchoLevel = 0;
    KernelType mKernel;

    ///@}
}; // Class RigidBodyModePinningSolver

///@}
}  // namespace Kratos
