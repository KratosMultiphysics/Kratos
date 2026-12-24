//    |  /           |
//    ' /   __| _` | __|  _ \   __|
//    . \  |   (   | |   (   |\__ `
//   _|\_\_|  \__,_|\__|\___/ ____/
//                   Multi-Physics
//
//   License:        BSD License
//   Kratos default license: kratos/license.txt

#if !defined(KRATOS_EIGENSOLVER_NITSCHE_STABILIZATION_SCHEME )
#define  KRATOS_EIGENSOLVER_NITSCHE_STABILIZATION_SCHEME

// System includes
#include <algorithm>

// External includes

// Project includes
#include "includes/define.h"
#include "includes/element.h"
#include "includes/condition.h"
#include "includes/process_info.h"
#include "includes/ublas_interface.h"
#include "solving_strategies/schemes/scheme.h"

// Application includes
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

/// An adapter scheme for obtaining stiffness and stabilization matrices for Nitsche eigenvalue problems.
template<class TSparseSpace,
         class TDenseSpace
         >
class EigensolverNitscheStabilizationScheme : public Scheme<TSparseSpace,TDenseSpace>
{
public:
    ///@name Type Definitions
    ///@{

    KRATOS_CLASS_POINTER_DEFINITION( EigensolverNitscheStabilizationScheme );

    typedef Scheme<TSparseSpace,TDenseSpace> BaseType;

    typedef typename BaseType::LocalSystemVectorType LocalSystemVectorType;

    typedef typename BaseType::LocalSystemMatrixType LocalSystemMatrixType;

    ///@}
    ///@name Life Cycle
    ///@{

    /// Constructor.
    EigensolverNitscheStabilizationScheme() : Scheme<TSparseSpace,TDenseSpace>() {}

    /// Destructor.
    ~EigensolverNitscheStabilizationScheme() override {}

    ///@}
    ///@name Operations
    ///@{

    /**
     * The builder assembles matrices of the size of EquationId. Entities without a contribution return zeros, and smaller
     * matrices (corner conditions, whose equation ids include those of the neighbour) are filled up with zeros.
     */
    static void MatchContributionSize(
        LocalSystemMatrixType& rLHS,
        LocalSystemVectorType& rRHS,
        const std::size_t Size,
        const bool Computed)
    {
        if (!Computed) {
            rLHS = ZeroMatrix(Size, Size);
            rRHS = ZeroVector(Size);
            return;
        }
        if (rLHS.size1() != Size || rLHS.size2() != Size) {
            KRATOS_ERROR_IF(rLHS.size1() > Size || rLHS.size2() > Size)
                << "Local contribution (" << rLHS.size1() << "x" << rLHS.size2()
                << ") larger than the equation id vector (" << Size << ")." << std::endl;
            LocalSystemMatrixType padded = ZeroMatrix(Size, Size);
            for (std::size_t i = 0; i < rLHS.size1(); ++i)
                for (std::size_t j = 0; j < rLHS.size2(); ++j)
                    padded(i, j) = rLHS(i, j);
            rLHS.swap(padded);
        }
        if (rRHS.size() != Size) {
            LocalSystemVectorType padded = ZeroVector(Size);
            for (std::size_t i = 0; i < std::min<std::size_t>(rRHS.size(), Size); ++i) padded[i] = rRHS[i];
            rRHS.swap(padded);
        }
    }

    /**
     * This function is overrided from the scheme.h and is called in the builder and solver.
     * It "asks" the matrix needed to the element for stiffness matrices in Nitsche stabilization eigenvalue problems.
     */
    void CalculateSystemContributions(
        Element& rCurrentElement,
        LocalSystemMatrixType& LHS_Contribution,
        LocalSystemVectorType& RHS_Contribution,
        Element::EquationIdVectorType& EquationId,
        const ProcessInfo& CurrentProcessInfo
    ) override
    {
        KRATOS_TRY

        const bool compute = (CurrentProcessInfo[BUILD_LEVEL] == 1);
        if (compute)
        {
            rCurrentElement.CalculateLocalSystem(LHS_Contribution,RHS_Contribution,CurrentProcessInfo);
        }

        rCurrentElement.EquationIdVector(EquationId,CurrentProcessInfo);
        MatchContributionSize(LHS_Contribution, RHS_Contribution, EquationId.size(), compute);

        KRATOS_CATCH("")
    }

    /**
     * This function is overrided from the scheme.h and is called in the builder and solver.
     * It "asks" the matrix needed to the condition for stabilization matrices in Nitsche stabilization eigenvalue problems.
     */
    void CalculateSystemContributions(
        Condition& rCurrentCondition,
        LocalSystemMatrixType& LHS_Contribution,
        LocalSystemVectorType& RHS_Contribution,
        Condition::EquationIdVectorType& EquationId,
        const ProcessInfo& CurrentProcessInfo) override
    {
        KRATOS_TRY

        const bool compute = (CurrentProcessInfo[BUILD_LEVEL] >= 2 && CurrentProcessInfo[BUILD_LEVEL] <= 4);
        if (compute)
        {
            rCurrentCondition.CalculateLocalSystem(LHS_Contribution,RHS_Contribution,CurrentProcessInfo);
        }

        rCurrentCondition.EquationIdVector(EquationId,CurrentProcessInfo);
        MatchContributionSize(LHS_Contribution, RHS_Contribution, EquationId.size(), compute);

        KRATOS_CATCH("")
    }

    ///@}

}; /* Class Scheme */

///@}

///@name Type Definitions
///@{

///@}

}  /* namespace Kratos.*/

#endif /* KRATOS_EIGENSOLVER_NITSCHE_STABILIZATION_SCHEME  defined */


