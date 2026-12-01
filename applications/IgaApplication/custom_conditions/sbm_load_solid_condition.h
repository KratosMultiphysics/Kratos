//  KRATOS  _____________
//         /  _/ ____/   |
//         / // / __/ /| |
//       _/ // /_/ / ___ |
//      /___/\____/_/  |_| Application
//
//  License:         BSD License
//                   Kratos default license: kratos/license.txt
//
//  Main authors:    Andrea Gorgi
//

#pragma once


// System includes
#include "includes/define.h"
#include "includes/condition.h"

// External includes

// Project includes
#include "iga_application_variables.h"
#include "includes/constitutive_law.h"
#include "includes/kratos_parameters.h"

namespace Kratos
{
/// Condition for penalty support condition
class KRATOS_API(IGA_APPLICATION) SbmLoadSolidCondition
    : public Condition
{
public:
    ///@name Type Definitions
    ///@{

    /// Counted pointer definition of SbmLoadSolidCondition
    KRATOS_CLASS_INTRUSIVE_POINTER_DEFINITION(SbmLoadSolidCondition);

    /// Size types
    using SizeType = std::size_t;
    using IndexType = std::size_t;

    ///@}
    ///@name Life Cycle
    ///@{
    
    void Initialize(const ProcessInfo& rCurrentProcessInfo) override;

    /// Evaluate cloned material laws without changing their committed history.
    Parameters GetDiagnosticData(const ProcessInfo& rCurrentProcessInfo);

    /// Constructor with Id and geometry
    SbmLoadSolidCondition(
        IndexType NewId,
        GeometryType::Pointer pGeometry)
        : Condition(NewId, pGeometry)
    {};

    /// Constructor with Id, geometry and property
    SbmLoadSolidCondition(
        IndexType NewId,
        GeometryType::Pointer pGeometry,
        PropertiesType::Pointer pProperties)
        : Condition(NewId, pGeometry, pProperties)
    {};

    /// Default constructor
    SbmLoadSolidCondition() : Condition()
    {};

    /// Destructor
    virtual ~SbmLoadSolidCondition() override
    {};

    ///@}
    ///@name Life Cycle
    ///@{

    /// Create with Id, pointer to geometry and pointer to property
    Condition::Pointer Create(
        IndexType NewId,
        GeometryType::Pointer pGeom,
        PropertiesType::Pointer pProperties
    ) const override
    {
        return Kratos::make_intrusive<SbmLoadSolidCondition>(
            NewId, pGeom, pProperties);
    };

    /// Create with Id, pointer to geometry and pointer to property
    Condition::Pointer Create(
        IndexType NewId,
        NodesArrayType const& ThisNodes,
        PropertiesType::Pointer pProperties
    ) const override
    {
        return Kratos::make_intrusive<SbmLoadSolidCondition>(
            NewId, GetGeometry().Create(ThisNodes), pProperties);
    };

    ///@}
    ///@name Operations
    ///@{

    /**
    * @brief This is called during the assembling process in order
    *        to calculate the condition right hand side matrix
    * @param rLeftHandSideMatrix the condition right hand side matrix
    * @param rCurrentProcessInfo the current process info
    */
    void CalculateRightHandSide(
        VectorType& rRightHandSideVector,
        const ProcessInfo& rCurrentProcessInfo) override;

    /**
    * @brief This is called during the assembling process in order
    *        to calculate the condition left hand side matrix
    * @param rLeftHandSideMatrix the condition left hand side matrix
    * @param rCurrentProcessInfo the current process info
    */
    void CalculateLeftHandSide(
        MatrixType& rLeftHandSideMatrix,
        const ProcessInfo& rCurrentProcessInfo) override;

    /**
     * @brief This function provides a more general interface to the element.
     * @details It is designed so that rLHSvariables and rRHSvariables are
     *          passed to the element thus telling what is the desired output
     * @param rLeftHandSideMatrix container with the output Left Hand Side matrix
     * @param rRightHandSideVector container for the desired RHS output
     * @param rCurrentProcessInfo the current process info instance
     */
    void CalculateLocalSystem(
        MatrixType& rLeftHandSideMatrix,
        VectorType& rRightHandSideVector,
        const ProcessInfo& rCurrentProcessInfo) override;

    /**
    * @brief Sets on rResult the ID's of the element degrees of freedom
    * @param rResult The vector containing the equation id
    * @param rCurrentProcessInfo The current process info instance
    */
    void EquationIdVector(
        EquationIdVectorType& rResult,
        const ProcessInfo& rCurrentProcessInfo
    ) const override;

    /**
    * @brief Sets on rConditionDofList the degrees of freedom of the considered element geometry
    * @param rElementalDofList The vector containing the dof of the element
    * @param rCurrentProcessInfo The current process info instance
    */
    void GetDofList(
        DofsVectorType& rElementalDofList,
        const ProcessInfo& rCurrentProcessInfo
    ) const override;

    /**
     * @brief Get the solution coefficient at the previous time step in the two-dimensional case.
     * 
     * @param rValues solution coefficients at the previous time step
     */
    void GetSolutionCoefficientVector(
        Vector& rValues) const;

    ///@}
    ///@name Check
    ///@{

    /// Performs check if Penalty factor is provided.
    int Check(const ProcessInfo& rCurrentProcessInfo) const override;

    ///@}
    ///@name Input and output
    ///@{

    /// Turn back information as a string.
    std::string Info() const override
    {
        std::stringstream buffer;
        buffer << "\"SbmLoadSolidCondition\" #" << Id();
        return buffer.str();
    }

    /// Print information about this object.
    void PrintInfo(std::ostream& rOStream) const override
    {
        rOStream << "\"SbmLoadSolidCondition\" #" << Id();
    }

    /// Print object's data.
    void PrintData(std::ostream& rOStream) const override
    {
        pGetGeometry()->PrintData(rOStream);
    }

    ///@}

protected:


/**
 * Internal variables used in the constitutive calculations
 */
struct ConstitutiveVariables
{
    ConstitutiveLaw::StrainVectorType StrainVector;
    ConstitutiveLaw::StressVectorType StressVector;
    ConstitutiveLaw::VoigtSizeMatrixType D;

    /**
     * The default constructor
     * @param StrainSize The size of the strain vector in Voigt notation
     */
    ConstitutiveVariables(const SizeType StrainSize)
    {
        if (StrainVector.size() != StrainSize)
            StrainVector.resize(StrainSize);

        if (StressVector.size() != StrainSize)
            StressVector.resize(StrainSize);

        if (D.size1() != StrainSize || D.size2() != StrainSize)
            D.resize(StrainSize, StrainSize);

        noalias(StrainVector) = ZeroVector(StrainSize);
        noalias(StressVector) = ZeroVector(StrainSize);
        noalias(D)            = ZeroMatrix(StrainSize, StrainSize);
    }
};

///@name Protected static Member Variables
///@{
void InitializeMaterial();

void FinalizeSolutionStep(const ProcessInfo& rCurrentProcessInfo) override;

void InitializeSolutionStep(const ProcessInfo& rCurrentProcessInfo) override;

//@}
/**
 * @brief 
 * 
 */
void InitializeMemberVariables();

/**
 * @brief 
 * 
 */
void InitializeSbmMemberVariables();

/**
 * @brief Calculate the B matrix for the element in the two-dimensional case.
 * 
 * @param rB B matrix to be calculated
 * @param r_DN_DX The shape function derivatives in the global coordinate system
 */
void CalculateB(
    Matrix& rB,
    Matrix& r_DN_DX) const;

/**
 * @brief Calculate the traction vector for the condition
 *
 * @param rStressVector
 * @param rNormal
 * @param rTraction
 */
void CalculateTraction(
    const Vector& rStressVector,
    const array_1d<double, 3>& rNormal,
    Vector& rTraction) const;

/**
 * @brief Compute the constitutive law response for the given strain vector.
 * 
 * @param matSize 
 * @param rStrain 
 * @param rValues 
 * @param rConstitutiVariables 
 */
void ApplyConstitutiveLaw(
        SizeType matSize, 
        Vector& rStrain, 
        ConstitutiveLaw::Parameters& rValues,
        ConstitutiveVariables& rConstitutiVariables,
        const bool IsProjectionPoint = false);

void UpdateMaterialResponseAtProjectionPoint(
    const ProcessInfo& rCurrentProcessInfo, const bool Finalize);

void InitializeMaterialResponseAtProjectionPoint(
    const ProcessInfo& rCurrentProcessInfo);


/**
 * @brief 
 * 
 * @param grad_H_sum 
 */
void ComputeGradientTaylorExpansionContribution(const Vector& rDistanceVector, Matrix& grad_H_sum);

/**
 * @brief compute the Taylor expansion for apply the Shifted Boundary Method in 2D
 * @param derivative 
 * @param dx 
 * @param k 
 * @param dy 
 * @param n_k 
 * @return double 
 */
double ComputeTaylorTerm(
    double derivative, 
    double dx, IndexType k, 
    double dy, IndexType n_k);

/**
 * @brief compute the Taylor expansion for apply the Shifted Boundary Method in 3D
 * @param derivative 
 * @param dx 
 * @param k 
 * @param dy 
 * @param n_k 
 * @return double 
 */
double ComputeTaylorTerm3D(
    double derivative, 
    double dx, IndexType k_x, 
    double dy, IndexType k_y, 
    double dz, IndexType k_z);

/**
 * @brief Calculate the initial Jacobian matrix for the condition.
 *
 * @param rGeometry
 * @param rJacobian
 */
void CalculateInitialJacobian(
    const GeometryType& rGeometry, Matrix& rJacobian) const
{
    GeometryType::JacobiansType J0;
    rGeometry.Jacobian(J0,this->GetIntegrationMethod());

    switch (mDim) {
        case 2:
        {
            rJacobian.resize(2,2);
            rJacobian(0,0) = J0[0](0,0);
            rJacobian(0,1) = J0[0](0,1);
            rJacobian(1,0) = J0[0](1,0);
            rJacobian(1,1) = J0[0](1,1);
            return;
        }
        case 3:
        {
            rJacobian.resize(3,3);
            rJacobian(0,0) = J0[0](0,0);
            rJacobian(0,1) = J0[0](0,1);
            rJacobian(0,2) = J0[0](0,2);
            rJacobian(1,0) = J0[0](1,0);
            rJacobian(1,1) = J0[0](1,1);
            rJacobian(1,2) = J0[0](1,2);
            rJacobian(2,0) = J0[0](2,0);
            rJacobian(2,1) = J0[0](2,1);
            rJacobian(2,2) = J0[0](2,2);
            return;
        }
        default:
            KRATOS_ERROR << "Dimension not supported: " << mDim << std::endl;
    }
}

///@name Protected member Variables
///@{
    ConstitutiveLaw::Pointer mpConstitutiveLaw; /// The pointer containing the constitutive laws
    ConstitutiveLaw::Pointer mpConstitutiveLawAtProjectionPoint; /// Independent history driven by the extended strain.
    // sbm variables
    array_1d<double, 3> mNormalParameterSpace;
    array_1d<double, 3> mNormalPhysicalSpace;
    array_1d<double, 3> mTrueNormal;
    double mTrueDotSurrogateNormal;
    Vector mDistanceVector;
    unsigned int mDim;
    IndexType mBasisFunctionsOrder;
    NodeType* mpProjectionNode;



///@}

private:
    ///@name Serialization
    ///@{

    friend class Serializer;

    virtual void save(Serializer& rSerializer) const override
    {
        KRATOS_SERIALIZE_SAVE_BASE_CLASS(rSerializer, Condition);
    }

    virtual void load(Serializer& rSerializer) override
    {
        KRATOS_SERIALIZE_LOAD_BASE_CLASS(rSerializer, Condition);
    }

    ///@}

}; // Class SupportPenaltyLaplacianCondition

}  // namespace Kratos.
