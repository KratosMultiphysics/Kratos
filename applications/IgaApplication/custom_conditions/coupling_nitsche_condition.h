//    |  /           |
//    ' /   __| _` | __|  _ \   __|
//    . \  |   (   | |   (   |\__ `
//   _|\_\_|  \__,_|\__|\___/ ____/
//                   Multi-Physics
//
//  License:         BSD License
//                   Kratos default license: kratos/license.txt
//
//  Main authors:    Ricky Aristio
//                   

#if !defined(KRATOS_COUPLING_NITSCHE_CONDITION_H_INCLUDED )
#define  KRATOS_COUPLING_NITSCHE_CONDITION_H_INCLUDED

// System includes
#include "includes/define.h"
#include "includes/condition.h"
#include "includes/constitutive_law.h"

// External includes

// Project includes
#include "iga_application_variables.h"
#include "custom_utilities/iga_flags.h"

#include "geometries/coupling_geometry.h"

namespace Kratos
{

/// Nitsche factor based coupling condition.
/** This condition can be used to apply continuity between different
*   discretizations with the nitsche approach.
*

*/
class CouplingNitscheCondition
    : public Condition
{
protected:

    /// Internal variables used for metric transformation
    struct KinematicVariables
    {
        // covariant metric
        array_1d<double, 3> a_ab_covariant;
        array_1d<double, 3> b_ab_covariant;

        //base vector 1
        array_1d<double, 3> a1;
        //base vector 2
        array_1d<double, 3> a2;
        //base vector 3 normalized
        array_1d<double, 3> a3;
        //not-normalized base vector 3
        array_1d<double, 3> a3_tilde;
    
        //differential area
        double dA;

        //the tangent to the surface vector 
        array_1d<double, 3> t;
        //the normal to the surface boundary vector
        array_1d<double, 3> n;
        //the normal to the surface boundary vector in contravariant basis
        array_1d<double, 2> n_covariant; //n_alpha
        array_1d<double, 2> t_covariant; //t_alpha
        array_1d<double, 2> t_contravariant; //t^alpha

        /**
        * The default constructor
        * @param Dimension: The size of working space dimension
        */
        KinematicVariables(SizeType Dimension)
        {
            noalias(a_ab_covariant) = ZeroVector(Dimension);
            noalias(b_ab_covariant) = ZeroVector(Dimension);

            noalias(a1) = ZeroVector(Dimension);
            noalias(a2) = ZeroVector(Dimension);
            noalias(a3) = ZeroVector(Dimension);

            noalias(a3_tilde) = ZeroVector(Dimension);

            noalias(n) = ZeroVector(Dimension);
            noalias(n_covariant) = ZeroVector(2);
            noalias(t) = ZeroVector(Dimension);

            dA = 1.0;
        }
    };

    /**
    * Internal variables used in the constitutive equations
    */
    struct ConstitutiveVariables
    {
        Vector StrainVector;
        Vector StressVector;
        Matrix ConstitutiveMatrix;

        /**
        * @param StrainSize: The size of the strain vector in Voigt notation
        */
        ConstitutiveVariables(SizeType StrainSize)
        {
            StrainVector = ZeroVector(StrainSize);
            StressVector = ZeroVector(StrainSize);
            ConstitutiveMatrix = ZeroMatrix(StrainSize, StrainSize);
        }
    };
    
public:
    ///@name Type Definitions
    ///@{

    /// Counted pointer of CouplingNitscheCondition
    KRATOS_CLASS_POINTER_DEFINITION(CouplingNitscheCondition);

    /// Size types
    typedef std::size_t SizeType;
    typedef std::size_t IndexType;

    ///@}
    ///@name Life Cycle
    ///@{

    /// Constructor with Id and geometry
    CouplingNitscheCondition(
        IndexType NewId,
        GeometryType::Pointer pGeometry)
        : Condition(NewId, pGeometry)
    {};

    /// Constructor with Id, geometry and property
    CouplingNitscheCondition(
        IndexType NewId,
        GeometryType::Pointer pGeometry,
        PropertiesType::Pointer pProperties)
        : Condition(NewId, pGeometry, pProperties)
    {};

    /// Default constructor
    CouplingNitscheCondition()
        : Condition()
    {};

    /// Destructor.
    virtual ~CouplingNitscheCondition() = default;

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
        return Kratos::make_intrusive<CouplingNitscheCondition>(
            NewId, pGeom, pProperties);
    };

    /// Create with Id, pointer to geometry and pointer to property
    Condition::Pointer Create(
        IndexType NewId,
        NodesArrayType const& ThisNodes,
        PropertiesType::Pointer pProperties
    ) const override
    {
        return Kratos::make_intrusive< CouplingNitscheCondition >(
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
        const ProcessInfo& rCurrentProcessInfo) override
    {
        MatrixType left_hand_side_matrix = Matrix(0, 0);

        CalculateAll(left_hand_side_matrix, rRightHandSideVector,
            rCurrentProcessInfo, false, true);
    }

    /**
    * @brief This is called during the assembling process in order
    *        to calculate the condition left hand side matrix
    * @param rLeftHandSideMatrix the condition left hand side matrix
    * @param rCurrentProcessInfo the current process info
    */
    void CalculateLeftHandSide(
        MatrixType& rLeftHandSideMatrix,
        const ProcessInfo& rCurrentProcessInfo) override
    {
        VectorType right_hand_side_vector = Vector(0);

        CalculateAll(rLeftHandSideMatrix, right_hand_side_vector,
            rCurrentProcessInfo, true, false);
    }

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
        const ProcessInfo& rCurrentProcessInfo) override
    {
        if (rCurrentProcessInfo[BUILD_LEVEL] == 2)
        {
            CalculateNitscheStabilizationMatrix(rLeftHandSideMatrix, rRightHandSideVector,
                rCurrentProcessInfo);
        }
        else if (rCurrentProcessInfo[BUILD_LEVEL] == 3)
        {
            CalculateNitscheStabilizationRotationMatrix(rLeftHandSideMatrix, rRightHandSideVector,
                rCurrentProcessInfo);
        }
        else
        {
            CalculateAll(rLeftHandSideMatrix, rRightHandSideVector,
                rCurrentProcessInfo, true, true);
        }
    }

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
    * @brief Sets on rElementalDofList the degrees of freedom of the considered element geometry
    * @param rElementalDofList The vector containing the dof of the element
    * @param rCurrentProcessInfo The current process info instance
    */
    void GetDofList(
        DofsVectorType& rElementalDofList,
        const ProcessInfo& rCurrentProcessInfo
    ) const override;

    /**
    * @brief Calculate a double Variable on the Element Constitutive Law
    * @param rVariable The variable we want to get
    * @param rValues The values obtained int the integration points
    * @param rCurrentProcessInfo the current process info instance
    */
    void CalculateOnIntegrationPoints(
        const Variable<double>& rVariable,
        std::vector<double>& rOutput,
        const ProcessInfo& rCurrentProcessInfo
    ) override;

    /// Calculates left (K) and right (u) hand sides
    void CalculateAll(
        MatrixType& rLeftHandSideMatrix,
        VectorType& rRightHandSideVector,
        const ProcessInfo& rCurrentProcessInfo,
        const bool CalculateStiffnessMatrixFlag,
        const bool CalculateResidualVectorFlag
    );

    void CalculateNitscheStabilizationMatrix(
        MatrixType& rLeftHandSideMatrix,
        VectorType& rRightHandSideVector,
        const ProcessInfo& rCurrentProcessInfo
    );

    void CalculateNitscheStabilizationRotationMatrix(
        MatrixType& rLeftHandSideMatrix,
        VectorType& rRightHandSideVector,
        const ProcessInfo& rCurrentProcessInfo
    );

    void DeterminantOfJacobianInitial(
        const GeometryType& rGeometry,
        Vector& rDeterminantOfJacobian);

    /// DOFs of this condition (master, slave) without those of the corner neighbour
    void GetOwnDofList(DofsVectorType& rElementalDofList) const;
    void GetOwnEquationIdVector(EquationIdVectorType& rResult) const;

    ///@}
    ///@name Base Class Operations
    ///@{

    void GetValuesVector(
        Vector& rValues,
        int Step = 0) const override;

    enum class ConfigurationType {
      Current,
      Reference
    };

    enum class PatchType {
      Master,
      Slave
    };

    ///@}
    ///@name Input and output
    ///@{

    /// Turn back information as a string.
    std::string Info() const override
    {
        std::stringstream buffer;
        buffer << "\"CouplingNitscheCondition\" #" << Id();
        return buffer.str();
    }

    /// Print information about this object.
    void PrintInfo(std::ostream& rOStream) const override
    {
        rOStream << "\"CouplingNitscheCondition\" #" << Id();
    }

    /// Print object's data.
    void PrintData(std::ostream& rOStream) const override {
        pGetGeometry()->PrintData(rOStream);
    }

    /// Twisting moment M_nt of patch rPatch and its variations along the direction pLocalTangent
    /// (nullptr: along the interface), for the corner terms
    void CalculatePatchTwistingMoment(
        IndexType IntegrationPointIndex,
        double& rMnt,
        Vector& rFirstVariationMnt,
        Matrix& rSecondVariationMnt,
        const ProcessInfo& rCurrentProcessInfo,
        const PatchType& rPatch,
        const array_1d<double, 3>* pLocalTangent);

    ///@}

private:

    ///@name Member Variables
    ///@{

    // Components of the metric coefficient tensor on the contravariant basis
    std::vector<array_1d<double, 3>> m_A_ab_covariant_vector_master;
    std::vector<array_1d<double, 3>> m_A_ab_covariant_vector_slave;
    // Components of the curvature coefficient tensor on the contravariant basis
    std::vector<array_1d<double, 3>> m_B_ab_covariant_vector_master;
    std::vector<array_1d<double, 3>> m_B_ab_covariant_vector_slave;

    // Determinant of the geometrical Jacobian.
    Vector m_dA_vector_master;
    Vector m_dA_vector_slave;

    /* Transformation the strain tensor from the curvilinear system
    *  to the local cartesian in voigt notation including a 2 in the
    *  shear part. */
    std::vector<Matrix> m_T_vector_master;
    std::vector<Matrix> m_T_vector_slave;

    /* Transformation the stress tensor from the local cartesian 
    *  to the curvilinear system in voigt notation. */
    std::vector<Matrix> m_T_hat_vector_master;
    std::vector<Matrix> m_T_hat_vector_slave;

    std::vector<array_1d< array_1d<double, 3>,2>> m_reference_contravariant_base_master;
    std::vector<array_1d< array_1d<double, 3>,2>> m_reference_contravariant_base_slave;

    // The normal to the boundary vector
    std::vector<array_1d<double, 2>> m_n_covariant_vector_master;
    std::vector<array_1d<double, 2>> m_n_covariant_vector_slave;

    std::vector<array_1d<double, 2>> m_t_covariant_vector_master;
    std::vector<array_1d<double, 2>> m_t_covariant_vector_slave;

    std::vector<array_1d<double, 2>> m_t_contravariant_vector_master;
    std::vector<array_1d<double, 2>> m_t_contravariant_vector_slave;

    void CalculateKinematics(
        IndexType IntegrationPointIndex,
        KinematicVariables& rKinematicVariables,
        const Matrix& rShapeFunctionGradientValues, const ConfigurationType& rConfiguration, const PatchType& rPatch);

    /// +1 if the interface point of patch part k is the END of its parent curve, else -1
    double CornerOrientationSign(const IndexType GeometryPart) const;

    // Computes transformation
    void CalculateTransformation(
        const KinematicVariables& rKinematicVariables,
        Matrix& rT, Matrix& rT_hat, array_1d<array_1d<double, 3>,2>& rReferenceContraVariantBase); 

    // Computes derivative transformation
    void CalculateVariationTransformation(
        IndexType IntegrationPointIndex,
        const KinematicVariables& rKinematicVariables,
        array_1d<Matrix, 2>& rT, array_1d<Matrix, 2>& rT_hat, 
        const PatchType& rPatch); 

    void CalculateFirstVariationT1(
        IndexType IntegrationPointIndex,
        Matrix& rFirstVariationT1,
        const array_1d<double, 3> rT1,
        const KinematicVariables& rKinematicVariables,
        const PatchType& rPatch);

    void CalculateSecondVariationT1(
        IndexType IntegrationPointIndex,
        std::vector<std::vector<array_1d<double, 3> > >& rSecondVariationT1,
        const Matrix& rFirstVariationT1,
        const array_1d<double, 3> rT1,  
        const KinematicVariables& rKinematicVariables,  
        const PatchType& rPatch);

    /// Conjugate pair of the moment consistency term: M_ref = M^{ab} n_a n_b and theta_r = -a3 . (du/dn)_r
    void CalculateConjugateMomentRotation(
        IndexType IntegrationPointIndex,
        double& rMomentRef,
        Vector& rFirstVariationMomentRef,
        Matrix& rSecondVariationMomentRef,
        Vector& rThetaVariation,
        Matrix& rThetaSecondVariation,
        const KinematicVariables& rActualKinematic,
        ConstitutiveVariables& rThisConstitutiveVariablesCurvature,
        const PatchType& rPatch);

    /// Normal bending moment M_nn = (M^{ab} n_b a_a) . T1 of one patch and its variations
    void CalculateMomentT2WithVariations(
        IndexType IntegrationPointIndex,
        double& rMomentT2,
        Vector& rFirstVariationMomentT2,
        Matrix& rSecondVariationMomentT2,
        const KinematicVariables& rActualKinematic,
        ConstitutiveVariables& rThisConstitutiveVariablesCurvature,
        const PatchType& rPatch);

    /// Moment terms with M_nn and omega_T2, for comparison (environment variables, see CalculateAll)
    void AddMomentTermsMnn(
        MatrixType& rLeftHandSideMatrix,
        VectorType& rRightHandSideVector,
        const IndexType point_number,
        const KinematicVariables& kinematic_variables_master,
        const KinematicVariables& kinematic_variables_slave,
        ConstitutiveVariables& constitutive_variables_curvature_master,
        ConstitutiveVariables& constitutive_variables_curvature_slave,
        const double integration_weight,
        const double determinant_jacobian,
        const double stabilization_rotation_parameter,
        const bool CalculateStiffnessMatrixFlag,
        const bool CalculateResidualVectorFlag);

    // Calculate Derivatives Tangent and Normal Vector
    void CalculateDerivativesTangentNormal(
        IndexType IntegrationPointIndex,
        array_1d<double, 2>& rDerivativeTangent,
        array_1d<double, 2>& rDerivativeNormal,
        const KinematicVariables& rReferenceKinematic,
        const PatchType& rPatch);

    // Traction-related functions
    void CalculateTraction(
        IndexType IntegrationPointIndex,
        array_1d<double, 3>& rTraction,
        double& rTraction2,
        array_1d<double, 2> rShear,
        const double TwistingMomentGradient,
        array_1d<double, 4>& rMixedCurvature,
        const KinematicVariables& rActualKinematic,
        ConstitutiveVariables& rThisConstitutiveVariablesMembrane,
        ConstitutiveVariables& rThisConstitutiveVariablesCurvature,
        const PatchType& rPatch);

    void CalculateFirstVariationStressCovariant(
        IndexType IntegrationPointIndex,
        Matrix& rFirstVariationStressCovariant,
        const KinematicVariables& rActualKinematic,
        ConstitutiveVariables& rThisConstitutiveVariablesMembrane, 
        const PatchType& rPatch);
    
    void CalculateFirstVariationTraction(
        IndexType IntegrationPointIndex,
        Matrix& rFirstVariationTraction,
        Vector& rFirstVariationTraction2,
        const double Traction2,
        Matrix& rFirstVariationStressCovariant,
        std::vector<array_1d<double, 2>>& rFirstVariationShear,
        const Vector& rFirstVariationTwistingMomentGradient,
        const array_1d<double, 4>& rMixedCurvature,
        const std::vector<array_1d<double, 4>>& rFirstVariationMixedCurvature,
        const KinematicVariables& rActualKinematic,
        ConstitutiveVariables& rThisConstitutiveVariablesMembrane,
        ConstitutiveVariables& rThisConstitutiveVariablesCurvature,
        const PatchType& rPatch);

    void CalculateSecondVariationTractionProduct(
        IndexType IntegrationPointIndex,
        Matrix& rPi,
        const KinematicVariables& rActualKinematic,
        ConstitutiveVariables& rThisConstitutiveVariablesMembrane,
        const PatchType& rPatch);

    void CalculateSecondVariationTraction(
        IndexType IntegrationPointIndex,
        Matrix& rSecondVariationTraction,
        const double Traction2,
        const Vector& rFirstVariationTraction2,
        std::vector<std::vector<array_1d<double, 2>>>& rSecondVariationShear,
        const Matrix& rSecondVariationTwistingMomentGradient,
        const array_1d<double, 4>& rMixedCurvature,
        const std::vector<array_1d<double, 4>>& rFirstVariationMixedCurvature,
        const std::vector<std::vector<array_1d<double, 4>>>& rSecondVariationMixedCurvature,
        const KinematicVariables& rActualKinematic,
        Matrix& rFirstVariationStressCovariant,
        ConstitutiveVariables& rThisConstitutiveVariablesCurvature,
        array_1d<double, 3>& rDisplacementMaster,
        array_1d<double, 3>& rDisplacementSlave,
        array_1d<double, 3>& rSecondVariationTractionProduct,
        array_1d<double, 3>& rSecondVariationTractionProductMasterSlave,
        const PatchType& rPatch);

    void CalculateSecondVariationMomentCovariant(
        IndexType IntegrationPointIndex,
        std::vector<std::vector<array_1d<double, 3>>>& rSecondVariationMomentCovariant,
        const KinematicVariables& rActualKinematic,
        ConstitutiveVariables& rThisConstitutiveVariablesCurvature,
        const PatchType& rPatch);

    // Shear-related functions
    void CalculateVariationShearPK2(
        IndexType IntegrationPointIndex,
        array_1d<double, 2>& rShear,
        std::vector<array_1d<double, 2>>& rFirstVariationShear,
        std::vector<std::vector<array_1d<double, 2>>>& rSecondVariationShear,
        double& rTwistingMomentGradient,
        Vector& rFirstVariationTwistingMomentGradient,
        Matrix& rSecondVariationTwistingMomentGradient,
        const KinematicVariables& rReferenceKinematic,
        const KinematicVariables& rActualKinematic,
        ConstitutiveVariables& rThisConstitutiveVariablesCurvature,
        const PatchType& rPatch);
    
    void CalculateVariationDerivativeCurvature(
        IndexType IntegrationPointIndex,
        array_1d<array_1d<double, 3>, 2>& rDerivativeCurvatureCurvilinear,
        array_1d<std::vector<array_1d<double, 3>>, 2>& rFirstVariationDerivativeCurvatureCurvilinear,
        array_1d<std::vector<std::vector<array_1d<double, 3>>>, 2>& rSecondVariationDerivativeCurvatureCurvilinear,
        const KinematicVariables& rReferenceKinematic,
        const KinematicVariables& rActualKinematic,
        ConstitutiveVariables& rThisConstitutiveVariablesCurvature, 
        const PatchType& rPatch);

    void CalculateVariationDerivativeMoment(
        IndexType IntegrationPointIndex,
        array_1d<array_1d<double, 3>,2>& rDerivativeMoment,
        array_1d<std::vector<array_1d<double, 3>>,2>& rFirstVariationDerivativeMoment,
        array_1d<std::vector<std::vector<array_1d<double, 3>>>,2>& rSecondVariationDerivativeMoment,
        const array_1d<double, 3>& rMomentCartesian,
        const std::vector<array_1d<double, 3>>& rFirstVariationMomentCartesian,
        const std::vector<std::vector<array_1d<double, 3>>>& rSecondVariationMomentCartesian,
        const KinematicVariables& rReferenceKinematic,
        const KinematicVariables& rActualKinematic,
        ConstitutiveVariables& rThisConstitutiveVariablesCurvature, 
        const PatchType& rPatch);

    void CalculateVariationCurvature(
        IndexType IntegrationPointIndex,
        array_1d<double, 3>& rCurvatureCurvilinear,
        std::vector<array_1d<double, 3>>& rFirstVariationCurvatureCurvilinear,
        std::vector<std::vector<array_1d<double, 3>>>& rSecondVariationCurvatureCurvilinear,
        const KinematicVariables& rActualKinematic,
        ConstitutiveVariables& rThisConstitutiveVariablesCurvature, 
        const PatchType& rPatch);

    void CalculateVariationMixedCurvature(
        IndexType IntegrationPointIndex,
        array_1d<double, 4>& rMixedCurvature,
        std::vector<array_1d<double, 4>>& rFirstVariationMixedCurvature,
        std::vector<std::vector<array_1d<double, 4>>>& rSecondVariationMixedCurvature,
        const KinematicVariables& rActualKinematic,
        ConstitutiveVariables& rThisConstitutiveVariablesCurvature, 
        const PatchType& rPatch);

    void CalculateVariationMoment(
        IndexType IntegrationPointIndex,
        array_1d<double, 3>& rMomentCurvilinear,
        array_1d<double, 3>& rMomentCartesian,
        std::vector<array_1d<double, 3>>& rFirstVariationMomentCurvilinear,
        std::vector<array_1d<double, 3>>& rFirstVariationMomentCartesian,
        std::vector<std::vector<array_1d<double, 3>>>& rSecondVariationMomentCurvilinear,
        std::vector<std::vector<array_1d<double, 3>>>& rSecondVariationMomentCartesian,
        const KinematicVariables& rActualKinematic,
        ConstitutiveVariables& rThisConstitutiveVariablesCurvature, 
        const PatchType& rPatch);

    // Moment-related functions
    void CalculateMoment(
        IndexType IntegrationPointIndex,
        array_1d<double, 3>& rMoment,
        const KinematicVariables& rActualKinematic,
        ConstitutiveVariables& rThisConstitutiveVariablesCurvature, 
        const PatchType& rPatch);

    void CalculateFirstVariationMomentCovariant(
        IndexType IntegrationPointIndex,
        Matrix& rFirstVariationMomentCovariant,
        const KinematicVariables& rActualKinematic,
        ConstitutiveVariables& rThisConstitutiveVariablesCurvature, 
        const PatchType& rPatch);

    void CalculateFirstVariationMomentT2(
        IndexType IntegrationPointIndex,
        Vector& rFirstVariationMomentT2,
        const Matrix& rFirstVariationMomentCovariant,
        const Matrix& rFirstVariationT2,
        const array_1d<double, 3>& rT2,
        const KinematicVariables& rActualKinematic,
        ConstitutiveVariables& rThisConstitutiveVariablesCurvature, 
        const PatchType& rPatch);

    void CalculateSecondVariationMomentProduct(
        IndexType IntegrationPointIndex,
        Matrix& rPi,
        const KinematicVariables& rActualKinematic,
        ConstitutiveVariables& rThisConstitutiveVariablesCurvature,
        const PatchType& rPatch);

    void CalculateSecondVariationMomentT2(
        IndexType IntegrationPointIndex,
        Matrix& rSecondVariationMoment,
        const KinematicVariables& rActualKinematic,
        Matrix& rFirstVariationMomentCovariant, 
        const Matrix& rFirstVariationT2,
        array_1d<double, 3>& T2Master,
        array_1d<double, 3>& T2Slave,
        array_1d<double, 3>& rSecondVariationMomentProduct,
        array_1d<double, 3>& rSecondVariationMomentProductMasterSlave,
        const PatchType& rPatch);
    
    void CalculateAdditionalSecondVariationMomentT2(
        IndexType IntegrationPointIndex,
        Matrix& rSecondVariationMoment,
        const KinematicVariables& rActualKinematic,
        Matrix& rFirstVariationMomentCovariant, 
        const Matrix& rFirstVariationT2,
        const std::vector<std::vector<array_1d<double, 3> > >& rSecondVariationT2,
        array_1d<double, 3>& T2Master,
        array_1d<double, 3>& T2Slave,
        array_1d<double, 3>& rSecondVariationMomentProduct,
        array_1d<double, 3>& rSecondVariationMomentProductMasterSlave,
        ConstitutiveVariables& rThisConstitutiveVariablesCurvature,
        const PatchType& rPatch);
    
    /**
    * This functions updates the constitutive variables
    * @param rActualMetric: The actual metric
    * @param rThisConstitutiveVariables: The constitutive variables to be calculated
    * @param rValues: The CL parameters
    * @param ThisStressMeasure: The stress measure considered
    */
    void CalculateConstitutiveVariables(
        IndexType IntegrationPointIndex,
        KinematicVariables& rActualMetric,
        ConstitutiveVariables& rThisConstitutiveVariablesMembrane,
        ConstitutiveVariables& rThisConstitutiveVariablesCurvature,
        ConstitutiveLaw::Parameters& rValues,
        const ConstitutiveLaw::StressMeasure ThisStressMeasure,
        const PatchType& rPatch
    );

    /**
    * This functions calculates the matrix for prestress transformation
    * @param rActualKinematic: The actual metric
    * @param rPrestresstransVariables: 
    */
    void CalculateTransformationPrestress(
        Matrix& rTransformationPrestress,
        const KinematicVariables& rActualKinematic
        );

    // Compute rotational shape functions
    void CalculateRotationalShapeFunctions(
        IndexType IntegrationPointIndex,
        Vector& phi_r,
        Matrix& phi_rs,
        array_1d<double, 2>& diff_phi);

    // Compute rotation
    void CalculateRotation(
        IndexType IntegrationPointIndex,
        const Matrix &rShapeFunctionGradientValues,
        Vector &phi_r,
        Matrix &phi_rs,
        array_1d<double, 2> &phi,
        array_1d<double, 3> &trim_tangent,
        const Vector &local_tangent,
        const bool master);

    ///@}
    ///@name Geometrical Functions
    ///@{

    void CalculateHessian(
        Matrix& Hessian,
        const Matrix& rDDN_DDe,
        const ConfigurationType& rConfiguration,
        const PatchType& rPatch) const;

    ///@}
    ///@name Serialization
    ///@{

    friend class Serializer;

    virtual void save(Serializer& rSerializer) const override
    {
        KRATOS_SERIALIZE_SAVE_BASE_CLASS(rSerializer, Condition);
        rSerializer.save("A_ab_covariant_vector_master", m_A_ab_covariant_vector_master);
        rSerializer.save("A_ab_covariant_vector_slave", m_A_ab_covariant_vector_slave);
        rSerializer.save("B_ab_covariant_vector_master", m_B_ab_covariant_vector_master);
        rSerializer.save("B_ab_covariant_vector_slave", m_B_ab_covariant_vector_slave);
        rSerializer.save("dA_vector_master", m_dA_vector_master);
        rSerializer.save("dA_vector_slave", m_dA_vector_slave);
        rSerializer.save("T_vector_master", m_T_vector_master);
        rSerializer.save("T_vector_slave", m_T_vector_slave);
        rSerializer.save("reference_contravariant_base_master", m_reference_contravariant_base_master);
        rSerializer.save("reference_contravariant_base_slave", m_reference_contravariant_base_slave);
    }

    virtual void load(Serializer& rSerializer) override
    {
        KRATOS_SERIALIZE_LOAD_BASE_CLASS(rSerializer, Condition);
        rSerializer.load("A_ab_covariant_vector_master", m_A_ab_covariant_vector_master);
        rSerializer.load("A_ab_covariant_vector_slave", m_A_ab_covariant_vector_slave);
        rSerializer.load("B_ab_covariant_vector_master", m_B_ab_covariant_vector_master);
        rSerializer.load("B_ab_covariant_vector_slave", m_B_ab_covariant_vector_slave);
        rSerializer.load("dA_vector_master", m_dA_vector_master);
        rSerializer.load("dA_vector_slave", m_dA_vector_slave);
        rSerializer.load("T_vector_master", m_T_vector_master);
        rSerializer.load("T_vector_slave", m_T_vector_slave);
        rSerializer.load("reference_contravariant_base_master", m_reference_contravariant_base_master);
        rSerializer.load("reference_contravariant_base_slave", m_reference_contravariant_base_slave);
    }

    ///@}

}; // Class CouplingNitscheCondition

}  // namespace Kratos.

#endif // KRATOS_COUPLING_NITSCHE_CONDITION_H_INCLUDED  defined 



