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

#if !defined(KRATOS_SUPPORT_NITSCHE_CONDITION_H_INCLUDED )
#define  KRATOS_SUPPORT_NITSCHE_CONDITION_H_INCLUDED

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

/// Nitsche-type based support condition.

    class SupportNitscheCondition
        : public Condition
    {
    protected:

        /// Base vectors, metric and boundary vectors
        struct KinematicVariables
        {
            array_1d<double, 3> a_ab_covariant;
            array_1d<double, 3> b_ab_covariant;

            array_1d<double, 3> a1;
            array_1d<double, 3> a2;
            // unit normal
            array_1d<double, 3> a3;
            // a1 x a2
            array_1d<double, 3> a3_tilde;
        
            double dA;

            // tangent and conormal of the boundary, components n_a, t_a and t^a
            array_1d<double, 3> t;
            array_1d<double, 3> n;
            array_1d<double, 2> n_covariant;
            array_1d<double, 2> t_covariant;
            array_1d<double, 2> t_contravariant;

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

        /// Variables of the constitutive law (Voigt notation)
        struct ConstitutiveVariables
        {
            Vector StrainVector;
            Vector StressVector;
            Matrix ConstitutiveMatrix;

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

        /// Counted pointer of SupportNitscheCondition
        KRATOS_CLASS_POINTER_DEFINITION(SupportNitscheCondition);

        /// Size types
        typedef std::size_t SizeType;
        typedef std::size_t IndexType;

        ///@}
        ///@name Life Cycle
        ///@{

        /// Constructor with Id and geometry
        SupportNitscheCondition(
            IndexType NewId,
            GeometryType::Pointer pGeometry)
            : Condition(NewId, pGeometry)
        {};

        /// Constructor with Id, geometry and property
        SupportNitscheCondition(
            IndexType NewId,
            GeometryType::Pointer pGeometry,
            PropertiesType::Pointer pProperties)
            : Condition(NewId, pGeometry, pProperties)
        {};

        /// Default constructor
        SupportNitscheCondition()
            : Condition()
        {};

        /// Destructor.
        virtual ~SupportNitscheCondition() = default;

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
            return Kratos::make_intrusive<SupportNitscheCondition>(
                NewId, pGeom, pProperties);
        };

        /// Create with Id, pointer to geometry and pointer to property
        Condition::Pointer Create(
            IndexType NewId,
            NodesArrayType const& ThisNodes,
            PropertiesType::Pointer pProperties
        ) const override
        {
            return Kratos::make_intrusive< SupportNitscheCondition >(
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
            else if (rCurrentProcessInfo[BUILD_LEVEL] == 4)
            {
                CalculateNitscheStabilizationMatrixT3(rLeftHandSideMatrix, rRightHandSideVector,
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

        // Stabilization matrix of the out-of-plane flux T^3 (BUILD_LEVEL 4)
        void CalculateNitscheStabilizationMatrixT3(
            MatrixType& rLeftHandSideMatrix,
            VectorType& rRightHandSideVector,
            const ProcessInfo& rCurrentProcessInfo
        );

        // Hessians of |T_hat|^2 (in-plane flux, BUILD_LEVEL 2) and (T^3)^2 (out-of-plane flux, BUILD_LEVEL 4)
        void CalculateNitscheStabilizationMatrixSplit(
            MatrixType& rQTHat,
            MatrixType& rQT3,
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

        /**
        * @brief Twisting moment M_nt and its first and second variations at one integration point,
        *        also called on a neighbour condition for the corner force.
        * @param pLocalTangent tangent of the adjacent free edge, if M_nt is needed in its direction
        */
        void CalculateOwnTwistingMoment(
            IndexType IntegrationPointIndex,
            double& rMnt,
            Vector& rFirstVariationMnt,
            Matrix& rSecondVariationMnt,
            const ProcessInfo& rCurrentProcessInfo,
            const array_1d<double, 3>* pLocalTangent = nullptr);

        /// +1 if this zero-weight corner condition sits at the END of its parent curve, else -1
        double CornerOrientationSign() const;

        /// Component-wise condition (e.g. symmetry edge): if DIRECTION e is set, only e . (u - u_hat) is imposed.
        /// Returns true and P = e e^T / |e|^2, else false.
        bool GetDisplacementProjection(Matrix& rP) const;

        /// Ersatz force at one integration point (for the C++ tests)
        void CalculateOwnTraction(
            IndexType IntegrationPointIndex,
            array_1d<double, 3>& rTraction,
            const ProcessInfo& rCurrentProcessInfo);

        /// Normal bending moment M_nn and its variations at one integration point (for the C++ tests)
        void CalculateOwnMomentT2WithVariations(
            IndexType IntegrationPointIndex,
            double& rMomentT2,
            Vector& rFirstVariationMomentT2,
            Matrix& rSecondVariationMomentT2,
            const ProcessInfo& rCurrentProcessInfo);

        /// Unit conormal T1 and its variations at one integration point (for the C++ tests)
        void CalculateOwnT1WithVariations(
            IndexType IntegrationPointIndex,
            array_1d<double, 3>& rT1,
            Matrix& rFirstVariationT1,
            std::vector<std::vector<array_1d<double, 3>>>& rSecondVariationT1);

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

        ///@}
        ///@name Input and output
        ///@{

        /// Turn back information as a string.
        std::string Info() const override
        {
            std::stringstream buffer;
            buffer << "\"SupportNitscheCondition\" #" << Id();
            return buffer.str();
        }

        /// Print information about this object.
        void PrintInfo(std::ostream& rOStream) const override
        {
            rOStream << "\"SupportNitscheCondition\" #" << Id();
        }

        /// Print object's data.
        void PrintData(std::ostream& rOStream) const override {
            pGetGeometry()->PrintData(rOStream);
        }

        ///@}

    private:

        ///@name Member Variables
        ///@{

        // Metric and curvature of the reference configuration
        std::vector<array_1d<double, 3>> m_A_ab_covariant_vector;
        std::vector<array_1d<double, 3>> m_B_ab_covariant_vector;

        Vector m_dA_vector;

        // Strains from the curvilinear to the local cartesian basis (Voigt notation, factor 2 in the shear part)
        std::vector<Matrix> m_T_vector;

        // Stresses from the local cartesian to the curvilinear basis
        std::vector<Matrix> m_T_hat_vector;

        // Reference contravariant base vectors
        std::vector<array_1d< array_1d<double, 3>,2>> m_reference_contravariant_base;

        // Components n_a of the normal and t_a, t^a of the tangent
        std::vector<array_1d<double, 2>> m_n_covariant_vector;
        std::vector<array_1d<double, 2>> m_t_covariant_vector;
        std::vector<array_1d<double, 2>> m_t_contravariant_vector;

        /// DOFs of this condition only, without those of the neighbour at a corner
        void GetOwnDofList(DofsVectorType& rElementalDofList) const;
        void GetOwnEquationIdVector(EquationIdVectorType& rResult) const;

        void CalculateKinematics(
            IndexType IntegrationPointIndex,
            KinematicVariables& rKinematicVariables,
            const Matrix& rShapeFunctionGradientValues, const ConfigurationType& rConfiguration);

        // Reference kinematics at one integration point, stored in the member variables
        void CalculateReferenceQuantities(
            IndexType IntegrationPointIndex,
            KinematicVariables& rReferenceKinematic,
            const Matrix& rShapeFunctionGradientValues);

        // Transformation matrices T and T_hat
        void CalculateTransformation(
            const KinematicVariables& rKinematicVariables,
            Matrix& rT, Matrix& rT_hat, array_1d<array_1d<double, 3>,2>& rReferenceContraVariantBase);

        // Derivatives of T and T_hat with respect to theta^1 and theta^2
        void CalculateVariationTransformation(
            IndexType IntegrationPointIndex,
            const KinematicVariables& rKinematicVariables,
            array_1d<Matrix, 2>& rT, array_1d<Matrix, 2>& rT_hat);

        void CalculateFirstVariationT1(
            IndexType IntegrationPointIndex,
            Matrix& rFirstVariationT1,
            const array_1d<double, 3> rT1,
            const KinematicVariables& rKinematicVariables);

        void CalculateSecondVariationT1(
            IndexType IntegrationPointIndex,
            std::vector<std::vector<array_1d<double, 3> > >& rSecondVariationT1,
            const Matrix& rFirstVariationT1,
            const array_1d<double, 3> rT1,
            const KinematicVariables& rKinematicVariables);

        // Derivatives of t_a and n_a along the boundary
        void CalculateDerivativesTangentNormal(
            IndexType IntegrationPointIndex,
            array_1d<double, 2>& rDerivativeTangent,
            array_1d<double, 2>& rDerivativeNormal,
            const KinematicVariables& rReferenceKinematic);

        // Ersatz force: membrane part, bending correction, twisting part and T^3 a3
        void CalculateTraction(
            IndexType IntegrationPointIndex,
            array_1d<double, 3>& rTraction,
            double& rTraction2,
            array_1d<double, 2> rShear,
            const double TwistingMomentGradient,
            array_1d<double, 4>& rMixedCurvature,
            const KinematicVariables& rReferenceKinematic,
            const KinematicVariables& rActualKinematic,
            ConstitutiveVariables& rThisConstitutiveVariablesMembrane,
            ConstitutiveVariables& rThisConstitutiveVariablesCurvature);

        // First variation of the membrane stresses in covariant components
        void CalculateFirstVariationStressCovariant(
            IndexType IntegrationPointIndex,
            Matrix& rFirstVariationStressCovariant,
            const KinematicVariables& rReferenceKinematic,
            const KinematicVariables& rActualKinematic,
            ConstitutiveVariables& rThisConstitutiveVariablesMembrane);

        // First variation of the ersatz force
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
            const KinematicVariables& rReferenceKinematic,
            const KinematicVariables& rActualKinematic,
            ConstitutiveVariables& rThisConstitutiveVariablesMembrane,
            ConstitutiveVariables& rThisConstitutiveVariablesCurvature);

        // Second variation of the ersatz force, contracted with the gap: T_{,rs} . rGap.
        // IncludeOutOfPlane = false omits the part (T^3 a3),rs.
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
            const Matrix& rFirstVariationStressCovariant,
            ConstitutiveVariables& rThisConstitutiveVariablesMembrane,
            ConstitutiveVariables& rThisConstitutiveVariablesCurvature,
            const array_1d<double, 3>& rGap,
            const bool IncludeOutOfPlane = true);

        void CalculateSecondVariationMomentCovariant(
            IndexType IntegrationPointIndex,
            std::vector<std::vector<array_1d<double, 3>>>& rSecondVariationMomentCovariant,
            const KinematicVariables& rActualKinematic,
            ConstitutiveVariables& rThisConstitutiveVariablesCurvature);

        // Normal bending moment M_nn = (M^{ab} n_b a_a) . T1 and its first and second variations
        void CalculateMomentT2WithVariations(
            IndexType IntegrationPointIndex,
            double& rMomentT2,
            Vector& rFirstVariationMomentT2,
            Matrix& rSecondVariationMomentT2,
            const KinematicVariables& rActualKinematic,
            ConstitutiveVariables& rThisConstitutiveVariablesCurvature);

        /// Conjugate pair of the moment term: M_ref = M^{ab} n_a n_b and theta_r = -a3 . (du/dn)_r with their variations
        void CalculateConjugateMomentRotation(
            IndexType IntegrationPointIndex,
            double& rMomentRef,
            Vector& rFirstVariationMomentRef,
            Matrix& rSecondVariationMomentRef,
            Vector& rThetaVariation,
            Matrix& rThetaSecondVariation,
            const KinematicVariables& rActualKinematic,
            ConstitutiveVariables& rThisConstitutiveVariablesCurvature);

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
            ConstitutiveVariables& rThisConstitutiveVariablesCurvature);

        // Derivatives of the curvature and their variations
        void CalculateVariationDerivativeCurvature(
            IndexType IntegrationPointIndex,
            array_1d<array_1d<double, 3>, 2>& rDerivativeCurvatureCurvilinear,
            array_1d<std::vector<array_1d<double, 3>>, 2>& rFirstVariationDerivativeCurvatureCurvilinear,
            array_1d<std::vector<std::vector<array_1d<double, 3>>>, 2>& rSecondVariationDerivativeCurvatureCurvilinear,
            const KinematicVariables& rReferenceKinematic,
            const KinematicVariables& rActualKinematic);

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
            ConstitutiveVariables& rThisConstitutiveVariablesCurvature);

        // Curvature B_ab - b_ab and its variations
        void CalculateVariationCurvature(
            IndexType IntegrationPointIndex,
            array_1d<double, 3>& rCurvatureCurvilinear,
            std::vector<array_1d<double, 3>>& rFirstVariationCurvatureCurvilinear,
            std::vector<std::vector<array_1d<double, 3>>>& rSecondVariationCurvatureCurvilinear,
            const KinematicVariables& rActualKinematic,
            ConstitutiveVariables& rThisConstitutiveVariablesCurvature);

        // Mixed curvature b^a_b of the current configuration and its variations
        void CalculateVariationMixedCurvature(
            IndexType IntegrationPointIndex,
            array_1d<double, 4>& rMixedCurvature,
            std::vector<array_1d<double, 4>>& rFirstVariationMixedCurvature,
            std::vector<std::vector<array_1d<double, 4>>>& rSecondVariationMixedCurvature,
            const KinematicVariables& rActualKinematic,
            ConstitutiveVariables& rThisConstitutiveVariablesCurvature);

        void CalculateVariationMoment(
            IndexType IntegrationPointIndex,
            array_1d<double, 3>& rMomentCurvilinear,
            array_1d<double, 3>& rMomentCartesian,
            std::vector<array_1d<double, 3>>& rFirstVariationMomentCurvilinear,
            std::vector<array_1d<double, 3>>& rFirstVariationMomentCartesian,
            std::vector<std::vector<array_1d<double, 3>>>& rSecondVariationMomentCurvilinear,
            std::vector<std::vector<array_1d<double, 3>>>& rSecondVariationMomentCartesian,
            const KinematicVariables& rReferenceKinematic,
            const KinematicVariables& rActualKinematic,
            ConstitutiveVariables& rThisConstitutiveVariablesCurvature);

        // First variation of the moments in covariant components
        void CalculateFirstVariationMomentCovariant(
            IndexType IntegrationPointIndex,
            Matrix& rFirstVariationMomentCovariant,
            const KinematicVariables& rActualKinematic,
            ConstitutiveVariables& rThisConstitutiveVariablesCurvature);

        // Membrane and curvature strains, stress resultants and constitutive matrices
        void CalculateConstitutiveVariables(
            IndexType IntegrationPointIndex,
            const KinematicVariables& rReferenceKinematic,
            KinematicVariables& rActualMetric,
            ConstitutiveVariables& rThisConstitutiveVariablesMembrane,
            ConstitutiveVariables& rThisConstitutiveVariablesCurvature,
            ConstitutiveLaw::Parameters& rValues,
            const ConstitutiveLaw::StressMeasure ThisStressMeasure
        );

        // Transformation matrix of the prestress
        void CalculateTransformationPrestress(
            Matrix& rTransformationPrestress,
            const KinematicVariables& rActualKinematic
        );

        // Rotation gap and its first and second variations
        void CalculateRotationalShapeFunctions(
            IndexType IntegrationPointIndex,
            Vector& phi_r,
            Matrix& phi_rs,
            array_1d<double, 2>& diff_phi);

        // Rotation of the support edge and its variations
        void CalculateRotation(
            IndexType IntegrationPointIndex,
            const Matrix &rShapeFunctionGradientValues,
            Vector &phi_r,
            Matrix &phi_rs,
            array_1d<double, 2> &phi,
            array_1d<double, 3> &trim_tangent,
            const Vector &local_tangent);

        ///@}
        ///@name Geometrical Functions
        ///@{

        // Second derivatives of the position; UseInitialPosition: reference configuration
        void CalculateHessian(
            Matrix& Hessian,
            const Matrix& rDDN_DDe,
            bool UseInitialPosition = false) const;

        ///@}
        ///@name Serialization
        ///@{

        friend class Serializer;

        virtual void save(Serializer& rSerializer) const override
        {
            KRATOS_SERIALIZE_SAVE_BASE_CLASS(rSerializer, Condition);
            rSerializer.save("A_ab_covariant_vector", m_A_ab_covariant_vector);
            rSerializer.save("B_ab_covariant_vector", m_B_ab_covariant_vector);
            rSerializer.save("dA_vector", m_dA_vector);
            rSerializer.save("T_vector", m_T_vector);
            rSerializer.save("reference_contravariant_base", m_reference_contravariant_base);
        }

        virtual void load(Serializer& rSerializer) override
        {
            KRATOS_SERIALIZE_LOAD_BASE_CLASS(rSerializer, Condition);
            rSerializer.load("A_ab_covariant_vector", m_A_ab_covariant_vector);
            rSerializer.load("B_ab_covariant_vector", m_B_ab_covariant_vector);
            rSerializer.load("dA_vector", m_dA_vector);
            rSerializer.load("T_vector", m_T_vector);
            rSerializer.load("reference_contravariant_base", m_reference_contravariant_base);
        }

        ///@}

    }; // Class SupportNitscheCondition

}  // namespace Kratos.

#endif // KRATOS_SUPPORT_NITSCHE_CONDITION_H_INCLUDED  defined 
