// KRATOS  ___|  |                   |                   |
//       \___ \  __|  __| |   |  __| __| |   |  __| _` | |
//             | |   |    |   | (    |   |   | |   (   | |
//       _____/ \__|_|   \__,_|\___|\__|\__,_|_|  \__,_|_| MECHANICS
//
//  License:         BSD License
//                   license: StructuralMechanicsApplication/license.txt
//
//  Main authors:    Alejandro Cornejo
//

#pragma once

// System includes
#include <array>
#include <vector>

// External includes

// Project includes
#include "includes/element.h"
#include "custom_utilities/structural_mechanics_element_utilities.h"
#include "custom_utilities/shellt3_corotational_coordinate_transformation.hpp"
#include "custom_utilities/shellt3_local_coordinate_system.hpp"

namespace Kratos
{

///@name Kratos Classes
///@{

/**
 * @class BCNThickShellElement3D3N
 * @ingroup StructuralMechanicsApplication
 * @brief 3-node Beam-Conforming Nodal (BCN / BCNS3) thick/thin triangular shell element.
 * @details Lifts the 1D equilibrium-informed Kratos Timoshenko beam kinematics along all three
 * triangle edges into the 2D interior via barycentric hierarchical bubbles:
 *   - Out-of-plane plate [w, theta_x, theta_y]: physical shear-slenderness Phi_k + Whitney 1-form covariant shear.
 *   - In-plane membrane [u, v, theta_z]: finite Phi_mem from an edge-unique pseudo-height h_k
 *     (the analytical Phi_mem -> inf limit degenerates the membrane to the CST) + Hughes-Brezzi drilling.
 * Strictly C0-conforming with BCNThickShellElement3D4N across hybrid tri-quad shell interfaces.
 * Supports both linear and EICR co-rotational formulations under full Gauss quadrature.
 * @author Alejandro Cornejo
 */
template <bool IS_COROTATIONAL>
class KRATOS_API(STRUCTURAL_MECHANICS_APPLICATION) BCNThickShellElement3D3N
    : public Element
{
public:
    ///@name Type Definitions
    ///@{

    using BaseType = Element;
    using array_3 = array_1d<double, 3>;
    using bounded_18_vector = array_1d<double, 18>;
    using bounded_2_matrix = BoundedMatrix<double, 2, 2>;
    using bounded_3_matrix = BoundedMatrix<double, 3, 3>;
    using bounded_18_matrix = BoundedMatrix<double, 18, 18>;
    using CoordinateTransformationPointerType = Kratos::unique_ptr<ShellT3_CorotationalCoordinateTransformation>;

    static constexpr IndexType NumNodes = 3;
    static constexpr IndexType DofsPerNode = 6;
    static constexpr IndexType SystemSize = NumNodes * DofsPerNode; // 18
    static constexpr bool is_corotational = IS_COROTATIONAL;
    static constexpr double DefaultShearCorrectionFactor = 5.0 / 6.0;
    static constexpr double DefaultDrillFactor = 0.1;
    // Phi_mem = 2(1+nu)/k_s * (h_k/L_k)^2, i.e. the Timoshenko slenderness of a membrane strip of
    // pseudo-height h_k along edge k. Default scale used when nu is not available from Properties.
    static constexpr double DefaultMembranePhiScale = 3.0;
    // Guards against degenerate (pure cubic / pure CST) membrane interpolation on pathological edges.
    static constexpr double MinMembranePhi = 1.0e-6;
    static constexpr double MaxMembranePhi = 1.0e6;

    /**
     * @brief Precomputed per-element 1D Timoshenko edge-beam hierarchical bubble operators
     *        for all 3 counter-clockwise triangle edges.
     */
    struct EdgeBeamData
    {
        std::array<double, 3> L_edge{};
        std::array<double, 3> cos_e{};
        std::array<double, 3> sin_e{};
        std::array<double, 3> Phi_e{};

        // Membrane pseudo-height h_k and its slenderness Phi_mem_k per edge (unique per edge)
        std::array<double, 3> h_mem{};
        std::array<double, 3> Phi_mem{};

        // In-plane membrane hierarchical bubble vectors (3 edges x 18 DOFs)
        BoundedMatrix<double, 3, 18> Cu_even;
        BoundedMatrix<double, 3, 18> Cu_odd;
        BoundedMatrix<double, 3, 18> Cv_even;
        BoundedMatrix<double, 3, 18> Cv_odd;
        BoundedMatrix<double, 3, 18> Cthz_bub;

        // Out-of-plane plate hierarchical bubble vectors & constant edge shear (3 edges x 18 DOFs)
        BoundedMatrix<double, 3, 18> Cw_even;
        BoundedMatrix<double, 3, 18> Cw_odd;
        BoundedMatrix<double, 3, 18> Cx_bub;
        BoundedMatrix<double, 3, 18> Cy_bub;
        BoundedMatrix<double, 3, 18> Ns_edge;

        double DrillStiffness = 0.0; // drill_factor * G * t
    };

    /**
     * @brief Evaluated 2D shape functions and natural derivatives at a single point (xi, eta).
     */
    struct ShapeFunctionKinematics
    {
        bounded_18_vector Nu, Nv, Nw, Nx, Ny, Nz;
        bounded_18_vector dNu_dxi, dNu_deta;
        bounded_18_vector dNv_dxi, dNv_deta;
        bounded_18_vector dNw_dxi, dNw_deta;
        bounded_18_vector dNx_dxi, dNx_deta;
        bounded_18_vector dNy_dxi, dNy_deta;
        bounded_18_vector dNz_dxi, dNz_deta;
    };

    /**
     * @brief Reference-triangle Dunavant quadrature point (xi, eta, weight; weights sum to 0.5).
     */
    struct TriangleQuadraturePoint
    {
        double xi;
        double eta;
        double weight;
    };

    KRATOS_CLASS_INTRUSIVE_POINTER_DEFINITION(BCNThickShellElement3D3N);

    ///@}
    ///@name Life Cycle
    ///@{

    BCNThickShellElement3D3N() = default;

    BCNThickShellElement3D3N(IndexType NewId, GeometryType::Pointer pGeometry)
        : Element(NewId, pGeometry),
          mpCoordinateTransformation(
              is_corotational
                  ? Kratos::make_unique<ShellT3_CorotationalCoordinateTransformation>(pGeometry)
                  : nullptr)
    {
        // GI_GAUSS_2 on Triangle3D3 provides 3 interior positive-weight Gauss points (exact up to degree 2)
        mThisIntegrationMethod = GeometryData::IntegrationMethod::GI_GAUSS_2;
    }

    BCNThickShellElement3D3N(
        IndexType NewId,
        GeometryType::Pointer pGeometry,
        PropertiesType::Pointer pProperties)
        : Element(NewId, pGeometry, pProperties),
          mpCoordinateTransformation(
              is_corotational
                  ? Kratos::make_unique<ShellT3_CorotationalCoordinateTransformation>(pGeometry)
                  : nullptr)
    {
        mThisIntegrationMethod = GeometryData::IntegrationMethod::GI_GAUSS_2;
    }

    BCNThickShellElement3D3N(BCNThickShellElement3D3N const& rOther)
        : BaseType(rOther),
          mThisIntegrationMethod(rOther.mThisIntegrationMethod),
          mConstitutiveLawVector(rOther.mConstitutiveLawVector),
          mpCoordinateTransformation(
              is_corotational
                  ? Kratos::make_unique<ShellT3_CorotationalCoordinateTransformation>(rOther.pGetGeometry())
                  : nullptr)
    {
    }

    Element::Pointer Create(
        IndexType NewId,
        NodesArrayType const& ThisNodes,
        PropertiesType::Pointer pProperties) const override
    {
        return Kratos::make_intrusive<BCNThickShellElement3D3N>(
            NewId, GetGeometry().Create(ThisNodes), pProperties);
    }

    Element::Pointer Create(
        IndexType NewId,
        GeometryType::Pointer pGeom,
        PropertiesType::Pointer pProperties) const override
    {
        return Kratos::make_intrusive<BCNThickShellElement3D3N>(NewId, pGeom, pProperties);
    }

    ///@}
    ///@name Operations
    ///@{

    IndexType GetDoFsPerNode() const
    {
        return DofsPerNode;
    }

    void Initialize(const ProcessInfo& rCurrentProcessInfo) override;

    void InitializeMaterial();

    Element::Pointer Clone(
        IndexType NewId,
        NodesArrayType const& rThisNodes) const override;

    void EquationIdVector(
        EquationIdVectorType& rResult,
        const ProcessInfo& rCurrentProcessInfo) const override;

    void GetDofList(
        DofsVectorType& rElementalDofList,
        const ProcessInfo& rCurrentProcessInfo) const override;

    IntegrationMethod GetIntegrationMethod() const override
    {
        return mThisIntegrationMethod;
    }

    bool UseGeometryIntegrationMethod() const
    {
        return true;
    }

    const GeometryType::IntegrationPointsArrayType& IntegrationPoints() const
    {
        return GetGeometry().IntegrationPoints(mThisIntegrationMethod);
    }

    const GeometryType::IntegrationPointsArrayType& IntegrationPoints(IntegrationMethod ThisMethod) const
    {
        return GetGeometry().IntegrationPoints(ThisMethod);
    }

    void CalculateOnIntegrationPoints(
        const Variable<double>& rVariable,
        std::vector<double>& rOutput,
        const ProcessInfo& rCurrentProcessInfo) override;

    void CalculateOnIntegrationPoints(
        const Variable<array_1d<double, 3>>& rVariable,
        std::vector<array_1d<double, 3>>& rOutput,
        const ProcessInfo& rCurrentProcessInfo) override;

    void CalculateOnIntegrationPoints(
        const Variable<Vector>& rVariable,
        std::vector<Vector>& rOutput,
        const ProcessInfo& rCurrentProcessInfo) override;

    void CalculateOnIntegrationPoints(
        const Variable<Matrix>& rVariable,
        std::vector<Matrix>& rOutput,
        const ProcessInfo& rCurrentProcessInfo) override;

    template <class TType>
    void GetValueOnConstitutiveLaw(
        const Variable<TType>& rVariable,
        std::vector<TType>& rOutput)
    {
        const auto& r_integration_points = GetGeometry().IntegrationPoints(mThisIntegrationMethod);
        for (IndexType point_number = 0; point_number < r_integration_points.size(); ++point_number) {
            mConstitutiveLawVector[point_number]->GetValue(rVariable, rOutput[point_number]);
        }
    }

    template <class TType>
    void CalculateOnConstitutiveLaw(
        const Variable<TType>& rVariable,
        std::vector<TType>& rOutput,
        const ProcessInfo& rProcessInfo)
    {
        const IndexType strain_size = GetStrainSize();
        const auto& r_geometry = GetGeometry();
        const auto& r_props = GetProperties();

        bounded_3_matrix rotation_matrix;
        std::array<array_3, 3> local_coords;
        ComputeLocalCoordinatesAndRotation(local_coords, rotation_matrix);

        EdgeBeamData beam_data;
        InitializeEdgeBeamData(local_coords, rProcessInfo, beam_data);

        bounded_2_matrix inv_J;
        double detJ = 0.0;
        CalculateJacobianInverse(local_coords, inv_J, detJ);

        VectorType global_displacements(SystemSize);
        VectorType nodal_values(SystemSize);
        GetNodalValuesVector(nodal_values, global_displacements, rotation_matrix);

        ConstitutiveLaw::Parameters cl_values(r_geometry, r_props, rProcessInfo);
        auto& r_cl_options = cl_values.GetOptions();
        r_cl_options.Set(ConstitutiveLaw::COMPUTE_STRESS, true);
        r_cl_options.Set(ConstitutiveLaw::COMPUTE_CONSTITUTIVE_TENSOR, false);
        r_cl_options.Set(ConstitutiveLaw::USE_ELEMENT_PROVIDED_STRAIN, true);

        VectorType gen_strain_vector(strain_size), gen_stress_vector(strain_size);
        MatrixType gen_constitutive_matrix(strain_size, strain_size);
        cl_values.SetStrainVector(gen_strain_vector);
        cl_values.SetStressVector(gen_stress_vector);
        cl_values.SetConstitutiveMatrix(gen_constitutive_matrix);

        const auto& r_integration_points = r_geometry.IntegrationPoints(mThisIntegrationMethod);
        MatrixType B(strain_size, SystemSize);
        bounded_18_vector B_drill;

        for (SizeType i_point = 0; i_point < r_integration_points.size(); ++i_point) {
            const double xi = r_integration_points[i_point].X();
            const double eta = r_integration_points[i_point].Y();

            CalculateBMatrix(local_coords, beam_data, xi, eta, inv_J, B, B_drill);

            noalias(gen_strain_vector) = prod(B, nodal_values);
            cl_values.SetStrainVector(gen_strain_vector);

            mConstitutiveLawVector[i_point]->CalculateValue(cl_values, rVariable, rOutput[i_point]);
        }
    }

    // =========================================================================
    // 1D Timoshenko Edge-Beam & 2D Barycentric Shell Kinematics
    // =========================================================================

    static const std::array<TriangleQuadraturePoint, 12>& GetDunavant12Quadrature();

    static void GetBeamShapeFunctionsValues(
        array_1d<double, 4>& rN,
        const double Length,
        const double Phi,
        const bool IsInfinitePhi,
        const double xi);

    static void GetBeamFirstDerivativesValues(
        array_1d<double, 4>& rdN_ds,
        const double Length,
        const double Phi,
        const bool IsInfinitePhi,
        const double xi);

    static void GetBeamNThetaValues(
        array_1d<double, 4>& rN_theta,
        const double Length,
        const double Phi,
        const bool IsInfinitePhi,
        const double xi);

    static void CoordinatesShapeFunctions(
        array_1d<double, 3>& rN,
        const double xi,
        const double eta);

    static void CoordinatesShapeFunctionsDerivatives(
        BoundedMatrix<double, 2, 3>& rdN);

    void CalculateJacobianInverse(
        const std::array<array_3, 3>& rLocalCoords,
        bounded_2_matrix& rInvJ,
        double& rDetJ) const;

    double GetNodalArea(const IndexType NodeIndex) const;

    void InitializeEdgeBeamData(
        const std::array<array_3, 3>& rLocalCoords,
        const ProcessInfo& rProcessInfo,
        EdgeBeamData& rData) const;

    void EvaluateAllFieldsAndNaturalDerivatives(
        const EdgeBeamData& rData,
        const double xi,
        const double eta,
        ShapeFunctionKinematics& rKin) const;

    void EvaluateBeamCovariantShear(
        const EdgeBeamData& rData,
        const double xi,
        const double eta,
        const bounded_2_matrix& rInvJ,
        bounded_18_vector& rGammaXZ,
        bounded_18_vector& rGammaYZ) const;

    void CalculateBMatrix(
        const std::array<array_3, 3>& rLocalCoords,
        const EdgeBeamData& rData,
        const double xi,
        const double eta,
        const bounded_2_matrix& rInvJ,
        MatrixType& rB,
        bounded_18_vector& rBDrill) const;

    // =========================================================================
    // Local Frame & Coordinate Transformations
    // =========================================================================

    void CalculateRotationMatrixGlobalToLocal(
        bounded_3_matrix& rRotationMatrix,
        const bool UseInitialConfiguration) const;

    void ComputeLocalCoordinatesAndRotation(
        std::array<array_3, 3>& rLocalCoords,
        bounded_3_matrix& rRotationMatrix) const;

    void RotateLHSToGlobal(
        MatrixType& rLHS,
        const bounded_3_matrix& rRotationMatrix) const;

    void RotateRHSToGlobal(
        VectorType& rRHS,
        const bounded_3_matrix& rRotationMatrix) const;

    void RotateRHSToLocal(
        VectorType& rRHS,
        const bounded_3_matrix& rRotationMatrix) const;

    void GetNodalValuesVector(
        VectorType& rNodalValues,
        VectorType& rGlobalDisplacements,
        const bounded_3_matrix& rT) const;

    // =========================================================================
    // Standard Kratos Element Interface
    // =========================================================================

    void CalculateLocalSystem(
        MatrixType& rLeftHandSideMatrix,
        VectorType& rRightHandSideVector,
        const ProcessInfo& rCurrentProcessInfo) override;

    void CalculateLeftHandSide(
        MatrixType& rLeftHandSideMatrix,
        const ProcessInfo& rCurrentProcessInfo) override;

    void CalculateRightHandSide(
        VectorType& rRightHandSideVector,
        const ProcessInfo& rCurrentProcessInfo) override;

    int Check(const ProcessInfo& rCurrentProcessInfo) const override;

    void FinalizeSolutionStep(const ProcessInfo& rCurrentProcessInfo) override;

    void InitializeSolutionStep(const ProcessInfo& rCurrentProcessInfo) override;

    void FinalizeNonLinearIteration(const ProcessInfo& rCurrentProcessInfo) override;

    void GetValuesVector(Vector& rValues, int Step = 0) const override;

    void GetFirstDerivativesVector(Vector& rValues, int Step = 0) const override;

    void GetSecondDerivativesVector(Vector& rValues, int Step = 0) const override;

    IndexType GetStrainSize() const
    {
        return mConstitutiveLawVector[0]->GetStrainSize();
    }

    void AddBodyForces(
        const std::array<array_3, 3>& rLocalCoords,
        const EdgeBeamData& rData,
        const bounded_3_matrix& rRotationMatrix,
        VectorType& rRightHandSideVector) const;

    template <typename TMatrixType>
    void RotateTensorToGlobal(
        MatrixType& rTensor,
        const TMatrixType& rRotationMatrix) const
    {
        KRATOS_TRY
        MatrixType temp(rTensor.size1(), rTensor.size2());
        noalias(temp) = prod(rTensor, rRotationMatrix);
        noalias(rTensor) = prod(trans(rRotationMatrix), temp);
        KRATOS_CATCH("BCNThickShellElement3D3N::RotateTensorToGlobal")
    }

    void CalculateMassMatrix(
        MatrixType& rMassMatrix,
        const ProcessInfo& rCurrentProcessInfo) override;

    void CalculateDampingMatrix(
        MatrixType& rDampingMatrix,
        const ProcessInfo& rCurrentProcessInfo) override;

    template <class TDataType>
    bool HasMaterialProperty(const Variable<TDataType>& rVariable, const Properties& rProps) const
    {
        if (rProps.Has(rVariable)) {
            return true;
        }
        for (const auto& r_subprop : rProps.GetSubProperties()) {
            if (r_subprop.Has(rVariable)) {
                return true;
            }
        }
        return false;
    }

    template <class TDataType>
    TDataType GetMaterialProperty(const Variable<TDataType>& rVariable, const Properties& rProps) const
    {
        if (rProps.Has(rVariable)) {
            return rProps.GetValue(rVariable);
        }
        for (const auto& r_subprop : rProps.GetSubProperties()) {
            if (r_subprop.Has(rVariable)) {
                return r_subprop.GetValue(rVariable);
            }
        }
        KRATOS_WARNING("BCNThickShellElement3D3N")
            << "Requested material variable " << rVariable.Name()
            << " not found in Properties or SubProperties." << std::endl;
        return TDataType{};
    }

    ///@}
    ///@name Input and output
    ///@{

    void PrintInfo(std::ostream& rOStream) const override
    {
        rOStream << "BCN 3N triangular shell Element #" << Id()
                 << "\nConstitutive law: " << mConstitutiveLawVector[0]->Info();
    }

    void PrintData(std::ostream& rOStream) const override
    {
        pGetGeometry()->PrintData(rOStream);
    }

    ///@}

protected:
    IntegrationMethod mThisIntegrationMethod = GeometryData::IntegrationMethod::GI_GAUSS_2;
    std::vector<ConstitutiveLaw::Pointer> mConstitutiveLawVector;
    CoordinateTransformationPointerType mpCoordinateTransformation = nullptr;

    void SetIntegrationMethod(const IntegrationMethod& rThisIntegrationMethod)
    {
        mThisIntegrationMethod = rThisIntegrationMethod;
    }

    void SetConstitutiveLawVector(const std::vector<ConstitutiveLaw::Pointer>& rThisConstitutiveLawVector)
    {
        mConstitutiveLawVector = rThisConstitutiveLawVector;
    }

private:
    ///@name Serialization
    ///@{

    friend class Serializer;

    void save(Serializer& rSerializer) const override;

    void load(Serializer& rSerializer) override;

    ///@}
}; // class BCNThickShellElement3D3N

} // namespace Kratos