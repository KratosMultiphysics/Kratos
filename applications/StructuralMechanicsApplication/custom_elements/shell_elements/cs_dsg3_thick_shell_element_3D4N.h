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
//

#pragma once

// System includes
#include <array>

// External includes

// Project includes
#include "custom_elements/shell_elements/cs_dsg3_thick_shell_element_3D3N.h"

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

/**
 * @class CSDSG3ThickShellElement3D4N
 * @ingroup StructuralMechanicsApplication
 * @brief This is a 4 noded quadrilateral shell element formed as the assembly of two CS-DSG3 3 noded
 * shell triangles. The quadrilateral is split along the diagonal joining nodes 0 and 2, giving the
 * triangles (0,1,2) and (0,2,3). Each triangle is treated as an independent CS-DSG3 element: it uses
 * its own local coordinate system (frame), its own three constitutive laws (one per mid-edge Gauss
 * point) and, in the corotational case, its own ShellT3 corotational coordinate transformation. The
 * elemental matrices and vectors are computed in the 18 dofs triangle space and then scattered and
 * assembled into the 24 dofs of the quadrilateral.
 * This element is compatible at shared edges with the CSDSG3ThickShellElement3D3N since the same
 * (linear displacement and rotation) interpolations are used along the edges.
 * @author Alejandro Cornejo
 */
template <bool IS_COROTATIONAL>
class KRATOS_API(STRUCTURAL_MECHANICS_APPLICATION) CSDSG3ThickShellElement3D4N
    : public CSDSG3ThickShellElement3D3N<IS_COROTATIONAL>
{

public:

    ///@name Type Definitions
    ///@{

    /// The base element type (the 3 noded CS-DSG3 shell)
    using BaseType = CSDSG3ThickShellElement3D3N<IS_COROTATIONAL>;
    using array_3 = typename BaseType::array_3;
    using GeometryType = typename BaseType::GeometryType;
    using PropertiesType = typename BaseType::PropertiesType;
    using NodesArrayType = typename BaseType::NodesArrayType;
    using MatrixType = typename BaseType::MatrixType;
    using VectorType = typename BaseType::VectorType;
    using NodeType = typename BaseType::NodeType;
    using SizeType = typename BaseType::SizeType;
    using bounded_3_matrix = typename BaseType::bounded_3_matrix; // rotation matrix
    using CoordinateTransformationPointerType = typename BaseType::CoordinateTransformationPointerType;

    static constexpr bool is_corotational = IS_COROTATIONAL;

    // Counted pointer of CSDSG3ThickShellElement3D4N
    KRATOS_CLASS_INTRUSIVE_POINTER_DEFINITION(CSDSG3ThickShellElement3D4N);

    ///@}
    ///@name Life Cycle
    ///@{

    // Constructor void
    CSDSG3ThickShellElement3D4N()
    {
    }

    // Constructor using an array of nodes
    CSDSG3ThickShellElement3D4N(IndexType NewId, GeometryType::Pointer pGeometry) : BaseType(NewId, pGeometry)
    {
    }

    // Constructor using an array of nodes with properties
    CSDSG3ThickShellElement3D4N(IndexType NewId, GeometryType::Pointer pGeometry, PropertiesType::Pointer pProperties)
        : BaseType(NewId, pGeometry, pProperties)
    {
    }

    // Copy constructor
    CSDSG3ThickShellElement3D4N(CSDSG3ThickShellElement3D4N const& rOther)
        : BaseType(rOther)
    {
    }

    // Create method
    Element::Pointer Create(IndexType NewId, NodesArrayType const& ThisNodes, PropertiesType::Pointer pProperties) const override
    {
        return Kratos::make_intrusive<CSDSG3ThickShellElement3D4N>(NewId, this->GetGeometry().Create(ThisNodes), pProperties);
    }

    // Create method
    Element::Pointer Create(IndexType NewId, GeometryType::Pointer pGeom, PropertiesType::Pointer pProperties) const override
    {
        return Kratos::make_intrusive<CSDSG3ThickShellElement3D4N>(NewId, pGeom, pProperties);
    }

    ///@}
    ///@name Operators
    ///@{

    ///@}
    ///@name Operations
    ///@{

    /**
     * @brief Called to initialize the element: builds the two triangle sub geometries, the 6
     * constitutive laws (3 per triangle) and the corotational coordinate transformations
     * @warning Must be called before any calculation is done
     */
    void Initialize(const ProcessInfo& rCurrentProcessInfo) override;

    /**
     * @brief This method initializes the constitutive law vector (6 laws, 3 per triangle) and the
     * individual constitutive laws too
     * @warning Must be called before any calculation is done
     */
    void InitializeMaterial();

    /**
     * @brief It creates a new element pointer and clones the previous element data
     * @param NewId the ID of the new element
     * @param ThisNodes the nodes of the new element
     * @return a Pointer to the new element
     */
    Element::Pointer Clone(
        IndexType NewId,
        NodesArrayType const& rThisNodes
        ) const override;

    /**
     * @brief Calculate values of type double on integration points (6 GPs, 3 per triangle)
     */
    void CalculateOnIntegrationPoints(
        const Variable<double>& rVariable,
        std::vector<double>& rOutput,
        const ProcessInfo& rCurrentProcessInfo) override;

    /**
     * @brief Calculate values of type array_1d<double, 3> on integration points (6 GPs, 3 per triangle)
     */
    void CalculateOnIntegrationPoints(
        const Variable<array_1d<double, 3>>& rVariable,
        std::vector<array_1d<double, 3>>& rOutput,
        const ProcessInfo& rCurrentProcessInfo) override;

    /**
     * @brief Calculate values of type Vector on integration points (6 GPs, 3 per triangle)
     */
    void CalculateOnIntegrationPoints(
        const Variable<Vector>& rVariable,
        std::vector<Vector>& rOutput,
        const ProcessInfo& rCurrentProcessInfo) override;

    /**
     * @brief Calculate values of type Matrix on integration points (6 GPs, 3 per triangle)
     */
    void CalculateOnIntegrationPoints(
        const Variable<Matrix>& rVariable,
        std::vector<Matrix>& rOutput,
        const ProcessInfo& rCurrentProcessInfo) override;

    /**
     * @brief This function provides a more general interface to the element, assembling the two triangles
     * @param rLeftHandSideMatrix container with the output Left Hand Side matrix
     * @param rRightHandSideVector container for the desired RHS output
     * @param rCurrentProcessInfo the current process info instance
     */
    void CalculateLocalSystem(
        MatrixType& rLeftHandSideMatrix,
        VectorType& rRightHandSideVector,
        const ProcessInfo& rCurrentProcessInfo
        ) override;

    /**
     * @brief This is called during the assembling process in order to calculate the elemental LHS only
     */
    void CalculateLeftHandSide(
        MatrixType& rLeftHandSideMatrix,
        const ProcessInfo& rCurrentProcessInfo
        ) override;

    /**
     * @brief This is called during the assembling process in order to calculate the elemental RHS only
     */
    void CalculateRightHandSide(
        VectorType& rRightHandSideVector,
        const ProcessInfo& rCurrentProcessInfo
        ) override;

    /**
     * @brief This function provides the place to perform checks on the completeness of the input
     */
    int Check(const ProcessInfo& rCurrentProcessInfo) const override;

    /**
     * @brief Called at the beginning of each solution step
     * @param rCurrentProcessInfo the current process info instance
     */
    void InitializeSolutionStep(const ProcessInfo& rCurrentProcessInfo) override;

    /**
     * @brief Called at the end of each solution step
     * @param rCurrentProcessInfo the current process info instance
     */
    void FinalizeSolutionStep(const ProcessInfo& rCurrentProcessInfo) override;

    /**
     * @brief This is called for non-linear analysis at the end of the iteration process
     * @param rCurrentProcessInfo the current process info instance
     */
    void FinalizeNonLinearIteration(const ProcessInfo& rCurrentProcessInfo) override;

    /**
     * @brief This method computes the mass matrix (as the assembly of the two triangle mass matrices)
     */
    void CalculateMassMatrix(
        MatrixType& rMassMatrix,
        const ProcessInfo& rCurrentProcessInfo) override;

    /**
     * @brief This method computes directly in the CL of one of the two triangles
     * @details The B matrix kernels of the base class are reused: they only fill the first 18 columns
     * (the triangle dofs) even if the geometry has 4 nodes, so they can be called unchanged
     * @param rVariable The variable we want to get
     * @param iTri The considered triangle (0 or 1)
     * @param rOutput The values obtained in the 6 integration points (3 per triangle)
     * @param rProcessInfo the current process info instance
     * @tparam TType The type considered
     */
    template<class TType>
    void CalculateOnConstitutiveLawTriangle(
        const Variable<TType>& rVariable,
        const IndexType iTri,
        std::vector<TType>& rOutput,
        const ProcessInfo& rProcessInfo
        )
    {
        KRATOS_TRY

        this->BuildTriangleGeometries();
        if constexpr (is_corotational) {
            this->EnsureCoordinateTransformations();
        }

        const IndexType strain_size = this->GetStrainSize();
        const auto& r_props = this->GetProperties();
        const auto& r_quad_geometry = this->GetGeometry();
        const auto& r_node_indices = msTriangleNodes[iTri];

        bounded_3_matrix rotation_matrix;
        this->GetTriangleRotationMatrix(rotation_matrix, iTri, true);

        array_3 local_coords_1, local_coords_2, local_coords_3;
        noalias(local_coords_1) = ZeroVector(3);
        noalias(local_coords_2) = prod(rotation_matrix, r_quad_geometry[r_node_indices[1]].GetInitialPosition() - r_quad_geometry[r_node_indices[0]].GetInitialPosition());
        noalias(local_coords_3) = prod(rotation_matrix, r_quad_geometry[r_node_indices[2]].GetInitialPosition() - r_quad_geometry[r_node_indices[0]].GetInitialPosition());
        const double area = this->CalculateArea(local_coords_1, local_coords_2, local_coords_3);

        VectorType nodal_values(18);
        this->GetTriangleNodalValuesVector(nodal_values, iTri, rotation_matrix);

        ConstitutiveLaw::Parameters cl_values(*mpTriangleGeometries[iTri], r_props, rProcessInfo);
        auto& r_cl_options = cl_values.GetOptions();
        r_cl_options.Set(ConstitutiveLaw::COMPUTE_STRESS, true);
        r_cl_options.Set(ConstitutiveLaw::COMPUTE_CONSTITUTIVE_TENSOR, false);
        r_cl_options.Set(ConstitutiveLaw::USE_ELEMENT_PROVIDED_STRAIN, true);

        // Let's initialize the constitutive law's values
        VectorType gen_strain_vector(strain_size), gen_stress_vector(strain_size); // Generalized
        MatrixType gen_constitutive_matrix(strain_size, strain_size);
        cl_values.SetStrainVector(gen_strain_vector);
        cl_values.SetStressVector(gen_stress_vector);
        cl_values.SetConstitutiveMatrix(gen_constitutive_matrix);

        const auto& r_integration_points = this->CustomTriangleAreaCoordinatesQuadrature(area);
        const IndexType quad_system_size = r_quad_geometry.PointsNumber() * this->GetDoFsPerNode();
        MatrixType B(strain_size, quad_system_size);
        MatrixType B_triangle(strain_size, 18);
        MatrixType Bm(strain_size, quad_system_size);
        MatrixType B_bs_smoothed(strain_size, quad_system_size);
        this->CalculateSmoothedBendingShearB(B_bs_smoothed, area, local_coords_1, local_coords_2, local_coords_3); // constant for all points

        for (SizeType i_point = 0; i_point < r_integration_points.size(); ++i_point) {
            this->CalculateBmTriangle(Bm, area, local_coords_1, local_coords_2, local_coords_3,
                                      r_integration_points[i_point].X(), r_integration_points[i_point].Y(), r_integration_points[i_point].Z());

            noalias(B) = Bm + B_bs_smoothed;

            // The kernels only fill the first 18 columns (columns >= 18 stay to zero)
            for (IndexType row = 0; row < strain_size; ++row) {
                for (IndexType col = 0; col < 18; ++col) {
                    B_triangle(row, col) = B(row, col);
                }
            }

            // We compute the strain at the integration point
            noalias(gen_strain_vector) = prod(B_triangle, nodal_values);

            // We call the constitutive law to compute the requested value
            cl_values.SetStrainVector(gen_strain_vector);
            this->mConstitutiveLawVector[3 * iTri + i_point]->CalculateValue(cl_values, rVariable, rOutput[3 * iTri + i_point]);
        }

        KRATOS_CATCH("CSDSG3ThickShellElement3D4N::CalculateOnConstitutiveLawTriangle")
    }

    /// Print information about this object.
    void PrintInfo(std::ostream& rOStream) const override
    {
        rOStream << "CS-DSG3 4N quadrilateral shell Element (assembly of two CS-DSG3 triangles) #" << this->Id()
                 << "\nConstitutive law: " << this->mConstitutiveLawVector[0]->Info();
    }

protected:

    ///@name Protected static Member Variables
    ///@{

    /// The quadrilateral is split along the 0-2 diagonal: triangle 0 is (0,1,2) and triangle 1 is (0,2,3)
    static constexpr std::array<std::array<IndexType, 3>, 2> msTriangleNodes = {{
        {{0, 1, 2}}, {{0, 2, 3}}
    }};

    ///@}
    ///@name Protected member Variables
    ///@{

    /// The two sub-triangle geometries (sharing the nodes with the quadrilateral geometry)
    std::array<GeometryType::Pointer, 2> mpTriangleGeometries = {{nullptr, nullptr}};

    /// The corotational coordinate transformation of each triangle (unused in the linear case)
    std::array<CoordinateTransformationPointerType, 2> mpTriangleCoordinateTransformations;

    ///@}
    ///@name Protected Operations
    ///@{

    /**
     * @brief Builds (if not already built) the two sub-triangle geometries sharing the nodes of the
     * quadrilateral geometry
     */
    void BuildTriangleGeometries();

    /**
     * @brief Creates (if not already created) and initializes the corotational coordinate
     * transformation of each triangle (does nothing in the linear case)
     */
    void EnsureCoordinateTransformations();

    /**
     * @brief This method computes the global-to-local rotation matrix of one of the two triangles,
     * exactly as the base class does for a single triangle, but using the nodes of the considered
     * sub-triangle (so that each triangle behaves as an independent CS-DSG3 element)
     */
    void GetTriangleRotationMatrix(
        bounded_3_matrix& rRotationMatrix,
        const IndexType iTri,
        const bool UseInitialConfiguration
        ) const;

    /**
     * @brief This method builds the 18 dofs nodal values vector of one triangle, in the order
     * [u1, v1, w1, theta_x1, theta_y1, theta_z1, ...] following the triangle nodes ordering
     * It returns in local axes in linear case, and only the deformational movements in corotational case
     */
    void GetTriangleNodalValuesVector(
        VectorType& rNodalValues,
        const IndexType iTri,
        const bounded_3_matrix& rT
        ) const;

    /**
     * @brief This method computes the 18x18 (and/or 18) local system of one of the two triangles,
     * already rotated to the global axes (or finalized with the corotational transformations)
     */
    void CalculateTriangleSystem(
        MatrixType& rLHS18,
        VectorType& rRHS18,
        const IndexType iTri,
        const bool ComputeLHS,
        const bool ComputeRHS,
        const ProcessInfo& rProcessInfo
        );

    /**
     * @brief This method performs the Initialize/Finalize material response calls of the three
     * constitutive laws of one of the two triangles, at their corresponding integration strains
     */
    void CalculateTriangleMaterialResponse(
        const IndexType iTri,
        const ProcessInfo& rProcessInfo,
        const bool UseInitialize
        );

    /**
     * @brief This method adds the 18x18 triangle LHS into the 24x24 quadrilateral LHS using the dof
     * offsets of the triangle nodes
     */
    void ScatterTriangleLHS(
        MatrixType& rGlobalLHS,
        const MatrixType& rTriangleLHS,
        const IndexType iTri
        ) const;

    /**
     * @brief This method adds the 18 triangle RHS into the 24 quadrilateral RHS using the dof
     * offsets of the triangle nodes
     */
    void ScatterTriangleRHS(
        VectorType& rGlobalRHS,
        const VectorType& rTriangleRHS,
        const IndexType iTri
        ) const;

    /**
     * @brief This method adds the body forces contribution to the 24 dofs RHS, consistent with the
     * assembly of the two triangles
     */
    void AddBodyForces(VectorType& rRightHandSideVector);

    ///@}

private:

    ///@name Serialization
    ///@{

    friend class Serializer;

    void save(Serializer& rSerializer) const override;

    void load(Serializer& rSerializer) override;

    ///@}

}; // class CSDSG3ThickShellElement3D4N.

///@}
///@name Type Definitions
///@{


///@}
///@name Input and output
///@{

} // namespace Kratos.
