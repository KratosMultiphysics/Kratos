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

// System includes

// External includes

// Project includes
#include "geometries/triangle_3d_3.h"

// Application includes
#include "cs_dsg3_thick_shell_element_3D4N.h"
#include "structural_mechanics_application_variables.h"
#include "custom_utilities/structural_mechanics_element_utilities.h"

namespace Kratos
{

/***********************************************************************************/
/* Auxiliary (private to this file) methods                                        */
/***********************************************************************************/

template <bool IS_COROTATIONAL>
void CSDSG3ThickShellElement3D4N<IS_COROTATIONAL>::BuildTriangleGeometries()
{
    KRATOS_TRY

    const auto& r_quad_geometry = this->GetGeometry();
    KRATOS_ERROR_IF_NOT(r_quad_geometry.PointsNumber() == 4)
        << "The CSDSG3ThickShellElement3D4N requires a 4 noded quadrilateral geometry, element " << this->Id() << std::endl;

    for (IndexType iTri = 0; iTri < msTriangleNodes.size(); ++iTri) {
        if (mpTriangleGeometries[iTri] == nullptr) {
            const auto& r_tri_nodes = msTriangleNodes[iTri];
            mpTriangleGeometries[iTri] = Kratos::make_intrusive<Triangle3D3<NodeType>>(
                r_quad_geometry.pGetPoint(r_tri_nodes[0]),
                r_quad_geometry.pGetPoint(r_tri_nodes[1]),
                r_quad_geometry.pGetPoint(r_tri_nodes[2]));
        }
    }

    KRATOS_CATCH("CSDSG3ThickShellElement3D4N::BuildTriangleGeometries")
}

/***********************************************************************************/
/***********************************************************************************/

template <bool IS_COROTATIONAL>
void CSDSG3ThickShellElement3D4N<IS_COROTATIONAL>::EnsureCoordinateTransformations()
{
    KRATOS_TRY

    if constexpr (is_corotational) {
        BuildTriangleGeometries();
        for (IndexType iTri = 0; iTri < msTriangleNodes.size(); ++iTri) {
            if (mpTriangleCoordinateTransformations[iTri] == nullptr) {
                mpTriangleCoordinateTransformations[iTri] =
                    Kratos::make_unique<ShellT3_CorotationalCoordinateTransformation>(mpTriangleGeometries[iTri]);
                mpTriangleCoordinateTransformations[iTri]->Initialize();
            }
        }
    }

    KRATOS_CATCH("CSDSG3ThickShellElement3D4N::EnsureCoordinateTransformations")
}

/***********************************************************************************/
/***********************************************************************************/

template <bool IS_COROTATIONAL>
void CSDSG3ThickShellElement3D4N<IS_COROTATIONAL>::GetTriangleRotationMatrix(
    bounded_3_matrix& rRotationMatrix,
    const IndexType iTri,
    const bool UseInitialConfiguration
    ) const
{
    KRATOS_TRY
    const auto& r_quad_geometry = this->GetGeometry();
    const auto& r_tri_nodes = msTriangleNodes[iTri];

    array_3 v1, v2, v3; // basis vectors
    array_3 aux_0, aux_1, aux_2;

    if (UseInitialConfiguration) {
        noalias(aux_0) = r_quad_geometry[r_tri_nodes[0]].GetInitialPosition();
        noalias(aux_1) = r_quad_geometry[r_tri_nodes[1]].GetInitialPosition();
        noalias(aux_2) = r_quad_geometry[r_tri_nodes[2]].GetInitialPosition();
    } else {
        noalias(aux_0) = r_quad_geometry[r_tri_nodes[0]].Coordinates();
        noalias(aux_1) = r_quad_geometry[r_tri_nodes[1]].Coordinates();
        noalias(aux_2) = r_quad_geometry[r_tri_nodes[2]].Coordinates();
    }

    if (this->Has(LOCAL_AXIS_1)) {
        array_3 edge_12 = aux_1 - aux_0;
        array_3 edge_13 = aux_2 - aux_0;
        array_3 normal = MathUtils<double>::CrossProduct(edge_12, edge_13);
        const double norm_normal = norm_2(normal);

        KRATOS_DEBUG_ERROR_IF_NOT(norm_normal > 0.0) << "Zero area for triangle " << iTri << " of CSDSG3ThickShellElement3D4N " << this->Id() << std::endl;
        normal /= norm_normal;
        noalias(v1) = this->GetValue(LOCAL_AXIS_1); // We assume that the user has set a unit vector
        noalias(v2) = MathUtils<double>::CrossProduct(normal, v1);
        const double norm_v2 = norm_2(v2);
        KRATOS_DEBUG_ERROR_IF_NOT(norm_v2 > 0.0) << "Zero length local axis 2 for triangle " << iTri << " of CSDSG3ThickShellElement3D4N " << this->Id() << std::endl;
        v2 /= norm_v2;
    } else {
        noalias(v1) = aux_1 - aux_0;
        const double norm_v1 = norm_2(v1);
        KRATOS_DEBUG_ERROR_IF_NOT(norm_v1 > 0.0) << "Zero length local axis 1 for triangle " << iTri << " of CSDSG3ThickShellElement3D4N " << this->Id() << std::endl;
        v1 /= norm_v1;
        noalias(v2) = aux_2 - aux_0;
        v2 -= inner_prod(v1, v2) * v1; // v2 orthogonal to v1
        const double norm_v2 = norm_2(v2);
        KRATOS_DEBUG_ERROR_IF_NOT(norm_v2 > 0.0) << "Zero length local axis 2 for triangle " << iTri << " of CSDSG3ThickShellElement3D4N " << this->Id() << std::endl;
        v2 /= norm_v2;
    }
    noalias(v3) = MathUtils<double>::CrossProduct(v1, v2);

    row(rRotationMatrix, 0) = v1;
    row(rRotationMatrix, 1) = v2;
    row(rRotationMatrix, 2) = v3;

    KRATOS_CATCH("CSDSG3ThickShellElement3D4N::GetTriangleRotationMatrix")
}

/***********************************************************************************/
/***********************************************************************************/

template <bool IS_COROTATIONAL>
void CSDSG3ThickShellElement3D4N<IS_COROTATIONAL>::GetTriangleNodalValuesVector(
    VectorType& rNodalValues,
    const IndexType iTri,
    const bounded_3_matrix& rT
    ) const
{
    KRATOS_TRY
    const auto& r_quad_geometry = this->GetGeometry();
    const auto& r_tri_nodes = msTriangleNodes[iTri];

    if (rNodalValues.size() != 18)
        rNodalValues.resize(18, false);

    if constexpr (is_corotational) {
        // Only the deformational part of the movements (rigid body ones are filtered out)
        auto& r_ct = *mpTriangleCoordinateTransformations[iTri];
        noalias(rNodalValues) = r_ct.CalculateLocalDisplacements(r_ct.CreateLocalCoordinateSystem(), Vector());
    } else { // Linear
        IndexType index = 0;
        array_3 displacement;
        array_3 rotation;
        for (IndexType i = 0; i < r_tri_nodes.size(); ++i) {
            noalias(displacement) = r_quad_geometry[r_tri_nodes[i]].FastGetSolutionStepValue(DISPLACEMENT);
            noalias(rotation) = r_quad_geometry[r_tri_nodes[i]].FastGetSolutionStepValue(ROTATION);

            rNodalValues[index++] = displacement[0];
            rNodalValues[index++] = displacement[1];
            rNodalValues[index++] = displacement[2];
            rNodalValues[index++] = rotation[0];
            rNodalValues[index++] = rotation[1];
            rNodalValues[index++] = rotation[2];
        }
        this->RotateRHSToLocal(rNodalValues, rT);
    }

    KRATOS_CATCH("CSDSG3ThickShellElement3D4N::GetTriangleNodalValuesVector")
}

/***********************************************************************************/
/***********************************************************************************/

template <bool IS_COROTATIONAL>
void CSDSG3ThickShellElement3D4N<IS_COROTATIONAL>::CalculateTriangleSystem(
    MatrixType& rLHS18,
    VectorType& rRHS18,
    const IndexType iTri,
    const bool ComputeLHS,
    const bool ComputeRHS,
    const ProcessInfo& rProcessInfo
    )
{
    KRATOS_TRY

    BuildTriangleGeometries();
    if constexpr (is_corotational) {
        EnsureCoordinateTransformations();
    }

    if (rLHS18.size1() != 18 || rLHS18.size2() != 18)
        rLHS18.resize(18, 18, false);
    rLHS18.clear();

    if (rRHS18.size() != 18)
        rRHS18.resize(18, false);
    rRHS18.clear();

    const IndexType strain_size = this->GetStrainSize();
    const auto& r_quad_geometry = this->GetGeometry();
    const auto& r_props = this->GetProperties();
    const auto& r_tri_nodes = msTriangleNodes[iTri];

    bounded_3_matrix rotation_matrix;
    GetTriangleRotationMatrix(rotation_matrix, iTri, true);

    array_3 local_coords_1, local_coords_2, local_coords_3;
    noalias(local_coords_1) = ZeroVector(3);
    noalias(local_coords_2) = prod(rotation_matrix, r_quad_geometry[r_tri_nodes[1]].GetInitialPosition() - r_quad_geometry[r_tri_nodes[0]].GetInitialPosition());
    noalias(local_coords_3) = prod(rotation_matrix, r_quad_geometry[r_tri_nodes[2]].GetInitialPosition() - r_quad_geometry[r_tri_nodes[0]].GetInitialPosition());
    const double area = this->CalculateArea(local_coords_1, local_coords_2, local_coords_3);

    VectorType nodal_values(18);
    GetTriangleNodalValuesVector(nodal_values, iTri, rotation_matrix);

    ConstitutiveLaw::Parameters cl_values(*mpTriangleGeometries[iTri], r_props, rProcessInfo);
    auto& r_cl_options = cl_values.GetOptions();
    r_cl_options.Set(ConstitutiveLaw::COMPUTE_STRESS, true);
    r_cl_options.Set(ConstitutiveLaw::COMPUTE_CONSTITUTIVE_TENSOR, ComputeLHS);
    r_cl_options.Set(ConstitutiveLaw::USE_ELEMENT_PROVIDED_STRAIN, true);

    // Let's initialize the constitutive law's values
    VectorType gen_strain_vector(strain_size), gen_stress_vector(strain_size); // Generalized
    MatrixType gen_constitutive_matrix(strain_size, strain_size);
    cl_values.SetStrainVector(gen_strain_vector);
    cl_values.SetStressVector(gen_stress_vector);
    cl_values.SetConstitutiveMatrix(gen_constitutive_matrix);

    const auto& r_integration_points = this->CustomTriangleAreaCoordinatesQuadrature(area);
    double zeta1, zeta2, zeta3, weight;
    const IndexType quad_system_size = r_quad_geometry.PointsNumber() * this->GetDoFsPerNode();
    MatrixType B(strain_size, quad_system_size);
    MatrixType B_triangle(strain_size, 18);
    MatrixType temporal(strain_size, 18);
    MatrixType Bm(strain_size, quad_system_size);
    MatrixType B_bs_smoothed(strain_size, quad_system_size);
    this->CalculateSmoothedBendingShearB(B_bs_smoothed, area, local_coords_1, local_coords_2, local_coords_3); // constant for all points

    for (SizeType i_point = 0; i_point < r_integration_points.size(); ++i_point) {
        zeta1 = r_integration_points[i_point].X();
        zeta2 = r_integration_points[i_point].Y();
        zeta3 = r_integration_points[i_point].Z();
        weight = r_integration_points[i_point].Weight();

        this->CalculateBmTriangle(Bm, area, local_coords_1, local_coords_2, local_coords_3, zeta1, zeta2, zeta3);

        noalias(B) = Bm + B_bs_smoothed;

        // The kernels only fill the first 18 columns (the ones of the considered triangle)
        for (IndexType row = 0; row < strain_size; ++row) {
            for (IndexType col = 0; col < 18; ++col) {
                B_triangle(row, col) = B(row, col);
            }
        }

        // We compute the strain at the integration point
        noalias(gen_strain_vector) = prod(B_triangle, nodal_values);

        // We call the constitutive law to compute the stress (and the tangent)
        cl_values.SetStrainVector(gen_strain_vector);
        this->mConstitutiveLawVector[3 * iTri + i_point]->CalculateMaterialResponseCauchy(cl_values);
        noalias(gen_stress_vector) = cl_values.GetStressVector();
        noalias(gen_constitutive_matrix) = cl_values.GetConstitutiveMatrix();

        // We integrate the LHS and RHS
        if (ComputeLHS) {
            noalias(temporal) = prod(gen_constitutive_matrix, B_triangle);
            noalias(rLHS18) += weight * prod(trans(B_triangle), temporal);
        }
        if (ComputeRHS) {
            noalias(rRHS18) -= weight * prod(trans(B_triangle), gen_stress_vector);
        }
    }

    if constexpr (is_corotational) {
        auto& r_ct = *mpTriangleCoordinateTransformations[iTri];
        VectorType local_forces(18);
        noalias(local_forces) = ZeroVector(18);
        r_ct.FinalizeCalculations(
            r_ct.CreateLocalCoordinateSystem(),
            Vector(),
            nodal_values,
            rLHS18,
            local_forces,
            ComputeRHS,
            ComputeLHS);
        if (ComputeRHS)
            noalias(rRHS18) = local_forces;
    } else {
        if (ComputeLHS)
            this->RotateLHSToGlobal(rLHS18, rotation_matrix);
        if (ComputeRHS)
            this->RotateRHSToGlobal(rRHS18, rotation_matrix);
    }

    KRATOS_CATCH("CSDSG3ThickShellElement3D4N::CalculateTriangleSystem")
}

/***********************************************************************************/
/***********************************************************************************/

template <bool IS_COROTATIONAL>
void CSDSG3ThickShellElement3D4N<IS_COROTATIONAL>::CalculateTriangleMaterialResponse(
    const IndexType iTri,
    const ProcessInfo& rProcessInfo,
    const bool UseInitialize
    )
{
    KRATOS_TRY

    BuildTriangleGeometries();
    if constexpr (is_corotational) {
        EnsureCoordinateTransformations();
    }

    const IndexType strain_size = this->GetStrainSize();
    const auto& r_quad_geometry = this->GetGeometry();
    const auto& r_props = this->GetProperties();
    const auto& r_tri_nodes = msTriangleNodes[iTri];

    bounded_3_matrix rotation_matrix;
    GetTriangleRotationMatrix(rotation_matrix, iTri, true);

    array_3 local_coords_1, local_coords_2, local_coords_3;
    noalias(local_coords_1) = ZeroVector(3);
    noalias(local_coords_2) = prod(rotation_matrix, r_quad_geometry[r_tri_nodes[1]].GetInitialPosition() - r_quad_geometry[r_tri_nodes[0]].GetInitialPosition());
    noalias(local_coords_3) = prod(rotation_matrix, r_quad_geometry[r_tri_nodes[2]].GetInitialPosition() - r_quad_geometry[r_tri_nodes[0]].GetInitialPosition());
    const double area = this->CalculateArea(local_coords_1, local_coords_2, local_coords_3);

    VectorType nodal_values(18);
    GetTriangleNodalValuesVector(nodal_values, iTri, rotation_matrix);

    ConstitutiveLaw::Parameters cl_values(*mpTriangleGeometries[iTri], r_props, rProcessInfo);
    auto& r_cl_options = cl_values.GetOptions();
    r_cl_options.Set(ConstitutiveLaw::COMPUTE_STRESS, true);
    r_cl_options.Set(ConstitutiveLaw::COMPUTE_CONSTITUTIVE_TENSOR, true);
    if (!UseInitialize)
        r_cl_options.Set(ConstitutiveLaw::USE_ELEMENT_PROVIDED_STRAIN, true);

    // Let's initialize the constitutive law's values
    VectorType gen_strain_vector(strain_size), gen_stress_vector(strain_size); // Generalized
    MatrixType gen_constitutive_matrix(strain_size, strain_size);
    cl_values.SetStrainVector(gen_strain_vector);
    cl_values.SetStressVector(gen_stress_vector);
    cl_values.SetConstitutiveMatrix(gen_constitutive_matrix);

    const auto& r_integration_points = this->CustomTriangleAreaCoordinatesQuadrature(area);
    double zeta1, zeta2, zeta3;
    const IndexType quad_system_size = r_quad_geometry.PointsNumber() * this->GetDoFsPerNode();
    MatrixType B(strain_size, quad_system_size);
    MatrixType B_triangle(strain_size, 18);
    MatrixType Bm(strain_size, quad_system_size);
    MatrixType B_bs_smoothed(strain_size, quad_system_size);
    this->CalculateSmoothedBendingShearB(B_bs_smoothed, area, local_coords_1, local_coords_2, local_coords_3); // constant for all points

    for (SizeType i_point = 0; i_point < r_integration_points.size(); ++i_point) {
        zeta1 = r_integration_points[i_point].X();
        zeta2 = r_integration_points[i_point].Y();
        zeta3 = r_integration_points[i_point].Z();

        this->CalculateBmTriangle(Bm, area, local_coords_1, local_coords_2, local_coords_3, zeta1, zeta2, zeta3);
        noalias(B) = Bm + B_bs_smoothed;

        // The kernels only fill the first 18 columns (the ones of the considered triangle)
        for (IndexType row = 0; row < strain_size; ++row) {
            for (IndexType col = 0; col < 18; ++col) {
                B_triangle(row, col) = B(row, col);
            }
        }

        // We compute the strain at the integration point
        noalias(gen_strain_vector) = prod(B_triangle, nodal_values);

        // We call the constitutive law
        cl_values.SetStrainVector(gen_strain_vector);
        if (UseInitialize)
            this->mConstitutiveLawVector[3 * iTri + i_point]->InitializeMaterialResponse(cl_values, ConstitutiveLaw::StressMeasure_Cauchy);
        else
            this->mConstitutiveLawVector[3 * iTri + i_point]->FinalizeMaterialResponseCauchy(cl_values);
    }

    KRATOS_CATCH("CSDSG3ThickShellElement3D4N::CalculateTriangleMaterialResponse")
}

/***********************************************************************************/
/***********************************************************************************/

template <bool IS_COROTATIONAL>
void CSDSG3ThickShellElement3D4N<IS_COROTATIONAL>::ScatterTriangleLHS(
    MatrixType& rGlobalLHS,
    const MatrixType& rTriangleLHS,
    const IndexType iTri
    ) const
{
    KRATOS_TRY
    const auto& r_tri_nodes = msTriangleNodes[iTri];
    constexpr IndexType dofs_per_node = 6;

    for (IndexType local_row = 0; local_row < 18; ++local_row) {
        const IndexType global_row = dofs_per_node * r_tri_nodes[local_row / dofs_per_node] + local_row % dofs_per_node;
        for (IndexType local_col = 0; local_col < 18; ++local_col) {
            const IndexType global_col = dofs_per_node * r_tri_nodes[local_col / dofs_per_node] + local_col % dofs_per_node;
            rGlobalLHS(global_row, global_col) += rTriangleLHS(local_row, local_col);
        }
    }

    KRATOS_CATCH("CSDSG3ThickShellElement3D4N::ScatterTriangleLHS")
}

/***********************************************************************************/
/***********************************************************************************/

template <bool IS_COROTATIONAL>
void CSDSG3ThickShellElement3D4N<IS_COROTATIONAL>::ScatterTriangleRHS(
    VectorType& rGlobalRHS,
    const VectorType& rTriangleRHS,
    const IndexType iTri
    ) const
{
    KRATOS_TRY
    const auto& r_tri_nodes = msTriangleNodes[iTri];
    constexpr IndexType dofs_per_node = 6;

    for (IndexType local_index = 0; local_index < 18; ++local_index) {
        const IndexType global_index = dofs_per_node * r_tri_nodes[local_index / dofs_per_node] + local_index % dofs_per_node;
        rGlobalRHS(global_index) += rTriangleRHS(local_index);
    }

    KRATOS_CATCH("CSDSG3ThickShellElement3D4N::ScatterTriangleRHS")
}

/***********************************************************************************/
/***********************************************************************************/

template <bool IS_COROTATIONAL>
void CSDSG3ThickShellElement3D4N<IS_COROTATIONAL>::AddBodyForces(VectorType& rRightHandSideVector)
{
    KRATOS_TRY
    const auto& r_quad_geometry = this->GetGeometry();
    const auto& r_props = this->GetProperties();

    double density = 0.0;
    if (r_props.Has(DENSITY)) {
        density = r_props[DENSITY];
    } else {
        // In composite shells the density is to be retrieved from the CL
        this->mConstitutiveLawVector[0]->GetValue(DENSITY, density);
        KRATOS_ERROR_IF(density <= 0.0) << "DENSITY is null as far as the shell CL is concerned... Please implement the GetValue(DENSITY) " << std::endl;
    }
    const double thickness = r_props[THICKNESS];

    // We interpolate the volume acceleration at the center of the quadrilateral
    array_3 gravity;
    gravity.clear();
    for (IndexType i = 0; i < r_quad_geometry.PointsNumber(); ++i) {
        noalias(gravity) += r_quad_geometry[i].FastGetSolutionStepValue(VOLUME_ACCELERATION);
    }
    gravity *= 0.25;

    // Each triangle contributes 1/3 of its own weight to its own three nodes
    array_3 body_forces;
    for (IndexType iTri = 0; iTri < msTriangleNodes.size(); ++iTri) {
        const auto& r_tri_nodes = msTriangleNodes[iTri];
        const array_3 edge_12 = r_quad_geometry[r_tri_nodes[1]].GetInitialPosition() - r_quad_geometry[r_tri_nodes[0]].GetInitialPosition();
        const array_3 edge_13 = r_quad_geometry[r_tri_nodes[2]].GetInitialPosition() - r_quad_geometry[r_tri_nodes[0]].GetInitialPosition();
        const double tri_area = 0.5 * norm_2(MathUtils<double>::CrossProduct(edge_12, edge_13));

        noalias(body_forces) = gravity * density * thickness * tri_area / 3.0;

        for (IndexType i = 0; i < r_tri_nodes.size(); ++i) {
            const IndexType index = r_tri_nodes[i] * 6;
            rRightHandSideVector[index + 0] += body_forces[0];
            rRightHandSideVector[index + 1] += body_forces[1];
            rRightHandSideVector[index + 2] += body_forces[2];
        }
    }

    KRATOS_CATCH("CSDSG3ThickShellElement3D4N::AddBodyForces")
}

/***********************************************************************************/
/* Public (overridden) methods                                                     */
/***********************************************************************************/

template <bool IS_COROTATIONAL>
void CSDSG3ThickShellElement3D4N<IS_COROTATIONAL>::Initialize(const ProcessInfo& rCurrentProcessInfo)
{
    KRATOS_TRY

    BuildTriangleGeometries();

    // Initialization should not be done again in a restart!
    if (!rCurrentProcessInfo[IS_RESTARTED]) {
        // Constitutive Law initialisation: 3 laws per triangle
        if (this->mConstitutiveLawVector.size() != 6)
            this->mConstitutiveLawVector.resize(6);
        this->InitializeMaterial();

        EnsureCoordinateTransformations();
    }

    KRATOS_CATCH("CSDSG3ThickShellElement3D4N::Initialize")
}

/***********************************************************************************/
/***********************************************************************************/

template <bool IS_COROTATIONAL>
void CSDSG3ThickShellElement3D4N<IS_COROTATIONAL>::InitializeMaterial()
{
    KRATOS_TRY

    BuildTriangleGeometries();

    const auto& r_props = this->GetProperties();
    if (r_props[CONSTITUTIVE_LAW] != nullptr) {
        auto N_values = Vector();
        for (IndexType point_number = 0; point_number < this->mConstitutiveLawVector.size(); ++point_number) {
            this->mConstitutiveLawVector[point_number] = r_props[CONSTITUTIVE_LAW]->Clone();
            this->mConstitutiveLawVector[point_number]->InitializeMaterial(r_props, *mpTriangleGeometries[point_number / 3], N_values);
        }
    } else {
        KRATOS_ERROR << "A constitutive law needs to be specified for the CS-DSG3 4N shell element with ID " << this->Id() << std::endl;
    }

    KRATOS_CATCH("CSDSG3ThickShellElement3D4N::InitializeMaterial")
}

/***********************************************************************************/
/***********************************************************************************/

template <bool IS_COROTATIONAL>
Element::Pointer CSDSG3ThickShellElement3D4N<IS_COROTATIONAL>::Clone(
    IndexType NewId,
    NodesArrayType const& rThisNodes
    ) const
{
    KRATOS_TRY

    typename CSDSG3ThickShellElement3D4N::Pointer p_new_elem = Kratos::make_intrusive<CSDSG3ThickShellElement3D4N>
        (NewId, this->GetGeometry().Create(rThisNodes), this->pGetProperties());
    p_new_elem->SetData(this->GetData());
    p_new_elem->Set(Flags(*this));

    // Currently selected integration methods
    p_new_elem->SetIntegrationMethod(this->mThisIntegrationMethod);

    // The vector containing the constitutive laws
    p_new_elem->SetConstitutiveLawVector(this->mConstitutiveLawVector);

    return p_new_elem;

    KRATOS_CATCH("CSDSG3ThickShellElement3D4N::Clone")
}

/***********************************************************************************/
/***********************************************************************************/

template <bool IS_COROTATIONAL>
void CSDSG3ThickShellElement3D4N<IS_COROTATIONAL>::CalculateOnIntegrationPoints(
    const Variable<double>& rVariable,
    std::vector<double>& rOutput,
    const ProcessInfo& rCurrentProcessInfo)
{
    KRATOS_TRY

    // 6 integration points: 3 per triangle
    rOutput.assign(6, 0.0);

    if (this->mConstitutiveLawVector[0]->Has(rVariable)) {
        for (IndexType iTri = 0; iTri < msTriangleNodes.size(); ++iTri) {
            for (IndexType i_point = 0; i_point < 3; ++i_point) {
                this->mConstitutiveLawVector[3 * iTri + i_point]->GetValue(rVariable, rOutput[3 * iTri + i_point]);
            }
        }
    } else {
        for (IndexType iTri = 0; iTri < msTriangleNodes.size(); ++iTri) {
            CalculateOnConstitutiveLawTriangle(rVariable, iTri, rOutput, rCurrentProcessInfo);
        }
    }

    KRATOS_CATCH("CSDSG3ThickShellElement3D4N::CalculateOnIntegrationPoints")
}

/***********************************************************************************/
/***********************************************************************************/

template <bool IS_COROTATIONAL>
void CSDSG3ThickShellElement3D4N<IS_COROTATIONAL>::CalculateOnIntegrationPoints(
    const Variable<Vector>& rVariable,
    std::vector<Vector>& rOutput,
    const ProcessInfo& rCurrentProcessInfo)
{
    KRATOS_TRY

    // 6 integration points: 3 per triangle
    rOutput.assign(6, ZeroVector(3)); // plane stress components

    if (this->mConstitutiveLawVector[0]->Has(rVariable)) {
        for (IndexType iTri = 0; iTri < msTriangleNodes.size(); ++iTri) {
            for (IndexType i_point = 0; i_point < 3; ++i_point) {
                this->mConstitutiveLawVector[3 * iTri + i_point]->GetValue(rVariable, rOutput[3 * iTri + i_point]);
            }
        }
    } else {
        for (IndexType iTri = 0; iTri < msTriangleNodes.size(); ++iTri) {
            CalculateOnConstitutiveLawTriangle(rVariable, iTri, rOutput, rCurrentProcessInfo);
        }
    }

    KRATOS_CATCH("CSDSG3ThickShellElement3D4N::CalculateOnIntegrationPoints")
}

/***********************************************************************************/
/***********************************************************************************/

template <bool IS_COROTATIONAL>
void CSDSG3ThickShellElement3D4N<IS_COROTATIONAL>::CalculateOnIntegrationPoints(
    const Variable<Matrix>& rVariable,
    std::vector<Matrix>& rOutput,
    const ProcessInfo& rCurrentProcessInfo)
{
    KRATOS_TRY

    // 6 integration points: 3 per triangle
    rOutput.assign(6, ZeroMatrix(3, 3)); // plane stress components

    if (this->mConstitutiveLawVector[0]->Has(rVariable)) {
        for (IndexType iTri = 0; iTri < msTriangleNodes.size(); ++iTri) {
            for (IndexType i_point = 0; i_point < 3; ++i_point) {
                this->mConstitutiveLawVector[3 * iTri + i_point]->GetValue(rVariable, rOutput[3 * iTri + i_point]);
            }
        }
    } else {
        for (IndexType iTri = 0; iTri < msTriangleNodes.size(); ++iTri) {
            CalculateOnConstitutiveLawTriangle(rVariable, iTri, rOutput, rCurrentProcessInfo);
        }
    }

    if (rVariable == SHELL_FORCE || rVariable == SHELL_MOMENT || rVariable == SHELL_SHEAR ||
        rVariable == SHELL_STRESS_TOP_SURFACE || rVariable == SHELL_STRESS_BOTTOM_SURFACE ||
        rVariable == SHELL_STRESS_MIDDLE_SURFACE) {
        // In these cases we need to rotate the gen. stress tensor to the global coordinate system
        for (IndexType iTri = 0; iTri < msTriangleNodes.size(); ++iTri) {
            if constexpr (is_corotational) {
                MatrixType rotation_matrix(3, 3);
                auto& r_ct = *mpTriangleCoordinateTransformations[iTri];
                const auto LCS = r_ct.CreateLocalCoordinateSystem();
                LCS.ComputeTotalRotationMatrix(rotation_matrix);
                for (IndexType i_point = 0; i_point < 3; ++i_point) {
                    this->template RotateTensorToGlobal<MatrixType>(rOutput[3 * iTri + i_point], rotation_matrix);
                }
            } else {
                bounded_3_matrix rotation_matrix;
                GetTriangleRotationMatrix(rotation_matrix, iTri, true);
                for (IndexType i_point = 0; i_point < 3; ++i_point) {
                    this->template RotateTensorToGlobal<bounded_3_matrix>(rOutput[3 * iTri + i_point], rotation_matrix);
                }
            }
        }
    }

    KRATOS_CATCH("CSDSG3ThickShellElement3D4N::CalculateOnIntegrationPoints")
}

/***********************************************************************************/
/***********************************************************************************/

template <bool IS_COROTATIONAL>
void CSDSG3ThickShellElement3D4N<IS_COROTATIONAL>::CalculateOnIntegrationPoints(
    const Variable<array_1d<double, 3>>& rVariable,
    std::vector<array_1d<double, 3>>& rOutput,
    const ProcessInfo& rCurrentProcessInfo)
{
    KRATOS_TRY

    // 6 integration points: 3 per triangle
    rOutput.assign(6, ZeroVector(3)); // plane stress components

    if (rVariable == LOCAL_AXIS_1 || rVariable == LOCAL_AXIS_2 || rVariable == LOCAL_AXIS_3) {
        IndexType axis_index = 0;
        if (rVariable == LOCAL_AXIS_2) {
            axis_index = 1;
        } else if (rVariable == LOCAL_AXIS_3) {
            axis_index = 2;
        }
        for (IndexType iTri = 0; iTri < msTriangleNodes.size(); ++iTri) {
            bounded_3_matrix rotation_matrix;
            GetTriangleRotationMatrix(rotation_matrix, iTri, true);
            for (IndexType i_point = 0; i_point < 3; ++i_point) {
                noalias(rOutput[3 * iTri + i_point]) = row(rotation_matrix, axis_index);
            }
        }
    }

    KRATOS_CATCH("CSDSG3ThickShellElement3D4N::CalculateOnIntegrationPoints")
}

/***********************************************************************************/
/***********************************************************************************/

template <bool IS_COROTATIONAL>
void CSDSG3ThickShellElement3D4N<IS_COROTATIONAL>::CalculateLocalSystem(
    MatrixType& rLHS,
    VectorType& rRHS,
    const ProcessInfo& rProcessInfo
    )
{
    KRATOS_TRY

    const auto& r_quad_geometry = this->GetGeometry();
    const IndexType system_size = r_quad_geometry.PointsNumber() * this->GetDoFsPerNode();

    if (rLHS.size1() != system_size || rLHS.size2() != system_size)
        rLHS.resize(system_size, system_size, false);
    rLHS.clear();

    if (rRHS.size() != system_size)
        rRHS.resize(system_size, false);
    rRHS.clear();

    MatrixType triangle_LHS(18, 18);
    VectorType triangle_RHS(18);
    for (IndexType iTri = 0; iTri < msTriangleNodes.size(); ++iTri) {
        CalculateTriangleSystem(triangle_LHS, triangle_RHS, iTri, true, true, rProcessInfo);
        ScatterTriangleLHS(rLHS, triangle_LHS, iTri);
        ScatterTriangleRHS(rRHS, triangle_RHS, iTri);
    }

    AddBodyForces(rRHS);

    KRATOS_CATCH("CSDSG3ThickShellElement3D4N::CalculateLocalSystem")
}

/***********************************************************************************/
/***********************************************************************************/

template <bool IS_COROTATIONAL>
void CSDSG3ThickShellElement3D4N<IS_COROTATIONAL>::CalculateLeftHandSide(
    MatrixType& rLHS,
    const ProcessInfo& rProcessInfo
    )
{
    KRATOS_TRY

    const auto& r_quad_geometry = this->GetGeometry();
    const IndexType system_size = r_quad_geometry.PointsNumber() * this->GetDoFsPerNode();

    if (rLHS.size1() != system_size || rLHS.size2() != system_size)
        rLHS.resize(system_size, system_size, false);
    rLHS.clear();

    MatrixType triangle_LHS(18, 18);
    VectorType triangle_RHS(18);
    for (IndexType iTri = 0; iTri < msTriangleNodes.size(); ++iTri) {
        CalculateTriangleSystem(triangle_LHS, triangle_RHS, iTri, true, false, rProcessInfo);
        ScatterTriangleLHS(rLHS, triangle_LHS, iTri);
    }

    KRATOS_CATCH("CSDSG3ThickShellElement3D4N::CalculateLeftHandSide")
}

/***********************************************************************************/
/***********************************************************************************/

template <bool IS_COROTATIONAL>
void CSDSG3ThickShellElement3D4N<IS_COROTATIONAL>::CalculateRightHandSide(
    VectorType& rRHS,
    const ProcessInfo& rProcessInfo
    )
{
    KRATOS_TRY

    const auto& r_quad_geometry = this->GetGeometry();
    const IndexType system_size = r_quad_geometry.PointsNumber() * this->GetDoFsPerNode();

    if (rRHS.size() != system_size)
        rRHS.resize(system_size, false);
    rRHS.clear();

    MatrixType triangle_LHS(18, 18);
    VectorType triangle_RHS(18);
    for (IndexType iTri = 0; iTri < msTriangleNodes.size(); ++iTri) {
        CalculateTriangleSystem(triangle_LHS, triangle_RHS, iTri, false, true, rProcessInfo);
        ScatterTriangleRHS(rRHS, triangle_RHS, iTri);
    }

    AddBodyForces(rRHS);

    KRATOS_CATCH("CSDSG3ThickShellElement3D4N::CalculateRightHandSide")
}

/***********************************************************************************/
/***********************************************************************************/

template <bool IS_COROTATIONAL>
void CSDSG3ThickShellElement3D4N<IS_COROTATIONAL>::InitializeSolutionStep(const ProcessInfo& rCurrentProcessInfo)
{
    KRATOS_TRY

    bool required = false;
    for (IndexType point_number = 0; point_number < this->mConstitutiveLawVector.size(); ++point_number) {
        if (this->mConstitutiveLawVector[point_number]->RequiresInitializeMaterialResponse()) {
            required = true;
            break;
        }
    }
    if (required) {
        for (IndexType iTri = 0; iTri < msTriangleNodes.size(); ++iTri) {
            CalculateTriangleMaterialResponse(iTri, rCurrentProcessInfo, true);
        }
    }

    if constexpr (is_corotational) {
        for (IndexType iTri = 0; iTri < msTriangleNodes.size(); ++iTri) {
            mpTriangleCoordinateTransformations[iTri]->InitializeSolutionStep();
        }
    }

    KRATOS_CATCH("CSDSG3ThickShellElement3D4N::InitializeSolutionStep")
}

/***********************************************************************************/
/***********************************************************************************/

template <bool IS_COROTATIONAL>
void CSDSG3ThickShellElement3D4N<IS_COROTATIONAL>::FinalizeSolutionStep(const ProcessInfo& rCurrentProcessInfo)
{
    KRATOS_TRY

    bool required = false;
    for (IndexType point_number = 0; point_number < this->mConstitutiveLawVector.size(); ++point_number) {
        if (this->mConstitutiveLawVector[point_number]->RequiresFinalizeMaterialResponse()) {
            required = true;
            break;
        }
    }
    if (required) {
        for (IndexType iTri = 0; iTri < msTriangleNodes.size(); ++iTri) {
            CalculateTriangleMaterialResponse(iTri, rCurrentProcessInfo, false);
        }
    }

    if constexpr (is_corotational) {
        for (IndexType iTri = 0; iTri < msTriangleNodes.size(); ++iTri) {
            mpTriangleCoordinateTransformations[iTri]->FinalizeSolutionStep();
        }
    }

    KRATOS_CATCH("CSDSG3ThickShellElement3D4N::FinalizeSolutionStep")
}

/***********************************************************************************/
/***********************************************************************************/

template <bool IS_COROTATIONAL>
void CSDSG3ThickShellElement3D4N<IS_COROTATIONAL>::FinalizeNonLinearIteration(const ProcessInfo& rCurrentProcessInfo)
{
    KRATOS_TRY

    if constexpr (is_corotational) {
        for (IndexType iTri = 0; iTri < msTriangleNodes.size(); ++iTri) {
            mpTriangleCoordinateTransformations[iTri]->FinalizeNonLinearIteration();
        }
    }

    KRATOS_CATCH("CSDSG3ThickShellElement3D4N::FinalizeNonLinearIteration")
}

/***********************************************************************************/
/***********************************************************************************/

template <bool IS_COROTATIONAL>
int CSDSG3ThickShellElement3D4N<IS_COROTATIONAL>::Check(
    const ProcessInfo& rCurrentProcessInfo) const
{
    KRATOS_TRY

    const auto& r_props = this->GetProperties();
    const auto& r_quad_geometry = this->GetGeometry();
    KRATOS_ERROR_IF_NOT(this->mConstitutiveLawVector[0]->GetStrainSize() == 8) << "The constitutive law used is not suitable for shell calculations, the StrainSize is NOT 8..." << std::endl;
    KRATOS_ERROR_IF_NOT(r_quad_geometry.PointsNumber() == 4) << "The CSDSG3ThickShellElement3D4N needs a 4 noded quadrilateral, element " << this->Id() << std::endl;
    KRATOS_ERROR_IF_NOT(r_props.Has(THICKNESS)) << "THICKNESS not provided for CSDSG3ThickShellElement3D4N " << this->Id() << std::endl;
    KRATOS_ERROR_IF_NOT(r_props.GetValue(THICKNESS) > 0.0) << "Wrong value for THICKNESS in the CSDSG3ThickShellElement3D4N " << this->Id() << std::endl;

    // The constitutive laws are initialized with a triangle geometry, so we check against the same one
    const Triangle3D3<NodeType> triangle_geometry(
        r_quad_geometry.pGetPoint(msTriangleNodes[0][0]),
        r_quad_geometry.pGetPoint(msTriangleNodes[0][1]),
        r_quad_geometry.pGetPoint(msTriangleNodes[0][2]));

    return this->mConstitutiveLawVector[0]->Check(r_props, triangle_geometry, rCurrentProcessInfo);

    KRATOS_CATCH("CSDSG3ThickShellElement3D4N::Check")
}

/***********************************************************************************/
/***********************************************************************************/

template <bool IS_COROTATIONAL>
void CSDSG3ThickShellElement3D4N<IS_COROTATIONAL>::CalculateMassMatrix(
    MatrixType& rMassMatrix,
    const ProcessInfo& rCurrentProcessInfo)
{
    KRATOS_TRY

    const auto& r_quad_geometry = this->GetGeometry();
    const IndexType dofs_per_node = this->GetDoFsPerNode();
    const IndexType system_size = r_quad_geometry.PointsNumber() * dofs_per_node;

    if (rMassMatrix.size1() != system_size || rMassMatrix.size2() != system_size)
        rMassMatrix.resize(system_size, system_size, false);
    rMassMatrix.clear();

    const auto& r_props = this->GetProperties();
    const bool compute_lumped_mass_matrix = StructuralMechanicsElementUtilities::ComputeLumpedMassMatrix(r_props, rCurrentProcessInfo);

    double density = 0.0;
    if (r_props.Has(DENSITY)) {
        density = r_props[DENSITY];
    } else {
        // In composite shells the density is to be retrieved from the CL
        this->mConstitutiveLawVector[0]->GetValue(DENSITY, density);
        KRATOS_ERROR_IF(density <= 0.0) << "DENSITY is null as far as the shell CL is concerned... Please implement the GetValue(DENSITY) " << std::endl;
    }
    const double thickness = r_props[THICKNESS];

    if (compute_lumped_mass_matrix) { // Lumped: 1/3 of the mass of each triangle to its own nodes
        for (IndexType iTri = 0; iTri < msTriangleNodes.size(); ++iTri) {
            const auto& r_tri_nodes = msTriangleNodes[iTri];
            const array_3 edge_12 = r_quad_geometry[r_tri_nodes[1]].GetInitialPosition() - r_quad_geometry[r_tri_nodes[0]].GetInitialPosition();
            const array_3 edge_13 = r_quad_geometry[r_tri_nodes[2]].GetInitialPosition() - r_quad_geometry[r_tri_nodes[0]].GetInitialPosition();
            const double tri_area = 0.5 * norm_2(MathUtils<double>::CrossProduct(edge_12, edge_13));
            const double nodal_mass = density * thickness * tri_area / 3.0;

            for (IndexType i = 0; i < r_tri_nodes.size(); ++i) {
                const IndexType index = r_tri_nodes[i] * dofs_per_node;
                rMassMatrix(index, index) += nodal_mass;
                rMassMatrix(index + 1, index + 1) += nodal_mass;
                rMassMatrix(index + 2, index + 2) += nodal_mass;
            }
        }
    } else { // Consistent mass matrix, triangle by triangle (Felippa plane stress CST pattern)
        const double factor = thickness * thickness / 12.0;
        MatrixType triangle_mass(18, 18);

        for (IndexType iTri = 0; iTri < msTriangleNodes.size(); ++iTri) {
            const auto& r_tri_nodes = msTriangleNodes[iTri];
            const array_3 edge_12 = r_quad_geometry[r_tri_nodes[1]].GetInitialPosition() - r_quad_geometry[r_tri_nodes[0]].GetInitialPosition();
            const array_3 edge_13 = r_quad_geometry[r_tri_nodes[2]].GetInitialPosition() - r_quad_geometry[r_tri_nodes[0]].GetInitialPosition();
            const double tri_area = 0.5 * norm_2(MathUtils<double>::CrossProduct(edge_12, edge_13));

            triangle_mass.resize(18, 18, false);
            triangle_mass.clear();

            for (IndexType row = 0; row < 18; row++) {
                if (row % 6 < 3) { // Translational entry
                    for (IndexType col = 0; col < 3; col++) {
                        triangle_mass(row, 6 * col + row % 6) = 1.0;
                    }
                } else { // Rotational entry
                    for (IndexType col = 0; col < 3; col++) {
                        triangle_mass(row, 6 * col + row % 6) = factor;
                    }
                }
                // Diagonal entry
                triangle_mass(row, row) *= 2.0;
            }
            triangle_mass *= thickness * density * tri_area / 12.0;

            ScatterTriangleLHS(rMassMatrix, triangle_mass, iTri);
        }
    }

    KRATOS_CATCH("CSDSG3ThickShellElement3D4N::CalculateMassMatrix")
}

/***********************************************************************************/
/* Serialization                                                                   */
/***********************************************************************************/

template <bool IS_COROTATIONAL>
void CSDSG3ThickShellElement3D4N<IS_COROTATIONAL>::save(
    Serializer& rSerializer) const
{
    KRATOS_SERIALIZE_SAVE_BASE_CLASS(rSerializer, BaseType);
    if constexpr (is_corotational) {
        rSerializer.save("pTriangleCoordinateTransformation0", mpTriangleCoordinateTransformations[0]);
        rSerializer.save("pTriangleCoordinateTransformation1", mpTriangleCoordinateTransformations[1]);
    }
}

/***********************************************************************************/
/***********************************************************************************/

template <bool IS_COROTATIONAL>
void CSDSG3ThickShellElement3D4N<IS_COROTATIONAL>::load(
    Serializer& rSerializer)
{
    KRATOS_SERIALIZE_LOAD_BASE_CLASS(rSerializer, BaseType);
    if constexpr (is_corotational) {
        rSerializer.load("pTriangleCoordinateTransformation0", mpTriangleCoordinateTransformations[0]);
        rSerializer.load("pTriangleCoordinateTransformation1", mpTriangleCoordinateTransformations[1]);
    }

    // The triangle geometries are not serialized: they are (re)built from the element nodes
    BuildTriangleGeometries();
    if constexpr (is_corotational) {
        EnsureCoordinateTransformations();
    }
}

/***********************************************************************************/
/***********************************************************************************/

// Either corotational or linear
template class CSDSG3ThickShellElement3D4N<true>;
template class CSDSG3ThickShellElement3D4N<false>;

} // Namespace Kratos
