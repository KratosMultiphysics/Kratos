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

// System includes
#include <cmath>
#include <algorithm>

// Application includes
#include "bcn_thick_shell_element_3D3N.h"
#include "structural_mechanics_application_variables.h"
#include "custom_utilities/EICR.hpp"
#include "custom_utilities/structural_mechanics_element_utilities.h"
#include "utilities/math_utils.h"

namespace Kratos
{

/***********************************************************************************/
/***********************************************************************************/

template <bool IS_COROTATIONAL>
void BCNThickShellElement3D3N<IS_COROTATIONAL>::Initialize(
    const ProcessInfo& rCurrentProcessInfo)
{
    KRATOS_TRY

    if (!rCurrentProcessInfo[IS_RESTARTED]) {
        const auto& r_geometry = GetGeometry();
        const auto& r_integration_points = r_geometry.IntegrationPoints(mThisIntegrationMethod);

        if (mConstitutiveLawVector.size() != r_integration_points.size()) {
            mConstitutiveLawVector.resize(r_integration_points.size());
        }
        InitializeMaterial();

        if constexpr (is_corotational) {
            mpCoordinateTransformation =
                Kratos::make_unique<ShellT3_CorotationalCoordinateTransformation>(pGetGeometry());
            mpCoordinateTransformation->Initialize();
        }
    }

    KRATOS_CATCH("BCNThickShellElement3D3N::Initialize")
}

/***********************************************************************************/
/***********************************************************************************/

template <bool IS_COROTATIONAL>
void BCNThickShellElement3D3N<IS_COROTATIONAL>::InitializeMaterial()
{
    KRATOS_TRY

    const auto& r_properties = GetProperties();
    const auto& r_geometry = GetGeometry();

    if (r_properties[CONSTITUTIVE_LAW] != nullptr) {
        const auto& r_props_N = r_geometry.ShapeFunctionsValues(mThisIntegrationMethod);
        Vector N_values(NumNodes);
        for (IndexType point_number = 0; point_number < mConstitutiveLawVector.size(); ++point_number) {
            noalias(N_values) = row(r_props_N, point_number);
            mConstitutiveLawVector[point_number] = r_properties[CONSTITUTIVE_LAW]->Clone();
            mConstitutiveLawVector[point_number]->InitializeMaterial(r_properties, r_geometry, N_values);
        }
    } else {
        KRATOS_ERROR << "A constitutive law needs to be specified for BCNThickShellElement3D3N with ID "
                     << this->Id() << std::endl;
    }

    KRATOS_CATCH("BCNThickShellElement3D3N::InitializeMaterial")
}

/***********************************************************************************/
/***********************************************************************************/

template <bool IS_COROTATIONAL>
Element::Pointer BCNThickShellElement3D3N<IS_COROTATIONAL>::Clone(
    IndexType NewId,
    NodesArrayType const& rThisNodes) const
{
    KRATOS_TRY

    auto p_new_elem = Kratos::make_intrusive<BCNThickShellElement3D3N>(
        NewId, GetGeometry().Create(rThisNodes), pGetProperties());
    p_new_elem->SetData(this->GetData());
    p_new_elem->Set(Flags(*this));
    p_new_elem->SetIntegrationMethod(mThisIntegrationMethod);

    std::vector<ConstitutiveLaw::Pointer> cloned_cls(mConstitutiveLawVector.size());
    for (IndexType i = 0; i < mConstitutiveLawVector.size(); ++i) {
        if (mConstitutiveLawVector[i] != nullptr) {
            cloned_cls[i] = mConstitutiveLawVector[i]->Clone();
        }
    }
    p_new_elem->SetConstitutiveLawVector(cloned_cls);

    return p_new_elem;

    KRATOS_CATCH("BCNThickShellElement3D3N::Clone")
}

/***********************************************************************************/
/***********************************************************************************/

template <bool IS_COROTATIONAL>
void BCNThickShellElement3D3N<IS_COROTATIONAL>::EquationIdVector(
    EquationIdVectorType& rResult,
    const ProcessInfo& /*rCurrentProcessInfo*/) const
{
    KRATOS_TRY

    const auto& r_geometry = GetGeometry();
    if (rResult.size() != SystemSize) {
        rResult.resize(SystemSize, false);
    }

    const IndexType xpos = r_geometry[0].GetDofPosition(DISPLACEMENT_X);
    const IndexType rot_pos = r_geometry[0].GetDofPosition(ROTATION_X);

    IndexType local_index = 0;
    for (IndexType i = 0; i < NumNodes; ++i) {
        rResult[local_index++] = r_geometry[i].GetDof(DISPLACEMENT_X, xpos).EquationId();
        rResult[local_index++] = r_geometry[i].GetDof(DISPLACEMENT_Y, xpos + 1).EquationId();
        rResult[local_index++] = r_geometry[i].GetDof(DISPLACEMENT_Z, xpos + 2).EquationId();
        rResult[local_index++] = r_geometry[i].GetDof(ROTATION_X, rot_pos).EquationId();
        rResult[local_index++] = r_geometry[i].GetDof(ROTATION_Y, rot_pos + 1).EquationId();
        rResult[local_index++] = r_geometry[i].GetDof(ROTATION_Z, rot_pos + 2).EquationId();
    }

    KRATOS_CATCH("BCNThickShellElement3D3N::EquationIdVector")
}

/***********************************************************************************/
/***********************************************************************************/

template <bool IS_COROTATIONAL>
void BCNThickShellElement3D3N<IS_COROTATIONAL>::GetDofList(
    DofsVectorType& rElementalDofList,
    const ProcessInfo& /*rCurrentProcessInfo*/) const
{
    KRATOS_TRY

    const auto& r_geometry = GetGeometry();
    rElementalDofList.resize(SystemSize);

    const IndexType xpos = r_geometry[0].GetDofPosition(DISPLACEMENT_X);
    const IndexType rot_pos = r_geometry[0].GetDofPosition(ROTATION_X);

    IndexType index = 0;
    for (IndexType i = 0; i < NumNodes; ++i) {
        rElementalDofList[index++] = r_geometry[i].pGetDof(DISPLACEMENT_X, xpos);
        rElementalDofList[index++] = r_geometry[i].pGetDof(DISPLACEMENT_Y, xpos + 1);
        rElementalDofList[index++] = r_geometry[i].pGetDof(DISPLACEMENT_Z, xpos + 2);
        rElementalDofList[index++] = r_geometry[i].pGetDof(ROTATION_X, rot_pos);
        rElementalDofList[index++] = r_geometry[i].pGetDof(ROTATION_Y, rot_pos + 1);
        rElementalDofList[index++] = r_geometry[i].pGetDof(ROTATION_Z, rot_pos + 2);
    }

    KRATOS_CATCH("BCNThickShellElement3D3N::GetDofList")
}

/***********************************************************************************/
/* Symmetric 12-Point Dunavant Quadrature (Exact up to Polynomial Degree 6)        */
/***********************************************************************************/

template <bool IS_COROTATIONAL>
const std::array<typename BCNThickShellElement3D3N<IS_COROTATIONAL>::TriangleQuadraturePoint, 12>&
BCNThickShellElement3D3N<IS_COROTATIONAL>::GetDunavant12Quadrature()
{
    static constexpr double a1 = 0.06308901449150223;
    static constexpr double w1 = 0.5 * 0.05084490637020682;
    static constexpr double a2 = 0.24928674517091042;
    static constexpr double w2 = 0.5 * 0.11678627572637936;
    static constexpr double b1 = 0.05314504984481695;
    static constexpr double b2 = 0.31035245103378441;
    static constexpr double b3 = 1.0 - b1 - b2;
    static constexpr double w3 = 0.5 * 0.08285107561837358;

    static const std::array<TriangleQuadraturePoint, 12> s_points = {{
        {a1, a1, w1}, {1.0 - 2.0 * a1, a1, w1}, {a1, 1.0 - 2.0 * a1, w1},
        {a2, a2, w2}, {1.0 - 2.0 * a2, a2, w2}, {a2, 1.0 - 2.0 * a2, w2},
        {b1, b2, w3}, {b2, b1, w3}, {b1, b3, w3},
        {b3, b1, w3}, {b2, b3, w3}, {b3, b2, w3}
    }};

    return s_points;
}

/***********************************************************************************/
/* 1D Kratos LinearTimoshenkoBeamElement2D2N Shape Functions (Finite & Infinite)   */
/***********************************************************************************/

template <bool IS_COROTATIONAL>
void BCNThickShellElement3D3N<IS_COROTATIONAL>::GetBeamShapeFunctionsValues(
    array_1d<double, 4>& rN,
    const double Length,
    const double Phi,
    const bool IsInfinitePhi,
    const double xi)
{
    const double xi_sq = xi * xi;
    if (IsInfinitePhi) {
        rN[0] = 0.5 * (1.0 - xi);
        rN[1] = 0.125 * Length * (1.0 - xi_sq);
        rN[2] = 0.5 * (1.0 + xi);
        rN[3] = -0.125 * Length * (1.0 - xi_sq);
        return;
    }

    const double one_plus_phi = 1.0 + Phi;
    const double inv_4_op = 1.0 / (4.0 * one_plus_phi);
    const double inv_8_op = 0.5 * inv_4_op;

    rN[0] = (xi - 1.0) * (xi + xi_sq - 2.0 * one_plus_phi) * inv_4_op;
    rN[1] = (1.0 - xi_sq) * (1.0 - xi + Phi) * Length * inv_8_op;
    rN[2] = (1.0 + xi) * (xi - xi_sq + 2.0 * one_plus_phi) * inv_4_op;
    rN[3] = (xi_sq - 1.0) * (1.0 + xi + Phi) * Length * inv_8_op;
}

/***********************************************************************************/
/***********************************************************************************/

template <bool IS_COROTATIONAL>
void BCNThickShellElement3D3N<IS_COROTATIONAL>::GetBeamFirstDerivativesValues(
    array_1d<double, 4>& rdN_ds,
    const double Length,
    const double Phi,
    const bool IsInfinitePhi,
    const double xi)
{
    if (IsInfinitePhi) {
        rdN_ds[0] = -1.0 / Length;
        rdN_ds[1] = -0.5 * xi;
        rdN_ds[2] =  1.0 / Length;
        rdN_ds[3] =  0.5 * xi;
        return;
    }

    const double one_plus_phi = 1.0 + Phi;
    const double xi_sq = xi * xi;
    const double inv_4_op = 1.0 / (4.0 * one_plus_phi);

    rdN_ds[0] = (-6.0 + 6.0 * xi_sq - 4.0 * Phi) * inv_4_op / Length;
    rdN_ds[1] = (-1.0 + 3.0 * xi_sq - 2.0 * xi * one_plus_phi) * inv_4_op;
    rdN_ds[2] = ( 6.0 - 6.0 * xi_sq + 4.0 * Phi) * inv_4_op / Length;
    rdN_ds[3] = (-1.0 + 3.0 * xi_sq + 2.0 * xi * one_plus_phi) * inv_4_op;
}

/***********************************************************************************/
/***********************************************************************************/

template <bool IS_COROTATIONAL>
void BCNThickShellElement3D3N<IS_COROTATIONAL>::GetBeamNThetaValues(
    array_1d<double, 4>& rN_theta,
    const double Length,
    const double Phi,
    const bool IsInfinitePhi,
    const double xi)
{
    if (IsInfinitePhi) {
        rN_theta[0] = 0.0;
        rN_theta[1] = 0.5 * (1.0 - xi);
        rN_theta[2] = 0.0;
        rN_theta[3] = 0.5 * (1.0 + xi);
        return;
    }

    const double one_plus_phi = 1.0 + Phi;
    const double xi_sq = xi * xi;
    const double inv_2_op_L = 1.0 / (2.0 * one_plus_phi * Length);
    const double inv_4_op = 1.0 / (4.0 * one_plus_phi);

    rN_theta[0] = (3.0 * xi_sq - 3.0) * inv_2_op_L;
    rN_theta[1] = (xi - 1.0) * (1.0 + 3.0 * xi - 2.0 * Phi) * inv_4_op;
    rN_theta[2] = (3.0 - 3.0 * xi_sq) * inv_2_op_L;
    rN_theta[3] = (1.0 + xi) * (3.0 * xi - 1.0 + 2.0 * Phi) * inv_4_op;
}

/***********************************************************************************/
/* 2D Barycentric (Area) Coordinates & Constant Affine Jacobian                    */
/***********************************************************************************/

template <bool IS_COROTATIONAL>
void BCNThickShellElement3D3N<IS_COROTATIONAL>::CoordinatesShapeFunctions(
    array_1d<double, 3>& rN,
    const double xi,
    const double eta)
{
    rN[0] = 1.0 - xi - eta;
    rN[1] = xi;
    rN[2] = eta;
}

/***********************************************************************************/
/***********************************************************************************/

template <bool IS_COROTATIONAL>
void BCNThickShellElement3D3N<IS_COROTATIONAL>::CoordinatesShapeFunctionsDerivatives(
    BoundedMatrix<double, 2, 3>& rdN)
{
    rdN(0, 0) = -1.0;
    rdN(0, 1) =  1.0;
    rdN(0, 2) =  0.0;

    rdN(1, 0) = -1.0;
    rdN(1, 1) =  0.0;
    rdN(1, 2) =  1.0;
}

/***********************************************************************************/
/***********************************************************************************/

template <bool IS_COROTATIONAL>
void BCNThickShellElement3D3N<IS_COROTATIONAL>::CalculateJacobianInverse(
    const std::array<array_3, 3>& rLocalCoords,
    bounded_2_matrix& rInvJ,
    double& rDetJ) const
{
    KRATOS_TRY

    const double dx_dxi  = rLocalCoords[1][0] - rLocalCoords[0][0];
    const double dx_deta = rLocalCoords[2][0] - rLocalCoords[0][0];
    const double dy_dxi  = rLocalCoords[1][1] - rLocalCoords[0][1];
    const double dy_deta = rLocalCoords[2][1] - rLocalCoords[0][1];

    rDetJ = dx_dxi * dy_deta - dx_deta * dy_dxi; // detJ = 2 * Area
    KRATOS_ERROR_IF(std::abs(rDetJ) < 1.0e-15)
        << "Singular Jacobian determinant (" << rDetJ << ") on BCNThickShellElement3D3N #"
        << this->Id() << std::endl;

    const double inv_det = 1.0 / rDetJ;
    rInvJ(0, 0) =  dy_deta * inv_det;
    rInvJ(0, 1) = -dy_dxi  * inv_det;
    rInvJ(1, 0) = -dx_deta * inv_det;
    rInvJ(1, 1) =  dx_dxi  * inv_det;

    KRATOS_CATCH("BCNThickShellElement3D3N::CalculateJacobianInverse")
}

/***********************************************************************************/
/* Precomputation of Edge-Beam Barycentric Bubbles & Covariant Edge Shears         */
/***********************************************************************************/

template <bool IS_COROTATIONAL>
double BCNThickShellElement3D3N<IS_COROTATIONAL>::GetNodalArea(const IndexType NodeIndex) const
{
    // NODAL_AREA may be registered as historical (CalculateNodalAreaProcess template flag)
    // or non-historical; it is assembled and synced, hence shared by all incident elements.
    const auto& r_node = this->GetGeometry()[NodeIndex];
    if (r_node.SolutionStepsDataHas(NODAL_AREA)) {
        return r_node.FastGetSolutionStepValue(NODAL_AREA);
    } else if (r_node.Has(NODAL_AREA)) {
        return r_node.GetValue(NODAL_AREA);
    }
    return 0.0;
}

template <bool IS_COROTATIONAL>
void BCNThickShellElement3D3N<IS_COROTATIONAL>::InitializeEdgeBeamData(
    const std::array<array_3, 3>& rLocalCoords,
    const ProcessInfo& rProcessInfo,
    EdgeBeamData& rData) const
{
    KRATOS_TRY

    const auto& r_props = GetProperties();
    double t = 0.0;
    if (r_props.Has(THICKNESS)) {
        t = r_props[THICKNESS];
    } else {
        mConstitutiveLawVector[0]->GetValue(THICKNESS, t);
    }
    KRATOS_ERROR_IF(t <= 0.0)
        << "Invalid or missing THICKNESS in BCNThickShellElement3D3N #" << this->Id() << std::endl;

    double phi_numerator = 0.0; // 12 * D / (k_s * G * t)
    double poisson_ratio = -1.0; // kept for the membrane Phi scale; < 0 => not available
    if (HasMaterialProperty(YOUNG_MODULUS, r_props) && HasMaterialProperty(POISSON_RATIO, r_props)) {
        const double E = GetMaterialProperty<double>(YOUNG_MODULUS, r_props);
        const double nu = GetMaterialProperty<double>(POISSON_RATIO, r_props);
        poisson_ratio = nu;
        const double G = E / (2.0 * (1.0 + nu));
        const double D = E * t * t * t / (12.0 * (1.0 - nu * nu));
        const double shear_rigidity = DefaultShearCorrectionFactor * G * t;
        phi_numerator = 12.0 * D / shear_rigidity;
        rData.DrillStiffness = DefaultDrillFactor * G * t;
    } else {
        // State-free fallback for general orthotropic / composite shell constitutive laws
        const IndexType strain_size = GetStrainSize();
        ConstitutiveLaw::Parameters cl_params(GetGeometry(), r_props, rProcessInfo);
        auto& r_opts = cl_params.GetOptions();
        r_opts.Set(ConstitutiveLaw::COMPUTE_STRESS, true);
        r_opts.Set(ConstitutiveLaw::COMPUTE_CONSTITUTIVE_TENSOR, true);
        r_opts.Set(ConstitutiveLaw::USE_ELEMENT_PROVIDED_STRAIN, true);

        VectorType zero_strain = ZeroVector(strain_size);
        VectorType dummy_stress = ZeroVector(strain_size);
        MatrixType D_cl = ZeroMatrix(strain_size, strain_size);
        cl_params.SetStrainVector(zero_strain);
        cl_params.SetStressVector(dummy_stress);
        cl_params.SetConstitutiveMatrix(D_cl);

        auto p_temp_cl = mConstitutiveLawVector[0]->Clone();
        p_temp_cl->CalculateMaterialResponseCauchy(cl_params);

        const double D_eq = 0.5 * (D_cl(3, 3) + D_cl(4, 4));
        const double S_eq = std::max(0.5 * (D_cl(6, 6) + D_cl(7, 7)), 1.0e-12);
        phi_numerator = 12.0 * D_eq / S_eq;
        rData.DrillStiffness = DefaultDrillFactor * D_cl(2, 2);
    }

    // Thickness-free scale factor for the membrane slenderness: E/(k_s*G) = 2(1+nu)/k_s.
    // Falls back to DefaultMembranePhiScale for constitutive laws without explicit nu.
    const double mem_phi_scale = (poisson_ratio >= 0.0)
        ? 2.0 * (1.0 + poisson_ratio) / DefaultShearCorrectionFactor
        : DefaultMembranePhiScale;

    rData.Cu_even.clear();
    rData.Cu_odd.clear();
    rData.Cv_even.clear();
    rData.Cv_odd.clear();
    rData.Cthz_bub.clear();
    rData.Cw_even.clear();
    rData.Cw_odd.clear();
    rData.Cx_bub.clear();
    rData.Cy_bub.clear();
    rData.Ns_edge.clear();

    // Twice the reference-area |cross(x1-x0, x2-x0)|, used for the edge-altitude fallback
    const double area2 = std::abs(
        (rLocalCoords[1][0] - rLocalCoords[0][0]) * (rLocalCoords[2][1] - rLocalCoords[0][1]) -
        (rLocalCoords[2][0] - rLocalCoords[0][0]) * (rLocalCoords[1][1] - rLocalCoords[0][1]));

    // Reads NODAL_H (e.g. from FindNodalHProcess) whether it was registered as historical
    // or non-historical; returns false when absent or not a usable positive size.
    auto read_nodal_h = [](const Node& rNode, double& rH) -> bool {
        if (rNode.SolutionStepsDataHas(NODAL_H)) {
            rH = rNode.FastGetSolutionStepValue(NODAL_H);
        } else if (rNode.Has(NODAL_H)) {
            rH = rNode.GetValue(NODAL_H);
        } else {
            return false;
        }
        return rH > 0.0 && rH < 1.0e30;
    };

    constexpr std::array<std::pair<IndexType, IndexType>, 3> edges = {{
        {0, 1}, {1, 2}, {2, 0}
    }};

    BoundedMatrix<double, 4, 18> Tm_b;
    BoundedMatrix<double, 4, 18> Tp_b;
    array_1d<double, 4> Nu_n0, dNu_nds0, Nthz_0;
    array_1d<double, 4> Nw_0, dNw_ds0, Nth_0;
    array_1d<double, 4> cun_even_1d, cun_odd_1d, cthz_1d;
    array_1d<double, 4> cw_even_1d, cw_odd_1d, cth_1d, ns_1d;

    for (IndexType k = 0; k < 3; ++k) {
        const IndexType i = edges[k].first;
        const IndexType j = edges[k].second;

        const double dx = rLocalCoords[j][0] - rLocalCoords[i][0];
        const double dy = rLocalCoords[j][1] - rLocalCoords[i][1];
        const double Lk = std::hypot(dx, dy);
        KRATOS_ERROR_IF(Lk < 1.0e-15)
            << "Zero-length edge " << k << " on BCNThickShellElement3D3N #" << this->Id() << std::endl;

        const double ck = dx / Lk;
        const double sk = dy / Lk;
        const double Phi_k = phi_numerator / (Lk * Lk);

        // Membrane pseudo-height h_k, unique per edge. Preferred source: nodal NODAL_AREA
        // (assembled and synced, hence shared): h_k = (A_i + A_j)/L_k is the mean altitude of
        // the nodal-area diamond across the edge and is identical in every element sharing it.
        // Secondary: nodal NODAL_H (FindNodalHProcess) averaged over the edge - also nodal,
        // hence shared and unique. Last resort (no nodal data): this element's edge altitude.
        double h_mem_k = 0.0;
        const double area_i = GetNodalArea(i);
        const double area_j = GetNodalArea(j);
        if (area_i > 0.0 && area_j > 0.0) {
            h_mem_k = (area_i + area_j) / Lk;
        } else {
            double h_i = 0.0;
            double h_j = 0.0;
            if (read_nodal_h(GetGeometry()[i], h_i) && read_nodal_h(GetGeometry()[j], h_j)) {
                h_mem_k = 0.5 * (h_i + h_j);
            }
        }
        if (h_mem_k <= 0.0) {
            h_mem_k = area2 / Lk; // edge altitude of this element (not unique, last resort)
        }
        h_mem_k = std::max(h_mem_k, 1.0e-12);

        // Membrane slenderness: Timoshenko Phi of an in-plane strip of depth h_k and length
        // L_k: Phi_mem_k = E/(k_s*G) * (h_k/L_k)^2 = 2(1+nu)/k_s * (h_k/L_k)^2. Dimensionless,
        // scale-invariant and edge-unique; clamped away from the pure-cubic (Phi -> 0) and
        // CST (Phi -> inf) degeneracies.
        const double h_ratio_k = h_mem_k / Lk;
        const double Phi_mem_k = std::max(MinMembranePhi,
            std::min(mem_phi_scale * h_ratio_k * h_ratio_k, MaxMembranePhi));

        rData.L_edge[k] = Lk;
        rData.cos_e[k]  = ck;
        rData.sin_e[k]  = sk;
        rData.Phi_e[k]  = Phi_k;
        rData.h_mem[k]  = h_mem_k;
        rData.Phi_mem[k] = Phi_mem_k;

        KRATOS_WATCH(Phi_mem_k)

        // ---------------------------------------------------------------------
        // A. In-plane membrane edge beam: [u_ni, theta_zi, u_nj, theta_zj]
        //    t_k = [c_k, s_k]^T (linear axial bar Nu0 -> zero bubble),
        //    n_k = [-s_k, c_k]^T (right-handed in-plane normal),
        //    finite Phi_mem_k from the edge pseudo-height h_k (activates the
        //    cubic membrane bubbles instead of collapsing to the CST limit)
        // ---------------------------------------------------------------------
        Tm_b.clear();
        Tm_b(0, 6 * i + 0) = -sk;
        Tm_b(0, 6 * i + 1) =  ck;
        Tm_b(1, 6 * i + 5) =  1.0;
        Tm_b(2, 6 * j + 0) = -sk;
        Tm_b(2, 6 * j + 1) =  ck;
        Tm_b(3, 6 * j + 5) =  1.0;

        GetBeamShapeFunctionsValues(Nu_n0, Lk, Phi_mem_k, /*IsInfinitePhi=*/false, 0.0);
        GetBeamFirstDerivativesValues(dNu_nds0, Lk, Phi_mem_k, /*IsInfinitePhi=*/false, 0.0);
        GetBeamNThetaValues(Nthz_0, Lk, Phi_mem_k, /*IsInfinitePhi=*/false, 0.0);

        cun_even_1d[0] = Nu_n0[0] - 0.5;
        cun_even_1d[1] = Nu_n0[1];
        cun_even_1d[2] = Nu_n0[2] - 0.5;
        cun_even_1d[3] = Nu_n0[3];

        cun_odd_1d[0] = 0.5 * Lk * dNu_nds0[0] + 0.5;
        cun_odd_1d[1] = 0.5 * Lk * dNu_nds0[1];
        cun_odd_1d[2] = 0.5 * Lk * dNu_nds0[2] - 0.5;
        cun_odd_1d[3] = 0.5 * Lk * dNu_nds0[3];

        cthz_1d[0] = Nthz_0[0];
        cthz_1d[1] = Nthz_0[1] - 0.5;
        cthz_1d[2] = Nthz_0[2];
        cthz_1d[3] = Nthz_0[3] - 0.5;

        const bounded_18_vector Cun_even = prod(cun_even_1d, Tm_b);
        const bounded_18_vector Cun_odd  = prod(cun_odd_1d, Tm_b);
        const bounded_18_vector Cthz     = prod(cthz_1d, Tm_b);

        for (IndexType col = 0; col < SystemSize; ++col) {
            rData.Cu_even(k, col)  = -sk * Cun_even[col];
            rData.Cu_odd(k, col)   = -sk * Cun_odd[col];
            rData.Cv_even(k, col)  =  ck * Cun_even[col];
            rData.Cv_odd(k, col)   =  ck * Cun_odd[col];
            rData.Cthz_bub(k, col) =  Cthz[col];
        }

        // ---------------------------------------------------------------------
        // B. Out-of-plane plate edge beam: [w_i, theta_bi, w_j, theta_bj]
        //    theta_b = s_k * theta_x - c_k * theta_y, physical Phi_k
        // ---------------------------------------------------------------------
        Tp_b.clear();
        Tp_b(0, 6 * i + 2) =  1.0;
        Tp_b(1, 6 * i + 3) =  sk;
        Tp_b(1, 6 * i + 4) = -ck;
        Tp_b(2, 6 * j + 2) =  1.0;
        Tp_b(3, 6 * j + 3) =  sk;
        Tp_b(3, 6 * j + 4) = -ck;

        GetBeamShapeFunctionsValues(Nw_0, Lk, Phi_k, /*IsInfinitePhi=*/false, 0.0);
        GetBeamFirstDerivativesValues(dNw_ds0, Lk, Phi_k, /*IsInfinitePhi=*/false, 0.0);
        GetBeamNThetaValues(Nth_0, Lk, Phi_k, /*IsInfinitePhi=*/false, 0.0);

        cw_even_1d[0] = Nw_0[0] - 0.5;
        cw_even_1d[1] = Nw_0[1];
        cw_even_1d[2] = Nw_0[2] - 0.5;
        cw_even_1d[3] = Nw_0[3];

        cw_odd_1d[0] = 0.5 * Lk * dNw_ds0[0] + 0.5;
        cw_odd_1d[1] = 0.5 * Lk * dNw_ds0[1];
        cw_odd_1d[2] = 0.5 * Lk * dNw_ds0[2] - 0.5;
        cw_odd_1d[3] = 0.5 * Lk * dNw_ds0[3];

        cth_1d[0] = Nth_0[0];
        cth_1d[1] = Nth_0[1] - 0.5;
        cth_1d[2] = Nth_0[2];
        cth_1d[3] = Nth_0[3] - 0.5;

        for (IndexType m = 0; m < 4; ++m) {
            ns_1d[m] = dNw_ds0[m] - Nth_0[m];
        }

        const bounded_18_vector Cw_ev = prod(cw_even_1d, Tp_b);
        const bounded_18_vector Cw_od = prod(cw_odd_1d, Tp_b);
        const bounded_18_vector Cth_b = prod(cth_1d, Tp_b);
        const bounded_18_vector Ns_k  = prod(ns_1d, Tp_b);

        for (IndexType col = 0; col < SystemSize; ++col) {
            rData.Cw_even(k, col) =  Cw_ev[col];
            rData.Cw_odd(k, col)  =  Cw_od[col];
            rData.Cx_bub(k, col)  =  sk * Cth_b[col];
            rData.Cy_bub(k, col)  = -ck * Cth_b[col];
            rData.Ns_edge(k, col) =  Ns_k[col];
        }
    }

    KRATOS_CATCH("BCNThickShellElement3D3N::InitializeEdgeBeamData")
}

/***********************************************************************************/
/* Hierarchical Barycentric Evaluation of All 6 Shell Kinematic Fields             */
/***********************************************************************************/

template <bool IS_COROTATIONAL>
void BCNThickShellElement3D3N<IS_COROTATIONAL>::EvaluateAllFieldsAndNaturalDerivatives(
    const EdgeBeamData& rData,
    const double xi,
    const double eta,
    ShapeFunctionKinematics& rKin) const
{
    array_1d<double, 3> L;
    BoundedMatrix<double, 2, 3> dL;
    CoordinatesShapeFunctions(L, xi, eta);
    CoordinatesShapeFunctionsDerivatives(dL);

    rKin.Nu.clear();      rKin.Nv.clear();      rKin.Nw.clear();
    rKin.Nx.clear();      rKin.Ny.clear();      rKin.Nz.clear();
    rKin.dNu_dxi.clear(); rKin.dNu_deta.clear();
    rKin.dNv_dxi.clear(); rKin.dNv_deta.clear();
    rKin.dNw_dxi.clear(); rKin.dNw_deta.clear();
    rKin.dNx_dxi.clear(); rKin.dNx_deta.clear();
    rKin.dNy_dxi.clear(); rKin.dNy_deta.clear();
    rKin.dNz_dxi.clear(); rKin.dNz_deta.clear();

    // 1. Base linear nodal interpolation across all 6 DOFs per vertex
    for (IndexType m = 0; m < NumNodes; ++m) {
        const IndexType base = 6 * m;
        const double Lm = L[m];
        const double dLm_xi = dL(0, m);
        const double dLm_eta = dL(1, m);

        rKin.Nu[base + 0] = Lm; rKin.dNu_dxi[base + 0] = dLm_xi; rKin.dNu_deta[base + 0] = dLm_eta;
        rKin.Nv[base + 1] = Lm; rKin.dNv_dxi[base + 1] = dLm_xi; rKin.dNv_deta[base + 1] = dLm_eta;
        rKin.Nw[base + 2] = Lm; rKin.dNw_dxi[base + 2] = dLm_xi; rKin.dNw_deta[base + 2] = dLm_eta;
        rKin.Nx[base + 3] = Lm; rKin.dNx_dxi[base + 3] = dLm_xi; rKin.dNx_deta[base + 3] = dLm_eta;
        rKin.Ny[base + 4] = Lm; rKin.dNy_dxi[base + 4] = dLm_xi; rKin.dNy_deta[base + 4] = dLm_eta;
        rKin.Nz[base + 5] = Lm; rKin.dNz_dxi[base + 5] = dLm_xi; rKin.dNz_deta[base + 5] = dLm_eta;
    }

    // 2. Barycentric edge-beam bubbles:
    //    B2 = 4 * L_i * L_j (= 1 - zeta_k^2 on edge k, vanishes on the other two edges),
    //    B3 = B2 * (L_j - L_i) (= zeta_k * (1 - zeta_k^2) on edge k).
    constexpr std::array<std::pair<IndexType, IndexType>, 3> edges = {{
        {0, 1}, {1, 2}, {2, 0}
    }};

    for (IndexType k = 0; k < 3; ++k) {
        const IndexType i = edges[k].first;
        const IndexType j = edges[k].second;

        const double Li = L[i];
        const double Lj = L[j];
        const double dLi_xi  = dL(0, i);
        const double dLj_xi  = dL(0, j);
        const double dLi_eta = dL(1, i);
        const double dLj_eta = dL(1, j);

        const double B2      = 4.0 * Li * Lj;
        const double dB2_xi  = 4.0 * (dLi_xi  * Lj + Li * dLj_xi);
        const double dB2_eta = 4.0 * (dLi_eta * Lj + Li * dLj_eta);

        const double zeta_k  = Lj - Li;
        const double dz_xi   = dLj_xi  - dLi_xi;
        const double dz_eta  = dLj_eta - dLi_eta;

        const double B3      = B2 * zeta_k;
        const double dB3_xi  = dB2_xi  * zeta_k + B2 * dz_xi;
        const double dB3_eta = dB2_eta * zeta_k + B2 * dz_eta;

        for (IndexType col = 0; col < SystemSize; ++col) {
            // Membrane enrichments
            const double cu_ev = rData.Cu_even(k, col);
            const double cu_od = rData.Cu_odd(k, col);
            const double cv_ev = rData.Cv_even(k, col);
            const double cv_od = rData.Cv_odd(k, col);
            const double cz_bb = rData.Cthz_bub(k, col);

            rKin.Nu[col] += B2 * cu_ev + B3 * cu_od;
            rKin.Nv[col] += B2 * cv_ev + B3 * cv_od;
            rKin.Nz[col] += B2 * cz_bb;

            rKin.dNu_dxi[col]  += dB2_xi  * cu_ev + dB3_xi  * cu_od;
            rKin.dNu_deta[col] += dB2_eta * cu_ev + dB3_eta * cu_od;
            rKin.dNv_dxi[col]  += dB2_xi  * cv_ev + dB3_xi  * cv_od;
            rKin.dNv_deta[col] += dB2_eta * cv_ev + dB3_eta * cv_od;
            rKin.dNz_dxi[col]  += dB2_xi  * cz_bb;
            rKin.dNz_deta[col] += dB2_eta * cz_bb;

            // Plate enrichments
            const double cw_ev = rData.Cw_even(k, col);
            const double cw_od = rData.Cw_odd(k, col);
            const double cx_bb = rData.Cx_bub(k, col);
            const double cy_bb = rData.Cy_bub(k, col);

            rKin.Nw[col] += B2 * cw_ev + B3 * cw_od;
            rKin.Nx[col] += B2 * cx_bb;
            rKin.Ny[col] += B2 * cy_bb;

            rKin.dNw_dxi[col]  += dB2_xi  * cw_ev + dB3_xi  * cw_od;
            rKin.dNw_deta[col] += dB2_eta * cw_ev + dB3_eta * cw_od;
            rKin.dNx_dxi[col]  += dB2_xi  * cx_bb;
            rKin.dNx_deta[col] += dB2_eta * cx_bb;
            rKin.dNy_dxi[col]  += dB2_xi  * cy_bb;
            rKin.dNy_deta[col] += dB2_eta * cy_bb;
        }
    }
}

/***********************************************************************************/
/* Whitney 1-Form Covariant Edge-Beam Transverse Shear Transfer                    */
/***********************************************************************************/

template <bool IS_COROTATIONAL>
void BCNThickShellElement3D3N<IS_COROTATIONAL>::EvaluateBeamCovariantShear(
    const EdgeBeamData& rData,
    const double xi,
    const double eta,
    const bounded_2_matrix& rInvJ,
    bounded_18_vector& rGammaXZ,
    bounded_18_vector& rGammaYZ) const
{
    const double c_xi_0  =  (1.0 - eta) * rData.L_edge[0];
    const double c_xi_1  = -eta * rData.L_edge[1];
    const double c_xi_2  = -eta * rData.L_edge[2];

    const double c_eta_0 =  xi * rData.L_edge[0];
    const double c_eta_1 =  xi * rData.L_edge[1];
    const double c_eta_2 = -(1.0 - xi) * rData.L_edge[2];

    for (IndexType col = 0; col < SystemSize; ++col) {
        const double s0 = rData.Ns_edge(0, col);
        const double s1 = rData.Ns_edge(1, col);
        const double s2 = rData.Ns_edge(2, col);

        const double gamma_xi  = c_xi_0  * s0 + c_xi_1  * s1 + c_xi_2  * s2;
        const double gamma_eta = c_eta_0 * s0 + c_eta_1 * s1 + c_eta_2 * s2;

        rGammaXZ[col] = rInvJ(0, 0) * gamma_xi + rInvJ(0, 1) * gamma_eta;
        rGammaYZ[col] = rInvJ(1, 0) * gamma_xi + rInvJ(1, 1) * gamma_eta;
    }
}

/***********************************************************************************/
/* Strain-Displacement Operator B (8x18 Kratos Shell CL) + Drilling Row (1x18)     */
/***********************************************************************************/

template <bool IS_COROTATIONAL>
void BCNThickShellElement3D3N<IS_COROTATIONAL>::CalculateBMatrix(
    const std::array<array_3, 3>& /*rLocalCoords*/,
    const EdgeBeamData& rData,
    const double xi,
    const double eta,
    const bounded_2_matrix& rInvJ,
    MatrixType& rB,
    bounded_18_vector& rBDrill) const
{
    KRATOS_TRY

    const IndexType strain_size = GetStrainSize();
    if (rB.size1() != strain_size || rB.size2() != SystemSize) {
        rB.resize(strain_size, SystemSize, false);
    }
    rB.clear();

    ShapeFunctionKinematics kin;
    EvaluateAllFieldsAndNaturalDerivatives(rData, xi, eta, kin);

    bounded_18_vector gamma_xz, gamma_yz;
    EvaluateBeamCovariantShear(rData, xi, eta, rInvJ, gamma_xz, gamma_yz);

    for (IndexType col = 0; col < SystemSize; ++col) {
        // In-plane physical displacement derivatives
        const double dNudx = rInvJ(0, 0) * kin.dNu_dxi[col] + rInvJ(0, 1) * kin.dNu_deta[col];
        const double dNudy = rInvJ(1, 0) * kin.dNu_dxi[col] + rInvJ(1, 1) * kin.dNu_deta[col];
        const double dNvdx = rInvJ(0, 0) * kin.dNv_dxi[col] + rInvJ(0, 1) * kin.dNv_deta[col];
        const double dNvdy = rInvJ(1, 0) * kin.dNv_dxi[col] + rInvJ(1, 1) * kin.dNv_deta[col];

        // Out-of-plane physical rotation derivatives
        const double dNxdx = rInvJ(0, 0) * kin.dNx_dxi[col] + rInvJ(0, 1) * kin.dNx_deta[col];
        const double dNxdy = rInvJ(1, 0) * kin.dNx_dxi[col] + rInvJ(1, 1) * kin.dNx_deta[col];
        const double dNydx = rInvJ(0, 0) * kin.dNy_dxi[col] + rInvJ(0, 1) * kin.dNy_deta[col];
        const double dNydy = rInvJ(1, 0) * kin.dNy_dxi[col] + rInvJ(1, 1) * kin.dNy_deta[col];

        // Membrane generalized strains [eps_xx, eps_yy, gamma_xy]
        rB(0, col) = dNudx;
        rB(1, col) = dNvdy;
        rB(2, col) = dNudy + dNvdx;

        // Bending curvatures following Kratos 8-strain shell CL convention:
        // u(z) = u0 + z*theta_y, v(z) = v0 - z*theta_x => [+dNy/dx, -dNx/dy, -dNx/dx + dNy/dy]
        rB(3, col) =  dNydx;
        rB(4, col) = -dNxdy;
        rB(5, col) = -dNxdx + dNydy;

        // Covariant edge-beam transverse shear strains [gamma_xz, gamma_yz]
        rB(6, col) = gamma_xz[col];
        rB(7, col) = gamma_yz[col];

        // Hughes-Brezzi drilling rotation discrepancy strain: omega_z - theta_z
        rBDrill[col] = 0.5 * (dNvdx - dNudy) - kin.Nz[col];
    }

    KRATOS_CATCH("BCNThickShellElement3D3N::CalculateBMatrix")
}

/***********************************************************************************/
/* Orthonormal Facet Basis & Nodal Transformations                                 */
/***********************************************************************************/

template <bool IS_COROTATIONAL>
void BCNThickShellElement3D3N<IS_COROTATIONAL>::CalculateRotationMatrixGlobalToLocal(
    bounded_3_matrix& rRotationMatrix,
    const bool UseInitialConfiguration) const
{
    KRATOS_TRY

    const auto& r_geometry = GetGeometry();
    std::array<array_3, 3> p;
    for (IndexType i = 0; i < NumNodes; ++i) {
        if (UseInitialConfiguration) {
            noalias(p[i]) = r_geometry[i].GetInitialPosition();
        } else {
            noalias(p[i]) = r_geometry[i].Coordinates();
        }
    }

    const array_3 edge_12 = p[1] - p[0];
    const array_3 edge_13 = p[2] - p[0];
    array_3 e3 = MathUtils<double>::CrossProduct(edge_12, edge_13);
    const double norm_e3 = norm_2(e3);
    KRATOS_DEBUG_ERROR_IF_NOT(norm_e3 > 0.0)
        << "Zero area on BCNThickShellElement3D3N #" << this->Id() << std::endl;
    e3 /= norm_e3;

    array_3 e1, e2;
    if (this->Has(LOCAL_AXIS_1)) {
        noalias(e1) = this->GetValue(LOCAL_AXIS_1);
        e1 -= inner_prod(e1, e3) * e3;
        const double norm_e1 = norm_2(e1);
        KRATOS_DEBUG_ERROR_IF_NOT(norm_e1 > 0.0)
            << "Invalid LOCAL_AXIS_1 on BCNThickShellElement3D3N #" << this->Id() << std::endl;
        e1 /= norm_e1;
        noalias(e2) = MathUtils<double>::CrossProduct(e3, e1);
    } else {
        noalias(e1) = edge_12;
        const double norm_e1 = norm_2(e1);
        KRATOS_DEBUG_ERROR_IF_NOT(norm_e1 > 0.0)
            << "Zero-length edge 0-1 on BCNThickShellElement3D3N #" << this->Id() << std::endl;
        e1 /= norm_e1;
        noalias(e2) = MathUtils<double>::CrossProduct(e3, e1);
    }

    row(rRotationMatrix, 0) = e1;
    row(rRotationMatrix, 1) = e2;
    row(rRotationMatrix, 2) = e3;

    KRATOS_CATCH("BCNThickShellElement3D3N::CalculateRotationMatrixGlobalToLocal")
}

/***********************************************************************************/
/***********************************************************************************/

template <bool IS_COROTATIONAL>
void BCNThickShellElement3D3N<IS_COROTATIONAL>::ComputeLocalCoordinatesAndRotation(
    std::array<array_3, 3>& rLocalCoords,
    bounded_3_matrix& rRotationMatrix) const
{
    KRATOS_TRY

    if constexpr (is_corotational) {
        const auto ref_lcs = mpCoordinateTransformation->CreateReferenceCoordinateSystem();
        noalias(rLocalCoords[0]) = ref_lcs.P1();
        noalias(rLocalCoords[1]) = ref_lcs.P2();
        noalias(rLocalCoords[2]) = ref_lcs.P3();

        const MatrixType& r_orient = ref_lcs.Orientation();
        for (IndexType i = 0; i < 3; ++i) {
            for (IndexType j = 0; j < 3; ++j) {
                rRotationMatrix(i, j) = r_orient(i, j);
            }
        }
    } else {
        CalculateRotationMatrixGlobalToLocal(rRotationMatrix, true);
        const auto& r_geometry = GetGeometry();
        const array_3& r_p0 = r_geometry[0].GetInitialPosition();

        noalias(rLocalCoords[0]) = ZeroVector(3);
        for (IndexType i = 1; i < NumNodes; ++i) {
            noalias(rLocalCoords[i]) = prod(rRotationMatrix, r_geometry[i].GetInitialPosition() - r_p0);
            rLocalCoords[i][2] = 0.0;
        }
    }

    KRATOS_CATCH("BCNThickShellElement3D3N::ComputeLocalCoordinatesAndRotation")
}

/***********************************************************************************/
/***********************************************************************************/

template <bool IS_COROTATIONAL>
void BCNThickShellElement3D3N<IS_COROTATIONAL>::RotateLHSToGlobal(
    MatrixType& rLHS,
    const bounded_3_matrix& rRotationMatrix) const
{
    KRATOS_TRY

    bounded_3_matrix local_block, temp1, temp2;
    constexpr IndexType num_blocks = 2 * NumNodes; // 6 blocks of 3x3

    for (IndexType i = 0; i < num_blocks; ++i) {
        for (IndexType j = 0; j < num_blocks; ++j) {
            for (IndexType k = 0; k < 3; ++k) {
                for (IndexType l = 0; l < 3; ++l) {
                    local_block(k, l) = rLHS(i * 3 + k, j * 3 + l);
                }
            }
            noalias(temp1) = prod(trans(rRotationMatrix), local_block);
            noalias(temp2) = prod(temp1, rRotationMatrix);

            for (IndexType k = 0; k < 3; ++k) {
                for (IndexType l = 0; l < 3; ++l) {
                    rLHS(i * 3 + k, j * 3 + l) = temp2(k, l);
                }
            }
        }
    }

    KRATOS_CATCH("BCNThickShellElement3D3N::RotateLHSToGlobal")
}

/***********************************************************************************/
/***********************************************************************************/

template <bool IS_COROTATIONAL>
void BCNThickShellElement3D3N<IS_COROTATIONAL>::RotateRHSToGlobal(
    VectorType& rRHS,
    const bounded_3_matrix& rRotationMatrix) const
{
    KRATOS_TRY

    array_3 local_block, rotated_block;
    constexpr IndexType num_blocks = 2 * NumNodes; // 6 blocks of 3

    for (IndexType i = 0; i < num_blocks; ++i) {
        for (IndexType k = 0; k < 3; ++k) {
            local_block[k] = rRHS[i * 3 + k];
        }
        noalias(rotated_block) = prod(trans(rRotationMatrix), local_block);
        for (IndexType k = 0; k < 3; ++k) {
            rRHS[i * 3 + k] = rotated_block[k];
        }
    }

    KRATOS_CATCH("BCNThickShellElement3D3N::RotateRHSToGlobal")
}

/***********************************************************************************/
/***********************************************************************************/

template <bool IS_COROTATIONAL>
void BCNThickShellElement3D3N<IS_COROTATIONAL>::RotateRHSToLocal(
    VectorType& rRHS,
    const bounded_3_matrix& rRotationMatrix) const
{
    KRATOS_TRY

    array_3 global_block, local_block;
    constexpr IndexType num_blocks = 2 * NumNodes; // 6 blocks of 3

    for (IndexType i = 0; i < num_blocks; ++i) {
        for (IndexType k = 0; k < 3; ++k) {
            global_block[k] = rRHS[i * 3 + k];
        }
        noalias(local_block) = prod(rRotationMatrix, global_block);
        for (IndexType k = 0; k < 3; ++k) {
            rRHS[i * 3 + k] = local_block[k];
        }
    }

    KRATOS_CATCH("BCNThickShellElement3D3N::RotateRHSToLocal")
}

/***********************************************************************************/
/***********************************************************************************/

template <bool IS_COROTATIONAL>
void BCNThickShellElement3D3N<IS_COROTATIONAL>::GetNodalValuesVector(
    VectorType& rNodalValues,
    VectorType& rGlobalDisplacements,
    const bounded_3_matrix& rT) const
{
    KRATOS_TRY

    GetValuesVector(rGlobalDisplacements, 0);
    if (rNodalValues.size() != SystemSize) {
        rNodalValues.resize(SystemSize, false);
    }

    if constexpr (is_corotational) {
        const auto cur_lcs = mpCoordinateTransformation->CreateLocalCoordinateSystem();
        noalias(rNodalValues) =
            mpCoordinateTransformation->CalculateLocalDisplacements(cur_lcs, rGlobalDisplacements);
    } else {
        noalias(rNodalValues) = rGlobalDisplacements;
        RotateRHSToLocal(rNodalValues, rT);
    }

    KRATOS_CATCH("BCNThickShellElement3D3N::GetNodalValuesVector")
}

/***********************************************************************************/
/* Elemental System Assembly (Uniform GI_GAUSS_2 Quadrature)                       */
/***********************************************************************************/

template <bool IS_COROTATIONAL>
void BCNThickShellElement3D3N<IS_COROTATIONAL>::CalculateLocalSystem(
    MatrixType& rLHS,
    VectorType& rRHS,
    const ProcessInfo& rProcessInfo)
{
    KRATOS_TRY

    const IndexType strain_size = GetStrainSize();
    const auto& r_geometry = GetGeometry();
    const auto& r_props = GetProperties();

    if (rLHS.size1() != SystemSize || rLHS.size2() != SystemSize) {
        rLHS.resize(SystemSize, SystemSize, false);
    }
    rLHS.clear();

    if (rRHS.size() != SystemSize) {
        rRHS.resize(SystemSize, false);
    }
    rRHS.clear();

    bounded_3_matrix rotation_matrix;
    std::array<array_3, 3> local_coords;
    ComputeLocalCoordinatesAndRotation(local_coords, rotation_matrix);

    EdgeBeamData beam_data;
    InitializeEdgeBeamData(local_coords, rProcessInfo, beam_data);

    bounded_2_matrix inv_J;
    double detJ = 0.0;
    CalculateJacobianInverse(local_coords, inv_J, detJ);
    const double abs_detJ = std::abs(detJ);

    VectorType global_displacements(SystemSize);
    VectorType nodal_values(SystemSize);
    GetNodalValuesVector(nodal_values, global_displacements, rotation_matrix);

    ConstitutiveLaw::Parameters cl_values(r_geometry, r_props, rProcessInfo);
    auto& r_cl_options = cl_values.GetOptions();
    r_cl_options.Set(ConstitutiveLaw::COMPUTE_STRESS, true);
    r_cl_options.Set(ConstitutiveLaw::COMPUTE_CONSTITUTIVE_TENSOR, true);
    r_cl_options.Set(ConstitutiveLaw::USE_ELEMENT_PROVIDED_STRAIN, true);

    VectorType gen_strain_vector(strain_size), gen_stress_vector(strain_size);
    MatrixType gen_constitutive_matrix(strain_size, strain_size);
    cl_values.SetStrainVector(gen_strain_vector);
    cl_values.SetStressVector(gen_stress_vector);
    cl_values.SetConstitutiveMatrix(gen_constitutive_matrix);

    const auto& r_integration_points = r_geometry.IntegrationPoints(mThisIntegrationMethod);
    MatrixType B(strain_size, SystemSize);
    MatrixType DB(strain_size, SystemSize);
    bounded_18_vector B_drill;

    for (SizeType i_point = 0; i_point < r_integration_points.size(); ++i_point) {
        const double xi = r_integration_points[i_point].X();
        const double eta = r_integration_points[i_point].Y();
        const double dA = abs_detJ * r_integration_points[i_point].Weight();

        CalculateBMatrix(local_coords, beam_data, xi, eta, inv_J, B, B_drill);

        noalias(gen_strain_vector) = prod(B, nodal_values);
        cl_values.SetStrainVector(gen_strain_vector);
        mConstitutiveLawVector[i_point]->CalculateMaterialResponseCauchy(cl_values);
        noalias(gen_stress_vector) = cl_values.GetStressVector();
        noalias(gen_constitutive_matrix) = cl_values.GetConstitutiveMatrix();

        // 8-strain shell constitutive contribution
        noalias(DB) = prod(gen_constitutive_matrix, B);
        noalias(rLHS) += dA * prod(trans(B), DB);
        noalias(rRHS) -= dA * prod(trans(B), gen_stress_vector);

        // Uncoupled 9th Hughes-Brezzi drilling discrepancy contribution
        const double k_dA = dA * beam_data.DrillStiffness;
        const double gamma_drill = inner_prod(B_drill, nodal_values);
        noalias(rLHS) += k_dA * outer_prod(B_drill, B_drill);
        noalias(rRHS) -= (k_dA * gamma_drill) * B_drill;
    }

    if constexpr (is_corotational) {
        const auto cur_lcs = mpCoordinateTransformation->CreateLocalCoordinateSystem();
        mpCoordinateTransformation->FinalizeCalculations(
            cur_lcs,
            global_displacements,
            nodal_values,
            rLHS,
            rRHS,
            /*RHSrequired=*/true,
            /*LHSrequired=*/true);
    } else {
        RotateLHSToGlobal(rLHS, rotation_matrix);
        RotateRHSToGlobal(rRHS, rotation_matrix);
    }

    AddBodyForces(local_coords, beam_data, rotation_matrix, rRHS);

    KRATOS_CATCH("BCNThickShellElement3D3N::CalculateLocalSystem")
}

/***********************************************************************************/
/***********************************************************************************/

template <bool IS_COROTATIONAL>
void BCNThickShellElement3D3N<IS_COROTATIONAL>::CalculateLeftHandSide(
    MatrixType& rLHS,
    const ProcessInfo& rProcessInfo)
{
    KRATOS_TRY

    const IndexType strain_size = GetStrainSize();
    const auto& r_geometry = GetGeometry();
    const auto& r_props = GetProperties();

    if (rLHS.size1() != SystemSize || rLHS.size2() != SystemSize) {
        rLHS.resize(SystemSize, SystemSize, false);
    }
    rLHS.clear();

    bounded_3_matrix rotation_matrix;
    std::array<array_3, 3> local_coords;
    ComputeLocalCoordinatesAndRotation(local_coords, rotation_matrix);

    EdgeBeamData beam_data;
    InitializeEdgeBeamData(local_coords, rProcessInfo, beam_data);

    bounded_2_matrix inv_J;
    double detJ = 0.0;
    CalculateJacobianInverse(local_coords, inv_J, detJ);
    const double abs_detJ = std::abs(detJ);

    VectorType global_displacements(SystemSize);
    VectorType nodal_values(SystemSize);
    GetNodalValuesVector(nodal_values, global_displacements, rotation_matrix);

    ConstitutiveLaw::Parameters cl_values(r_geometry, r_props, rProcessInfo);
    auto& r_cl_options = cl_values.GetOptions();
    r_cl_options.Set(ConstitutiveLaw::COMPUTE_STRESS, true);
    r_cl_options.Set(ConstitutiveLaw::COMPUTE_CONSTITUTIVE_TENSOR, true);
    r_cl_options.Set(ConstitutiveLaw::USE_ELEMENT_PROVIDED_STRAIN, true);

    VectorType gen_strain_vector(strain_size), gen_stress_vector(strain_size);
    MatrixType gen_constitutive_matrix(strain_size, strain_size);
    cl_values.SetStrainVector(gen_strain_vector);
    cl_values.SetStressVector(gen_stress_vector);
    cl_values.SetConstitutiveMatrix(gen_constitutive_matrix);

    const auto& r_integration_points = r_geometry.IntegrationPoints(mThisIntegrationMethod);
    MatrixType B(strain_size, SystemSize);
    MatrixType DB(strain_size, SystemSize);
    bounded_18_vector B_drill;

    if constexpr (is_corotational) {
        VectorType local_rhs = ZeroVector(SystemSize);
        for (SizeType i_point = 0; i_point < r_integration_points.size(); ++i_point) {
            const double xi = r_integration_points[i_point].X();
            const double eta = r_integration_points[i_point].Y();
            const double dA = abs_detJ * r_integration_points[i_point].Weight();

            CalculateBMatrix(local_coords, beam_data, xi, eta, inv_J, B, B_drill);

            noalias(gen_strain_vector) = prod(B, nodal_values);
            cl_values.SetStrainVector(gen_strain_vector);
            mConstitutiveLawVector[i_point]->CalculateMaterialResponseCauchy(cl_values);
            noalias(gen_stress_vector) = cl_values.GetStressVector();
            noalias(gen_constitutive_matrix) = cl_values.GetConstitutiveMatrix();

            noalias(DB) = prod(gen_constitutive_matrix, B);
            noalias(rLHS) += dA * prod(trans(B), DB);
            noalias(local_rhs) -= dA * prod(trans(B), gen_stress_vector);

            const double k_dA = dA * beam_data.DrillStiffness;
            const double gamma_drill = inner_prod(B_drill, nodal_values);
            noalias(rLHS) += k_dA * outer_prod(B_drill, B_drill);
            noalias(local_rhs) -= (k_dA * gamma_drill) * B_drill;
        }
        const auto cur_lcs = mpCoordinateTransformation->CreateLocalCoordinateSystem();
        mpCoordinateTransformation->FinalizeCalculations(
            cur_lcs,
            global_displacements,
            nodal_values,
            rLHS,
            local_rhs,
            /*RHSrequired=*/false,
            /*LHSrequired=*/true);
    } else {
        for (SizeType i_point = 0; i_point < r_integration_points.size(); ++i_point) {
            const double xi = r_integration_points[i_point].X();
            const double eta = r_integration_points[i_point].Y();
            const double dA = abs_detJ * r_integration_points[i_point].Weight();

            CalculateBMatrix(local_coords, beam_data, xi, eta, inv_J, B, B_drill);

            noalias(gen_strain_vector) = prod(B, nodal_values);
            cl_values.SetStrainVector(gen_strain_vector);
            mConstitutiveLawVector[i_point]->CalculateMaterialResponseCauchy(cl_values);
            noalias(gen_constitutive_matrix) = cl_values.GetConstitutiveMatrix();

            noalias(DB) = prod(gen_constitutive_matrix, B);
            noalias(rLHS) += dA * prod(trans(B), DB);
            noalias(rLHS) += (dA * beam_data.DrillStiffness) * outer_prod(B_drill, B_drill);
        }
        RotateLHSToGlobal(rLHS, rotation_matrix);
    }

    KRATOS_CATCH("BCNThickShellElement3D3N::CalculateLeftHandSide")
}

/***********************************************************************************/
/***********************************************************************************/

template <bool IS_COROTATIONAL>
void BCNThickShellElement3D3N<IS_COROTATIONAL>::CalculateRightHandSide(
    VectorType& rRHS,
    const ProcessInfo& rProcessInfo)
{
    KRATOS_TRY

    const IndexType strain_size = GetStrainSize();
    const auto& r_geometry = GetGeometry();
    const auto& r_props = GetProperties();

    if (rRHS.size() != SystemSize) {
        rRHS.resize(SystemSize, false);
    }
    rRHS.clear();

    bounded_3_matrix rotation_matrix;
    std::array<array_3, 3> local_coords;
    ComputeLocalCoordinatesAndRotation(local_coords, rotation_matrix);

    EdgeBeamData beam_data;
    InitializeEdgeBeamData(local_coords, rProcessInfo, beam_data);

    bounded_2_matrix inv_J;
    double detJ = 0.0;
    CalculateJacobianInverse(local_coords, inv_J, detJ);
    const double abs_detJ = std::abs(detJ);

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
        const double dA = abs_detJ * r_integration_points[i_point].Weight();

        CalculateBMatrix(local_coords, beam_data, xi, eta, inv_J, B, B_drill);

        noalias(gen_strain_vector) = prod(B, nodal_values);
        cl_values.SetStrainVector(gen_strain_vector);
        mConstitutiveLawVector[i_point]->CalculateMaterialResponseCauchy(cl_values);
        noalias(gen_stress_vector) = cl_values.GetStressVector();

        noalias(rRHS) -= dA * prod(trans(B), gen_stress_vector);

        const double gamma_drill = inner_prod(B_drill, nodal_values);
        noalias(rRHS) -= (dA * beam_data.DrillStiffness * gamma_drill) * B_drill;
    }

    if constexpr (is_corotational) {
        MatrixType dummy_lhs = ZeroMatrix(SystemSize, SystemSize);
        const auto cur_lcs = mpCoordinateTransformation->CreateLocalCoordinateSystem();
        mpCoordinateTransformation->FinalizeCalculations(
            cur_lcs,
            global_displacements,
            nodal_values,
            dummy_lhs,
            rRHS,
            /*RHSrequired=*/true,
            /*LHSrequired=*/false);
    } else {
        RotateRHSToGlobal(rRHS, rotation_matrix);
    }

    AddBodyForces(local_coords, beam_data, rotation_matrix, rRHS);

    KRATOS_CATCH("BCNThickShellElement3D3N::CalculateRightHandSide")
}

/***********************************************************************************/
/* Work-Conjugate Consistent Body Forces (12-Pt Dunavant, Coupled Nodal Moments)   */
/***********************************************************************************/

template <bool IS_COROTATIONAL>
void BCNThickShellElement3D3N<IS_COROTATIONAL>::AddBodyForces(
    const std::array<array_3, 3>& rLocalCoords,
    const EdgeBeamData& rData,
    const bounded_3_matrix& rRotationMatrix,
    VectorType& rRightHandSideVector) const
{
    KRATOS_TRY

    const auto& r_geometry = GetGeometry();
    const auto& r_props = GetProperties();

    bool has_volume_acceleration = false;
    for (IndexType i = 0; i < NumNodes; ++i) {
        if (r_geometry[i].SolutionStepsDataHas(VOLUME_ACCELERATION)) {
            if (norm_2(r_geometry[i].FastGetSolutionStepValue(VOLUME_ACCELERATION)) > 0.0) {
                has_volume_acceleration = true;
                break;
            }
        }
    }
    if (!has_volume_acceleration) {
        return;
    }

    double density = 0.0;
    if (r_props.Has(DENSITY)) {
        density = r_props[DENSITY];
    } else {
        mConstitutiveLawVector[0]->GetValue(DENSITY, density);
        KRATOS_ERROR_IF(density <= 0.0)
            << "DENSITY is null in shell ConstitutiveLaw on element #" << this->Id() << std::endl;
    }

    double thickness = 0.0;
    if (r_props.Has(THICKNESS)) {
        thickness = r_props[THICKNESS];
    } else {
        mConstitutiveLawVector[0]->GetValue(THICKNESS, thickness);
    }
    const double rho_t = density * thickness;

    bounded_3_matrix current_R = rRotationMatrix;
    if constexpr (is_corotational) {
        const auto cur_lcs = mpCoordinateTransformation->CreateLocalCoordinateSystem();
        const MatrixType& r_orient = cur_lcs.Orientation();
        for (IndexType i = 0; i < 3; ++i) {
            for (IndexType j = 0; j < 3; ++j) {
                current_R(i, j) = r_orient(i, j);
            }
        }
    }

    bounded_2_matrix inv_J;
    double detJ = 0.0;
    CalculateJacobianInverse(rLocalCoords, inv_J, detJ);
    const double abs_detJ = std::abs(detJ);

    VectorType f_b_local = ZeroVector(SystemSize);
    const auto& r_dunavant_ips = GetDunavant12Quadrature();
    array_1d<double, 3> L;
    ShapeFunctionKinematics kin;

    for (const auto& r_ip : r_dunavant_ips) {
        CoordinatesShapeFunctions(L, r_ip.xi, r_ip.eta);
        EvaluateAllFieldsAndNaturalDerivatives(rData, r_ip.xi, r_ip.eta, kin);

        array_3 g_global = ZeroVector(3);
        for (IndexType i = 0; i < NumNodes; ++i) {
            noalias(g_global) += L[i] * r_geometry[i].FastGetSolutionStepValue(VOLUME_ACCELERATION);
        }
        const array_3 g_local = prod(current_R, g_global);
        const double coeff = rho_t * abs_detJ * r_ip.weight;

        for (IndexType col = 0; col < SystemSize; ++col) {
            f_b_local[col] += coeff * (
                g_local[0] * kin.Nu[col] +
                g_local[1] * kin.Nv[col] +
                g_local[2] * kin.Nw[col]);
        }
    }

    RotateRHSToGlobal(f_b_local, current_R);
    noalias(rRightHandSideVector) += f_b_local;

    KRATOS_CATCH("BCNThickShellElement3D3N::AddBodyForces")
}

/***********************************************************************************/
/* Post-Processing on Integration Points                                           */
/***********************************************************************************/

template <bool IS_COROTATIONAL>
void BCNThickShellElement3D3N<IS_COROTATIONAL>::CalculateOnIntegrationPoints(
    const Variable<double>& rVariable,
    std::vector<double>& rOutput,
    const ProcessInfo& rCurrentProcessInfo)
{
    KRATOS_TRY

    const SizeType n_ips = GetGeometry().IntegrationPoints(mThisIntegrationMethod).size();
    rOutput.assign(n_ips, 0.0);

    if (mConstitutiveLawVector[0]->Has(rVariable)) {
        GetValueOnConstitutiveLaw(rVariable, rOutput);
    } else {
        CalculateOnConstitutiveLaw(rVariable, rOutput, rCurrentProcessInfo);
    }

    KRATOS_CATCH("BCNThickShellElement3D3N::CalculateOnIntegrationPoints(double)")
}

/***********************************************************************************/
/***********************************************************************************/

template <bool IS_COROTATIONAL>
void BCNThickShellElement3D3N<IS_COROTATIONAL>::CalculateOnIntegrationPoints(
    const Variable<Vector>& rVariable,
    std::vector<Vector>& rOutput,
    const ProcessInfo& rCurrentProcessInfo)
{
    KRATOS_TRY

    const SizeType n_ips = GetGeometry().IntegrationPoints(mThisIntegrationMethod).size();
    rOutput.assign(n_ips, ZeroVector(3));

    if (mConstitutiveLawVector[0]->Has(rVariable)) {
        GetValueOnConstitutiveLaw(rVariable, rOutput);
    } else {
        CalculateOnConstitutiveLaw(rVariable, rOutput, rCurrentProcessInfo);
    }

    KRATOS_CATCH("BCNThickShellElement3D3N::CalculateOnIntegrationPoints(Vector)")
}

/***********************************************************************************/
/***********************************************************************************/

template <bool IS_COROTATIONAL>
void BCNThickShellElement3D3N<IS_COROTATIONAL>::CalculateOnIntegrationPoints(
    const Variable<Matrix>& rVariable,
    std::vector<Matrix>& rOutput,
    const ProcessInfo& rCurrentProcessInfo)
{
    KRATOS_TRY

    const SizeType n_ips = GetGeometry().IntegrationPoints(mThisIntegrationMethod).size();
    rOutput.assign(n_ips, ZeroMatrix(3, 3));

    if (mConstitutiveLawVector[0]->Has(rVariable)) {
        GetValueOnConstitutiveLaw(rVariable, rOutput);
    } else {
        CalculateOnConstitutiveLaw(rVariable, rOutput, rCurrentProcessInfo);
    }

    if (rVariable == SHELL_FORCE || rVariable == SHELL_MOMENT || rVariable == SHELL_SHEAR ||
        rVariable == SHELL_STRESS_TOP_SURFACE || rVariable == SHELL_STRESS_BOTTOM_SURFACE ||
        rVariable == SHELL_STRESS_MIDDLE_SURFACE) {
        if constexpr (is_corotational) {
            const auto lcs = mpCoordinateTransformation->CreateLocalCoordinateSystem();
            const MatrixType& r_orient = lcs.Orientation(); // 3x3 orientation matrix
            for (IndexType i = 0; i < n_ips; ++i) {
                RotateTensorToGlobal<MatrixType>(rOutput[i], r_orient);
            }
        } else {
            bounded_3_matrix rotation_matrix;
            CalculateRotationMatrixGlobalToLocal(rotation_matrix, true);
            for (IndexType i = 0; i < n_ips; ++i) {
                RotateTensorToGlobal<bounded_3_matrix>(rOutput[i], rotation_matrix);
            }
        }
    }

    KRATOS_CATCH("BCNThickShellElement3D3N::CalculateOnIntegrationPoints(Matrix)")
}

/***********************************************************************************/
/***********************************************************************************/

template <bool IS_COROTATIONAL>
void BCNThickShellElement3D3N<IS_COROTATIONAL>::CalculateOnIntegrationPoints(
    const Variable<array_1d<double, 3>>& rVariable,
    std::vector<array_1d<double, 3>>& rOutput,
    const ProcessInfo& /*rCurrentProcessInfo*/)
{
    KRATOS_TRY

    const SizeType n_ips = GetGeometry().IntegrationPoints(mThisIntegrationMethod).size();
    rOutput.assign(n_ips, ZeroVector(3));

    if (rVariable == LOCAL_AXIS_1 || rVariable == LOCAL_AXIS_2 || rVariable == LOCAL_AXIS_3) {
        IndexType axis_index = 0;
        if (rVariable == LOCAL_AXIS_2) {
            axis_index = 1;
        } else if (rVariable == LOCAL_AXIS_3) {
            axis_index = 2;
        }

        if constexpr (is_corotational) {
            const auto lcs = mpCoordinateTransformation->CreateLocalCoordinateSystem();
            const MatrixType& r_orient = lcs.Orientation();
            for (IndexType i = 0; i < n_ips; ++i) {
                noalias(rOutput[i]) = row(r_orient, axis_index);
            }
        } else {
            bounded_3_matrix rotation_matrix;
            CalculateRotationMatrixGlobalToLocal(rotation_matrix, true);
            for (IndexType i = 0; i < n_ips; ++i) {
                noalias(rOutput[i]) = row(rotation_matrix, axis_index);
            }
        }
    }

    KRATOS_CATCH("BCNThickShellElement3D3N::CalculateOnIntegrationPoints(array_3)")
}

/***********************************************************************************/
/* Nonlinear Iteration & Solution Step Hooks                                       */
/***********************************************************************************/

template <bool IS_COROTATIONAL>
void BCNThickShellElement3D3N<IS_COROTATIONAL>::FinalizeNonLinearIteration(
    const ProcessInfo& /*rCurrentProcessInfo*/)
{
    KRATOS_TRY

    if constexpr (is_corotational) {
        mpCoordinateTransformation->FinalizeNonLinearIteration();
    }

    KRATOS_CATCH("BCNThickShellElement3D3N::FinalizeNonLinearIteration")
}

/***********************************************************************************/
/***********************************************************************************/

template <bool IS_COROTATIONAL>
void BCNThickShellElement3D3N<IS_COROTATIONAL>::InitializeSolutionStep(
    const ProcessInfo& rCurrentProcessInfo)
{
    KRATOS_TRY

    bool required = false;
    for (IndexType point_number = 0; point_number < mConstitutiveLawVector.size(); ++point_number) {
        if (mConstitutiveLawVector[point_number]->RequiresInitializeMaterialResponse()) {
            required = true;
            break;
        }
    }

    if (required) {
        const IndexType strain_size = GetStrainSize();
        const auto& r_geometry = GetGeometry();
        const auto& r_props = GetProperties();

        bounded_3_matrix rotation_matrix;
        std::array<array_3, 3> local_coords;
        ComputeLocalCoordinatesAndRotation(local_coords, rotation_matrix);

        EdgeBeamData beam_data;
        InitializeEdgeBeamData(local_coords, rCurrentProcessInfo, beam_data);

        bounded_2_matrix inv_J;
        double detJ = 0.0;
        CalculateJacobianInverse(local_coords, inv_J, detJ);

        VectorType global_displacements(SystemSize);
        VectorType nodal_values(SystemSize);
        GetNodalValuesVector(nodal_values, global_displacements, rotation_matrix);

        ConstitutiveLaw::Parameters cl_values(r_geometry, r_props, rCurrentProcessInfo);
        auto& r_cl_options = cl_values.GetOptions();
        r_cl_options.Set(ConstitutiveLaw::COMPUTE_STRESS, true);
        r_cl_options.Set(ConstitutiveLaw::COMPUTE_CONSTITUTIVE_TENSOR, true);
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
            mConstitutiveLawVector[i_point]->InitializeMaterialResponse(
                cl_values, ConstitutiveLaw::StressMeasure_Cauchy);
        }
    }

    if constexpr (is_corotational) {
        mpCoordinateTransformation->InitializeSolutionStep();
    }

    KRATOS_CATCH("BCNThickShellElement3D3N::InitializeSolutionStep")
}

/***********************************************************************************/
/***********************************************************************************/

template <bool IS_COROTATIONAL>
void BCNThickShellElement3D3N<IS_COROTATIONAL>::FinalizeSolutionStep(
    const ProcessInfo& rCurrentProcessInfo)
{
    KRATOS_TRY

    bool required = false;
    for (IndexType point_number = 0; point_number < mConstitutiveLawVector.size(); ++point_number) {
        if (mConstitutiveLawVector[point_number]->RequiresFinalizeMaterialResponse()) {
            required = true;
            break;
        }
    }

    if (required) {
        const IndexType strain_size = GetStrainSize();
        const auto& r_geometry = GetGeometry();
        const auto& r_props = GetProperties();

        bounded_3_matrix rotation_matrix;
        std::array<array_3, 3> local_coords;
        ComputeLocalCoordinatesAndRotation(local_coords, rotation_matrix);

        EdgeBeamData beam_data;
        InitializeEdgeBeamData(local_coords, rCurrentProcessInfo, beam_data);

        bounded_2_matrix inv_J;
        double detJ = 0.0;
        CalculateJacobianInverse(local_coords, inv_J, detJ);

        VectorType global_displacements(SystemSize);
        VectorType nodal_values(SystemSize);
        GetNodalValuesVector(nodal_values, global_displacements, rotation_matrix);

        ConstitutiveLaw::Parameters cl_values(r_geometry, r_props, rCurrentProcessInfo);
        auto& r_cl_options = cl_values.GetOptions();
        r_cl_options.Set(ConstitutiveLaw::COMPUTE_STRESS, true);
        r_cl_options.Set(ConstitutiveLaw::COMPUTE_CONSTITUTIVE_TENSOR, true);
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
            mConstitutiveLawVector[i_point]->FinalizeMaterialResponseCauchy(cl_values);
        }
    }

    if constexpr (is_corotational) {
        mpCoordinateTransformation->FinalizeSolutionStep();
    }

    KRATOS_CATCH("BCNThickShellElement3D3N::FinalizeSolutionStep")
}

/***********************************************************************************/
/* Input Verification, Consistent Adaptive Mass & Rayleigh Damping                 */
/***********************************************************************************/

template <bool IS_COROTATIONAL>
int BCNThickShellElement3D3N<IS_COROTATIONAL>::Check(
    const ProcessInfo& rCurrentProcessInfo) const
{
    KRATOS_TRY

    const auto& r_properties = GetProperties();
    KRATOS_ERROR_IF_NOT(GetGeometry().PointsNumber() == 3)
        << "BCNThickShellElement3D3N requires a 3-node triangular geometry." << std::endl;
    KRATOS_ERROR_IF_NOT(mConstitutiveLawVector[0]->GetStrainSize() == 8)
        << "The constitutive law used is not suitable for shell calculations (StrainSize != 8)." << std::endl;

    double thickness = 0.0;
    if (r_properties.Has(THICKNESS)) {
        thickness = r_properties.GetValue(THICKNESS);
    } else {
        mConstitutiveLawVector[0]->GetValue(THICKNESS, thickness);
    }
    KRATOS_ERROR_IF_NOT(thickness > 0.0)
        << "Invalid or missing THICKNESS in BCNThickShellElement3D3N #" << this->Id() << std::endl;

    return mConstitutiveLawVector[0]->Check(r_properties, GetGeometry(), rCurrentProcessInfo);

    KRATOS_CATCH("BCNThickShellElement3D3N::Check")
}

/***********************************************************************************/
/***********************************************************************************/

template <bool IS_COROTATIONAL>
void BCNThickShellElement3D3N<IS_COROTATIONAL>::CalculateMassMatrix(
    MatrixType& rMassMatrix,
    const ProcessInfo& rCurrentProcessInfo)
{
    KRATOS_TRY

    const auto& r_props = GetProperties();

    if (rMassMatrix.size1() != SystemSize || rMassMatrix.size2() != SystemSize) {
        rMassMatrix.resize(SystemSize, SystemSize, false);
    }
    rMassMatrix.clear();

    const bool compute_lumped_mass_matrix =
        StructuralMechanicsElementUtilities::ComputeLumpedMassMatrix(r_props, rCurrentProcessInfo);

    double density = 0.0;
    if (r_props.Has(DENSITY)) {
        density = r_props[DENSITY];
    } else {
        mConstitutiveLawVector[0]->GetValue(DENSITY, density);
        KRATOS_ERROR_IF(density <= 0.0)
            << "DENSITY is null in shell ConstitutiveLaw on element #" << this->Id() << std::endl;
    }

    double thickness = 0.0;
    if (r_props.Has(THICKNESS)) {
        thickness = r_props[THICKNESS];
    } else {
        mConstitutiveLawVector[0]->GetValue(THICKNESS, thickness);
    }

    bounded_3_matrix rotation_matrix;
    std::array<array_3, 3> local_coords;
    ComputeLocalCoordinatesAndRotation(local_coords, rotation_matrix);

    bounded_2_matrix inv_J;
    double detJ = 0.0;
    CalculateJacobianInverse(local_coords, inv_J, detJ);
    const double abs_detJ = std::abs(detJ);
    const double ref_area = 0.5 * abs_detJ;

    if (compute_lumped_mass_matrix) {
        const double nodal_mass = density * thickness * ref_area / 3.0;
        for (IndexType i = 0; i < NumNodes; ++i) {
            const IndexType base = i * DofsPerNode;
            rMassMatrix(base + 0, base + 0) = nodal_mass;
            rMassMatrix(base + 1, base + 1) = nodal_mass;
            rMassMatrix(base + 2, base + 2) = nodal_mass;
        }
    } else {
        // Variationally consistent adaptive mass matrix integrated with the symmetric 12-point
        // Dunavant quadrature rule (exact up to polynomial degree 6 for Nw^T * Nw).
        EdgeBeamData beam_data;
        InitializeEdgeBeamData(local_coords, rCurrentProcessInfo, beam_data);

        const double m_trans = density * thickness;
        const double m_rot = density * thickness * thickness * thickness / 12.0;

        const auto& r_dunavant_ips = GetDunavant12Quadrature();
        ShapeFunctionKinematics kin;

        for (const auto& r_ip : r_dunavant_ips) {
            EvaluateAllFieldsAndNaturalDerivatives(beam_data, r_ip.xi, r_ip.eta, kin);

            const double dA = abs_detJ * r_ip.weight;
            const double c_t = dA * m_trans;
            const double c_r = dA * m_rot;

            noalias(rMassMatrix) += c_t * (
                outer_prod(kin.Nu, kin.Nu) +
                outer_prod(kin.Nv, kin.Nv) +
                outer_prod(kin.Nw, kin.Nw));

            noalias(rMassMatrix) += c_r * (
                outer_prod(kin.Nx, kin.Nx) +
                outer_prod(kin.Ny, kin.Ny) +
                outer_prod(kin.Nz, kin.Nz));
        }

        // Rotate directional consistent mass (coupled u-theta_z and w-theta_x/y) to global frame
        bounded_3_matrix current_R = rotation_matrix;
        if constexpr (is_corotational) {
            const auto cur_lcs = mpCoordinateTransformation->CreateLocalCoordinateSystem();
            const MatrixType& r_orient = cur_lcs.Orientation();
            for (IndexType i = 0; i < 3; ++i) {
                for (IndexType j = 0; j < 3; ++j) {
                    current_R(i, j) = r_orient(i, j);
                }
            }
        }
        RotateLHSToGlobal(rMassMatrix, current_R);
    }

    KRATOS_CATCH("BCNThickShellElement3D3N::CalculateMassMatrix")
}

/***********************************************************************************/
/***********************************************************************************/

template <bool IS_COROTATIONAL>
void BCNThickShellElement3D3N<IS_COROTATIONAL>::CalculateDampingMatrix(
    MatrixType& rDampingMatrix,
    const ProcessInfo& rCurrentProcessInfo)
{
    StructuralMechanicsElementUtilities::CalculateRayleighDampingMatrix(
        *this, rDampingMatrix, rCurrentProcessInfo, SystemSize);
}

/***********************************************************************************/
/* Kinematic State Vectors & Serialization                                         */
/***********************************************************************************/

template <bool IS_COROTATIONAL>
void BCNThickShellElement3D3N<IS_COROTATIONAL>::GetValuesVector(Vector& rValues, int Step) const
{
    const auto& r_geometry = GetGeometry();
    if (rValues.size() != SystemSize) {
        rValues.resize(SystemSize, false);
    }

    for (IndexType i = 0; i < NumNodes; ++i) {
        const array_3& r_disp = r_geometry[i].FastGetSolutionStepValue(DISPLACEMENT, Step);
        const array_3& r_rot  = r_geometry[i].FastGetSolutionStepValue(ROTATION, Step);

        const IndexType index = i * DofsPerNode;
        rValues[index + 0] = r_disp[0];
        rValues[index + 1] = r_disp[1];
        rValues[index + 2] = r_disp[2];
        rValues[index + 3] = r_rot[0];
        rValues[index + 4] = r_rot[1];
        rValues[index + 5] = r_rot[2];
    }
}

/***********************************************************************************/
/***********************************************************************************/

template <bool IS_COROTATIONAL>
void BCNThickShellElement3D3N<IS_COROTATIONAL>::GetFirstDerivativesVector(Vector& rValues, int Step) const
{
    const auto& r_geometry = GetGeometry();
    if (rValues.size() != SystemSize) {
        rValues.resize(SystemSize, false);
    }

    for (IndexType i = 0; i < NumNodes; ++i) {
        const array_3& r_vel     = r_geometry[i].FastGetSolutionStepValue(VELOCITY, Step);
        const array_3& r_ang_vel = r_geometry[i].FastGetSolutionStepValue(ANGULAR_VELOCITY, Step);

        const IndexType index = i * DofsPerNode;
        rValues[index + 0] = r_vel[0];
        rValues[index + 1] = r_vel[1];
        rValues[index + 2] = r_vel[2];
        rValues[index + 3] = r_ang_vel[0];
        rValues[index + 4] = r_ang_vel[1];
        rValues[index + 5] = r_ang_vel[2];
    }
}

/***********************************************************************************/
/***********************************************************************************/

template <bool IS_COROTATIONAL>
void BCNThickShellElement3D3N<IS_COROTATIONAL>::GetSecondDerivativesVector(Vector& rValues, int Step) const
{
    const auto& r_geometry = GetGeometry();
    if (rValues.size() != SystemSize) {
        rValues.resize(SystemSize, false);
    }

    for (IndexType i = 0; i < NumNodes; ++i) {
        const array_3& r_acc     = r_geometry[i].FastGetSolutionStepValue(ACCELERATION, Step);
        const array_3& r_ang_acc = r_geometry[i].FastGetSolutionStepValue(ANGULAR_ACCELERATION, Step);

        const IndexType index = i * DofsPerNode;
        rValues[index + 0] = r_acc[0];
        rValues[index + 1] = r_acc[1];
        rValues[index + 2] = r_acc[2];
        rValues[index + 3] = r_ang_acc[0];
        rValues[index + 4] = r_ang_acc[1];
        rValues[index + 5] = r_ang_acc[2];
    }
}

/***********************************************************************************/
/***********************************************************************************/

template <bool IS_COROTATIONAL>
void BCNThickShellElement3D3N<IS_COROTATIONAL>::save(Serializer& rSerializer) const
{
    KRATOS_SERIALIZE_SAVE_BASE_CLASS(rSerializer, Element);
    int IntMethod = int(GetIntegrationMethod());
    rSerializer.save("IntegrationMethod", IntMethod);
    rSerializer.save("ConstitutiveLawVector", mConstitutiveLawVector);
    if constexpr (is_corotational) {
        rSerializer.save("pCoordinateTransformation", mpCoordinateTransformation);
    }
}

/***********************************************************************************/
/***********************************************************************************/

template <bool IS_COROTATIONAL>
void BCNThickShellElement3D3N<IS_COROTATIONAL>::load(Serializer& rSerializer)
{
    KRATOS_SERIALIZE_LOAD_BASE_CLASS(rSerializer, Element);
    int IntMethod;
    rSerializer.load("IntegrationMethod", IntMethod);
    mThisIntegrationMethod = IntegrationMethod(IntMethod);
    rSerializer.load("ConstitutiveLawVector", mConstitutiveLawVector);
    if constexpr (is_corotational) {
        rSerializer.load("pCoordinateTransformation", mpCoordinateTransformation);
    }
}

/***********************************************************************************/
/***********************************************************************************/

// Either corotational or linear
template class BCNThickShellElement3D3N<true>;
template class BCNThickShellElement3D3N<false>;

} // namespace Kratos