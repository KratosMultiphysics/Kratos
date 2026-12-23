// KRATOS  ___|  |                   |                   |
//       \___ \  __|  __| |   |  __| __| |   |  __| _` | |
//             | |   |    |   | (    |   |   | |   (   | |
//       _____/ \__|_|   \__,_|\___|\__|\__,_|_|  \__,_|_| MECHANICS
//
//  License:         BSD License
//                   license: StructuralMechanicsApplication/license.txt
//
//  Main authors:    Ruben Zorrilla
//

// System includes
#include <array>
#include <map>
#include <set>
#include <string>
#include <vector>

// External includes

// Project includes
#include "includes/checks.h"
#include "includes/define.h"
#include "includes/kratos_flags.h"
#include "includes/ublas_interface.h"
#include "includes/variables.h"
#include "includes/condition.h"
#include "includes/model_part.h"
#include "utilities/math_utils.h"
#include "utilities/geometry_utilities.h"

// Application includes
#include "shell_thick_shifted_boundary_element_3D3N.hpp"
#include "structural_mechanics_application_variables.h"

namespace Kratos
{

template <ShellKinematics TKinematics>
ShellThickShiftedBoundaryElement3D3N<TKinematics>::ShellThickShiftedBoundaryElement3D3N(
    IndexType NewId,
    typename GeometryType::Pointer pGeometry)
    : BaseType(NewId, pGeometry)
{
}

template <ShellKinematics TKinematics>
ShellThickShiftedBoundaryElement3D3N<TKinematics>::ShellThickShiftedBoundaryElement3D3N(
    IndexType NewId,
    typename GeometryType::Pointer pGeometry,
    typename PropertiesType::Pointer pProperties)
    : BaseType(NewId, pGeometry, pProperties)
{
}

template <ShellKinematics TKinematics>
void ShellThickShiftedBoundaryElement3D3N<TKinematics>::CalculateLocalSystem(
    MatrixType& rLeftHandSideMatrix,
    VectorType& rRightHandSideVector,
    const ProcessInfo& rCurrentProcessInfo)
{
    KRATOS_TRY

    // Formulation: 0 = SBM-MLS (default), 1 = SBM-Taylor, 2 = iGap-SBM, 4 = CutFEM
    const auto& r_prop = this->GetProperties();
    const int formulation_type = r_prop.Has(SBM_FORMULATION_TYPE) ? r_prop[SBM_FORMULATION_TYPE] : 0;
    if (formulation_type == 4) {
        CalculateLocalSystemCutFEM(rLeftHandSideMatrix, rRightHandSideVector, rCurrentProcessInfo);
        return;
    }
    KRATOS_ERROR_IF(formulation_type < 0 || formulation_type > 2)
        << "Unknown SBM_FORMULATION_TYPE " << formulation_type << " in Properties " << r_prop.Id() << std::endl;

    // Add the domain contribution
    BaseType::CalculateLocalSystem(rLeftHandSideMatrix, rRightHandSideVector, rCurrentProcessInfo);

    // The INTERFACE flag is set in the layer of elements attached to the surrogate boundary
    // Note that an interface element might have no surrogate edge (i.e. only one node on the surrogate boundary)
    if (this->IsNot(INTERFACE)) {
        return;
    }
    const auto surrogate_faces = GetSurrogateFacesIds();
    if (surrogate_faces.empty()) {
        return;
    }

    ParentData data;
    CalculateParentData(rCurrentProcessInfo, data);

    // Boundary terms in residual form
    Matrix lhs = ZeroMatrix(LocalSize, LocalSize);
    Vector rhs = ZeroVector(LocalSize);
    for (const std::size_t face : surrogate_faces) {
        AddSurrogateEdgeTerms(face, formulation_type, data, lhs, rhs);
    }

    Vector unknown_values(LocalSize);
    this->GetValuesVector(unknown_values);
    noalias(rLeftHandSideMatrix) += lhs;
    noalias(rRightHandSideVector) += rhs - prod(lhs, unknown_values);

    KRATOS_CATCH("")
}

template <ShellKinematics TKinematics>
void ShellThickShiftedBoundaryElement3D3N<TKinematics>::CalculateParentData(
    const ProcessInfo& rCurrentProcessInfo,
    ParentData& rData)
{
    typename BaseType::CalculationData data(this->mpCoordinateTransformation, rCurrentProcessInfo);
    data.CalculateLHS = true;
    data.CalculateRHS = true;
    BaseType::InitializeCalculationData(data);
    for (std::size_t i = 0; i < 3; ++i) {
        data.gpLocations[0][i] = 1.0/3.0;
    }
    data.gpIndex = 0;
    noalias(data.generalizedStrains) = prod(data.B, data.localDisplacements);
    BaseType::CalculateSectionResponse(data);

    // Shape function gradients in the local frame
    const auto& r_lcs = data.LCS0;
    const double x[3] = {r_lcs.X1(), r_lcs.X2(), r_lcs.X3()};
    const double y[3] = {r_lcs.Y1(), r_lcs.Y2(), r_lcs.Y3()};
    for (std::size_t i = 0; i < 3; ++i) {
        const std::size_t j = (i + 1) % 3;
        const std::size_t k = (i + 2) % 3;
        rData.X(i, 0) = x[i];
        rData.X(i, 1) = y[i];
        rData.DN_DX(i, 0) = (y[j] - y[k]) / (2.0 * data.TotalArea);
        rData.DN_DX(i, 1) = (x[k] - x[j]) / (2.0 * data.TotalArea);
    }

    MatrixType T(LocalSize, LocalSize);
    data.LCS.ComputeTotalRotationMatrix(T);
    noalias(rData.B) = prod(data.B, T);
    rData.D = data.D;
    rData.e1 = data.LCS.Vx();
    rData.e2 = data.LCS.Vy();
    rData.e3 = data.LCS.Vz();
}

template <ShellKinematics TKinematics>
void ShellThickShiftedBoundaryElement3D3N<TKinematics>::AddSurrogateEdgeTerms(
    const std::size_t Face,
    const int FormulationType,
    const ParentData& rData,
    Matrix& rLeftHandSide,
    Vector& rRightHandSide)
{
    const auto& r_geom = this->GetGeometry();
    const auto& r_prop = this->GetProperties();

    // Surrogate edge from node a to node b, opposite to node c
    DenseMatrix<unsigned int> nodes_in_faces;
    r_geom.NodesInFaces(nodes_in_faces);
    const std::size_t c = nodes_in_faces(0, Face);
    const std::size_t a = nodes_in_faces(1, Face);
    const std::size_t b = nodes_in_faces(2, Face);
    const auto& r_node_a = r_geom[a];
    const auto& r_node_b = r_geom[b];
    const array_1d<double,2> edge = row(rData.X, b) - row(rData.X, a);
    const double edge_length = norm_2(edge);

    // Element height normal to the surrogate edge and surrogate normal n~ (local frame)
    array_1d<double,2> n_sur = row(rData.DN_DX, c);
    const double h_perp = 1.0 / norm_2(n_sur);
    n_sur *= -h_perp;

    BoundedMatrix<double,6,LocalSize> T_sur;
    CalculateTractionOperator(rData, n_sur, T_sur);

    // SBM-MLS: -<w, T(n~)(u)>; the remaining terms are in the shifted boundary condition
    if (FormulationType == 0) {
        for (const std::size_t i : {a, b}) {
            for (std::size_t d = 0; d < 6; ++d) {
                for (std::size_t j = 0; j < LocalSize; ++j) {
                    rLeftHandSide(i*BlockSize + d, j) -= 0.5 * edge_length * T_sur(d, j);
                }
            }
        }
        return;
    }

    // Distance vectors d_a, d_b from the edge nodes to the true boundary and true normals (local frame)
    // iGap-SBM: closest-point direction of each node (nodal NORMAL). SBM-Taylor: level set gradient of the element
    const bool is_gap = FormulationType == 2;
    array_1d<double,2> n_a, n_b;
    if (is_gap) {
        n_a = CalculateLocalNodalNormal(r_node_a, rData);
        n_b = CalculateLocalNodalNormal(r_node_b, rData);
    } else {
        n_a = ZeroVector(2);
        for (std::size_t i = 0; i < 3; ++i) {
            n_a -= r_geom[i].FastGetSolutionStepValue(DISTANCE) * row(rData.DN_DX, i);
        }
        n_a /= norm_2(n_a);
        n_b = n_a;
    }
    const array_1d<double,2> d_a = r_node_a.FastGetSolutionStepValue(DISTANCE) * n_a;
    const array_1d<double,2> d_b = r_node_b.FastGetSolutionStepValue(DISTANCE) * n_b;

    // Increments of the extended field from the edge nodes to the true boundary
    Matrix shift_a, shift_b;
    CalculateShiftIncrement(rData, a, d_a, 0.5, shift_a);
    CalculateShiftIncrement(rData, b, d_b, 0.5, shift_b);

    // The boundary terms are integrated on e~ (SBM-Taylor) or on its image on the true boundary (iGap-SBM)
    const double weight = is_gap ? norm_2(edge + d_b - d_a) : edge_length;

    const double penalty_coefficient = r_prop.Has(PENALTY_COEFFICIENT) ? r_prop[PENALTY_COEFFICIENT] : 0.0;
    const Matrix rho = CalculatePenaltyMatrix(rData);

    // Boundary data at the mapped point: interpolated from the edge nodes if both have it, otherwise the element value
    auto boundary_data = [&](const Variable<array_1d<double,3>>& rFirst, const Variable<array_1d<double,3>>& rSecond, const double t) {
        Vector values = ZeroVector(6);
        std::size_t start = 0;
        for (const auto* p_variable : {&rFirst, &rSecond}) {
            if (r_node_a.Has(*p_variable) && r_node_b.Has(*p_variable)) {
                subrange(values, start, start + 3) = (1.0 - t) * r_node_a.GetValue(*p_variable) + t * r_node_b.GetValue(*p_variable);
            } else if (this->Has(*p_variable)) {
                subrange(values, start, start + 3) = this->GetValue(*p_variable);
            }
            start += 3;
        }
        return values;
    };

    // Two-point Gauss rule on the edge
    std::vector<double> points = {0.5 - 0.5/std::sqrt(3.0), 0.5 + 0.5/std::sqrt(3.0)};
    std::vector<double> weights = {0.5, 0.5};
    std::vector<double> penalty_weights = {0.5, 0.5};
    for (std::size_t g = 0; g < points.size(); ++g) {
        const double t = points[g];
        const double w = weight * weights[g];
        const double w_penalty = weight * penalty_weights[g] * penalty_coefficient / h_perp;

        // Field on e~ (N) and extended to the true boundary (S)
        Matrix N = ZeroMatrix(6, LocalSize);
        for (std::size_t d = 0; d < 6; ++d) {
            N(d, a*BlockSize + d) = 1.0 - t;
            N(d, b*BlockSize + d) = t;
        }
        const Matrix S = N + (1.0 - t) * shift_a + t * shift_b;

        // True normal n and traction T(n)
        array_1d<double,2> n = (1.0 - t) * n_a + t * n_b;
        n /= norm_2(n);
        if (inner_prod(n, n_sur) < 0.0) {
            n *= -1.0;
        }
        BoundedMatrix<double,6,LocalSize> T_n;
        CalculateTractionOperator(rData, n, T_n);

        // Projection onto the constrained (P) and free (F) components
        const Matrix P = CalculateConstraintProjector(rData, n);
        const Matrix F = IdentityMatrix(6) - P;
        const Matrix S_P = prod(P, S);
        const Vector u_bar = prod(P, boundary_data(DISPLACEMENT, ROTATION, t));
        const Vector t_bar = prod(F, boundary_data(FORCE, MOMENT, t));

        if (is_gap) {
            // Consistency -<S w, T(n)(u)>, adjoint -<T(n)(w), S u - u_bar>, Neumann data <S w, t_bar>
            noalias(rLeftHandSide) -= w * prod(trans(S_P), T_n);
            noalias(rLeftHandSide) -= w * prod(trans(T_n), S_P);
            noalias(rRightHandSide) -= w * prod(trans(T_n), u_bar);
            noalias(rRightHandSide) += w * prod(trans(S), t_bar);
        } else {
            // Consistency -<w, T(n~)(u)>, adjoint -<T(n~)(w), S u - u_bar>,
            // Neumann terms <(n~.n) w, T(n)(u) - t_bar> on the free components
            const double w_free = w * inner_prod(n_sur, n);
            noalias(rLeftHandSide) -= w * prod(trans(N), T_sur);
            noalias(rLeftHandSide) -= w * prod(trans(T_sur), S_P);
            noalias(rLeftHandSide) += w_free * prod(trans(N), Matrix(prod(F, T_n)));
            noalias(rRightHandSide) -= w * prod(trans(T_sur), u_bar);
            noalias(rRightHandSide) += w_free * prod(trans(N), t_bar);
        }

        // Penalty <alpha rho / h S w, S u - u_bar>
        const Matrix rho_S_P = prod(rho, S_P);
        noalias(rLeftHandSide) += w_penalty * prod(trans(S_P), rho_S_P);
        noalias(rRightHandSide) += w_penalty * prod(trans(rho_S_P), u_bar);
    }

    // iGap-SBM: stiffness and load of the element extension between e~ and its image
    if (is_gap) {
        const array_1d<double,2> diagonal_1 = edge + d_b;
        const array_1d<double,2> diagonal_2 = edge - d_a;
        const double gap_area = 0.5 * std::abs(diagonal_1[0]*diagonal_2[1] - diagonal_1[1]*diagonal_2[0]);
        const Matrix DB = prod(rData.D, rData.B);
        noalias(rLeftHandSide) += gap_area * prod(trans(rData.B), DB);

        // Body load per unit area
        // Note that SURFACE_LOAD is copied to the element from the load conditions by the shifted boundary solver
        array_1d<double,3> load = ZeroVector(3);
        if (r_prop.Has(DENSITY) && r_prop.Has(THICKNESS) && r_node_a.SolutionStepsDataHas(VOLUME_ACCELERATION)) {
            load += 0.5 * r_prop[DENSITY] * r_prop[THICKNESS]
                * (r_node_a.FastGetSolutionStepValue(VOLUME_ACCELERATION) + r_node_b.FastGetSolutionStepValue(VOLUME_ACCELERATION));
        }
        if (this->Has(SURFACE_LOAD)) {
            load += this->GetValue(SURFACE_LOAD);
        }
        for (const std::size_t i : {a, b}) {
            for (std::size_t d = 0; d < 3; ++d) {
                rRightHandSide(i*BlockSize + d) += 0.5 * gap_area * load[d];
            }
        }
    }
}

template <ShellKinematics TKinematics>
void ShellThickShiftedBoundaryElement3D3N<TKinematics>::CalculateShiftIncrement(
    const ParentData& rData,
    const std::size_t Vertex,
    const array_1d<double,2>& rDistance,
    const double QuadraticFactor,
    Matrix& rIncrement) const
{
    const auto& r_geom = this->GetGeometry();

    // First-order shift grad(u).d of all components
    rIncrement = ZeroMatrix(6, LocalSize);
    const array_1d<double,3> grad_N_d = prod(rData.DN_DX, rDistance);
    for (std::size_t i = 0; i < 3; ++i) {
        for (std::size_t d = 0; d < 6; ++d) {
            rIncrement(d, i*BlockSize + d) = grad_N_d[i];
        }
    }

    // Rotation-informed second-order shift of the deflection: replace grad(w).d by
    // d.(gamma + phi) + q d.grad(phi).d, with the element shear strain gamma and phi = (-theta_2, theta_1)
    Vector shift_w = rDistance[0] * row(rData.B, 6) + rDistance[1] * row(rData.B, 7);
    for (std::size_t i = 0; i < 3; ++i) {
        const double N_phi = (i == Vertex ? 1.0 : 0.0) + QuadraticFactor * grad_N_d[i];
        for (std::size_t k = 0; k < 3; ++k) {
            shift_w[i*BlockSize + k] -= grad_N_d[i] * rData.e3[k];
            shift_w[i*BlockSize + 3 + k] += N_phi * (rDistance[1] * rData.e1[k] - rDistance[0] * rData.e2[k]);
        }
    }
    for (std::size_t k = 0; k < 3; ++k) {
        for (std::size_t j = 0; j < LocalSize; ++j) {
            rIncrement(k, j) += rData.e3[k] * shift_w[j];
        }
    }

    for (std::size_t i = 0; i < 3; ++i) {
        if (!r_geom[i].Has(LOCAL_AXIS_3)) {
            return;
        }
    }
    array_1d<double,3> n_vertex = ZeroVector(3);
    array_1d<double,3> n_tip = ZeroVector(3);
    for (std::size_t i = 0; i < 3; ++i) {
        array_1d<double,3> n_i = r_geom[i].GetValue(LOCAL_AXIS_3);
        if (inner_prod(n_i, rData.e3) < 0.0) {
            n_i *= -1.0;
        }
        if (i == Vertex) {
            n_vertex = n_i;
        }
        n_tip += ((i == Vertex ? 1.0 : 0.0) + grad_N_d[i]) * n_i;
    }
    n_vertex /= norm_2(n_vertex);
    n_tip /= norm_2(n_tip);
    const array_1d<double,3> d_global = rDistance[0] * rData.e1 + rDistance[1] * rData.e2;
    const array_1d<double,3> n_mean = (1.0 - QuadraticFactor) * n_vertex + QuadraticFactor * n_tip;
    const array_1d<double,3> lever = -inner_prod(n_mean - rData.e3, d_global) * rData.e3;
    const std::size_t r = Vertex*BlockSize + 3;
    rIncrement(0, r + 1) += lever[2];  rIncrement(0, r + 2) -= lever[1];
    rIncrement(1, r + 2) += lever[0];  rIncrement(1, r    ) -= lever[2];
    rIncrement(2, r    ) += lever[1];  rIncrement(2, r + 1) -= lever[0];
}

template <ShellKinematics TKinematics>
array_1d<double,2> ShellThickShiftedBoundaryElement3D3N<TKinematics>::CalculateLocalNodalNormal(
    const Node& rNode,
    const ParentData& rData)
{
    KRATOS_ERROR_IF(!rNode.Has(NORMAL) || norm_2(rNode.GetValue(NORMAL)) == 0.0)
        << "Gap-SBM: surrogate node " << rNode.Id() << " has no NORMAL (outward closest-point direction)." << std::endl;
    const array_1d<double,3>& r_normal = rNode.GetValue(NORMAL);
    array_1d<double,2> local_normal;
    local_normal[0] = inner_prod(r_normal, rData.e1);
    local_normal[1] = inner_prod(r_normal, rData.e2);
    local_normal /= norm_2(local_normal);
    return local_normal;
}

template <ShellKinematics TKinematics>
Matrix ShellThickShiftedBoundaryElement3D3N<TKinematics>::CalculatePenaltyMatrix(const ParentData& rData)
{
    // Norms of the membrane, bending and shear blocks of D
    auto block_norm = [&](const std::size_t Begin, const std::size_t End) -> double {
        return norm_frobenius(Matrix(subrange(rData.D, Begin, End, Begin, End)));
    };
    const double membrane = block_norm(0, 3);
    const double bending = block_norm(3, 6);
    const double shear = block_norm(6, 8);

    // Rotate from the local frame to global components. The local drilling rotation is not penalized
    Matrix rho = ZeroMatrix(6, 6);
    for (std::size_t i = 0; i < 3; ++i) {
        for (std::size_t j = 0; j < 3; ++j) {
            const double in_plane = rData.e1[i]*rData.e1[j] + rData.e2[i]*rData.e2[j];
            rho(i, j) = membrane * in_plane + shear * rData.e3[i]*rData.e3[j];
            rho(3 + i, 3 + j) = bending * in_plane;
        }
    }
    return rho;
}

template <ShellKinematics TKinematics>
array_1d<double,6> ShellThickShiftedBoundaryElement3D3N<TKinematics>::GetConstrainedDofs() const
{
    array_1d<double,6> constrained_dofs(6, 1.0);
    const auto& r_prop = this->GetProperties();
    if (r_prop.Has(SBM_CONSTRAINED_DOFS)) {
        const auto& r_constrained_dofs = r_prop[SBM_CONSTRAINED_DOFS];
        KRATOS_ERROR_IF(r_constrained_dofs.size() != 6)
            << "SBM_CONSTRAINED_DOFS must have size 6 in Properties " << r_prop.Id() << std::endl;
        noalias(constrained_dofs) = r_constrained_dofs;
    }
    return constrained_dofs;
}

template <ShellKinematics TKinematics>
Matrix ShellThickShiftedBoundaryElement3D3N<TKinematics>::CalculateConstraintProjector(
    const ParentData& rData,
    const array_1d<double,2>& rLocalNormal) const
{
    // SBM_CONSTRAINED_DOFS refers to the global axes (SBM_CONSTRAINED_FRAME = 0, default)
    // or to the boundary frame (n, s, e3) with s = e3 x n (SBM_CONSTRAINED_FRAME = 1)
    const auto constrained_dofs = GetConstrainedDofs();
    const auto& r_prop = this->GetProperties();
    Matrix projector = ZeroMatrix(6, 6);
    if (!r_prop.Has(SBM_CONSTRAINED_FRAME) || r_prop[SBM_CONSTRAINED_FRAME] == 0) {
        for (std::size_t d = 0; d < 6; ++d) {
            projector(d, d) = constrained_dofs[d];
        }
        return projector;
    }
    array_1d<double,3> frame[3];
    frame[0] = rLocalNormal[0] * rData.e1 + rLocalNormal[1] * rData.e2;
    frame[2] = rData.e3;
    MathUtils<double>::CrossProduct(frame[1], frame[2], frame[0]);
    for (std::size_t k = 0; k < 3; ++k) {
        for (std::size_t i = 0; i < 3; ++i) {
            for (std::size_t j = 0; j < 3; ++j) {
                projector(i, j) += constrained_dofs[k] * frame[k][i] * frame[k][j];
                projector(3 + i, 3 + j) += constrained_dofs[3 + k] * frame[k][i] * frame[k][j];
            }
        }
    }
    return projector;
}

template <ShellKinematics TKinematics>
void ShellThickShiftedBoundaryElement3D3N<TKinematics>::CalculateTractionOperator(
    const ParentData& rData,
    const array_1d<double,2>& rLocalNormal,
    BoundedMatrix<double,6,LocalSize>& rTraction)
{
    const Matrix DB = prod(rData.D, rData.B);
    const double n1 = rLocalNormal[0];
    const double n2 = rLocalNormal[1];
    for (std::size_t j = 0; j < LocalSize; ++j) {
        const double t1 = n1*DB(0, j) + n2*DB(2, j);
        const double t2 = n1*DB(2, j) + n2*DB(1, j);
        const double m1 = n1*DB(3, j) + n2*DB(5, j);
        const double m2 = n1*DB(5, j) + n2*DB(4, j);
        const double q  = n1*DB(6, j) + n2*DB(7, j);

        // Note that the moments conjugate to the rotations (theta_1, theta_2) are (-m2, m1)
        for (std::size_t k = 0; k < 3; ++k) {
            rTraction(k, j)     = t1*rData.e1[k] + t2*rData.e2[k] + q*rData.e3[k];
            rTraction(3 + k, j) = m1*rData.e2[k] - m2*rData.e1[k];
        }
    }
}

template <ShellKinematics TKinematics>
void ShellThickShiftedBoundaryElement3D3N<TKinematics>::CalculateLocalSystemCutFEM(
    MatrixType& rLeftHandSideMatrix,
    VectorType& rRightHandSideVector,
    const ProcessInfo& rCurrentProcessInfo)
{
    KRATOS_TRY

    const auto& r_geom = this->GetGeometry();
    array_1d<double, 3> dist;
    for (std::size_t i = 0; i < 3; ++i) {
        dist[i] = r_geom[i].FastGetSolutionStepValue(DISTANCE);
    }
    const std::size_t n_pos = (dist[0] > 0.0 ? 1 : 0) + (dist[1] > 0.0 ? 1 : 0) + (dist[2] > 0.0 ? 1 : 0);

    // Domain contribution of the full triangle
    BaseType::CalculateLocalSystem(rLeftHandSideMatrix, rRightHandSideVector, rCurrentProcessInfo);

    if (n_pos == 0) {
        // Fully outside
        rLeftHandSideMatrix = ZeroMatrix(rLeftHandSideMatrix.size1(), rLeftHandSideMatrix.size2());
        rRightHandSideVector = ZeroVector(rRightHandSideVector.size());
        return;
    }
    if (n_pos == 3) {
        // Fully inside
        return;
    }

    double full_area;
    array_1d<double, NumNodes> N_parent;
    BoundedMatrix<double, NumNodes, 2> DN_DX_parent;
    GeometryUtils::CalculateGeometryData(r_geom, DN_DX_parent, N_parent, full_area);

    // Zero of the level set on an edge
    auto edge_intersection = [&](std::size_t a, std::size_t b) -> array_1d<double, 2> {
        const double t = dist[a] / (dist[a] - dist[b]);
        array_1d<double, 2> p;
        p[0] = r_geom[a].X() + t * (r_geom[b].X() - r_geom[a].X());
        p[1] = r_geom[a].Y() + t * (r_geom[b].Y() - r_geom[a].Y());
        return p;
    };

    std::vector<array_1d<double, 2>> cut_points;
    const std::size_t edges[3][2] = {{0, 1}, {1, 2}, {2, 0}};
    for (const auto& e : edges) {
        if ((dist[e[0]] > 0.0) != (dist[e[1]] > 0.0)) {
            cut_points.push_back(edge_intersection(e[0], e[1]));
        }
    }
    KRATOS_ERROR_IF(cut_points.size() != 2)
        << "CutFEM SBM: expected exactly 2 cut points, got " << cut_points.size()
        << " in element " << this->Id() << std::endl;

    const array_1d<double, 2>& P1 = cut_points[0];
    const array_1d<double, 2>& P2 = cut_points[1];

    auto tri_area = [](double px, double py, double qx, double qy, double rx, double ry) {
        return 0.5 * std::abs(px * (qy - ry) + qx * (ry - py) + rx * (py - qy));
    };

    double trimmed_area;
    if (n_pos == 1) {
        // The active part is the triangle at the positive node
        const std::size_t pos_node = (dist[0] > 0.0) ? 0 : ((dist[1] > 0.0) ? 1 : 2);
        trimmed_area = tri_area(r_geom[pos_node].X(), r_geom[pos_node].Y(), P1[0], P1[1], P2[0], P2[1]);
    } else {
        // The active part is the element minus the triangle at the negative node
        const std::size_t neg_node = (dist[0] < 0.0) ? 0 : ((dist[1] < 0.0) ? 1 : 2);
        const double cut_off_area = tri_area(r_geom[neg_node].X(), r_geom[neg_node].Y(), P1[0], P1[1], P2[0], P2[1]);
        trimmed_area = full_area - cut_off_area;
    }

    // Scale the domain contribution with the active area
    const double area_fraction = trimmed_area / full_area;
    rLeftHandSideMatrix *= area_fraction;
    rRightHandSideVector *= area_fraction;

    typename BaseType::CalculationData data(this->mpCoordinateTransformation, rCurrentProcessInfo);
    data.CalculateLHS = true;
    data.CalculateRHS = true;
    BaseType::InitializeCalculationData(data);

    // Displacement-based shear strain in the boundary terms
    if (data.shearFormulation == 0) {
        const double x12 = data.LCS0.X1() - data.LCS0.X2();
        const double x23 = data.LCS0.X2() - data.LCS0.X3();
        const double x31 = data.LCS0.X3() - data.LCS0.X1();
        const double x21 = -x12, x32 = -x23, x13 = -x31;
        const double y12 = data.LCS0.Y1() - data.LCS0.Y2();
        const double y23 = data.LCS0.Y2() - data.LCS0.Y3();
        const double y31 = data.LCS0.Y3() - data.LCS0.Y1();
        const double A2 = 2.0 * data.TotalArea;
        for (std::size_t j = 0; j < LocalSize; ++j) {
            data.B(6, j) = 0.0;
            data.B(7, j) = 0.0;
        }
        data.B(6, 2) = y23 / A2;  data.B(6, 4) = 1.0 / 3.0;
        data.B(7, 2) = x32 / A2;  data.B(7, 3) = -1.0 / 3.0;
        data.B(6, 8) = y31 / A2;  data.B(6, 10) = 1.0 / 3.0;
        data.B(7, 8) = x13 / A2;  data.B(7, 9) = -1.0 / 3.0;
        data.B(6, 14) = y12 / A2; data.B(6, 16) = 1.0 / 3.0;
        data.B(7, 14) = x21 / A2; data.B(7, 15) = -1.0 / 3.0;
    }

    array_1d<double, 3>& gp0 = data.gpLocations[0];
    gp0[0] = 1.0 / 3.0; gp0[1] = 1.0 / 3.0; gp0[2] = 1.0 / 3.0;
    data.gpIndex = 0;
    noalias(data.generalizedStrains) = prod(data.B, data.localDisplacements);
    BaseType::CalculateSectionResponse(data);

    // Outward normal of the cut segment
    array_1d<double, 2> grad_d;
    grad_d[0] = dist[0] * DN_DX_parent(0, 0) + dist[1] * DN_DX_parent(1, 0) + dist[2] * DN_DX_parent(2, 0);
    grad_d[1] = dist[0] * DN_DX_parent(0, 1) + dist[1] * DN_DX_parent(1, 1) + dist[2] * DN_DX_parent(2, 1);
    const double grad_norm = norm_2(grad_d);
    array_1d<double, 2> n_cut;
    n_cut[0] = -grad_d[0] / grad_norm;
    n_cut[1] = -grad_d[1] / grad_norm;

    const double seg_dx = P2[0] - P1[0];
    const double seg_dy = P2[1] - P1[1];
    const double seg_len = std::sqrt(seg_dx * seg_dx + seg_dy * seg_dy);
    const double mid_x = 0.5 * (P1[0] + P2[0]);
    const double mid_y = 0.5 * (P1[1] + P2[1]);

    // Shape functions of the element at the segment midpoint
    array_1d<double, 3> N_mid;
    N_mid[0] = tri_area(mid_x, mid_y, r_geom[1].X(), r_geom[1].Y(), r_geom[2].X(), r_geom[2].Y()) / full_area;
    N_mid[1] = tri_area(mid_x, mid_y, r_geom[2].X(), r_geom[2].Y(), r_geom[0].X(), r_geom[0].Y()) / full_area;
    N_mid[2] = 1.0 - N_mid[0] - N_mid[1];

    // Traction operator on the cut segment
    MatrixType T(LocalSize, LocalSize);
    data.LCS.ComputeTotalRotationMatrix(T);
    const Matrix B_global = prod(data.B, T);
    Matrix R(8, 8);
    this->mSections[0]->GetRotationMatrixForGeneralizedStrains(-(this->mSections[0]->GetOrientationAngle()), R);
    R(6, 7) = -1.0 * R(6, 7);
    R(7, 6) = -1.0 * R(7, 6);
    ParentData parent_data;
    noalias(parent_data.B) = prod(R, B_global);
    parent_data.D = data.D;
    parent_data.e1 = data.LCS.Vx();
    parent_data.e2 = data.LCS.Vy();
    parent_data.e3 = data.LCS.Vz();
    BoundedMatrix<double, 6, LocalSize> traction;
    CalculateTractionOperator(parent_data, n_cut, traction);

    const auto constrained_dofs = GetConstrainedDofs();

    const double penalty_parameter = this->GetProperties().Has(PENALTY_COEFFICIENT)
        ? this->GetProperties()[PENALTY_COEFFICIENT]
        : 0.0;
    const double rho_C = norm_frobenius(data.D);
    const double h_e = std::sqrt(full_area);
    const double aux_weight_penalty = seg_len * penalty_parameter * rho_C / h_e;

    const auto& r_penalty_bc_val = this->GetValue(DISPLACEMENT);
    const auto& r_penalty_bc_val_rot = this->GetValue(ROTATION);
    array_1d<double, 6> bc_values;
    for (std::size_t d = 0; d < 3; ++d) {
        bc_values[d] = r_penalty_bc_val[d];
        bc_values[d + 3] = r_penalty_bc_val_rot[d];
    }

    Vector unknown_values(LocalSize);
    this->GetValuesVector(unknown_values);

    Matrix left_hand_side_cut = ZeroMatrix(rLeftHandSideMatrix.size1(), rLeftHandSideMatrix.size2());
    Vector right_hand_side_cut = ZeroVector(rRightHandSideVector.size());

    for (std::size_t i_node = 0; i_node < NumNodes; ++i_node) {
        const double aux_val = seg_len * N_mid[i_node];
        for (std::size_t d = 0; d < 6; ++d) {
            if (constrained_dofs[d] == 0.0) {
                continue;
            }
            for (std::size_t j_node = 0; j_node < LocalSize; ++j_node) {
                // Consistency
                left_hand_side_cut(i_node * BlockSize + d, j_node) -= aux_val * traction(d, j_node);
                // Adjoint consistency
                left_hand_side_cut(j_node, i_node * BlockSize + d) -= aux_val * traction(d, j_node);
                right_hand_side_cut(j_node) -= aux_val * traction(d, j_node) * bc_values[d];
            }
        }
        // Penalty
        for (std::size_t j_node = 0; j_node < NumNodes; ++j_node) {
            const double aux_2 = aux_weight_penalty * N_mid[i_node] * N_mid[j_node];
            for (std::size_t d = 0; d < 6; ++d) {
                if (constrained_dofs[d] == 0.0) {
                    continue;
                }
                left_hand_side_cut(i_node * BlockSize + d, j_node * BlockSize + d) += aux_2;
            }
        }
        for (std::size_t d = 0; d < 6; ++d) {
            if (constrained_dofs[d] == 0.0) {
                continue;
            }
            right_hand_side_cut(i_node * BlockSize + d) += aux_weight_penalty * N_mid[i_node] * bc_values[d];
        }
    }
    right_hand_side_cut -= prod(left_hand_side_cut, unknown_values);

    rLeftHandSideMatrix += left_hand_side_cut;
    rRightHandSideVector += right_hand_side_cut;

    KRATOS_CATCH("")
}

template <ShellKinematics TKinematics>
void ShellThickShiftedBoundaryElement3D3N<TKinematics>::CalculateLeftHandSide(
    MatrixType& rLeftHandSideMatrix,
    const ProcessInfo& rCurrentProcessInfo)
{
    KRATOS_TRY
    VectorType dummy_rhs;
    CalculateLocalSystem(rLeftHandSideMatrix, dummy_rhs, rCurrentProcessInfo);
    KRATOS_CATCH("")
}

template <ShellKinematics TKinematics>
void ShellThickShiftedBoundaryElement3D3N<TKinematics>::CalculateRightHandSide(
    VectorType& rRightHandSideVector,
    const ProcessInfo& rCurrentProcessInfo)
{
    KRATOS_TRY
    MatrixType dummy_lhs;
    CalculateLocalSystem(dummy_lhs, rRightHandSideVector, rCurrentProcessInfo);
    KRATOS_CATCH("")
}

template <ShellKinematics TKinematics>
int ShellThickShiftedBoundaryElement3D3N<TKinematics>::Check(const ProcessInfo& rCurrentProcessInfo) const
{
    return BaseType::Check(rCurrentProcessInfo);
}

template <ShellKinematics TKinematics>
std::vector<std::size_t> ShellThickShiftedBoundaryElement3D3N<TKinematics>::GetSurrogateFacesIds()
{
    const std::size_t n_faces = 3;
    auto& r_neigh_elems = this->GetValue(NEIGHBOUR_ELEMENTS);

    // Check the current element faces
    // Note that we rely on the fact that the neighbours are sorted according to the faces
    std::vector<std::size_t> surrogate_faces_ids;
    for (std::size_t i_face = 0; i_face < n_faces; ++i_face) {
        auto p_neigh_elem = r_neigh_elems(i_face).get();
        if (p_neigh_elem != nullptr && p_neigh_elem->Is(BOUNDARY)) {
            surrogate_faces_ids.push_back(i_face);
        }
    }

    return surrogate_faces_ids;
}

/**
 * @brief Jump terms of the Gap-SBM on the fictitious edge of one surrogate node
 * The extensions of the two parent elements meet along the edge from the surrogate node to the true boundary.
 * The geometry contains the nodes of both parents
 */
template <ShellKinematics TKinematics>
class SbmGapJumpCondition : public Condition
{
public:
    KRATOS_CLASS_INTRUSIVE_POINTER_DEFINITION(SbmGapJumpCondition);
    using ParentType = ShellThickShiftedBoundaryElement3D3N<TKinematics>;

    SbmGapJumpCondition(IndexType NewId, GeometryType::Pointer pGeometry,
                        Element::Pointer pParent0, Element::Pointer pParent1, std::size_t NodeId)
        : Condition(NewId, pGeometry), mpParents{pParent0, pParent1}, mNodeId(NodeId) {}

    void EquationIdVector(EquationIdVectorType& rResult, const ProcessInfo&) const override
    {
        const auto& r_geom = GetGeometry();
        rResult.resize(6 * r_geom.size(), false);
        std::size_t k = 0;
        for (const auto& r_node : r_geom) {
            rResult[k++] = r_node.GetDof(DISPLACEMENT_X).EquationId();
            rResult[k++] = r_node.GetDof(DISPLACEMENT_Y).EquationId();
            rResult[k++] = r_node.GetDof(DISPLACEMENT_Z).EquationId();
            rResult[k++] = r_node.GetDof(ROTATION_X).EquationId();
            rResult[k++] = r_node.GetDof(ROTATION_Y).EquationId();
            rResult[k++] = r_node.GetDof(ROTATION_Z).EquationId();
        }
    }

    void GetDofList(DofsVectorType& rList, const ProcessInfo&) const override
    {
        const auto& r_geom = GetGeometry();
        rList.resize(6 * r_geom.size());
        std::size_t k = 0;
        for (const auto& r_node : r_geom) {
            rList[k++] = r_node.pGetDof(DISPLACEMENT_X);
            rList[k++] = r_node.pGetDof(DISPLACEMENT_Y);
            rList[k++] = r_node.pGetDof(DISPLACEMENT_Z);
            rList[k++] = r_node.pGetDof(ROTATION_X);
            rList[k++] = r_node.pGetDof(ROTATION_Y);
            rList[k++] = r_node.pGetDof(ROTATION_Z);
        }
    }

    void CalculateLeftHandSide(MatrixType& rLeftHandSideMatrix, const ProcessInfo& rCurrentProcessInfo) override
    {
        VectorType rhs;
        CalculateLocalSystem(rLeftHandSideMatrix, rhs, rCurrentProcessInfo);
    }

    void CalculateRightHandSide(VectorType& rRightHandSideVector, const ProcessInfo& rCurrentProcessInfo) override
    {
        MatrixType lhs;
        CalculateLocalSystem(lhs, rRightHandSideVector, rCurrentProcessInfo);
    }

    void CalculateLocalSystem(MatrixType& rLeftHandSideMatrix, VectorType& rRightHandSideVector,
                              const ProcessInfo& rCurrentProcessInfo) override
    {
        const auto& r_geom = GetGeometry();
        const std::size_t n_u = 6 * r_geom.size();
        rLeftHandSideMatrix = ZeroMatrix(n_u, n_u);
        rRightHandSideVector = ZeroVector(n_u);

        typename ParentType::ParentData data[2];
        ParentType* p_parent[2];
        for (std::size_t k = 0; k < 2; ++k) {
            p_parent[k] = dynamic_cast<ParentType*>(mpParents[k].get());
            KRATOS_ERROR_IF(p_parent[k] == nullptr) << "SbmGapJumpCondition: parent is not a shifted-boundary shell" << std::endl;
            p_parent[k]->CalculateParentData(rCurrentProcessInfo, data[k]);
        }

        // Distance vector of the surrogate node in the local frame of each parent
        const auto& r_node = r_geom[GetLocalIndex(mNodeId)];
        const double distance = r_node.FastGetSolutionStepValue(DISTANCE);
        array_1d<double,2> d_local[2];
        for (std::size_t k = 0; k < 2; ++k) {
            d_local[k] = distance * ParentType::CalculateLocalNodalNormal(r_node, data[k]);
        }
        const array_1d<double,3> d_global = d_local[0][0] * data[0].e1 + d_local[0][1] * data[0].e2;
        const double d_length = norm_2(d_global);
        if (d_length < 1.0e-14) {
            return;
        }

        Matrix jump = ZeroMatrix(6, n_u);
        Matrix mean_traction = ZeroMatrix(6, n_u);
        Matrix rho = ZeroMatrix(6, 6);
        double h = 0.0;
        for (std::size_t k = 0; k < 2; ++k) {
            // Unit normal to the fictitious edge in the plane of parent k, pointing from parent 0 to parent 1
            // (outward for parent 0, inward for parent 1); on a fold, the two normals are not opposite
            array_1d<double,2> n_local;
            n_local[0] = d_local[k][1];
            n_local[1] = -d_local[k][0];
            n_local /= norm_2(n_local);
            const array_1d<double,3> n_global = n_local[0] * data[k].e1 + n_local[1] * data[k].e2;
            const array_1d<double,3> side = (k == 0) ? array_1d<double,3>(r_node.Coordinates() - mpParents[0]->GetGeometry().Center())
                                                     : array_1d<double,3>(mpParents[1]->GetGeometry().Center() - r_node.Coordinates());
            if (inner_prod(n_global, side) < 0.0) {
                n_local *= -1.0;
            }
            BoundedMatrix<double,6,ParentType::LocalSize> traction;
            ParentType::CalculateTractionOperator(data[k], n_local, traction);

            // The factor 1/3 of the quadratic part gives the exact integral of the jump over the fictitious edge
            const auto& r_parent_geom = mpParents[k]->GetGeometry();
            std::size_t vertex = 0;
            while (r_parent_geom[vertex].Id() != mNodeId) {
                ++vertex;
            }
            Matrix shift;
            p_parent[k]->CalculateShiftIncrement(data[k], vertex, d_local[k], 1.0/3.0, shift);

            const double sign = (k == 0) ? 1.0 : -1.0;
            for (std::size_t i = 0; i < 3; ++i) {
                const std::size_t u = GetLocalIndex(r_parent_geom[i].Id());
                for (std::size_t c = 0; c < 6; ++c) {
                    for (std::size_t r = 0; r < 6; ++r) {
                        jump(r, 6*u + c) += sign * shift(r, 6*i + c);
                        mean_traction(r, 6*u + c) += 0.5 * traction(r, 6*i + c);
                    }
                }
            }

            // Penalty scaling and element height, averaged over the parents
            noalias(rho) += 0.5 * ParentType::CalculatePenaltyMatrix(data[k]);
            DenseMatrix<unsigned int> nodes_in_faces;
            r_parent_geom.NodesInFaces(nodes_in_faces);
            const std::size_t opposite_node = nodes_in_faces(0, p_parent[k]->GetSurrogateFacesIds()[0]);
            h += 0.5 / norm_2(row(data[k].DN_DX, opposite_node));
        }

        const auto& r_prop = mpParents[0]->GetProperties();
        const double gamma = r_prop.Has(PENALTY_COEFFICIENT) ? r_prop[PENALTY_COEFFICIENT] : 0.0;

        // Consistency, adjoint and penalty terms
        const Matrix consistency = prod(trans(jump), mean_traction);
        const Matrix rho_jump = prod(rho, jump);
        noalias(rLeftHandSideMatrix) -= 0.5 * d_length * (consistency + trans(consistency));
        noalias(rLeftHandSideMatrix) += 0.25 * gamma * d_length / h * prod(trans(jump), rho_jump);

        Vector unknown_values(n_u);
        for (std::size_t i = 0; i < r_geom.size(); ++i) {
            for (std::size_t c = 0; c < 3; ++c) {
                unknown_values[6*i + c] = r_geom[i].FastGetSolutionStepValue(DISPLACEMENT)[c];
                unknown_values[6*i + 3 + c] = r_geom[i].FastGetSolutionStepValue(ROTATION)[c];
            }
        }
        noalias(rRightHandSideVector) = -prod(rLeftHandSideMatrix, unknown_values);
    }

private:
    Element::Pointer mpParents[2];
    std::size_t mNodeId;

    std::size_t GetLocalIndex(const std::size_t NodeId) const
    {
        const auto& r_geom = GetGeometry();
        for (std::size_t i = 0; i < r_geom.size(); ++i) {
            if (r_geom[i].Id() == NodeId) {
                return i;
            }
        }
        KRATOS_ERROR << "SbmGapJumpCondition: node " << NodeId << " is not in the condition" << std::endl;
    }
};

template <ShellKinematics TKinematics>
void ShellThickShiftedBoundaryElement3D3N<TKinematics>::CreateGapJumpConditions(ModelPart& rModelPart, ModelPart& rDestination)
{
    // Parent elements of each surrogate node
    std::map<std::size_t, std::vector<Element::Pointer>> parents_of_node;
    for (auto it = rModelPart.ElementsBegin(); it != rModelPart.ElementsEnd(); ++it) {
        Element::Pointer p_elem = *(it.base());
        auto* p_sbm = dynamic_cast<ShellThickShiftedBoundaryElement3D3N<TKinematics>*>(p_elem.get());
        if (p_sbm == nullptr || !p_sbm->Is(INTERFACE) || (p_sbm->IsDefined(ACTIVE) && p_sbm->IsNot(ACTIVE))) {
            continue;
        }
        DenseMatrix<unsigned int> nodes_in_faces;
        p_elem->GetGeometry().NodesInFaces(nodes_in_faces);
        for (const std::size_t face : p_sbm->GetSurrogateFacesIds()) {
            parents_of_node[p_elem->GetGeometry()[nodes_in_faces(1, face)].Id()].push_back(p_elem);
            parents_of_node[p_elem->GetGeometry()[nodes_in_faces(2, face)].Id()].push_back(p_elem);
        }
    }

    std::size_t next_id = 1;
    for (const auto& r_cond : rModelPart.GetRootModelPart().Conditions()) {
        next_id = std::max(next_id, r_cond.Id() + 1);
    }
    std::size_t n_created = 0;
    for (const auto& [node_id, r_parents] : parents_of_node) {
        if (r_parents.size() != 2 || r_parents[0]->Id() == r_parents[1]->Id()) {
            continue;
        }
        Geometry<Node>::PointsArrayType points;
        std::set<std::size_t> seen;
        for (const auto& p_parent : r_parents) {
            auto& r_parent_geom = p_parent->GetGeometry();
            for (std::size_t i = 0; i < r_parent_geom.size(); ++i) {
                if (seen.insert(r_parent_geom[i].Id()).second) {
                    points.push_back(r_parent_geom(i));
                }
            }
        }
        auto p_geom = Kratos::make_shared<Geometry<Node>>(points);
        auto p_cond = Kratos::make_intrusive<SbmGapJumpCondition<TKinematics>>(next_id++, p_geom, r_parents[0], r_parents[1], node_id);
        p_cond->SetProperties(r_parents[0]->pGetProperties());
        p_cond->Set(ACTIVE, true);
        rDestination.AddCondition(p_cond);
        ++n_created;
    }
    KRATOS_INFO("CreateGapJumpConditions") << n_created << " jump conditions created" << std::endl;
}

template class ShellThickShiftedBoundaryElement3D3N<ShellKinematics::NONLINEAR_COROTATIONAL>;

} // Namespace Kratos
