// KRATOS  ___|  |                   |                   |
//       \___ \  __|  __| |   |  __| __| |   |  __| _` | |
//             | |   |    |   | (    |   |   | |   (   | |
//       _____/ \__|_|   \__,_|\___|\__|\__,_|_|  \__,_|_| MECHANICS
//
//  License:         BSD License
//                   license: StructuralMechanicsApplication/license.txt
//
//  Main authors:    Ruben Zorrilla
//                   Ricky Aristio
//

// System includes

// External includes

// Project includes
#include "includes/constitutive_law.h"
#include "utilities/math_utils.h"

// Application includes
#include "displacement_shell_shifted_boundary_condition.h"
#include "structural_mechanics_application_variables.h"

namespace Kratos
{

// Public Life Cycle //////////////////////////////////////////////////////////

DisplacementShellShiftedBoundaryCondition::DisplacementShellShiftedBoundaryCondition(
    IndexType NewId,
    Geometry<Node>::Pointer pGeometry)
    : Condition(NewId, pGeometry)
{
}

DisplacementShellShiftedBoundaryCondition::DisplacementShellShiftedBoundaryCondition(
    IndexType NewId,
    Geometry<Node>::Pointer pGeometry,
    Properties::Pointer pProperties)
    : Condition(NewId, pGeometry, pProperties)
{
}

DisplacementShellShiftedBoundaryCondition::DisplacementShellShiftedBoundaryCondition(
    IndexType NewId,
    const NodesArrayType& ThisNodes)
    :Condition(NewId, ThisNodes)
{
}

DisplacementShellShiftedBoundaryCondition::~DisplacementShellShiftedBoundaryCondition()
{
}

// Public Operations //////////////////////////////////////////////////////////

Condition::Pointer DisplacementShellShiftedBoundaryCondition::Create(
    IndexType NewId,
    NodesArrayType const& ThisNodes,
    Properties::Pointer pProperties) const
{
    return Kratos::make_intrusive<DisplacementShellShiftedBoundaryCondition>(NewId, GetGeometry().Create(ThisNodes), pProperties);
}

Condition::Pointer DisplacementShellShiftedBoundaryCondition::Create(
    IndexType NewId,
    GeometryType::Pointer pGeom,
    Properties::Pointer pProperties) const
{
    return Kratos::make_intrusive<DisplacementShellShiftedBoundaryCondition>(NewId, pGeom, pProperties);
}

void DisplacementShellShiftedBoundaryCondition::EquationIdVector(
    EquationIdVectorType& rResult,
    const ProcessInfo& rCurrentProcessInfo) const
{
    KRATOS_TRY

    // Resize the equation ids. vector
    const auto &r_geometry = this->GetGeometry();
    const SizeType n_nodes = r_geometry.PointsNumber();
    const SizeType n_dim = 6;
    const SizeType local_size = n_dim * n_nodes;

    if (rResult.size() != local_size) {
        rResult.resize(local_size, false);
    }

    // Fill the equation ids. vector from the condition DOFs
    const SizeType disp_x_pos = r_geometry[0].GetDofPosition(DISPLACEMENT_X);
    for (std::size_t i = 0; i < n_nodes; ++i){
        rResult[i*n_dim] = r_geometry[i].GetDof(DISPLACEMENT_X, disp_x_pos).EquationId();
        rResult[i*n_dim +1] = r_geometry[i].GetDof(DISPLACEMENT_Y, disp_x_pos + 1).EquationId();
        rResult[i*n_dim +2] = r_geometry[i].GetDof(DISPLACEMENT_Z, disp_x_pos + 2).EquationId();
        rResult[i*n_dim +3] = r_geometry[i].GetDof(ROTATION_X, disp_x_pos + 3).EquationId();
        rResult[i*n_dim +4] = r_geometry[i].GetDof(ROTATION_Y, disp_x_pos + 4).EquationId();
        rResult[i*n_dim +5] = r_geometry[i].GetDof(ROTATION_Z, disp_x_pos + 5).EquationId();
    }

    KRATOS_CATCH("")
}

void DisplacementShellShiftedBoundaryCondition::GetDofList(
    DofsVectorType& rConditionalDofList,
    const ProcessInfo& rCurrentProcessInfo) const
{
    KRATOS_TRY

    // Resize the DOFs vector
    const auto& r_geometry = this->GetGeometry();
    const SizeType n_nodes = r_geometry.PointsNumber();
    const SizeType n_dim = 6;
    const SizeType local_size = n_dim * n_nodes;
    if (rConditionalDofList.size() != local_size){
        rConditionalDofList.resize(local_size);
    }

    // Fill the DOFs vector from the condition nodes
    for (std::size_t i = 0; i < n_nodes; ++i) {
        rConditionalDofList[i*n_dim] = r_geometry[i].pGetDof(DISPLACEMENT_X);
        rConditionalDofList[i*n_dim + 1] = r_geometry[i].pGetDof(DISPLACEMENT_Y);
        rConditionalDofList[i*n_dim + 2] = r_geometry[i].pGetDof(DISPLACEMENT_Z);
        rConditionalDofList[i*n_dim + 3] = r_geometry[i].pGetDof(ROTATION_X);
        rConditionalDofList[i*n_dim + 4] = r_geometry[i].pGetDof(ROTATION_Y);
        rConditionalDofList[i*n_dim + 5] = r_geometry[i].pGetDof(ROTATION_Z);
    }

    KRATOS_CATCH("")
}

void DisplacementShellShiftedBoundaryCondition::Initialize(const ProcessInfo &rCurrentProcessInfo)
{
    // Get the parent constitutive law from the properties and clone them to be current properties
    // Note that we are assuming that the parent properties were assigned as properties when creating the condition
    const auto& r_prop = GetProperties();
    const auto p_cons_law = r_prop[CONSTITUTIVE_LAW];
    const auto& r_N = this->GetValue(SHAPE_FUNCTIONS_VECTOR);
    if (p_cons_law != nullptr) {
        this->SetValue(CONSTITUTIVE_LAW, p_cons_law->Clone());
        this->GetValue(CONSTITUTIVE_LAW)->InitializeMaterial(r_prop, GetGeometry(), r_N);
    } else {
        KRATOS_ERROR << "A constitutive law needs to be specified in condition " << this->Id() << "." << std::endl;
    }
}

void DisplacementShellShiftedBoundaryCondition::CalculateLocalSystem(
    MatrixType& rLeftHandSideMatrix,
    VectorType& rRightHandSideVector,
    const ProcessInfo& rCurrentProcessInfo)
{
    KRATOS_TRY

    // Get problem dimensions
    const SizeType n_dim = 6;

    // Check (and resize) LHS and RHS matrix
    const auto& r_geometry = this->GetGeometry();
    const std::size_t n_nodes = r_geometry.PointsNumber();
    const std::size_t local_size = n_nodes * n_dim;

    if (rRightHandSideVector.size() != local_size) {
        rRightHandSideVector.resize(local_size, false);
    }
    if (rLeftHandSideMatrix.size1() != local_size || rLeftHandSideMatrix.size2() != local_size) {
        rLeftHandSideMatrix.resize(local_size, local_size, false);
    }

    // Set LHS and RHS to zero
    noalias(rRightHandSideVector) = ZeroVector(local_size);
    noalias(rLeftHandSideMatrix) = ZeroMatrix(local_size, local_size);

    // This condition carries the boundary terms of SBM-MLS only (SBM_FORMULATION_TYPE = 0, default). The meshless utility
    // also creates it for SBM-Taylor (1) and iGap-SBM (2), whose boundary terms are all computed in the element
    const auto& r_prop = GetProperties();
    const int sbm_formulation_type = r_prop.Has(SBM_FORMULATION_TYPE) ? r_prop[SBM_FORMULATION_TYPE] : 0;
    if (sbm_formulation_type != 0) {
        return;
    }

    // Get meshless geometry data
    const double w = GetValue(INTEGRATION_WEIGHT);
    const double h = GetValue(ELEMENT_H);
    const auto& r_N = GetValue(SHAPE_FUNCTIONS_VECTOR);
    const auto& r_DN_DX = GetValue(SHAPE_FUNCTIONS_GRADIENT_MATRIX);
    array_1d<double,3> normal = GetValue(NORMAL);
    normal /= norm_2(normal);

    // Local orthonormal frame of the split element T
    const array_1d<double,3>& local_e1 = GetValue(LOCAL_AXIS_1);
    const array_1d<double,3>& local_e2 = GetValue(LOCAL_AXIS_2);
    array_1d<double,3> local_e3;
    MathUtils<double>::CrossProduct(local_e3, local_e1, local_e2);

    // Get unknown values
    Vector unknown_values = ZeroVector(local_size);
    for (std::size_t i_node = 0; i_node < n_nodes; ++i_node) {
        const auto& r_disp = r_geometry[i_node].FastGetSolutionStepValue(DISPLACEMENT);
        const auto& r_rot = r_geometry[i_node].FastGetSolutionStepValue(ROTATION);
        for (std::size_t d = 0; d < 3; ++d) {
            unknown_values(i_node*n_dim + d) = r_disp[d];
            unknown_values(i_node*n_dim + d + 3) = r_rot[d];
        }
    }

    // Plane-stress constitutive matrix (the material is linear elastic, so that the strain is irrelevant)
    const auto p_cons_law = this->GetValue(CONSTITUTIVE_LAW);
    const SizeType strain_size = p_cons_law->GetStrainSize();
    Vector strain_vect = ZeroVector(strain_size);
    Vector stress_vect = ZeroVector(strain_size);
    Matrix C_mat(strain_size, strain_size);
    ConstitutiveLaw::Parameters cons_law_values(r_geometry, r_prop, rCurrentProcessInfo);
    cons_law_values.SetShapeFunctionsValues(r_N);
    cons_law_values.SetStressVector(stress_vect);
    cons_law_values.SetStrainVector(strain_vect);
    cons_law_values.SetConstitutiveMatrix(C_mat);
    auto& r_cons_law_options = cons_law_values.GetOptions();
    r_cons_law_options.Set(ConstitutiveLaw::COMPUTE_STRESS, false);
    r_cons_law_options.Set(ConstitutiveLaw::COMPUTE_CONSTITUTIVE_TENSOR, true);
    r_cons_law_options.Set(ConstitutiveLaw::USE_ELEMENT_PROVIDED_STRAIN, true);
    p_cons_law->CalculateMaterialResponseCauchy(cons_law_values);

    // Section constitutive matrix: membrane (0-2), bending (3-5) and transverse shear (6-7)
    const double thickness = r_prop[THICKNESS];
    Matrix D = ZeroMatrix(8, 8);
    for (std::size_t i = 0; i < 3; ++i) {
        for (std::size_t j = 0; j < 3; ++j) {
            D(i, j) = C_mat(i, j) * thickness;
            D(i + 3, j + 3) = C_mat(i, j) / 12.0 * thickness * thickness * thickness;
        }
    }

    // Shear formulation of the element: DSG (SHELL_SHEAR_FORMULATION = 0, default) or displacement-based
    const int shell_shear_formulation = r_prop.Has(SHELL_SHEAR_FORMULATION) ? r_prop[SHELL_SHEAR_FORMULATION] : 0;

    // Stenberg factor of the shear stiffness (DSG only, as in the element), with h_e the longest edge of T. 
    KRATOS_ERROR_IF_NOT(Has(NODAL_H)) << "Condition " << Id() << " has no NODAL_H (longest edge of the split element)." << std::endl;
    const double h_e = GetValue(NODAL_H);
    double alpha = 0.1;
    const double shear_stabilization = (shell_shear_formulation == 0)
        ? (thickness*thickness) / (thickness*thickness + alpha*h_e*h_e)
        : 1.0;
    const double shear_stiffness = D(2,2) * 5.0 / 6.0;
    D(6,6) = shear_stiffness * shear_stabilization;
    D(7,7) = shear_stiffness * shear_stabilization;

    // Strain matrix of the extended field: membrane and bending rows
    Matrix B_mat_shell = ZeroMatrix(8, local_size);
    for (IndexType i = 0; i < n_nodes; ++i) {
        const IndexType initial_index = i*n_dim;
        for (std::size_t k = 0; k < 3; ++k) {
            B_mat_shell(0, initial_index + k) = r_DN_DX(i, 0) * local_e1[k];
            B_mat_shell(1, initial_index + k) = r_DN_DX(i, 1) * local_e2[k];
            B_mat_shell(2, initial_index + k) = r_DN_DX(i, 1) * local_e1[k] + r_DN_DX(i, 0) * local_e2[k];

            B_mat_shell(3, initial_index + 3 + k) = r_DN_DX(i, 0) * local_e2[k];
            B_mat_shell(4, initial_index + 3 + k) = -r_DN_DX(i, 1) * local_e1[k];
            B_mat_shell(5, initial_index + 3 + k) = -r_DN_DX(i, 0) * local_e1[k] + r_DN_DX(i, 1) * local_e2[k];
        }
    }

    // Shear rows, with the shear formulation of the element
    if (shell_shear_formulation == 0 && Has(SBM_DSG_SHEAR_OPERATOR)) {
        const auto& r_dsg_shear = GetValue(SBM_DSG_SHEAR_OPERATOR);
        for (std::size_t j = 0; j < local_size; ++j) {
            B_mat_shell(6, j) = r_dsg_shear(0, j);
            B_mat_shell(7, j) = r_dsg_shear(1, j);
        }
    } else {
        for (IndexType i = 0; i < n_nodes; ++i) {
            const IndexType initial_index = i*n_dim;
            for (std::size_t k = 0; k < 3; ++k) {
                B_mat_shell(6, initial_index + k)     = r_DN_DX(i, 0) * local_e3[k];
                B_mat_shell(6, initial_index + 3 + k) = r_N[i] * local_e2[k];
                B_mat_shell(7, initial_index + k)     = r_DN_DX(i, 1) * local_e3[k];
                B_mat_shell(7, initial_index + 3 + k) = -r_N[i] * local_e1[k];
            }
        }
    }

    // Get Dirichlet BC imposition data
    const auto& r_bc_val = GetValue(DISPLACEMENT);
    const auto& r_bc_val_rot = GetValue(ROTATION);
    Vector bc_values = ZeroVector(6);
    for (std::size_t d = 0; d < 3; ++d) {
        bc_values[d] = r_bc_val[d];
        bc_values[d + 3] = r_bc_val_rot[d];
    }
    const double gamma = r_prop.Has(PENALTY_COEFFICIENT) ? r_prop[PENALTY_COEFFICIENT] : 0.0;

    // Constrained components (1: Dirichlet, 0: free), all constrained by default
    array_1d<double, 6> constrained_dofs(6, 1.0);
    if (r_prop.Has(SBM_CONSTRAINED_DOFS)) {
        const auto& r_constrained_dofs = r_prop[SBM_CONSTRAINED_DOFS];
        KRATOS_ERROR_IF(r_constrained_dofs.size() != 6)
            << "SBM_CONSTRAINED_DOFS must have size 6 (ux,uy,uz,rx,ry,rz) in Properties " << r_prop.Id() << std::endl;
        for (std::size_t d = 0; d < 6; ++d) {
            constrained_dofs[d] = r_constrained_dofs[d];
        }
    }

    // Selector P of the constrained components. SBM_CONSTRAINED_FRAME = 0 (default): global components, P = diag(mask).
    // 1: components in the boundary frame (n, s, e3), with n the true conormal (NORMAL projected onto the element plane)
    // and s = e3 x n, P = Q^T diag(mask) Q for the displacement and the rotation block
    const int constrained_frame = r_prop.Has(SBM_CONSTRAINED_FRAME) ? r_prop[SBM_CONSTRAINED_FRAME] : 0;
    Matrix Psel = ZeroMatrix(6, 6);
    if (constrained_frame == 0) {
        for (std::size_t d = 0; d < 6; ++d) {
            Psel(d, d) = constrained_dofs[d];
        }
    } else {
        array_1d<double,3> q[3];
        q[0] = normal - inner_prod(normal, local_e3) * local_e3;
        q[0] /= norm_2(q[0]);
        q[2] = local_e3;
        MathUtils<double>::CrossProduct(q[1], q[2], q[0]);
        for (std::size_t a = 0; a < 3; ++a) {
            for (std::size_t i = 0; i < 3; ++i) {
                for (std::size_t j = 0; j < 3; ++j) {
                    Psel(i, j) += constrained_dofs[a] * q[a][i] * q[a][j];
                    Psel(3 + i, 3 + j) += constrained_dofs[3 + a] * q[a][i] * q[a][j];
                }
            }
        }
    }

    // Value operator E (6 x local_size) of the extended field at the point x_G on Gamma, (E u)_c = sum_j N_j u_jc.
    Matrix E_val = ZeroMatrix(6, local_size);
    for (std::size_t j = 0; j < n_nodes; ++j) {
        for (std::size_t c = 0; c < 6; ++c) {
            E_val(c, j*n_dim + c) = r_N[j];
        }
    }
    // Second-order shift of the deflection from the nodes to the integration point: 0.5 N_j theta_j x (x_g - x_j)
    array_1d<double,3> x_g = ZeroVector(3);
    for (std::size_t j = 0; j < n_nodes; ++j) {
        x_g += r_N[j] * r_geometry[j].Coordinates();
    }
    Vector delta = ZeroVector(local_size);
    for (std::size_t j = 0; j < n_nodes; ++j) {
        const array_1d<double,3> dx = x_g - r_geometry[j].Coordinates();
        const double d0 = inner_prod(dx, local_e1);
        const double d1 = inner_prod(dx, local_e2);
        for (std::size_t c = 0; c < 3; ++c) {
            delta[j*n_dim + 3 + c] += 0.5 * r_N[j] * (-d0 * local_e2[c] + d1 * local_e1[c]);
        }
    }
    for (std::size_t c = 0; c < 3; ++c) {
        for (std::size_t k = 0; k < local_size; ++k) {
            E_val(c, k) += local_e3[c] * delta[k];
        }
    }

    // 1. Penalty term on the constrained components
    double rho_membrane_sq = 0.0, rho_bending_sq = 0.0, rho_shear_sq = 0.0;
    for (std::size_t i = 0; i < 3; ++i) {
        for (std::size_t j = 0; j < 3; ++j) {
            rho_membrane_sq += D(i, j) * D(i, j);
            rho_bending_sq += D(i + 3, j + 3) * D(i + 3, j + 3);
        }
    }
    for (std::size_t i = 6; i < 8; ++i) {
        for (std::size_t j = 6; j < 8; ++j) {
            rho_shear_sq += D(i, j) * D(i, j);
        }
    }
    const double w_u[3] = {std::sqrt(rho_membrane_sq), std::sqrt(rho_membrane_sq), std::sqrt(rho_shear_sq)};
    const double w_r[3] = {std::sqrt(rho_bending_sq), std::sqrt(rho_bending_sq), 0.0};
    const array_1d<double,3> e_loc[3] = {local_e1, local_e2, local_e3};
    BoundedMatrix<double,6,6> rho_mat = ZeroMatrix(6, 6);
    for (std::size_t i = 0; i < 3; ++i) {
        for (std::size_t j = 0; j < 3; ++j) {
            for (std::size_t k = 0; k < 3; ++k) {
                rho_mat(i, j) += e_loc[k][i] * w_u[k] * e_loc[k][j];
                rho_mat(3 + i, 3 + j) += e_loc[k][i] * w_r[k] * e_loc[k][j];
            }
        }
    }
    const Matrix P_rho = prod(Psel, rho_mat);
    noalias(rho_mat) = prod(P_rho, Psel);

    const double penalty_weight = w * gamma / h;
    const Matrix rho_E = prod(rho_mat, E_val);
    const Matrix K_penalty = penalty_weight * Matrix(prod(trans(E_val), rho_E));
    rLeftHandSideMatrix += K_penalty;
    rRightHandSideVector -= prod(K_penalty, unknown_values);
    rRightHandSideVector += penalty_weight * prod(trans(E_val), Vector(prod(rho_mat, bc_values)));

    // 2. Adjoint consistency term on the constrained components, -<T(E_h v) n, E_h u - u_bar>
    Matrix traction_proj = ZeroMatrix(local_size, 6);
    CalculateBtransCProjectionLinearisation(D, B_mat_shell, normal, local_e1, local_e2, local_e3, traction_proj);
    const Matrix P_E = prod(Psel, E_val);
    const Vector P_bc_values = prod(Psel, bc_values);
    const Matrix K_adjoint = prod(traction_proj, P_E);
    rLeftHandSideMatrix -= w * K_adjoint;
    rRightHandSideVector -= w * prod(traction_proj, P_bc_values);
    rRightHandSideVector += w * prod(K_adjoint, unknown_values);

    // 3. Neumann term on the free components, +<E_h v, T(u_h) n - t_bar>
    bool any_free = false;
    for (std::size_t d = 0; d < 6; ++d) {
        any_free = any_free || constrained_dofs[d] == 0.0;
    }
    if (any_free) {
        KRATOS_ERROR_IF_NOT(Has(SBM_OWN_FLUX_OPERATOR)) << "Condition " << Id()
            << " has no SBM_OWN_FLUX_OPERATOR (needed for the Neumann term, eq. (11) of Zorrilla et al. 2024)." << std::endl;
        const Matrix& r_own = GetValue(SBM_OWN_FLUX_OPERATOR);
        const std::size_t shear_row = (shell_shear_formulation == 0) ? 6 : 8;
        Matrix B_own(8, local_size);
        for (std::size_t j = 0; j < local_size; ++j) {
            for (std::size_t r = 0; r < 6; ++r) {
                B_own(r, j) = r_own(r, j);
            }
            B_own(6, j) = r_own(shear_row, j);
            B_own(7, j) = r_own(shear_row + 1, j);
        }
        Matrix D_own = D;
        D_own(6,6) = shear_stiffness;
        D_own(7,7) = shear_stiffness;
        Matrix own_traction_proj = ZeroMatrix(local_size, 6);
        CalculateBtransCProjectionLinearisation(D_own, B_own, normal, local_e1, local_e2, local_e3, own_traction_proj);

        array_1d<double,6> t_bar = ZeroVector(6);
        for (std::size_t d = 0; d < 3; ++d) {
            if (Has(FORCE)) t_bar[d] = GetValue(FORCE)[d];
            if (Has(MOMENT)) t_bar[d + 3] = GetValue(MOMENT)[d];
        }

        const Matrix P_free = IdentityMatrix(6) - Psel;
        const Matrix T_free = trans(prod(own_traction_proj, P_free));   // (I - P) T, 6 x local_size
        const Vector t_free = prod(P_free, Vector(t_bar)) - prod(T_free, unknown_values);
        rLeftHandSideMatrix += w * prod(trans(E_val), T_free);
        rRightHandSideVector += w * prod(trans(E_val), t_free);
    }

    KRATOS_CATCH("")
}

void DisplacementShellShiftedBoundaryCondition::CalculateLeftHandSide(
    MatrixType& rLeftHandSideMatrix,
    const ProcessInfo& rCurrentProcessInfo)
{
    KRATOS_TRY
    // Delegate to CalculateLocalSystem so this can never drift out of sync with it.
    VectorType dummy_rhs;
    CalculateLocalSystem(rLeftHandSideMatrix, dummy_rhs, rCurrentProcessInfo);
    KRATOS_CATCH("")
}

void DisplacementShellShiftedBoundaryCondition::CalculateRightHandSide(
    VectorType& rRightHandSideVector,
    const ProcessInfo& rCurrentProcessInfo)
{
    KRATOS_TRY
    // Delegate to CalculateLocalSystem so this can never drift out of sync with it.
    MatrixType dummy_lhs;
    CalculateLocalSystem(dummy_lhs, rRightHandSideVector, rCurrentProcessInfo);
    KRATOS_CATCH("")
}

int DisplacementShellShiftedBoundaryCondition::Check(const ProcessInfo& rCurrentProcessInfo) const
{
    KRATOS_TRY

    // Note that the base check is intentionally not called to avoid calling the base geometry check
    return 0;

    KRATOS_CATCH("")
}

void DisplacementShellShiftedBoundaryCondition::CalculateBtransCProjectionLinearisation(
    const Matrix& rC,
    const Matrix& rB,
    const array_1d<double, 3>& rUnitNormal,
    const array_1d<double, 3>& rLocalE1,
    const array_1d<double, 3>& rLocalE2,
    const array_1d<double, 3>& rLocalE3,
    Matrix& rAuxMat)
{
    const SizeType local_size = rB.size2();
    const Matrix aux_transBC = prod(trans(rB), rC);

    // rUnitNormal is the (global-frame, curvature-aware) in-plane conormal
    const double normal_e1 = inner_prod(rUnitNormal, rLocalE1);
    const double normal_e2 = inner_prod(rUnitNormal, rLocalE2);

    for (std::size_t j = 0; j < local_size; ++j) {
        const double t1 = normal_e1*aux_transBC(j,0) + normal_e2*aux_transBC(j,2); // membrane traction along e1
        const double t2 = normal_e1*aux_transBC(j,2) + normal_e2*aux_transBC(j,1); // membrane traction along e2
        const double m1 = normal_e1*aux_transBC(j,3) + normal_e2*aux_transBC(j,5); // moment, e2-rotation-conjugate
        const double m2 = normal_e1*aux_transBC(j,5) + normal_e2*aux_transBC(j,4); // moment, e1-rotation-conjugate
        const double q  = normal_e1*aux_transBC(j,6) + normal_e2*aux_transBC(j,7); // shear traction along e3

        // The rotation channel pairs with (m1,m2) via a reflection, not index-for-index
        // like the translation channel above
        for (std::size_t k = 0; k < 3; ++k) {
            rAuxMat(j, k)     = t1*rLocalE1[k] + t2*rLocalE2[k] + q*rLocalE3[k];
            rAuxMat(j, 3 + k) = -m2*rLocalE1[k] + m1*rLocalE2[k];
        }
    }
}

// Input and Output ///////////////////////////////////////////////////////////

std::string DisplacementShellShiftedBoundaryCondition::Info() const
{
    std::stringstream buffer;
    buffer << "DisplacementShellShiftedBoundaryCondition #" << Id();
    return buffer.str();
}

void DisplacementShellShiftedBoundaryCondition::PrintInfo(std::ostream& rOStream) const
{
    rOStream << "DisplacementShellShiftedBoundaryCondition #" << Id();
}

void DisplacementShellShiftedBoundaryCondition::PrintData(std::ostream& rOStream) const
{
    rOStream << "DisplacementShellShiftedBoundaryCondition #" << Id() << std::endl;
    this->GetGeometry().PrintData(rOStream);
}

// Serialization //////////////////////////////////////////////////////////////

DisplacementShellShiftedBoundaryCondition::DisplacementShellShiftedBoundaryCondition():
    Condition()
{
}

void DisplacementShellShiftedBoundaryCondition::save(Serializer& rSerializer) const
{
    KRATOS_SERIALIZE_SAVE_BASE_CLASS(rSerializer, Condition);
}

void DisplacementShellShiftedBoundaryCondition::load(Serializer& rSerializer)
{
    KRATOS_SERIALIZE_LOAD_BASE_CLASS(rSerializer, Condition);
}

}
