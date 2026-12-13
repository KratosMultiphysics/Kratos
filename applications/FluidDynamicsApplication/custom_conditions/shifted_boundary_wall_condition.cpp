//    |  /           |
//    ' /   __| _` | __|  _ \   __|
//    . \  |   (   | |   (   |\__ \.
//   _|\_\_|  \__,_|\__|\___/ ____/
//                   Multi-Physics
//
//  License:		 BSD License
//					 Kratos default license: kratos/license.txt
//
//  Main authors:    Franziska Wahl
//

// System includes

// External includes

// Project includes
#include "fluid_dynamics_application_variables.h"
#include "includes/checks.h"
#include "includes/define.h"
#include "includes/ublas_interface.h"
#include "includes/variables.h"
#include "includes/constitutive_law.h"
#include "input_output/logger.h"

// Application includes
#include "shifted_boundary_wall_condition.h"
#include "custom_utilities/fluid_element_utilities.h"


namespace Kratos
{

// Public Operations //////////////////////////////////////////////////////////

template<std::size_t TDim>
void ShiftedBoundaryWallCondition<TDim>::EquationIdVector(
    EquationIdVectorType& rResult,
    const ProcessInfo& rCurrentProcessInfo) const
{
    KRATOS_TRY

    // Resize the equation IDs vector
    const auto &r_geometry = this->GetGeometry();
    const std::size_t n_nodes = r_geometry.PointsNumber();
    const std::size_t local_size = BlockSize * n_nodes;
    if (rResult.size() != local_size) {
        rResult.resize(local_size, false);
    }

    // Fill the equation IDs vector from the condition DOFs
    std::size_t i_local = 0;
    for (std::size_t i_node = 0; i_node < n_nodes; ++i_node)
    {
        rResult[i_local++] = r_geometry[i_node].GetDof(VELOCITY_X).EquationId();
        rResult[i_local++] = r_geometry[i_node].GetDof(VELOCITY_Y).EquationId();
        if (TDim == 3) rResult[i_local++] = r_geometry[i_node].GetDof(VELOCITY_Z).EquationId();
        rResult[i_local++] = r_geometry[i_node].GetDof(PRESSURE).EquationId();
    }

    KRATOS_CATCH("")
}

template<std::size_t TDim>
void ShiftedBoundaryWallCondition<TDim>::GetDofList(
    DofsVectorType& rConditionalDofList,
    const ProcessInfo& rCurrentProcessInfo) const
{
    KRATOS_TRY

    // Resize the DOFs vector
    const auto& r_geometry = this->GetGeometry();
    const std::size_t n_nodes = r_geometry.PointsNumber();
    const std::size_t local_size = BlockSize * n_nodes;
    if (rConditionalDofList.size() != local_size){
        rConditionalDofList.resize(local_size);
    }

    // Fill the DOFs vector from the condition nodes
    std::size_t i_local = 0;
    for (std::size_t i_node = 0; i_node < n_nodes; ++i_node)
    {
        rConditionalDofList[i_local++] = r_geometry[i_node].pGetDof(VELOCITY_X);
        rConditionalDofList[i_local++] = r_geometry[i_node].pGetDof(VELOCITY_Y);
        if (TDim == 3) rConditionalDofList[i_local++] = r_geometry[i_node].pGetDof(VELOCITY_Z);
        rConditionalDofList[i_local++] = r_geometry[i_node].pGetDof(PRESSURE);
    }

    KRATOS_CATCH("")
}

template<std::size_t TDim>
void ShiftedBoundaryWallCondition<TDim>::CalculateLocalSystem(
    MatrixType& rLeftHandSideMatrix,
    VectorType& rRightHandSideVector,
    const ProcessInfo& rCurrentProcessInfo)
{
    KRATOS_TRY

    // Check (and resize) LHS and RHS matrix
    const auto& r_geometry = this->GetGeometry();
    const std::size_t n_nodes = r_geometry.PointsNumber();  // Number of cloud nodes which contribute to the values at the integration point
    const std::size_t local_size = n_nodes * BlockSize;     // All unknowns of every cloud node
    if (rRightHandSideVector.size() != local_size) {
        rRightHandSideVector.resize(local_size, false);
    }
    if (rLeftHandSideMatrix.size1() != local_size || rLeftHandSideMatrix.size2() != local_size) {
        rLeftHandSideMatrix.resize(local_size, local_size, false);
    }

    // Set LHS and RHS to zero
    noalias(rRightHandSideVector) = ZeroVector(local_size);
    noalias(rLeftHandSideMatrix) = ZeroMatrix(local_size, local_size);

    // Add the terms for enforcing a Navier-slip boundary condition at the integration point to the system via Nitsche's method
    AddNitscheImposition(rLeftHandSideMatrix, rRightHandSideVector, rCurrentProcessInfo);

    KRATOS_CATCH("")
}

template<std::size_t TDim>
void ShiftedBoundaryWallCondition<TDim>::CalculateLeftHandSide(
    MatrixType& rLeftHandSideMatrix,
    const ProcessInfo& rCurrentProcessInfo)
{
    VectorType rRightHandSideVector;
    this->CalculateLocalSystem(rLeftHandSideMatrix, rRightHandSideVector, rCurrentProcessInfo);
}

template<std::size_t TDim>
void ShiftedBoundaryWallCondition<TDim>::CalculateRightHandSide(
    VectorType& rRightHandSideVector,
    const ProcessInfo& rCurrentProcessInfo)
{
    MatrixType rLeftHandSideMatrix;
    this->CalculateLocalSystem(rLeftHandSideMatrix, rRightHandSideVector, rCurrentProcessInfo);
}

template<std::size_t TDim>
int ShiftedBoundaryWallCondition<TDim>::Check(const ProcessInfo& rCurrentProcessInfo) const
{
    KRATOS_TRY;

    //NOTE that the base check is intentionally not called to avoid calling the base geometry check as there are only nodes, no elements
    // int check = BaseType::Check(rCurrentProcessInfo);
    // if (check != 0) {
    //     return check;
    // } else {

    // Check that the nodes contain all required SolutionStepData and Degrees Of Freedom variables
    for (const auto& r_node : this->GetGeometry()) {

        // Check variables
        KRATOS_CHECK_VARIABLE_IN_NODAL_DATA(VELOCITY, r_node)
        KRATOS_CHECK_VARIABLE_IN_NODAL_DATA(PRESSURE, r_node)

        // Check DOFs
        KRATOS_CHECK_DOF_IN_NODE(VELOCITY_X, r_node)
        KRATOS_CHECK_DOF_IN_NODE(VELOCITY_Y, r_node)
        KRATOS_CHECK_DOF_IN_NODE(VELOCITY_Z, r_node)
        KRATOS_CHECK_DOF_IN_NODE(PRESSURE, r_node)
    }

    // TODO check PENALTY_COEFFICIENT, PENALTY_COEFFICIENT_TANGENTIAL and DELTA_TIME of ProcessInfo?
    // TODO check constitutive law ?
    // TODO check whether condition has ELEMENT_H, INTEGRATION_WEIGHT, SHAPE_FUNCTIONS_VECTOR, SHAPE_FUNCTIONS_GRADIENT_MATRIX and NORMAL and EMBEDDED_VELOCITY and SLIP_LENGTH?

    return 0;

    KRATOS_CATCH("");
}

// Protected Operations //////////////////////////////////////////////////////////
template<std::size_t TDim>
void ShiftedBoundaryWallCondition<TDim>::AddNitscheImposition(
    MatrixType& rLHS,
    VectorType& rRHS,
    const ProcessInfo& rCurrentProcessInfo)
{
    const auto& r_geometry = this->GetGeometry();
    const std::size_t local_size = rLHS.size1();
    const std::size_t n_nodes = local_size / BlockSize;

    // Get geometry data for the integration point based on support cloud nodes
    const double parent_size    = this->GetValue(ELEMENT_H);                    // parent element size
    const double weight         = GetValue(INTEGRATION_WEIGHT);                 // integration weight for the integration point
    const auto& r_N             = GetValue(SHAPE_FUNCTIONS_VECTOR);             // shape function values for all cloud nodes (VectorType)
    const auto& r_DN_DX         = GetValue(SHAPE_FUNCTIONS_GRADIENT_MATRIX);    // shape function spacial derivatives for all cloud nodes (MatrixType)
    array_1d<double,3> normal   = GetValue(NORMAL);                             // boundary normal at the integration point
    normal /= norm_2(normal);

    // Get the velocity of the immersed boundary at the skin integration point (for moving boundaries)
    const array_1d<double,3> embedded_velocity = GetValue(EMBEDDED_VELOCITY);

    // Set slip length from condition data
    const double slip_length    = GetValue(NAVIER_SLIP_LENGTH);

    // Set whether the shear stress term is adjoint consistent (1.0) or adjoint inconsistent (-1.0) for Nitsche imposition
    // NOTE that adjoint inconsistent formulation enjoys improved inf-sup stability for any value of the penalty constant (gamma) according to Winter et al. (2018)
    constexpr double adjoint_consistency = -1.0;

    // Get process data
    // const double slip_length            = rCurrentProcessInfo.GetValue(SLIP_LENGTH);
    const double gamma_penalty          = 1.0 / rCurrentProcessInfo.GetValue(PENALTY_COEFFICIENT);
    const double gamma_penalty_shear    = 1.0 / rCurrentProcessInfo.GetValue(PENALTY_COEFFICIENT_TANGENTIAL);
    const double delta_time             = rCurrentProcessInfo.GetValue(DELTA_TIME);

    // Obtain the previous iteration velocity and pressure solution for all cloud nodes and
    // interpolate density and velocity to the integration point (in the same loop over the cloud nodes)
    Vector unknown_values(local_size);
    double int_pt_rho = 0.0;
    double sum_N = 0.0;
    array_1d<double,3> int_pt_v = ZeroVector(3);
    for (std::size_t i_node = 0; i_node < n_nodes; ++i_node) {
        const auto& r_node = r_geometry[i_node];
        const auto& r_velocity = r_node.FastGetSolutionStepValue(VELOCITY);
        const double N_i = r_N(i_node);
        const std::size_t base = i_node * BlockSize;
        for (std::size_t d = 0; d < TDim; ++d) {
            unknown_values[base + d] = r_velocity[d];
        }
        unknown_values[base + TDim] = r_node.FastGetSolutionStepValue(PRESSURE);
        int_pt_rho += N_i * r_node.FastGetSolutionStepValue(DENSITY);
        noalias(int_pt_v) += N_i * r_velocity;
        sum_N += N_i;
    }

    // Set the current integration point's strain matrix (SF derivatives at all cloud points)
    Matrix B_matrix = ZeroMatrix(VoigtSize, local_size);
    CalculateStrainMatrix(r_DN_DX, n_nodes, B_matrix);  // see FluidElementUtilities

    // Get C Matrix from constitutive law, see FluidElementData and FluidElement::CalculateMaterialResponse
    const auto p_constitutive_law =  this->GetProperties()[CONSTITUTIVE_LAW];
    ConstitutiveLaw::Parameters constitutive_law_values(r_geometry, this->GetProperties(), rCurrentProcessInfo);
    Vector strain_rate = prod(B_matrix, unknown_values);
    Vector shear_stress(VoigtSize);
    Matrix C_matrix = ZeroMatrix(VoigtSize, VoigtSize);

    // Set constitutive law flags
    Flags& r_cl_options = constitutive_law_values.GetOptions();
    r_cl_options.Set(ConstitutiveLaw::COMPUTE_STRESS, false);  // not being used (?)
    r_cl_options.Set(ConstitutiveLaw::COMPUTE_CONSTITUTIVE_TENSOR, true);

    // Set constitutive law values
    constitutive_law_values.SetShapeFunctionsValues(r_N);
    constitutive_law_values.SetShapeFunctionsDerivatives(r_DN_DX);
    constitutive_law_values.SetStrainVector(strain_rate);
    constitutive_law_values.SetStressVector(shear_stress);    //this is an output parameter
    constitutive_law_values.SetConstitutiveMatrix(C_matrix);  //this is an output parameter

    // Calculate material response and effective viscosity
    //NOTE that here we assume that only one constitutive law is employed for all of the integration points.
    //this is ok under the hypothesis that no history dependent behaviour is employed
    double effective_viscosity = 0.0;
    p_constitutive_law->CalculateMaterialResponseCauchy(constitutive_law_values);
    p_constitutive_law->CalculateValue(constitutive_law_values, EFFECTIVE_VISCOSITY, effective_viscosity);

    // Precompute projection matrices
    // Normal projection in Voigt notation (A matrix)
    BoundedMatrix<double, TDim, VoigtSize> voigt_normal_proj_matrix;
    FluidElementUtilities<3>::VoigtTransformForProduct(normal, voigt_normal_proj_matrix);
    // Normal projection matrix: n x n
    BoundedMatrix<double, TDim, TDim> Pnorm;
    FluidElementUtilities<3>::SetNormalProjectionMatrix(normal, Pnorm);
    // Tangential projection matrix: I - n x n
    BoundedMatrix<double, TDim, TDim> Ptang;
    FluidElementUtilities<3>::SetTangentialProjectionMatrix(normal, Ptang);

    // Precompute frequently used products
    // C * B  (VoigtSize x local_size)
    const Matrix CB = prod(C_matrix, B_matrix);
    // A * C * B  (TDim x local_size)
    const Matrix ACB  = prod(voigt_normal_proj_matrix, CB);
    // B^T * A^T  (local_size x TDim)
    const Matrix BtAt = prod(trans(B_matrix), trans(voigt_normal_proj_matrix));

    // ---------------------------------------------------------------
    // All Nitsche terms have the structure (row factor) x (column factor), where the column factor
    // is either the shape function matrix N (TDim x local_size) or the traction operator A*C*B (TDim x local_size).
    // We therefore accumulate the thin row factors
    //      L_vel (local_size x TDim), multiplying N       (velocity terms)
    //      L_tau (local_size x TDim), multiplying A*C*B   (traction terms)
    // so that LHS = L_vel * N + L_tau * A*C*B is assembled in a single pass over the local matrix.
    // ---------------------------------------------------------------
    Matrix L_vel = ZeroMatrix(local_size, TDim);
    Matrix L_tau = ZeroMatrix(local_size, TDim);

    /////////////////////////////////////////////////////////////////////////////////
    // Compute coefficients

    // Nitsche normal imposition penalty coefficient
    const double pen_coeff_normal = this->ComputeNormalPenaltyCoefficient(
        int_pt_rho, int_pt_v, delta_time, gamma_penalty, parent_size, effective_viscosity);
    const double pen_normal_w = pen_coeff_normal * weight;

    // Nitsche slip tangential penalty coefficients
    auto [pen_coeff_tang_1, pen_coeff_tang_2] = this->ComputeTangentialPenaltyCoefficients(
        int_pt_rho, int_pt_v, embedded_velocity, delta_time,
        slip_length, gamma_penalty, gamma_penalty_shear, parent_size, effective_viscosity);
    const double pen_tang_w_1 = pen_coeff_tang_1 * weight;
    const double pen_tang_w_2 = pen_coeff_tang_2 * weight;

    // Tangential Nitsche stabilization coefficients
    auto [nitsche_coeff_tang_1, nitsche_coeff_tang_2] = this->ComputeTangentialNitscheCoefficients(
        int_pt_rho, int_pt_v, embedded_velocity,
        slip_length, gamma_penalty_shear, parent_size, effective_viscosity);
    const double nitsche_tang_w_1 = nitsche_coeff_tang_1 * weight * adjoint_consistency;
    const double nitsche_tang_w_2 = nitsche_coeff_tang_2 * weight * adjoint_consistency;

    /////////////////////////////////////////////////////////////////////////////////
    // Velocity rows of the N^T-type terms
    // 1. Normal penalty:           pen_n  * w * N^T * P_norm * N
    // 3. Tangential penalty:       pen_t2 * w * N^T * P_tang * N       (tangential velocity, towards zero for slip)
    //                              pen_t1 * w * N^T * P_tang * A*C*B   (traction tangential component, no contribution for no slip)
    // 2. Pressure rows (normal Nitsche symmetric counterpart): - w * (N_i n^T) * P_norm * N
    const BoundedMatrix<double, TDim, TDim> P_vel = pen_normal_w * Pnorm + pen_tang_w_2 * Ptang;
    const BoundedMatrix<double, TDim, TDim> P_tau = pen_tang_w_1 * Ptang;
    array_1d<double, TDim> nt_Pnorm;    // n^T * P_norm
    for (std::size_t d = 0; d < TDim; ++d) {
        nt_Pnorm[d] = 0.0;
        for (std::size_t k = 0; k < TDim; ++k) {
            nt_Pnorm[d] += normal(k) * Pnorm(k, d);
        }
    }
    for (std::size_t i_node = 0; i_node < n_nodes; ++i_node) {
        const double N_i = r_N(i_node);
        const std::size_t base = i_node * BlockSize;
        for (std::size_t di = 0; di < TDim; ++di) {
            for (std::size_t dj = 0; dj < TDim; ++dj) {
                L_vel(base + di, dj) += N_i * P_vel(di, dj);
                L_tau(base + di, dj) += N_i * P_tau(di, dj);
            }
        }
        for (std::size_t d = 0; d < TDim; ++d) {
            L_vel(base + TDim, d) -= weight * N_i * nt_Pnorm[d];
        }
    }

    /////////////////////////////////////////////////////////////////////////////////
    // 2. Normal Nitsche symmetric counterpart stabilization, shear stress part
    // - adj * w * (C*B)^T * A^T * P_norm * N
    const Matrix AtPnorm = prod(trans(voigt_normal_proj_matrix), Pnorm);
    const Matrix BtCtAtPnorm = prod(trans(CB), AtPnorm);
    noalias(L_vel) -= (adjoint_consistency * weight) * BtCtAtPnorm;
    // const double stab_const_u = pen_coeff_normal * gamma_penalty * parent_size - 2* effective_viscosity;
    // const Matrix BtAtPnorm = prod(trans(B_matrix), AtPnorm);
    // noalias(L_vel) -= adjoint_consistency * weight * stab_const_u * BtAtPnorm;

    /////////////////////////////////////////////////////////////////////////////////
    // 4. Tangential Nitsche symmetric counterpart stabilization
    // (-1) * nitsche * w * 2 * B^T*A^T*P_tang * N       (tangential velocity, towards zero for slip)
    // (-1) * nitsche * w * 2 * B^T*A^T*P_tang * A*C*B   (traction tangential component, no contribution for no slip)
    const Matrix BtAtPtang = prod(BtAt, Ptang);
    noalias(L_vel) -= (2.0 * nitsche_tang_w_2) * BtAtPtang;
    noalias(L_tau) -= (2.0 * nitsche_tang_w_1) * BtAtPtang;
    // const Matrix aux_matrix_VPtang = prod(trans_pres_to_voigt_matrix_normal_op, Ptang);
    // noalias(aux_LHS_vel) -= nitsche_tang_w_2 * (-1/effective_viscosity) * prod(aux_matrix_VPtang, N_matrix);

    /////////////////////////////////////////////////////////////////////////////////
    // Add Nitsche Navier-slip contributions of the integration point to the local system (residual-based formulation with RHS=f_gamma-LHS*previous_solution)

    // LHS = L_vel * N + L_tau * A*C*B
    // The product with N is done by hand to exploit its sparsity (one non-zero per velocity column, zero pressure columns)
    noalias(rLHS) += prod(L_tau, ACB);
    for (std::size_t i = 0; i < local_size; ++i) {
        for (std::size_t j_node = 0; j_node < n_nodes; ++j_node) {
            const double N_j = r_N(j_node);
            const std::size_t base_j = j_node * BlockSize;
            for (std::size_t d = 0; d < TDim; ++d) {
                rLHS(i, base_j + d) += L_vel(i, d) * N_j;
            }
        }
    }

    // RHS = - L_vel * N*(u - u_embedded) - L_tau * A*C*B*u
    // N*u is the integration point velocity and N*u_embedded = sum(N_i) * embedded velocity, both of size TDim
    // NOTE we subtract the embedded velocity here to account for a moving boundary (FM-ALE)
    array_1d<double, TDim> rel_vel;
    for (std::size_t d = 0; d < TDim; ++d) {
        rel_vel[d] = int_pt_v[d] - sum_N * embedded_velocity[d];
    }
    const Vector traction = prod(ACB, unknown_values);
    noalias(rRHS) -= prod(L_vel, rel_vel);
    noalias(rRHS) -= prod(L_tau, traction);
}

template <>
void ShiftedBoundaryWallCondition<2>::CalculateStrainMatrix(
    const Matrix& rDN_DX,
    const std::size_t NumNodes,
    Matrix& rB)
{
    rB.clear();

    for (std::size_t i_node = 0; i_node < NumNodes; ++i_node ) {
        const std::size_t col = BlockSize * i_node;
        rB(0, col  ) = rDN_DX(i_node, 0);
        rB(1, col+1) = rDN_DX(i_node, 1);
        rB(2, col  ) = rDN_DX(i_node, 1);
        rB(2, col+1) = rDN_DX(i_node, 0);
    }
}


template <>
void ShiftedBoundaryWallCondition<3>::CalculateStrainMatrix(
    const Matrix& rDN_DX,
    const std::size_t NumNodes,
    Matrix& rB)
{
    rB.clear();

    for (std::size_t i_node = 0; i_node < NumNodes; ++i_node ) {
        const std::size_t col = BlockSize * i_node;
        rB(0, col  ) = rDN_DX(i_node, 0);
        rB(1, col+1) = rDN_DX(i_node, 1);
        rB(2, col+2) = rDN_DX(i_node, 2);
        rB(3, col  ) = rDN_DX(i_node, 1);
        rB(3, col+1) = rDN_DX(i_node, 0);
        rB(4, col+1) = rDN_DX(i_node, 2);
        rB(4, col+2) = rDN_DX(i_node, 1);
        rB(5, col  ) = rDN_DX(i_node, 2);
        rB(5, col+2) = rDN_DX(i_node, 0);
    }
}

template<std::size_t TDim>
double ShiftedBoundaryWallCondition<TDim>::ComputeNormalPenaltyCoefficient(
    const double IntPtDensity,
    const array_1d<double,3>& rIntPtVelocity,
    const double DeltaTime,
    const double Gamma,
    const double ParentSize,
    const double EffectiveViscosity) const
{
    const double int_pt_v_norm = norm_2(rIntPtVelocity);

    // Compute the velocity stabilization constant of Schott et al. (doi: 10.1002/fld.4218)
    const double stab_constant_u = EffectiveViscosity + IntPtDensity*int_pt_v_norm*ParentSize / 6.0 + IntPtDensity*ParentSize*ParentSize/DeltaTime / 12.0;

    // Compute the Nitsche coefficient (including the stabilization term from Schott et al. (doi: 10.1002/fld.4218))
    const double coeff = (EffectiveViscosity + stab_constant_u) / (Gamma * ParentSize);

    return coeff;
}

template<std::size_t TDim>
std::pair<const double, const double> ShiftedBoundaryWallCondition<TDim>::ComputeTangentialPenaltyCoefficients(
    const double IntPtDensity,
    const array_1d<double,3>& rIntPtVelocity,
    const array_1d<double,3>& rEmbeddedVelocity,
    const double DeltaTime,
    const double SlipLength,
    const double Gamma,
    const double GammaShear,
    const double ParentSize,
    const double EffectiveViscosity) const
{
    //const double int_pt_v_norm = norm_2(int_pt_v);
    const double int_pt_v_conv_norm = norm_2(rIntPtVelocity - rEmbeddedVelocity);

    //const double stab_constant_u = EffectiveViscosity + int_pt_rho*int_pt_v_norm*ParentSize / 6.0 + int_pt_rho*ParentSize*ParentSize/DeltaTime / 12.0;

    // ShearStab (a)
    //const double coeff_1 = 0.0;
    // Winter et al. (2018): * SlipLength;
    // const double coeff_1 =  penalty_coeff * SlipLength;
    // ShearStab (b)
    // const double coeff_1 = penalty_coeff * SlipLength * 1.0/GammaShear * CharactLength / ParentSize;
    // ShearStab (c)
    // const double coeff_1 = penalty_coeff * SlipLength * 1.0/GammaShear * int_pt_rho*std::pow(int_pt_v_norm,2)*DeltaTime/EffectiveViscosity;
    // ShearStab (d)
    // const double coeff_1 = penalty_coeff * SlipLength * 1.0/GammaShear * int_pt_rho*int_pt_v_norm*ParentSize/EffectiveViscosity;
    // ShearStab (e)
    // const double coeff_1 = penalty_coeff * SlipLength * 1.0/GammaShear;
    // ShearStab (f)
    // const double coeff_1 = penalty_coeff * SlipLength * 1.0/GammaShear * int_pt_v_norm*DeltaTime/ParentSize;

    // Development version 6.2e
    // const double penalty_coeff = 1.0 / ( GammaShear * (SlipLength + Gamma*ParentSize/GammaShear) );

    //TODO paper
    //const double penalty_coeff = 1.0 / ( GammaShear * SlipLength + Gamma * ParentSize );

    //const double penalty_coeff = 1.0 / ( GammaShear * SlipLength * CharactLength / ParentSize + Gamma * ParentSize );

    // Winter et al. (2018)
    //const double penalty_coeff = 1.0 / (SlipLength + Gamma*ParentSize);

    // Scaling the shear terms with the Reynolds number for high Reynolds numbers with a cap of 1e4 to avoid ill-conditioning, also avoid division by zero
    //const double re_scaling = std::max(1e-12, std::min((int_pt_rho*int_pt_v_norm*ParentSize)/EffectiveViscosity, 1e4));
    // Scaling the shear terms additionally with the Reynolds number for high Reynolds numbers
    const double re_scaling = 1.0 + IntPtDensity*int_pt_v_conv_norm*ParentSize/EffectiveViscosity;
    const double penalty_coeff = 1.0 / ( GammaShear*SlipLength/re_scaling + Gamma*ParentSize );

    const double coeff_1 = penalty_coeff * SlipLength;
    const double coeff_2 = penalty_coeff * (EffectiveViscosity);  // + stab_constant_u);  // Winter et al. (2018): * EffectiveViscosity;

    std::pair<const double, const double> coefficients(coeff_1, coeff_2);
    return coefficients;
}

template<std::size_t TDim>
std::pair<const double, const double> ShiftedBoundaryWallCondition<TDim>::ComputeTangentialNitscheCoefficients(
    const double IntPtDensity,
    const array_1d<double,3>& rIntPtVelocity,
    const array_1d<double,3>& rEmbeddedVelocity,
    const double SlipLength,
    const double GammaShear,
    const double ParentSize,
    const double EffectiveViscosity) const
{
    //const double int_pt_v_norm = norm_2(int_pt_v);
    const double int_pt_v_conv_norm = norm_2(rIntPtVelocity - rEmbeddedVelocity);

    // const double b_ref = 1.0;

    // const double stab_coeff = 1 / (SlipLength + 1);  // Winter et al. (2018): GammaShear * ParentSize / (SlipLength + GammaShear*ParentSize);

    // Winter et al. (2018): * SlipLength
    // const double coeff_1 = stab_coeff * SlipLength * GammaShear * ParentSize;
    // ShearStab (1) - dev2.3
    // const double coeff_1 = stab_coeff * SlipLength * ParentSize/GammaShear;
    // ShearStab (2.2)
    // const double coeff_1 = stab_coeff * SlipLength * CharactLength*b_ref/ParentSize * 1/GammaShear;
    // ShearStab (3.2)
    // const double coeff_1 = stab_coeff * SlipLength * int_pt_rho*std::pow(int_pt_v_norm,2)*ParentSize*DeltaTime/EffectiveViscosity * 1/GammaShear;
    // ShearStab (4.2)
    // const double coeff_1 = stab_coeff * SlipLength * int_pt_rho*int_pt_v_norm*std::pow(ParentSize,2)/EffectiveViscosity * 1/GammaShear;
    // ShearStab (5.2)
    // const double coeff_1 = stab_coeff * SlipLength * int_pt_v_norm*DeltaTime * 1/GammaShear;
    // ShearStab (6.2)
    // const double coeff_1 = stab_coeff * SlipLength * CharactLength * 1/GammaShear;

    // std::string grad_coeff = "Stabilization coefficient: " + std::to_string(coeff_1);
    // KRATOS_WATCH(grad_coeff);

    // Development version 6.2e
    // const double stab_coeff = CharactLength / ( GammaShear * (SlipLength + CharactLength/GammaShear) );

    //TODO paper
    //const double stab_coeff = CharactLength / ( GammaShear * SlipLength + CharactLength );

    //const double stab_coeff = CharactLength / ( SlipLength + CharactLength );

    // Winter et al. (2018)
    //const double stab_coeff = GammaShear * ParentSize / (SlipLength + GammaShear*ParentSize);

    // Scaling the shear terms with the Reynolds number for high Reynolds numbers with a cap of 1e4 to avoid ill-conditioning, also avoid division by zero
    //const double re_scaling = std::max(1e-12, std::min((int_pt_rho*int_pt_v_norm*ParentSize)/EffectiveViscosity, 1e4));
    // Scaling the shear terms additionally with the Reynolds number for high Reynolds numbers
    const double re_scaling = 1.0 + IntPtDensity*int_pt_v_conv_norm*ParentSize/EffectiveViscosity;
    const double stab_coeff = ParentSize / ( SlipLength/re_scaling + ParentSize );

    const double coeff_1 = stab_coeff * SlipLength;
    const double coeff_2 = stab_coeff * EffectiveViscosity;

    std::pair<const double, const double> coefficients(coeff_1, coeff_2);
    return coefficients;
}

template class ShiftedBoundaryWallCondition<2>;
template class ShiftedBoundaryWallCondition<3>;

} // namespace Kratos
