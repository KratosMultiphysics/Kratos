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

// System includes

// External includes

// Project includes

#include "custom_conditions/coupling_penalty_6p_condition.h"

#include <iostream>

#include <algorithm>

namespace Kratos
{

void CouplingPenalty6pCondition::CalculateAll(
    MatrixType& rLeftHandSideMatrix,
    VectorType& rRightHandSideVector,
    const ProcessInfo& rCurrentProcessInfo,
    const bool CalculateStiffnessMatrixFlag,
    const bool CalculateResidualVectorFlag)
{
    KRATOS_TRY

    // Geometry of master and slave patches
    const auto& r_geometry_master = GetGeometry().GetGeometryPart(0);
    const auto& r_geometry_slave = GetGeometry().GetGeometryPart(1);

    // Get master and slave material properties from subproperties
    const auto& r_sub_properties = GetProperties().GetSubProperties();

    KRATOS_ERROR_IF(r_sub_properties.size() != 2)
        << "Expected exactly two subproperties: master and slave. "
        << "Found: " << r_sub_properties.size();

    // Master material
    const double youngs_modulus_master =
        r_sub_properties.front()[YOUNG_MODULUS];
    const double thickness_master =
        r_sub_properties.front()[THICKNESS];
    const double poisson_ratio_master =
        r_sub_properties.front()[POISSON_RATIO];

    // Slave material
    const double youngs_modulus_slave =
        r_sub_properties.back()[YOUNG_MODULUS];
    const double thickness_slave =
        r_sub_properties.back()[THICKNESS];
    const double poisson_ratio_slave =
        r_sub_properties.back()[POISSON_RATIO];

    // Calculate characteristic physical lengths
    array_1d<double, 3> characteristic_length_master;
    array_1d<double, 3> characteristic_length_slave;

    r_geometry_master.GetGeometryParent(0)
        .pGetGeometryPart(GeometryType::BACKGROUND_GEOMETRY_INDEX)
        ->Calculate(
            CHARACTERISTIC_GEOMETRY_LENGTH,
            characteristic_length_master);

    r_geometry_slave.GetGeometryParent(0)
        .pGetGeometryPart(GeometryType::BACKGROUND_GEOMETRY_INDEX)
        ->Calculate(
            CHARACTERISTIC_GEOMETRY_LENGTH,
            characteristic_length_slave);

    // Interface runs in U-direction
    const double h_master = characteristic_length_master[0];
    const double h_slave = characteristic_length_slave[0];

    // Average physical element length
    const double h = 0.5 * (h_master + h_slave);

    KRATOS_ERROR_IF(h <= 0.0)
        << "Invalid characteristic interface length: " << h;

    // Read user-defined penalty scaling factor
    KRATOS_ERROR_IF_NOT(GetProperties().Has(PENALTY_SCALING_FACTOR))
        << "PENALTY_SCALING_FACTOR is not defined in the coupling condition properties.";

    const double alpha = GetProperties()[PENALTY_SCALING_FACTOR];

    KRATOS_ERROR_IF(alpha <= 0.0)
        << "PENALTY_SCALING_FACTOR must be positive. Received: " << alpha;

    // Membrane stiffness of master and slave
    const double A_master =
        youngs_modulus_master * thickness_master /
        (1.0 - poisson_ratio_master * poisson_ratio_master);

    const double A_slave =
        youngs_modulus_slave * thickness_slave /
        (1.0 - poisson_ratio_slave * poisson_ratio_slave);

    // Bending stiffness of master and slave
    const double D_master =
        youngs_modulus_master * thickness_master *
        thickness_master * thickness_master /
        (12.0 * (1.0 - poisson_ratio_master * poisson_ratio_master));

    const double D_slave =
        youngs_modulus_slave * thickness_slave *
        thickness_slave * thickness_slave /
        (12.0 * (1.0 - poisson_ratio_slave * poisson_ratio_slave));

    // Effective interface stiffness (maximum stiffness)
    // Following the maximum-stiffness approach in Herrema et al. (2019)
    const double A_effective = std::max(A_master, A_slave);
    const double D_effective = std::max(D_master, D_slave);
    
    // Displacement penalty factor
    const double penalty_displacement_factor = alpha * A_effective / h;

    // Rotation penalty factor
    const double penalty_rotation_factor = alpha * D_effective / h;


    // Debug output
    std::cout << "Master h: " << h_master << std::endl;
    std::cout << "Slave h: " << h_slave << std::endl;
    std::cout << "Average h: " << h << std::endl;
    std::cout << "Displacement penalty: " << penalty_displacement_factor << std::endl;
    std::cout << "Rotation penalty: " << penalty_rotation_factor << std::endl;

    // Size definitions
    const IndexType number_of_nodes_master = r_geometry_master.size();
    const IndexType number_of_nodes_slave = r_geometry_slave.size();

    const IndexType number_of_nodes_total =
        number_of_nodes_master + number_of_nodes_slave;

    const IndexType mat_size = 6 * number_of_nodes_total;
    const IndexType disp_size = 3 * number_of_nodes_total;

    // Memory allocation
    if (CalculateStiffnessMatrixFlag) {
        if (rLeftHandSideMatrix.size1() != mat_size) {
            rLeftHandSideMatrix.resize(mat_size, mat_size, false);
        }

        noalias(rLeftHandSideMatrix) = ZeroMatrix(mat_size, mat_size);
    }

    if (CalculateResidualVectorFlag) {
        if (rRightHandSideVector.size() != mat_size) {
            rRightHandSideVector.resize(mat_size, false);
        }

        rRightHandSideVector = ZeroVector(mat_size);
    }

    // Integration
    const GeometryType::IntegrationPointsArrayType& integration_points =
        r_geometry_master.IntegrationPoints();

    // Determine the integration: conservative -> initial; non-conservative -> current
    Vector determinant_jacobian_vector(integration_points.size());

    const bool integrate_conservative =
        GetProperties().Has(INTEGRATE_CONSERVATIVE)
        ? GetProperties()[INTEGRATE_CONSERVATIVE]
        : false;

    if (integrate_conservative) {
        DeterminantOfJacobianInitial(
            r_geometry_master,
            determinant_jacobian_vector);
    }
    else {
        r_geometry_master.DeterminantOfJacobian(
            determinant_jacobian_vector);
    }
    
    double max_displacement_jump = 0.0;
    double max_rotation_jump = 0.0;
    for (IndexType point_number = 0;
         point_number < integration_points.size();
         point_number++)
    {
        Matrix N_master = r_geometry_master.ShapeFunctionsValues();
        Matrix N_slave = r_geometry_slave.ShapeFunctionsValues();

        // Shape function matrix for displacements and rotations
        Matrix H_disp = ZeroMatrix(3, disp_size);
        Matrix H_rot = ZeroMatrix(3, disp_size);

        for (IndexType i = 0; i < number_of_nodes_master; ++i) {
            const IndexType index = 3 * i;

            if (Is(IgaFlags::FIX_DISPLACEMENT_X))
                H_disp(0, index) = N_master(point_number, i);

            if (Is(IgaFlags::FIX_DISPLACEMENT_Y))
                H_disp(1, index + 1) = N_master(point_number, i);

            if (Is(IgaFlags::FIX_DISPLACEMENT_Z))
                H_disp(2, index + 2) = N_master(point_number, i);

            if (Is(IgaFlags::FIX_ROTATION_X))
                H_rot(0, index) = N_master(point_number, i);

            if (Is(IgaFlags::FIX_ROTATION_Y))
                H_rot(1, index + 1) = N_master(point_number, i);

            if (Is(IgaFlags::FIX_ROTATION_Z))
                H_rot(2, index + 2) = N_master(point_number, i);
        }

        for (IndexType i = 0; i < number_of_nodes_slave; ++i) {
            const IndexType index =
                3 * (i + number_of_nodes_master);

            if (Is(IgaFlags::FIX_DISPLACEMENT_X))
                H_disp(0, index) = -N_slave(point_number, i);

            if (Is(IgaFlags::FIX_DISPLACEMENT_Y))
                H_disp(1, index + 1) = -N_slave(point_number, i);

            if (Is(IgaFlags::FIX_DISPLACEMENT_Z))
                H_disp(2, index + 2) = -N_slave(point_number, i);

            if (Is(IgaFlags::FIX_ROTATION_X))
                H_rot(0, index) = -N_slave(point_number, i);

            if (Is(IgaFlags::FIX_ROTATION_Y))
                H_rot(1, index + 1) = -N_slave(point_number, i);

            if (Is(IgaFlags::FIX_ROTATION_Z))
                H_rot(2, index + 2) = -N_slave(point_number, i);
        }

        // Differential area
        const double penalty_integration =
            penalty_displacement_factor
            * integration_points[point_number].Weight()
            * determinant_jacobian_vector[point_number];

        const double penalty_rotation_integration =
            penalty_rotation_factor
            * integration_points[point_number].Weight()
            * determinant_jacobian_vector[point_number];

        // Matrix multiplication blocks
        const Matrix HtH_disp = prod(trans(H_disp), H_disp);
        const Matrix HtH_rot = prod(trans(H_rot), H_rot);

        // Assembly of stiffness matrix
        if (CalculateStiffnessMatrixFlag) {
            for (IndexType i = 0; i < number_of_nodes_total; ++i) {
                for (IndexType j = 0; j < number_of_nodes_total; ++j) {
                    for (IndexType ii = 0; ii < 3; ++ii) {
                        for (IndexType jj = 0; jj < 3; ++jj) {
                            rLeftHandSideMatrix(
                                6 * i + ii,
                                6 * j + jj)
                                += HtH_disp(
                                    3 * i + ii,
                                    3 * j + jj)
                                * penalty_integration;

                            rLeftHandSideMatrix(
                                6 * i + 3 + ii,
                                6 * j + 3 + jj)
                                += HtH_rot(
                                    3 * i + ii,
                                    3 * j + jj)
                                * penalty_rotation_integration;
                        }
                    }
                }
            }
        }

        // Assembly of residual vector
        if (CalculateResidualVectorFlag) {
            Vector u_disp(disp_size);
            Vector u_rot(disp_size);

            for (IndexType i = 0; i < number_of_nodes_master; ++i) {
                const array_1d<double, 3> disp =
                    r_geometry_master[i].FastGetSolutionStepValue(DISPLACEMENT);

                const array_1d<double, 3> rot =
                    r_geometry_master[i].FastGetSolutionStepValue(ROTATION);

                const IndexType index = 3 * i;

                u_disp[index] = disp[0];
                u_disp[index + 1] = disp[1];
                u_disp[index + 2] = disp[2];

                u_rot[index] = rot[0];
                u_rot[index + 1] = rot[1];
                u_rot[index + 2] = rot[2];
            }

            for (IndexType i = 0; i < number_of_nodes_slave; ++i) {
                const array_1d<double, 3> disp =
                    r_geometry_slave[i].FastGetSolutionStepValue(DISPLACEMENT);

                const array_1d<double, 3> rot =
                    r_geometry_slave[i].FastGetSolutionStepValue(ROTATION);

                const IndexType index =
                    3 * (i + number_of_nodes_master);

                u_disp[index] = disp[0];
                u_disp[index + 1] = disp[1];
                u_disp[index + 2] = disp[2];

                u_rot[index] = rot[0];
                u_rot[index + 1] = rot[1];
                u_rot[index + 2] = rot[2];
            }
            
            // Calculate interface displacement and rotation jumps
            const Vector displacement_jump = prod(H_disp, u_disp);
            const Vector rotation_jump = prod(H_rot, u_rot);

            const double displacement_jump_norm = norm_2(displacement_jump);
            const double rotation_jump_norm = norm_2(rotation_jump);

            if (displacement_jump_norm > max_displacement_jump)
                max_displacement_jump = displacement_jump_norm;

            if (rotation_jump_norm > max_rotation_jump)
                max_rotation_jump = rotation_jump_norm;
            const Vector rhs_disp =
                prod(HtH_disp, u_disp) * penalty_integration;

            const Vector rhs_rot =
                prod(HtH_rot, u_rot) * penalty_rotation_integration;

            for (IndexType i = 0; i < number_of_nodes_total; ++i) {
                for (IndexType ii = 0; ii < 3; ++ii) {
                    rRightHandSideVector(6 * i + ii)
                        -= rhs_disp(3 * i + ii);

                    rRightHandSideVector(6 * i + 3 + ii)
                        -= rhs_rot(3 * i + ii);
                }
            }
        }
    }
    
    std::cout << "Condition ID: " << Id() << std::endl;
    std::cout << "Maximum displacement jump: "
              << max_displacement_jump << " m" << std::endl;
    std::cout << "Maximum rotation jump: "
              << max_rotation_jump << " rad" << std::endl;
    
    KRATOS_CATCH("")
}


void CouplingPenalty6pCondition::DeterminantOfJacobianInitial(
    const GeometryType& rGeometry,
    Vector& rDeterminantOfJacobian)
{
    const IndexType nb_integration_points =
        rGeometry.IntegrationPointsNumber();

    if (rDeterminantOfJacobian.size() != nb_integration_points) {
        rDeterminantOfJacobian.resize(nb_integration_points, false);
    }

    const IndexType working_space_dimension =
        rGeometry.WorkingSpaceDimension();

    const IndexType local_space_dimension =
        rGeometry.LocalSpaceDimension();

    const IndexType nb_nodes = rGeometry.PointsNumber();

    Matrix J = ZeroMatrix(
        working_space_dimension,
        local_space_dimension);

    for (IndexType pnt = 0; pnt < nb_integration_points; pnt++) {
        const Matrix& r_DN_De =
            rGeometry.ShapeFunctionsLocalGradients()[pnt];

        J.clear();

        for (IndexType i = 0; i < nb_nodes; ++i) {
            const array_1d<double, 3>& r_coordinates =
                rGeometry[i].GetInitialPosition();

            for (IndexType k = 0; k < working_space_dimension; ++k) {
                const double value = r_coordinates[k];

                for (IndexType m = 0; m < local_space_dimension; ++m) {
                    J(k, m) += value * r_DN_De(i, m);
                }
            }
        }

        // Compute the tangent and normal to the boundary vector
        array_1d<double, 3> local_tangent;

        GetGeometry().GetGeometryPart(0).Calculate(
            LOCAL_TANGENT,
            local_tangent);

        const array_1d<double, 3> a_1 = column(J, 0);
        const array_1d<double, 3> a_2 = column(J, 1);

        rDeterminantOfJacobian[pnt] =
            norm_2(a_1 * local_tangent[0] + a_2 * local_tangent[1]);
    }
}


int CouplingPenalty6pCondition::Check(
    const ProcessInfo& rCurrentProcessInfo) const
{
    const auto& r_sub_properties = GetProperties().GetSubProperties();

    KRATOS_ERROR_IF(r_sub_properties.size() != 2)
        << "Expected exactly two subproperties: master and slave. "
        << "Found: " << r_sub_properties.size();

    const auto& r_master_properties = r_sub_properties.front();
    const auto& r_slave_properties = r_sub_properties.back();

    // Check master material
    const double E_master = r_master_properties[YOUNG_MODULUS];
    const double t_master = r_master_properties[THICKNESS];
    const double nu_master = r_master_properties[POISSON_RATIO];

    // Check slave material
    const double E_slave = r_slave_properties[YOUNG_MODULUS];
    const double t_slave = r_slave_properties[THICKNESS];
    const double nu_slave = r_slave_properties[POISSON_RATIO];

    KRATOS_ERROR_IF(E_master <= 0.0 || E_slave <= 0.0)
        << "Young's modulus must be positive.";

    KRATOS_ERROR_IF(t_master <= 0.0 || t_slave <= 0.0)
        << "Thickness must be positive.";

    KRATOS_ERROR_IF(
        nu_master <= -1.0 || nu_master >= 0.5 ||
        nu_slave <= -1.0 || nu_slave >= 0.5)
        << "Poisson's ratio is outside the physically admissible range.";

    return 0;
}

void CouplingPenalty6pCondition::EquationIdVector(
    EquationIdVectorType& rResult,
    const ProcessInfo& rCurrentProcessInfo) const
{
    KRATOS_TRY;

    const auto& r_geometry_master = GetGeometry().GetGeometryPart(0);
    const auto& r_geometry_slave = GetGeometry().GetGeometryPart(1);

    const IndexType number_of_nodes_master = r_geometry_master.size();
    const IndexType number_of_nodes_slave = r_geometry_slave.size();

    if (rResult.size() !=
        6 * (number_of_nodes_master + number_of_nodes_slave)) {
        rResult.resize(
            6 * (number_of_nodes_master + number_of_nodes_slave),
            false);
    }

    for (IndexType i = 0; i < number_of_nodes_master; ++i) {
        const IndexType index = i * 6;
        const auto& r_node = r_geometry_master[i];

        rResult[index] = r_node.GetDof(DISPLACEMENT_X).EquationId();
        rResult[index + 1] = r_node.GetDof(DISPLACEMENT_Y).EquationId();
        rResult[index + 2] = r_node.GetDof(DISPLACEMENT_Z).EquationId();
        rResult[index + 3] = r_node.GetDof(ROTATION_X).EquationId();
        rResult[index + 4] = r_node.GetDof(ROTATION_Y).EquationId();
        rResult[index + 5] = r_node.GetDof(ROTATION_Z).EquationId();
    }

    for (IndexType i = 0; i < number_of_nodes_slave; ++i) {
        const IndexType index =
            6 * (i + number_of_nodes_master);

        const auto& r_node = r_geometry_slave[i];

        rResult[index] = r_node.GetDof(DISPLACEMENT_X).EquationId();
        rResult[index + 1] = r_node.GetDof(DISPLACEMENT_Y).EquationId();
        rResult[index + 2] = r_node.GetDof(DISPLACEMENT_Z).EquationId();
        rResult[index + 3] = r_node.GetDof(ROTATION_X).EquationId();
        rResult[index + 4] = r_node.GetDof(ROTATION_Y).EquationId();
        rResult[index + 5] = r_node.GetDof(ROTATION_Z).EquationId();
    }

    KRATOS_CATCH("")
}


void CouplingPenalty6pCondition::GetDofList(
    DofsVectorType& rElementalDofList,
    const ProcessInfo& rCurrentProcessInfo) const
{
    KRATOS_TRY;

    const auto& r_geometry_master = GetGeometry().GetGeometryPart(0);
    const auto& r_geometry_slave = GetGeometry().GetGeometryPart(1);

    const IndexType number_of_nodes_master = r_geometry_master.size();
    const IndexType number_of_nodes_slave = r_geometry_slave.size();

    rElementalDofList.resize(0);

    rElementalDofList.reserve(
        6 * (number_of_nodes_master + number_of_nodes_slave));

    for (IndexType i = 0; i < number_of_nodes_master; ++i) {
        const auto& r_node = r_geometry_master.GetPoint(i);

        rElementalDofList.push_back(r_node.pGetDof(DISPLACEMENT_X));
        rElementalDofList.push_back(r_node.pGetDof(DISPLACEMENT_Y));
        rElementalDofList.push_back(r_node.pGetDof(DISPLACEMENT_Z));
        rElementalDofList.push_back(r_node.pGetDof(ROTATION_X));
        rElementalDofList.push_back(r_node.pGetDof(ROTATION_Y));
        rElementalDofList.push_back(r_node.pGetDof(ROTATION_Z));
    }

    for (IndexType i = 0; i < number_of_nodes_slave; ++i) {
        const auto& r_node = r_geometry_slave.GetPoint(i);

        rElementalDofList.push_back(r_node.pGetDof(DISPLACEMENT_X));
        rElementalDofList.push_back(r_node.pGetDof(DISPLACEMENT_Y));
        rElementalDofList.push_back(r_node.pGetDof(DISPLACEMENT_Z));
        rElementalDofList.push_back(r_node.pGetDof(ROTATION_X));
        rElementalDofList.push_back(r_node.pGetDof(ROTATION_Y));
        rElementalDofList.push_back(r_node.pGetDof(ROTATION_Z));
    }
    

    KRATOS_CATCH("")
}

} // Namespace Kratos
