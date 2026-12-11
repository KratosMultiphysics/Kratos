//    |  /           |
//    ' /   __| _` | __|  _ \   __|
//    . \  |   (   | |   (   |\__ `
//   _|\_\_|  \__,_|\__|\___/ ____/
//                   Multi-Physics
//
//  License:         BSD License
//                   Kratos default license: kratos/license.txt
//
//  Main authors:    Nicolò Antonelli
//

// System includes
#include <algorithm>
#include <cmath>

// Project includes
#include "custom_conditions/sbm_free_surface_relative_inflow_stabilization_condition.h"
#include "custom_utilities/gap_q1_basis_regularization.h"
#include "fluid_dynamics_application_variables.h"
#include "includes/checks.h"
#include "includes/variables.h"

namespace Kratos {

Condition::Pointer SbmFreeSurfaceRelativeInflowStabilizationCondition2D4N::Create(
    IndexType NewId, GeometryType::Pointer pGeometry, PropertiesType::Pointer pProperties) const
{
    return Kratos::make_intrusive<SbmFreeSurfaceRelativeInflowStabilizationCondition2D4N>(NewId, pGeometry, pProperties);
}

Condition::Pointer SbmFreeSurfaceRelativeInflowStabilizationCondition2D4N::Create(
    IndexType NewId, NodesArrayType const& rNodes, PropertiesType::Pointer pProperties) const
{
    return Create(NewId, GetGeometry().Create(rNodes), pProperties);
}

void SbmFreeSurfaceRelativeInflowStabilizationCondition2D4N::CalculateLocalSystem(
    MatrixType& rLhs, VectorType& rRhs, const ProcessInfo&)
{
    rLhs = ZeroMatrix(12, 12);
    rRhs = ZeroVector(12);
    CalculateFlux(&rLhs, &rRhs);
}

void SbmFreeSurfaceRelativeInflowStabilizationCondition2D4N::CalculateLeftHandSide(MatrixType& rLhs, const ProcessInfo&)
{
    rLhs = ZeroMatrix(12, 12);
    CalculateFlux(&rLhs, nullptr);
}

void SbmFreeSurfaceRelativeInflowStabilizationCondition2D4N::CalculateRightHandSide(VectorType& rRhs, const ProcessInfo&)
{
    rRhs = ZeroVector(12);
    CalculateFlux(nullptr, &rRhs);
}

int SbmFreeSurfaceRelativeInflowStabilizationCondition2D4N::Check(const ProcessInfo& rCurrentProcessInfo) const
{
    const int base_check = Condition::Check(rCurrentProcessInfo);
    KRATOS_ERROR_IF(GetGeometry().size() != 4 || GetGeometry().LocalSpaceDimension() != 2)
        << "Free-surface advection requires its Q1 parent geometry." << std::endl;
    const auto& r_rule = GetValue(SURROGATE_BOUNDARY_PROJECTION);
    const auto& r_transport = GetValue(SBM_BOUNDARY_VELOCITIES);
    KRATOS_ERROR_IF(r_rule.size1() == 0 || r_rule.size2() != 7 ||
                    r_rule.size1() != r_transport.size1() || r_transport.size2() != 3)
        << "Missing free-surface quadrature or transport velocity." << std::endl;
    const double density = GetProperties()[DENSITY];
    KRATOS_ERROR_IF_NOT(std::isfinite(density) && density > 0.0)
        << "Free-surface advection requires positive density." << std::endl;
    for (const auto& r_node : GetGeometry()) {
        KRATOS_CHECK_VARIABLE_IN_NODAL_DATA(VELOCITY, r_node);
        KRATOS_CHECK_DOF_IN_NODE(VELOCITY_X, r_node);
        KRATOS_CHECK_DOF_IN_NODE(VELOCITY_Y, r_node);
        KRATOS_CHECK_DOF_IN_NODE(PRESSURE, r_node);
    }
    return base_check;
}

std::string SbmFreeSurfaceRelativeInflowStabilizationCondition2D4N::Info() const
{
    return "SbmFreeSurfaceRelativeInflowStabilizationCondition2D4N";
}

void SbmFreeSurfaceRelativeInflowStabilizationCondition2D4N::CalculateFlux(MatrixType* pLhs, VectorType* pRhs) const
{
    const auto& r_parent = GetGeometry();
    const auto& r_rule = GetValue(SURROGATE_BOUNDARY_PROJECTION);
    const auto& r_transport = GetValue(SBM_BOUNDARY_VELOCITIES);
    const auto& r_settings = GetValue(GAP_BASIS_REGULARIZATION_SETTINGS);
    const bool regularize = r_settings.size() == 4 && r_settings[2] != 0.0;
    const double density = GetProperties()[DENSITY];
    const GapQ1BasisRegularization::PointType lower{r_parent[0].X(), r_parent[0].Y()};
    const GapQ1BasisRegularization::PointType upper{r_parent[2].X(), r_parent[2].Y()};
    for (IndexType g = 0; g < r_rule.size1(); ++g) {
        const auto shape = GapQ1BasisRegularization::Evaluate(
            lower, upper, {r_rule(g, 0), r_rule(g, 1)}, regularize,
            regularize ? r_settings[0] : 0.0, regularize ? r_settings[1] : 1.0).values;
        array_1d<double, 2> velocity = ZeroVector(2);
        for (IndexType i = 0; i < shape.size(); ++i) {
            const auto& r_value = r_parent[i].FastGetSolutionStepValue(VELOCITY);
            for (IndexType d = 0; d < 2; ++d) {
                velocity[d] += shape[i] * r_value[d];
            }
        }
        const double inflow = (r_transport(g, 0) - velocity[0]) * r_rule(g, 3)
                            + (r_transport(g, 1) - velocity[1]) * r_rule(g, 4);
        // Cancel the incoming advective energy flux relative to the moving interface.
        const double weight = 0.5 * density * r_rule(g, 6) * std::max(inflow, 0.0);
        if (weight == 0.0) {
            continue;
        }
        for (IndexType i = 0; i < shape.size(); ++i) {
            for (IndexType d = 0; d < 2; ++d) {
                if (pRhs) {
                    (*pRhs)[3*i+d] -= weight * shape[i] * velocity[d];
                }
                if (pLhs) {
                    for (IndexType j = 0; j < shape.size(); ++j) {
                        (*pLhs)(3*i+d, 3*j+d) += weight * shape[i] * shape[j];
                    }
                }
            }
        }
    }
}

} // namespace Kratos
