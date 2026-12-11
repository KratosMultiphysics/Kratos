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


#include "custom_conditions/convection_gap_condition.h"
#include "custom_utilities/gap_q1_basis_regularization.h"
#include "fluid_dynamics_application_variables.h"
#include "includes/element.h"
#include "includes/global_pointer_variables.h"
#include "integration/line_gauss_legendre_integration_points.h"

namespace Kratos {
Condition::Pointer ConvectionGapCondition2D::Create(IndexType Id, GeometryType::Pointer pGeometry,
                                                     PropertiesType::Pointer pProperties) const
{
    return Kratos::make_intrusive<ConvectionGapCondition2D>(Id, pGeometry, pProperties);
}
Condition::Pointer ConvectionGapCondition2D::Create(IndexType Id, const NodesArrayType& rNodes,
                                                     PropertiesType::Pointer pProperties) const
{
    return Create(Id, Kratos::make_shared<Geometry<Node>>(rNodes), pProperties);
}
void ConvectionGapCondition2D::GetDofList(DofsVectorType& rDofs, const ProcessInfo&) const
{
    rDofs.resize(2*GetGeometry().size());
    for (std::size_t i = 0; i < GetGeometry().size(); ++i) {
        rDofs[2*i] = GetGeometry()[i].pGetDof(FRACTIONAL_VELOCITY_X);
        rDofs[2*i+1] = GetGeometry()[i].pGetDof(FRACTIONAL_VELOCITY_Y);
    }
}
void ConvectionGapCondition2D::EquationIdVector(EquationIdVectorType& rIds, const ProcessInfo& rInfo) const
{
    DofsVectorType dofs;
    GetDofList(dofs, rInfo);
    rIds.resize(dofs.size(), false);
    for (std::size_t i = 0; i < dofs.size(); ++i) rIds[i] = dofs[i]->EquationId();
}
int ConvectionGapCondition2D::Check(const ProcessInfo&) const
{
    KRATOS_TRY
    KRATOS_ERROR_IF(Id() < 1) << "Convection gap condition requires a positive ID." << std::endl;
    KRATOS_ERROR_IF_NOT(Has(NEIGHBOUR_ELEMENTS)) << "Convection gap condition requires parent elements." << std::endl;
    const auto& r_parents = GetValue(NEIGHBOUR_ELEMENTS);
    KRATOS_ERROR_IF(r_parents.size() != 1 && r_parents.size() != 2)
        << "Convection gap condition requires one or two parents." << std::endl;
    KRATOS_ERROR_IF_NOT(Has(SURROGATE_BOUNDARY_FACE_COORDINATES))
        << "Convection gap condition requires segment coordinates." << std::endl;
    const auto& r_segment = GetValue(SURROGATE_BOUNDARY_FACE_COORDINATES);
    KRATOS_ERROR_IF(r_segment.size1() != 2 || r_segment.size2() != 3)
        << "Convection gap segment coordinates must be a 2x3 matrix." << std::endl;
    for (std::size_t i = 0; i < 2; ++i) {
        for (std::size_t d = 0; d < 3; ++d) {
            KRATOS_ERROR_IF_NOT(std::isfinite(r_segment(i,d))) << "Non-finite convection gap coordinate." << std::endl;
        }
    }
    KRATOS_ERROR_IF(std::hypot(r_segment(1,0)-r_segment(0,0), r_segment(1,1)-r_segment(0,1)) <= 0.0)
        << "Convection gap segment has zero length." << std::endl;
    for (const auto& r_node : GetGeometry()) {
        KRATOS_ERROR_IF_NOT(r_node.SolutionStepsDataHas(VELOCITY) && r_node.SolutionStepsDataHas(FRACTIONAL_VELOCITY))
            << "Convection gap node " << r_node.Id() << " requires velocity data." << std::endl;
        KRATOS_ERROR_IF_NOT(r_node.HasDofFor(FRACTIONAL_VELOCITY_X) && r_node.HasDofFor(FRACTIONAL_VELOCITY_Y))
            << "Convection gap node " << r_node.Id() << " requires fractional velocity DOFs." << std::endl;
    }
    for (std::size_t i = 0; i < r_parents.size(); ++i) {
        const auto& r_geometry = r_parents[i].GetGeometry();
        KRATOS_ERROR_IF(r_geometry.GetGeometryType() != GeometryData::KratosGeometryType::Kratos_Quadrilateral2D4 ||
                        r_geometry.Area() <= 0.0)
            << "Convection gap requires nondegenerate Q1 parent elements." << std::endl;
        for (const auto& r_node : r_geometry) {
            bool found = false;
            for (const auto& r_condition_node : GetGeometry()) found |= r_node.Id() == r_condition_node.Id();
            KRATOS_ERROR_IF_NOT(found) << "Convection gap parent node missing from condition." << std::endl;
        }
    }
    return 0;
    KRATOS_CATCH("")
}
void ConvectionGapCondition2D::CalculateLocalSystem(MatrixType& rLHS, VectorType& rRHS, const ProcessInfo& rInfo)
{
    const auto& r_parents = GetValue(NEIGHBOUR_ELEMENTS);
    KRATOS_ERROR_IF(r_parents.size() != 1 && r_parents.size() != 2) << "Convection gap needs one or two parents." << std::endl;
    const auto& r_segment = GetValue(SURROGATE_BOUNDARY_FACE_COORDINATES);
    const double dx = r_segment(1,0)-r_segment(0,0), dy = r_segment(1,1)-r_segment(0,1);
    const double length = std::hypot(dx,dy);
    KRATOS_ERROR_IF(length <= 0.0) << "Convection gap segment has zero length." << std::endl;
    const double nx = dy/length, ny = -dx/length;
    const std::size_t size = GetGeometry().size();
    rLHS = ZeroMatrix(2*size,2*size);
    rRHS = ZeroVector(2*size);
    for (const auto& r_gp : LineGaussLegendreIntegrationPoints3::IntegrationPoints()) {
        const double xi = r_gp.X(), weight = 0.5*length*r_gp.Weight();
        const Point point(0.5*((1-xi)*r_segment(0,0)+(1+xi)*r_segment(1,0)),
                          0.5*((1-xi)*r_segment(0,1)+(1+xi)*r_segment(1,1)), 0.0);
        std::array<Vector,2> shape;
        std::array<array_1d<double,3>,2> velocity;
        for (std::size_t s = 0; s < 2; ++s) {
            shape[s].resize(size, false);
            shape[s].clear();
            velocity[s].clear();
        }
        array_1d<double,3> accepted = ZeroVector(3);
        for (std::size_t s = 0; s < r_parents.size(); ++s) {
            const auto& parent = r_parents[s].GetGeometry();
            GeometryType::CoordinatesArrayType local = ZeroVector(3);
            parent.PointLocalCoordinates(local, point);
            Vector n;
            parent.ShapeFunctionsValues(n, local);
            if (Has(GAP_BASIS_REGULARIZATION_SETTINGS)) {
                const auto& r_settings = GetValue(GAP_BASIS_REGULARIZATION_SETTINGS);
                KRATOS_ERROR_IF(r_settings.size() != 4 || parent.size() != 4)
                    << "Convection gap regularization requires four settings and Q1 parents." << std::endl;
                if (r_settings[2] == 1.0) {
                    const auto mapped = GapQ1BasisRegularization::Evaluate(
                        {{parent[0].X(), parent[0].Y()}}, {{parent[2].X(), parent[2].Y()}},
                        {{point.X(), point.Y()}}, true, r_settings[0], r_settings[1]);
                    for (std::size_t i = 0; i < 4; ++i) n[i] = mapped.values[i];
                }
            }
            for (std::size_t i = 0; i < parent.size(); ++i) {
                std::size_t k = 0;
                while (k < size && GetGeometry()[k].Id() != parent[i].Id()) ++k;
                KRATOS_ERROR_IF(k == size) << "Convection parent node missing from condition." << std::endl;
                shape[s][k] += n[i];
                noalias(velocity[s]) += n[i]*parent[i].FastGetSolutionStepValue(FRACTIONAL_VELOCITY);
                if (s == 0) noalias(accepted) += n[i]*parent[i].FastGetSolutionStepValue(VELOCITY,1);
            }
        }
        array_1d<double,3> adv = velocity[0];
        if (r_parents.size() == 2) adv = 0.5*(velocity[0]+velocity[1]);
        const double flux = adv[0]*nx + adv[1]*ny;
        // A marked one-parent obstacle condition weakly imposes a stationary
        // no-slip trace. The transient and advective terms have velocity units.
        if (Has(PENALTY_COEFFICIENT) && GetValue(PENALTY_COEFFICIENT) > 0.0) {
            KRATOS_ERROR_IF(r_parents.size() != 1) << "Wall penalty requires one parent." << std::endl;
            const auto& g = r_parents[0].GetGeometry();
            double h = std::numeric_limits<double>::max();
            for (std::size_t i = 0; i < g.size(); ++i)
                h = std::min(h, std::hypot(g[i].X()-g[(i+1)%g.size()].X(), g[i].Y()-g[(i+1)%g.size()].Y()));
            double relative_flux = flux;
            for (std::size_t i = 0; i < size; ++i) {
                const auto& mesh_velocity = GetGeometry()[i].FastGetSolutionStepValue(MESH_VELOCITY);
                relative_flux -= shape[0][i]*(mesh_velocity[0]*nx + mesh_velocity[1]*ny);
            }
            const double factor = weight * GetValue(PENALTY_COEFFICIENT) *
                (rInfo[BDF_COEFFICIENTS][0]*h + std::abs(relative_flux));
            for (std::size_t i = 0; i < size; ++i)
                for (std::size_t j = 0; j < size; ++j)
                    for (unsigned int d = 0; d < 2; ++d)
                        rLHS(2*i+d, 2*j+d) += factor*shape[0][i]*shape[0][j];
            continue;
        }
        if (r_parents.size() == 1 && flux >= 0.0) continue;
        const std::size_t incoming = r_parents.size() == 1 || flux < 0.0 ? 0 : 1;
        const std::size_t outgoing = 1 - incoming;
        const double factor = weight * std::abs(flux);
        for (std::size_t i = 0; i < size; ++i) {
            for (unsigned int d = 0; d < 2; ++d) {
                if (r_parents.size() == 1) rRHS[2*i+d] += factor*shape[0][i]*accepted[d];
                for (std::size_t j = 0; j < size; ++j) {
                    const double jump = shape[incoming][j] - (r_parents.size() == 2 ? shape[outgoing][j] : 0.0);
                    rLHS(2*i+d,2*j+d) += factor*shape[incoming][i]*jump;
                }
            }
        }
    }
    for (std::size_t i = 0; i < size; ++i)
        for (unsigned int d = 0; d < 2; ++d)
            for (std::size_t j = 0; j < size; ++j)
                rRHS[2*i+d] -= rLHS(2*i+d,2*j+d)*GetGeometry()[j].FastGetSolutionStepValue(FRACTIONAL_VELOCITY)[d];
}
}
