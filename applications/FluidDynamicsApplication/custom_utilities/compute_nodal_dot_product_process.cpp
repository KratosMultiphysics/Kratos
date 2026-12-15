//    |  /           |
//    ' /   __| _` | __|  _ \   __|
//    . \  |   (   | |   (   |\__ `
//   _|\_\_|  \__,_|\__|\___/ ____/
//                   Multi-Physics
//
//  License:         BSD License
//                   Kratos default license: kratos/license.txt

// System includes
#include <type_traits>

// Project includes
#include "custom_utilities/compute_nodal_dot_product_process.h"
#include "utilities/atomic_utilities.h"
#include "utilities/parallel_utilities.h"

namespace Kratos
{
int ComputeNodalDotProductProcess::Check()
{
    const int dim = mrModelPart.GetProcessInfo()[DOMAIN_SIZE];
    KRATOS_ERROR_IF(dim != 2 && dim != 3) << "Expected DOMAIN_SIZE 2 or 3." << std::endl;
    KRATOS_ERROR_IF(mrOutputVariable.Key() == mrAreaVariable.Key() ||
        mrOutputVariable.IsComponent() || mrAreaVariable.IsComponent())
        << "Expected distinct scalar output and area variables." << std::endl;

    std::visit([&](const auto& rFactors) {
        for (const auto* p_variable : {rFactors.first, rFactors.second}) {
            if (p_variable == nullptr) {
                continue;
            }
            KRATOS_ERROR_IF_NOT(mrModelPart.GetNodalSolutionStepVariablesList().Has(*p_variable))
                << "Missing historical variable " << p_variable->Name()
                << " in " << mrModelPart.FullName() << std::endl;
        }
    }, mFactors);
    return 0;
}

void ComputeNodalDotProductProcess::Execute()
{
    KRATOS_TRY

    Check();
    block_for_each(mrModelPart.Nodes(), [&](ModelPart::NodeType& rNode) {
        rNode.SetValue(mrOutputVariable, 0.0);
        rNode.SetValue(mrAreaVariable, 0.0);
    });

    std::visit([&](const auto& rFactors) {
        if (mrModelPart.GetProcessInfo()[DOMAIN_SIZE] == 2) {
            ComputeElementalContributions<2>(*rFactors.first, rFactors.second);
        } else {
            ComputeElementalContributions<3>(*rFactors.first, rFactors.second);
        }
    }, mFactors);

    auto& r_communicator = mrModelPart.GetCommunicator();
    r_communicator.AssembleNonHistoricalData(mrOutputVariable);
    r_communicator.AssembleNonHistoricalData(mrAreaVariable);

    block_for_each(mrModelPart.Nodes(), [&](ModelPart::NodeType& rNode) {
        const double area = rNode.GetValue(mrAreaVariable);
        if (area > 0.0) {
            rNode.GetValue(mrOutputVariable) /= area;
        }
    });

    KRATOS_CATCH("")
}

template<std::size_t TDim, class TDataType>
void ComputeNodalDotProductProcess::ComputeElementalContributions(
    const Variable<TDataType>& rLeftVariable,
    const Variable<TDataType>* pRightVariable)
{
    constexpr std::size_t num_nodes = TDim + 1;
    // Use the same quadrature as the fluid and transport topology optimization elements.
    constexpr auto method = GeometryData::IntegrationMethod::GI_GAUSS_2;
    const bool same_field = &rLeftVariable == pRightVariable;
    auto& r_elements = mrModelPart.GetCommunicator().LocalMesh().Elements();
    block_for_each(r_elements, [&](ModelPart::ElementType& rElement) {
        auto& r_geometry = rElement.GetGeometry();
        KRATOS_ERROR_IF(r_geometry.WorkingSpaceDimension() != TDim ||
            r_geometry.LocalSpaceDimension() != TDim || r_geometry.PointsNumber() != num_nodes)
            << "Expected a P1 triangle or tetrahedron in element " << rElement.Id() << std::endl;

        // The Jacobian of a linear simplex is constant over the element.
        const double det_j = r_geometry.DeterminantOfJacobian(0, method);
        KRATOS_ERROR_IF(det_j <= 0.0) << "Non-positive measure in element " << rElement.Id() << std::endl;
        const auto& r_points = r_geometry.IntegrationPoints(method);
        const auto& r_N = r_geometry.ShapeFunctionsValues(method);
        array_1d<double, num_nodes> contributions = ZeroVector(num_nodes);
        array_1d<double, num_nodes> areas = ZeroVector(num_nodes);

        for (std::size_t g = 0; g < r_points.size(); ++g) {
            // Interpolate each field first. Multiplying nodal values would miss cross terms.
            TDataType left = rLeftVariable.Zero();
            TDataType right = rLeftVariable.Zero();
            for (std::size_t a = 0; a < num_nodes; ++a) {
                left += r_N(g,a) * r_geometry[a].FastGetSolutionStepValue(rLeftVariable);
                if (pRightVariable && !same_field) {
                    right += r_N(g,a) * r_geometry[a].FastGetSolutionStepValue(*pRightVariable);
                }
            }
            if (same_field) {
                right = left;
            }

            double product = 0.0;
            if constexpr (std::is_same_v<TDataType, double>) {
                product = pRightVariable ? left * right : left;
            } else {
                for (std::size_t i = 0; i < TDim; ++i) {
                    product += left[i] * right[i];
                }
            }

            const double weight = det_j * r_points[g].Weight();
            for (std::size_t a = 0; a < num_nodes; ++a) {
                contributions[a] += weight * r_N(g,a) * product;
                areas[a] += weight * r_N(g,a);
            }
        }

        for (std::size_t a = 0; a < num_nodes; ++a) {
            AtomicAdd(r_geometry[a].GetValue(mrOutputVariable), contributions[a]);
            AtomicAdd(r_geometry[a].GetValue(mrAreaVariable), areas[a]);
        }
    });
}

} // namespace Kratos
