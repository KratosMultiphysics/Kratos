//    |  /           |
//    ' /   __| _` | __|  _ \   __|
//    . \  |   (   | |   (   |\__ `
//   _|\_\_|  \__,_|\__|\___/ ____/
//                   Multi-Physics
//
//  License:         BSD License
//                   Kratos default license: kratos/license.txt

// System includes
#include <utility>

// Project includes
#include "custom_utilities/compute_nodal_dot_product_of_gradients_process.h"
#include "utilities/atomic_utilities.h"
#include "utilities/geometry_utilities.h"
#include "utilities/parallel_utilities.h"

namespace Kratos
{
ComputeNodalDotProductOfGradientsProcess::ComputeNodalDotProductOfGradientsProcess(
    ModelPart& rModelPart,
    const ScalarVariableType& rLeftVariable,
    const ScalarVariableType& rRightVariable,
    const ScalarVariableType& rOutputVariable,
    const ScalarVariableType& rAreaVariable,
    bool FirstFactorIsNonHistorical)
    : ComputeNodalDotProductOfGradientsProcess(
        rModelPart, ComponentsType{&rLeftVariable}, ComponentsType{&rRightVariable},
        rOutputVariable, rAreaVariable)
{
    mFirstFactorIsNonHistorical = FirstFactorIsNonHistorical;
}

ComputeNodalDotProductOfGradientsProcess::ComputeNodalDotProductOfGradientsProcess(
    ModelPart& rModelPart,
    ComponentsType LeftVariables,
    ComponentsType RightVariables,
    const ScalarVariableType& rOutputVariable,
    const ScalarVariableType& rAreaVariable,
    bool TransposeSecondFactor)
    : mrModelPart(rModelPart),
      mLeftVariables(std::move(LeftVariables)),
      mRightVariables(std::move(RightVariables)),
      mrOutputVariable(rOutputVariable),
      mrAreaVariable(rAreaVariable),
      mTransposeSecondFactor(TransposeSecondFactor)
{
}

int ComputeNodalDotProductOfGradientsProcess::Check()
{
    const int dim = mrModelPart.GetProcessInfo()[DOMAIN_SIZE];
    KRATOS_ERROR_IF(dim != 2 && dim != 3) << "Expected DOMAIN_SIZE 2 or 3." << std::endl;
    KRATOS_ERROR_IF(mrOutputVariable.Key() == mrAreaVariable.Key() ||
        mrOutputVariable.IsComponent() || mrAreaVariable.IsComponent())
        << "Expected distinct scalar output and area variables." << std::endl;

    const auto size = mLeftVariables.size();
    KRATOS_ERROR_IF(size != mRightVariables.size() ||
        (size != static_cast<std::size_t>(dim) && (size != 1 || mTransposeSecondFactor)))
        << "Expected two scalars or two lists of DOMAIN_SIZE components. "
        << "Transposition requires vector fields." << std::endl;

    for (const auto* p_variables : {&mLeftVariables, &mRightVariables}) {
        for (const auto* p_variable : *p_variables) {
            KRATOS_ERROR_IF_NOT(p_variable) << "Null input variable." << std::endl;
            if (mFirstFactorIsNonHistorical && p_variables == &mLeftVariables) {
                KRATOS_ERROR_IF(p_variable->Key() == mrOutputVariable.Key() || p_variable->Key() == mrAreaVariable.Key())
                    << "Non-historical input must differ from both output variables." << std::endl;
                continue;
            }
            KRATOS_ERROR_IF_NOT(mrModelPart.GetNodalSolutionStepVariablesList().Has(*p_variable))
                << "Missing historical variable " << p_variable->Name()
                << " in " << mrModelPart.FullName() << std::endl;
        }
    }
    return 0;
}

void ComputeNodalDotProductOfGradientsProcess::Execute()
{
    KRATOS_TRY

    Check();
    block_for_each(mrModelPart.Nodes(), [&](ModelPart::NodeType& rNode) {
        KRATOS_ERROR_IF(mFirstFactorIsNonHistorical && !rNode.Has(*mLeftVariables.front()))
            << "Missing non-historical " << mLeftVariables.front()->Name() << " on node " << rNode.Id() << std::endl;
        rNode.SetValue(mrOutputVariable, 0.0);
        rNode.SetValue(mrAreaVariable, 0.0);
    });

    if (mrModelPart.GetProcessInfo()[DOMAIN_SIZE] == 2) {
        ComputeElementalContributions<2>();
    } else {
        ComputeElementalContributions<3>();
    }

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

template<std::size_t TDim>
void ComputeNodalDotProductOfGradientsProcess::ComputeElementalContributions()
{
    constexpr std::size_t num_nodes = TDim + 1;
    auto& r_elements = mrModelPart.GetCommunicator().LocalMesh().Elements();
    block_for_each(r_elements, [&](ModelPart::ElementType& rElement) {
        auto& r_geometry = rElement.GetGeometry();
        KRATOS_ERROR_IF(r_geometry.WorkingSpaceDimension() != TDim ||
            r_geometry.LocalSpaceDimension() != TDim || r_geometry.PointsNumber() != num_nodes)
            << "Expected a P1 triangle or tetrahedron in element " << rElement.Id() << std::endl;

        BoundedMatrix<double, num_nodes, TDim> DN_DX;
        array_1d<double, num_nodes> N;
        double volume;
        GeometryUtils::CalculateGeometryData(r_geometry, DN_DX, N, volume);
        KRATOS_ERROR_IF(volume <= 0.0) << "Non-positive measure in element " << rElement.Id() << std::endl;

        // A scalar field supplies one row, a vector field supplies TDim rows.
        const auto calculate_gradient = [&](const ScalarVariableType& rVariable, bool NonHistorical) {
            array_1d<double, TDim> gradient = ZeroVector(TDim);
            for (std::size_t a = 0; a < num_nodes; ++a) {
                const double value = NonHistorical ? r_geometry[a].GetValue(rVariable)
                                                   : r_geometry[a].FastGetSolutionStepValue(rVariable);
                for (std::size_t j = 0; j < TDim; ++j) {
                    gradient[j] += value * DN_DX(a,j);
                }
            }
            return gradient;
        };

        double product = 0.0;
        BoundedMatrix<double, TDim, TDim> G, H;
        for (std::size_t i = 0; i < mLeftVariables.size(); ++i) {
            const auto g = calculate_gradient(*mLeftVariables[i], mFirstFactorIsNonHistorical);
            const bool same_field = !mFirstFactorIsNonHistorical && mLeftVariables[i] == mRightVariables[i];
            const auto h = same_field ? g : calculate_gradient(*mRightVariables[i], false);
            if (mTransposeSecondFactor) {
                row(G,i) = g;
                row(H,i) = h;
            } else {
                product += inner_prod(g, h);
            }
        }
        if (mTransposeSecondFactor) {
            for (std::size_t i = 0; i < TDim; ++i) {
                for (std::size_t j = 0; j < TDim; ++j) {
                    product += G(i,j) * H(j,i);
                }
            }
        }

        // P1 gradients are constant. Centroid integration of N_a times their product is exact.
        for (std::size_t a = 0; a < num_nodes; ++a) {
            const double weight = volume * N[a];
            AtomicAdd(r_geometry[a].GetValue(mrOutputVariable), weight * product);
            AtomicAdd(r_geometry[a].GetValue(mrAreaVariable), weight);
        }
    });
}

} // namespace Kratos
