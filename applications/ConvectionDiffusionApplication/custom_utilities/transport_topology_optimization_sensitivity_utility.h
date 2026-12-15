// SPDX-License-Identifier: BSD-3-Clause
#pragma once

#include "includes/model_part.h"
#include "utilities/atomic_utilities.h"
#include "utilities/integration_utilities.h"
#include "utilities/parallel_utilities.h"
#include "utilities/reduction_utilities.h"
#include "custom_elements/transport_topology_optimization_element.h"
#include "custom_utilities/transport_topology_optimization_element_data.h"

namespace Kratos {

class TransportTopologyOptimizationSensitivityUtility
{
public:
    // Return the local integral. The analysis reduces it after time integration.
    static double CalculateOutletFunctional(ModelPart& rOutlet, const double Target)
    {
        KRATOS_TRY
        auto& r_conditions = rOutlet.GetCommunicator().LocalMesh().Conditions();
        return block_for_each<SumReduction<double>>(r_conditions, [Target](const Condition& rFace) {
            const auto& r_geom = rFace.GetGeometry();
            const auto method = IntegrationUtilities::GetIntegrationMethodForExactMassMatrixEvaluation(r_geom);
            const auto& r_points = r_geom.IntegrationPoints(method);
            const auto& r_N = r_geom.ShapeFunctionsValues(method);
            Vector det_j;
            r_geom.DeterminantOfJacobian(det_j, method);
            double result = 0.0;
            for (std::size_t g = 0; g < r_points.size(); ++g) {
                double difference = -Target;
                for (std::size_t i = 0; i < r_geom.size(); ++i) {
                    difference += r_N(g,i) * r_geom[i].FastGetSolutionStepValue(TEMPERATURE);
                }
                result += 0.5 * r_points[g].Weight() * det_j[g] * difference * difference;
            }
            return result;
        });
        KRATOS_CATCH("")
    }

    // The local rows follow the same node order as VariableUtils.
    static Matrix CalculateDesignPartials(ModelPart& rTransport)
    {
        KRATOS_TRY
        auto& r_comm = rTransport.GetCommunicator();
        block_for_each(rTransport.Nodes(), [](Node& rNode) {
            rNode.SetValue(TRANSPORT_RESIDUAL_SENSITIVITY, Vector(4, 0.0));
        });
        const auto& r_info = rTransport.GetProcessInfo();
        block_for_each(r_comm.LocalMesh().Elements(), Matrix(), [&](Element& rElement, Matrix& rLocal) {
            Calculate(rElement, r_info, rLocal, false);
            auto& r_geom = rElement.GetGeometry();
            for (std::size_t i = 0; i < rLocal.size1(); ++i) {
                auto& r_partials = r_geom[i].GetValue(TRANSPORT_RESIDUAL_SENSITIVITY);
                for (std::size_t j = 0; j < 4; ++j) {
                    AtomicAdd(r_partials[j], rLocal(i,j));
                }
            }
        });
        r_comm.AssembleNonHistoricalData(TRANSPORT_RESIDUAL_SENSITIVITY);
        auto& r_nodes = r_comm.LocalMesh().Nodes();
        Matrix result(r_nodes.size(), 4);
        IndexPartition<std::size_t>(r_nodes.size()).for_each([&](std::size_t i) {
            noalias(row(result, i)) = (r_nodes.begin()+i)->GetValue(TRANSPORT_RESIDUAL_SENSITIVITY);
        });
        return result;
        KRATOS_CATCH("")
    }

    // The two solvers share nodes and element IDs through ConnectivityPreserveModeler.
    static void SetVelocityAdjointRHS(ModelPart& rTransport, ModelPart& rFluid,
                                       const Variable<Vector>& rVariable)
    {
        KRATOS_TRY
        const auto& r_info = rTransport.GetProcessInfo();
        block_for_each(rTransport.GetCommunicator().LocalMesh().Elements(), Matrix(),
            [&](Element& rElement, Matrix& rLocal) {
                Calculate(rElement, r_info, rLocal, true);
                auto& r_fluid = rFluid.GetElement(rElement.Id());
                const auto block = rLocal.size2() + 1;
                Vector load(rLocal.size1()*block, 0.0);
                KRATOS_ERROR_IF(r_fluid.GetGeometry().size() != rLocal.size1()) << "Incompatible coupled mesh";
                for (std::size_t i = 0; i < rLocal.size1(); ++i) {
                    KRATOS_ERROR_IF(r_fluid.GetGeometry()[i].Id() != rElement.GetGeometry()[i].Id())
                        << "Different node order on coupled element " << rElement.Id();
                    for (std::size_t d = 0; d < rLocal.size2(); ++d) {
                        load[i*block+d] = rLocal(i,d);
                    }
                }
                r_fluid.SetValue(rVariable, load);
            });
        KRATOS_CATCH("")
    }

private:
    template<std::size_t TDim, std::size_t TNodes>
    using TransportElement = TransportTopologyOptimizationElement<
        TransportTopologyOptimizationElementData<TDim,TNodes,true>>;

    static void Calculate(const Element& rElement, const ProcessInfo& rInfo, Matrix& rLocal, bool Velocity)
    {
        if (const auto* p_tri = dynamic_cast<const TransportElement<2,3>*>(&rElement)) {
            p_tri->CalculateTransportDerivatives(rLocal, rInfo, Velocity);
        } else if (const auto* p_quad = dynamic_cast<const TransportElement<2,4>*>(&rElement)) {
            p_quad->CalculateTransportDerivatives(rLocal, rInfo, Velocity);
        } else if (const auto* p_tet = dynamic_cast<const TransportElement<3,4>*>(&rElement)) {
            p_tet->CalculateTransportDerivatives(rLocal, rInfo, Velocity);
        } else {
            KRATOS_ERROR << "Unsupported transport element " << rElement.Info();
        }
    }
};
} // namespace Kratos
