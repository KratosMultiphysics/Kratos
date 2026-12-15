// SPDX-License-Identifier: BSD-3-Clause
#pragma once

#include "includes/model_part.h"
#include "processes/process.h"
#include "utilities/atomic_utilities.h"
#include "utilities/parallel_utilities.h"
#include "custom_elements/fluid_topology_optimization_element.h"
#include "custom_utilities/fluid_topology_optimization_element_data.h"

namespace Kratos {

/// Assemble dS/d(alpha_i) without lumped projection or area normalization.
class ComputeNodalFluidStabilizationSensitivityProcess final : public Process
{
public:
    KRATOS_CLASS_POINTER_DEFINITION(ComputeNodalFluidStabilizationSensitivityProcess);

    explicit ComputeNodalFluidStabilizationSensitivityProcess(ModelPart& rModelPart)
        : mrModelPart(rModelPart) {}

    void Execute() override
    {
        KRATOS_TRY
        const auto dim = mrModelPart.GetProcessInfo()[DOMAIN_SIZE];
        KRATOS_ERROR_IF(dim != 2 && dim != 3) << "Expected DOMAIN_SIZE 2 or 3." << std::endl;
        block_for_each(mrModelPart.Nodes(), [](Node& rNode) {
            rNode.SetValue(FLUID_STABILIZATION_SENSITIVITY, 0.0);
        });
        if (dim == 2) {
            Assemble<2>();
        } else {
            Assemble<3>();
        }
        mrModelPart.GetCommunicator().AssembleNonHistoricalData(FLUID_STABILIZATION_SENSITIVITY);
        KRATOS_CATCH("")
    }

private:
    ModelPart& mrModelPart;

    template<std::size_t TDim>
    void Assemble()
    {
        using FluidElement = FluidTopologyOptimizationElement<
            FluidTopologyOptimizationElementData<TDim,TDim+1,true>>;
        const auto& r_info = mrModelPart.GetProcessInfo();
        auto& r_elements = mrModelPart.GetCommunicator().LocalMesh().Elements();
        block_for_each(r_elements, Vector(TDim+1), [&](Element& rElement, Vector& rLocal) {
            const auto* p_fluid = dynamic_cast<const FluidElement*>(&rElement);
            KRATOS_ERROR_IF_NOT(p_fluid) << "Expected a fluid topology optimization element, got "
                << rElement.Info() << " at element " << rElement.Id() << std::endl;
            p_fluid->CalculateStabilizationSensitivity(rLocal, r_info);
            auto& r_geometry = rElement.GetGeometry();
            for (std::size_t i = 0; i < TDim+1; ++i) {
                AtomicAdd(r_geometry[i].GetValue(FLUID_STABILIZATION_SENSITIVITY), rLocal[i]);
            }
        });
    }
};
} // namespace Kratos
