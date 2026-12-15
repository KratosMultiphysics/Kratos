//    |  /           |
//    ' /   __| _` | __|  _ \   __|
//    . \  |   (   | |   (   |\__ `
//   _|\_\_|  \__,_|\__|\___/ ____/
//                   Multi-Physics
//
//  License:         BSD License
//                   Kratos default license: kratos/license.txt

#pragma once

// System includes
#include <utility>
#include <variant>

// Project includes
#include "includes/define.h"
#include "includes/model_part.h"
#include "processes/process.h"

namespace Kratos
{
/// @ingroup FluidDynamicsApplication
/// @brief Project the product of two historical fields onto P1 nodes by mass lumping.
/// Both output variables are non-historical. Vector products use DOMAIN_SIZE components.
class KRATOS_API(FLUID_DYNAMICS_APPLICATION) ComputeNodalDotProductProcess final : public Process
{
public:
    KRATOS_CLASS_POINTER_DEFINITION(ComputeNodalDotProductProcess);

    using ScalarVariableType = Variable<double>;
    using VectorVariableType = Variable<array_1d<double, 3>>;

    template<class TDataType>
    ComputeNodalDotProductProcess(
        ModelPart& rModelPart,
        const Variable<TDataType>& rLeftVariable,
        const Variable<TDataType>& rRightVariable,
        const ScalarVariableType& rOutputVariable,
        const ScalarVariableType& rAreaVariable)
        : mrModelPart(rModelPart),
          mFactors(std::make_pair(&rLeftVariable, &rRightVariable)),
          mrOutputVariable(rOutputVariable),
          mrAreaVariable(rAreaVariable)
    {
    }

    /// A single scalar input projects the field itself (unit second factor).
    ComputeNodalDotProductProcess(
        ModelPart& rModelPart,
        const ScalarVariableType& rField,
        const ScalarVariableType& rOutputVariable,
        const ScalarVariableType& rAreaVariable)
        : mrModelPart(rModelPart),
          mFactors(std::make_pair(&rField, static_cast<const ScalarVariableType*>(nullptr))),
          mrOutputVariable(rOutputVariable),
          mrAreaVariable(rAreaVariable)
    {
    }

    int Check() override;
    void Execute() override;

    std::string Info() const override
    {
        return "ComputeNodalDotProductProcess";
    }

private:
    ModelPart& mrModelPart;
    const std::variant<
        std::pair<const ScalarVariableType*, const ScalarVariableType*>,
        std::pair<const VectorVariableType*, const VectorVariableType*>> mFactors;
    const ScalarVariableType& mrOutputVariable;
    const ScalarVariableType& mrAreaVariable;

    template<std::size_t TDim, class TDataType>
    void ComputeElementalContributions(
        const Variable<TDataType>& rLeftVariable,
        const Variable<TDataType>* pRightVariable);
};

} // namespace Kratos
