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
#include <vector>

// Project includes
#include "includes/define.h"
#include "includes/model_part.h"
#include "processes/process.h"

namespace Kratos
{
/// @ingroup FluidDynamicsApplication
/// @brief Lump the elementwise product of two field gradients onto nodes.
/// For P1 triangles and tetrahedra, the nodal weight is the element measure
/// divided by the number of nodes. Both output variables are non-historical.
class KRATOS_API(FLUID_DYNAMICS_APPLICATION) ComputeNodalDotProductOfGradientsProcess final : public Process
{
public:
    KRATOS_CLASS_POINTER_DEFINITION(ComputeNodalDotProductOfGradientsProcess);

    using ScalarVariableType = Variable<double>;
    using ComponentsType = std::vector<const ScalarVariableType*>;

    /// Scalar fields. The direct field can be stored in non-historical data during the adjoint sweep.
    ComputeNodalDotProductOfGradientsProcess(
        ModelPart& rModelPart,
        const ScalarVariableType& rLeftVariable,
        const ScalarVariableType& rRightVariable,
        const ScalarVariableType& rOutputVariable,
        const ScalarVariableType& rAreaVariable,
        bool FirstFactorIsNonHistorical = false);

    /// For vector fields, pass DOMAIN_SIZE components in Cartesian order.
    /// With G_ij = d u_i / d x_j, compute G:H or, if TransposeSecondFactor, G:H^T.
    ComputeNodalDotProductOfGradientsProcess(
        ModelPart& rModelPart,
        ComponentsType LeftVariables,
        ComponentsType RightVariables,
        const ScalarVariableType& rOutputVariable,
        const ScalarVariableType& rAreaVariable,
        bool TransposeSecondFactor = false);

    int Check() override;
    void Execute() override;

    std::string Info() const override
    {
        return "ComputeNodalDotProductOfGradientsProcess";
    }

private:
    ModelPart& mrModelPart;
    const ComponentsType mLeftVariables;
    const ComponentsType mRightVariables;
    const ScalarVariableType& mrOutputVariable;
    const ScalarVariableType& mrAreaVariable;
    const bool mTransposeSecondFactor;
    bool mFirstFactorIsNonHistorical = false;

    template<std::size_t TDim>
    void ComputeElementalContributions();
};

} // namespace Kratos
