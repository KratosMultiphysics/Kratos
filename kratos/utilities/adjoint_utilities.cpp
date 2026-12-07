//    |  /           |
//    ' /   __| _` | __|  _ \   __|
//    . \  |   (   | |   (   |\__ `
//   _|\_\_|  \__,_|\__|\___/ ____/
//                   Multi-Physics
//
//  License:         BSD License
//                   Kratos default license: kratos/license.txt
//
//  Main authors:    Suneth Warnakulasuriya
//

// System includes

// External includes

// Project includes
#include "includes/kratos_components.h"

// Include base h
#include "adjoint_utilities.h"

namespace Kratos
{

void AdjointUtilities::AddAdjointVariables(ModelPart& rModelPart)
{
    KRATOS_TRY

    KRATOS_ERROR_IF_NOT(rModelPart.NumberOfNodes() == 0)
        << "The adjoint model part \"" << rModelPart.FullName() << "\" needs to be empty to add adjoint variables.";

    std::vector<const VariableData*> adjoint_variable_data;
    for (const auto& primal_var_data : rModelPart.GetNodalSolutionStepVariablesList()) {
        if (primal_var_data.HasAdjointVariable()) {
            adjoint_variable_data.push_back(&primal_var_data.GetAdjointVariable());
        }
    }

    for (const auto& p_adjoint_var_data : adjoint_variable_data) {
        rModelPart.AddNodalSolutionStepVariable(*p_adjoint_var_data);
    }

    KRATOS_CATCH("");
}

void AdjointUtilities::AddAdjointDofs(ModelPart& rModelPart)
{
    KRATOS_TRY

    block_for_each(rModelPart.Nodes(), [](ModelPart::NodeType& rNode) {
        std::vector<const Variable<double>*> adjoint_variables;
        for (const auto& p_dof : rNode.GetDofs()) {
            if (auto p_var = dynamic_cast<const Variable<double>*>(&p_dof->GetVariable())) {
                adjoint_variables.push_back(&p_var->GetAdjointVariable());
            } else {
                KRATOS_ERROR << "Unsupported dof type found. Only supports dofs of scalar values [ dof variable = "
                             << p_dof->GetVariable().Name() << ", node = " << rNode << " ]." << std::endl;
            }
        }
        for (const auto p_variable : adjoint_variables) {
            rNode.AddDof(*p_variable);
        }
    });

    KRATOS_CATCH("");
}

void AdjointUtilities::ApplyAdjointFixities(ModelPart& rModelPart)
{
    KRATOS_TRY

    block_for_each(rModelPart.Nodes(), [](ModelPart::NodeType& rNode) {
        for (auto itr = rNode.GetDofs().begin(); itr != rNode.GetDofs().end(); ++itr) {
            if ((*itr)->GetVariable().HasAdjointVariable()) {
                if (auto p_var = dynamic_cast<const Variable<double>*>(&(itr->get()->GetVariable()))) {
                    if (rNode.IsFixed(*p_var)) {
                        rNode.Fix(p_var->GetAdjointVariable());
                    } else {
                        rNode.Free(p_var->GetAdjointVariable());
                    }
                } else {
                    KRATOS_ERROR << "Unsupported dof type found. Only supports dofs of scalar values [ dof variable = "
                                << itr->get()->GetVariable().Name() << ", node = " << rNode << " ]." << std::endl;
                }
            }
        }
    });

    KRATOS_CATCH("");
}

} // namespace Kratos
