// KRATOS  ___|  |                   |                   |
//       \___ \  __|  __| |   |  __| __| |   |  __| _` | |
//             | |   |    |   | (    |   |   | |   (   | |
//       _____/ \__|_|   \__,_|\___|\__|\__,_|_|  \__,_|_| MECHANICS
//
//  License:         BSD License
//                   license: StructuralMechanicsApplication/license.txt

#include <array>
#include <string>

#include "containers/model.h"
#include "custom_response_functions/response_utilities/stress_response_definitions.h"
#include "structural_mechanics_application_variables.h"
#include "structural_mechanics_fast_suite.h"
#include "utilities/parallel_utilities.h"

namespace Kratos::Testing
{

KRATOS_TEST_CASE_IN_SUITE(AdjointSmallDisplacementVonMisesHydrostaticStress, KratosStructuralMechanicsFastSuite)
{
    Model model;
    auto& r_model_part = model.CreateModelPart("Solid");
    r_model_part.AddNodalSolutionStepVariable(DISPLACEMENT);
    r_model_part.CreateNewNode(1, 0.0, 0.0, 0.0);
    r_model_part.CreateNewNode(2, 1.0, 0.0, 0.0);
    r_model_part.CreateNewNode(3, 0.0, 1.0, 0.0);
    r_model_part.CreateNewNode(4, 0.0, 0.0, 1.0);
    r_model_part.CreateNewNode(5, 0.0, 0.0, -1.0);

    auto p_properties = r_model_part.CreateNewProperties(1);
    p_properties->SetValue(YOUNG_MODULUS, 30000.0);
    p_properties->SetValue(POISSON_RATIO, 0.25);
    p_properties->SetValue(CONSTITUTIVE_LAW, KratosComponents<ConstitutiveLaw>::Get("LinearElastic3DLaw").Clone());

    // The two tetrahedra share a face. Neither may perturb the other's displacement field.
    const std::string element_name = "AdjointFiniteDifferencingSmallDisplacementElement3D4N";
    r_model_part.CreateNewElement(element_name, 1, {1, 2, 3, 4}, p_properties);
    r_model_part.CreateNewElement(element_name, 2, {1, 2, 5, 3}, p_properties);
    const auto& r_process_info = r_model_part.GetProcessInfo();
    for (auto& r_element : r_model_part.Elements()) {
        r_element.Initialize(r_process_info);
        r_element.SetValue(TRACED_STRESS_TYPE, static_cast<int>(TracedStressType::VON_MISES_STRESS));
    }

    std::array<Matrix, 2> derivatives;
    const auto calculate_derivatives = [&]() {
        block_for_each(r_model_part.Elements(), [&](Element& rElement) {
            rElement.Calculate(STRESS_DISP_DERIV_ON_GP, derivatives[rElement.Id() - 1], r_process_info);
        });
    };

    for (const double dilation : {0.0, 0.01}) {
        for (auto& r_node : r_model_part.Nodes()) {
            noalias(r_node.FastGetSolutionStepValue(DISPLACEMENT)) = dilation * r_node.GetInitialPosition();
        }
        // At the apex of the von Mises norm, use the zero subgradient.
        calculate_derivatives();
        for (const auto& r_derivative : derivatives) {
            KRATOS_EXPECT_MATRIX_NEAR(r_derivative, ZeroMatrix(12, 1), 1e-12);
        }

        // A small axial strain on top of the dilation gives d(sigma_vm)/d(u_2x) = 2G.
        const double axial_displacement = dilation + 1e-10;
        r_model_part.GetNode(2).FastGetSolutionStepValue(DISPLACEMENT_X) = axial_displacement;
        calculate_derivatives();
        for (const auto& r_derivative : derivatives) {
            KRATOS_EXPECT_NEAR(r_derivative(3, 0), 24000.0, 1e-6);
        }
        KRATOS_EXPECT_EQ(r_model_part.GetNode(2).FastGetSolutionStepValue(DISPLACEMENT_X), axial_displacement);
    }
}

} // namespace Kratos::Testing
