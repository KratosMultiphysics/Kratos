// KRATOS___
//     //   ) )
//    //         ___      ___
//   //  ____  //___) ) //   ) )
//  //    / / //       //   / /
// ((____/ / ((____   ((___/ /  MECHANICS
//
//  License:         geo_mechanics_application/license.txt
//
//  Main authors:    Aron Noordam
//

// Project includes
#include "containers/model.h"
#include "custom_conditions/U_Pw_condition.h"
#include "custom_conditions/U_Pw_face_load_interface_condition.h"
#include "geometries/line_2d_2.h"
#include "includes/stream_serializer.h"
#include "structural_mechanics_application.h"
#include "structural_mechanics_application_variables.h"
#include "tests/cpp_tests/geo_mechanics_fast_suite.h"

using namespace Kratos;

namespace Kratos::Testing
{

KRATOS_TEST_CASE_IN_SUITE(CalculateLeftHandSideUPwCondition_ReturnsEmptyMatrix, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    auto p_line_geometry = std::make_shared<Line2D2<Node>>(make_intrusive<Node>(1, 0.0, 0.0, 0.0),
                                                           make_intrusive<Node>(2, 1.0, 0.0, 0.0));
    auto cond            = UPwCondition<2, 2>(1, p_line_geometry, nullptr);

    Matrix left_hand_side_matrix = ZeroMatrix(6, 6);
    cond.CalculateLeftHandSide(left_hand_side_matrix, ProcessInfo{});

    Matrix expected_matrix = ZeroMatrix(0, 0);
    KRATOS_CHECK_MATRIX_NEAR(left_hand_side_matrix, expected_matrix, 1.0e-6);
}

KRATOS_TEST_CASE_IN_SUITE(UPwCondition_FootingFaceLoadsAfterRestart, KratosGeoMechanicsFastSuite)
{
    auto p_structural_application = std::make_shared<KratosStructuralMechanicsApplication>();
    this->ImportApplicationIntoKernel(p_structural_application);

    Model model;
    auto& r_model_part = model.CreateModelPart("Soil");
    r_model_part.AddNodalSolutionStepVariable(NORMAL_CONTACT_STRESS);
    r_model_part.AddNodalSolutionStepVariable(SURFACE_LOAD);
    r_model_part.CreateNewNode(1, 0., 0., 0.);
    r_model_part.CreateNewNode(2, 1., 0., 0.);
    r_model_part.CreateNewNode(3, 1., 1., 0.);
    r_model_part.CreateNewNode(4, 0., 1., 0.);
    for (auto& r_node : r_model_part.Nodes()) {
        r_node.FastGetSolutionStepValue(NORMAL_CONTACT_STRESS) = 6. * r_node.X();
        r_node.FastGetSolutionStepValue(SURFACE_LOAD_Z)        = -6. * r_node.X();
    }

    // Integrating -6x on the unit square gives -1/2 at each left node
    // and -1 at each right node. Two-point Gauss quadrature is exact.
    Vector expected = ZeroVector(16);
    expected[2] = expected[11] = -0.5;
    expected[5] = expected[8] = -1.;
    const auto p_properties   = r_model_part.CreateNewProperties(1);
    for (const auto* p_name : {"UPwNormalFaceLoadCondition3D4N", "UPwFaceLoadCondition3D4N"}) {
        const auto p_condition = r_model_part.CreateNewCondition(
            p_name, r_model_part.NumberOfConditions() + 1, {1, 2, 3, 4}, p_properties);
        auto serializer = StreamSerializer{};
        serializer.save("Condition", p_condition);
        Condition::Pointer p_loaded;
        serializer.load("Condition", p_loaded);

        const auto method = p_loaded->GetIntegrationMethod();
        KRATOS_EXPECT_EQ(method, GeometryData::IntegrationMethod::GI_GAUSS_2);
        auto loads = Vector{};
        p_loaded->CalculateRightHandSide(loads, r_model_part.GetProcessInfo());
        KRATOS_EXPECT_VECTOR_NEAR(loads, expected, 1.e-12);
    }
}

KRATOS_TEST_CASE_IN_SUITE(UPwCondition_InterfaceRule, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // The interface selects its own integration rule in the default constructor.
    const auto condition = UPwFaceLoadInterfaceCondition<3, 4>{};
    KRATOS_EXPECT_EQ(condition.GetIntegrationMethod(), GeometryData::IntegrationMethod::GI_GAUSS_1);
}

} // namespace Kratos::Testing
