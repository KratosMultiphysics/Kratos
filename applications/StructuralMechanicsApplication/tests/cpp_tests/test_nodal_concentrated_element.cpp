// KRATOS  ___|  |                   |                   |
//       \___ \  __|  __| |   |  __| __| |   |  __| _` | |
//             | |   |    |   | (    |   |   | |   (   | |
//       _____/ \__|_|   \__,_|\___|\__|\__,_|_|  \__,_|_| MECHANICS
//
//  License:         BSD License
//                   license: structural_mechanics_application/license.txt
//
//  Main authors:    Aron Noordam
//

// Project includes
#include "containers/model.h"
#include "custom_constitutive/elastic_isotropic_3d.h"
#include "custom_constitutive/linear_nodal_spring_constitutive_law.h"
#include "custom_constitutive/linear_plane_stress.h"
#include "custom_elements/nodal_elements/nodal_concentrated_element.hpp"
#include "geometries/point_3d.h"
#include "includes/initial_state.h"
#include "structural_mechanics_fast_suite.h"
#include "structural_mechanics_application_variables.h"

namespace Kratos::Testing {

namespace {

    /**
     * \brief Sets up a nodal concentrated element with nodal displacement, volume acceleration, mass and stiffness
     * \param  rModelPart Current model part
     * \param  rElementName Registered name of the element (NodalConcentratedElement2D1N or NodalConcentratedElement3D1N)
     * \return NodalConcentratedElement
     */
    Element::Pointer SetUpNodalConcentratedElement(ModelPart& rModelPart, const std::string& rElementName)
    {
        rModelPart.AddNodalSolutionStepVariable(DISPLACEMENT);
        rModelPart.AddNodalSolutionStepVariable(VOLUME_ACCELERATION);

        // Set the element properties
        const auto p_elem_prop = rModelPart.CreateNewProperties(0);

        // Create the test element
        auto p_node = rModelPart.CreateNewNode(1, 0.0, 0.0, 0.0);
        p_node->FastGetSolutionStepValue(DISPLACEMENT) = array_1d<double, 3>{ 5.0, 6.0, 7.0 };
        p_node->FastGetSolutionStepValue(VOLUME_ACCELERATION) = array_1d<double, 3>{ 1.0, -9.81, 2.0 };

        const std::vector<ModelPart::IndexType> element_nodes{ 1 };
        auto p_element = rModelPart.CreateNewElement(rElementName, 1, element_nodes, p_elem_prop);

        p_element->SetValue(NODAL_MASS, 2.5);
        p_element->SetValue(NODAL_DISPLACEMENT_STIFFNESS, array_1d<double, 3>{ 2.0, 3.0, 4.0 });

        return p_element;
    }

}

    // Tests the internal forces of the NodalConcentratedElement2D1N
    KRATOS_TEST_CASE_IN_SUITE(NodalConcentratedElementInternalForces2D, KratosStructuralMechanicsFastSuite)
    {
        Model current_model;
        auto& r_model_part = current_model.CreateModelPart("ModelPart", 1);
        auto p_element = SetUpNodalConcentratedElement(r_model_part, "NodalConcentratedElement2D1N");

        Vector calculated_internal_forces;
        p_element->Calculate(INTERNAL_FORCES_VECTOR, calculated_internal_forces, r_model_part.GetProcessInfo());

        // Fint = K * u, the z-component is not part of a 2D element
        Vector expected_internal_forces = ZeroVector(2);
        expected_internal_forces(0) = 2.0 * 5.0;
        expected_internal_forces(1) = 3.0 * 6.0;

        KRATOS_EXPECT_VECTOR_NEAR(expected_internal_forces, calculated_internal_forces, 1e-10);
    }

    // Tests the internal forces of the NodalConcentratedElement3D1N
    KRATOS_TEST_CASE_IN_SUITE(NodalConcentratedElementInternalForces3D, KratosStructuralMechanicsFastSuite)
    {
        Model current_model;
        auto& r_model_part = current_model.CreateModelPart("ModelPart", 1);
        auto p_element = SetUpNodalConcentratedElement(r_model_part, "NodalConcentratedElement3D1N");

        Vector calculated_internal_forces;
        p_element->Calculate(INTERNAL_FORCES_VECTOR, calculated_internal_forces, r_model_part.GetProcessInfo());

        // Fint = K * u
        Vector expected_internal_forces = ZeroVector(3);
        expected_internal_forces(0) = 2.0 * 5.0;
        expected_internal_forces(1) = 3.0 * 6.0;
        expected_internal_forces(2) = 4.0 * 7.0;

        KRATOS_EXPECT_VECTOR_NEAR(expected_internal_forces, calculated_internal_forces, 1e-10);
    }

    // Tests the external forces of the NodalConcentratedElement2D1N
    KRATOS_TEST_CASE_IN_SUITE(NodalConcentratedElementExternalForces2D, KratosStructuralMechanicsFastSuite)
    {
        Model current_model;
        auto& r_model_part = current_model.CreateModelPart("ModelPart", 1);
        auto p_element = SetUpNodalConcentratedElement(r_model_part, "NodalConcentratedElement2D1N");

        Vector calculated_external_forces;
        p_element->Calculate(EXTERNAL_FORCES_VECTOR, calculated_external_forces, r_model_part.GetProcessInfo());

        // Fext = m * VOLUME_ACCELERATION, the z-component is not part of a 2D element
        Vector expected_external_forces = ZeroVector(2);
        expected_external_forces(0) = 2.5 * 1.0;
        expected_external_forces(1) = 2.5 * -9.81;

        KRATOS_EXPECT_VECTOR_NEAR(expected_external_forces, calculated_external_forces, 1e-10);
    }

    // Tests the external forces of the NodalConcentratedElement3D1N
    KRATOS_TEST_CASE_IN_SUITE(NodalConcentratedElementExternalForces3D, KratosStructuralMechanicsFastSuite)
    {
        Model current_model;
        auto& r_model_part = current_model.CreateModelPart("ModelPart", 1);
        auto p_element = SetUpNodalConcentratedElement(r_model_part, "NodalConcentratedElement3D1N");

        Vector calculated_external_forces;
        p_element->Calculate(EXTERNAL_FORCES_VECTOR, calculated_external_forces, r_model_part.GetProcessInfo());

        // Fext = m * VOLUME_ACCELERATION
        Vector expected_external_forces = ZeroVector(3);
        expected_external_forces(0) = 2.5 * 1.0;
        expected_external_forces(1) = 2.5 * -9.81;
        expected_external_forces(2) = 2.5 * 2.0;

        KRATOS_EXPECT_VECTOR_NEAR(expected_external_forces, calculated_external_forces, 1e-10);
    }

    // Tests that the rhs of the NodalConcentratedElement3D1N equals Fext - Fint
    KRATOS_TEST_CASE_IN_SUITE(NodalConcentratedElementRightHandSideEqualsExternalMinusInternalForces, KratosStructuralMechanicsFastSuite)
    {
        Model current_model;
        auto& r_model_part = current_model.CreateModelPart("ModelPart", 1);
        auto p_element = SetUpNodalConcentratedElement(r_model_part, "NodalConcentratedElement3D1N");

        const auto& r_process_info = r_model_part.GetProcessInfo();

        Vector internal_forces;
        p_element->Calculate(INTERNAL_FORCES_VECTOR, internal_forces, r_process_info);

        Vector external_forces;
        p_element->Calculate(EXTERNAL_FORCES_VECTOR, external_forces, r_process_info);

        Vector calculated_rhs;
        p_element->CalculateRightHandSide(calculated_rhs, r_process_info);

        const Vector expected_rhs = external_forces - internal_forces;

        KRATOS_EXPECT_VECTOR_NEAR(expected_rhs, calculated_rhs, 1e-10);
    }

    // Tests that calculating an unsupported vector variable throws an error
    KRATOS_TEST_CASE_IN_SUITE(NodalConcentratedElementCalculateUnsupportedVectorVariableThrows, KratosStructuralMechanicsFastSuite)
    {
        Model current_model;
        auto& r_model_part = current_model.CreateModelPart("ModelPart", 1);
        auto p_element = SetUpNodalConcentratedElement(r_model_part, "NodalConcentratedElement3D1N");

        Vector output;
        KRATOS_EXPECT_EXCEPTION_IS_THROWN(
            p_element->Calculate(RESIDUAL_VECTOR, output, r_model_part.GetProcessInfo()),
            "Variable RESIDUAL_VECTOR not supported in element Element #1");
    }

    // Tests that the NodalConcentratedElement2D1N uses the constitutive law (and its initial state) when it is
    // defined in the properties, instead of the elemental NODAL_DISPLACEMENT_STIFFNESS
    KRATOS_TEST_CASE_IN_SUITE(NodalConcentratedElementWithConstitutiveLawUsesInitialState, KratosStructuralMechanicsFastSuite)
    {
        Model current_model;
        auto& r_model_part = current_model.CreateModelPart("ModelPart", 1);
        auto p_element = SetUpNodalConcentratedElement(r_model_part, "NodalConcentratedElement2D1N");
        p_element->GetProperties().SetValue(CONSTITUTIVE_LAW, Kratos::make_shared<LinearNodalSpringConstitutiveLaw>());
        p_element->GetProperties().SetValue(NODAL_DISPLACEMENT_STIFFNESS, array_1d<double, 3>{ 20.0, 30.0, 40.0 });

        const auto& r_process_info = r_model_part.GetProcessInfo();
        p_element->Initialize(r_process_info);

        // Impose an initial force, as e.g. ApplyFinalStressesOfPreviousStageToInitialState of the GeoMechanicsApplication does
        std::vector<ConstitutiveLaw::Pointer> constitutive_laws;
        p_element->CalculateOnIntegrationPoints(CONSTITUTIVE_LAW, constitutive_laws, r_process_info);
        ASSERT_EQ(constitutive_laws.size(), std::size_t{1});
        const Vector initial_force(array_1d<double, 3>{ 100.0, 200.0, 300.0 });
        constitutive_laws[0]->SetInitialState(Kratos::make_intrusive<InitialState>(ZeroVector(3), initial_force));

        // F = K * u + F_0, with K from the properties
        Vector calculated_internal_forces;
        p_element->Calculate(INTERNAL_FORCES_VECTOR, calculated_internal_forces, r_process_info);
        Vector expected_internal_forces = ZeroVector(2);
        expected_internal_forces(0) = 20.0 * 5.0 + 100.0;
        expected_internal_forces(1) = 30.0 * 6.0 + 200.0;
        KRATOS_EXPECT_VECTOR_NEAR(expected_internal_forces, calculated_internal_forces, 1e-10);

        std::vector<Vector> calculated_forces;
        p_element->CalculateOnIntegrationPoints(PK2_STRESS_VECTOR, calculated_forces, r_process_info);
        const Vector expected_forces(array_1d<double, 3>{ 20.0 * 5.0 + 100.0, 30.0 * 6.0 + 200.0, 40.0 * 7.0 + 300.0 });
        ASSERT_EQ(calculated_forces.size(), std::size_t{1});
        KRATOS_EXPECT_VECTOR_NEAR(expected_forces, calculated_forces[0], 1e-10);

        Matrix calculated_lhs;
        p_element->CalculateLeftHandSide(calculated_lhs, r_process_info);
        Matrix expected_lhs = ZeroMatrix(2, 2);
        expected_lhs(0, 0) = 20.0;
        expected_lhs(1, 1) = 30.0;
        KRATOS_EXPECT_MATRIX_NEAR(expected_lhs, calculated_lhs, 1e-10);
    }

    // Tests that the NodalConcentratedElement3D1N without a constitutive law in the properties uses a
    // LinearNodalSpringConstitutiveLaw with the elemental NODAL_DISPLACEMENT_STIFFNESS
    KRATOS_TEST_CASE_IN_SUITE(NodalConcentratedElementWithoutConstitutiveLawUsesLinearNodalSpringLaw, KratosStructuralMechanicsFastSuite)
    {
        Model current_model;
        auto& r_model_part = current_model.CreateModelPart("ModelPart", 1);
        auto p_element = SetUpNodalConcentratedElement(r_model_part, "NodalConcentratedElement3D1N");

        const auto& r_process_info = r_model_part.GetProcessInfo();
        p_element->Initialize(r_process_info);

        std::vector<ConstitutiveLaw::Pointer> constitutive_laws;
        p_element->CalculateOnIntegrationPoints(CONSTITUTIVE_LAW, constitutive_laws, r_process_info);
        ASSERT_EQ(constitutive_laws.size(), std::size_t{1});
        KRATOS_EXPECT_NE(dynamic_cast<LinearNodalSpringConstitutiveLaw*>(constitutive_laws[0].get()), nullptr);
        const Vector initial_force(array_1d<double, 3>{ 100.0, 200.0, 300.0 });
        constitutive_laws[0]->SetInitialState(Kratos::make_intrusive<InitialState>(ZeroVector(3), initial_force));

        // F = K * u + F_0, with K from the element
        Vector calculated_internal_forces;
        p_element->Calculate(INTERNAL_FORCES_VECTOR, calculated_internal_forces, r_process_info);
        const Vector expected_internal_forces(array_1d<double, 3>{ 2.0 * 5.0 + 100.0, 3.0 * 6.0 + 200.0, 4.0 * 7.0 + 300.0 });
        KRATOS_EXPECT_VECTOR_NEAR(expected_internal_forces, calculated_internal_forces, 1e-10);

        Matrix calculated_lhs;
        p_element->CalculateLeftHandSide(calculated_lhs, r_process_info);
        Matrix expected_lhs = ZeroMatrix(3, 3);
        expected_lhs(0, 0) = 2.0;
        expected_lhs(1, 1) = 3.0;
        expected_lhs(2, 2) = 4.0;
        KRATOS_EXPECT_MATRIX_NEAR(expected_lhs, calculated_lhs, 1e-10);
    }

    // Tests that a continuum law in the (shared) properties is ignored and the elemental stiffness is used, both for a
    // NodalConcentratedElement2D1N with a plane stress law (strain size 3 in 2D) and for a NodalConcentratedElement3D1N with
    // a 3D law (strain size 6)
    KRATOS_TEST_CASE_IN_SUITE(NodalConcentratedElementIgnoresContinuumLawInProperties, KratosStructuralMechanicsFastSuite)
    {
        const std::vector<std::pair<std::string, ConstitutiveLaw::Pointer>> cases{
            {"NodalConcentratedElement2D1N", Kratos::make_shared<LinearPlaneStress>()},
            {"NodalConcentratedElement3D1N", Kratos::make_shared<ElasticIsotropic3D>()}};

        for (const auto& [r_element_name, p_continuum_law] : cases) {
            Model current_model;
            auto& r_model_part = current_model.CreateModelPart("ModelPart", 1);
            auto p_element = SetUpNodalConcentratedElement(r_model_part, r_element_name);
            p_element->GetProperties().SetValue(CONSTITUTIVE_LAW, p_continuum_law);

            const auto& r_process_info = r_model_part.GetProcessInfo();
            p_element->Initialize(r_process_info);

            std::vector<ConstitutiveLaw::Pointer> constitutive_laws;
            p_element->CalculateOnIntegrationPoints(CONSTITUTIVE_LAW, constitutive_laws, r_process_info);
            ASSERT_EQ(constitutive_laws.size(), std::size_t{1});
            KRATOS_EXPECT_NE(dynamic_cast<LinearNodalSpringConstitutiveLaw*>(constitutive_laws[0].get()), nullptr);

            // F = K * u, with K from the element
            const array_1d<double, 3> all_expected_forces{ 2.0 * 5.0, 3.0 * 6.0, 4.0 * 7.0 };
            Vector expected_internal_forces(p_element->GetGeometry().WorkingSpaceDimension());
            for (std::size_t i = 0; i < expected_internal_forces.size(); ++i) {
                expected_internal_forces[i] = all_expected_forces[i];
            }
            Vector calculated_internal_forces;
            p_element->Calculate(INTERNAL_FORCES_VECTOR, calculated_internal_forces, r_process_info);
            KRATOS_EXPECT_VECTOR_NEAR(expected_internal_forces, calculated_internal_forces, 1e-10);
        }
    }

    // Tests that a nodal spring law in the properties cannot be evaluated before the element is initialized
    KRATOS_TEST_CASE_IN_SUITE(NodalConcentratedElementWithConstitutiveLawThrowsWhenNotInitialized, KratosStructuralMechanicsFastSuite)
    {
        Model current_model;
        auto& r_model_part = current_model.CreateModelPart("ModelPart", 1);
        auto p_element = SetUpNodalConcentratedElement(r_model_part, "NodalConcentratedElement3D1N");
        p_element->GetProperties().SetValue(CONSTITUTIVE_LAW, Kratos::make_shared<LinearNodalSpringConstitutiveLaw>());

        Vector output;
        KRATOS_EXPECT_EXCEPTION_IS_THROWN(
            p_element->Calculate(INTERNAL_FORCES_VECTOR, output, r_model_part.GetProcessInfo()),
            "is not initialized, call Initialize first");
    }

    // Tests that a law added to the properties after Initialize does not replace the law chosen in Initialize
    KRATOS_TEST_CASE_IN_SUITE(NodalConcentratedElementKeepsLawChosenInInitialize, KratosStructuralMechanicsFastSuite)
    {
        Model current_model;
        auto& r_model_part = current_model.CreateModelPart("ModelPart", 1);
        auto p_element = SetUpNodalConcentratedElement(r_model_part, "NodalConcentratedElement3D1N");

        const auto& r_process_info = r_model_part.GetProcessInfo();
        p_element->Initialize(r_process_info);
        p_element->GetProperties().SetValue(CONSTITUTIVE_LAW, Kratos::make_shared<LinearNodalSpringConstitutiveLaw>());

        // F = K * u, with K from the element (the properties have no NODAL_DISPLACEMENT_STIFFNESS)
        Vector calculated_internal_forces;
        p_element->Calculate(INTERNAL_FORCES_VECTOR, calculated_internal_forces, r_process_info);
        const Vector expected_internal_forces(array_1d<double, 3>{ 2.0 * 5.0, 3.0 * 6.0, 4.0 * 7.0 });
        KRATOS_EXPECT_VECTOR_NEAR(expected_internal_forces, calculated_internal_forces, 1e-10);
    }

    // Tests that a clone of an initialized NodalConcentratedElement3D1N keeps (a copy of) the law and its initial state
    KRATOS_TEST_CASE_IN_SUITE(NodalConcentratedElementCloneKeepsConstitutiveLaw, KratosStructuralMechanicsFastSuite)
    {
        Model current_model;
        auto& r_model_part = current_model.CreateModelPart("ModelPart", 1);
        auto p_element = SetUpNodalConcentratedElement(r_model_part, "NodalConcentratedElement3D1N");

        const auto& r_process_info = r_model_part.GetProcessInfo();
        p_element->Initialize(r_process_info);

        std::vector<ConstitutiveLaw::Pointer> constitutive_laws;
        p_element->CalculateOnIntegrationPoints(CONSTITUTIVE_LAW, constitutive_laws, r_process_info);
        ASSERT_EQ(constitutive_laws.size(), std::size_t{1});
        const Vector initial_force(array_1d<double, 3>{ 100.0, 200.0, 300.0 });
        constitutive_laws[0]->SetInitialState(Kratos::make_intrusive<InitialState>(ZeroVector(3), initial_force));

        auto p_clone = p_element->Clone(2, p_element->GetGeometry().Points());
        p_clone->SetValue(NODAL_DISPLACEMENT_STIFFNESS, array_1d<double, 3>{ 2.0, 3.0, 4.0 });

        std::vector<ConstitutiveLaw::Pointer> cloned_constitutive_laws;
        p_clone->CalculateOnIntegrationPoints(CONSTITUTIVE_LAW, cloned_constitutive_laws, r_process_info);
        ASSERT_EQ(cloned_constitutive_laws.size(), std::size_t{1});
        KRATOS_EXPECT_NE(cloned_constitutive_laws[0].get(), constitutive_laws[0].get());

        // F = K * u + F_0
        Vector calculated_internal_forces;
        p_clone->Calculate(INTERNAL_FORCES_VECTOR, calculated_internal_forces, r_process_info);
        const Vector expected_internal_forces(array_1d<double, 3>{ 2.0 * 5.0 + 100.0, 3.0 * 6.0 + 200.0, 4.0 * 7.0 + 300.0 });
        KRATOS_EXPECT_VECTOR_NEAR(expected_internal_forces, calculated_internal_forces, 1e-10);
    }

    // Tests that a NodalConcentratedElement without properties uses the elemental stiffness
    KRATOS_TEST_CASE_IN_SUITE(NodalConcentratedElementWithoutProperties, KratosStructuralMechanicsFastSuite)
    {
        Model current_model;
        auto& r_model_part = current_model.CreateModelPart("ModelPart", 1);
        r_model_part.AddNodalSolutionStepVariable(DISPLACEMENT);
        auto p_node = r_model_part.CreateNewNode(1, 0.0, 0.0, 0.0);
        p_node->FastGetSolutionStepValue(DISPLACEMENT) = array_1d<double, 3>{ 5.0, 6.0, 7.0 };

        auto p_element = Kratos::make_intrusive<NodalConcentratedElement>(1, Kratos::make_shared<Point3D<Node>>(p_node));
        p_element->SetValue(NODAL_DISPLACEMENT_STIFFNESS, array_1d<double, 3>{ 2.0, 3.0, 4.0 });

        const auto& r_process_info = r_model_part.GetProcessInfo();
        p_element->Initialize(r_process_info);

        Vector calculated_internal_forces;
        p_element->Calculate(INTERNAL_FORCES_VECTOR, calculated_internal_forces, r_process_info);
        const Vector expected_internal_forces(array_1d<double, 3>{ 2.0 * 5.0, 3.0 * 6.0, 4.0 * 7.0 });
        KRATOS_EXPECT_VECTOR_NEAR(expected_internal_forces, calculated_internal_forces, 1e-10);
    }
}
