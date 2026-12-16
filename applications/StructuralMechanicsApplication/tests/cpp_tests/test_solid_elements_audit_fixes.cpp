// KRATOS  ___|  |                   |                   |
//       \___ \  __|  __| |   |  __| __| |   |  __| _` | |
//             | |   |    |   | (    |   |   | |   (   | |
//       _____/ \__|_|   \__,_|\___|\__|\__,_|_|  \__,_|_| MECHANICS
//
//  License:         BSD License
//                   license: StructuralMechanicsApplication/license.txt
//
//  Main authors:    Kratos Team
//

// System includes
#include <cmath>

// Project includes
#include "containers/model.h"
#include "includes/serializer.h"
#include "structural_mechanics_fast_suite.h"
#include "structural_mechanics_application_variables.h"
#include "custom_elements/solid_elements/total_lagrangian.h"
#include "custom_elements/solid_elements/small_displacement_bbar.h"
#include "custom_elements/solid_elements/total_lagrangian_q1p0_mixed_element.h"
#include "custom_elements/solid_elements/small_displacement_mixed_volumetric_strain_element.h"
#include "custom_elements/solid_elements/small_displacement_mixed_volumetric_strain_oss_element.h"
#include "custom_elements/solid_elements/total_lagrangian_mixed_volumetric_strain_element.h"
#include "custom_elements/solid_elements/axisym_total_lagrangian.h"
#include "custom_elements/solid_elements/solid_shell_element_sprism_3D6N.h"

namespace Kratos::Testing
{

KRATOS_TEST_CASE_IN_SUITE(AxisymTotalLagrangian_CalculateB_OffDiagonalCoupling, KratosStructuralMechanicsFastSuite)
{
    Model current_model;
    auto& r_model_part = current_model.CreateModelPart("ModelPart", 1);
    r_model_part.GetProcessInfo().SetValue(DOMAIN_SIZE, 2);
    r_model_part.AddNodalSolutionStepVariable(DISPLACEMENT);

    auto p_prop = r_model_part.CreateNewProperties(0);
    p_prop->SetValue(YOUNG_MODULUS, 1.0e6);
    p_prop->SetValue(POISSON_RATIO, 0.0);
    const auto& r_cl = KratosComponents<ConstitutiveLaw>::Get("LinearElasticAxisym2DLaw");
    p_prop->SetValue(CONSTITUTIVE_LAW, r_cl.Clone());

    auto p_n1 = r_model_part.CreateNewNode(1, 1.0, 0.0, 0.0);
    auto p_n2 = r_model_part.CreateNewNode(2, 2.0, 0.0, 0.0);
    auto p_n3 = r_model_part.CreateNewNode(3, 1.0, 1.0, 0.0);
    for (auto& r_node : r_model_part.Nodes()) {
        r_node.AddDof(DISPLACEMENT_X);
        r_node.AddDof(DISPLACEMENT_Y);
    }

    auto p_elem = r_model_part.CreateNewElement("AxisymTotalLagrangianElement2D3N", 1, {1, 2, 3}, p_prop);
    const auto& r_pi = r_model_part.GetProcessInfo();
    p_elem->Initialize(r_pi);

    // Pure shear-like radial gradient u_r = 0.2 * Z, u_z = 0 -> F(0,1) = 0.2, E_zz = 0.02
    // Verify strain energy gradient: d(Psi)/d(u_r3) = -RHS[4] via finite difference of STRAIN_ENERGY
    for (auto& r_node : r_model_part.Nodes()) {
        r_node.FastGetSolutionStepValue(DISPLACEMENT_X) = 0.2 * r_node.Y0();
        r_node.FastGetSolutionStepValue(DISPLACEMENT_Y) = 0.0;
        r_node.Coordinates() = r_node.GetInitialPosition() + r_node.FastGetSolutionStepValue(DISPLACEMENT);
    }

    Vector rhs;
    p_elem->CalculateRightHandSide(rhs, r_pi);

    std::vector<double> energy_0;
    p_elem->CalculateOnIntegrationPoints(STRAIN_ENERGY, energy_0, r_pi);
    // Element area = 0.5, 1 GP at centroid (r = 4/3 + 0.2/3 = 1.4), weight = 2*pi*r*area
    const double weight = 2.0 * Globals::Pi * 1.4 * 0.5;
    const double eps = 1e-7;
    p_n3->FastGetSolutionStepValue(DISPLACEMENT_X) += eps;
    p_n3->Coordinates() = p_n3->GetInitialPosition() + p_n3->FastGetSolutionStepValue(DISPLACEMENT);
    std::vector<double> energy_pert;
    p_elem->CalculateOnIntegrationPoints(STRAIN_ENERGY, energy_pert, r_pi);

    const double fd_dPsi_du_r3 = weight * (energy_pert[0] - energy_0[0]) / eps;
    KRATOS_EXPECT_NEAR(-rhs[4], fd_dPsi_du_r3, 1.0);
}

KRATOS_TEST_CASE_IN_SUITE(SmallDisplacementBbar2D_VonMisesEquibiaxial, KratosStructuralMechanicsFastSuite)
{
    Model current_model;
    auto& r_model_part = current_model.CreateModelPart("ModelPart", 1);
    r_model_part.GetProcessInfo().SetValue(DOMAIN_SIZE, 2);
    r_model_part.AddNodalSolutionStepVariable(DISPLACEMENT);

    auto p_prop = r_model_part.CreateNewProperties(0);
    p_prop->SetValue(YOUNG_MODULUS, 1.0e6);
    p_prop->SetValue(POISSON_RATIO, 0.25);
    p_prop->SetValue(THICKNESS, 1.0);
    const auto& r_cl = KratosComponents<ConstitutiveLaw>::Get("LinearElasticAxisym2DLaw");
    p_prop->SetValue(CONSTITUTIVE_LAW, r_cl.Clone());

    r_model_part.CreateNewNode(1, 0.0, 0.0, 0.0);
    r_model_part.CreateNewNode(2, 1.0, 0.0, 0.0);
    r_model_part.CreateNewNode(3, 1.0, 1.0, 0.0);
    r_model_part.CreateNewNode(4, 0.0, 1.0, 0.0);
    for (auto& r_node : r_model_part.Nodes()) {
        r_node.AddDof(DISPLACEMENT_X);
        r_node.AddDof(DISPLACEMENT_Y);
    }

    auto p_elem = r_model_part.CreateNewElement("SmallDisplacementBbarElement2D4N", 1, {1, 2, 3, 4}, p_prop);
    const auto& r_pi = r_model_part.GetProcessInfo();
    p_elem->Initialize(r_pi);

    // Equibiaxial strain: eps_xx = eps_yy = 1e-3 => sigma_xx = sigma_yy != 0
    const double eps = 1e-3;
    for (auto& r_node : r_model_part.Nodes()) {
        r_node.FastGetSolutionStepValue(DISPLACEMENT_X) = eps * r_node.X0();
        r_node.FastGetSolutionStepValue(DISPLACEMENT_Y) = eps * r_node.Y0();
    }

    std::vector<Vector> stresses;
    std::vector<double> vm_stresses;
    p_elem->CalculateOnIntegrationPoints(CAUCHY_STRESS_VECTOR, stresses, r_pi);
    p_elem->CalculateOnIntegrationPoints(VON_MISES_STRESS, vm_stresses, r_pi);

    KRATOS_EXPECT_EQ(vm_stresses.size(), 4);
    for (std::size_t gp = 0; gp < vm_stresses.size(); ++gp) {
        const double sxx = stresses[gp][0];
        const double syy = stresses[gp][1];
        const double sxy = stresses[gp][3];
        const double expected_vm = std::sqrt(sxx * sxx - sxx * syy + syy * syy + 3.0 * sxy * sxy);
        KRATOS_EXPECT_GT(expected_vm, 1.0);
        KRATOS_EXPECT_NEAR(vm_stresses[gp], expected_vm, 1e-6);
    }

    // Should short-circuit cleanly when constitutive law does not require finalize
    p_elem->FinalizeSolutionStep(r_pi);
}

KRATOS_TEST_CASE_IN_SUITE(SolidElements_InfoStrings, KratosStructuralMechanicsFastSuite)
{
    Model current_model;
    auto& r_model_part = current_model.CreateModelPart("ModelPart", 1);
    auto p_prop = r_model_part.CreateNewProperties(0);

    r_model_part.CreateNewNode(1, 0.0, 0.0, 0.0);
    r_model_part.CreateNewNode(2, 1.0, 0.0, 0.0);
    r_model_part.CreateNewNode(3, 1.0, 1.0, 0.0);
    r_model_part.CreateNewNode(4, 0.0, 1.0, 0.0);

    auto p_tl = r_model_part.CreateNewElement("TotalLagrangianElement2D4N", 1, {1, 2, 3, 4}, p_prop);
    auto p_sd_mvse = r_model_part.CreateNewElement("SmallDisplacementMixedVolumetricStrainElement2D4N", 2, {1, 2, 3, 4}, p_prop);
    auto p_tl_mvse = r_model_part.CreateNewElement("TotalLagrangianMixedVolumetricStrainElement2D3N", 3, {1, 2, 3}, p_prop);

    KRATOS_EXPECT_NE(p_tl->Info().find("Total Lagrangian Solid Element #1"), std::string::npos);
    KRATOS_EXPECT_NE(p_sd_mvse->Info().find("Small Displacement Mixed Volumetric Strain Element #2"), std::string::npos);
    KRATOS_EXPECT_NE(p_tl_mvse->Info().find("Total Lagrangian Mixed Volumetric Strain Element #3"), std::string::npos);
}

KRATOS_TEST_CASE_IN_SUITE(TotalLagrangianQ1P0Mixed_2DAndAxisym, KratosStructuralMechanicsFastSuite)
{
    for (const std::string cl_name : {"LinearElasticPlaneStrain2DLaw", "LinearElasticAxisym2DLaw"}) {
        Model current_model;
        auto& r_model_part = current_model.CreateModelPart("ModelPart", 1);
        r_model_part.GetProcessInfo().SetValue(DOMAIN_SIZE, 2);
        r_model_part.AddNodalSolutionStepVariable(DISPLACEMENT);

        auto p_prop = r_model_part.CreateNewProperties(0);
        p_prop->SetValue(YOUNG_MODULUS, 1.0e6);
        p_prop->SetValue(POISSON_RATIO, 0.45);
        p_prop->SetValue(THICKNESS, 1.0);
        const auto& r_cl = KratosComponents<ConstitutiveLaw>::Get(cl_name);
        p_prop->SetValue(CONSTITUTIVE_LAW, r_cl.Clone());

        r_model_part.CreateNewNode(1, 1.0, 0.0, 0.0);
        r_model_part.CreateNewNode(2, 2.0, 0.0, 0.0);
        r_model_part.CreateNewNode(3, 2.0, 1.0, 0.0);
        r_model_part.CreateNewNode(4, 1.0, 1.0, 0.0);
        for (auto& r_node : r_model_part.Nodes()) {
            r_node.AddDof(DISPLACEMENT_X);
            r_node.AddDof(DISPLACEMENT_Y);
        }

        auto p_elem = r_model_part.CreateNewElement("TotalLagrangianQ1P0MixedElement2D4N", 1, {1, 2, 3, 4}, p_prop);
        const auto& r_pi = r_model_part.GetProcessInfo();
        p_elem->Initialize(r_pi);

        for (auto& r_node : r_model_part.Nodes()) {
            r_node.FastGetSolutionStepValue(DISPLACEMENT_X) = 1e-3 * r_node.X0();
            r_node.FastGetSolutionStepValue(DISPLACEMENT_Y) = 0.5e-3 * r_node.Y0();
            r_node.Coordinates() = r_node.GetInitialPosition() + r_node.FastGetSolutionStepValue(DISPLACEMENT);
        }

        if (cl_name == "LinearElasticPlaneStrain2DLaw") {
            Matrix lhs;
            Vector rhs;
            p_elem->CalculateLocalSystem(lhs, rhs, r_pi);
            for (std::size_t i = 0; i < lhs.size1(); ++i) {
                KRATOS_EXPECT_TRUE(std::isfinite(rhs[i]));
                for (std::size_t j = 0; j < lhs.size2(); ++j) {
                    KRATOS_EXPECT_TRUE(std::isfinite(lhs(i, j)));
                }
            }
        } else {
            Vector rhs;
            p_elem->CalculateRightHandSide(rhs, r_pi);
            for (std::size_t i = 0; i < rhs.size(); ++i) {
                KRATOS_EXPECT_TRUE(std::isfinite(rhs[i]));
            }
        }
        p_elem->FinalizeNonLinearIteration(r_pi);
        KRATOS_EXPECT_TRUE(std::isfinite(p_elem->GetValue(PRESSURE)));
        KRATOS_EXPECT_GT(std::abs(p_elem->GetValue(PRESSURE)), 0.0);
    }
}

KRATOS_TEST_CASE_IN_SUITE(MVSE_And_OSS_SubscaleOutputsAndCopy, KratosStructuralMechanicsFastSuite)
{
    for (const char* const elem_name : {
            "SmallDisplacementMixedVolumetricStrainElement2D4N",
            "SmallDisplacementMixedVolumetricStrainOssElement2D4N"}) {
        Model current_model;
        auto& r_model_part = current_model.CreateModelPart("ModelPart", 1);
        r_model_part.GetProcessInfo().SetValue(DOMAIN_SIZE, 2);
        r_model_part.AddNodalSolutionStepVariable(DISPLACEMENT);
        r_model_part.AddNodalSolutionStepVariable(DISPLACEMENT_PROJECTION);
        r_model_part.AddNodalSolutionStepVariable(VOLUMETRIC_STRAIN);
        r_model_part.AddNodalSolutionStepVariable(VOLUMETRIC_STRAIN_PROJECTION);

        auto p_prop = r_model_part.CreateNewProperties(0);
        p_prop->SetValue(YOUNG_MODULUS, 1.0e6);
        p_prop->SetValue(POISSON_RATIO, 0.3);
        p_prop->SetValue(THICKNESS, 1.0);
        const auto& r_cl = KratosComponents<ConstitutiveLaw>::Get("LinearElasticPlaneStrain2DLaw");
        p_prop->SetValue(CONSTITUTIVE_LAW, r_cl.Clone());

        r_model_part.CreateNewNode(1, 0.0, 0.0, 0.0);
        r_model_part.CreateNewNode(2, 1.0, 0.0, 0.0);
        r_model_part.CreateNewNode(3, 1.0, 1.0, 0.0);
        r_model_part.CreateNewNode(4, 0.0, 1.0, 0.0);
        for (auto& r_node : r_model_part.Nodes()) {
            r_node.AddDof(DISPLACEMENT_X);
            r_node.AddDof(DISPLACEMENT_Y);
            r_node.AddDof(VOLUMETRIC_STRAIN);
            r_node.FastGetSolutionStepValue(DISPLACEMENT_X) = 1e-3 * r_node.X0();
            r_node.FastGetSolutionStepValue(VOLUMETRIC_STRAIN) = 1e-3 * (r_node.X0() + r_node.Y0());
        }

        auto p_elem = r_model_part.CreateNewElement(elem_name, 1, {1, 2, 3, 4}, p_prop);
        const auto& r_pi = r_model_part.GetProcessInfo();
        p_elem->Initialize(r_pi);

        // Pass empty output containers to verify resize does not skip computation (item 5.5)
        std::vector<double> vol_subscale;
        p_elem->CalculateOnIntegrationPoints(VOLUMETRIC_STRAIN_SUBSCALE, vol_subscale, r_pi);
        KRATOS_EXPECT_EQ(vol_subscale.size(), 4);
        for (double v : vol_subscale) {
            KRATOS_EXPECT_TRUE(std::isfinite(v));
        }

        std::vector<array_1d<double, 3>> disp_subscale;
        p_elem->CalculateOnIntegrationPoints(DISPLACEMENT_SUBSCALE, disp_subscale, r_pi);
        KRATOS_EXPECT_EQ(disp_subscale.size(), 4);
        // Non-zero grad(VOLUMETRIC_STRAIN) in static mode must produce non-zero DISPLACEMENT_SUBSCALE (item 5.7)
        KRATOS_EXPECT_GT(norm_2(disp_subscale[0]), 0.0);
    }

    // Verify MVSE serialization round-trip (item 5.8) and copy constructor (item 5.9)
    Model current_model;
    auto& r_model_part = current_model.CreateModelPart("ModelPart", 1);
    r_model_part.GetProcessInfo().SetValue(DOMAIN_SIZE, 2);
    r_model_part.AddNodalSolutionStepVariable(DISPLACEMENT);
    r_model_part.AddNodalSolutionStepVariable(VOLUMETRIC_STRAIN);

    auto p_prop = r_model_part.CreateNewProperties(0);
    p_prop->SetValue(YOUNG_MODULUS, 1.0e6);
    p_prop->SetValue(POISSON_RATIO, 0.3);
    const auto& r_cl = KratosComponents<ConstitutiveLaw>::Get("LinearElasticPlaneStrain2DLaw");
    p_prop->SetValue(CONSTITUTIVE_LAW, r_cl.Clone());

    r_model_part.CreateNewNode(1, 0.0, 0.0, 0.0);
    r_model_part.CreateNewNode(2, 1.0, 0.0, 0.0);
    r_model_part.CreateNewNode(3, 1.0, 1.0, 0.0);
    r_model_part.CreateNewNode(4, 0.0, 1.0, 0.0);

    auto p_elem = r_model_part.CreateNewElement("SmallDisplacementMixedVolumetricStrainElement2D4N", 1, {1, 2, 3, 4}, p_prop);
    p_elem->Initialize(r_model_part.GetProcessInfo());

    const auto& r_mvse = dynamic_cast<const SmallDisplacementMixedVolumetricStrainElement&>(*p_elem);
    SmallDisplacementMixedVolumetricStrainElement copied(r_mvse);
    std::vector<array_1d<double, 3>> disp_subscale_copy;
    copied.CalculateOnIntegrationPoints(DISPLACEMENT_SUBSCALE, disp_subscale_copy, r_model_part.GetProcessInfo());
    KRATOS_EXPECT_EQ(disp_subscale_copy.size(), 4);

    StreamSerializer serializer;
    serializer.save("elem", p_elem);
    Element::Pointer p_loaded;
    serializer.load("elem", p_loaded);
    KRATOS_EXPECT_EQ(p_loaded->GetIntegrationMethod(), p_elem->GetIntegrationMethod());
}

KRATOS_TEST_CASE_IN_SUITE(Sprism3D6N_CloneAssignAndRestartSerialization, KratosStructuralMechanicsFastSuite)
{
    Model current_model;
    auto& r_model_part = current_model.CreateModelPart("ModelPart", 1);
    r_model_part.GetProcessInfo().SetValue(DOMAIN_SIZE, 3);
    r_model_part.GetProcessInfo().SetValue(IS_RESTARTED, false);
    r_model_part.AddNodalSolutionStepVariable(DISPLACEMENT);

    auto p_prop = r_model_part.CreateNewProperties(0);
    p_prop->SetValue(YOUNG_MODULUS, 1.0e6);
    p_prop->SetValue(POISSON_RATIO, 0.3);
    p_prop->SetValue(INTEGRATION_ORDER, 2);
    p_prop->SetValue(CONSIDER_IMPLICIT_EAS_SPRISM_ELEMENT, false);
    p_prop->SetValue(CONSIDER_TOTAL_LAGRANGIAN_SPRISM_ELEMENT, false);
    const auto& r_cl = KratosComponents<ConstitutiveLaw>::Get("LinearElastic3DLaw");
    p_prop->SetValue(CONSTITUTIVE_LAW, r_cl.Clone());

    auto p_n1 = r_model_part.CreateNewNode(1, 0.0, 0.0, 0.0);
    auto p_n2 = r_model_part.CreateNewNode(2, 1.0, 0.0, 0.0);
    auto p_n3 = r_model_part.CreateNewNode(3, 0.0, 1.0, 0.0);
    auto p_n4 = r_model_part.CreateNewNode(4, 0.0, 0.0, 0.1);
    auto p_n5 = r_model_part.CreateNewNode(5, 1.0, 0.0, 0.1);
    auto p_n6 = r_model_part.CreateNewNode(6, 0.0, 1.0, 0.1);

    auto p_elem = r_model_part.CreateNewElement("SolidShellElementSprism3D6N", 1, {1, 2, 3, 4, 5, 6}, p_prop);
    p_elem->Initialize(r_model_part.GetProcessInfo());
    const auto expected_method = p_elem->GetIntegrationMethod();
    KRATOS_EXPECT_EQ(static_cast<int>(expected_method), 2);

    // Clone must preserve integration order (item 5.11)
    auto p_cloned = p_elem->Clone(2, p_elem->GetGeometry().Points());
    KRATOS_EXPECT_EQ(p_cloned->GetIntegrationMethod(), expected_method);

    // operator= onto freshly constructed element must not crash and must preserve integration order (item 5.12)
    const auto& r_sprism = dynamic_cast<const SolidShellElementSprism3D6N&>(*p_elem);
    SolidShellElementSprism3D6N assigned(3, p_elem->pGetGeometry(), p_prop);
    assigned = r_sprism;
    KRATOS_EXPECT_EQ(assigned.GetIntegrationMethod(), expected_method);

    // Serialization + restart Initialize must preserve integration order (item 5.4)
    StreamSerializer serializer;
    serializer.save("sprism", p_elem);
    Element::Pointer p_restarted;
    serializer.load("sprism", p_restarted);
    r_model_part.GetProcessInfo().SetValue(IS_RESTARTED, true);
    p_restarted->Initialize(r_model_part.GetProcessInfo());
    KRATOS_EXPECT_EQ(p_restarted->GetIntegrationMethod(), expected_method);
}

} // namespace Kratos::Testing
