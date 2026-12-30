// KRATOS ___                _   _ _         _   _             __                       _
//       / __\___  _ __  ___| |_(_) |_ _   _| |_(_)_   _____  / /  __ ___      _____   /_\  _ __  _ __
//      / /  / _ \| '_ \/ __| __| | __| | | | __| \ \ / / _ \/ /  / _` \ \ /\ / / __| //_\\| '_  |
//     / /__| (_) | | | \__ \ |_| | |_| |_| | |_\ V /  __/ / /__| (_| |\ V  V /\__ \/  _  \| |_) |
//     \____/\___/|_| |_|___/\__,_|_|\__|\__,_|\__|\_/ \___| \____/\__,_| \_/\_/ |___/\_/ \_/_| .__/
//                                                                                         |_|   |_|
//  License:         BSD License
//                   license: Kratos/license.txt
//

#include "containers/model.h"
#include "constitutive_laws_application_variables.h"
#include "constitutive_laws_fast_suite.h"
#include "structural_mechanics_application_variables.h"

namespace Kratos::Testing
{
KRATOS_TEST_CASE_IN_SUITE(TotalLagrangianMixedVolumetricJ2Clone, KratosConstitutiveLawsWithStructuralElementsSuite)
{
    Model model;
    auto& r_model_part = model.CreateModelPart("MixedElement");
    r_model_part.AddNodalSolutionStepVariable(DISPLACEMENT);
    r_model_part.AddNodalSolutionStepVariable(VOLUMETRIC_STRAIN);

    auto p_properties = r_model_part.CreateNewProperties(1);
    p_properties->SetValue(YOUNG_MODULUS, 1000.0);
    p_properties->SetValue(POISSON_RATIO, 0.25);
    p_properties->SetValue(YIELD_STRESS, 0.2);
    p_properties->SetValue(ISOTROPIC_HARDENING_MODULUS, 10.0);
    p_properties->SetValue(EXPONENTIAL_SATURATION_YIELD_STRESS, 0.2);
    p_properties->SetValue(HARDENING_EXPONENT, 0.0);
    p_properties->SetValue(CONSTITUTIVE_LAW,
        KratosComponents<ConstitutiveLaw>::Get("SmallStrainJ2Plasticity3DLaw").Clone());

    r_model_part.CreateNewNode(1, 0.0, 0.0, 0.0);
    r_model_part.CreateNewNode(2, 1.0, 0.0, 0.0);
    r_model_part.CreateNewNode(3, 0.0, 1.0, 0.0);
    r_model_part.CreateNewNode(4, 0.0, 0.0, 1.0);
    for (auto& r_node : r_model_part.Nodes()) {
        r_node.AddDof(DISPLACEMENT_X);
        r_node.AddDof(DISPLACEMENT_Y);
        r_node.AddDof(DISPLACEMENT_Z);
        r_node.AddDof(VOLUMETRIC_STRAIN);
    }

    const std::vector<ModelPart::IndexType> node_ids{1, 2, 3, 4};
    const auto p_source = r_model_part.CreateNewElement(
        "TotalLagrangianMixedVolumetricStrainElement3D4N", 1, node_ids, p_properties);
    auto& r_info = r_model_part.GetProcessInfo();
    r_info[DELTA_TIME] = 1.0;
    p_source->Initialize(r_info);
    KRATOS_EXPECT_EQ(p_source->Check(r_info), 0);

    const auto read_history = [&r_info](Element& rElement) {
        std::vector<double> history;
        rElement.CalculateOnIntegrationPoints(ACCUMULATED_PLASTIC_STRAIN, history, r_info);
        return history;
    };
    const auto advance = [&r_info](Element& rElement) {
        rElement.InitializeSolutionStep(r_info);
        rElement.FinalizeSolutionStep(r_info);
    };

    // Small shear beyond yield. The J2 law uses its small-deformation response.
    r_model_part.GetNode(2).FastGetSolutionStepValue(DISPLACEMENT_Y) = 0.002;
    advance(*p_source);
    const auto source_history = read_history(*p_source);
    ASSERT_EQ(source_history.size(), 4);
    for (const double value : source_history) {
        KRATOS_EXPECT_GT(value, 0.0);
    }

    Matrix source_lhs;
    p_source->CalculateLeftHandSide(source_lhs, r_info);
    const auto p_copy = p_source->Clone(2, p_source->GetGeometry().Points());
    const auto copied_history = read_history(*p_copy);
    ASSERT_EQ(copied_history.size(), source_history.size());
    for (std::size_t i = 0; i < source_history.size(); ++i) {
        ASSERT_NEAR(copied_history[i], source_history[i], 1.0e-12);
    }
    Matrix copy_lhs;
    p_copy->CalculateLeftHandSide(copy_lhs, r_info);
    KRATOS_EXPECT_MATRIX_NEAR(copy_lhs, source_lhs, 1.0e-12);

    r_model_part.GetNode(2).FastGetSolutionStepValue(DISPLACEMENT_Y) = 0.004;
    advance(*p_copy); // The two elements share nodal input, but only the copy commits a new state.
    const auto advanced_history = read_history(*p_copy);
    ASSERT_EQ(advanced_history.size(), source_history.size());
    for (std::size_t i = 0; i < source_history.size(); ++i) {
        KRATOS_EXPECT_GT(advanced_history[i], source_history[i]);
    }
    const auto unchanged_history = read_history(*p_source);
    KRATOS_EXPECT_VECTOR_NEAR(unchanged_history, source_history, 1.0e-12);
}
} // namespace Kratos::Testing
