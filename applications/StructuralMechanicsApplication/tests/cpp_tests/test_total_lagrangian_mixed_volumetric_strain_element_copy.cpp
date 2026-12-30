// KRATOS  ___|  |                   |                   |
//       \___ \  __|  __|  |   |  __| |   |  __|  __|  |
//             | |   |   | |   | |    |   | |   |  | |
//       _____/ \__|_|  _|\__,_|\___|\__,_|_|  _| _|_| MECHANICS
//
//  License:         BSD License
//                   license: StructuralMechanicsApplication/license.txt
//

#include <type_traits>
#include <vector>

#include "containers/model.h"
#include "geometries/tetrahedra_3d_4.h"
#include "geometries/triangle_2d_3.h"
#include "structural_mechanics_fast_suite.h"

#include "custom_elements/solid_elements/total_lagrangian_mixed_volumetric_strain_element.h"

namespace Kratos::Testing
{
namespace
{
class MixedVolumetricCopyTestLaw : public ConstitutiveLaw
{
public:
    ConstitutiveLaw::Pointer Clone() const override
    {
        return Kratos::make_shared<MixedVolumetricCopyTestLaw>(*this);
    }

    void InitializeMaterial(
        const Properties&,
        const GeometryType&,
        const Vector& rShapeFunctionsValues) override
    {
        mHistory = weighted_shape_sum(rShapeFunctionsValues);
    }

    bool Has(const Variable<double>& rVariable) override
    {
        return rVariable == PRESSURE;
    }

    double& GetValue(const Variable<double>&, double& rValue) override
    {
        rValue = mHistory;
        return rValue;
    }

    bool RequiresInitializeMaterialResponse() override
    {
        return false;
    }

    void FinalizeMaterialResponseCauchy(Parameters& rValues) override
    {
        // Each simplex node's shape function exceeds 0.5 at exactly one Gauss point.
        const auto& r_process_info = rValues.GetProcessInfo();
        const int node_index = r_process_info[STEP];
        if (rValues.GetShapeFunctionsValues()[node_index] > 0.5) {
            mHistory += r_process_info[DELTA_TIME];
        }
    }

    void CalculateMaterialResponsePK2(Parameters& rValues) override
    {
        // Positive, Gauss-point-dependent tangent, independent of the stored pressure.
        const double stiffness = rValues.GetMaterialProperties()[YOUNG_MODULUS]
            * weighted_shape_sum(rValues.GetShapeFunctionsValues());
        auto& r_tangent = rValues.GetConstitutiveMatrix();
        r_tangent.clear();
        for (std::size_t i = 0; i < r_tangent.size1(); ++i) {
            r_tangent(i, i) = stiffness;
        }
        noalias(rValues.GetStressVector()) = prod(r_tangent, rValues.GetStrainVector());
    }

private:
    static double weighted_shape_sum(const Vector& rShapeFunctionsValues)
    {
        double result = 0.0;
        for (std::size_t i = 0; i < rShapeFunctionsValues.size(); ++i) {
            result += (i + 1) * rShapeFunctionsValues[i];
        }
        return result;
    }

    double mHistory = 0.0;
};

class ThrowingMixedVolumetricCopyTestLaw : public MixedVolumetricCopyTestLaw
{
public:
    explicit ThrowingMixedVolumetricCopyTestLaw(Kratos::shared_ptr<std::size_t> pClonesUntilThrow)
        : mpClonesUntilThrow(pClonesUntilThrow)
    {
    }

    ConstitutiveLaw::Pointer Clone() const override
    {
        if (*mpClonesUntilThrow > 0) {
            --*mpClonesUntilThrow;
            KRATOS_ERROR_IF(*mpClonesUntilThrow == 0) << "Test material Clone failure.";
        }
        return Kratos::make_shared<ThrowingMixedVolumetricCopyTestLaw>(*this);
    }

private:
    Kratos::shared_ptr<std::size_t> mpClonesUntilThrow;
};

template<std::size_t TDim>
struct MixedVolumetricCopyTestData
{
    using ElementType = TotalLagrangianMixedVolumetricStrainElement<TDim>;
    using GeometryType = std::conditional_t<TDim == 2, Triangle2D3<Node>, Tetrahedra3D4<Node>>;

    MixedVolumetricCopyTestData()
    {
        mrModelPart.AddNodalSolutionStepVariable(DISPLACEMENT);
        mrModelPart.AddNodalSolutionStepVariable(VOLUMETRIC_STRAIN);
    }

    Element::GeometryType::Pointer make_geometry(ModelPart::IndexType FirstNodeId)
    {
        Element::NodesArrayType nodes;
        nodes.push_back(mrModelPart.CreateNewNode(FirstNodeId, 0.0, 0.0, 0.0));
        nodes.push_back(mrModelPart.CreateNewNode(FirstNodeId + 1, 1.0, 0.0, 0.0));
        nodes.push_back(mrModelPart.CreateNewNode(FirstNodeId + 2, 0.0, 1.0, 0.0));
        if constexpr (TDim == 3) {
            nodes.push_back(mrModelPart.CreateNewNode(FirstNodeId + 3, 0.0, 0.0, 1.0));
        }
        return Kratos::make_shared<GeometryType>(nodes);
    }

    Properties::Pointer make_properties(ModelPart::IndexType Id, double YoungModulus)
    {
        auto p_properties = mrModelPart.CreateNewProperties(Id);
        p_properties->SetValue(CONSTITUTIVE_LAW, Kratos::make_shared<MixedVolumetricCopyTestLaw>());
        p_properties->SetValue(YOUNG_MODULUS, YoungModulus);
        return p_properties;
    }

    typename ElementType::Pointer make_source(ConstitutiveLaw::Pointer pLaw = {})
    {
        auto p_source = Kratos::make_intrusive<ElementType>(1, make_geometry(1), make_properties(1, 10.0));
        if (pLaw) {
            p_source->GetProperties().SetValue(CONSTITUTIVE_LAW, pLaw);
        }
        p_source->Set(ACTIVE);
        p_source->SetValue(TEMPERATURE, 20.0);
        p_source->Initialize(mrProcessInfo);
        advance(*p_source, 3.0);
        lhs(*p_source); // Record the low shear modulus before copying.
        p_source->GetProperties()[YOUNG_MODULUS] = 100.0;
        return p_source;
    }

    void advance(Element& rElement, double Increment, int DominantNodeIndex = 0)
    {
        // The test law uses STEP to select the Gauss point to advance.
        mrProcessInfo[STEP] = DominantNodeIndex;
        mrProcessInfo[DELTA_TIME] = Increment;
        rElement.InitializeSolutionStep(mrProcessInfo);
        rElement.FinalizeSolutionStep(mrProcessInfo);
    }

    std::vector<double> history(Element& rElement) const
    {
        std::vector<double> values;
        rElement.CalculateOnIntegrationPoints(PRESSURE, values, mrProcessInfo);
        return values;
    }

    Matrix lhs(Element& rElement) const
    {
        Matrix result;
        rElement.CalculateLeftHandSide(result, mrProcessInfo);
        return result;
    }

    void expect_same_lhs(Element& rSource, Element& rCopy) const
    {
        const auto source_lhs = lhs(rSource);
        const auto copy_lhs = lhs(rCopy);
        KRATOS_EXPECT_MATRIX_NEAR(copy_lhs, source_lhs, 1.0e-12);
    }

    void expect_independent_history(Element& rSource, Element& rCopy)
    {
        SCOPED_TRACE(TDim);
        constexpr double tolerance = 1.0e-12;
        auto expected_source = history(rSource);
        ASSERT_EQ(expected_source.size(), TDim + 1);
        auto expected_copy = expected_source;
        KRATOS_EXPECT_VECTOR_NEAR(history(rCopy), expected_copy, tolerance);

        const auto& r_shape_values = rSource.GetGeometry().ShapeFunctionsValues(rSource.GetIntegrationMethod());
        ASSERT_EQ(r_shape_values.size1(), expected_source.size());
        for (std::size_t point_index = 0; point_index < expected_source.size(); ++point_index) {
            SCOPED_TRACE(point_index);
            std::size_t node_index = 0;
            while (node_index < r_shape_values.size2() && r_shape_values(point_index, node_index) <= 0.5) {
                ++node_index;
            }
            ASSERT_LT(node_index, r_shape_values.size2());

            advance(rCopy, 5.0, static_cast<int>(node_index));
            expected_copy[point_index] += 5.0;
            KRATOS_EXPECT_VECTOR_NEAR(history(rCopy), expected_copy, tolerance);
            KRATOS_EXPECT_VECTOR_NEAR(history(rSource), expected_source, tolerance);

            advance(rSource, 9.0, static_cast<int>(node_index));
            expected_source[point_index] += 9.0;
            KRATOS_EXPECT_VECTOR_NEAR(history(rSource), expected_source, tolerance);
            KRATOS_EXPECT_VECTOR_NEAR(history(rCopy), expected_copy, tolerance);
        }
    }

    Model mModel;
    ModelPart& mrModelPart = mModel.CreateModelPart("Part");
    ProcessInfo& mrProcessInfo = mrModelPart.GetProcessInfo();
};

template<std::size_t TDim>
void check_copy_constructor()
{
    MixedVolumetricCopyTestData<TDim> data;
    const auto p_source = data.make_source();
    TotalLagrangianMixedVolumetricStrainElement<TDim> copy(*p_source);
    KRATOS_EXPECT_EQ(copy.Id(), p_source->Id());
    KRATOS_EXPECT_EQ(copy.GetIntegrationMethod(), p_source->GetIntegrationMethod());
    KRATOS_EXPECT_EQ(copy.pGetGeometry(), p_source->pGetGeometry());
    KRATOS_EXPECT_EQ(copy.pGetProperties(), p_source->pGetProperties());
    KRATOS_EXPECT_DOUBLE_EQ(copy.GetValue(TEMPERATURE), 20.0);
    KRATOS_EXPECT_TRUE(copy.Is(ACTIVE));
    data.expect_independent_history(*p_source, copy);

    // Do not assemble a known-broken copy with missing stabilization history.
    if (!::testing::Test::HasFailure()) {
        data.expect_same_lhs(*p_source, copy);
    }
}

template<std::size_t TDim>
void check_copy_assignment()
{
    MixedVolumetricCopyTestData<TDim> data;
    const auto p_source = data.make_source();
    const auto p_target_geometry = data.make_geometry(11);
    TotalLagrangianMixedVolumetricStrainElement<TDim> target(
        2, p_target_geometry, data.make_properties(2, 5.0));
    target.SetValue(TEMPERATURE, 40.0);
    target.Initialize(data.mrProcessInfo);
    data.advance(target, 20.0);
    data.lhs(target); // The target also has a different stored minimum.

    target = *p_source;
    KRATOS_EXPECT_EQ(target.Id(), p_source->Id());
    KRATOS_EXPECT_EQ(target.GetIntegrationMethod(), p_source->GetIntegrationMethod());
    KRATOS_EXPECT_EQ(target.pGetGeometry(), p_target_geometry);
    KRATOS_EXPECT_EQ(target.pGetProperties(), p_source->pGetProperties());
    KRATOS_EXPECT_DOUBLE_EQ(target.GetValue(TEMPERATURE), 40.0);
    KRATOS_EXPECT_TRUE(target.Is(ACTIVE));
    data.expect_same_lhs(*p_source, target);
    data.expect_independent_history(*p_source, target);
}

template<std::size_t TDim>
void check_self_assignment()
{
    MixedVolumetricCopyTestData<TDim> data;
    const auto p_source = data.make_source();
    const auto expected_history = data.history(*p_source);
    const auto expected_lhs = data.lhs(*p_source);
    const auto& r_self = *p_source;
    *p_source = r_self;
    KRATOS_EXPECT_VECTOR_NEAR(data.history(*p_source), expected_history, 1.0e-12);
    const auto actual_lhs = data.lhs(*p_source);
    KRATOS_EXPECT_MATRIX_NEAR(actual_lhs, expected_lhs, 1.0e-12);
}

template<std::size_t TDim>
void check_clone()
{
    MixedVolumetricCopyTestData<TDim> data;
    const auto p_source = data.make_source();
    const auto p_new_geometry = data.make_geometry(11);
    const auto p_clone = p_source->Clone(2, p_new_geometry->Points());
    KRATOS_EXPECT_EQ(p_clone->Id(), 2);
    KRATOS_EXPECT_EQ(p_clone->GetIntegrationMethod(), p_source->GetIntegrationMethod());
    KRATOS_EXPECT_NE(p_clone->pGetGeometry(), p_source->pGetGeometry());
    KRATOS_EXPECT_EQ(p_clone->pGetProperties(), p_source->pGetProperties());
    for (std::size_t i = 0; i < p_new_geometry->PointsNumber(); ++i) {
        KRATOS_EXPECT_EQ(p_clone->GetGeometry().pGetPoint(i), p_new_geometry->pGetPoint(i));
    }
    KRATOS_EXPECT_DOUBLE_EQ(p_clone->GetValue(TEMPERATURE), 20.0);
    KRATOS_EXPECT_TRUE(p_clone->Is(ACTIVE));
    p_clone->SetValue(TEMPERATURE, 30.0);
    KRATOS_EXPECT_DOUBLE_EQ(p_source->GetValue(TEMPERATURE), 20.0);
    data.expect_independent_history(*p_source, *p_clone);

    if (!::testing::Test::HasFailure()) {
        data.expect_same_lhs(*p_source, *p_clone);
    }
}

template<std::size_t TDim>
void check_create()
{
    MixedVolumetricCopyTestData<TDim> data;
    const auto p_source = data.make_source();
    const auto p_new_geometry = data.make_geometry(11);
    const auto p_properties = data.make_properties(2, 100.0);
    const auto p_from_nodes = p_source->Create(2, p_new_geometry->Points(), p_properties);
    const auto p_from_geometry = p_source->Create(3, p_new_geometry, p_properties);
    KRATOS_EXPECT_EQ(p_from_nodes->Id(), 2);
    KRATOS_EXPECT_EQ(p_from_geometry->Id(), 3);
    KRATOS_EXPECT_EQ(p_from_geometry->pGetGeometry(), p_new_geometry);
    for (const auto& p_created : {p_from_nodes, p_from_geometry}) {
        KRATOS_EXPECT_EQ(p_created->pGetProperties(), p_properties);
        KRATOS_EXPECT_FALSE(p_created->Has(TEMPERATURE));
        KRATOS_EXPECT_FALSE(p_created->Is(ACTIVE));
        p_created->Initialize(data.mrProcessInfo);
        KRATOS_EXPECT_NE(data.history(*p_created), data.history(*p_source));
        const auto lhs_created = data.lhs(*p_created);
        const auto lhs_source = data.lhs(*p_source);
        KRATOS_EXPECT_GT(norm_frobenius(lhs_created - lhs_source), 1.0e-6);
    }
}

template<std::size_t TDim>
void check_uninitialized_copy()
{
    MixedVolumetricCopyTestData<TDim> data;
    using ElementType = TotalLagrangianMixedVolumetricStrainElement<TDim>;
    const auto p_properties = data.make_properties(1, 10.0);
    // The supported simplex element always selects GI_GAUSS_2. Check it
    // before Initialize can overwrite it in each of the three copies.
    constexpr auto expected_method = GeometryData::IntegrationMethod::GI_GAUSS_2;
    const ElementType source(1, data.make_geometry(1), p_properties);
    KRATOS_EXPECT_EQ(source.GetIntegrationMethod(), expected_method);
    ElementType copy(source);
    KRATOS_EXPECT_EQ(copy.GetIntegrationMethod(), expected_method);
    ElementType target(2, data.make_geometry(11), p_properties);
    target.Initialize(data.mrProcessInfo);
    data.advance(target, 3.0);
    target = source;
    KRATOS_EXPECT_EQ(target.GetIntegrationMethod(), expected_method);
    auto p_clone = source.Clone(3, target.GetGeometry().Points());
    KRATOS_EXPECT_EQ(p_clone->GetIntegrationMethod(), expected_method);

    copy.Initialize(data.mrProcessInfo);
    target.Initialize(data.mrProcessInfo);
    p_clone->Initialize(data.mrProcessInfo);
    KRATOS_EXPECT_EQ(copy.GetIntegrationMethod(), expected_method);
    KRATOS_EXPECT_EQ(target.GetIntegrationMethod(), expected_method);
    KRATOS_EXPECT_EQ(p_clone->GetIntegrationMethod(), expected_method);
    const auto expected_history = data.history(copy);
    KRATOS_EXPECT_VECTOR_NEAR(data.history(target), expected_history, 1.0e-12);
    KRATOS_EXPECT_VECTOR_NEAR(data.history(*p_clone), expected_history, 1.0e-12);
}
} // namespace

KRATOS_TEST_CASE_IN_SUITE(TotalLagrangianMixedVolumetricStrainElementCopyConstructor, KratosStructuralMechanicsFastSuite)
{
    check_copy_constructor<2>();
    check_copy_constructor<3>();
}

KRATOS_TEST_CASE_IN_SUITE(TotalLagrangianMixedVolumetricStrainElementCopyAssignment, KratosStructuralMechanicsFastSuite)
{
    check_copy_assignment<2>();
    check_copy_assignment<3>();
}

KRATOS_TEST_CASE_IN_SUITE(TotalLagrangianMixedVolumetricStrainElementSelfAssignment, KratosStructuralMechanicsFastSuite)
{
    check_self_assignment<2>();
    check_self_assignment<3>();
}

KRATOS_TEST_CASE_IN_SUITE(TotalLagrangianMixedVolumetricStrainElementClone, KratosStructuralMechanicsFastSuite)
{
    check_clone<2>();
    check_clone<3>();
}

KRATOS_TEST_CASE_IN_SUITE(TotalLagrangianMixedVolumetricStrainElementCreateFreshState, KratosStructuralMechanicsFastSuite)
{
    check_create<2>();
    check_create<3>();
}

KRATOS_TEST_CASE_IN_SUITE(TotalLagrangianMixedVolumetricStrainElementUninitializedCopy, KratosStructuralMechanicsFastSuite)
{
    check_uninitialized_copy<2>();
    check_uninitialized_copy<3>();
}
KRATOS_TEST_CASE_IN_SUITE(TotalLagrangianMixedVolumetricStrainElementCopyAssignmentCloneFailure, KratosStructuralMechanicsFastSuite)
{
    MixedVolumetricCopyTestData<2> data;
    const auto p_clones_until_throw = Kratos::make_shared<std::size_t>(0);
    const auto p_source = data.make_source(
        Kratos::make_shared<ThrowingMixedVolumetricCopyTestLaw>(p_clones_until_throw));
    const auto p_source_geometry = p_source->pGetGeometry();
    const auto p_source_properties = p_source->pGetProperties();
    const auto source_method = p_source->GetIntegrationMethod();

    const auto p_target_geometry = data.make_geometry(11);
    const auto p_target_properties = data.make_properties(2, 5.0);
    TotalLagrangianMixedVolumetricStrainElement<2> target(2, p_target_geometry, p_target_properties);
    target.Set(ACTIVE, false);
    target.Set(BOUNDARY);
    target.SetValue(TEMPERATURE, 40.0);
    target.Initialize(data.mrProcessInfo);
    data.advance(target, 20.0);
    data.lhs(target); // Record a lower minimum than the source.
    target.GetProperties()[YOUNG_MODULUS] = p_source->GetProperties()[YOUNG_MODULUS];
    const auto target_method = target.GetIntegrationMethod();

    const auto source_history = data.history(*p_source);
    const auto target_history = data.history(target);
    const auto source_lhs = data.lhs(*p_source);
    const auto target_lhs = data.lhs(target);
    KRATOS_EXPECT_NE(source_history, target_history);
    KRATOS_EXPECT_GT(norm_frobenius(source_lhs - target_lhs), 1.0e-6);

    const auto clone_count_before = p_clones_until_throw.use_count();
    *p_clones_until_throw = 2;
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(target = *p_source, "Test material Clone failure.");
    KRATOS_EXPECT_EQ(*p_clones_until_throw, 0);
    // Every law holds one reference to the countdown. The successful first
    // temporary clone must no longer be alive after the second clone throws.
    KRATOS_EXPECT_EQ(p_clones_until_throw.use_count(), clone_count_before);

    KRATOS_EXPECT_EQ(target.Id(), 2);
    KRATOS_EXPECT_EQ(target.GetIntegrationMethod(), target_method);
    KRATOS_EXPECT_EQ(target.pGetGeometry(), p_target_geometry);
    KRATOS_EXPECT_EQ(target.pGetProperties(), p_target_properties);
    KRATOS_EXPECT_DOUBLE_EQ(target.GetValue(TEMPERATURE), 40.0);
    KRATOS_EXPECT_TRUE(target.IsDefined(ACTIVE));
    KRATOS_EXPECT_FALSE(target.Is(ACTIVE));
    KRATOS_EXPECT_TRUE(target.Is(BOUNDARY));
    KRATOS_EXPECT_VECTOR_NEAR(data.history(target), target_history, 1.0e-12);
    const auto target_lhs_after = data.lhs(target);
    KRATOS_EXPECT_MATRIX_NEAR(target_lhs_after, target_lhs, 1.0e-12);

    KRATOS_EXPECT_EQ(p_source->Id(), 1);
    KRATOS_EXPECT_EQ(p_source->GetIntegrationMethod(), source_method);
    KRATOS_EXPECT_EQ(p_source->pGetGeometry(), p_source_geometry);
    KRATOS_EXPECT_EQ(p_source->pGetProperties(), p_source_properties);
    KRATOS_EXPECT_DOUBLE_EQ(p_source->GetValue(TEMPERATURE), 20.0);
    KRATOS_EXPECT_TRUE(p_source->Is(ACTIVE));
    KRATOS_EXPECT_FALSE(p_source->IsDefined(BOUNDARY));
    KRATOS_EXPECT_VECTOR_NEAR(data.history(*p_source), source_history, 1.0e-12);
    const auto source_lhs_after = data.lhs(*p_source);
    KRATOS_EXPECT_MATRIX_NEAR(source_lhs_after, source_lhs, 1.0e-12);

    target = *p_source;
    KRATOS_EXPECT_EQ(target.Id(), p_source->Id());
    KRATOS_EXPECT_EQ(target.GetIntegrationMethod(), source_method);
    KRATOS_EXPECT_EQ(target.pGetProperties(), p_source_properties);
    KRATOS_EXPECT_EQ(target.pGetGeometry(), p_target_geometry);
    KRATOS_EXPECT_DOUBLE_EQ(target.GetValue(TEMPERATURE), 40.0);
    KRATOS_EXPECT_TRUE(target.Is(ACTIVE));
    KRATOS_EXPECT_FALSE(target.IsDefined(BOUNDARY));
    data.expect_same_lhs(*p_source, target);
    data.expect_independent_history(*p_source, target);
}

KRATOS_TEST_CASE_IN_SUITE(TotalLagrangianMixedVolumetricStrainElementCopyAfterPartialInitialization, KratosStructuralMechanicsFastSuite)
{
    MixedVolumetricCopyTestData<2> data;
    using ElementType = MixedVolumetricCopyTestData<2>::ElementType;
    const auto p_properties = data.make_properties(1, 10.0);
    const auto p_clones_until_throw = Kratos::make_shared<std::size_t>(2);
    p_properties->SetValue(CONSTITUTIVE_LAW,
        Kratos::make_shared<ThrowingMixedVolumetricCopyTestLaw>(p_clones_until_throw));
    ElementType source(1, data.make_geometry(1), p_properties);
    ElementType target(2, data.make_geometry(11), data.make_properties(2, 5.0));
    target.Initialize(data.mrProcessInfo);

    const auto use_count_before = p_clones_until_throw.use_count();
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(source.Initialize(data.mrProcessInfo), "Test material Clone failure.");
    // Only the first integration point was initialized. Each copy clones that law.
    KRATOS_EXPECT_EQ(p_clones_until_throw.use_count(), use_count_before + 1);
    ElementType copy(source);
    KRATOS_EXPECT_EQ(p_clones_until_throw.use_count(), use_count_before + 2);
    target = source;
    KRATOS_EXPECT_EQ(p_clones_until_throw.use_count(), use_count_before + 3);
    const auto p_clone = source.Clone(3, source.GetGeometry().Points());
    KRATOS_EXPECT_EQ(p_clones_until_throw.use_count(), use_count_before + 4);

    source.Initialize(data.mrProcessInfo);
    const auto source_history = data.history(source);
    KRATOS_EXPECT_EQ(source_history.size(), 3);
    for (auto* p_element : {static_cast<Element*>(&copy), static_cast<Element*>(&target), p_clone.get()}) {
        p_element->Initialize(data.mrProcessInfo);
        KRATOS_EXPECT_VECTOR_NEAR(data.history(*p_element), source_history, 1.0e-12);
    }
}
} // namespace Kratos::Testing
