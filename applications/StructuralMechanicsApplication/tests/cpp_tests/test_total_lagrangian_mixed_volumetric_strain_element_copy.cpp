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
        // Exactly one Gauss point in each simplex has N[0] > 0.5.
        if (rValues.GetShapeFunctionsValues()[0] > 0.5) {
            mHistory += rValues.GetProcessInfo()[DELTA_TIME];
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

template<std::size_t TDim>
struct MixedVolumetricCopyTestData
{
    using ElementType = TotalLagrangianMixedVolumetricStrainElement<TDim>;
    using GeometryType = std::conditional_t<TDim == 2, Triangle2D3<Node>, Tetrahedra3D4<Node>>;

    MixedVolumetricCopyTestData()
    {
        rModelPart.AddNodalSolutionStepVariable(DISPLACEMENT);
        rModelPart.AddNodalSolutionStepVariable(VOLUMETRIC_STRAIN);
    }

    Element::GeometryType::Pointer make_geometry(std::size_t FirstNodeId)
    {
        Element::NodesArrayType nodes;
        nodes.push_back(rModelPart.CreateNewNode(FirstNodeId, 0.0, 0.0, 0.0));
        nodes.push_back(rModelPart.CreateNewNode(FirstNodeId + 1, 1.0, 0.0, 0.0));
        nodes.push_back(rModelPart.CreateNewNode(FirstNodeId + 2, 0.0, 1.0, 0.0));
        if constexpr (TDim == 3) {
            nodes.push_back(rModelPart.CreateNewNode(FirstNodeId + 3, 0.0, 0.0, 1.0));
        }
        return Kratos::make_shared<GeometryType>(nodes);
    }

    Properties::Pointer make_properties(std::size_t Id, double YoungModulus)
    {
        auto p_properties = rModelPart.CreateNewProperties(Id);
        p_properties->SetValue(CONSTITUTIVE_LAW, Kratos::make_shared<MixedVolumetricCopyTestLaw>());
        p_properties->SetValue(YOUNG_MODULUS, YoungModulus);
        return p_properties;
    }

    typename ElementType::Pointer make_source()
    {
        auto p_source = Kratos::make_intrusive<ElementType>(1, make_geometry(1), make_properties(1, 10.0));
        p_source->Set(ACTIVE);
        p_source->SetValue(TEMPERATURE, 20.0);
        p_source->Initialize(rProcessInfo);
        advance(*p_source, 3.0);
        lhs(*p_source); // Record the low shear modulus before copying.
        p_source->GetProperties()[YOUNG_MODULUS] = 100.0;
        return p_source;
    }

    void advance(Element& rElement, double Increment)
    {
        rProcessInfo[DELTA_TIME] = Increment;
        rElement.InitializeSolutionStep(rProcessInfo);
        rElement.FinalizeSolutionStep(rProcessInfo);
    }

    std::vector<double> history(Element& rElement) const
    {
        std::vector<double> values;
        rElement.CalculateOnIntegrationPoints(PRESSURE, values, rProcessInfo);
        return values;
    }

    Matrix lhs(Element& rElement) const
    {
        Matrix result;
        rElement.CalculateLeftHandSide(result, rProcessInfo);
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
        const auto original = history(rSource);
        KRATOS_EXPECT_EQ(original.size(), TDim + 1);
        const auto copied = history(rCopy);
        KRATOS_EXPECT_VECTOR_NEAR(copied, original, tolerance);
        advance(rCopy, 5.0);
        const auto advanced_copy = history(rCopy);
        expect_one_point_advanced(original, advanced_copy, 5.0);
        const auto source_before_advance = history(rSource);
        KRATOS_EXPECT_VECTOR_NEAR(source_before_advance, original, tolerance);

        advance(rSource, 9.0);
        expect_one_point_advanced(source_before_advance, history(rSource), 9.0);
        const auto copy_after_advancing_source = history(rCopy);
        KRATOS_EXPECT_VECTOR_NEAR(copy_after_advancing_source, advanced_copy, tolerance);
    }

    Model model;
    ModelPart& rModelPart = model.CreateModelPart("Part");
    ProcessInfo& rProcessInfo = rModelPart.GetProcessInfo();

private:
    static void expect_one_point_advanced(
        const std::vector<double>& rBefore,
        const std::vector<double>& rAfter,
        double Increment)
    {
        ASSERT_EQ(rBefore.size(), rAfter.size());
        std::size_t changed_points = 0;
        for (std::size_t i = 0; i < rBefore.size(); ++i) {
            if (rBefore[i] != rAfter[i]) {
                ++changed_points;
                KRATOS_EXPECT_NEAR(rAfter[i] - rBefore[i], Increment, 1.0e-12);
            }
        }
        KRATOS_EXPECT_EQ(changed_points, 1);
    }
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
    target.Initialize(data.rProcessInfo);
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
        p_created->Initialize(data.rProcessInfo);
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
    const ElementType source(1, data.make_geometry(1), p_properties);
    ElementType copy(source);
    ElementType target(2, data.make_geometry(11), p_properties);
    target.Initialize(data.rProcessInfo);
    data.advance(target, 3.0);
    target = source;
    auto p_clone = source.Clone(3, target.GetGeometry().Points());

    copy.Initialize(data.rProcessInfo);
    target.Initialize(data.rProcessInfo);
    p_clone->Initialize(data.rProcessInfo);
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
} // namespace Kratos::Testing
