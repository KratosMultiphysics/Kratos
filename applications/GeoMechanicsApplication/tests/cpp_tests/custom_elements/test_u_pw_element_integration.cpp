// KRATOS___
//     //   ) )
//    //         ___      ___
//   //  ____  //___) ) //   ) )
//  //    / / //       //   / /
// ((____/ / ((____   ((___/ /  MECHANICS
//
//  License:         geo_mechanics_application/license.txt
//
//  Main authors:    Wijtze Pieter Kikstra
//                   Richard Faasse

#include "custom_elements/plane_strain_stress_state.h"
#include "custom_elements/small_strain_U_Pw_diff_order_element.h"
#include "custom_elements/three_dimensional_stress_state.h"
#include "geometries/hexahedra_3d_20.h"
#include "geometries/hexahedra_3d_27.h"
#include "geometries/quadrilateral_2d_9.h"
#include "test_setup_utilities/element_setup_utilities.hpp"
#include "tests/cpp_tests/geo_mechanics_fast_suite.h"

namespace Kratos::Testing
{
using namespace Kratos;

namespace
{

PointerVector<Node> CreateDummyNodes(std::size_t NumberOfNodes)
{
    PointerVector<Node> result;
    for (auto i = std::size_t{1}; i <= NumberOfNodes; ++i) {
        result.push_back(make_intrusive<Node>(i, 0.0, 0.0, 0.0));
    }
    return result;
}

Element::Pointer Create2D9NDiffOrderElement()
{
    return make_intrusive<SmallStrainUPwDiffOrderElement>(
        1, std::make_shared<Quadrilateral2D9<Node>>(CreateDummyNodes(9)),
        std::make_shared<Properties>(0), std::make_unique<PlaneStrainStressState>(), nullptr);
}

template <typename TGeometry>
Element::Pointer Create3DDiffOrderElement(std::size_t NumberOfNodes)
{
    return make_intrusive<SmallStrainUPwDiffOrderElement>(
        1, std::make_shared<TGeometry>(CreateDummyNodes(NumberOfNodes)),
        std::make_shared<Properties>(0), std::make_unique<ThreeDimensionalStressState>(), nullptr);
}

} // namespace

class ParametrizedIntegrationMethodSuite
    : public ::testing::TestWithParam<std::tuple<Element::Pointer, GeometryData::IntegrationMethod>>
{
};

TEST_P(ParametrizedIntegrationMethodSuite, TestElementReturnsCorrectIntegrationMethod)
{
    Model model;
    const auto& [r_element, expected_integration_method] = GetParam();

    KRATOS_EXPECT_EQ(r_element->GetIntegrationMethod(), expected_integration_method)
        << "\nIntegration method is not as expected for the element with the following geometry: "
        << r_element->GetGeometry().Info();
}

INSTANTIATE_TEST_SUITE_P(
    KratosGeoMechanicsFastSuiteWithoutKernel,
    ParametrizedIntegrationMethodSuite,
    ::testing::Values(
        std::make_tuple(ElementSetupUtilities::Create2D3NElement(), GeometryData::IntegrationMethod::GI_GAUSS_2),
        std::make_tuple(ElementSetupUtilities::Create2D6NElement(), GeometryData::IntegrationMethod::GI_GAUSS_2),
        std::make_tuple(ElementSetupUtilities::Create2D8NElement(CreateDummyNodes(8),
                                                                 std::make_shared<Properties>(0)),
                        GeometryData::IntegrationMethod::GI_GAUSS_2),
        std::make_tuple(Create2D9NDiffOrderElement(), GeometryData::IntegrationMethod::GI_GAUSS_3),
        std::make_tuple(ElementSetupUtilities::Create2D10NElement(), GeometryData::IntegrationMethod::GI_GAUSS_4),
        std::make_tuple(ElementSetupUtilities::Create2D15NElement(), GeometryData::IntegrationMethod::GI_GAUSS_5),
        std::make_tuple(ElementSetupUtilities::Create3D10NElement(), GeometryData::IntegrationMethod::GI_GAUSS_2),
        std::make_tuple(Create3DDiffOrderElement<Hexahedra3D20<Node>>(20), GeometryData::IntegrationMethod::GI_GAUSS_2),
        std::make_tuple(Create3DDiffOrderElement<Hexahedra3D27<Node>>(27),
                        GeometryData::IntegrationMethod::GI_GAUSS_3)));

} // namespace Kratos::Testing