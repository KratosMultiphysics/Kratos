// KRATOS___
//     //   ) )
//    //         ___      ___
//   //  ____  //___) ) //   ) )
//  //    / / //       //   / /
// ((____/ / ((____   ((___/ /  MECHANICS
//
//  License:         geo_mechanics_application/license.txt
//
//  Main authors:    Richard Faasse
//

#include "containers/model.h"
#include "custom_processes/geo_extrapolate_integration_point_values_to_nodes_process.hpp"
#include "custom_utilities/variables_utilities.hpp"
#include "geo_mechanics_application_variables.h"
#include "geometries/quadrilateral_2d_4.h"
#include "test_setup_utilities/model_setup_utilities.h"
#include "tests/cpp_tests/geo_mechanics_fast_suite.h"
#include "tests/cpp_tests/test_utilities.h"

#include <numbers>
#include <stdexcept>
#include <string>

using namespace std::numbers;
using namespace std::string_literals;

namespace
{

using namespace Kratos;

class StubElementForNodalExtrapolationTest : public Element
{
public:
    KRATOS_CLASS_INTRUSIVE_POINTER_DEFINITION(StubElementForNodalExtrapolationTest);

    StubElementForNodalExtrapolationTest(IndexType NewId, GeometryType::Pointer pGeometry)
        : Element(NewId, std::move(pGeometry))
    {
    }

    void CalculateOnIntegrationPoints(const Variable<double>& rVariable,
                                      std::vector<double>&    rOutput,
                                      const ProcessInfo&      rCurrentProcessInfo) override
    {
        rOutput = mIntegrationDoubleValues;
    }

    void CalculateOnIntegrationPoints(const Variable<Matrix>& rVariable,
                                      std::vector<Matrix>&    rOutput,
                                      const ProcessInfo&      rCurrentProcessInfo) override
    {
        rOutput = mIntegrationMatrixValues;
    }

    void CalculateOnIntegrationPoints(const Variable<array_1d<double, 3>>& rVariable,
                                      std::vector<array_1d<double, 3>>&    rOutput,
                                      const ProcessInfo& rCurrentProcessInfo) override
    {
        rOutput = mIntegrationArrayValues;
    }

    void CalculateOnIntegrationPoints(const Variable<Vector>& rVariable,
                                      std::vector<Vector>&    rOutput,
                                      const ProcessInfo&      rCurrentProcessInfo) override
    {
        rOutput = mIntegrationVectorValues;
    }

    using Element::CalculateOnIntegrationPoints;

    void SetValuesOnIntegrationPoints(const Variable<double>&, const std::vector<double>& rValues, const ProcessInfo&) override
    {
        mIntegrationDoubleValues = rValues;
    }

    void SetValuesOnIntegrationPoints(const Variable<Vector>&, const std::vector<Vector>& rValues, const ProcessInfo&) override
    {
        mIntegrationVectorValues = rValues;
    }

    void SetValuesOnIntegrationPoints(const Variable<array_1d<double, 3>>&,
                                      const std::vector<array_1d<double, 3>>& rValues,
                                      const ProcessInfo&) override
    {
        mIntegrationArrayValues = rValues;
    }

    void SetValuesOnIntegrationPoints(const Variable<Matrix>&, const std::vector<Matrix>& rValues, const ProcessInfo&) override
    {
        mIntegrationMatrixValues = rValues;
    }

    using Element::SetValuesOnIntegrationPoints;

    IntegrationMethod GetIntegrationMethod() const override
    {
        return GeometryData::IntegrationMethod::GI_GAUSS_2;
    }

    std::vector<double>              mIntegrationDoubleValues = {};
    std::vector<Matrix>              mIntegrationMatrixValues = {};
    std::vector<Vector>              mIntegrationVectorValues = {};
    std::vector<array_1d<double, 3>> mIntegrationArrayValues  = {};
};

class StubElementWithThrowingCheckForNodalExtrapolationTest : public StubElementForNodalExtrapolationTest
{
public:
    KRATOS_CLASS_INTRUSIVE_POINTER_DEFINITION(StubElementWithThrowingCheckForNodalExtrapolationTest);

    using StubElementForNodalExtrapolationTest::StubElementForNodalExtrapolationTest;

    int Check(const ProcessInfo&) const override { KRATOS_ERROR << "Check failure"; }
};

class StubElementWithUnknownThrowingCheckForNodalExtrapolationTest : public StubElementForNodalExtrapolationTest
{
public:
    KRATOS_CLASS_INTRUSIVE_POINTER_DEFINITION(StubElementWithUnknownThrowingCheckForNodalExtrapolationTest);

    using StubElementForNodalExtrapolationTest::StubElementForNodalExtrapolationTest;

    int Check(const ProcessInfo&) const override { throw 42; }
};

class StubElementWithNonZeroCheckForNodalExtrapolationTest : public StubElementForNodalExtrapolationTest
{
public:
    KRATOS_CLASS_INTRUSIVE_POINTER_DEFINITION(StubElementWithNonZeroCheckForNodalExtrapolationTest);

    using StubElementForNodalExtrapolationTest::StubElementForNodalExtrapolationTest;

    int Check(const ProcessInfo&) const override { return 1; }
};

template <typename TElementType>
ModelPart& CreateModelPartWithSingleStubElement(Model& model, const VariableData& rVariable)
{
    auto& r_result = model.CreateModelPart("MainModelPart"s);
    r_result.AddNodalSolutionStepVariable(rVariable);

    Testing::ModelSetupUtilities::CreateNodes(
        r_result, {{1, {0.0, 0.0, 0.0}}, {2, {1.0, 0.0, 0.0}}, {3, {1.0, 1.0, 0.0}}, {4, {0.0, 1.0, 0.0}}});

    const auto nodes_of_element = Testing::ModelSetupUtilities::GetNodesFromIds(r_result, {1, 2, 3, 4});
    r_result.AddElement(make_intrusive<TElementType>(1, std::make_shared<Quadrilateral2D4<Node>>(nodes_of_element)));

    return r_result;
}

ModelPart& CreateModelPartWithStubElements(Model& model, const VariableData& rVariable, bool hasMixedElements = false)
{
    //   This function creates the following two-element system if hasMixedElements = false
    //   (Default):
    //   4------3------6
    //   |  El1 |  El2 |
    //   1------2------5
    //   and the following three -element
    //   system if hasMixedElements = true:
    //   4------3-----6
    //   |  El1 | 2\3 |
    //   1------2-----5

    auto& r_result = model.CreateModelPart("MainModelPart"s);
    r_result.AddNodalSolutionStepVariable(rVariable);

    Testing::ModelSetupUtilities::CreateNodes(r_result, {{1, {0.0, 0.0, 0.0}},
                                                         {2, {1.0, 0.0, 0.0}},
                                                         {3, {1.0, 1.0, 0.0}},
                                                         {4, {0.0, 1.0, 0.0}},
                                                         {5, {2.0, 0.0, 0.0}},
                                                         {6, {2.0, 1.0, 0.0}}});

    const auto nodes_of_element_1 = Testing::ModelSetupUtilities::GetNodesFromIds(r_result, {1, 2, 3, 4});
    r_result.AddElement(make_intrusive<StubElementForNodalExtrapolationTest>(
        1, std::make_shared<Quadrilateral2D4<Node>>(nodes_of_element_1)));

    if (hasMixedElements) {
        const auto nodes_of_element_2 = Testing::ModelSetupUtilities::GetNodesFromIds(r_result, {2, 5, 3});
        r_result.AddElement(make_intrusive<StubElementForNodalExtrapolationTest>(
            2, std::make_shared<Triangle2D3<Node>>(nodes_of_element_2)));
        const auto nodes_of_element_3 = Testing::ModelSetupUtilities::GetNodesFromIds(r_result, {6, 3, 5});
        r_result.AddElement(make_intrusive<StubElementForNodalExtrapolationTest>(
            3, std::make_shared<Triangle2D3<Node>>(nodes_of_element_3)));
    } else {
        const auto nodes_of_element_2 =
            Testing::ModelSetupUtilities::GetNodesFromIds(r_result, {2, 5, 6, 3});
        r_result.AddElement(make_intrusive<StubElementForNodalExtrapolationTest>(
            2, std::make_shared<Quadrilateral2D4<Node>>(nodes_of_element_2)));
    }
    return r_result;
}

std::string MakeModelPartNameFrom(const ModelPart& rModelPart)
{
    return R"(        "model_part_name": ")" + rModelPart.Name() + '"';
}

using ConstModelPartReferenceVector = std::vector<std::reference_wrapper<const ModelPart>>;

std::string MakeModelPartNameListFrom(const ConstModelPartReferenceVector& rModelPartRefs)
{
    auto ss = std::stringstream{};
    ss << R"(        "model_part_name_list": [)";
    if (!rModelPartRefs.empty()) {
        // The names need to be separated by commas, but we must avoid a trailing comma. Therefore,
        // using `std::ranges::copy` with an `std::ostream_iterator` with ", " as the delimiter is
        // not good enough.
        auto quoted_name = [](const auto& rModelPartRef) {
            return '"' + rModelPartRef.get().Name() + '"';
        };
        ss << quoted_name(rModelPartRefs.front());
        for (auto it = rModelPartRefs.begin() + 1; it != rModelPartRefs.end(); ++it) {
            ss << ", " << quoted_name(*it);
        }
    }
    ss << "]";

    return ss.str();
}

std::string MakeVariableListFrom(const VariableData& rVariableData)
{
    return R"(        "list_of_variables": [")" + rVariableData.Name() + R"("])";
}

Parameters CreateExtrapolationProcessSettings(const std::string& rModelPartNameOrNames, const VariableData& rVariableData)
{
    // clang-format off
    return Parameters{
        "    {\n"s +
            rModelPartNameOrNames + ",\n"s +
            R"(        "echo_level": 0)" + ",\n"s +
            MakeVariableListFrom(rVariableData) + "\n"s +
        "    }\n"s
    };
    // clang-format on
}

Parameters CreateExtrapolationProcessSettings(const ModelPart& rModelPart, const VariableData& rVariableData)
{
    return CreateExtrapolationProcessSettings(MakeModelPartNameFrom(rModelPart), rVariableData);
}

Parameters CreateExtrapolationProcessSettings(const ConstModelPartReferenceVector& rModelPartRefs,
                                              const VariableData&                  rVariableData)
{
    return CreateExtrapolationProcessSettings(MakeModelPartNameListFrom(rModelPartRefs), rVariableData);
}

void CreateAndRunExtrapolationProcess(Model& rModel, const Parameters& rProcessSettings)
{
    auto extrapolation_process = GeoExtrapolateIntegrationPointValuesToNodesProcess{rModel, rProcessSettings};
    extrapolation_process.ExecuteBeforeSolutionLoop();
    extrapolation_process.ExecuteFinalizeSolutionStep();
}

template <typename NodeContainerType>
void AssertNodalValues(const NodeContainerType&   rNodes,
                       const Variable<double>&    rVariable,
                       const std::vector<double>& rExpectedNodalValues)
{
    KRATOS_EXPECT_VECTOR_NEAR(VariablesUtilities::GetNodalValues(rNodes, rVariable),
                              rExpectedNodalValues, Testing::Defaults::absolute_tolerance);
}

template <typename NodeContainerType, typename VectorType>
void AssertNodalVectorValues(const NodeContainerType&       rNodes,
                             const Variable<VectorType>&    rVectorVariable,
                             const std::vector<VectorType>& rExpectedNodalVectorValues)
{
    const auto actual_nodal_vector_values = VariablesUtilities::GetNodalValues(rNodes, rVectorVariable);

    ASSERT_EQ(actual_nodal_vector_values.size(), rExpectedNodalVectorValues.size());
    for (auto i = std::size_t{0}; i < actual_nodal_vector_values.size(); ++i) {
        KRATOS_EXPECT_VECTOR_NEAR(actual_nodal_vector_values[i], rExpectedNodalVectorValues[i],
                                  Testing::Defaults::absolute_tolerance);
    }
}

template <typename NodeContainerType>
void AssertNodalValues(const NodeContainerType&   rNodes,
                       const Variable<Vector>&    rVariable,
                       const std::vector<Vector>& rExpectedNodalValues)
{
    AssertNodalVectorValues(rNodes, rVariable, rExpectedNodalValues);
}

template <typename NodeContainerType>
void AssertNodalValues(const NodeContainerType&                rNodes,
                       const Variable<array_1d<double, 3>>&    rVariable,
                       const std::vector<array_1d<double, 3>>& rExpectedNodalValues)
{
    AssertNodalVectorValues(rNodes, rVariable, rExpectedNodalValues);
}

template <typename NodeContainerType>
void AssertNodalValues(const NodeContainerType&   rNodes,
                       const Variable<Matrix>&    rVariable,
                       const std::vector<Matrix>& rExpectedNodalValues)
{
    const auto actual_nodal_values = VariablesUtilities::GetNodalValues(rNodes, rVariable);

    ASSERT_EQ(actual_nodal_values.size(), rExpectedNodalValues.size());
    for (auto i = std::size_t{0}; i < actual_nodal_values.size(); ++i) {
        KRATOS_EXPECT_MATRIX_NEAR(actual_nodal_values[i], rExpectedNodalValues[i],
                                  Testing::Defaults::absolute_tolerance);
    }
}

} // namespace

namespace Kratos::Testing
{

KRATOS_TEST_CASE_IN_SUITE(TestExtrapolationProcess_ExtrapolatesCorrectlyForConstantFieldWithInactiveElement,
                          KratosGeoMechanicsFastSuiteWithoutKernel)
{
    //   This test uses the following two-element system, where the second element is inactive.
    //   4------3------6
    //   |  El1 |  El2 |
    //   1------2------5

    auto        model           = Model{};
    const auto& r_test_variable = HYDRAULIC_HEAD;
    auto&       r_model_part    = CreateModelPartWithStubElements(model, r_test_variable);

    const auto dummy_process_info = ProcessInfo{};
    r_model_part.Elements()[1].SetValuesOnIntegrationPoints(r_test_variable, std::vector(4, 1.0), dummy_process_info);
    r_model_part.Elements()[2].SetValuesOnIntegrationPoints(r_test_variable, std::vector(4, 2.0), dummy_process_info);

    r_model_part.Elements()[2].Set(ACTIVE, false);

    CreateAndRunExtrapolationProcess(model, CreateExtrapolationProcessSettings(r_model_part, r_test_variable));

    AssertNodalValues(r_model_part.Elements()[1].GetGeometry(), r_test_variable, std::vector(4, 1.0));
}

KRATOS_TEST_CASE_IN_SUITE(TestExtrapolationProcess_ExtrapolatesCorrectlyForTwoConstantButDifferentFields,
                          KratosGeoMechanicsFastSuiteWithoutKernel)
{
    //   This test uses the following two-element system.
    //   4------3------6
    //   |  El1 |  El2 |
    //   1------2------5

    auto        model           = Model{};
    const auto& r_test_variable = HYDRAULIC_HEAD;
    auto&       r_model_part    = CreateModelPartWithStubElements(model, r_test_variable);

    const auto dummy_process_info = ProcessInfo{};
    r_model_part.Elements()[1].SetValuesOnIntegrationPoints(r_test_variable, std::vector(4, 1.0), dummy_process_info);
    r_model_part.Elements()[2].SetValuesOnIntegrationPoints(r_test_variable, std::vector(4, 2.0), dummy_process_info);

    CreateAndRunExtrapolationProcess(model, CreateExtrapolationProcessSettings(r_model_part, r_test_variable));

    AssertNodalValues(r_model_part.Nodes(), r_test_variable, {1.0, 1.5, 1.5, 1.0, 2.0, 2.0});
}

KRATOS_TEST_CASE_IN_SUITE(TestExtrapolationProcess_ExtrapolatesCorrectlyForLinearFields,
                          KratosGeoMechanicsFastSuiteWithoutKernel)
{
    //   This test uses the following two-element system.
    //   4------3------6
    //   |  El1 |  El2 |
    //   1------2------5

    auto        model           = Model{};
    const auto& r_test_variable = HYDRAULIC_HEAD;
    auto&       r_model_part    = CreateModelPartWithStubElements(model, r_test_variable);

    // Linear field in x between -1 and 1
    const auto dummy_process_info = ProcessInfo{};
    r_model_part.Elements()[1].SetValuesOnIntegrationPoints(
        r_test_variable, {-inv_sqrt3, inv_sqrt3, inv_sqrt3, -inv_sqrt3}, dummy_process_info);

    // Linear field in y between -1 and 1
    r_model_part.Elements()[2].SetValuesOnIntegrationPoints(
        r_test_variable, {-inv_sqrt3, -inv_sqrt3, inv_sqrt3, inv_sqrt3}, dummy_process_info);

    CreateAndRunExtrapolationProcess(model, CreateExtrapolationProcessSettings(r_model_part, r_test_variable));

    AssertNodalValues(r_model_part.Nodes(), r_test_variable, {-1.0, 0.0, 1.0, -1.0, -1.0, 1.0});
}

KRATOS_TEST_CASE_IN_SUITE(TestExtrapolationProcess_ExtrapolatesCorrectlyForLinearFields_EvenIfUnrelatedEmptyModelPartsAreSupplied,
                          KratosGeoMechanicsFastSuiteWithoutKernel)
{
    //   This test uses the following two-element system.
    //   4------3------6
    //   |  El1 |  El2 |
    //   1------2------5

    auto        model             = Model{};
    const auto& r_test_variable   = HYDRAULIC_HEAD;
    auto&       r_main_model_part = CreateModelPartWithStubElements(model, r_test_variable);
    const auto& r_foo_model_part  = model.CreateModelPart("foo"s);
    const auto& r_bar_model_part  = model.CreateModelPart("bar"s);

    // Linear field in x between -1 and 1
    const auto dummy_process_info = ProcessInfo{};
    r_main_model_part.Elements()[1].SetValuesOnIntegrationPoints(
        r_test_variable, {-inv_sqrt3, inv_sqrt3, inv_sqrt3, -inv_sqrt3}, dummy_process_info);

    // Linear field in y between -1 and 1
    r_main_model_part.Elements()[2].SetValuesOnIntegrationPoints(
        r_test_variable, {-inv_sqrt3, -inv_sqrt3, inv_sqrt3, inv_sqrt3}, dummy_process_info);

    CreateAndRunExtrapolationProcess(
        model, CreateExtrapolationProcessSettings(
                   {std::cref(r_main_model_part), std::cref(r_foo_model_part), std::cref(r_bar_model_part)},
                   r_test_variable));

    AssertNodalValues(r_main_model_part.Nodes(), r_test_variable, {-1.0, 0.0, 1.0, -1.0, -1.0, 1.0});
}

KRATOS_TEST_CASE_IN_SUITE(TestExtrapolationProcess_ThrowsWhenElementCheckThrowsStdException,
                          KratosGeoMechanicsFastSuiteWithoutKernel)
{
    auto        model           = Model{};
    const auto& r_test_variable = HYDRAULIC_HEAD;
    const auto& r_model_part =
        CreateModelPartWithSingleStubElement<StubElementWithThrowingCheckForNodalExtrapolationTest>(
            model, r_test_variable);
    auto process = GeoExtrapolateIntegrationPointValuesToNodesProcess{
        model, CreateExtrapolationProcessSettings(r_model_part, r_test_variable)};

    KRATOS_EXPECT_EXCEPTION_IS_THROWN(process.Check(),
                                      "GeoExtrapolateIntegrationPointValuesToNodesProcess: "
                                      "Exception while calling Element::Check")
}

KRATOS_TEST_CASE_IN_SUITE(TestExtrapolationProcess_ThrowsWhenElementCheckThrowsUnknownException,
                          KratosGeoMechanicsFastSuiteWithoutKernel)
{
    auto        model           = Model{};
    const auto& r_test_variable = HYDRAULIC_HEAD;
    const auto& r_model_part =
        CreateModelPartWithSingleStubElement<StubElementWithUnknownThrowingCheckForNodalExtrapolationTest>(
            model, r_test_variable);
    auto process = GeoExtrapolateIntegrationPointValuesToNodesProcess{
        model, CreateExtrapolationProcessSettings(r_model_part, r_test_variable)};

    KRATOS_EXPECT_EXCEPTION_IS_THROWN(process.Check(),
                                      "GeoExtrapolateIntegrationPointValuesToNodesProcess: Unknown "
                                      "exception while calling Element::Check")
}

KRATOS_TEST_CASE_IN_SUITE(TestExtrapolationProcess_ThrowsWhenElementCheckReturnsNonZero,
                          KratosGeoMechanicsFastSuiteWithoutKernel)
{
    auto        model           = Model{};
    const auto& r_test_variable = HYDRAULIC_HEAD;
    const auto& r_model_part =
        CreateModelPartWithSingleStubElement<StubElementWithNonZeroCheckForNodalExtrapolationTest>(
            model, r_test_variable);
    auto process = GeoExtrapolateIntegrationPointValuesToNodesProcess{
        model, CreateExtrapolationProcessSettings(r_model_part, r_test_variable)};

    KRATOS_EXPECT_EXCEPTION_IS_THROWN(process.Check(),
                                      "GeoExtrapolateIntegrationPointValuesToNodesProcess: Element "
                                      "Check failed before extrapolation")
}

KRATOS_TEST_CASE_IN_SUITE(TestExtrapolationProcess_ExtrapolatesMatrixCorrectlyForLinearFields,
                          KratosGeoMechanicsFastSuiteWithoutKernel)
{
    //   This test uses the following two-element system.
    //   4------3------6
    //   |  El1 |  El2 |
    //   1------2------5

    auto        model           = Model{};
    const auto& r_test_variable = CAUCHY_STRESS_TENSOR;
    auto&       r_model_part    = CreateModelPartWithStubElements(model, r_test_variable);

    // Linear field in x between -1 and 1
    const auto dummy_process_info = ProcessInfo{};
    r_model_part.Elements()[1].SetValuesOnIntegrationPoints(
        r_test_variable,
        {Matrix(ScalarMatrix(3, 3, -inv_sqrt3)), Matrix(ScalarMatrix(3, 3, inv_sqrt3)),
         Matrix(ScalarMatrix(3, 3, inv_sqrt3)), Matrix(ScalarMatrix(3, 3, -inv_sqrt3))},
        dummy_process_info);

    // Linear field in y between -1 and 1
    r_model_part.Elements()[2].SetValuesOnIntegrationPoints(
        r_test_variable,
        {Matrix(ScalarMatrix(3, 3, -inv_sqrt3)), Matrix(ScalarMatrix(3, 3, -inv_sqrt3)),
         Matrix(ScalarMatrix(3, 3, inv_sqrt3)), Matrix(ScalarMatrix(3, 3, inv_sqrt3))},
        dummy_process_info);

    CreateAndRunExtrapolationProcess(model, CreateExtrapolationProcessSettings(r_model_part, r_test_variable));

    const auto expected_values =
        std::vector{Matrix(ScalarMatrix(3, 3, -1.0)), Matrix(ScalarMatrix(3, 3, 0.0)),
                    Matrix(ScalarMatrix(3, 3, 1.0)),  Matrix(ScalarMatrix(3, 3, -1.0)),
                    Matrix(ScalarMatrix(3, 3, -1.0)), Matrix(ScalarMatrix(3, 3, 1.0))};
    AssertNodalValues(r_model_part.Nodes(), r_test_variable, expected_values);
}

KRATOS_TEST_CASE_IN_SUITE(TestExtrapolationProcess_ExtrapolatesVectorCorrectlyForLinearFields,
                          KratosGeoMechanicsFastSuiteWithoutKernel)
{
    //   This test uses the following two-element system.
    //   4------3------6
    //   |  El1 |  El2 |
    //   1------2------5

    auto        model           = Model{};
    const auto& r_test_variable = CAUCHY_STRESS_VECTOR;
    auto&       r_model_part    = CreateModelPartWithStubElements(model, r_test_variable);

    // Linear field in x between -1 and 1
    const auto dummy_process_info = ProcessInfo{};
    r_model_part.Elements()[1].SetValuesOnIntegrationPoints(
        r_test_variable,
        std::vector{Vector(ScalarVector(6, -inv_sqrt3)), Vector(ScalarVector(6, inv_sqrt3)),
                    Vector(ScalarVector(6, inv_sqrt3)), Vector(ScalarVector(6, -inv_sqrt3))},
        dummy_process_info);

    // Linear field in y between -1 and 1
    r_model_part.Elements()[2].SetValuesOnIntegrationPoints(
        r_test_variable,
        std::vector{Vector(ScalarVector(6, -inv_sqrt3)), Vector(ScalarVector(6, -inv_sqrt3)),
                    Vector(ScalarVector(6, inv_sqrt3)), Vector(ScalarVector(6, inv_sqrt3))},
        dummy_process_info);

    CreateAndRunExtrapolationProcess(model, CreateExtrapolationProcessSettings(r_model_part, r_test_variable));

    const auto expected_values = std::vector{
        Vector(ScalarVector(6, -1.0)), Vector(ScalarVector(6, 0.0)),  Vector(ScalarVector(6, 1.0)),
        Vector(ScalarVector(6, -1.0)), Vector(ScalarVector(6, -1.0)), Vector(ScalarVector(6, 1.0))};
    AssertNodalValues(r_model_part.Nodes(), r_test_variable, expected_values);
}

KRATOS_TEST_CASE_IN_SUITE(TestExtrapolationProcess_ExtrapolatesArrayCorrectlyForLinearFields,
                          KratosGeoMechanicsFastSuiteWithoutKernel)
{
    //   This test uses the following two-element system.
    //   4------3------6
    //   |  El1 |  El2 |
    //   1------2------5

    auto        model           = Model{};
    const auto& r_test_variable = FLUID_FLUX_VECTOR;
    auto&       r_model_part    = CreateModelPartWithStubElements(model, r_test_variable);

    // Linear field in x between -1 and 1
    const auto dummy_process_info = ProcessInfo{};
    r_model_part.Elements()[1].SetValuesOnIntegrationPoints(
        r_test_variable,
        std::vector{array_1d<double, 3>(ScalarVector(3, -inv_sqrt3)),
                    array_1d<double, 3>(ScalarVector(3, inv_sqrt3)),
                    array_1d<double, 3>(ScalarVector(3, inv_sqrt3)),
                    array_1d<double, 3>(ScalarVector(3, -inv_sqrt3))},
        dummy_process_info);

    // Linear field in y between -1 and 1
    r_model_part.Elements()[2].SetValuesOnIntegrationPoints(
        r_test_variable,
        std::vector{array_1d<double, 3>(ScalarVector(3, -inv_sqrt3)),
                    array_1d<double, 3>(ScalarVector(3, -inv_sqrt3)),
                    array_1d<double, 3>(ScalarVector(3, inv_sqrt3)),
                    array_1d<double, 3>(ScalarVector(3, inv_sqrt3))},
        dummy_process_info);

    CreateAndRunExtrapolationProcess(model, CreateExtrapolationProcessSettings(r_model_part, r_test_variable));

    const auto expected_values = std::vector{
        array_1d<double, 3>(ScalarVector(3, -1.0)), array_1d<double, 3>(ScalarVector(3, 0.0)),
        array_1d<double, 3>(ScalarVector(3, 1.0)),  array_1d<double, 3>(ScalarVector(3, -1.0)),
        array_1d<double, 3>(ScalarVector(3, -1.0)), array_1d<double, 3>(ScalarVector(3, 1.0))};
    AssertNodalValues(r_model_part.Nodes(), r_test_variable, expected_values);
}

KRATOS_TEST_CASE_IN_SUITE(TestExtrapolationProcess_ExtrapolatesArrayCorrectlyForLinearFieldsWithMixedElementMesh,
                          KratosGeoMechanicsFastSuiteWithoutKernel)
{
    //   This test uses the following two-element system.
    //   4-----3-----6
    //   | El1 | 2\3 |
    //   1-----2-----5

    auto        model           = Model{};
    const auto& r_test_variable = FLUID_FLUX_VECTOR;
    auto&       r_model_part    = CreateModelPartWithStubElements(model, r_test_variable, true);

    // Linear field in x between -1 and 1
    const auto dummy_process_info = ProcessInfo{};
    r_model_part.Elements()[1].SetValuesOnIntegrationPoints(
        r_test_variable,
        std::vector{array_1d<double, 3>(ScalarVector(3, -inv_sqrt3)),
                    array_1d<double, 3>(ScalarVector(3, inv_sqrt3)),
                    array_1d<double, 3>(ScalarVector(3, inv_sqrt3)),
                    array_1d<double, 3>(ScalarVector(3, -inv_sqrt3))},
        dummy_process_info);

    // Linear field in y between -1 and 1
    r_model_part.Elements()[2].SetValuesOnIntegrationPoints(
        r_test_variable,
        std::vector{array_1d<double, 3>(ScalarVector(3, -2. / 3.)),
                    array_1d<double, 3>(ScalarVector(3, -2. / 3.)),
                    array_1d<double, 3>(ScalarVector(3, 1. / 3.))},
        dummy_process_info);

    r_model_part.Elements()[3].SetValuesOnIntegrationPoints(
        r_test_variable,
        std::vector{array_1d<double, 3>(ScalarVector(3, 2. / 3.)), array_1d<double, 3>(ScalarVector(3, 2. / 3.)),
                    array_1d<double, 3>(ScalarVector(3, -1. / 3.))},
        dummy_process_info);

    CreateAndRunExtrapolationProcess(model, CreateExtrapolationProcessSettings(r_model_part, r_test_variable));

    const auto expected_values = std::vector{
        array_1d<double, 3>(ScalarVector(3, -1.0)), array_1d<double, 3>(ScalarVector(3, 0.0)),
        array_1d<double, 3>(ScalarVector(3, 1.0)),  array_1d<double, 3>(ScalarVector(3, -1.0)),
        array_1d<double, 3>(ScalarVector(3, -1.0)), array_1d<double, 3>(ScalarVector(3, 1.0))};
    AssertNodalValues(r_model_part.Nodes(), r_test_variable, expected_values);
}

KRATOS_TEST_CASE_IN_SUITE(TestExtrapolationProcess_ExtrapolatesCorrectlyWhenNodesAreSharedBetweenModelParts,
                          KratosGeoMechanicsFastSuiteWithoutKernel)
{
    //   This test uses the following two-element system.
    //   4------3------6
    //   |  El1 |  El2 |
    //   1------2------5

    auto        model           = Model{};
    const auto& r_test_variable = HYDRAULIC_HEAD;

    auto& r_left_model_part = model.CreateModelPart("Left"s);
    r_left_model_part.AddNodalSolutionStepVariable(r_test_variable);
    const auto nodes_of_element_1 = ModelSetupUtilities::CreateNodes(
        r_left_model_part,
        {{1, {0.0, 0.0, 0.0}}, {2, {1.0, 0.0, 0.0}}, {3, {1.0, 1.0, 0.0}}, {4, {0.0, 1.0, 0.0}}});
    r_left_model_part.AddElement(make_intrusive<StubElementForNodalExtrapolationTest>(
        1, std::make_shared<Quadrilateral2D4<Node>>(nodes_of_element_1)));

    auto& r_right_model_part = model.CreateModelPart("Right"s);
    r_right_model_part.AddNodalSolutionStepVariable(r_test_variable);
    r_right_model_part.AddNode(r_left_model_part.pGetNode(2));
    r_right_model_part.AddNode(r_left_model_part.pGetNode(3));
    ModelSetupUtilities::CreateNodes(r_right_model_part, {{5, {2.0, 0.0, 0.0}}, {6, {2.0, 1.0, 0.0}}});
    const auto nodes_of_element_2 = ModelSetupUtilities::GetNodesFromIds(r_right_model_part, {2, 5, 6, 3});
    r_right_model_part.AddElement(make_intrusive<StubElementForNodalExtrapolationTest>(
        2, std::make_shared<Quadrilateral2D4<Node>>(nodes_of_element_2)));

    const auto dummy_process_info = ProcessInfo{};
    r_left_model_part.Elements()[1].SetValuesOnIntegrationPoints(
        r_test_variable, std::vector(4, 1.0), dummy_process_info);
    r_right_model_part.Elements()[2].SetValuesOnIntegrationPoints(
        r_test_variable, std::vector(4, 2.0), dummy_process_info);

    CreateAndRunExtrapolationProcess(
        model, CreateExtrapolationProcessSettings(
                   {std::cref(r_left_model_part), std::cref(r_right_model_part)}, r_test_variable));

    AssertNodalValues(r_left_model_part.Nodes(), r_test_variable, {1.0, 1.5, 1.5, 1.0});
    AssertNodalValues(r_right_model_part.Nodes(), r_test_variable, {1.5, 1.5, 2.0, 2.0});
}

KRATOS_TEST_CASE_IN_SUITE(TestExtrapolationProcess_ExtrapolatesCorrectlyWhenModelPartsWithSharedNodesAreUsedByDifferentProcesses,
                          KratosGeoMechanicsFastSuiteWithoutKernel)
{
    //   This test uses the following three-element system.
    //          7------8
    //          |  El3 |
    //   4------3------6
    //   |  El1 |  El2 |
    //   1------2------5

    auto        model             = Model{};
    const auto& r_test_variable_1 = HYDRAULIC_HEAD;
    const auto& r_test_variable_2 = HYDRAULIC_DISCHARGE;

    auto& r_bottom_model_part = model.CreateModelPart("Bottom"s);
    r_bottom_model_part.AddNodalSolutionStepVariable(r_test_variable_1);
    r_bottom_model_part.AddNodalSolutionStepVariable(r_test_variable_2);
    ModelSetupUtilities::CreateNodes(r_bottom_model_part, {{1, {0.0, 0.0, 0.0}},
                                                           {2, {1.0, 0.0, 0.0}},
                                                           {3, {1.0, 1.0, 0.0}},
                                                           {4, {0.0, 1.0, 0.0}},
                                                           {5, {2.0, 0.0, 0.0}},
                                                           {6, {2.0, 1.0, 0.0}}});
    const auto nodes_of_element_1 = ModelSetupUtilities::GetNodesFromIds(r_bottom_model_part, {1, 2, 3, 4});
    r_bottom_model_part.AddElement(make_intrusive<StubElementForNodalExtrapolationTest>(
        1, std::make_shared<Quadrilateral2D4<Node>>(nodes_of_element_1)));
    const auto nodes_of_element_2 = ModelSetupUtilities::GetNodesFromIds(r_bottom_model_part, {2, 5, 6, 3});
    r_bottom_model_part.AddElement(make_intrusive<StubElementForNodalExtrapolationTest>(
        2, std::make_shared<Quadrilateral2D4<Node>>(nodes_of_element_2)));

    auto& r_top_model_part = model.CreateModelPart("Top"s);
    r_top_model_part.AddNodalSolutionStepVariable(r_test_variable_1);
    r_top_model_part.AddNodalSolutionStepVariable(r_test_variable_2);
    r_top_model_part.AddNode(r_bottom_model_part.pGetNode(3));
    r_top_model_part.AddNode(r_bottom_model_part.pGetNode(6));
    ModelSetupUtilities::CreateNodes(r_top_model_part, {{7, {1.0, 2.0, 0.0}}, {8, {2.0, 2.0, 0.0}}});
    const auto nodes_of_element_3 = ModelSetupUtilities::GetNodesFromIds(r_top_model_part, {3, 6, 8, 7});
    r_top_model_part.AddElement(make_intrusive<StubElementForNodalExtrapolationTest>(
        3, std::make_shared<Quadrilateral2D4<Node>>(nodes_of_element_3)));

    // The values set on the integration points apply to any double variable. We have arbitrarily
    // chosen to pass the first test variable.
    const auto dummy_process_info = ProcessInfo{};
    r_bottom_model_part.Elements()[1].SetValuesOnIntegrationPoints(
        r_test_variable_1, std::vector(4, 1.0), dummy_process_info);
    r_bottom_model_part.Elements()[2].SetValuesOnIntegrationPoints(
        r_test_variable_1, std::vector(4, 2.0), dummy_process_info);
    r_top_model_part.Elements()[3].SetValuesOnIntegrationPoints(
        r_test_variable_1, std::vector(4, 3.0), dummy_process_info);

    auto process_1 = GeoExtrapolateIntegrationPointValuesToNodesProcess{
        model, CreateExtrapolationProcessSettings(r_bottom_model_part, r_test_variable_1)};
    process_1.ExecuteBeforeSolutionLoop();
    auto process_2 = GeoExtrapolateIntegrationPointValuesToNodesProcess{
        model, CreateExtrapolationProcessSettings(r_top_model_part, r_test_variable_2)};
    process_2.ExecuteBeforeSolutionLoop();
    process_1.ExecuteFinalizeSolutionStep();

    // Note that element 3 is not considered by the first extrapolation process
    AssertNodalValues(r_bottom_model_part.Nodes(), r_test_variable_1, {1.0, 1.5, 1.5, 1.0, 2.0, 2.0});

    process_2.ExecuteFinalizeSolutionStep();

    // Note that elements 1 and 2 are not considered by the second extrapolation process
    AssertNodalValues(r_top_model_part.Nodes(), r_test_variable_2, std::vector(4, 3.0));
}

KRATOS_TEST_CASE_IN_SUITE(CheckInfoGeoExtrapolateIntegrationPointValuesToNodesProcess, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // Arrange
    auto        model        = Model{};
    const auto& r_model_part = model.CreateModelPart("foo"s);

    const auto process = GeoExtrapolateIntegrationPointValuesToNodesProcess{
        model, CreateExtrapolationProcessSettings(r_model_part, FLUID_FLUX_VECTOR)};

    // Act & assert
    KRATOS_EXPECT_EQ(process.Info(), "GeoExtrapolateIntegrationPointValuesToNodesProcess"s);
}

} // namespace Kratos::Testing
