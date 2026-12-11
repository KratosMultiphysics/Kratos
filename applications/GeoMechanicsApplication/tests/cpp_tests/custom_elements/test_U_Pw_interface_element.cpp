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
//                   Gennady Markelov
//

#include "custom_constitutive/incremental_linear_elastic_interface_law.h"
#include "custom_constitutive/incremental_linear_elastic_law.h"
#include "custom_constitutive/interface_plane_strain.h"
#include "custom_constitutive/interface_three_dimensional_surface.h"
#include "custom_constitutive/plane_strain.h"
#include "custom_constitutive/three_dimensional.h"
#include "custom_elements/U_Pw_interface_element.h"
#include "custom_elements/integration_coefficient_modifier_for_interface_element.h"
#include "custom_elements/interface_stress_state.h"
#include "custom_geometries/interface_geometry.hpp"
#include "custom_utilities/ublas_utilities.h"
#include "geo_mechanics_application_variables.h"
#include "test_setup_utilities/element_setup_utilities.hpp"
#include "test_setup_utilities/model_setup_utilities.h"
#include "tests/cpp_tests/geo_mechanics_fast_suite.h"
#include "tests/cpp_tests/test_utilities.h"

#include <numbers>

using namespace std::numbers;
using namespace std::string_literals;

namespace
{

using namespace Kratos;
using LineInterfaceGeometry2D2Plus2Noded          = InterfaceGeometry<Line2D2<Node>>;
using LineInterfaceGeometry2D3Plus3Noded          = InterfaceGeometry<Line2D3<Node>>;
using TriangleInterfaceGeometry3D3Plus3Noded      = InterfaceGeometry<Triangle3D3<Node>>;
using TriangleInterfaceGeometry3D6Plus6Noded      = InterfaceGeometry<Triangle3D6<Node>>;
using QuadrilateralInterfaceGeometry3D4Plus4Noded = InterfaceGeometry<Quadrilateral3D4<Node>>;
using QuadrilateralInterfaceGeometry3D8Plus8Noded = InterfaceGeometry<Quadrilateral3D8<Node>>;
using Interface2D                                 = Line2DInterfaceStressState;
using Interface3D                                 = SurfaceInterfaceStressState;
using PrescribedBoundedArrays = std::vector<std::pair<std::size_t, array_1d<double, 3>>>;
using PrescribedScalars       = std::vector<std::pair<std::size_t, double>>;

template <class VariableType>
void SetVariableOnGeometry(Geometry<Node>&     rGeometry,
                           const VariableType& rVariable,
                           const std::vector<std::pair<std::size_t, typename VariableType::Type>>& rIndicesAndValues)
{
    for (const auto& [idx, value] : rIndicesAndValues) {
        rGeometry[idx].FastGetSolutionStepValue(rVariable) = value;
    }
}

PointerVector<Node> CreateNodesFor2Plus2LineInterfaceGeometry()
{
    PointerVector<Node> result;
    result.push_back(make_intrusive<Node>(1, 0.0, 0.0, 0.0));
    result.push_back(make_intrusive<Node>(2, 1.0, 0.0, 0.0));
    result.push_back(make_intrusive<Node>(3, 0.0, 0.0, 0.0));
    result.push_back(make_intrusive<Node>(4, 1.0, 0.0, 0.0));

    return result;
}

PointerVector<Node> CreateNodesFor3Plus3SurfaceInterfaceGeometry()
{
    PointerVector<Node> result;
    result.push_back(make_intrusive<Node>(1, 0.0, 0.0, 0.0));
    result.push_back(make_intrusive<Node>(2, 1.0, 0.0, 0.0));
    result.push_back(make_intrusive<Node>(3, 1.0, 1.0, 0.0));
    result.push_back(make_intrusive<Node>(4, 0.0, 0.0, 0.0));
    result.push_back(make_intrusive<Node>(5, 1.0, 0.0, 0.0));
    result.push_back(make_intrusive<Node>(6, 1.0, 1.0, 0.0));

    return result;
}

template <typename TConstitutiveLawDimension>
std::shared_ptr<Properties> CreateElasticMaterialProperties(double NormalStiffness, double ShearStiffness)
{
    auto result                                  = std::make_shared<Properties>();
    result->GetValue(INTERFACE_NORMAL_STIFFNESS) = NormalStiffness;
    result->GetValue(INTERFACE_SHEAR_STIFFNESS)  = ShearStiffness;
    result->GetValue(CONSTITUTIVE_LAW) = std::make_shared<GeoIncrementalLinearElasticInterfaceLaw>(
        std::make_unique<TConstitutiveLawDimension>());
    result->GetValue(GEO_DRAINAGE_TYPE) = "FULLY_COUPLED"s;

    return result;
}

ModelPart& CreateModelPartWithUPwVariables(Model& rModel)
{
    auto& r_result = rModel.CreateModelPart("Main");
    r_result.AddNodalSolutionStepVariable(DISPLACEMENT);
    r_result.AddNodalSolutionStepVariable(WATER_PRESSURE);

    return r_result;
}

template <typename TInterfaceDimension>
UPwInterfaceElement CreateInterfaceElementWithUPwDofs(const Properties::Pointer&     rpProperties,
                                                      const Geometry<Node>::Pointer& rpGeometry,
                                                      IsDiffOrderElement             IsDiffOrder,
                                                      const std::vector<CalculationContribution>& rContributions,
                                                      std::unique_ptr<IntegrationCoefficientModifier> pModifier = nullptr)
{
    auto result = UPwInterfaceElement{
        1,           rpGeometry,     rpProperties,        std::make_unique<TInterfaceDimension>(),
        IsDiffOrder, rContributions, std::move(pModifier)};
    const auto solution_step_variables =
        Geo::ConstVariableDataRefs{std::cref(WATER_PRESSURE), std::cref(DISPLACEMENT),
                                   std::cref(VELOCITY), std::cref(VOLUME_ACCELERATION)};
    const auto degrees_of_freedom =
        Geo::ConstVariableRefs{std::cref(WATER_PRESSURE), std::cref(DISPLACEMENT_X),
                               std::cref(DISPLACEMENT_Y), std::cref(DISPLACEMENT_Z)};
    auto p_interface_element = &result;
    // Note that we're a bit sloppy here, since we add the degrees of freedom to _all_ nodes (even for diff-order elements).
    // However, you'll find the same sloppiness in the fully integrated workflow. That needs to be improved later.
    Testing::ElementSetupUtilities::AddVariablesToNodes(
        p_interface_element->GetGeometry(), solution_step_variables, degrees_of_freedom);

    return result;
}

UPwInterfaceElement CreateHorizontalUnitLength2Plus2NodedLineInterfaceElementWithUPwDofsAndModifier(
    Model&                                          rModel,
    const Properties::Pointer&                      rpProperties,
    IsDiffOrderElement                              IsDiffOrder,
    const std::vector<CalculationContribution>&     rContributions,
    std::unique_ptr<IntegrationCoefficientModifier> pModifier)
{
    auto& r_model_part = CreateModelPartWithUPwVariables(rModel);

    PointerVector<Node> nodes;
    nodes.push_back(r_model_part.CreateNewNode(0, 0.0, 0.0, 0.0));
    nodes.push_back(r_model_part.CreateNewNode(1, 1.0, 0.0, 0.0));
    nodes.push_back(r_model_part.CreateNewNode(2, 0.0, 0.0, 0.0));
    nodes.push_back(r_model_part.CreateNewNode(3, 1.0, 0.0, 0.0));
    const auto p_geometry = std::make_shared<LineInterfaceGeometry2D2Plus2Noded>(nodes);
    return CreateInterfaceElementWithUPwDofs<Interface2D>(rpProperties, p_geometry, IsDiffOrder,
                                                          rContributions, std::move(pModifier));
}

UPwInterfaceElement CreateHorizontalUnitLength2Plus2NodedLineInterfaceElementWithUPwDofs(
    Model&                                      rModel,
    const Properties::Pointer&                  rpProperties,
    IsDiffOrderElement                          IsDiffOrder,
    const std::vector<CalculationContribution>& rContributions)
{
    return CreateHorizontalUnitLength2Plus2NodedLineInterfaceElementWithUPwDofsAndModifier(
        rModel, rpProperties, IsDiffOrder, rContributions, nullptr);
}

UPwInterfaceElement CreateHorizontalOpenUnitLength2Plus2NodedLineInterfaceElementWithUPwDofs(
    Model&                                      rModel,
    const Properties::Pointer&                  rpProperties,
    IsDiffOrderElement                          IsDiffOrder,
    const std::vector<CalculationContribution>& rContributions)
{
    auto& r_model_part = CreateModelPartWithUPwVariables(rModel);

    PointerVector<Node> nodes;
    nodes.push_back(r_model_part.CreateNewNode(0, 0.0, 0.0, 0.0));
    nodes.push_back(r_model_part.CreateNewNode(1, 1.0, 0.0, 0.0));
    nodes.push_back(r_model_part.CreateNewNode(2, 0.0, 1.0, 0.0));
    nodes.push_back(r_model_part.CreateNewNode(3, 1.0, 1.0, 0.0));
    const auto p_geometry = std::make_shared<LineInterfaceGeometry2D2Plus2Noded>(nodes);
    return CreateInterfaceElementWithUPwDofs<Interface2D>(rpProperties, p_geometry, IsDiffOrder, rContributions);
}

UPwInterfaceElement CreateHorizontalUnitLength3Plus3NodedLineInterfaceElementWithUPwDoF(
    Model&                                      rModel,
    const Properties::Pointer&                  rpProperties,
    IsDiffOrderElement                          IsDiffOrder,
    const std::vector<CalculationContribution>& rContributions)
{
    auto& r_model_part = CreateModelPartWithUPwVariables(rModel);

    PointerVector<Node> nodes;
    nodes.push_back(r_model_part.CreateNewNode(0, 0.0, 0.0, 0.0));
    nodes.push_back(r_model_part.CreateNewNode(1, 1.0, 0.0, 0.0));
    nodes.push_back(r_model_part.CreateNewNode(2, 0.5, 0.0, 0.0));
    nodes.push_back(r_model_part.CreateNewNode(3, 0.0, 0.0, 0.0));
    nodes.push_back(r_model_part.CreateNewNode(4, 1.0, 0.0, 0.0));
    nodes.push_back(r_model_part.CreateNewNode(5, 0.5, 0.0, 0.0));
    const auto p_geometry = std::make_shared<LineInterfaceGeometry2D3Plus3Noded>(nodes);
    return CreateInterfaceElementWithUPwDofs<Interface2D>(rpProperties, p_geometry, IsDiffOrder, rContributions);
}

UPwInterfaceElement CreateUnitLengthLineInterfaceElementRotatedBy30DegreesWithUPwDoF(
    Model&                                      rModel,
    const Properties::Pointer&                  rpProperties,
    IsDiffOrderElement                          IsDiffOrder,
    const std::vector<CalculationContribution>& rContributions)
{
    auto& r_model_part = CreateModelPartWithUPwVariables(rModel);

    PointerVector<Node> nodes;
    nodes.push_back(r_model_part.CreateNewNode(0, 0.0, 0.0, 0.0));
    nodes.push_back(r_model_part.CreateNewNode(1, 0.5 * sqrt3, 0.5, 0.0));
    nodes.push_back(r_model_part.CreateNewNode(2, 0.0, 0.0, 0.0));
    nodes.push_back(r_model_part.CreateNewNode(3, 0.5 * sqrt3, 0.5, 0.0));
    const auto p_geometry = std::make_shared<LineInterfaceGeometry2D2Plus2Noded>(nodes);
    return CreateInterfaceElementWithUPwDofs<Interface2D>(rpProperties, p_geometry, IsDiffOrder, rContributions);
}

Matrix CreateExpectedStiffnessMatrixForHorizontal2Plus2NodedElement(double NormalStiffness, double ShearStiffness)
{
    auto expected_left_hand_side  = Matrix{ZeroMatrix{8, 8}};
    expected_left_hand_side(0, 0) = ShearStiffness * 0.5;
    expected_left_hand_side(1, 1) = NormalStiffness * 0.5;
    expected_left_hand_side(2, 2) = ShearStiffness * 0.5;
    expected_left_hand_side(3, 3) = NormalStiffness * 0.5;
    expected_left_hand_side(4, 4) = ShearStiffness * 0.5;
    expected_left_hand_side(5, 5) = NormalStiffness * 0.5;
    expected_left_hand_side(6, 6) = ShearStiffness * 0.5;
    expected_left_hand_side(7, 7) = NormalStiffness * 0.5;
    expected_left_hand_side(0, 4) = -ShearStiffness * 0.5;
    expected_left_hand_side(1, 5) = -NormalStiffness * 0.5;
    expected_left_hand_side(2, 6) = -ShearStiffness * 0.5;
    expected_left_hand_side(3, 7) = -NormalStiffness * 0.5;
    expected_left_hand_side(4, 0) = -ShearStiffness * 0.5;
    expected_left_hand_side(5, 1) = -NormalStiffness * 0.5;
    expected_left_hand_side(6, 2) = -ShearStiffness * 0.5;
    expected_left_hand_side(7, 3) = -NormalStiffness * 0.5;

    return expected_left_hand_side;
}

Matrix CreateExpectedPermeabilityMatrixForHorizontal2Plus2NodedElement(double permeability)
{
    return UblasUtilities::CreateMatrix({{-permeability, 0.0, permeability, 0.0},
                                         {0.0, -permeability, 0.0, permeability},
                                         {permeability, 0.0, -permeability, 0.0},
                                         {0.0, permeability, 0.0, -permeability}});
}

UPwInterfaceElement CreateHorizontal3Plus3NodedTriangleInterfaceElementWithUPwDofs(
    Model&                                      rModel,
    const Properties::Pointer&                  rpProperties,
    IsDiffOrderElement                          IsDiffOrder,
    const std::vector<CalculationContribution>& rContributions)
{
    auto& r_model_part = CreateModelPartWithUPwVariables(rModel);

    PointerVector<Node> nodes;
    nodes.push_back(r_model_part.CreateNewNode(0, 0.0, 0.0, 0.0));
    nodes.push_back(r_model_part.CreateNewNode(1, 1.0, 0.0, 0.0));
    nodes.push_back(r_model_part.CreateNewNode(2, 0.0, 1.0, 0.0));
    nodes.push_back(r_model_part.CreateNewNode(3, 0.0, 0.0, 0.0));
    nodes.push_back(r_model_part.CreateNewNode(4, 1.0, 0.0, 0.0));
    nodes.push_back(r_model_part.CreateNewNode(5, 0.0, 1.0, 0.0));
    const auto p_geometry = std::make_shared<TriangleInterfaceGeometry3D3Plus3Noded>(nodes);
    return CreateInterfaceElementWithUPwDofs<Interface3D>(rpProperties, p_geometry, IsDiffOrder, rContributions);
}

UPwInterfaceElement CreateHorizontal3Plus3NodedTriangleInterfaceYZPlaneElementWithUPwDofs(
    Model&                                      rModel,
    const Properties::Pointer&                  rpProperties,
    IsDiffOrderElement                          IsDiffOrder,
    const std::vector<CalculationContribution>& rContributions)
{
    auto& r_model_part = CreateModelPartWithUPwVariables(rModel);

    PointerVector<Node> nodes;
    nodes.push_back(r_model_part.CreateNewNode(0, 0.0, 0.0, 0.0));
    nodes.push_back(r_model_part.CreateNewNode(1, 0.0, 0.0, -1.0));
    nodes.push_back(r_model_part.CreateNewNode(2, 0.0, 1.0, 0.0));
    nodes.push_back(r_model_part.CreateNewNode(3, 0.0, 0.0, 0.0));
    nodes.push_back(r_model_part.CreateNewNode(4, 0.0, 0.0, -1.0));
    nodes.push_back(r_model_part.CreateNewNode(5, 0.0, 1.0, 0.0));
    const auto p_geometry = std::make_shared<TriangleInterfaceGeometry3D3Plus3Noded>(nodes);
    return CreateInterfaceElementWithUPwDofs<Interface3D>(rpProperties, p_geometry, IsDiffOrder, rContributions);
}

UPwInterfaceElement CreateHorizontal3Plus3NodedTriangleInterfaceXZPlaneElementWithUPwDofs(
    Model&                                      rModel,
    const Properties::Pointer&                  rpProperties,
    IsDiffOrderElement                          IsDiffOrder,
    const std::vector<CalculationContribution>& rContributions)
{
    auto& r_model_part = CreateModelPartWithUPwVariables(rModel);

    PointerVector<Node> nodes;
    nodes.push_back(r_model_part.CreateNewNode(0, 0.0, 0.0, 0.0));
    nodes.push_back(r_model_part.CreateNewNode(1, 1.0, 0.0, 0.0));
    nodes.push_back(r_model_part.CreateNewNode(2, 0.0, 0.0, 1.0));
    nodes.push_back(r_model_part.CreateNewNode(3, 0.0, 0.0, 0.0));
    nodes.push_back(r_model_part.CreateNewNode(4, 1.0, 0.0, 0.0));
    nodes.push_back(r_model_part.CreateNewNode(5, 0.0, 0.0, 1.0));
    const auto p_geometry = std::make_shared<TriangleInterfaceGeometry3D3Plus3Noded>(nodes);
    return CreateInterfaceElementWithUPwDofs<Interface3D>(rpProperties, p_geometry, IsDiffOrder, rContributions);
}

UPwInterfaceElement CreateHorizontal6Plus6NodedTriangleInterfaceElementWithUPwDoF(
    Model&                                      rModel,
    const Properties::Pointer&                  rpProperties,
    IsDiffOrderElement                          IsDiffOrder,
    const std::vector<CalculationContribution>& rContributions)
{
    auto& r_model_part = CreateModelPartWithUPwVariables(rModel);

    PointerVector<Node> nodes;
    nodes.push_back(r_model_part.CreateNewNode(0, 0.0, 0.0, 0.0));
    nodes.push_back(r_model_part.CreateNewNode(1, 1.0, 0.0, 0.0));
    nodes.push_back(r_model_part.CreateNewNode(2, 1.0, 1.0, 0.0));
    nodes.push_back(r_model_part.CreateNewNode(3, 0.5, 0.0, 0.0));
    nodes.push_back(r_model_part.CreateNewNode(4, 1.0, 0.5, 0.0));
    nodes.push_back(r_model_part.CreateNewNode(5, 0.5, 0.5, 0.0));
    nodes.push_back(r_model_part.CreateNewNode(6, 0.0, 0.0, 0.0));
    nodes.push_back(r_model_part.CreateNewNode(7, 1.0, 0.0, 0.0));
    nodes.push_back(r_model_part.CreateNewNode(8, 1.0, 1.0, 0.0));
    nodes.push_back(r_model_part.CreateNewNode(9, 0.5, 0.0, 0.0));
    nodes.push_back(r_model_part.CreateNewNode(10, 1.0, 0.5, 0.0));
    nodes.push_back(r_model_part.CreateNewNode(11, 0.5, 0.5, 0.0));
    const auto p_geometry = std::make_shared<TriangleInterfaceGeometry3D6Plus6Noded>(nodes);
    return CreateInterfaceElementWithUPwDofs<Interface3D>(rpProperties, p_geometry, IsDiffOrder, rContributions);
}

UPwInterfaceElement CreateTriangleInterfaceElementRotatedBy30DegreesWithUPwDoF(
    Model&                                      rModel,
    const Properties::Pointer&                  rpProperties,
    IsDiffOrderElement                          IsDiffOrder,
    const std::vector<CalculationContribution>& rContributions)
{
    auto& r_model_part = CreateModelPartWithUPwVariables(rModel);

    PointerVector<Node> nodes;
    nodes.push_back(r_model_part.CreateNewNode(0, 0.0, 0.0, 0.0));
    nodes.push_back(r_model_part.CreateNewNode(1, 0.5 * sqrt3, 0.5, 0.0));
    nodes.push_back(r_model_part.CreateNewNode(2, -0.5, 0.5 * sqrt3, 0.0));
    nodes.push_back(r_model_part.CreateNewNode(3, 0.0, 0.0, 0.0));
    nodes.push_back(r_model_part.CreateNewNode(4, 0.5 * sqrt3, 0.5, 0.0));
    nodes.push_back(r_model_part.CreateNewNode(5, -0.5, 0.5 * sqrt3, 0.0));
    const auto p_geometry = std::make_shared<TriangleInterfaceGeometry3D3Plus3Noded>(nodes);
    return CreateInterfaceElementWithUPwDofs<Interface3D>(rpProperties, p_geometry, IsDiffOrder, rContributions);
}

UPwInterfaceElement CreateTriangleInterfaceElementRotatedBy30DegreesAboutYAxisWithUPwDoF(
    Model&                                      rModel,
    const Properties::Pointer&                  rpProperties,
    IsDiffOrderElement                          IsDiffOrder,
    const std::vector<CalculationContribution>& rContributions)
{
    auto& r_model_part = CreateModelPartWithUPwVariables(rModel);

    PointerVector<Node> nodes;
    nodes.push_back(r_model_part.CreateNewNode(0, 0.0, 0.0, 0.0));
    nodes.push_back(r_model_part.CreateNewNode(1, 0.5 * sqrt3, 0.0, -0.5));
    nodes.push_back(r_model_part.CreateNewNode(2, 0.0, 1.0, 0.0));
    nodes.push_back(r_model_part.CreateNewNode(3, 0.0, 0.0, 0.0));
    nodes.push_back(r_model_part.CreateNewNode(4, 0.5 * sqrt3, 0.0, -0.5));
    nodes.push_back(r_model_part.CreateNewNode(5, 0.0, 1.0, 0.0));
    const auto p_geometry = std::make_shared<TriangleInterfaceGeometry3D3Plus3Noded>(nodes);
    return CreateInterfaceElementWithUPwDofs<Interface3D>(rpProperties, p_geometry, IsDiffOrder, rContributions);
}

UPwInterfaceElement CreateHorizontal4Plus4NodedQuadrilateralInterfaceElementWithUPwDoF(
    Model&,
    const Properties::Pointer&                  rpProperties,
    IsDiffOrderElement                          IsDiffOrder,
    const std::vector<CalculationContribution>& rContributions)
{
    const auto nodes = Testing::ModelSetupUtilities::CreateNodes({{1, {0.0, 0.0, 0.0}},
                                                                  {2, {1.0, 0.0, 0.0}},
                                                                  {3, {1.0, 1.0, 0.0}},
                                                                  {4, {0.0, 1.0, 0.0}},
                                                                  {5, {0.0, 0.0, 0.0}},
                                                                  {6, {1.0, 0.0, 0.0}},
                                                                  {7, {1.0, 1.0, 0.0}},
                                                                  {8, {0.0, 1.0, 0.0}}});

    auto p_geometry = std::make_shared<InterfaceGeometry<Quadrilateral3D4<Node>>>(1, nodes);
    return CreateInterfaceElementWithUPwDofs<Interface3D>(rpProperties, p_geometry, IsDiffOrder, rContributions);
}

UPwInterfaceElement CreateHorizontal8Plus8NodedQuadrilateralInterfaceElementWithUPwDoF(
    Model&,
    const Properties::Pointer&                  rpProperties,
    IsDiffOrderElement                          IsDiffOrder,
    const std::vector<CalculationContribution>& rContributions)
{
    const auto nodes = Testing::ModelSetupUtilities::CreateNodes({{1, {0.0, 0.0, 0.0}},
                                                                  {2, {1.0, 0.0, 0.0}},
                                                                  {3, {1.0, 1.0, 0.0}},
                                                                  {4, {0.0, 1.0, 0.0}},
                                                                  {5, {0.5, 0.0, 0.0}},
                                                                  {6, {1.0, 0.5, 0.0}},
                                                                  {7, {0.5, 1.0, 0.0}},
                                                                  {8, {0.0, 0.5, 0.0}},
                                                                  {9, {0.0, 0.0, 0.0}},
                                                                  {10, {1.0, 0.0, 0.0}},
                                                                  {11, {1.0, 1.0, 0.0}},
                                                                  {12, {0.0, 1.0, 0.0}},
                                                                  {13, {0.5, 0.0, 0.0}},
                                                                  {14, {1.0, 0.5, 0.0}},
                                                                  {15, {0.5, 1.0, 0.0}},
                                                                  {16, {0.0, 0.5, 0.0}}});

    auto p_geometry = std::make_shared<InterfaceGeometry<Quadrilateral3D8<Node>>>(1, nodes);
    return CreateInterfaceElementWithUPwDofs<Interface3D>(rpProperties, p_geometry, IsDiffOrder, rContributions);
}

template <typename TElementFactory>
UPwInterfaceElement CreateAndInitializeElement(TElementFactory            Factory,
                                               const Properties::Pointer& rpProperties,
                                               IsDiffOrderElement         IsDiffOrder,
                                               const std::vector<CalculationContribution>& rContributions,
                                               const PrescribedBoundedArrays& rDisplacements  = {},
                                               const PrescribedScalars&       rWaterPressures = {},
                                               const PrescribedBoundedArrays& rVolumeAccelerations = {})
{
    Model model;
    auto  element = Factory(model, rpProperties, IsDiffOrder, rContributions);
    element.Initialize(ProcessInfo{});
    SetVariableOnGeometry(element.GetGeometry(), DISPLACEMENT, rDisplacements);
    SetVariableOnGeometry(element.GetGeometry(), WATER_PRESSURE, rWaterPressures);
    SetVariableOnGeometry(element.GetGeometry(), VOLUME_ACCELERATION, rVolumeAccelerations);
    return element;
}

Matrix ExpectedStiffnessMatrixOfLinearTriangularInterfaceElement()
{
    constexpr auto cs = 5.0 / 3.0;
    constexpr auto cn = 10.0 / 3.0;
    return UblasUtilities::CreateMatrix({
        {cs, 0, 0, 0, 0, 0, 0, 0, 0, -cs, 0, 0, 0, 0, 0, 0, 0, 0},
        {0, cs, 0, 0, 0, 0, 0, 0, 0, 0, -cs, 0, 0, 0, 0, 0, 0, 0},
        {0, 0, cn, 0, 0, 0, 0, 0, 0, 0, 0, -cn, 0, 0, 0, 0, 0, 0},
        {0, 0, 0, cs, 0, 0, 0, 0, 0, 0, 0, 0, -cs, 0, 0, 0, 0, 0},
        {0, 0, 0, 0, cs, 0, 0, 0, 0, 0, 0, 0, 0, -cs, 0, 0, 0, 0},
        {0, 0, 0, 0, 0, cn, 0, 0, 0, 0, 0, 0, 0, 0, -cn, 0, 0, 0},
        {0, 0, 0, 0, 0, 0, cs, 0, 0, 0, 0, 0, 0, 0, 0, -cs, 0, 0},
        {0, 0, 0, 0, 0, 0, 0, cs, 0, 0, 0, 0, 0, 0, 0, 0, -cs, 0},
        {0, 0, 0, 0, 0, 0, 0, 0, cn, 0, 0, 0, 0, 0, 0, 0, 0, -cn},
        {-cs, 0, 0, 0, 0, 0, 0, 0, 0, cs, 0, 0, 0, 0, 0, 0, 0, 0},
        {0, -cs, 0, 0, 0, 0, 0, 0, 0, 0, cs, 0, 0, 0, 0, 0, 0, 0},
        {0, 0, -cn, 0, 0, 0, 0, 0, 0, 0, 0, cn, 0, 0, 0, 0, 0, 0},
        {0, 0, 0, -cs, 0, 0, 0, 0, 0, 0, 0, 0, cs, 0, 0, 0, 0, 0},
        {0, 0, 0, 0, -cs, 0, 0, 0, 0, 0, 0, 0, 0, cs, 0, 0, 0, 0},
        {0, 0, 0, 0, 0, -cn, 0, 0, 0, 0, 0, 0, 0, 0, cn, 0, 0, 0},
        {0, 0, 0, 0, 0, 0, -cs, 0, 0, 0, 0, 0, 0, 0, 0, cs, 0, 0},
        {0, 0, 0, 0, 0, 0, 0, -cs, 0, 0, 0, 0, 0, 0, 0, 0, cs, 0},
        {0, 0, 0, 0, 0, 0, 0, 0, -cn, 0, 0, 0, 0, 0, 0, 0, 0, cn},
    });
}

Vector ExpectedStiffnessForceOfLinearTriangularInterfaceElement()
{
    return UblasUtilities::CreateVector({1.0 / 3.0, 5.0 / 6.0, 0.0, 0.0, 0.0, 0.0, -1.0 / 3.0,
                                         -5.0 / 6.0, 0.0, -1.0 / 3.0, -5.0 / 6.0, 0.0, 0.0, 0.0,
                                         0.0, 1.0 / 3.0, 5.0 / 6.0, 0.0});
}

class MockElementWithEffectiveStressVectors : public Element
{
public:
    MockElementWithEffectiveStressVectors(std::size_t                     ElementId,
                                          std::shared_ptr<Geometry<Node>> pGeometry,
                                          Properties::Pointer             pProperties);

    void SetValuesOnIntegrationPoints(const Variable<Vector>&    rVariable,
                                      const std::vector<Vector>& rValues,
                                      const ProcessInfo&) override;
    using Element::SetValuesOnIntegrationPoints;

    void CalculateOnIntegrationPoints(const Variable<Vector>& rVariable,
                                      std::vector<Vector>&    rOutput,
                                      const ProcessInfo&) override;
    using Element::CalculateOnIntegrationPoints;

    IntegrationMethod GetIntegrationMethod() const override;
    void              SetIntegrationMethod(IntegrationMethod CustomIntegrationMethod);

private:
    std::vector<Vector>              mEffectiveStressVectors;
    std::optional<IntegrationMethod> mOptionalCustomIntegrationMethod;
};

MockElementWithEffectiveStressVectors::MockElementWithEffectiveStressVectors(
    std::size_t ElementId, std::shared_ptr<Geometry<Node>> pGeometry, Properties::Pointer pProperties)
    : Element{ElementId, std::move(pGeometry), std::move(pProperties)}
{
}

void MockElementWithEffectiveStressVectors::SetValuesOnIntegrationPoints(const Variable<Vector>& rVariable,
                                                                         const std::vector<Vector>& rValues,
                                                                         const ProcessInfo&)
{
    KRATOS_DEBUG_ERROR_IF_NOT(rVariable == CAUCHY_STRESS_VECTOR)
        << "This mock element can only set effective stress vectors\n";

    mEffectiveStressVectors = rValues;
}

void MockElementWithEffectiveStressVectors::CalculateOnIntegrationPoints(const Variable<Vector>& rVariable,
                                                                         std::vector<Vector>& rOutput,
                                                                         const ProcessInfo&)
{
    KRATOS_DEBUG_ERROR_IF_NOT(rVariable == CAUCHY_STRESS_VECTOR)
        << "This mock element can only calculate effective stress vectors\n";

    rOutput = mEffectiveStressVectors;
}

GeometryData::IntegrationMethod MockElementWithEffectiveStressVectors::GetIntegrationMethod() const
{
    return mOptionalCustomIntegrationMethod.value_or(GetGeometry().GetDefaultIntegrationMethod());
}

void MockElementWithEffectiveStressVectors::SetIntegrationMethod(IntegrationMethod CustomIntegrationMethod)
{
    mOptionalCustomIntegrationMethod = CustomIntegrationMethod;
}

template <typename DerivedElementPtrType>
GlobalPointersVector<Element> MakeElementGlobalPtrContainerWith(const DerivedElementPtrType& rpElement)
{
    auto p_element = Element::Pointer{rpElement};
    return {GlobalPointer<Element>{p_element}};
}

template <typename TConstitutiveLawDimension, typename TElementFactory>
void GeneralizedCouplingContributionTest(TElementFactory&&                           ElementFactory,
                                         const std::vector<CalculationContribution>& rContributions,
                                         IsDiffOrderElement                          DiffOrder,
                                         std::size_t                                 NumberOfUDofs,
                                         std::size_t                                 NumberOfPwDofs,
                                         const Matrix& rExpectedBlockMatrix,
                                         const Vector& rExpectedBlockVector)
{
    // Arrange
    const auto p_properties = std::make_shared<Properties>();
    p_properties->GetValue(CONSTITUTIVE_LAW) = std::make_shared<GeoIncrementalLinearElasticInterfaceLaw>(
        std::make_unique<TConstitutiveLawDimension>());

    p_properties->SetValue(RETENTION_LAW, "VanGenuchtenLaw");
    p_properties->SetValue(SATURATED_SATURATION, 1.0);
    p_properties->SetValue(RESIDUAL_SATURATION, 0.06203);
    p_properties->SetValue(VAN_GENUCHTEN_AIR_ENTRY_PRESSURE, 2.561);
    p_properties->SetValue(VAN_GENUCHTEN_GN, 1.377);
    p_properties->SetValue(GEO_DRAINAGE_TYPE, "FULLY_COUPLED"s);

    Model model;
    auto  interface_element = ElementFactory(model, p_properties, DiffOrder, rContributions);

    // Set nonzero water pressure at each node to ensure coupling code is exercised
    const auto  number_of_nodes_on_side = interface_element.GetGeometry().PointsNumber() / 2;
    const auto  velocity_vector         = array_1d<double, 3>{1.0, 0.5, -0.5};
    std::size_t counter_nodes           = 0;
    for (auto& node : interface_element.GetGeometry()) {
        node.FastGetSolutionStepValue(WATER_PRESSURE) = (counter_nodes < number_of_nodes_on_side) ? 100.0 : 1.0;
        node.FastGetSolutionStepValue(VELOCITY) = velocity_vector * static_cast<double>(counter_nodes) /
                                                  static_cast<double>(number_of_nodes_on_side);
        ++counter_nodes;
    }

    interface_element.Initialize(ProcessInfo{});

    // Act
    Vector actual_right_hand_side;
    Matrix actual_left_hand_side;
    interface_element.CalculateLocalSystem(actual_left_hand_side, actual_right_hand_side, ProcessInfo{});

    // Assert
    ASSERT_EQ(actual_left_hand_side.size1(), NumberOfUDofs + NumberOfPwDofs);
    ASSERT_EQ(actual_left_hand_side.size2(), NumberOfUDofs + NumberOfPwDofs);
    ASSERT_EQ(actual_right_hand_side.size(), NumberOfUDofs + NumberOfPwDofs);

    for (const auto& contribution : rContributions) {
        switch (contribution) {
        case CalculationContribution::UPCoupling:
            Testing::AssertUPBlockMatrixIsNear(actual_left_hand_side, rExpectedBlockMatrix, NumberOfUDofs,
                                               NumberOfPwDofs, Testing::Defaults::relative_tolerance);
            KRATOS_EXPECT_VECTOR_NEAR(actual_right_hand_side, rExpectedBlockVector, Testing::Defaults::relative_tolerance)

            break;
        case CalculationContribution::PUCoupling:
            Testing::AssertPUBlockMatrixIsNear(actual_left_hand_side, rExpectedBlockMatrix, NumberOfUDofs,
                                               NumberOfPwDofs, Testing::Defaults::relative_tolerance);
            Testing::AssertPBlockVectorIsNear(actual_right_hand_side, rExpectedBlockVector, NumberOfUDofs,
                                              NumberOfPwDofs, Testing::Defaults::relative_tolerance);
            break;
        default:
            break;
        }
    }
}

} // namespace

namespace Kratos::Testing
{
using namespace Kratos;

KRATOS_TEST_CASE_IN_SUITE(UPwInterfaceElement_IsAnElement, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    const UPwInterfaceElement element(
        0, std::make_shared<LineInterfaceGeometry2D2Plus2Noded>(CreateNodesFor2Plus2LineInterfaceGeometry()),
        std::make_unique<Line2DInterfaceStressState>(), IsDiffOrderElement::No,
        {CalculationContribution::Stiffness});
    auto p_casted_element = dynamic_cast<const Element*>(&element);
    EXPECT_NE(p_casted_element, nullptr);
}

KRATOS_TEST_CASE_IN_SUITE(UPwLineInterfaceElement_CreatesInstanceWithGeometryInput, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // Arrange
    const UPwInterfaceElement element(
        0, std::make_shared<LineInterfaceGeometry2D2Plus2Noded>(CreateNodesFor2Plus2LineInterfaceGeometry()),
        std::make_unique<Line2DInterfaceStressState>(), IsDiffOrderElement::No,
        {CalculationContribution::Stiffness});
    const auto p_geometry =
        std::make_shared<LineInterfaceGeometry2D2Plus2Noded>(CreateNodesFor2Plus2LineInterfaceGeometry());
    const auto p_properties = std::make_shared<Properties>();

    // Act
    const auto p_created_element = element.Create(1, p_geometry, p_properties);

    // Assert
    EXPECT_NE(p_created_element, nullptr);
    EXPECT_EQ(p_created_element->Id(), 1);
    EXPECT_NE(p_created_element->pGetGeometry(), nullptr);
    EXPECT_NE(p_created_element->pGetProperties(), nullptr);
}

KRATOS_TEST_CASE_IN_SUITE(UPwLineInterfaceElement_CreatesInstanceWithNodeInput, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // Arrange
    const auto nodes        = CreateNodesFor2Plus2LineInterfaceGeometry();
    const auto p_properties = std::make_shared<Properties>();

    // The source element needs to have a geometry, otherwise the version of the
    // Create method with a node input will fail.
    const auto p_geometry = std::make_shared<LineInterfaceGeometry2D2Plus2Noded>(nodes);
    const UPwInterfaceElement element(0, p_geometry, p_properties,
                                      std::make_unique<Line2DInterfaceStressState>(),
                                      IsDiffOrderElement::No, {CalculationContribution::Stiffness});

    // Act
    const auto p_created_element = element.Create(1, nodes, p_properties);

    // Assert
    EXPECT_NE(p_created_element, nullptr);
    EXPECT_EQ(p_created_element->Id(), 1);
    EXPECT_NE(p_created_element->pGetGeometry(), nullptr);
    EXPECT_NE(p_created_element->pGetProperties(), nullptr);
}

KRATOS_TEST_CASE_IN_SUITE(UPwLineInterfaceElement_KeepsUDofsFirstThenPwDofs, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // Arrange
    const auto p_properties = std::make_shared<Properties>();

    Model      model;
    const auto element = CreateHorizontalUnitLength2Plus2NodedLineInterfaceElementWithUPwDofs(
        model, p_properties, IsDiffOrderElement::No, {CalculationContribution::Stiffness});

    // Act
    const auto              dummy_process_info = ProcessInfo{};
    Element::DofsVectorType degrees_of_freedom;
    element.GetDofList(degrees_of_freedom, dummy_process_info);

    // Assert
    constexpr auto expected_number_of_u_dofs  = std::size_t{4 * 2};
    constexpr auto expected_number_of_pw_dofs = std::size_t{4};
    ASSERT_EQ(degrees_of_freedom.size(), expected_number_of_u_dofs + expected_number_of_pw_dofs);
    for (auto i = std::size_t{0}; i < expected_number_of_u_dofs; i += 2) {
        KRATOS_EXPECT_EQ(degrees_of_freedom[i]->GetVariable(), DISPLACEMENT_X);
        KRATOS_EXPECT_EQ(degrees_of_freedom[i + 1]->GetVariable(), DISPLACEMENT_Y);
    }
    for (auto i = std::size_t{0}; i < expected_number_of_pw_dofs; ++i) {
        KRATOS_EXPECT_EQ(degrees_of_freedom[expected_number_of_u_dofs + i]->GetVariable(), WATER_PRESSURE);
    }
}

KRATOS_TEST_CASE_IN_SUITE(UPwLineInterfaceElement_ReturnsTheExpectedEquationIdVector, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // Arrange
    const auto p_properties = std::make_shared<Properties>();

    Model model;
    auto  element = CreateHorizontalUnitLength2Plus2NodedLineInterfaceElementWithUPwDofs(
        model, p_properties, IsDiffOrderElement::No, {CalculationContribution::Stiffness});

    int i = 0;
    for (const auto& node : element.GetGeometry()) {
        ++i;
        node.pGetDof(DISPLACEMENT_X)->SetEquationId(i);

        ++i;
        node.pGetDof(DISPLACEMENT_Y)->SetEquationId(i);

        ++i;
        node.pGetDof(WATER_PRESSURE)->SetEquationId(i);
    }

    // Act
    const auto                    dummy_process_info = ProcessInfo{};
    Element::EquationIdVectorType equation_id_vector;
    element.EquationIdVector(equation_id_vector, dummy_process_info);

    // Assert
    const Element::EquationIdVectorType expected_ids = {1, 2, 4, 5, 7, 8, 10, 11, 3, 6, 9, 12};
    KRATOS_EXPECT_VECTOR_EQ(equation_id_vector, expected_ids)
}

KRATOS_TEST_CASE_IN_SUITE(UPwLineInterfaceElement_LeftHandSideContainsMaterialContributions,
                          KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // Arrange
    constexpr auto normal_stiffness = 20.0;
    constexpr auto shear_stiffness  = 10.0;
    const auto     p_properties =
        CreateElasticMaterialProperties<InterfacePlaneStrain>(normal_stiffness, shear_stiffness);
    p_properties->SetValue(TRANSVERSAL_PERMEABILITY, 5.0E-3);
    p_properties->SetValue(DYNAMIC_VISCOSITY, 2.0E-1);
    p_properties->SetValue(RETENTION_LAW, "SaturatedLaw");
    auto element = CreateAndInitializeElement(
        CreateHorizontalUnitLength2Plus2NodedLineInterfaceElementWithUPwDofs, p_properties,
        IsDiffOrderElement::No, {CalculationContribution::Stiffness, CalculationContribution::Permeability});

    // Act
    Matrix actual_left_hand_side;
    element.CalculateLeftHandSide(actual_left_hand_side, ProcessInfo{});

    // Assert
    constexpr auto number_of_u_dofs  = std::size_t{4 * 2};
    constexpr auto number_of_pw_dofs = std::size_t{4};
    const auto     expected_uu_block_matrix =
        CreateExpectedStiffnessMatrixForHorizontal2Plus2NodedElement(normal_stiffness, shear_stiffness);
    const Matrix expected_up_block_matrix = ZeroMatrix(number_of_u_dofs, number_of_pw_dofs);
    const Matrix expected_pu_block_matrix = ZeroMatrix(number_of_pw_dofs, number_of_u_dofs);
    const auto expected_pp_block_matrix   =
        CreateExpectedPermeabilityMatrixForHorizontal2Plus2NodedElement(0.0125);
    AssertLHSMatrixBlocksAreNear(actual_left_hand_side, expected_uu_block_matrix,
                                 expected_up_block_matrix, expected_pu_block_matrix,
                                 expected_pp_block_matrix, number_of_u_dofs, number_of_pw_dofs);
}

KRATOS_TEST_CASE_IN_SUITE(UPwLineInterfaceElement_LeftHandSideIsScaledByContactSurfacePerimeter,
                          KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // Arrange
    constexpr auto perimeter                = 3.0;
    const auto     calculate_left_hand_side = [perimeter](bool UsePerimeter) {
        constexpr auto normal_stiffness = 20.0;
        constexpr auto shear_stiffness  = 10.0;
        auto           p_properties =
            CreateElasticMaterialProperties<InterfacePlaneStrain>(normal_stiffness, shear_stiffness);
        p_properties->SetValue(TRANSVERSAL_PERMEABILITY, 5.0E-3);
        p_properties->SetValue(DYNAMIC_VISCOSITY, 2.0E-1);
        p_properties->SetValue(RETENTION_LAW, "SaturatedLaw");
        if (UsePerimeter) p_properties->SetValue(GEO_CONTACT_SURFACE_PERIMETER, perimeter);

        Model model;
        auto element = CreateHorizontalUnitLength2Plus2NodedLineInterfaceElementWithUPwDofsAndModifier(
            model, p_properties, IsDiffOrderElement::No,
            {CalculationContribution::Stiffness, CalculationContribution::Permeability},
            std::make_unique<IntegrationCoefficientModifierForInterfaceElement>());
        element.Initialize(ProcessInfo{});

        Matrix result;
        element.CalculateLeftHandSide(result, ProcessInfo{});
        return result;
    };

    // Act
    const auto reference_left_hand_side = calculate_left_hand_side(false);
    const auto scaled_left_hand_side    = calculate_left_hand_side(true);

    // Assert
    const Matrix expected_left_hand_side = perimeter * reference_left_hand_side;
    KRATOS_EXPECT_EQ(scaled_left_hand_side.size1(), reference_left_hand_side.size1());
    KRATOS_EXPECT_MATRIX_NEAR(scaled_left_hand_side, expected_left_hand_side, Defaults::absolute_tolerance);
}

KRATOS_TEST_CASE_IN_SUITE(UPwLineInterfaceElement_LeftHandSideContainsMaterialStiffnessContributions_Rotated,
                          KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // Arrange
    constexpr auto normal_stiffness = 20.0;
    constexpr auto shear_stiffness  = 10.0;
    const auto     p_properties =
        CreateElasticMaterialProperties<InterfacePlaneStrain>(normal_stiffness, shear_stiffness);

    auto element = CreateAndInitializeElement(
        CreateUnitLengthLineInterfaceElementRotatedBy30DegreesWithUPwDoF, p_properties,
        IsDiffOrderElement::No, {CalculationContribution::Stiffness});

    // Act
    Matrix actual_left_hand_side;
    element.CalculateLeftHandSide(actual_left_hand_side, ProcessInfo{});

    // Assert
    constexpr auto number_of_u_dofs  = std::size_t{4 * 2};
    constexpr auto number_of_pw_dofs = std::size_t{4};
    ASSERT_EQ(actual_left_hand_side.size1(), number_of_u_dofs + number_of_pw_dofs);
    ASSERT_EQ(actual_left_hand_side.size2(), number_of_u_dofs + number_of_pw_dofs);

    const auto expected_stiffness_matrix =
        UblasUtilities::CreateMatrix({{6.25, -2.16506351, 0.0, 0.0, -6.25, 2.16506351, 0.0, 0.0},
                                      {-2.16506351, 8.75, 0.0, 0.0, 2.16506351, -8.75, 0.0, 0.0},
                                      {0.0, 0.0, 6.25, -2.16506351, 0.0, 0.0, -6.25, 2.16506351},
                                      {0.0, 0.0, -2.16506351, 8.75, 0.0, 0.0, 2.16506351, -8.75},
                                      {-6.25, 2.16506351, 0.0, 0.0, 6.25, -2.16506351, 0.0, 0.0},
                                      {2.16506351, -8.75, 0.0, 0.0, -2.16506351, 8.75, 0.0, 0.0},
                                      {0.0, 0.0, -6.25, 2.16506351, 0.0, 0.0, 6.25, -2.16506351},
                                      {0.0, 0.0, 2.16506351, -8.75, 0.0, 0.0, -2.16506351, 8.75}});
    KRATOS_EXPECT_MATRIX_RELATIVE_NEAR(
        subrange(actual_left_hand_side, 0, 0 + number_of_u_dofs, 0, 0 + number_of_u_dofs),
        expected_stiffness_matrix, Defaults::relative_tolerance)
    const Matrix expected_up_block_matrix = ZeroMatrix(number_of_u_dofs, number_of_pw_dofs);
    AssertUPBlockMatrixIsNear(actual_left_hand_side, expected_up_block_matrix, number_of_u_dofs, number_of_pw_dofs);
    const Matrix expected_pu_block_matrix = ZeroMatrix(number_of_pw_dofs, number_of_u_dofs);
    AssertPUBlockMatrixIsNear(actual_left_hand_side, expected_pu_block_matrix, number_of_u_dofs, number_of_pw_dofs);
    const Matrix expected_pp_block_matrix = ZeroMatrix(number_of_pw_dofs, number_of_pw_dofs);
    AssertPPBlockMatrixIsNear(actual_left_hand_side, expected_pp_block_matrix, number_of_u_dofs, number_of_pw_dofs);
}

KRATOS_TEST_CASE_IN_SUITE(UPwLineInterfaceElement_RightHandSideEqualsMinusInternalForceVector,
                          KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // Arrange
    constexpr auto normal_stiffness = 20.0;
    constexpr auto shear_stiffness  = 10.0;
    const auto     p_properties =
        CreateElasticMaterialProperties<InterfacePlaneStrain>(normal_stiffness, shear_stiffness);
    p_properties->SetValue(TRANSVERSAL_PERMEABILITY, 5.0E-3);
    p_properties->SetValue(DYNAMIC_VISCOSITY, 2.0E-1);
    p_properties->SetValue(RETENTION_LAW, "SaturatedLaw");

    const auto prescribed_displacements = PrescribedBoundedArrays{
        {2, array_1d<double, 3>{0.2, 0.5, 0.0}}, {3, array_1d<double, 3>{0.2, 0.5, 0.0}}};
    const auto prescribed_water_pressures = PrescribedScalars{{2, 20.0}, {3, 20.0}};
    auto       element                    = CreateAndInitializeElement(
        CreateHorizontalUnitLength2Plus2NodedLineInterfaceElementWithUPwDofs, p_properties,
        IsDiffOrderElement::No, {CalculationContribution::Stiffness, CalculationContribution::Permeability},
        prescribed_displacements, prescribed_water_pressures);

    // Act
    Vector actual_right_hand_side;
    element.CalculateRightHandSide(actual_right_hand_side, ProcessInfo{});

    // Assert
    constexpr auto number_of_u_dofs  = std::size_t{4 * 2};
    constexpr auto number_of_pw_dofs = std::size_t{4};
    const auto     expected_stiffness_force =
        UblasUtilities::CreateVector({1.0, 5.0, 1.0, 5.0, -1.0, -5.0, -1.0, -5.0});
    const auto expected_permeability_flow = UblasUtilities::CreateVector({-0.25, -0.25, 0.25, 0.25});
    AssertRHSVectorBlocksAreNear(actual_right_hand_side, expected_stiffness_force,
                                 expected_permeability_flow, number_of_u_dofs, number_of_pw_dofs);

    // Act
    Vector actual_external_forces_vector;
    element.Calculate(EXTERNAL_FORCES_VECTOR, actual_external_forces_vector, ProcessInfo{});

    // Assert
    Vector expected_u_block_vector = ZeroVector(number_of_u_dofs);
    Vector expected_p_block_vector = ZeroVector(number_of_pw_dofs);
    AssertRHSVectorBlocksAreNear(actual_external_forces_vector, expected_u_block_vector,
                                 expected_p_block_vector, number_of_u_dofs, number_of_pw_dofs);

    // Act
    Vector actual_internal_forces_vector;
    element.Calculate(INTERNAL_FORCES_VECTOR, actual_internal_forces_vector, ProcessInfo{});

    // Assert
    expected_u_block_vector = Vector{-1.0 * expected_stiffness_force};
    // expected_p_block_vector = Vector{-1.0 * expected_permeability_flow}; this is the desired answer. needs implementation.
    expected_p_block_vector = Vector{0.0 * expected_permeability_flow};
    AssertRHSVectorBlocksAreNear(actual_internal_forces_vector, expected_u_block_vector,
                                 expected_p_block_vector, number_of_u_dofs, number_of_pw_dofs);
}

KRATOS_TEST_CASE_IN_SUITE(UPwLineInterfaceElement_RightHandSideEqualsMinusInternalForceVector_Rotated,
                          KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // Arrange
    constexpr auto normal_stiffness = 20.0;
    constexpr auto shear_stiffness  = 10.0;
    const auto     p_properties =
        CreateElasticMaterialProperties<InterfacePlaneStrain>(normal_stiffness, shear_stiffness);

    const auto prescribed_displacements =
        PrescribedBoundedArrays{{2, array_1d<double, 3>{-0.07679492, 0.5330127, 0.0}},
                                {3, array_1d<double, 3>{-0.07679492, 0.5330127, 0.0}}};
    auto element = CreateAndInitializeElement(
        CreateUnitLengthLineInterfaceElementRotatedBy30DegreesWithUPwDoF, p_properties,
        IsDiffOrderElement::No, {CalculationContribution::Stiffness}, prescribed_displacements);

    // Act
    Vector actual_right_hand_side;
    element.CalculateRightHandSide(actual_right_hand_side, ProcessInfo{});

    // Assert
    constexpr auto number_of_u_dofs  = std::size_t{4 * 2};
    constexpr auto number_of_pw_dofs = std::size_t{4};
    ASSERT_EQ(actual_right_hand_side.size(), number_of_u_dofs + number_of_pw_dofs);

    auto expected_stiffness_force = UblasUtilities::CreateVector(
        {-1.6339746, 4.83012702, -1.6339746, 4.83012702, 1.6339746, -4.83012702, 1.6339746, -4.83012702});
    KRATOS_EXPECT_VECTOR_RELATIVE_NEAR(subrange(actual_right_hand_side, 0, 0 + number_of_u_dofs),
                                       expected_stiffness_force, Defaults::relative_tolerance)
    const Vector expected_p_block_vector = ZeroVector(number_of_pw_dofs);
    AssertPBlockVectorIsNear(actual_right_hand_side, expected_p_block_vector, number_of_u_dofs, number_of_pw_dofs);
}

KRATOS_TEST_CASE_IN_SUITE(GetInitializedConstitutiveLawsAfterElementInitialization, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // Arrange
    const auto p_properties = std::make_shared<Properties>();
    p_properties->SetValue(GEO_DRAINAGE_TYPE, "FULLY_COUPLED"s);
    p_properties->GetValue(CONSTITUTIVE_LAW) =
        std::make_shared<GeoIncrementalLinearElasticInterfaceLaw>(std::make_unique<InterfacePlaneStrain>());

    auto element = CreateAndInitializeElement(
        CreateHorizontalUnitLength2Plus2NodedLineInterfaceElementWithUPwDofs, p_properties,
        IsDiffOrderElement::No, {CalculationContribution::Stiffness});
    // Act
    auto constitutive_laws = std::vector<ConstitutiveLaw::Pointer>{};
    element.CalculateOnIntegrationPoints(CONSTITUTIVE_LAW, constitutive_laws, ProcessInfo{});

    // Assert
    KRATOS_EXPECT_EQ(constitutive_laws.size(), 2);
    for (const auto& p_law : constitutive_laws) {
        KRATOS_EXPECT_NE(p_law.get(), nullptr);
        // Constitutive laws must have been cloned
        KRATOS_EXPECT_NE(p_law.get(), p_properties->GetValue(CONSTITUTIVE_LAW).get());
    }
}

KRATOS_TEST_CASE_IN_SUITE(UPwInterfaceElement_HasCorrectNumberOfConstitutiveLawsAfterMultipleInitializations,
                          KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // Arrange
    const auto p_properties = std::make_shared<Properties>();
    p_properties->SetValue(GEO_DRAINAGE_TYPE, "FULLY_COUPLED"s);
    p_properties->GetValue(CONSTITUTIVE_LAW) =
        std::make_shared<GeoIncrementalLinearElasticInterfaceLaw>(std::make_unique<InterfacePlaneStrain>());

    Model model;
    auto  element = CreateHorizontalUnitLength2Plus2NodedLineInterfaceElementWithUPwDofs(
        model, p_properties, IsDiffOrderElement::No, {CalculationContribution::Stiffness});

    const auto dummy_process_info = ProcessInfo{};

    // Multiple initializations emulate a multi-stage simulation
    element.Initialize(dummy_process_info);
    element.Initialize(dummy_process_info);
    element.Initialize(dummy_process_info);

    // Assert
    auto constitutive_laws = std::vector<ConstitutiveLaw::Pointer>{};
    element.CalculateOnIntegrationPoints(CONSTITUTIVE_LAW, constitutive_laws, dummy_process_info);
    KRATOS_EXPECT_EQ(constitutive_laws.size(), 2);
}

KRATOS_TEST_CASE_IN_SUITE(UPwLineInterfaceElement_ReturnsExpectedLeftAndRightHandSide, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // Arrange
    constexpr auto normal_stiffness = 20.0;
    constexpr auto shear_stiffness  = 10.0;
    const auto     p_properties =
        CreateElasticMaterialProperties<InterfacePlaneStrain>(normal_stiffness, shear_stiffness);

    const auto second_side_displacement = array_1d<double, 3>{0.2, 0.5, 0.0};
    const auto prescribed_displacements =
        PrescribedBoundedArrays{{2, second_side_displacement}, {3, second_side_displacement}};
    auto element = CreateAndInitializeElement(
        CreateHorizontalUnitLength2Plus2NodedLineInterfaceElementWithUPwDofs, p_properties,
        IsDiffOrderElement::No, {CalculationContribution::Stiffness}, prescribed_displacements);

    // Act
    Vector actual_right_hand_side;
    Matrix actual_left_hand_side;
    element.CalculateLocalSystem(actual_left_hand_side, actual_right_hand_side, ProcessInfo{});

    // Assert
    constexpr auto number_of_u_dofs  = std::size_t{4 * 2};
    constexpr auto number_of_pw_dofs = std::size_t{4};
    const auto     expected_uu_block_matrix =
        CreateExpectedStiffnessMatrixForHorizontal2Plus2NodedElement(normal_stiffness, shear_stiffness);
    const Matrix expected_up_block_matrix = ZeroMatrix(number_of_u_dofs, number_of_pw_dofs);
    const Matrix expected_pu_block_matrix = ZeroMatrix(number_of_pw_dofs, number_of_u_dofs);
    const Matrix expected_pp_block_matrix = ZeroMatrix(number_of_pw_dofs, number_of_pw_dofs);
    AssertLHSMatrixBlocksAreNear(actual_left_hand_side, expected_uu_block_matrix,
                                 expected_up_block_matrix, expected_pu_block_matrix,
                                 expected_pp_block_matrix, number_of_u_dofs, number_of_pw_dofs);

    const auto expected_u_block_vector =
        UblasUtilities::CreateVector({1.0, 5.0, 1.0, 5.0, -1.0, -5.0, -1.0, -5.0});
    const Vector expected_p_block_vector = ZeroVector(number_of_pw_dofs);
    AssertRHSVectorBlocksAreNear(actual_right_hand_side, expected_u_block_vector,
                                 expected_p_block_vector, number_of_u_dofs, number_of_pw_dofs);
}

KRATOS_TEST_CASE_IN_SUITE(UPwLineInterfaceElement_CalculateRelativeDisplacementVector, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // Arrange
    constexpr auto normal_stiffness = 20.0;
    constexpr auto shear_stiffness  = 10.0;
    const auto     p_properties =
        CreateElasticMaterialProperties<InterfacePlaneStrain>(normal_stiffness, shear_stiffness);

    const auto second_side_displacement = array_1d<double, 3>{-0.07679492, 0.5330127, 0.0};
    const auto prescribed_displacements =
        PrescribedBoundedArrays{{2, second_side_displacement}, {3, second_side_displacement}};
    auto element = CreateAndInitializeElement(
        CreateUnitLengthLineInterfaceElementRotatedBy30DegreesWithUPwDoF, p_properties,
        IsDiffOrderElement::No, {CalculationContribution::Stiffness}, prescribed_displacements);

    // Act
    std::vector<Vector> relative_displacements_at_integration_points;
    element.CalculateOnIntegrationPoints(GEO_RELATIVE_DISPLACEMENT_VECTOR,
                                         relative_displacements_at_integration_points, ProcessInfo{});

    // Assert
    auto expected_relative_displacement = UblasUtilities::CreateVector({0.5, 0.2});
    KRATOS_EXPECT_EQ(relative_displacements_at_integration_points.size(), 2);
    for (const auto& r_relative_displacement : relative_displacements_at_integration_points) {
        KRATOS_EXPECT_VECTOR_RELATIVE_NEAR(r_relative_displacement, expected_relative_displacement,
                                           Defaults::relative_tolerance)
    }
}

KRATOS_TEST_CASE_IN_SUITE(UPwLineInterfaceElement_CalculateEffectiveTractionVector, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // Arrange
    constexpr auto normal_stiffness = 20.0;
    constexpr auto shear_stiffness  = 10.0;
    const auto     p_properties =
        CreateElasticMaterialProperties<InterfacePlaneStrain>(normal_stiffness, shear_stiffness);
    const auto second_side_displacement = array_1d<double, 3>{-0.07679492, 0.5330127, 0.0};
    const auto prescribed_displacements =
        PrescribedBoundedArrays{{2, second_side_displacement}, {3, second_side_displacement}};
    auto element = CreateAndInitializeElement(
        CreateUnitLengthLineInterfaceElementRotatedBy30DegreesWithUPwDoF, p_properties,
        IsDiffOrderElement::No, {CalculationContribution::Stiffness}, prescribed_displacements);

    // Act
    std::vector<Vector> tractions_at_integration_points;
    element.CalculateOnIntegrationPoints(GEO_EFFECTIVE_TRACTION_VECTOR,
                                         tractions_at_integration_points, ProcessInfo{});

    // Assert
    auto expected_traction = UblasUtilities::CreateVector({10.0, 2.0});
    KRATOS_EXPECT_EQ(tractions_at_integration_points.size(), 2);
    for (const auto& r_traction : tractions_at_integration_points) {
        KRATOS_EXPECT_VECTOR_RELATIVE_NEAR(r_traction, expected_traction, Defaults::relative_tolerance)
    }
}

KRATOS_TEST_CASE_IN_SUITE(UPwLineInterfaceElement_3Plus3NodedElement_ReturnsExpectedLeftAndRightHandSide,
                          KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // Arrange
    constexpr auto normal_stiffness = 20.0;
    constexpr auto shear_stiffness  = 10.0;
    const auto     p_properties =
        CreateElasticMaterialProperties<InterfacePlaneStrain>(normal_stiffness, shear_stiffness);
    const auto second_side_displacement = array_1d<double, 3>{0.2, 0.5, 0.0};
    const auto prescribed_displacements = PrescribedBoundedArrays{
        {3, second_side_displacement}, {4, second_side_displacement}, {5, second_side_displacement}};

    auto element = CreateAndInitializeElement(
        CreateHorizontalUnitLength3Plus3NodedLineInterfaceElementWithUPwDoF, p_properties,
        IsDiffOrderElement::No, {CalculationContribution::Stiffness}, prescribed_displacements);

    // Act
    Vector actual_right_hand_side;
    Matrix actual_left_hand_side;
    element.CalculateLocalSystem(actual_left_hand_side, actual_right_hand_side, ProcessInfo{});

    // Assert
    constexpr auto number_of_u_dofs  = std::size_t{6 * 2};
    constexpr auto number_of_pw_dofs = std::size_t{6};
    ASSERT_EQ(actual_left_hand_side.size1(), number_of_u_dofs + number_of_pw_dofs);
    ASSERT_EQ(actual_left_hand_side.size2(), number_of_u_dofs + number_of_pw_dofs);
    ASSERT_EQ(actual_right_hand_side.size(), number_of_u_dofs + number_of_pw_dofs);

    constexpr auto cs                       = shear_stiffness / 6.0;
    constexpr auto cn                       = normal_stiffness / 6.0;
    const auto     expected_uu_block_matrix = UblasUtilities::CreateMatrix(
        {{cs, 0.0, 0.0, 0.0, 0.0, 0.0, -cs, 0.0, 0.0, 0.0, 0.0, 0.0},
             {0.0, cn, 0.0, 0.0, 0.0, 0.0, 0.0, -cn, 0.0, 0.0, 0.0, 0.0},
             {0.0, 0.0, cs, 0.0, 0.0, 0.0, 0.0, 0.0, -cs, 0.0, 0.0, 0.0},
             {0.0, 0.0, 0.0, cn, 0.0, 0.0, 0.0, 0.0, 0.0, -cn, 0.0, 0.0},
             {0.0, 0.0, 0.0, 0.0, 4.0 * cs, 0.0, 0.0, 0.0, 0.0, 0.0, -4.0 * cs, 0.0},
             {0.0, 0.0, 0.0, 0.0, 0.0, 4.0 * cn, 0.0, 0.0, 0.0, 0.0, 0.0, -4.0 * cn},
             {-cs, 0.0, 0.0, 0.0, 0.0, 0.0, cs, 0.0, 0.0, 0.0, 0.0, 0.0},
             {0.0, -cn, 0.0, 0.0, 0.0, 0.0, 0.0, cn, 0.0, 0.0, 0.0, 0.0},
             {0.0, 0.0, -cs, 0.0, 0.0, 0.0, 0.0, 0.0, cs, 0.0, 0.0, 0.0},
             {0.0, 0.0, 0.0, -cn, 0.0, 0.0, 0.0, 0.0, 0.0, cn, 0.0, 0.0},
             {0.0, 0.0, 0.0, 0.0, -4.0 * cs, 0.0, 0.0, 0.0, 0.0, 0.0, 4.0 * cs, 0.0},
             {0.0, 0.0, 0.0, 0.0, 0.0, -4.0 * cn, 0.0, 0.0, 0.0, 0.0, 0.0, 4.0 * cn}});
    const Matrix expected_up_block_matrix = ZeroMatrix(number_of_u_dofs, number_of_pw_dofs);
    const Matrix expected_pu_block_matrix = ZeroMatrix(number_of_pw_dofs, number_of_u_dofs);
    const Matrix expected_pp_block_matrix = ZeroMatrix(number_of_pw_dofs, number_of_pw_dofs);
    AssertLHSMatrixBlocksAreNear(actual_left_hand_side, expected_uu_block_matrix,
                                 expected_up_block_matrix, expected_pu_block_matrix,
                                 expected_pp_block_matrix, number_of_u_dofs, number_of_pw_dofs);

    const auto expected_u_block_vector = UblasUtilities::CreateVector(
        {1.0 / 3.0, 5.0 / 3.0, 1.0 / 3.0, 5.0 / 3.0, 4.0 / 3.0, 20.0 / 3.0, -1.0 / 3.0, -5.0 / 3.0,
         -1.0 / 3.0, -5.0 / 3.0, -4.0 / 3.0, -20.0 / 3.0});
    const Vector expected_p_block_vector = ZeroVector(number_of_pw_dofs);
    AssertRHSVectorBlocksAreNear(actual_right_hand_side, expected_u_block_vector,
                                 expected_p_block_vector, number_of_u_dofs, number_of_pw_dofs);
}

KRATOS_TEST_CASE_IN_SUITE(UPwTriangleInterfaceElement_CreatesInstanceWithGeometryInput,
                          KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // Arrange
    const UPwInterfaceElement element(
        0, std::make_shared<TriangleInterfaceGeometry3D3Plus3Noded>(CreateNodesFor3Plus3SurfaceInterfaceGeometry()),
        std::make_unique<SurfaceInterfaceStressState>(), IsDiffOrderElement::No,
        {CalculationContribution::Stiffness});
    const auto p_geometry = std::make_shared<TriangleInterfaceGeometry3D3Plus3Noded>(
        CreateNodesFor3Plus3SurfaceInterfaceGeometry());
    const auto p_properties = std::make_shared<Properties>();

    // Act
    const auto p_created_element = element.Create(1, p_geometry, p_properties);

    // Assert
    EXPECT_NE(p_created_element, nullptr);
    EXPECT_EQ(p_created_element->Id(), 1);
    EXPECT_NE(p_created_element->pGetGeometry(), nullptr);
    EXPECT_NE(p_created_element->pGetProperties(), nullptr);
}

KRATOS_TEST_CASE_IN_SUITE(UPwTriangleInterfaceElement_CreatesInstanceWithNodeInput, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // Arrange
    const auto nodes        = CreateNodesFor3Plus3SurfaceInterfaceGeometry();
    const auto p_properties = std::make_shared<Properties>();

    // The source element needs to have a geometry, otherwise the version of the
    // Create method with a node input will fail.
    const auto p_geometry = std::make_shared<TriangleInterfaceGeometry3D3Plus3Noded>(nodes);
    const UPwInterfaceElement element(0, p_geometry, p_properties,
                                      std::make_unique<SurfaceInterfaceStressState>(),
                                      IsDiffOrderElement::No, {CalculationContribution::Stiffness});

    // Act
    const auto p_created_element = element.Create(1, nodes, p_properties);

    // Assert
    EXPECT_NE(p_created_element, nullptr);
    EXPECT_EQ(p_created_element->Id(), 1);
    EXPECT_NE(p_created_element->pGetGeometry(), nullptr);
    EXPECT_NE(p_created_element->pGetProperties(), nullptr);
}

KRATOS_TEST_CASE_IN_SUITE(UPwTriangleInterfaceElement_ReturnsTheExpectedDoFList, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // Arrange
    const auto p_properties = std::make_shared<Properties>();

    Model      model;
    const auto element = CreateHorizontal3Plus3NodedTriangleInterfaceElementWithUPwDofs(
        model, p_properties, IsDiffOrderElement::No, {CalculationContribution::Stiffness});

    // Act
    const auto              dummy_process_info = ProcessInfo{};
    Element::DofsVectorType degrees_of_freedom;
    element.GetDofList(degrees_of_freedom, dummy_process_info);

    // Assert
    constexpr auto number_of_u_dofs  = std::size_t{6 * 3};
    constexpr auto number_of_pw_dofs = std::size_t{6};
    ASSERT_EQ(degrees_of_freedom.size(), number_of_u_dofs + number_of_pw_dofs);
    for (auto i = std::size_t{0}; i < number_of_u_dofs; i += 3) {
        KRATOS_EXPECT_EQ(degrees_of_freedom[i]->GetVariable(), DISPLACEMENT_X);
        KRATOS_EXPECT_EQ(degrees_of_freedom[i + 1]->GetVariable(), DISPLACEMENT_Y);
        KRATOS_EXPECT_EQ(degrees_of_freedom[i + 2]->GetVariable(), DISPLACEMENT_Z);
    }
    for (auto i = std::size_t{0}; i < number_of_pw_dofs; ++i) {
        KRATOS_EXPECT_EQ(degrees_of_freedom[i + number_of_u_dofs]->GetVariable(), WATER_PRESSURE);
    }
}

KRATOS_TEST_CASE_IN_SUITE(UPwTriangleInterfaceElement_ReturnsTheExpectedEquationIdVector,
                          KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // Arrange
    const auto p_properties = std::make_shared<Properties>();

    Model model;
    auto  element = CreateHorizontal3Plus3NodedTriangleInterfaceElementWithUPwDofs(
        model, p_properties, IsDiffOrderElement::No, {CalculationContribution::Stiffness});

    int i = 0;
    for (const auto& node : element.GetGeometry()) {
        ++i;
        node.pGetDof(DISPLACEMENT_X)->SetEquationId(i);

        ++i;
        node.pGetDof(DISPLACEMENT_Y)->SetEquationId(i);

        ++i;
        node.pGetDof(DISPLACEMENT_Z)->SetEquationId(i);

        ++i;
        node.pGetDof(WATER_PRESSURE)->SetEquationId(i);
    }

    // Act
    const auto                    dummy_process_info = ProcessInfo{};
    Element::EquationIdVectorType equation_id_vector;
    element.EquationIdVector(equation_id_vector, dummy_process_info);

    // Assert
    const Element::EquationIdVectorType expected_ids = {
        1, 2, 3, 5, 6, 7, 9, 10, 11, 13, 14, 15, 17, 18, 19, 21, 22, 23, 4, 8, 12, 16, 20, 24};
    KRATOS_EXPECT_VECTOR_EQ(equation_id_vector, expected_ids)
}

KRATOS_TEST_CASE_IN_SUITE(UPwTriangleInterfaceElement_LeftHandSideContainsMaterialStiffnessContributions,
                          KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // Arrange
    constexpr auto normal_stiffness = 20.0;
    constexpr auto shear_stiffness  = 10.0;
    const auto     p_properties = CreateElasticMaterialProperties<InterfaceThreeDimensionalSurface>(
        normal_stiffness, shear_stiffness);

    auto element = CreateAndInitializeElement(
        CreateHorizontal3Plus3NodedTriangleInterfaceElementWithUPwDofs, p_properties,
        IsDiffOrderElement::No, {CalculationContribution::Stiffness});

    // Act
    Matrix actual_left_hand_side;
    element.CalculateLeftHandSide(actual_left_hand_side, ProcessInfo{});

    // Assert
    constexpr auto number_of_u_dofs  = std::size_t{6 * 3};
    constexpr auto number_of_pw_dofs = std::size_t{6};
    const Matrix expected_uu_block_matrix = ExpectedStiffnessMatrixOfLinearTriangularInterfaceElement();
    const Matrix expected_up_block_matrix = ZeroMatrix(number_of_u_dofs, number_of_pw_dofs);
    const Matrix expected_pu_block_matrix = ZeroMatrix(number_of_pw_dofs, number_of_u_dofs);
    const Matrix expected_pp_block_matrix = ZeroMatrix(number_of_pw_dofs, number_of_pw_dofs);
    AssertLHSMatrixBlocksAreNear(actual_left_hand_side, expected_uu_block_matrix,
                                 expected_up_block_matrix, expected_pu_block_matrix,
                                 expected_pp_block_matrix, number_of_u_dofs, number_of_pw_dofs);
}

KRATOS_TEST_CASE_IN_SUITE(UPwTriangleInterfaceElement_LeftHandSideContainsMaterialStiffnessContributions_Rotated,
                          KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // Arrange
    constexpr auto normal_stiffness = 20.0;
    constexpr auto shear_stiffness  = 10.0;
    const auto     p_properties = CreateElasticMaterialProperties<InterfaceThreeDimensionalSurface>(
        normal_stiffness, shear_stiffness);

    auto element = CreateAndInitializeElement(CreateTriangleInterfaceElementRotatedBy30DegreesWithUPwDoF,
                                              p_properties, IsDiffOrderElement::No,
                                              {CalculationContribution::Stiffness});

    // Act
    Matrix actual_left_hand_side;
    element.CalculateLeftHandSide(actual_left_hand_side, ProcessInfo{});

    // Assert
    constexpr auto number_of_u_dofs  = std::size_t{6 * 3};
    constexpr auto number_of_pw_dofs = std::size_t{6};
    // Since the rotation is about the z-axis (the normal of the triangle) and the two shear
    // stiffness values are equal, the stiffness matrix is equal to the stiffness matrix of a
    // non-rotated surface interface element.
    const Matrix expected_uu_block_matrix = ExpectedStiffnessMatrixOfLinearTriangularInterfaceElement();
    const Matrix expected_up_block_matrix = ZeroMatrix(number_of_u_dofs, number_of_pw_dofs);
    const Matrix expected_pu_block_matrix = ZeroMatrix(number_of_pw_dofs, number_of_u_dofs);
    const Matrix expected_pp_block_matrix = ZeroMatrix(number_of_pw_dofs, number_of_pw_dofs);
    AssertLHSMatrixBlocksAreNear(actual_left_hand_side, expected_uu_block_matrix,
                                 expected_up_block_matrix, expected_pu_block_matrix,
                                 expected_pp_block_matrix, number_of_u_dofs, number_of_pw_dofs);
}

KRATOS_TEST_CASE_IN_SUITE(UPwTriangleInterfaceElement_LeftHandSideContainsMaterialStiffnessContributions_RotatedAboutYAxis,
                          KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // Arrange
    constexpr auto normal_stiffness = 20.0;
    constexpr auto shear_stiffness  = 10.0;
    const auto     p_properties = CreateElasticMaterialProperties<InterfaceThreeDimensionalSurface>(
        normal_stiffness, shear_stiffness);

    auto element = CreateAndInitializeElement(
        CreateTriangleInterfaceElementRotatedBy30DegreesAboutYAxisWithUPwDoF, p_properties,
        IsDiffOrderElement::No, {CalculationContribution::Stiffness});

    // Act
    Matrix actual_left_hand_side;
    element.CalculateLeftHandSide(actual_left_hand_side, ProcessInfo{});

    // Assert
    constexpr auto number_of_u_dofs  = std::size_t{6 * 3};
    constexpr auto number_of_pw_dofs = std::size_t{6};
    ASSERT_EQ(actual_left_hand_side.size1(), number_of_u_dofs + number_of_pw_dofs);
    ASSERT_EQ(actual_left_hand_side.size2(), number_of_u_dofs + number_of_pw_dofs);

    const auto expected_uu_block_matrix = UblasUtilities::CreateMatrix(
        {{2.083333333333333, 0, 0.72168783648703216, 0, 0, 0, 0, 0, 0, -2.083333333333333, 0,
          -0.72168783648703216, 0, 0, 0, 0, 0, 0},
         {0, 1.6666666666666661, 0, 0, 0, 0, 0, 0, 0, 0, -1.6666666666666661, 0, 0, 0, 0, 0, 0, 0},
         {0.72168783648703216, 0, 2.9166666666666661, 0, 0, 0, 0, 0, 0, -0.72168783648703216, 0,
          -2.9166666666666661, 0, 0, 0, 0, 0, 0},
         {0, 0, 0, 2.083333333333333, 0, 0.72168783648703216, 0, 0, 0, 0, 0, 0, -2.083333333333333,
          0, -0.72168783648703216, 0, 0, 0},
         {0, 0, 0, 0, 1.6666666666666661, 0, 0, 0, 0, 0, 0, 0, 0, -1.6666666666666661, 0, 0, 0, 0},
         {0, 0, 0, 0.72168783648703216, 0, 2.9166666666666661, 0, 0, 0, 0, 0, 0,
          -0.72168783648703216, 0, -2.9166666666666661, 0, 0, 0},
         {0, 0, 0, 0, 0, 0, 2.083333333333333, 0, 0.72168783648703216, 0, 0, 0, 0, 0, 0,
          -2.083333333333333, 0, -0.72168783648703216},
         {0, 0, 0, 0, 0, 0, 0, 1.6666666666666661, 0, 0, 0, 0, 0, 0, 0, 0, -1.6666666666666661, 0},
         {0, 0, 0, 0, 0, 0, 0.72168783648703216, 0, 2.9166666666666661, 0, 0, 0, 0, 0, 0,
          -0.72168783648703216, 0, -2.9166666666666661},
         {-2.083333333333333, 0, -0.72168783648703216, 0, 0, 0, 0, 0, 0, 2.083333333333333, 0,
          0.72168783648703216, 0, 0, 0, 0, 0, 0},
         {0, -1.6666666666666661, 0, 0, 0, 0, 0, 0, 0, 0, 1.6666666666666661, 0, 0, 0, 0, 0, 0, 0},
         {-0.72168783648703216, 0, -2.9166666666666661, 0, 0, 0, 0, 0, 0, 0.72168783648703216, 0,
          2.9166666666666661, 0, 0, 0, 0, 0, 0},
         {0, 0, 0, -2.083333333333333, 0, -0.72168783648703216, 0, 0, 0, 0, 0, 0, 2.083333333333333,
          0, 0.72168783648703216, 0, 0, 0},
         {0, 0, 0, 0, -1.6666666666666661, 0, 0, 0, 0, 0, 0, 0, 0, 1.6666666666666661, 0, 0, 0, 0},
         {0, 0, 0, -0.72168783648703216, 0, -2.9166666666666661, 0, 0, 0, 0, 0, 0,
          0.72168783648703216, 0, 2.9166666666666661, 0, 0, 0},
         {0, 0, 0, 0, 0, 0, -2.083333333333333, 0, -0.72168783648703216, 0, 0, 0, 0, 0, 0,
          2.083333333333333, 0, 0.72168783648703216},
         {0, 0, 0, 0, 0, 0, 0, -1.6666666666666661, 0, 0, 0, 0, 0, 0, 0, 0, 1.6666666666666661, 0},
         {0, 0, 0, 0, 0, 0, -0.72168783648703216, 0, -2.9166666666666661, 0, 0, 0, 0, 0, 0,
          0.72168783648703216, 0, 2.9166666666666661}});
    const Matrix expected_up_block_matrix = ZeroMatrix(number_of_u_dofs, number_of_pw_dofs);
    const Matrix expected_pu_block_matrix = ZeroMatrix(number_of_pw_dofs, number_of_u_dofs);
    const Matrix expected_pp_block_matrix = ZeroMatrix(number_of_pw_dofs, number_of_pw_dofs);
    AssertLHSMatrixBlocksAreNear(actual_left_hand_side, expected_uu_block_matrix,
                                 expected_up_block_matrix, expected_pu_block_matrix,
                                 expected_pp_block_matrix, number_of_u_dofs, number_of_pw_dofs);
}

KRATOS_TEST_CASE_IN_SUITE(UPwTriangleInterfaceElement_RightHandSideEqualsMinusInternalForceVector,
                          KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // Arrange
    constexpr auto normal_stiffness = 20.0;
    constexpr auto shear_stiffness  = 10.0;
    const auto     p_properties = CreateElasticMaterialProperties<InterfaceThreeDimensionalSurface>(
        normal_stiffness, shear_stiffness);

    const auto prescribed_displacements = PrescribedBoundedArrays{
        {2, array_1d<double, 3>{0.2, 0.5, 0.0}}, {3, array_1d<double, 3>{0.2, 0.5, 0.0}}};
    auto element = CreateAndInitializeElement(
        CreateHorizontal3Plus3NodedTriangleInterfaceElementWithUPwDofs, p_properties,
        IsDiffOrderElement::No, {CalculationContribution::Stiffness}, prescribed_displacements);

    // Act
    Vector actual_right_hand_side;
    element.CalculateRightHandSide(actual_right_hand_side, ProcessInfo{});

    // Assert
    constexpr auto number_of_u_dofs      = std::size_t{6 * 3};
    constexpr auto number_of_pw_dofs     = std::size_t{6};
    const auto expected_u_block_vector   = ExpectedStiffnessForceOfLinearTriangularInterfaceElement();
    const Vector expected_p_block_vector = ZeroVector(number_of_pw_dofs);
    AssertRHSVectorBlocksAreNear(actual_right_hand_side, expected_u_block_vector,
                                 expected_p_block_vector, number_of_u_dofs, number_of_pw_dofs);
}

KRATOS_TEST_CASE_IN_SUITE(UPwTriangleInterfaceElement_RightHandSideEqualsMinusInternalForceVector_Rotated,
                          KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // Arrange
    constexpr auto normal_stiffness = 20.0;
    constexpr auto shear_stiffness  = 10.0;
    const auto     p_properties = CreateElasticMaterialProperties<InterfaceThreeDimensionalSurface>(
        normal_stiffness, shear_stiffness);

    const auto prescribed_displacements =
        PrescribedBoundedArrays{{3, array_1d<double, 3>{1.0, 2.0, 3.0}},
                                {4, array_1d<double, 3>{1.0, 2.0, 3.0}},
                                {5, array_1d<double, 3>{1.0, 2.0, 3.0}}};
    auto element = CreateAndInitializeElement(
        CreateTriangleInterfaceElementRotatedBy30DegreesWithUPwDoF, p_properties,
        IsDiffOrderElement::No, {CalculationContribution::Stiffness}, prescribed_displacements);

    // Act
    Vector actual_right_hand_side;
    element.CalculateRightHandSide(actual_right_hand_side, ProcessInfo{});

    // Assert
    constexpr auto number_of_u_dofs  = std::size_t{6 * 3};
    constexpr auto number_of_pw_dofs = std::size_t{6};
    ASSERT_EQ(actual_right_hand_side.size(), number_of_u_dofs + number_of_pw_dofs);

    const auto expected_u_block_vector   = UblasUtilities::CreateVector(
        {5.0 / 3.0, 10.0 / 3.0, 10, 5.0 / 3.0, 10.0 / 3.0, 10, 5.0 / 3.0, 10.0 / 3.0, 10.0, -5.0 / 3.0,
         -10.0 / 3.0, -10.0, -5.0 / 3.0, -10.0 / 3.0, -10, -5.0 / 3.0, -10.0 / 3.0, -10.0});
    const Vector expected_p_block_vector = ZeroVector(number_of_pw_dofs);
    AssertRHSVectorBlocksAreNear(actual_right_hand_side, expected_u_block_vector,
                                 expected_p_block_vector, number_of_u_dofs, number_of_pw_dofs);
}

KRATOS_TEST_CASE_IN_SUITE(UPwTriangleInterfaceElement_GetInitializedConstitutiveLawsAfterElementInitialization,
                          KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // Arrange
    const auto p_properties = std::make_shared<Properties>();
    p_properties->GetValue(CONSTITUTIVE_LAW) =
        std::make_shared<GeoIncrementalLinearElasticInterfaceLaw>(std::make_unique<InterfacePlaneStrain>());
    p_properties->SetValue(GEO_DRAINAGE_TYPE, "FULLY_COUPLED"s);
    auto element = CreateAndInitializeElement(
        CreateHorizontal3Plus3NodedTriangleInterfaceElementWithUPwDofs, p_properties,
        IsDiffOrderElement::No, {CalculationContribution::Stiffness});

    // Act
    auto constitutive_laws = std::vector<ConstitutiveLaw::Pointer>{};
    element.CalculateOnIntegrationPoints(CONSTITUTIVE_LAW, constitutive_laws, ProcessInfo{});

    // Assert
    KRATOS_EXPECT_EQ(constitutive_laws.size(), 3);
    for (const auto& p_law : constitutive_laws) {
        KRATOS_EXPECT_NE(p_law.get(), nullptr);
        // Constitutive laws must have been cloned
        KRATOS_EXPECT_NE(p_law.get(), p_properties->GetValue(CONSTITUTIVE_LAW).get());
    }
}

KRATOS_TEST_CASE_IN_SUITE(UPwTriangleInterfaceElement_HasCorrectNumberOfConstitutiveLawsAfterMultipleInitializations,
                          KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // Arrange
    const auto p_properties = std::make_shared<Properties>();
    p_properties->GetValue(CONSTITUTIVE_LAW) =
        std::make_shared<GeoIncrementalLinearElasticInterfaceLaw>(std::make_unique<InterfacePlaneStrain>());
    p_properties->SetValue(GEO_DRAINAGE_TYPE, "FULLY_COUPLED"s);
    Model model;
    auto  element = CreateHorizontal3Plus3NodedTriangleInterfaceElementWithUPwDofs(
        model, p_properties, IsDiffOrderElement::No, {CalculationContribution::Stiffness});

    const auto dummy_process_info = ProcessInfo{};

    // Multiple initializations emulate a multi-stage simulation
    element.Initialize(dummy_process_info);
    element.Initialize(dummy_process_info);
    element.Initialize(dummy_process_info);

    // Assert
    auto constitutive_laws = std::vector<ConstitutiveLaw::Pointer>{};
    element.CalculateOnIntegrationPoints(CONSTITUTIVE_LAW, constitutive_laws, dummy_process_info);
    KRATOS_EXPECT_EQ(constitutive_laws.size(), 3);
}

KRATOS_TEST_CASE_IN_SUITE(UPwTriangleInterfaceElement_ReturnsExpectedLeftAndRightHandSide,
                          KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // Arrange
    constexpr auto normal_stiffness = 20.0;
    constexpr auto shear_stiffness  = 10.0;
    const auto     p_properties = CreateElasticMaterialProperties<InterfaceThreeDimensionalSurface>(
        normal_stiffness, shear_stiffness);

    const auto prescribed_displacements = PrescribedBoundedArrays{
        {2, array_1d<double, 3>{0.2, 0.5, 0.0}}, {3, array_1d<double, 3>{0.2, 0.5, 0.0}}};
    auto element = CreateAndInitializeElement(
        CreateHorizontal3Plus3NodedTriangleInterfaceElementWithUPwDofs, p_properties,
        IsDiffOrderElement::No, {CalculationContribution::Stiffness}, prescribed_displacements);

    // Act
    Vector actual_right_hand_side;
    Matrix actual_left_hand_side;
    element.CalculateLocalSystem(actual_left_hand_side, actual_right_hand_side, ProcessInfo{});

    // Assert
    constexpr auto number_of_u_dofs  = std::size_t{6 * 3};
    constexpr auto number_of_pw_dofs = std::size_t{6};
    const Matrix expected_uu_block_matrix = ExpectedStiffnessMatrixOfLinearTriangularInterfaceElement();
    const Matrix expected_up_block_matrix = ZeroMatrix(number_of_u_dofs, number_of_pw_dofs);
    const Matrix expected_pu_block_matrix = ZeroMatrix(number_of_pw_dofs, number_of_u_dofs);
    const Matrix expected_pp_block_matrix = ZeroMatrix(number_of_pw_dofs, number_of_pw_dofs);
    AssertLHSMatrixBlocksAreNear(actual_left_hand_side, expected_uu_block_matrix,
                                 expected_up_block_matrix, expected_pu_block_matrix,
                                 expected_pp_block_matrix, number_of_u_dofs, number_of_pw_dofs);

    const auto expected_u_block_vector   = ExpectedStiffnessForceOfLinearTriangularInterfaceElement();
    const Vector expected_p_block_vector = ZeroVector(number_of_pw_dofs);
    AssertRHSVectorBlocksAreNear(actual_right_hand_side, expected_u_block_vector,
                                 expected_p_block_vector, number_of_u_dofs, number_of_pw_dofs);
}

KRATOS_TEST_CASE_IN_SUITE(UPwTriangleInterfaceElement_CalculateRelativeDisplacementVector,
                          KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // Arrange
    constexpr auto normal_stiffness = 20.0;
    constexpr auto shear_stiffness  = 10.0;
    const auto     p_properties = CreateElasticMaterialProperties<InterfaceThreeDimensionalSurface>(
        normal_stiffness, shear_stiffness);

    const auto first_side_displacement  = array_1d<double, 3>{1.0, 2.0, 3.0};
    const auto prescribed_displacements = PrescribedBoundedArrays{
        {0, first_side_displacement}, {1, first_side_displacement}, {2, first_side_displacement}};
    auto element = CreateAndInitializeElement(
        CreateTriangleInterfaceElementRotatedBy30DegreesWithUPwDoF, p_properties,
        IsDiffOrderElement::No, {CalculationContribution::Stiffness}, prescribed_displacements);

    // Act
    std::vector<Vector> relative_displacements_at_integration_points;
    element.CalculateOnIntegrationPoints(GEO_RELATIVE_DISPLACEMENT_VECTOR,
                                         relative_displacements_at_integration_points, ProcessInfo{});

    // Assert
    auto expected_relative_displacement =
        UblasUtilities::CreateVector({-3.0, -0.5 * sqrt3 - 1.0, 0.5 - sqrt3});

    KRATOS_EXPECT_EQ(relative_displacements_at_integration_points.size(), 3);
    for (const auto& r_relative_displacement : relative_displacements_at_integration_points) {
        KRATOS_EXPECT_VECTOR_RELATIVE_NEAR(r_relative_displacement, expected_relative_displacement,
                                           Defaults::relative_tolerance)
    }
}

KRATOS_TEST_CASE_IN_SUITE(UPwTriangleInterfaceElementHorizontal_CalculateRelativeDisplacementVector,
                          KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // Arrange
    constexpr auto normal_stiffness = 20.0;
    constexpr auto shear_stiffness  = 10.0;
    const auto     p_properties = CreateElasticMaterialProperties<InterfaceThreeDimensionalSurface>(
        normal_stiffness, shear_stiffness);

    const auto first_side_displacement  = array_1d<double, 3>{0.0, 0.0, 1.0};
    const auto prescribed_displacements = PrescribedBoundedArrays{
        {0, first_side_displacement}, {1, first_side_displacement}, {2, first_side_displacement}};
    auto element = CreateAndInitializeElement(
        CreateHorizontal3Plus3NodedTriangleInterfaceElementWithUPwDofs, p_properties,
        IsDiffOrderElement::No, {CalculationContribution::Stiffness}, prescribed_displacements);

    // Act
    std::vector<Vector> relative_displacements_at_integration_points;
    element.CalculateOnIntegrationPoints(GEO_RELATIVE_DISPLACEMENT_VECTOR,
                                         relative_displacements_at_integration_points, ProcessInfo{});

    // Assert
    auto expected_relative_displacement = UblasUtilities::CreateVector({-1.0, 0.0, 0.0});

    KRATOS_EXPECT_EQ(relative_displacements_at_integration_points.size(), 3);
    for (const auto& r_relative_displacement : relative_displacements_at_integration_points) {
        KRATOS_EXPECT_VECTOR_RELATIVE_NEAR(r_relative_displacement, expected_relative_displacement,
                                           Defaults::relative_tolerance)
    }
}

KRATOS_TEST_CASE_IN_SUITE(UPwTriangleInterfaceElementInYZPlane_CalculateRelativeDisplacementVector,
                          KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // Arrange
    constexpr auto normal_stiffness = 20.0;
    constexpr auto shear_stiffness  = 10.0;
    const auto     p_properties = CreateElasticMaterialProperties<InterfaceThreeDimensionalSurface>(
        normal_stiffness, shear_stiffness);

    const auto second_side_displacement = array_1d<double, 3>{1.0, 0.0, 0.0};
    const auto prescribed_displacements = PrescribedBoundedArrays{
        {3, second_side_displacement}, {4, second_side_displacement}, {5, second_side_displacement}};
    auto element = CreateAndInitializeElement(
        CreateHorizontal3Plus3NodedTriangleInterfaceYZPlaneElementWithUPwDofs, p_properties,
        IsDiffOrderElement::No, {CalculationContribution::Stiffness}, prescribed_displacements);

    // Act
    std::vector<Vector> relative_displacements_at_integration_points;
    element.CalculateOnIntegrationPoints(GEO_RELATIVE_DISPLACEMENT_VECTOR,
                                         relative_displacements_at_integration_points, ProcessInfo{});

    // Assert
    auto expected_relative_displacement = UblasUtilities::CreateVector({1.0, 0.0, 0.0});

    KRATOS_EXPECT_EQ(relative_displacements_at_integration_points.size(), 3);
    for (const auto& r_relative_displacement : relative_displacements_at_integration_points) {
        KRATOS_EXPECT_VECTOR_RELATIVE_NEAR(r_relative_displacement, expected_relative_displacement,
                                           Defaults::relative_tolerance)
    }
}

KRATOS_TEST_CASE_IN_SUITE(UPwTriangleInterfaceElementInXZPlane_CalculateRelativeDisplacementVector,
                          KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // Arrange
    constexpr auto normal_stiffness = 20.0;
    constexpr auto shear_stiffness  = 10.0;
    const auto     p_properties = CreateElasticMaterialProperties<InterfaceThreeDimensionalSurface>(
        normal_stiffness, shear_stiffness);

    // The prescribed displacements are in the direction of the normal of the interface
    // which is the -y direction. This results in a positive normal relative displacement,
    // since the second side of the interface is moved.
    const auto second_side_displacement = array_1d<double, 3>{0.0, -1.0, 0.0};
    const auto prescribed_displacements = PrescribedBoundedArrays{
        {3, second_side_displacement}, {4, second_side_displacement}, {5, second_side_displacement}};
    auto element = CreateAndInitializeElement(
        CreateHorizontal3Plus3NodedTriangleInterfaceXZPlaneElementWithUPwDofs, p_properties,
        IsDiffOrderElement::No, {CalculationContribution::Stiffness}, prescribed_displacements);

    // Act
    std::vector<Vector> relative_displacements_at_integration_points;
    element.CalculateOnIntegrationPoints(GEO_RELATIVE_DISPLACEMENT_VECTOR,
                                         relative_displacements_at_integration_points, ProcessInfo{});

    // Assert
    auto expected_relative_displacement = UblasUtilities::CreateVector({1.0, 0.0, 0.0});

    KRATOS_EXPECT_EQ(relative_displacements_at_integration_points.size(), 3);
    for (const auto& r_relative_displacement : relative_displacements_at_integration_points) {
        KRATOS_EXPECT_VECTOR_RELATIVE_NEAR(r_relative_displacement, expected_relative_displacement,
                                           Defaults::relative_tolerance)
    }
}

KRATOS_TEST_CASE_IN_SUITE(UPwTriangleInterfaceElement_CalculateEffectiveTractionVector,
                          KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // Arrange
    constexpr auto normal_stiffness = 20.0;
    constexpr auto shear_stiffness  = 10.0;
    const auto     p_properties = CreateElasticMaterialProperties<InterfaceThreeDimensionalSurface>(
        normal_stiffness, shear_stiffness);

    const auto first_side_displacement  = array_1d<double, 3>{1.0, 2.0, 3.0};
    const auto prescribed_displacements = PrescribedBoundedArrays{
        {0, first_side_displacement}, {1, first_side_displacement}, {2, first_side_displacement}};
    auto element = CreateAndInitializeElement(
        CreateTriangleInterfaceElementRotatedBy30DegreesWithUPwDoF, p_properties,
        IsDiffOrderElement::No, {CalculationContribution::Stiffness}, prescribed_displacements);

    // Act
    std::vector<Vector> tractions_at_integration_points;
    element.CalculateOnIntegrationPoints(GEO_EFFECTIVE_TRACTION_VECTOR,
                                         tractions_at_integration_points, ProcessInfo{});

    // Assert
    auto expected_traction = UblasUtilities::CreateVector(
        {-3.0 * normal_stiffness, (-0.5 * sqrt3 - 1.0) * shear_stiffness, (0.5 - sqrt3) * shear_stiffness});
    KRATOS_EXPECT_EQ(tractions_at_integration_points.size(), 3);
    for (const auto& r_traction : tractions_at_integration_points) {
        KRATOS_EXPECT_VECTOR_RELATIVE_NEAR(r_traction, expected_traction, Defaults::relative_tolerance)
    }
}

KRATOS_TEST_CASE_IN_SUITE(UPwTriangleInterfaceElement_6Plus6NodedElement_ReturnsExpectedLeftAndRightHandSide,
                          KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // Arrange
    constexpr auto normal_stiffness = 20.0;
    constexpr auto shear_stiffness  = 10.0;
    const auto     p_properties = CreateElasticMaterialProperties<InterfaceThreeDimensionalSurface>(
        normal_stiffness, shear_stiffness);

    const auto second_side_displacement = array_1d<double, 3>{0.2, 0.5, 0.0};
    const auto prescribed_displacements = PrescribedBoundedArrays{
        {3, second_side_displacement}, {4, second_side_displacement}, {5, second_side_displacement}};
    auto element = CreateAndInitializeElement(
        CreateHorizontal6Plus6NodedTriangleInterfaceElementWithUPwDoF, p_properties,
        IsDiffOrderElement::No, {CalculationContribution::Stiffness}, prescribed_displacements);

    // Act
    Vector actual_right_hand_side;
    Matrix actual_left_hand_side;
    element.CalculateLocalSystem(actual_left_hand_side, actual_right_hand_side, ProcessInfo{});

    // Assert
    constexpr auto number_of_u_dofs  = std::size_t{12 * 3};
    constexpr auto number_of_pw_dofs = std::size_t{12};
    ASSERT_EQ(actual_left_hand_side.size1(), number_of_u_dofs + number_of_pw_dofs);
    ASSERT_EQ(actual_left_hand_side.size2(), number_of_u_dofs + number_of_pw_dofs);
    ASSERT_EQ(actual_right_hand_side.size(), number_of_u_dofs + number_of_pw_dofs);

    // clang-format off
       auto expected_uu_block_matrix = UblasUtilities::CreateMatrix(
        {{0.16431924882629123,  0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, -0.16431924882629123, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0},
         {0, 0.16431924882629123,  0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, -0.16431924882629123, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0},
         {0, 0, 0.32863849765258246,  0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, -0.32863849765258246, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0},
         {0, 0, 0, 0.16431924882629123,  0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, -0.16431924882629123, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0},
         {0, 0, 0, 0, 0.16431924882629123,  0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, -0.16431924882629123, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0},
         {0, 0, 0, 0, 0, 0.32863849765258246,  0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, -0.32863849765258246, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0},
         {0, 0, 0, 0, 0, 0, 0.16431924882629123,  0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, -0.16431924882629123, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0},
         {0, 0, 0, 0, 0, 0, 0, 0.16431924882629123,  0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, -0.16431924882629123, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0},
         {0, 0, 0, 0, 0, 0, 0, 0, 0.32863849765258246,  0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, -0.32863849765258246, 0, 0, 0, 0, 0, 0, 0, 0, 0},
         {0, 0, 0, 0, 0, 0, 0, 0, 0, 1.5023474178403748,  0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, -1.5023474178403748, 0, 0, 0, 0, 0, 0, 0, 0},
         {0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1.5023474178403748,  0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, -1.5023474178403748, 0, 0, 0, 0, 0, 0, 0},
         {0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 3.0046948356807497,  0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, -3.0046948356807497, 0, 0, 0, 0, 0, 0},
         {0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1.502347417840376,  0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, -1.502347417840376, 0, 0, 0, 0, 0},
         {0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1.502347417840376,  0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, -1.502347417840376, 0, 0, 0, 0},
         {0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 3.0046948356807519,  0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, -3.0046948356807519, 0, 0, 0},
         {0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1.5023474178403753,  0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, -1.5023474178403753, 0, 0},
         {0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1.5023474178403753,  0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, -1.5023474178403753, 0},
         {0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 3.0046948356807506, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, -3.0046948356807506},
         {-0.16431924882629123, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0.16431924882629123,  0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0},
         {0, -0.16431924882629123, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0.16431924882629123,  0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0},
         {0, 0, -0.32863849765258246, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0.32863849765258246,  0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0},
         {0, 0, 0, -0.16431924882629123, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0.16431924882629123,  0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0},
         {0, 0, 0, 0, -0.16431924882629123, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0.16431924882629123,  0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0},
         {0, 0, 0, 0, 0, -0.32863849765258246, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0.32863849765258246,  0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0},
         {0, 0, 0, 0, 0, 0, -0.16431924882629123, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0.16431924882629123,  0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0},
         {0, 0, 0, 0, 0, 0, 0, -0.16431924882629123, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0.16431924882629123,  0, 0, 0, 0, 0, 0, 0, 0, 0, 0},
         {0, 0, 0, 0, 0, 0, 0, 0, -0.32863849765258246, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0.32863849765258246,  0, 0, 0, 0, 0, 0, 0, 0, 0},
         {0, 0, 0, 0, 0, 0, 0, 0, 0, -1.5023474178403748, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1.5023474178403748,  0, 0, 0, 0, 0, 0, 0, 0},
         {0, 0, 0, 0, 0, 0, 0, 0, 0, 0, -1.5023474178403748, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1.5023474178403748,  0, 0, 0, 0, 0, 0, 0},
         {0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, -3.0046948356807497, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 3.0046948356807497,  0, 0, 0, 0, 0, 0},
         {0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, -1.502347417840376, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1.502347417840376,  0, 0, 0, 0, 0},
         {0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, -1.502347417840376, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1.502347417840376,  0, 0, 0, 0},
         {0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, -3.0046948356807519, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 3.0046948356807519,  0, 0, 0},
         {0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, -1.5023474178403753, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1.5023474178403753,  0, 0},
         {0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, -1.5023474178403753, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1.5023474178403753,  0},
         {0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, -3.0046948356807506, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 3.0046948356807506}});
    // clang-format on

    const Matrix expected_up_block_matrix = ZeroMatrix(number_of_u_dofs, number_of_pw_dofs);
    const Matrix expected_pu_block_matrix = ZeroMatrix(number_of_pw_dofs, number_of_u_dofs);
    const Matrix expected_pp_block_matrix = ZeroMatrix(number_of_pw_dofs, number_of_pw_dofs);
    AssertLHSMatrixBlocksAreNear(actual_left_hand_side, expected_uu_block_matrix,
                                 expected_up_block_matrix, expected_pu_block_matrix,
                                 expected_pp_block_matrix, number_of_u_dofs, number_of_pw_dofs);

    const auto expected_stiffness_force = UblasUtilities::CreateVector(
        {0,         0,         0, 0,         0,         0, 0,         0,         0,
         -0.300469, -0.751174, 0, -0.300469, -0.751174, 0, -0.300469, -0.751174, 0,
         0,         0,         0, 0,         0,         0, 0,         0,         0,
         0.300469,  0.751174,  0, 0.300469,  0.751174,  0, 0.300469,  0.751174,  0});
    constexpr auto tolerance = 1e-5;
    KRATOS_EXPECT_VECTOR_NEAR(subrange(actual_right_hand_side, 0, 0 + number_of_u_dofs),
                              expected_stiffness_force, tolerance)
    const Vector expected_p_block_vector = ZeroVector(number_of_pw_dofs);
    AssertPBlockVectorIsNear(actual_right_hand_side, expected_p_block_vector, number_of_u_dofs, number_of_pw_dofs);
}

KRATOS_TEST_CASE_IN_SUITE(UPwInterfaceElement_CheckThrowsWhenElementIsNotInitialized, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    constexpr auto normal_stiffness = 20.0;
    constexpr auto shear_stiffness  = 10.0;
    const auto     p_properties =
        CreateElasticMaterialProperties<InterfacePlaneStrain>(normal_stiffness, shear_stiffness);

    Model model;
    auto  element = CreateHorizontalUnitLength3Plus3NodedLineInterfaceElementWithUPwDoF(
        model, p_properties, IsDiffOrderElement::No, {CalculationContribution::Stiffness});

    const auto dummy_process_info = ProcessInfo{};
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(
        element.Check(dummy_process_info),
        "Number of integration points (3) and constitutive laws (0) do not match.\n")

    element.Initialize(dummy_process_info);

    KRATOS_EXPECT_EQ(element.Check(dummy_process_info), 0);
}

KRATOS_TEST_CASE_IN_SUITE(UPwInterfaceElement_CheckThrowsWhenContactSurfacePerimeterIsNotPositive,
                          KratosGeoMechanicsFastSuiteWithoutKernel)
{
    constexpr auto normal_stiffness = 20.0;
    constexpr auto shear_stiffness  = 10.0;
    const auto     p_properties =
        CreateElasticMaterialProperties<InterfacePlaneStrain>(normal_stiffness, shear_stiffness);

    Model model;
    auto  element = CreateHorizontalUnitLength3Plus3NodedLineInterfaceElementWithUPwDoF(
        model, p_properties, IsDiffOrderElement::No, {CalculationContribution::Stiffness});
    const auto dummy_process_info = ProcessInfo{};
    element.Initialize(dummy_process_info);

    p_properties->SetValue(GEO_CONTACT_SURFACE_PERIMETER, -1.0);
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(element.Check(dummy_process_info),
                                      "GEO_CONTACT_SURFACE_PERIMETER")

    p_properties->SetValue(GEO_CONTACT_SURFACE_PERIMETER, 0.0);
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(element.Check(dummy_process_info),
                                      "GEO_CONTACT_SURFACE_PERIMETER")

    p_properties->SetValue(GEO_CONTACT_SURFACE_PERIMETER, 0.5);
    KRATOS_EXPECT_EQ(element.Check(dummy_process_info), 0);
}

KRATOS_TEST_CASE_IN_SUITE(UPwSurfaceInterfaceElement_CheckThrowsWhenContactSurfacePerimeterIsDefined,
                          KratosGeoMechanicsFastSuiteWithoutKernel)
{
    constexpr auto normal_stiffness = 20.0;
    constexpr auto shear_stiffness  = 10.0;
    const auto     p_properties = CreateElasticMaterialProperties<InterfaceThreeDimensionalSurface>(
        normal_stiffness, shear_stiffness);
    p_properties->SetValue(GEO_CONTACT_SURFACE_PERIMETER, 0.5);

    Model model;
    auto  element = CreateHorizontal3Plus3NodedTriangleInterfaceElementWithUPwDofs(
        model, p_properties, IsDiffOrderElement::No, {CalculationContribution::Stiffness});
    const auto dummy_process_info = ProcessInfo{};
    element.Initialize(dummy_process_info);

    KRATOS_EXPECT_EXCEPTION_IS_THROWN(element.Check(dummy_process_info),
                                      "GEO_CONTACT_SURFACE_PERIMETER")
}

KRATOS_TEST_CASE_IN_SUITE(UPwInterfaceElement_CheckDoesNotThrowWhenElementIsNotActive, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    constexpr auto normal_stiffness = 20.0;
    constexpr auto shear_stiffness  = 10.0;
    const auto     p_properties =
        CreateElasticMaterialProperties<InterfacePlaneStrain>(normal_stiffness, shear_stiffness);

    Model model;
    auto  element = CreateHorizontalUnitLength3Plus3NodedLineInterfaceElementWithUPwDoF(
        model, p_properties, IsDiffOrderElement::No, {CalculationContribution::Stiffness});

    // In the integrated workflow, the elements are not initialized, when they are not active.
    // However, the Check method is always called on all elements, even if they are not active.
    // Therefore, the Check method should not throw an exception in this case, even though the
    // constitutive laws are not initialized.
    element.Set(ACTIVE, false);

    const auto dummy_process_info = ProcessInfo{};
    KRATOS_EXPECT_EQ(element.Check(dummy_process_info), 0);
}

KRATOS_TEST_CASE_IN_SUITE(UPwLineInterfaceElement_InterpolatesNodalStresses, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // Arrange
    Model model;
    auto& r_model_part = model.CreateModelPart("Main");
    r_model_part.AddNodalSolutionStepVariable(DISPLACEMENT);
    r_model_part.AddNodalSolutionStepVariable(WATER_PRESSURE);
    PointerVector<Node> nodes;
    nodes.push_back(r_model_part.CreateNewNode(1, 0.0, 0.0, 0.0));
    nodes.push_back(r_model_part.CreateNewNode(2, 0.0, -1.0, 0.0));
    nodes.push_back(r_model_part.CreateNewNode(3, 1.0, 0.0, 0.0));
    // properties for neighbour elements
    const auto p_properties = std::make_shared<Properties>();
    p_properties->SetValue(CONSTITUTIVE_LAW, std::make_shared<GeoIncrementalLinearElasticLaw>(
                                                 std::make_unique<PlaneStrain>()));
    p_properties->SetValue(YOUNG_MODULUS, 1.000000e+07);
    p_properties->SetValue(POISSON_RATIO, 0.000000e+00);
    p_properties->SetValue(GEO_DRAINAGE_TYPE, "FULLY_COUPLED"s);
    // create a triangle neighbour element
    auto p_neighbour_element = make_intrusive<MockElementWithEffectiveStressVectors>(
        2, std::make_shared<Triangle2D3<Node>>(nodes), p_properties);
    p_neighbour_element->SetIntegrationMethod(GeometryData::IntegrationMethod::GI_GAUSS_2);
    ProcessInfo dummy_process_info;
    p_neighbour_element->Initialize(dummy_process_info);
    std::vector<ConstitutiveLaw::StressVectorType> effective_stress_vectors;
    effective_stress_vectors.reserve(3);
    std::fill_n(std::back_inserter(effective_stress_vectors), 2,
                UblasUtilities::CreateVector({3.0, 13.0 / 6.0, 4.0, 1.0}));
    effective_stress_vectors.emplace_back(UblasUtilities::CreateVector({3.0, 8.0 / 3.0, 4.0, 1.0}));

    p_neighbour_element->SetValuesOnIntegrationPoints(CAUCHY_STRESS_VECTOR,
                                                      effective_stress_vectors, dummy_process_info);

    nodes.clear();
    nodes.push_back(r_model_part.pGetNode(1));
    nodes.push_back(r_model_part.pGetNode(3));
    nodes.push_back(r_model_part.CreateNewNode(4, 0.0, 1.0, 0.0));
    nodes.push_back(r_model_part.CreateNewNode(5, 1.0, 1.0, 0.0));
    const auto     p_geometry       = std::make_shared<LineInterfaceGeometry2D2Plus2Noded>(nodes);
    constexpr auto normal_stiffness = 20.0;
    constexpr auto shear_stiffness  = 10.0;
    const auto     p_interface_properties =
        CreateElasticMaterialProperties<InterfacePlaneStrain>(normal_stiffness, shear_stiffness);
    auto interface_element = CreateInterfaceElementWithUPwDofs<Interface2D>(
        p_interface_properties, p_geometry, IsDiffOrderElement::No, {CalculationContribution::Stiffness});
    interface_element.SetValue(NEIGHBOUR_ELEMENTS, MakeElementGlobalPtrContainerWith(p_neighbour_element));

    // Act
    interface_element.Initialize(dummy_process_info);

    std::vector<Vector> actual_traction_vectors;
    interface_element.CalculateOnIntegrationPoints(GEO_EFFECTIVE_TRACTION_VECTOR,
                                                   actual_traction_vectors, dummy_process_info);

    // Assert
    // answers for 1st side
    KRATOS_EXPECT_VECTOR_RELATIVE_NEAR(
        actual_traction_vectors[0], UblasUtilities::CreateVector({2.0, 1.0}), Defaults::relative_tolerance)
    KRATOS_EXPECT_VECTOR_RELATIVE_NEAR(
        actual_traction_vectors[1], UblasUtilities::CreateVector({3.0, 1.0}), Defaults::relative_tolerance)

    // Arrange a neighbour on the other side of the interface element
    nodes.clear();
    nodes.push_back(r_model_part.pGetNode(4));
    nodes.push_back(r_model_part.pGetNode(5));
    nodes.push_back(r_model_part.CreateNewNode(6, 0.0, 2.0, 0.0));
    auto p_other_neighbour_element = make_intrusive<MockElementWithEffectiveStressVectors>(
        3, std::make_shared<Triangle2D3<Node>>(nodes), p_properties);
    p_other_neighbour_element->SetIntegrationMethod(GeometryData::IntegrationMethod::GI_GAUSS_2);
    p_other_neighbour_element->Initialize(dummy_process_info);
    effective_stress_vectors.clear();
    effective_stress_vectors.emplace_back(UblasUtilities::CreateVector({7.0, 4.0, 11.0, 5.0 / 6.0}));
    effective_stress_vectors.emplace_back(UblasUtilities::CreateVector({7.0, 4.0, 11.0, 10.0 / 3.0}));
    effective_stress_vectors.emplace_back(UblasUtilities::CreateVector({7.0, 4.0, 11.0, 5.0 / 6.0}));
    p_other_neighbour_element->SetValuesOnIntegrationPoints(
        CAUCHY_STRESS_VECTOR, effective_stress_vectors, dummy_process_info);
    interface_element.SetValue(NEIGHBOUR_ELEMENTS, MakeElementGlobalPtrContainerWith(p_other_neighbour_element));

    // Act
    interface_element.Initialize(dummy_process_info);
    interface_element.CalculateOnIntegrationPoints(GEO_EFFECTIVE_TRACTION_VECTOR,
                                                   actual_traction_vectors, dummy_process_info);

    // Assert
    // answers for 2nd side
    KRATOS_EXPECT_VECTOR_RELATIVE_NEAR(
        actual_traction_vectors[0], UblasUtilities::CreateVector({4.0, 0.0}), Defaults::relative_tolerance)
    KRATOS_EXPECT_VECTOR_RELATIVE_NEAR(
        actual_traction_vectors[1], UblasUtilities::CreateVector({4.0, 5.0}), Defaults::relative_tolerance)
}

KRATOS_TEST_CASE_IN_SUITE(UPwPlaneInterfaceElement_InterpolatesNodalStresses, KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // Arrange
    Model model;
    auto& r_model_part = model.CreateModelPart("Main");
    r_model_part.AddNodalSolutionStepVariable(DISPLACEMENT);
    r_model_part.AddNodalSolutionStepVariable(WATER_PRESSURE);
    PointerVector<Node> nodes;
    nodes.push_back(r_model_part.CreateNewNode(1, 0.5, -1.5, 0.0));
    nodes.push_back(r_model_part.CreateNewNode(2, 0.5, -0.5, 0.0));
    nodes.push_back(r_model_part.CreateNewNode(3, -0.5, -0.5, 0.0));
    nodes.push_back(r_model_part.CreateNewNode(4, -0.5, -1.5, 0.0));
    nodes.push_back(r_model_part.CreateNewNode(5, 0.5, -1.5, 1.0));
    nodes.push_back(r_model_part.CreateNewNode(6, 0.5, -0.5, 1.0));
    nodes.push_back(r_model_part.CreateNewNode(7, -0.5, -0.5, 1.0));
    nodes.push_back(r_model_part.CreateNewNode(8, -0.5, -1.5, 1.0));
    // properties for neighbour elements
    const auto p_properties = std::make_shared<Properties>();
    p_properties->SetValue(CONSTITUTIVE_LAW, std::make_shared<GeoIncrementalLinearElasticLaw>(
                                                 std::make_unique<ThreeDimensional>()));
    p_properties->SetValue(YOUNG_MODULUS, 1.000000e+07);
    p_properties->SetValue(POISSON_RATIO, 0.000000e+00);
    p_properties->SetValue(GEO_DRAINAGE_TYPE, "FULLY_COUPLED"s);
    // create a hexagonal neighbour element
    auto p_neighbour_element = make_intrusive<MockElementWithEffectiveStressVectors>(
        2, std::make_shared<Hexahedra3D8<Node>>(nodes), p_properties);
    p_neighbour_element->SetIntegrationMethod(GeometryData::IntegrationMethod::GI_GAUSS_2);

    ProcessInfo dummy_process_info;
    p_neighbour_element->Initialize(dummy_process_info);
    std::vector<ConstitutiveLaw::StressVectorType> effective_stress_vectors;
    effective_stress_vectors.reserve(8);
    std::fill_n(std::back_inserter(effective_stress_vectors), 4,
                UblasUtilities::CreateVector({3.0, (sqrt3 - 1.0) / (2.0 * sqrt3), 4.0, 1.0, 2.0, 4.0}));
    std::fill_n(std::back_inserter(effective_stress_vectors), 4,
                UblasUtilities::CreateVector({3.0, (sqrt3 + 1.0) / (2.0 * sqrt3), 4.0, 1.0, 2.0, 4.0}));
    p_neighbour_element->SetValuesOnIntegrationPoints(CAUCHY_STRESS_VECTOR,
                                                      effective_stress_vectors, dummy_process_info);

    nodes.clear();
    nodes.push_back(r_model_part.pGetNode(2));
    nodes.push_back(r_model_part.pGetNode(3));
    nodes.push_back(r_model_part.pGetNode(7));
    nodes.push_back(r_model_part.pGetNode(6));
    nodes.push_back(r_model_part.CreateNewNode(11, 0.5, 0.5, 0.0));
    nodes.push_back(r_model_part.CreateNewNode(14, -0.5, 0.5, 0.0));
    nodes.push_back(r_model_part.CreateNewNode(18, -0.5, 0.5, 1.0));
    nodes.push_back(r_model_part.CreateNewNode(15, 0.5, 0.5, 1.0));
    const auto p_geometry = std::make_shared<QuadrilateralInterfaceGeometry3D4Plus4Noded>(nodes);
    constexpr auto normal_stiffness = 20.0;
    constexpr auto shear_stiffness  = 10.0;
    const auto     p_interface_properties =
        CreateElasticMaterialProperties<InterfaceThreeDimensionalSurface>(normal_stiffness, shear_stiffness);
    auto interface_element = CreateInterfaceElementWithUPwDofs<Interface3D>(
        p_interface_properties, p_geometry, IsDiffOrderElement::No, {CalculationContribution::Stiffness});
    interface_element.SetValue(NEIGHBOUR_ELEMENTS, MakeElementGlobalPtrContainerWith(p_neighbour_element));

    // Act
    interface_element.Initialize(dummy_process_info);

    std::vector<Vector> actual_traction_vectors;
    interface_element.CalculateOnIntegrationPoints(GEO_EFFECTIVE_TRACTION_VECTOR,
                                                   actual_traction_vectors, dummy_process_info);

    // Assert
    // answers for 1st side
    KRATOS_EXPECT_VECTOR_RELATIVE_NEAR(
        actual_traction_vectors[0], UblasUtilities::CreateVector({0.0, -1.0, 2.0}), Defaults::relative_tolerance)
    KRATOS_EXPECT_VECTOR_RELATIVE_NEAR(
        actual_traction_vectors[1], UblasUtilities::CreateVector({0.0, -1.0, 2.0}), Defaults::relative_tolerance)
    KRATOS_EXPECT_VECTOR_RELATIVE_NEAR(
        actual_traction_vectors[2], UblasUtilities::CreateVector({1.0, -1.0, 2.0}), Defaults::relative_tolerance)
    KRATOS_EXPECT_VECTOR_RELATIVE_NEAR(
        actual_traction_vectors[3], UblasUtilities::CreateVector({1.0, -1.0, 2.0}), Defaults::relative_tolerance)

    // Arrange a neighbour on the other side of the interface element
    nodes.clear();
    nodes.push_back(r_model_part.pGetNode(11));
    nodes.push_back(r_model_part.CreateNewNode(12, 0.5, 1.5, 0.0));
    nodes.push_back(r_model_part.CreateNewNode(13, -0.5, 1.5, 0.0));
    nodes.push_back(r_model_part.pGetNode(14));
    nodes.push_back(r_model_part.pGetNode(15));
    nodes.push_back(r_model_part.CreateNewNode(16, 0.5, 1.5, 1.0));
    nodes.push_back(r_model_part.CreateNewNode(17, -0.5, 1.5, 1.0));
    nodes.push_back(r_model_part.pGetNode(18));
    auto p_other_neighbour_element = make_intrusive<MockElementWithEffectiveStressVectors>(
        3, std::make_shared<Hexahedra3D8<Node>>(nodes), p_properties);
    p_neighbour_element->SetIntegrationMethod(GeometryData::IntegrationMethod::GI_GAUSS_2);
    p_other_neighbour_element->Initialize(dummy_process_info);
    effective_stress_vectors.clear();
    std::fill_n(std::back_inserter(effective_stress_vectors), 4,
                UblasUtilities::CreateVector({3.0, 4.0, 1.0, 2.0, (sqrt3 - 1.0) / (2.0 * sqrt3), 4.0}));
    std::fill_n(std::back_inserter(effective_stress_vectors), 4,
                UblasUtilities::CreateVector({3.0, 4.0, 1.0, 2.0, (sqrt3 + 1.0) / (2.0 * sqrt3), 4.0}));
    p_other_neighbour_element->SetValuesOnIntegrationPoints(
        CAUCHY_STRESS_VECTOR, effective_stress_vectors, dummy_process_info);

    interface_element.SetValue(NEIGHBOUR_ELEMENTS, MakeElementGlobalPtrContainerWith(p_other_neighbour_element));

    // Act
    interface_element.Initialize(dummy_process_info);
    interface_element.CalculateOnIntegrationPoints(GEO_EFFECTIVE_TRACTION_VECTOR,
                                                   actual_traction_vectors, dummy_process_info);

    // Assert
    // answers for 2nd side
    KRATOS_EXPECT_VECTOR_RELATIVE_NEAR(
        actual_traction_vectors[0], UblasUtilities::CreateVector({4.0, -2.0, 0.0}), Defaults::relative_tolerance)
    KRATOS_EXPECT_VECTOR_RELATIVE_NEAR(
        actual_traction_vectors[1], UblasUtilities::CreateVector({4.0, -2.0, 0.0}), Defaults::relative_tolerance)
    KRATOS_EXPECT_VECTOR_RELATIVE_NEAR(
        actual_traction_vectors[2], UblasUtilities::CreateVector({4.0, -2.0, 1.0}), Defaults::relative_tolerance)
    KRATOS_EXPECT_VECTOR_RELATIVE_NEAR(
        actual_traction_vectors[3], UblasUtilities::CreateVector({4.0, -2.0, 1.0}), Defaults::relative_tolerance)
}

KRATOS_TEST_CASE_IN_SUITE(ThreePlusThreeUPwDiffOrderLineInterfaceElement_KeepsUDofsFirstThenPwDofs,
                          KratosGeoMechanicsFastSuiteWithoutKernel)
{
    const auto nodes = ModelSetupUtilities::CreateNodes({{1, {0.0, 0.0, 0.0}},
                                                         {2, {1.0, 0.0, 0.0}},
                                                         {3, {0.5, 0.0, 0.0}},
                                                         {4, {0.0, 0.0, 0.0}},
                                                         {5, {1.0, 0.0, 0.0}},
                                                         {6, {0.5, 0.0, 0.0}}});

    auto p_line_interface_displacement_geometry = std::make_shared<InterfaceGeometry<Line2D3<Node>>>(1, nodes);

    constexpr auto normal_stiffness = 20.0;
    constexpr auto shear_stiffness  = 10.0;
    const auto     p_interface_properties =
        CreateElasticMaterialProperties<InterfacePlaneStrain>(normal_stiffness, shear_stiffness);

    auto interface_element = CreateInterfaceElementWithUPwDofs<Interface2D>(
        p_interface_properties, p_line_interface_displacement_geometry, IsDiffOrderElement::Yes,
        {CalculationContribution::Stiffness});

    // Act
    Element::DofsVectorType element_dofs;
    ProcessInfo             dummy_process_info;
    interface_element.GetDofList(element_dofs, dummy_process_info);

    // Assert
    constexpr auto expected_number_of_u_dofs  = std::size_t{6 * 2};
    constexpr auto expected_number_of_pw_dofs = std::size_t{4};
    ASSERT_EQ(element_dofs.size(), expected_number_of_u_dofs + expected_number_of_pw_dofs);
    for (auto i = std::size_t{0}; i < expected_number_of_u_dofs; i += 2) {
        KRATOS_EXPECT_EQ(element_dofs[i]->GetVariable(), DISPLACEMENT_X);
        KRATOS_EXPECT_EQ(element_dofs[i + 1]->GetVariable(), DISPLACEMENT_Y);
    }
    for (auto i = std::size_t{0}; i < expected_number_of_pw_dofs; ++i) {
        KRATOS_EXPECT_EQ(element_dofs[expected_number_of_u_dofs + i]->GetVariable(), WATER_PRESSURE);
    }
}

KRATOS_TEST_CASE_IN_SUITE(ThreePlusThreeDiffOrderLineInterface_ReturnsExpectedLeftAndRightHandSide,
                          KratosGeoMechanicsFastSuiteWithoutKernel)
{
    const auto nodes = ModelSetupUtilities::CreateNodes({{1, {0.0, 0.0, 0.0}},
                                                         {2, {1.0, 0.0, 0.0}},
                                                         {3, {0.5, 0.0, 0.0}},
                                                         {4, {0.0, 0.0, 0.0}},
                                                         {5, {1.0, 0.0, 0.0}},
                                                         {6, {0.5, 0.0, 0.0}}});

    auto p_line_interface_displacement_geometry = std::make_shared<InterfaceGeometry<Line2D3<Node>>>(1, nodes);

    constexpr auto normal_stiffness = 20.0;
    constexpr auto shear_stiffness  = 10.0;
    const auto     p_interface_properties =
        CreateElasticMaterialProperties<InterfacePlaneStrain>(normal_stiffness, shear_stiffness);

    auto interface_element = CreateInterfaceElementWithUPwDofs<Interface2D>(
        p_interface_properties, p_line_interface_displacement_geometry, IsDiffOrderElement::Yes,
        {CalculationContribution::Stiffness});

    // Act
    interface_element.Initialize(ProcessInfo{});
    const auto second_side_displacement = array_1d<double, 3>{0.2, 0.5, 0.0};
    const auto prescribed_displacements = PrescribedBoundedArrays{
        {3, second_side_displacement}, {4, second_side_displacement}, {5, second_side_displacement}};
    SetVariableOnGeometry(interface_element.GetGeometry(), DISPLACEMENT, prescribed_displacements);

    Matrix actual_left_hand_side;
    Vector actual_right_hand_side;
    interface_element.CalculateLocalSystem(actual_left_hand_side, actual_right_hand_side, ProcessInfo{});

    // Assert
    constexpr auto number_of_u_dofs         = std::size_t{6 * 2};
    constexpr auto number_of_pw_dofs        = std::size_t{4};
    constexpr auto cs                       = shear_stiffness / 6.0;
    constexpr auto cn                       = normal_stiffness / 6.0;
    const auto     expected_uu_block_matrix = UblasUtilities::CreateMatrix(
        {{cs, 0.0, 0.0, 0.0, 0.0, 0.0, -cs, 0.0, 0.0, 0.0, 0.0, 0.0},
             {0.0, cn, 0.0, 0.0, 0.0, 0.0, 0.0, -cn, 0.0, 0.0, 0.0, 0.0},
             {0.0, 0.0, cs, 0.0, 0.0, 0.0, 0.0, 0.0, -cs, 0.0, 0.0, 0.0},
             {0.0, 0.0, 0.0, cn, 0.0, 0.0, 0.0, 0.0, 0.0, -cn, 0.0, 0.0},
             {0.0, 0.0, 0.0, 0.0, 4.0 * cs, 0.0, 0.0, 0.0, 0.0, 0.0, -4.0 * cs, 0.0},
             {0.0, 0.0, 0.0, 0.0, 0.0, 4.0 * cn, 0.0, 0.0, 0.0, 0.0, 0.0, -4.0 * cn},
             {-cs, 0.0, 0.0, 0.0, 0.0, 0.0, cs, 0.0, 0.0, 0.0, 0.0, 0.0},
             {0.0, -cn, 0.0, 0.0, 0.0, 0.0, 0.0, cn, 0.0, 0.0, 0.0, 0.0},
             {0.0, 0.0, -cs, 0.0, 0.0, 0.0, 0.0, 0.0, cs, 0.0, 0.0, 0.0},
             {0.0, 0.0, 0.0, -cn, 0.0, 0.0, 0.0, 0.0, 0.0, cn, 0.0, 0.0},
             {0.0, 0.0, 0.0, 0.0, -4.0 * cs, 0.0, 0.0, 0.0, 0.0, 0.0, 4.0 * cs, 0.0},
             {0.0, 0.0, 0.0, 0.0, 0.0, -4.0 * cn, 0.0, 0.0, 0.0, 0.0, 0.0, 4.0 * cn}});
    const Matrix expected_up_block_matrix = ZeroMatrix(number_of_u_dofs, number_of_pw_dofs);
    const Matrix expected_pu_block_matrix = ZeroMatrix(number_of_pw_dofs, number_of_u_dofs);
    const Matrix expected_pp_block_matrix = ZeroMatrix(number_of_pw_dofs, number_of_pw_dofs);
    AssertLHSMatrixBlocksAreNear(actual_left_hand_side, expected_uu_block_matrix,
                                 expected_up_block_matrix, expected_pu_block_matrix,
                                 expected_pp_block_matrix, number_of_u_dofs, number_of_pw_dofs);

    const auto expected_u_block_vector = UblasUtilities::CreateVector(
        {1.0 / 3.0, 5.0 / 3.0, 1.0 / 3.0, 5.0 / 3.0, 4.0 / 3.0, 20.0 / 3.0, -1.0 / 3.0, -5.0 / 3.0,
         -1.0 / 3.0, -5.0 / 3.0, -4.0 / 3.0, -20.0 / 3.0});
    const Vector expected_p_block_vector = ZeroVector(number_of_pw_dofs);
    AssertRHSVectorBlocksAreNear(actual_right_hand_side, expected_u_block_vector,
                                 expected_p_block_vector, number_of_u_dofs, number_of_pw_dofs);
}

KRATOS_TEST_CASE_IN_SUITE(UPwDiffOrderTriangleInterfaceElement_6Plus6NodedElement_ReturnsExpectedLeftAndRightHandSide,
                          KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // Arrange
    const auto nodes = ModelSetupUtilities::CreateNodes({{1, {0.0, 0.0, 0.0}},
                                                         {2, {1.0, 0.0, 0.0}},
                                                         {3, {1.0, 1.0, 0.0}},
                                                         {4, {0.5, 0.0, 0.0}},
                                                         {5, {1.0, 0.5, 0.0}},
                                                         {6, {0.5, 0.5, 0.0}},
                                                         {7, {0.0, 0.0, 0.0}},
                                                         {8, {1.0, 0.0, 0.0}},
                                                         {9, {1.0, 1.0, 0.0}},
                                                         {10, {0.5, 0.0, 0.0}},
                                                         {11, {1.0, 0.5, 0.0}},
                                                         {12, {0.5, 0.5, 0.0}}});

    auto p_triangle_interface_displacement_geometry =
        std::make_shared<InterfaceGeometry<Triangle3D6<Node>>>(1, nodes);

    constexpr auto normal_stiffness = 20.0;
    constexpr auto shear_stiffness  = 10.0;
    const auto     p_properties = CreateElasticMaterialProperties<InterfaceThreeDimensionalSurface>(
        normal_stiffness, shear_stiffness);

    auto interface_element = CreateInterfaceElementWithUPwDofs<Interface3D>(
        p_properties, p_triangle_interface_displacement_geometry, IsDiffOrderElement::Yes,
        {CalculationContribution::Stiffness});
    interface_element.Initialize(ProcessInfo{});

    const auto second_side_displacement = array_1d<double, 3>{0.2, 0.5, 0.0};
    const auto prescribed_displacements =
        PrescribedBoundedArrays{{6, second_side_displacement},  {7, second_side_displacement},
                                {8, second_side_displacement},  {9, second_side_displacement},
                                {10, second_side_displacement}, {11, second_side_displacement}};
    SetVariableOnGeometry(interface_element.GetGeometry(), DISPLACEMENT, prescribed_displacements);

    // Act
    Vector actual_right_hand_side;
    Matrix actual_left_hand_side;
    interface_element.CalculateLocalSystem(actual_left_hand_side, actual_right_hand_side, ProcessInfo{});

    // Assert
    constexpr auto number_of_u_dofs  = std::size_t{12 * 3};
    constexpr auto number_of_pw_dofs = std::size_t{6};
    ASSERT_EQ(actual_left_hand_side.size1(), number_of_u_dofs + number_of_pw_dofs);
    ASSERT_EQ(actual_left_hand_side.size2(), number_of_u_dofs + number_of_pw_dofs);
    ASSERT_EQ(actual_right_hand_side.size(), number_of_u_dofs + number_of_pw_dofs);

    // clang-format off
    const auto expected_uu_block_matrix = UblasUtilities::CreateMatrix(
        {{0.16431924882629123,  0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, -0.16431924882629123, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0},
         {0, 0.16431924882629123,  0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, -0.16431924882629123, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0},
         {0, 0, 0.32863849765258246,  0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, -0.32863849765258246, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0},
         {0, 0, 0, 0.16431924882629123,  0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, -0.16431924882629123, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0},
         {0, 0, 0, 0, 0.16431924882629123,  0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, -0.16431924882629123, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0},
         {0, 0, 0, 0, 0, 0.32863849765258246,  0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, -0.32863849765258246, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0},
         {0, 0, 0, 0, 0, 0, 0.16431924882629123,  0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, -0.16431924882629123, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0},
         {0, 0, 0, 0, 0, 0, 0, 0.16431924882629123,  0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, -0.16431924882629123, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0},
         {0, 0, 0, 0, 0, 0, 0, 0, 0.32863849765258246,  0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, -0.32863849765258246, 0, 0, 0, 0, 0, 0, 0, 0, 0},
         {0, 0, 0, 0, 0, 0, 0, 0, 0, 1.5023474178403748,  0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, -1.5023474178403748, 0, 0, 0, 0, 0, 0, 0, 0},
         {0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1.5023474178403748,  0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, -1.5023474178403748, 0, 0, 0, 0, 0, 0, 0},
         {0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 3.0046948356807497,  0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, -3.0046948356807497, 0, 0, 0, 0, 0, 0},
         {0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1.502347417840376,  0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, -1.502347417840376, 0, 0, 0, 0, 0},
         {0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1.502347417840376,  0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, -1.502347417840376, 0, 0, 0, 0},
         {0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 3.0046948356807519,  0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, -3.0046948356807519, 0, 0, 0},
         {0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1.5023474178403753,  0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, -1.5023474178403753, 0, 0},
         {0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1.5023474178403753,  0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, -1.5023474178403753, 0},
         {0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 3.0046948356807506, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, -3.0046948356807506},
         {-0.16431924882629123, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0.16431924882629123,  0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0},
         {0, -0.16431924882629123, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0.16431924882629123,  0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0},
         {0, 0, -0.32863849765258246, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0.32863849765258246,  0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0},
         {0, 0, 0, -0.16431924882629123, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0.16431924882629123,  0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0},
         {0, 0, 0, 0, -0.16431924882629123, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0.16431924882629123,  0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0},
         {0, 0, 0, 0, 0, -0.32863849765258246, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0.32863849765258246,  0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0},
         {0, 0, 0, 0, 0, 0, -0.16431924882629123, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0.16431924882629123,  0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0},
         {0, 0, 0, 0, 0, 0, 0, -0.16431924882629123, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0.16431924882629123,  0, 0, 0, 0, 0, 0, 0, 0, 0, 0},
         {0, 0, 0, 0, 0, 0, 0, 0, -0.32863849765258246, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0.32863849765258246,  0, 0, 0, 0, 0, 0, 0, 0, 0},
         {0, 0, 0, 0, 0, 0, 0, 0, 0, -1.5023474178403748, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1.5023474178403748,  0, 0, 0, 0, 0, 0, 0, 0},
         {0, 0, 0, 0, 0, 0, 0, 0, 0, 0, -1.5023474178403748, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1.5023474178403748,  0, 0, 0, 0, 0, 0, 0},
         {0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, -3.0046948356807497, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 3.0046948356807497,  0, 0, 0, 0, 0, 0},
         {0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, -1.502347417840376, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1.502347417840376,  0, 0, 0, 0, 0},
         {0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, -1.502347417840376, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1.502347417840376,  0, 0, 0, 0},
         {0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, -3.0046948356807519, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 3.0046948356807519,  0, 0, 0},
         {0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, -1.5023474178403753, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1.5023474178403753,  0, 0},
         {0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, -1.5023474178403753, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1.5023474178403753,  0},
         {0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, -3.0046948356807506, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 3.0046948356807506}});
    // clang-format on

    const Matrix expected_up_block_matrix = ZeroMatrix(number_of_u_dofs, number_of_pw_dofs);
    const Matrix expected_pu_block_matrix = ZeroMatrix(number_of_pw_dofs, number_of_u_dofs);
    const Matrix expected_pp_block_matrix = ZeroMatrix(number_of_pw_dofs, number_of_pw_dofs);
    AssertLHSMatrixBlocksAreNear(actual_left_hand_side, expected_uu_block_matrix,
                                 expected_up_block_matrix, expected_pu_block_matrix,
                                 expected_pp_block_matrix, number_of_u_dofs, number_of_pw_dofs);

    const auto expected_u_block_vector = UblasUtilities::CreateVector(
        {0.0328638,  0.0821596,  -0, 0.0328638,  0.0821596,  -0, 0.0328638,  0.0821596,  -0,
         0.300469,   0.751174,   -0, 0.300469,   0.751174,   -0, 0.300469,   0.751174,   -0,
         -0.0328638, -0.0821596, -0, -0.0328638, -0.0821596, -0, -0.0328638, -0.0821596, -0,
         -0.300469,  -0.751174,  -0, -0.300469,  -0.751174,  -0, -0.300469,  -0.751174,  -0});
    constexpr auto tolerance = 1e-5;
    KRATOS_EXPECT_VECTOR_NEAR(subrange(actual_right_hand_side, 0, 0 + number_of_u_dofs),
                              expected_u_block_vector, tolerance)
    const Vector expected_p_block_vector = ZeroVector(number_of_pw_dofs);
    AssertPBlockVectorIsNear(actual_right_hand_side, expected_p_block_vector, number_of_u_dofs, number_of_pw_dofs);
}

KRATOS_TEST_CASE_IN_SUITE(UPwDiffOrderQuadrilateraleInterfaceElement_8Plus8NodedElement_ReturnsExpectedLeftAndRightHandSide,
                          KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // Arrange
    constexpr auto normal_stiffness = 20.0;
    constexpr auto shear_stiffness  = 10.0;
    const auto     p_properties = CreateElasticMaterialProperties<InterfaceThreeDimensionalSurface>(
        normal_stiffness, shear_stiffness);
    Model model;
    auto  interface_element = CreateHorizontal8Plus8NodedQuadrilateralInterfaceElementWithUPwDoF(
        model, p_properties, IsDiffOrderElement::Yes, {CalculationContribution::Stiffness});

    interface_element.Initialize(ProcessInfo{});
    const auto second_side_displacement = array_1d<double, 3>{0.2, 0.5, 0.0};
    const auto prescribed_displacements =
        PrescribedBoundedArrays{{8, second_side_displacement},  {9, second_side_displacement},
                                {12, second_side_displacement}, {13, second_side_displacement},
                                {14, second_side_displacement}, {15, second_side_displacement},
                                {10, second_side_displacement}, {11, second_side_displacement}};
    SetVariableOnGeometry(interface_element.GetGeometry(), DISPLACEMENT, prescribed_displacements);

    // Act
    Vector actual_right_hand_side;
    Matrix actual_left_hand_side;
    interface_element.CalculateLocalSystem(actual_left_hand_side, actual_right_hand_side, ProcessInfo{});

    // Assert
    constexpr auto number_of_u_dofs  = std::size_t{16 * 3};
    constexpr auto number_of_pw_dofs = std::size_t{8};
    ASSERT_EQ(actual_left_hand_side.size1(), number_of_u_dofs + number_of_pw_dofs);
    ASSERT_EQ(actual_left_hand_side.size2(), number_of_u_dofs + number_of_pw_dofs);
    ASSERT_EQ(actual_right_hand_side.size(), number_of_u_dofs + number_of_pw_dofs);

    // clang-format off
    const auto expected_uu_block_matrix = UblasUtilities::CreateMatrix(
           {{0.39473684210526316,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,-0.39473684210526316,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0},
            {0,0.39473684210526316,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,-0.39473684210526316,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0},
            {0,0,0.78947368421052633,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,-0.78947368421052633,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0},
            {0,0,0,0.39473684210526327,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,-0.39473684210526327,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0},
            {0,0,0,0,0.39473684210526327,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,-0.39473684210526327,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0},
            {0,0,0,0,0,0.78947368421052655,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,-0.78947368421052655,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0},
            {0,0,0,0,0,0,0.39473684210526322,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,-0.39473684210526322,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0},
            {0,0,0,0,0,0,0,0.39473684210526322,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,-0.39473684210526322,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0},
            {0,0,0,0,0,0,0,0,0.78947368421052644,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,-0.78947368421052644,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0},
            {0,0,0,0,0,0,0,0,0,0.39473684210526316,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,-0.39473684210526316,0,0,0,0,0,0,0,0,0,0,0,0,0,0},
            {0,0,0,0,0,0,0,0,0,0,0.39473684210526316,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,-0.39473684210526316,0,0,0,0,0,0,0,0,0,0,0,0,0},
            {0,0,0,0,0,0,0,0,0,0,0,0.78947368421052633,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,-0.78947368421052633,0,0,0,0,0,0,0,0,0,0,0,0},
            {0,0,0,0,0,0,0,0,0,0,0,0,2.1052631578947372,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,-2.1052631578947372,0,0,0,0,0,0,0,0,0,0,0},
            {0,0,0,0,0,0,0,0,0,0,0,0,0,2.1052631578947372,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,-2.1052631578947372,0,0,0,0,0,0,0,0,0,0},
            {0,0,0,0,0,0,0,0,0,0,0,0,0,0,4.2105263157894743,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,-4.2105263157894743,0,0,0,0,0,0,0,0,0},
            {0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,2.1052631578947367,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,-2.1052631578947367,0,0,0,0,0,0,0,0},
            {0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,2.1052631578947367,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,-2.1052631578947367,0,0,0,0,0,0,0},
            {0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,4.2105263157894735,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,-4.2105263157894735,0,0,0,0,0,0},
            {0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,2.1052631578947367,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,-2.1052631578947367,0,0,0,0,0},
            {0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,2.1052631578947367,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,-2.1052631578947367,0,0,0,0},
            {0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,4.2105263157894735,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,-4.2105263157894735,0,0,0},
            {0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,2.1052631578947372,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,-2.1052631578947372,0,0},
            {0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,2.1052631578947372,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,-2.1052631578947372,0},
            {0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,4.2105263157894743,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,-4.2105263157894743},
            {-0.39473684210526316,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0.39473684210526316,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0},
            {0,-0.39473684210526316,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0.39473684210526316,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0},
            {0,0,-0.78947368421052633,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0.78947368421052633,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0},
            {0,0,0,-0.39473684210526327,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0.39473684210526327,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0},
            {0,0,0,0,-0.39473684210526327,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0.39473684210526327,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0},
            {0,0,0,0,0,-0.78947368421052655,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0.78947368421052655,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0},
            {0,0,0,0,0,0,-0.39473684210526322,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0.39473684210526322,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0},
            {0,0,0,0,0,0,0,-0.39473684210526322,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0.39473684210526322,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0},
            {0,0,0,0,0,0,0,0,-0.78947368421052644,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0.78947368421052644,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0},
            {0,0,0,0,0,0,0,0,0,-0.39473684210526316,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0.39473684210526316,0,0,0,0,0,0,0,0,0,0,0,0,0,0},
            {0,0,0,0,0,0,0,0,0,0,-0.39473684210526316,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0.39473684210526316,0,0,0,0,0,0,0,0,0,0,0,0,0},
            {0,0,0,0,0,0,0,0,0,0,0,-0.78947368421052633,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0.78947368421052633,0,0,0,0,0,0,0,0,0,0,0,0},
            {0,0,0,0,0,0,0,0,0,0,0,0,-2.1052631578947372,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,2.1052631578947372,0,0,0,0,0,0,0,0,0,0,0},
            {0,0,0,0,0,0,0,0,0,0,0,0,0,-2.1052631578947372,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,2.1052631578947372,0,0,0,0,0,0,0,0,0,0},
            {0,0,0,0,0,0,0,0,0,0,0,0,0,0,-4.2105263157894743,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,4.2105263157894743,0,0,0,0,0,0,0,0,0},
            {0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,-2.1052631578947367,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,2.1052631578947367,0,0,0,0,0,0,0,0},
            {0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,-2.1052631578947367,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,2.1052631578947367,0,0,0,0,0,0,0},
            {0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,-4.2105263157894735,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,4.2105263157894735,0,0,0,0,0,0},
            {0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,-2.1052631578947367,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,2.1052631578947367,0,0,0,0,0},
            {0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,-2.1052631578947367,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,2.1052631578947367,0,0,0,0},
            {0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,-4.2105263157894735,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,4.2105263157894735,0,0,0},
            {0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,-2.1052631578947372,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,2.1052631578947372,0,0},
            {0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,-2.1052631578947372,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,2.1052631578947372,0},
            {0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,-4.2105263157894743,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,4.2105263157894743}});
    // clang-format on

    const Matrix expected_up_block_matrix = ZeroMatrix(number_of_u_dofs, number_of_pw_dofs);
    const Matrix expected_pu_block_matrix = ZeroMatrix(number_of_pw_dofs, number_of_u_dofs);
    const Matrix expected_pp_block_matrix = ZeroMatrix(number_of_pw_dofs, number_of_pw_dofs);
    AssertLHSMatrixBlocksAreNear(actual_left_hand_side, expected_uu_block_matrix,
                                 expected_up_block_matrix, expected_pu_block_matrix,
                                 expected_pp_block_matrix, number_of_u_dofs, number_of_pw_dofs);

    const auto expected_u_block_vector = UblasUtilities::CreateVector(
        {0.0789474,  0.197368,   -0,        0.0789474,  0.197368,  -0,        0.0789474,  0.197368,
         -0,         0.0789474,  0.197368,  -0,         0.421053,  1.05263,   -0,         0.421053,
         1.05263,    -0,         0.421053,  1.05263,    -0,        0.421053,  1.05263,    -0,
         -0.0789474, -0.197368,  -0,        -0.0789474, -0.197368, -0,        -0.0789474, -0.197368,
         -0,         -0.0789474, -0.197368, -0,         -0.421053, -1.05263,  -0,         -0.421053,
         -1.05263,   -0,         -0.421053, -1.05263,   -0,        -0.421053, -1.05263,   -0});
    constexpr auto tolerance = 1e-5;
    KRATOS_EXPECT_VECTOR_NEAR(subrange(actual_right_hand_side, 0, 0 + number_of_u_dofs),
                              expected_u_block_vector, tolerance)
    const Vector expected_p_block_vector = ZeroVector(number_of_pw_dofs);
    AssertPBlockVectorIsNear(actual_right_hand_side, expected_p_block_vector, number_of_u_dofs, number_of_pw_dofs);
}

KRATOS_TEST_CASE_IN_SUITE(UPwLineInterfaceElement_HorizontalOpenInterfacePermeabilityandFluidBodyFlowContributions,
                          KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // Arrange
    constexpr auto normal_stiffness = 20.0;
    constexpr auto shear_stiffness  = 10.0;
    const auto     p_properties =
        CreateElasticMaterialProperties<InterfacePlaneStrain>(normal_stiffness, shear_stiffness);
    p_properties->SetValue(TRANSVERSAL_PERMEABILITY, 5.0E-3);
    p_properties->SetValue(DYNAMIC_VISCOSITY, 2.0E-1);
    p_properties->SetValue(RETENTION_LAW, "SaturatedLaw");
    p_properties->SetValue(DENSITY_WATER, 1000.0);

    const auto zero_displacement        = array_1d<double, 3>{0.0, 0.0, 0.0};
    const auto prescribed_displacements = PrescribedBoundedArrays{
        {0, zero_displacement}, {1, zero_displacement}, {2, zero_displacement}, {3, zero_displacement}};

    const auto prescribed_water_pressures =
        PrescribedScalars{{0, 20.0E3}, {1, 20.0E3}, {2, 10.0E3}, {3, 10.0E3}};

    const auto gravity_acceleration = array_1d<double, 3>{0.0, -10.0, 0.0};
    const auto prescribed_volume_accelerations = std::vector<std::pair<std::size_t, array_1d<double, 3>>>{
        {0, gravity_acceleration}, {1, gravity_acceleration}, {2, gravity_acceleration}, {3, gravity_acceleration}};

    auto element = CreateAndInitializeElement(
        CreateHorizontalOpenUnitLength2Plus2NodedLineInterfaceElementWithUPwDofs, p_properties,
        IsDiffOrderElement::No, {CalculationContribution::Permeability, CalculationContribution::FluidBodyFlow},
        prescribed_displacements, prescribed_water_pressures, prescribed_volume_accelerations);

    // Act
    Vector actual_right_hand_side;
    element.CalculateRightHandSide(actual_right_hand_side, ProcessInfo{});

    // Assert
    constexpr auto number_of_u_dofs  = std::size_t{4 * 2};
    constexpr auto number_of_pw_dofs = std::size_t{4};
    // The permeability flow and fluid body flow should cancel each other
    const Vector expected_u_block_vector = ZeroVector(number_of_u_dofs);
    const Vector expected_p_block_vector = ZeroVector(number_of_pw_dofs);
    AssertRHSVectorBlocksAreNear(actual_right_hand_side, expected_u_block_vector,
                                 expected_p_block_vector, number_of_u_dofs, number_of_pw_dofs);
}

KRATOS_TEST_CASE_IN_SUITE(UPwLineInterfaceElement_VerticalInterfaceFluidBodyFlowContributionsIsZero,
                          KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // Arrange
    constexpr auto normal_stiffness = 20.0;
    constexpr auto shear_stiffness  = 10.0;
    const auto     p_properties =
        CreateElasticMaterialProperties<InterfacePlaneStrain>(normal_stiffness, shear_stiffness);
    p_properties->SetValue(TRANSVERSAL_PERMEABILITY, 5.0E-3);
    p_properties->SetValue(DYNAMIC_VISCOSITY, 2.0E-1);
    p_properties->SetValue(RETENTION_LAW, "SaturatedLaw");
    p_properties->SetValue(DENSITY_WATER, 1000.0);

    Model model;
    auto& r_model_part = CreateModelPartWithUPwVariables(model);

    PointerVector<Node> nodes;
    nodes.push_back(r_model_part.CreateNewNode(0, 0.0, 1.0, 0.0));
    nodes.push_back(r_model_part.CreateNewNode(1, 0.0, 0.0, 0.0));
    nodes.push_back(r_model_part.CreateNewNode(2, 1.0, 1.0, 0.0));
    nodes.push_back(r_model_part.CreateNewNode(3, 1.0, 0.0, 0.0));
    const auto p_geometry = std::make_shared<LineInterfaceGeometry2D2Plus2Noded>(nodes);
    auto       element    = CreateInterfaceElementWithUPwDofs<Interface2D>(
        p_properties, p_geometry, IsDiffOrderElement::No, {CalculationContribution::FluidBodyFlow});
    element.Initialize(ProcessInfo{});

    const auto zero_displacement        = array_1d<double, 3>{0.0, 0.0, 0.0};
    const auto prescribed_displacements = PrescribedBoundedArrays{
        {0, zero_displacement}, {1, zero_displacement}, {2, zero_displacement}, {3, zero_displacement}};

    const auto prescribed_water_pressures =
        PrescribedScalars{{0, 10.0E3}, {1, 20.0E3}, {2, 10.0E3}, {3, 20.0E3}};

    const auto gravity_acceleration = array_1d<double, 3>{0.0, -10.0, 0.0};
    const auto prescribed_volume_accelerations = std::vector<std::pair<std::size_t, array_1d<double, 3>>>{
        {0, gravity_acceleration}, {1, gravity_acceleration}, {2, gravity_acceleration}, {3, gravity_acceleration}};

    SetVariableOnGeometry(element.GetGeometry(), DISPLACEMENT, prescribed_displacements);
    SetVariableOnGeometry(element.GetGeometry(), WATER_PRESSURE, prescribed_water_pressures);
    SetVariableOnGeometry(element.GetGeometry(), VOLUME_ACCELERATION, prescribed_volume_accelerations);

    // Act
    Vector actual_right_hand_side;
    element.CalculateRightHandSide(actual_right_hand_side, ProcessInfo{});

    // Assert
    constexpr auto number_of_u_dofs        = std::size_t{4 * 2};
    constexpr auto number_of_pw_dofs       = std::size_t{4};
    const Vector   expected_u_block_vector = ZeroVector(number_of_u_dofs);
    // The fluid body flow of a vertical interface subjected to vertical gravity should be zero
    const Vector expected_p_block_vector   = ZeroVector(number_of_pw_dofs);
    AssertRHSVectorBlocksAreNear(actual_right_hand_side, expected_u_block_vector,
                                 expected_p_block_vector, number_of_u_dofs, number_of_pw_dofs);
}

KRATOS_TEST_CASE_IN_SUITE(UPwLineInterfaceElement_Inclined2DOpenInterfaceFluidBodyFlowContributions,
                          KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // Arrange
    constexpr auto normal_stiffness = 20.0;
    constexpr auto shear_stiffness  = 10.0;
    const auto     p_properties =
        CreateElasticMaterialProperties<InterfacePlaneStrain>(normal_stiffness, shear_stiffness);
    p_properties->SetValue(TRANSVERSAL_PERMEABILITY, 5.0E-3);
    p_properties->SetValue(DYNAMIC_VISCOSITY, 2.0E-1);
    p_properties->SetValue(RETENTION_LAW, "SaturatedLaw");
    p_properties->SetValue(DENSITY_WATER, 1000.0);

    Model model;
    auto& r_model_part = CreateModelPartWithUPwVariables(model);

    PointerVector<Node> nodes;
    nodes.push_back(r_model_part.CreateNewNode(0, 0.0, 0.0, 0.0));
    nodes.push_back(r_model_part.CreateNewNode(1, sqrt3 / 2.0, 0.5, 0.0));
    nodes.push_back(r_model_part.CreateNewNode(2, sqrt3 / 4.0, 0.25, 0.0));
    nodes.push_back(r_model_part.CreateNewNode(3, 0.0, 1.0, 0.0));
    nodes.push_back(r_model_part.CreateNewNode(4, sqrt3 / 2.0, 1.5, 0.0));
    nodes.push_back(r_model_part.CreateNewNode(5, sqrt3 / 4.0, 1.25, 0.0));

    const auto p_geometry = std::make_shared<LineInterfaceGeometry2D3Plus3Noded>(nodes);
    auto       element    = CreateInterfaceElementWithUPwDofs<Interface2D>(
        p_properties, p_geometry, IsDiffOrderElement::Yes, {CalculationContribution::FluidBodyFlow});
    element.Initialize(ProcessInfo{});

    const auto zero_displacement        = array_1d<double, 3>{0.0, 0.0, 0.0};
    const auto prescribed_displacements = PrescribedBoundedArrays{
        {0, zero_displacement}, {1, zero_displacement}, {2, zero_displacement},
        {3, zero_displacement}, {4, zero_displacement}, {5, zero_displacement}};

    const auto prescribed_water_pressures = PrescribedScalars{{0, 20.0E3}, {1, 15.0E3}, {2, 17.5E3},
                                                              {3, 10.0E3}, {4, 5.0E3},  {5, 7.5E3}};

    const auto gravity_acceleration = array_1d<double, 3>{0.0, -10.0, 0.0};
    const auto prescribed_volume_accelerations = std::vector<std::pair<std::size_t, array_1d<double, 3>>>{
        {0, gravity_acceleration}, {1, gravity_acceleration}, {2, gravity_acceleration},
        {3, gravity_acceleration}, {4, gravity_acceleration}, {5, gravity_acceleration}};

    SetVariableOnGeometry(element.GetGeometry(), DISPLACEMENT, prescribed_displacements);
    SetVariableOnGeometry(element.GetGeometry(), WATER_PRESSURE, prescribed_water_pressures);
    SetVariableOnGeometry(element.GetGeometry(), VOLUME_ACCELERATION, prescribed_volume_accelerations);

    // Act
    Vector actual_right_hand_side;
    element.CalculateRightHandSide(actual_right_hand_side, ProcessInfo{});

    // Assert
    constexpr auto number_of_u_dofs        = std::size_t{6 * 2};
    constexpr auto number_of_pw_dofs       = std::size_t{4};
    const Vector   expected_u_block_vector = ZeroVector(number_of_u_dofs);
    const auto     expected_p_block_vector = UblasUtilities::CreateVector(
        {0.5 * sqrt3 * -125.0, 0.5 * sqrt3 * -125.0, 0.5 * sqrt3 * 125.0, 0.5 * sqrt3 * 125.0});
    AssertRHSVectorBlocksAreNear(actual_right_hand_side, expected_u_block_vector,
                                 expected_p_block_vector, number_of_u_dofs, number_of_pw_dofs);
}

KRATOS_TEST_CASE_IN_SUITE(UPwLineInterfaceElement_Horizontal3D8plus8DiffOrderInterfaceFluidBodyFlowAndPermeabilityContributionsCancelForHydrostatic,
                          KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // Arrange
    constexpr auto normal_stiffness = 20.0;
    constexpr auto shear_stiffness  = 10.0;
    const auto     p_properties =
        CreateElasticMaterialProperties<InterfacePlaneStrain>(normal_stiffness, shear_stiffness);
    p_properties->SetValue(TRANSVERSAL_PERMEABILITY, 5.0E-3);
    p_properties->SetValue(DYNAMIC_VISCOSITY, 2.0E-1);
    p_properties->SetValue(RETENTION_LAW, "SaturatedLaw");
    p_properties->SetValue(DENSITY_WATER, 1000.0);

    Model model;
    auto& r_model_part = CreateModelPartWithUPwVariables(model);

    PointerVector<Node> nodes;
    nodes.push_back(r_model_part.CreateNewNode(0, 0.0, 0.0, 0.0));
    nodes.push_back(r_model_part.CreateNewNode(1, 1.0, 0.0, 0.0));
    nodes.push_back(r_model_part.CreateNewNode(2, 1.0, 1.0, 0.0));
    nodes.push_back(r_model_part.CreateNewNode(3, 0.0, 1.0, 0.0));
    nodes.push_back(r_model_part.CreateNewNode(4, 0.5, 0.0, 0.0));
    nodes.push_back(r_model_part.CreateNewNode(5, 1.0, 0.5, 0.0));
    nodes.push_back(r_model_part.CreateNewNode(6, 0.5, 1.0, 0.0));
    nodes.push_back(r_model_part.CreateNewNode(7, 0.0, 0.5, 0.0));

    nodes.push_back(r_model_part.CreateNewNode(8, 0.0, 0.0, 1.0));
    nodes.push_back(r_model_part.CreateNewNode(9, 1.0, 0.0, 1.0));
    nodes.push_back(r_model_part.CreateNewNode(10, 1.0, 1.0, 1.0));
    nodes.push_back(r_model_part.CreateNewNode(11, 0.0, 1.0, 1.0));
    nodes.push_back(r_model_part.CreateNewNode(12, 0.5, 0.0, 1.0));
    nodes.push_back(r_model_part.CreateNewNode(13, 1.0, 0.5, 1.0));
    nodes.push_back(r_model_part.CreateNewNode(14, 0.5, 1.0, 1.0));
    nodes.push_back(r_model_part.CreateNewNode(15, 0.0, 0.5, 1.0));

    const auto p_geometry = std::make_shared<QuadrilateralInterfaceGeometry3D8Plus8Noded>(nodes);
    auto       element    = CreateInterfaceElementWithUPwDofs<Interface3D>(
        p_properties, p_geometry, IsDiffOrderElement::Yes,
        {CalculationContribution::Permeability, CalculationContribution::FluidBodyFlow});
    element.Initialize(ProcessInfo{});

    const auto zero_displacement        = array_1d<double, 3>{0.0, 0.0, 0.0};
    const auto prescribed_displacements = PrescribedBoundedArrays{
        {0, zero_displacement},  {1, zero_displacement},  {2, zero_displacement},
        {3, zero_displacement},  {4, zero_displacement},  {5, zero_displacement},
        {6, zero_displacement},  {7, zero_displacement},  {8, zero_displacement},
        {9, zero_displacement},  {10, zero_displacement}, {11, zero_displacement},
        {12, zero_displacement}, {13, zero_displacement}, {14, zero_displacement},
        {15, zero_displacement}};

    const auto prescribed_water_pressures = PrescribedScalars{
        {0, 50.0E3},  {1, 50.0E3},  {2, 50.0E3},  {3, 50.0E3}, {4, 50.5E3},  {5, 50.0E3},
        {6, 50.0E3},  {7, 50.0E3},  {8, 40.0E3},  {9, 40.0E3}, {10, 40.0E3}, {11, 40.0E3},
        {12, 40.0E3}, {13, 40.0E3}, {14, 40.0E3}, {15, 40.0E3}};

    const auto gravity_acceleration = array_1d<double, 3>{0.0, 0.0, -10.0};
    const auto prescribed_volume_accelerations = std::vector<std::pair<std::size_t, array_1d<double, 3>>>{
        {0, gravity_acceleration},  {1, gravity_acceleration},  {2, gravity_acceleration},
        {3, gravity_acceleration},  {4, gravity_acceleration},  {5, gravity_acceleration},
        {6, gravity_acceleration},  {7, gravity_acceleration},  {8, gravity_acceleration},
        {9, gravity_acceleration},  {10, gravity_acceleration}, {11, gravity_acceleration},
        {12, gravity_acceleration}, {13, gravity_acceleration}, {14, gravity_acceleration},
        {15, gravity_acceleration}};

    SetVariableOnGeometry(element.GetGeometry(), DISPLACEMENT, prescribed_displacements);
    SetVariableOnGeometry(element.GetGeometry(), WATER_PRESSURE, prescribed_water_pressures);
    SetVariableOnGeometry(element.GetGeometry(), VOLUME_ACCELERATION, prescribed_volume_accelerations);

    // Act
    Vector actual_right_hand_side;
    element.CalculateRightHandSide(actual_right_hand_side, ProcessInfo{});

    // Assert
    constexpr auto number_of_u_dofs        = std::size_t{16 * 3};
    constexpr auto number_of_pw_dofs       = std::size_t{8};
    const Vector   expected_u_block_vector = ZeroVector(number_of_u_dofs);
    // The fluid body flow of a horizontal interface subjected to vertical gravity should be zero
    const Vector   expected_p_block_vector = ZeroVector(number_of_pw_dofs);
    AssertRHSVectorBlocksAreNear(actual_right_hand_side, expected_u_block_vector,
                                 expected_p_block_vector, number_of_u_dofs, number_of_pw_dofs);
}

KRATOS_TEST_CASE_IN_SUITE(UPwLineInterfaceElement_Vertical3D8plus8DiffOrderInterfaceFluidBodyFlowIsZeroForHydrostatic,
                          KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // Arrange
    constexpr auto normal_stiffness = 20.0;
    constexpr auto shear_stiffness  = 10.0;
    const auto     p_properties =
        CreateElasticMaterialProperties<InterfacePlaneStrain>(normal_stiffness, shear_stiffness);
    p_properties->SetValue(TRANSVERSAL_PERMEABILITY, 5.0E-3);
    p_properties->SetValue(DYNAMIC_VISCOSITY, 2.0E-1);
    p_properties->SetValue(RETENTION_LAW, "SaturatedLaw");
    p_properties->SetValue(DENSITY_WATER, 1000.0);

    Model model;
    auto& r_model_part = CreateModelPartWithUPwVariables(model);

    PointerVector<Node> nodes;
    nodes.push_back(r_model_part.CreateNewNode(0, 0.0, 1.0, 0.0));
    nodes.push_back(r_model_part.CreateNewNode(1, 1.0, 1.0, 0.0));
    nodes.push_back(r_model_part.CreateNewNode(2, 1.0, 1.0, 1.0));
    nodes.push_back(r_model_part.CreateNewNode(3, 0.0, 1.0, 1.0));
    nodes.push_back(r_model_part.CreateNewNode(4, 0.5, 1.0, 0.0));
    nodes.push_back(r_model_part.CreateNewNode(5, 1.0, 1.0, 0.5));
    nodes.push_back(r_model_part.CreateNewNode(6, 0.5, 1.0, 1.0));
    nodes.push_back(r_model_part.CreateNewNode(7, 0.0, 1.0, 0.5));

    nodes.push_back(r_model_part.CreateNewNode(8, 0.0, 0.0, 0.0));
    nodes.push_back(r_model_part.CreateNewNode(9, 1.0, 0.0, 0.0));
    nodes.push_back(r_model_part.CreateNewNode(10, 1.0, 0.0, 1.0));
    nodes.push_back(r_model_part.CreateNewNode(11, 0.0, 0.0, 1.0));
    nodes.push_back(r_model_part.CreateNewNode(12, 0.5, 0.0, 0.0));
    nodes.push_back(r_model_part.CreateNewNode(13, 1.0, 0.0, 0.5));
    nodes.push_back(r_model_part.CreateNewNode(14, 0.5, 0.0, 1.0));
    nodes.push_back(r_model_part.CreateNewNode(15, 0.0, 0.0, 0.5));

    const auto p_geometry = std::make_shared<QuadrilateralInterfaceGeometry3D8Plus8Noded>(nodes);
    auto       element    = CreateInterfaceElementWithUPwDofs<Interface3D>(
        p_properties, p_geometry, IsDiffOrderElement::Yes, {CalculationContribution::FluidBodyFlow});
    element.Initialize(ProcessInfo{});

    const auto zero_displacement        = array_1d<double, 3>{0.0, 0.0, 0.0};
    const auto prescribed_displacements = PrescribedBoundedArrays{
        {0, zero_displacement},  {1, zero_displacement},  {2, zero_displacement},
        {3, zero_displacement},  {4, zero_displacement},  {5, zero_displacement},
        {6, zero_displacement},  {7, zero_displacement},  {8, zero_displacement},
        {9, zero_displacement},  {10, zero_displacement}, {11, zero_displacement},
        {12, zero_displacement}, {13, zero_displacement}, {14, zero_displacement},
        {15, zero_displacement}};

    const auto prescribed_water_pressures = PrescribedScalars{
        {0, 50.0E3},  {1, 50.0E3},  {2, 40.0E3},  {3, 40.0E3}, {4, 50.0E3},  {5, 45.0E3},
        {6, 40.0E3},  {7, 45.0E3},  {8, 50.0E3},  {9, 50.0E3}, {10, 40.0E3}, {11, 40.0E3},
        {12, 50.0E3}, {13, 45.0E3}, {14, 40.0E3}, {15, 45.0E3}};

    const auto gravity_acceleration = array_1d<double, 3>{0.0, 0.0, -10.0};
    const auto prescribed_volume_accelerations = std::vector<std::pair<std::size_t, array_1d<double, 3>>>{
        {0, gravity_acceleration},  {1, gravity_acceleration},  {2, gravity_acceleration},
        {3, gravity_acceleration},  {4, gravity_acceleration},  {5, gravity_acceleration},
        {6, gravity_acceleration},  {7, gravity_acceleration},  {8, gravity_acceleration},
        {9, gravity_acceleration},  {10, gravity_acceleration}, {11, gravity_acceleration},
        {12, gravity_acceleration}, {13, gravity_acceleration}, {14, gravity_acceleration},
        {15, gravity_acceleration}};

    SetVariableOnGeometry(element.GetGeometry(), DISPLACEMENT, prescribed_displacements);
    SetVariableOnGeometry(element.GetGeometry(), WATER_PRESSURE, prescribed_water_pressures);
    SetVariableOnGeometry(element.GetGeometry(), VOLUME_ACCELERATION, prescribed_volume_accelerations);

    // Act
    Vector actual_right_hand_side;
    element.CalculateRightHandSide(actual_right_hand_side, ProcessInfo{});

    // Assert
    constexpr auto number_of_u_dofs        = std::size_t{16 * 3};
    constexpr auto number_of_pw_dofs       = std::size_t{8};
    const Vector   expected_u_block_vector = ZeroVector(number_of_u_dofs);
    // The fluid body flow of a vertical interface subjected to vertical gravity should be zero
    const Vector   expected_p_block_vector = ZeroVector(number_of_pw_dofs);
    AssertRHSVectorBlocksAreNear(actual_right_hand_side, expected_u_block_vector,
                                 expected_p_block_vector, number_of_u_dofs, number_of_pw_dofs);
}

KRATOS_TEST_CASE_IN_SUITE(UPwLineInterfaceElement_Inclined3DInterfaceFluidBodyFlowAndPermeabilityContributions,
                          KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // Arrange
    constexpr auto normal_stiffness = 20.0;
    constexpr auto shear_stiffness  = 10.0;
    const auto     p_properties =
        CreateElasticMaterialProperties<InterfacePlaneStrain>(normal_stiffness, shear_stiffness);
    p_properties->SetValue(TRANSVERSAL_PERMEABILITY, 5.0E-3);
    p_properties->SetValue(DYNAMIC_VISCOSITY, 2.0E-1);
    p_properties->SetValue(RETENTION_LAW, "SaturatedLaw");
    p_properties->SetValue(DENSITY_WATER, 1000.0);

    Model model;
    auto& r_model_part = CreateModelPartWithUPwVariables(model);

    PointerVector<Node> nodes;
    nodes.push_back(r_model_part.CreateNewNode(0, 0.0, 0.0, 0.0));
    nodes.push_back(r_model_part.CreateNewNode(1, sqrt3 / 2.0, 0.0, 1.0 / 2.0));
    nodes.push_back(r_model_part.CreateNewNode(2, sqrt3 / 2.0, 1.0, 1.0 / 2.0));
    nodes.push_back(r_model_part.CreateNewNode(3, 0.0, 1.0, 0.0));
    nodes.push_back(r_model_part.CreateNewNode(4, sqrt3 / 4.0, 0.0, 1.0 / 4.0));
    nodes.push_back(r_model_part.CreateNewNode(5, sqrt3 / 2.0, 0.5, 1.0 / 2.0));
    nodes.push_back(r_model_part.CreateNewNode(6, sqrt3 / 4.0, 1.0, 1.0 / 4.0));
    nodes.push_back(r_model_part.CreateNewNode(7, 0.0, 0.5, 0.0));
    nodes.push_back(r_model_part.CreateNewNode(8, 0.0, 0.0, 1.0));
    nodes.push_back(r_model_part.CreateNewNode(9, sqrt3 / 2.0, 0.0, 3.0 / 2.0));
    nodes.push_back(r_model_part.CreateNewNode(10, sqrt3 / 2.0, 1.0, 3.0 / 2.0));
    nodes.push_back(r_model_part.CreateNewNode(11, 0.0, 1.0, 1.0));
    nodes.push_back(r_model_part.CreateNewNode(12, sqrt3 / 4.0, 0.0, 5.0 / 4.0));
    nodes.push_back(r_model_part.CreateNewNode(13, sqrt3 / 2.0, 0.5, 3.0 / 2.0));
    nodes.push_back(r_model_part.CreateNewNode(14, sqrt3 / 4.0, 1.0, 5.0 / 4.0));
    nodes.push_back(r_model_part.CreateNewNode(15, 0.0, 0.5, 1.0));

    const auto p_geometry = std::make_shared<QuadrilateralInterfaceGeometry3D8Plus8Noded>(nodes);
    auto       element    = CreateInterfaceElementWithUPwDofs<Interface3D>(
        p_properties, p_geometry, IsDiffOrderElement::Yes,
        {CalculationContribution::Permeability, CalculationContribution::FluidBodyFlow});
    element.Initialize(ProcessInfo{});

    const auto zero_displacement        = array_1d<double, 3>{0.0, 0.0, 0.0};
    const auto prescribed_displacements = PrescribedBoundedArrays{
        {0, zero_displacement},  {1, zero_displacement},  {2, zero_displacement},
        {3, zero_displacement},  {4, zero_displacement},  {5, zero_displacement},
        {6, zero_displacement},  {7, zero_displacement},  {8, zero_displacement},
        {9, zero_displacement},  {10, zero_displacement}, {11, zero_displacement},
        {12, zero_displacement}, {13, zero_displacement}, {14, zero_displacement},
        {15, zero_displacement}};

    const auto prescribed_water_pressures = PrescribedScalars{
        {0, 50.0E3},  {1, 45.0E3},  {2, 45.0E3},  {3, 50.0E3}, {4, 47.5E3},  {5, 45.0E3},
        {6, 47.5E3},  {7, 50.0E3},  {8, 40.0E3},  {9, 35.0E3}, {10, 35.0E3}, {11, 40.0E3},
        {12, 37.5E3}, {13, 35.0E3}, {14, 37.5E3}, {15, 40.0E3}};

    const auto gravity_acceleration = array_1d<double, 3>{0.0, 0.0, -10.0};
    const auto prescribed_volume_accelerations = std::vector<std::pair<std::size_t, array_1d<double, 3>>>{
        {0, gravity_acceleration},  {1, gravity_acceleration},  {2, gravity_acceleration},
        {3, gravity_acceleration},  {4, gravity_acceleration},  {5, gravity_acceleration},
        {6, gravity_acceleration},  {7, gravity_acceleration},  {8, gravity_acceleration},
        {9, gravity_acceleration},  {10, gravity_acceleration}, {11, gravity_acceleration},
        {12, gravity_acceleration}, {13, gravity_acceleration}, {14, gravity_acceleration},
        {15, gravity_acceleration}};

    SetVariableOnGeometry(element.GetGeometry(), DISPLACEMENT, prescribed_displacements);
    SetVariableOnGeometry(element.GetGeometry(), WATER_PRESSURE, prescribed_water_pressures);
    SetVariableOnGeometry(element.GetGeometry(), VOLUME_ACCELERATION, prescribed_volume_accelerations);

    // Act
    Vector actual_right_hand_side;
    element.CalculateRightHandSide(actual_right_hand_side, ProcessInfo{});

    // Assert
    constexpr auto number_of_u_dofs        = std::size_t{16 * 3};
    constexpr auto number_of_pw_dofs       = std::size_t{8};
    const Vector   expected_u_block_vector = ZeroVector(number_of_u_dofs);
    constexpr auto flow                    = (1.0 - 0.5 * sqrt3) * 62.5;
    const auto     expected_p_block_vector =
        UblasUtilities::CreateVector({flow, flow, flow, flow, -flow, -flow, -flow, -flow});
    AssertRHSVectorBlocksAreNear(actual_right_hand_side, expected_u_block_vector,
                                 expected_p_block_vector, number_of_u_dofs, number_of_pw_dofs);
}

KRATOS_TEST_CASE_IN_SUITE(UPwLineInterfaceElement_2Plus2Element_UPCouplingContribution,
                          KratosGeoMechanicsFastSuiteWithoutKernel)
{
    const auto expected_up_block_matrix =
        UblasUtilities::CreateMatrix({{0, 0, 0, 0},
                                      {-0.080877192, 0, -0.080877192, 0},
                                      {0, 0, 0, 0},
                                      {0, -0.080877192, 0, -0.080877192},
                                      {0, 0, 0, 0},
                                      {0.080877192, 0, 0.080877192, 0},
                                      {0, 0, 0, 0},
                                      {0, 0.080877192, 0, 0.080877192}});
    const auto expected_up_block_vector = UblasUtilities::CreateVector(
        {0, 8.1685964, 0, 8.1685964, 0, -8.1685964, 0, -8.1685964, 0, 0, 0, 0});

    GeneralizedCouplingContributionTest<InterfacePlaneStrain>(
        CreateHorizontalUnitLength2Plus2NodedLineInterfaceElementWithUPwDofs,
        {CalculationContribution::UPCoupling}, IsDiffOrderElement::No, 8, 4,
        expected_up_block_matrix, expected_up_block_vector);
}

KRATOS_TEST_CASE_IN_SUITE(UPwLineInterfaceElement_3Plus3Element_UPCouplingContribution,
                          KratosGeoMechanicsFastSuiteWithoutKernel)
{
    const auto expected_up_block_matrix =
        UblasUtilities::CreateMatrix({{0, 0, 0, 0, 0, 0},
                                      {-0.026959064, 0, 0, -0.026959064, 0, 0},
                                      {0, 0, 0, 0, 0, 0},
                                      {0, -0.026959064, 0, 0, -0.026959064, 0},
                                      {0, 0, 0, 0, 0, 0},
                                      {0, 0, -0.10783626, 0, 0, -0.10783626},
                                      {0, 0, 0, 0, 0, 0},
                                      {0.026959064, 0, 0, 0.026959064, 0, 0},
                                      {0, 0, 0, 0, 0, 0},
                                      {0, 0.026959064, 0, 0, 0.026959064, 0},
                                      {0, 0, 0, 0, 0, 0},
                                      {0, 0, 0.10783626, 0, 0, 0.10783626}});
    const auto expected_up_block_vector =
        UblasUtilities::CreateVector({0, 2.7228655, 0, 2.7228655, 0, 10.891462, 0, -2.7228655, 0,
                                      -2.7228655, 0, -10.891462, 0, 0, 0, 0, 0, 0});

    GeneralizedCouplingContributionTest<InterfacePlaneStrain>(
        CreateHorizontalUnitLength3Plus3NodedLineInterfaceElementWithUPwDoF,
        {CalculationContribution::UPCoupling}, IsDiffOrderElement::No, 12, 6,
        expected_up_block_matrix, expected_up_block_vector);
}

KRATOS_TEST_CASE_IN_SUITE(UPwLineInterfaceElement_3Plus3Element_UPCouplingContribution_DiffOrder,
                          KratosGeoMechanicsFastSuiteWithoutKernel)
{
    const auto expected_up_block_matrix =
        UblasUtilities::CreateMatrix({{0, 0, 0, 0},
                                      {-0.026959064, 0, -0.026959064, 0},
                                      {0, 0, 0, 0},
                                      {0, -0.026959064, 0, -0.026959064},
                                      {0, 0, 0, 0},
                                      {-0.053918128, -0.053918128, -0.053918128, -0.053918128},
                                      {0, 0, 0, 0},
                                      {0.026959064, 0, 0.026959064, 0},
                                      {0, 0, 0, 0},
                                      {0, 0.026959064, 0, 0.026959064},
                                      {0, 0, 0, 0},
                                      {0.053918128, 0.053918128, 0.053918128, 0.053918128}});
    const auto expected_up_block_vector = UblasUtilities::CreateVector(
        {0, 2.7228655, 0, 2.7228655, 0, 10.891462, 0, -2.7228655, 0, -2.7228655, 0, -10.891462, 0, 0, 0, 0});
    GeneralizedCouplingContributionTest<InterfacePlaneStrain>(
        CreateHorizontalUnitLength3Plus3NodedLineInterfaceElementWithUPwDoF,
        {CalculationContribution::UPCoupling}, IsDiffOrderElement::Yes, 12, 4,
        expected_up_block_matrix, expected_up_block_vector);
}

KRATOS_TEST_CASE_IN_SUITE(UPwTriangleInterfaceElement_3Plus3Element_UPCouplingContribution,
                          KratosGeoMechanicsFastSuiteWithoutKernel)
{
    const auto expected_up_block_matrix =
        UblasUtilities::CreateMatrix({{0, 0, 0, 0, 0, 0},
                                      {0, 0, 0, 0, 0, 0},
                                      {-0.026959064, 0, 0, -0.026959064, 0, 0},
                                      {0, 0, 0, 0, 0, 0},
                                      {0, 0, 0, 0, 0, 0},
                                      {0, -0.026959064, 0, 0, -0.026959064, 0},
                                      {0, 0, 0, 0, 0, 0},
                                      {0, 0, 0, 0, 0, 0},
                                      {0, 0, -0.026959064, 0, 0, -0.026959064},
                                      {0, 0, 0, 0, 0, 0},
                                      {0, 0, 0, 0, 0, 0},
                                      {0.026959064, 0, 0, 0.026959064, 0, 0},
                                      {0, 0, 0, 0, 0, 0},
                                      {0, 0, 0, 0, 0, 0},
                                      {0, 0.026959064, 0, 0, 0.026959064, 0},
                                      {0, 0, 0, 0, 0, 0},
                                      {0, 0, 0, 0, 0, 0},
                                      {0, 0, 0.026959064, 0, 0, 0.026959064}});
    const auto expected_up_block_vector = UblasUtilities::CreateVector(
        {0, 0, 2.7228655,  0, 0, 2.7228655,  0, 0, 2.7228655, 0, 0, -2.7228655,
         0, 0, -2.7228655, 0, 0, -2.7228655, 0, 0, 0,         0, 0, 0});
    GeneralizedCouplingContributionTest<InterfaceThreeDimensionalSurface>(
        CreateHorizontal3Plus3NodedTriangleInterfaceElementWithUPwDofs, {CalculationContribution::UPCoupling},
        IsDiffOrderElement::No, 18, 6, expected_up_block_matrix, expected_up_block_vector);
}

KRATOS_TEST_CASE_IN_SUITE(UPwTriangleInterfaceElement_6Plus6Element_UPCouplingContribution,
                          KratosGeoMechanicsFastSuiteWithoutKernel)
{
    const auto expected_up_block_matrix =
        UblasUtilities::CreateMatrix({{0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0},
                                      {0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0},
                                      {-0.0026579359, 0, 0, 0, 0, 0, -0.0026579359, 0, 0, 0, 0, 0},
                                      {0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0},
                                      {0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0},
                                      {0, -0.0026579359, 0, 0, 0, 0, 0, -0.0026579359, 0, 0, 0, 0},
                                      {0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0},
                                      {0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0},
                                      {0, 0, -0.0026579359, 0, 0, 0, 0, 0, -0.0026579359, 0, 0, 0},
                                      {0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0},
                                      {0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0},
                                      {0, 0, 0, -0.024301128, 0, 0, 0, 0, 0, -0.024301128, 0, 0},
                                      {0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0},
                                      {0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0},
                                      {0, 0, 0, 0, -0.024301128, 0, 0, 0, 0, 0, -0.024301128, 0},
                                      {0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0},
                                      {0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0},
                                      {0, 0, 0, 0, 0, -0.024301128, 0, 0, 0, 0, 0, -0.024301128},
                                      {0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0},
                                      {0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0},
                                      {0.0026579359, 0, 0, 0, 0, 0, 0.0026579359, 0, 0, 0, 0, 0},
                                      {0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0},
                                      {0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0},
                                      {0, 0.0026579359, 0, 0, 0, 0, 0, 0.0026579359, 0, 0, 0, 0},
                                      {0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0},
                                      {0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0},
                                      {0, 0, 0.0026579359, 0, 0, 0, 0, 0, 0.0026579359, 0, 0, 0},
                                      {0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0},
                                      {0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0},
                                      {0, 0, 0, 0.024301128, 0, 0, 0, 0, 0, 0.024301128, 0, 0},
                                      {0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0},
                                      {0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0},
                                      {0, 0, 0, 0, 0.024301128, 0, 0, 0, 0, 0, 0.024301128, 0},
                                      {0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0},
                                      {0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0},
                                      {0, 0, 0, 0, 0, 0.024301128, 0, 0, 0, 0, 0, 0.024301128}});
    const auto expected_up_block_vector = UblasUtilities::CreateVector(
        {0, 0, 0.26845153,  0, 0, 0.26845153, 0, 0, 0.26845153,  0, 0, 2.454414,
         0, 0, 2.454414,    0, 0, 2.454414,   0, 0, -0.26845153, 0, 0, -0.26845153,
         0, 0, -0.26845153, 0, 0, -2.454414,  0, 0, -2.454414,   0, 0, -2.454414,
         0, 0, 0,           0, 0, 0,          0, 0, 0,           0, 0, 0});
    GeneralizedCouplingContributionTest<InterfaceThreeDimensionalSurface>(
        CreateHorizontal6Plus6NodedTriangleInterfaceElementWithUPwDoF, {CalculationContribution::UPCoupling},
        IsDiffOrderElement::No, 36, 12, expected_up_block_matrix, expected_up_block_vector);
}

KRATOS_TEST_CASE_IN_SUITE(UPwTriangleInterfaceElement_6Plus6Element_UPCouplingContribution_DiffOrder,
                          KratosGeoMechanicsFastSuiteWithoutKernel)
{
    const auto expected_up_block_matrix =
        UblasUtilities::CreateMatrix({{0, 0, 0, 0, 0, 0},
                                      {0, 0, 0, 0, 0, 0},
                                      {-0.0026579359, 0, 0, -0.0026579359, 0, 0},
                                      {0, 0, 0, 0, 0, 0},
                                      {0, 0, 0, 0, 0, 0},
                                      {0, -0.0026579359, 0, 0, -0.0026579359, 0},
                                      {0, 0, 0, 0, 0, 0},
                                      {0, 0, 0, 0, 0, 0},
                                      {0, 0, -0.0026579359, 0, 0, -0.0026579359},
                                      {0, 0, 0, 0, 0, 0},
                                      {0, 0, 0, 0, 0, 0},
                                      {-0.012150564, -0.012150564, 0, -0.012150564, -0.012150564, 0},
                                      {0, 0, 0, 0, 0, 0},
                                      {0, 0, 0, 0, 0, 0},
                                      {0, -0.012150564, -0.012150564, 0, -0.012150564, -0.012150564},
                                      {0, 0, 0, 0, 0, 0},
                                      {0, 0, 0, 0, 0, 0},
                                      {-0.012150564, 0, -0.012150564, -0.012150564, 0, -0.012150564},
                                      {0, 0, 0, 0, 0, 0},
                                      {0, 0, 0, 0, 0, 0},
                                      {0.0026579359, 0, 0, 0.0026579359, 0, 0},
                                      {0, 0, 0, 0, 0, 0},
                                      {0, 0, 0, 0, 0, 0},
                                      {0, 0.0026579359, 0, 0, 0.0026579359, 0},
                                      {0, 0, 0, 0, 0, 0},
                                      {0, 0, 0, 0, 0, 0},
                                      {0, 0, 0.0026579359, 0, 0, 0.0026579359},
                                      {0, 0, 0, 0, 0, 0},
                                      {0, 0, 0, 0, 0, 0},
                                      {0.012150564, 0.012150564, 0, 0.012150564, 0.012150564, 0},
                                      {0, 0, 0, 0, 0, 0},
                                      {0, 0, 0, 0, 0, 0},
                                      {0, 0.012150564, 0.012150564, 0, 0.012150564, 0.012150564},
                                      {0, 0, 0, 0, 0, 0},
                                      {0, 0, 0, 0, 0, 0},
                                      {0.012150564, 0, 0.012150564, 0.012150564, 0, 0.012150564}});
    const auto expected_up_block_vector = UblasUtilities::CreateVector(
        {0, 0, 0.26845153,  0, 0, 0.26845153, 0, 0, 0.26845153,  0, 0, 2.454414,
         0, 0, 2.454414,    0, 0, 2.454414,   0, 0, -0.26845153, 0, 0, -0.26845153,
         0, 0, -0.26845153, 0, 0, -2.454414,  0, 0, -2.454414,   0, 0, -2.454414,
         0, 0, 0,           0, 0, 0});
    GeneralizedCouplingContributionTest<InterfaceThreeDimensionalSurface>(
        CreateHorizontal6Plus6NodedTriangleInterfaceElementWithUPwDoF, {CalculationContribution::UPCoupling},
        IsDiffOrderElement::Yes, 36, 6, expected_up_block_matrix, expected_up_block_vector);
}

KRATOS_TEST_CASE_IN_SUITE(UPwQuadrilateralInterfaceElement_4Plus4Element_UPCouplingContribution,
                          KratosGeoMechanicsFastSuiteWithoutKernel)
{
    const auto expected_up_block_matrix =
        UblasUtilities::CreateMatrix({{0, 0, 0, 0, 0, 0, 0, 0},
                                      {0, 0, 0, 0, 0, 0, 0, 0},
                                      {-0.040438596, 0, 0, 0, -0.040438596, 0, 0, 0},
                                      {0, 0, 0, 0, 0, 0, 0, 0},
                                      {0, 0, 0, 0, 0, 0, 0, 0},
                                      {0, -0.040438596, 0, 0, 0, -0.040438596, 0, 0},
                                      {0, 0, 0, 0, 0, 0, 0, 0},
                                      {0, 0, 0, 0, 0, 0, 0, 0},
                                      {0, 0, -0.040438596, 0, 0, 0, -0.040438596, 0},
                                      {0, 0, 0, 0, 0, 0, 0, 0},
                                      {0, 0, 0, 0, 0, 0, 0, 0},
                                      {0, 0, 0, -0.040438596, 0, 0, 0, -0.040438596},
                                      {0, 0, 0, 0, 0, 0, 0, 0},
                                      {0, 0, 0, 0, 0, 0, 0, 0},
                                      {0.040438596, 0, 0, 0, 0.040438596, 0, 0, 0},
                                      {0, 0, 0, 0, 0, 0, 0, 0},
                                      {0, 0, 0, 0, 0, 0, 0, 0},
                                      {0, 0.040438596, 0, 0, 0, 0.040438596, 0, 0},
                                      {0, 0, 0, 0, 0, 0, 0, 0},
                                      {0, 0, 0, 0, 0, 0, 0, 0},
                                      {0, 0, 0.040438596, 0, 0, 0, 0.040438596, 0},
                                      {0, 0, 0, 0, 0, 0, 0, 0},
                                      {0, 0, 0, 0, 0, 0, 0, 0},
                                      {0, 0, 0, 0.040438596, 0, 0, 0, 0.040438596}});
    const auto expected_up_block_vector = UblasUtilities::CreateVector(
        {0, 0, 4.0842982,  0, 0, 4.0842982,  0, 0, 4.0842982,  0, 0, 4.0842982,
         0, 0, -4.0842982, 0, 0, -4.0842982, 0, 0, -4.0842982, 0, 0, -4.0842982,
         0, 0, 0,          0, 0, 0,          0, 0});
    GeneralizedCouplingContributionTest<InterfaceThreeDimensionalSurface>(
        CreateHorizontal4Plus4NodedQuadrilateralInterfaceElementWithUPwDoF,
        {CalculationContribution::UPCoupling}, IsDiffOrderElement::No, 24, 8,
        expected_up_block_matrix, expected_up_block_vector);
}

KRATOS_TEST_CASE_IN_SUITE(UPwQuadrilateralInterfaceElement_8Plus8Element_UPCouplingContribution,
                          KratosGeoMechanicsFastSuiteWithoutKernel)
{
    const auto expected_up_block_matrix = UblasUtilities::CreateMatrix(
        {{0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0},
         {0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0},
         {-0.0063850415, 0, 0, 0, 0, 0, 0, 0, -0.0063850415, 0, 0, 0, 0, 0, 0, 0},
         {0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0},
         {0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0},
         {0, -0.0063850415, 0, 0, 0, 0, 0, 0, 0, -0.0063850415, 0, 0, 0, 0, 0, 0},
         {0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0},
         {0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0},
         {0, 0, -0.0063850415, 0, 0, 0, 0, 0, 0, 0, -0.0063850415, 0, 0, 0, 0, 0},
         {0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0},
         {0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0},
         {0, 0, 0, -0.0063850415, 0, 0, 0, 0, 0, 0, 0, -0.0063850415, 0, 0, 0, 0},
         {0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0},
         {0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0},
         {0, 0, 0, 0, -0.034053555, 0, 0, 0, 0, 0, 0, 0, -0.034053555, 0, 0, 0},
         {0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0},
         {0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0},
         {0, 0, 0, 0, 0, -0.034053555, 0, 0, 0, 0, 0, 0, 0, -0.034053555, 0, 0},
         {0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0},
         {0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0},
         {0, 0, 0, 0, 0, 0, -0.034053555, 0, 0, 0, 0, 0, 0, 0, -0.034053555, 0},
         {0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0},
         {0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0},
         {0, 0, 0, 0, 0, 0, 0, -0.034053555, 0, 0, 0, 0, 0, 0, 0, -0.034053555},
         {0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0},
         {0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0},
         {0.0063850415, 0, 0, 0, 0, 0, 0, 0, 0.0063850415, 0, 0, 0, 0, 0, 0, 0},
         {0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0},
         {0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0},
         {0, 0.0063850415, 0, 0, 0, 0, 0, 0, 0, 0.0063850415, 0, 0, 0, 0, 0, 0},
         {0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0},
         {0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0},
         {0, 0, 0.0063850415, 0, 0, 0, 0, 0, 0, 0, 0.0063850415, 0, 0, 0, 0, 0},
         {0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0},
         {0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0},
         {0, 0, 0, 0.0063850415, 0, 0, 0, 0, 0, 0, 0, 0.0063850415, 0, 0, 0, 0},
         {0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0},
         {0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0},
         {0, 0, 0, 0, 0.034053555, 0, 0, 0, 0, 0, 0, 0, 0.034053555, 0, 0, 0},
         {0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0},
         {0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0},
         {0, 0, 0, 0, 0, 0.034053555, 0, 0, 0, 0, 0, 0, 0, 0.034053555, 0, 0},
         {0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0},
         {0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0},
         {0, 0, 0, 0, 0, 0, 0.034053555, 0, 0, 0, 0, 0, 0, 0, 0.034053555, 0},
         {0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0},
         {0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0},
         {0, 0, 0, 0, 0, 0, 0, 0.034053555, 0, 0, 0, 0, 0, 0, 0, 0.034053555}});
    const auto expected_up_block_vector = UblasUtilities::CreateVector(
        {0, 0, 0.64488919,  0, 0, 0.64488919,  0, 0, 0.64488919,  0, 0, 0.64488919,
         0, 0, 3.439409,    0, 0, 3.439409,    0, 0, 3.439409,    0, 0, 3.439409,
         0, 0, -0.64488919, 0, 0, -0.64488919, 0, 0, -0.64488919, 0, 0, -0.64488919,
         0, 0, -3.439409,   0, 0, -3.439409,   0, 0, -3.439409,   0, 0, -3.439409,
         0, 0, 0,           0, 0, 0,           0, 0, 0,           0, 0, 0,
         0, 0, 0,           0});
    GeneralizedCouplingContributionTest<InterfaceThreeDimensionalSurface>(
        CreateHorizontal8Plus8NodedQuadrilateralInterfaceElementWithUPwDoF,
        {CalculationContribution::UPCoupling}, IsDiffOrderElement::No, 48, 16,
        expected_up_block_matrix, expected_up_block_vector);
}

KRATOS_TEST_CASE_IN_SUITE(UPwQuadrilateralInterfaceElement_8Plus8Element_UPCouplingContribution_DiffOrder,
                          KratosGeoMechanicsFastSuiteWithoutKernel)
{
    const auto expected_up_block_matrix = UblasUtilities::CreateMatrix(
        {{0, 0, 0, 0, 0, 0, 0, 0},
         {0, 0, 0, 0, 0, 0, 0, 0},
         {-0.0063850415, 0, 0, 0, -0.0063850415, 0, 0, 0},
         {0, 0, 0, 0, 0, 0, 0, 0},
         {0, 0, 0, 0, 0, 0, 0, 0},
         {0, -0.0063850415, 0, 0, 0, -0.0063850415, 0, 0},
         {0, 0, 0, 0, 0, 0, 0, 0},
         {0, 0, 0, 0, 0, 0, 0, 0},
         {0, 0, -0.0063850415, 0, 0, 0, -0.0063850415, 0},
         {0, 0, 0, 0, 0, 0, 0, 0},
         {0, 0, 0, 0, 0, 0, 0, 0},
         {0, 0, 0, -0.0063850415, 0, 0, 0, -0.0063850415},
         {0, 0, 0, 0, 0, 0, 0, 0},
         {0, 0, 0, 0, 0, 0, 0, 0},
         {-0.017026777, -0.017026777, 0, 0, -0.017026777, -0.017026777, 0, 0},
         {0, 0, 0, 0, 0, 0, 0, 0},
         {0, 0, 0, 0, 0, 0, 0, 0},
         {0, -0.017026777, -0.017026777, 0, 0, -0.017026777, -0.017026777, 0},
         {0, 0, 0, 0, 0, 0, 0, 0},
         {0, 0, 0, 0, 0, 0, 0, 0},
         {0, 0, -0.017026777, -0.017026777, 0, 0, -0.017026777, -0.017026777},
         {0, 0, 0, 0, 0, 0, 0, 0},
         {0, 0, 0, 0, 0, 0, 0, 0},
         {-0.017026777, 0, 0, -0.017026777, -0.017026777, 0, 0, -0.017026777},
         {0, 0, 0, 0, 0, 0, 0, 0},
         {0, 0, 0, 0, 0, 0, 0, 0},
         {0.0063850415, 0, 0, 0, 0.0063850415, 0, 0, 0},
         {0, 0, 0, 0, 0, 0, 0, 0},
         {0, 0, 0, 0, 0, 0, 0, 0},
         {0, 0.0063850415, 0, 0, 0, 0.0063850415, 0, 0},
         {0, 0, 0, 0, 0, 0, 0, 0},
         {0, 0, 0, 0, 0, 0, 0, 0},
         {0, 0, 0.0063850415, 0, 0, 0, 0.0063850415, 0},
         {0, 0, 0, 0, 0, 0, 0, 0},
         {0, 0, 0, 0, 0, 0, 0, 0},
         {0, 0, 0, 0.0063850415, 0, 0, 0, 0.0063850415},
         {0, 0, 0, 0, 0, 0, 0, 0},
         {0, 0, 0, 0, 0, 0, 0, 0},
         {0.017026777, 0.017026777, 0, 0, 0.017026777, 0.017026777, 0, 0},
         {0, 0, 0, 0, 0, 0, 0, 0},
         {0, 0, 0, 0, 0, 0, 0, 0},
         {0, 0.017026777, 0.017026777, 0, 0, 0.017026777, 0.017026777, 0},
         {0, 0, 0, 0, 0, 0, 0, 0},
         {0, 0, 0, 0, 0, 0, 0, 0},
         {0, 0, 0.017026777, 0.017026777, 0, 0, 0.017026777, 0.017026777},
         {0, 0, 0, 0, 0, 0, 0, 0},
         {0, 0, 0, 0, 0, 0, 0, 0},
         {0.017026777, 0, 0, 0.017026777, 0.017026777, 0, 0, 0.017026777}});
    const auto expected_up_block_vector = UblasUtilities::CreateVector(
        {0, 0, 0.64488919,  0, 0, 0.64488919,  0, 0, 0.64488919,  0, 0, 0.64488919,
         0, 0, 3.439409,    0, 0, 3.439409,    0, 0, 3.439409,    0, 0, 3.439409,
         0, 0, -0.64488919, 0, 0, -0.64488919, 0, 0, -0.64488919, 0, 0, -0.64488919,
         0, 0, -3.439409,   0, 0, -3.439409,   0, 0, -3.439409,   0, 0, -3.439409,
         0, 0, 0,           0, 0, 0,           0, 0});

    GeneralizedCouplingContributionTest<InterfaceThreeDimensionalSurface>(
        CreateHorizontal8Plus8NodedQuadrilateralInterfaceElementWithUPwDoF,
        {CalculationContribution::UPCoupling}, IsDiffOrderElement::Yes, 48, 8,
        expected_up_block_matrix, expected_up_block_vector);
}

KRATOS_TEST_CASE_IN_SUITE(UPwLineInterfaceElement_2Plus2Element_PUCouplingContribution,
                          KratosGeoMechanicsFastSuiteWithoutKernel)
{
    const auto expected_pu_block_matrix =
        UblasUtilities::CreateMatrix({{0, -0.09136788, 0, 0, 0, 0.09136788, 0, 0},
                                      {0, 0, 0, -0.09136788, 0, 0, 0, 0.09136788},
                                      {0, -0.09136788, 0, 0, 0, 0.09136788, 0, 0},
                                      {0, 0, 0, -0.09136788, 0, 0, 0, 0.09136788}});
    const auto expected_p_block_vector =
        UblasUtilities::CreateVector({0.04568394, 0.04568394, 0.04568394, 0.04568394});

    GeneralizedCouplingContributionTest<InterfacePlaneStrain>(
        CreateHorizontalUnitLength2Plus2NodedLineInterfaceElementWithUPwDofs,
        {CalculationContribution::PUCoupling}, IsDiffOrderElement::No, 8, 4,
        expected_pu_block_matrix, expected_p_block_vector);
}

KRATOS_TEST_CASE_IN_SUITE(UPwLineInterfaceElement_3Plus3Element_PUCouplingContribution,
                          KratosGeoMechanicsFastSuiteWithoutKernel)
{
    const auto expected_pu_block_matrix =
        UblasUtilities::CreateMatrix({{0, -0.03045596, 0, 0, 0, 0, 0, 0.03045596, 0, 0, 0, 0},
                                      {0, 0, 0, -0.03045596, 0, 0, 0, 0, 0, 0.03045596, 0, 0},
                                      {0, 0, 0, 0, 0, -0.12182384, 0, 0, 0, 0, 0, 0.12182384},
                                      {0, -0.03045596, 0, 0, 0, 0, 0, 0.03045596, 0, 0, 0, 0},
                                      {0, 0, 0, -0.03045596, 0, 0, 0, 0, 0, 0.03045596, 0, 0},
                                      {0, 0, 0, 0, 0, -0.12182384, 0, 0, 0, 0, 0, 0.12182384}});
    const auto expected_p_block_vector = UblasUtilities::CreateVector(
        {0.01522798, 0.01522798, 0.06091192, 0.01522798, 0.01522798, 0.06091192});

    GeneralizedCouplingContributionTest<InterfacePlaneStrain>(
        CreateHorizontalUnitLength3Plus3NodedLineInterfaceElementWithUPwDoF,
        {CalculationContribution::PUCoupling}, IsDiffOrderElement::No, 12, 6,
        expected_pu_block_matrix, expected_p_block_vector);
}

KRATOS_TEST_CASE_IN_SUITE(UPwLineInterfaceElement_3Plus3Element_PUCouplingContribution_DiffOrder,
                          KratosGeoMechanicsFastSuiteWithoutKernel)
{
    const auto expected_pu_block_matrix = UblasUtilities::CreateMatrix(
        {{0, -0.03045596, 0, 0, 0, -0.06091192, 0, 0.03045596, 0, 0, 0, 0.06091192},
         {0, 0, 0, -0.03045596, 0, -0.06091192, 0, 0, 0, 0.03045596, 0, 0.06091192},
         {0, -0.03045596, 0, 0, 0, -0.06091192, 0, 0.03045596, 0, 0, 0, 0.06091192},
         {0, 0, 0, -0.03045596, 0, -0.06091192, 0, 0, 0, 0.03045596, 0, 0.06091192}});
    const auto expected_p_block_vector =
        UblasUtilities::CreateVector({0.04568394, 0.04568394, 0.04568394, 0.04568394});
    GeneralizedCouplingContributionTest<InterfacePlaneStrain>(
        CreateHorizontalUnitLength3Plus3NodedLineInterfaceElementWithUPwDoF,
        {CalculationContribution::PUCoupling}, IsDiffOrderElement::Yes, 12, 4,
        expected_pu_block_matrix, expected_p_block_vector);
}

KRATOS_TEST_CASE_IN_SUITE(UPwTriangleInterfaceElement_3Plus3Element_PUCouplingContribution,
                          KratosGeoMechanicsFastSuiteWithoutKernel)
{
    const auto expected_pu_block_matrix = UblasUtilities::CreateMatrix(
        {{0, 0, -0.03045596, 0, 0, 0, 0, 0, 0, 0, 0, 0.03045596, 0, 0, 0, 0, 0, 0},
         {0, 0, 0, 0, 0, -0.03045596, 0, 0, 0, 0, 0, 0, 0, 0, 0.03045596, 0, 0, 0},
         {0, 0, 0, 0, 0, 0, 0, 0, -0.03045596, 0, 0, 0, 0, 0, 0, 0, 0, 0.03045596},
         {0, 0, -0.03045596, 0, 0, 0, 0, 0, 0, 0, 0, 0.03045596, 0, 0, 0, 0, 0, 0},
         {0, 0, 0, 0, 0, -0.03045596, 0, 0, 0, 0, 0, 0, 0, 0, 0.03045596, 0, 0, 0},
         {0, 0, 0, 0, 0, 0, 0, 0, -0.03045596, 0, 0, 0, 0, 0, 0, 0, 0, 0.03045596}});
    const auto expected_p_block_vector = UblasUtilities::CreateVector(
        {-0.01522798, -0.01522798, -0.01522798, -0.01522798, -0.01522798, -0.01522798});
    GeneralizedCouplingContributionTest<InterfaceThreeDimensionalSurface>(
        CreateHorizontal3Plus3NodedTriangleInterfaceElementWithUPwDofs, {CalculationContribution::PUCoupling},
        IsDiffOrderElement::No, 18, 6, expected_pu_block_matrix, expected_p_block_vector);
}

KRATOS_TEST_CASE_IN_SUITE(UPwTriangleInterfaceElement_6Plus6Element_PUCouplingContribution,
                          KratosGeoMechanicsFastSuiteWithoutKernel)
{
    const auto expected_pu_block_matrix = UblasUtilities::CreateMatrix(
        {{0, 0, -0.0030027003, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
          0, 0, 0.0030027003,  0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0},
         {0, 0, 0, 0, 0, -0.0030027003, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
          0, 0, 0, 0, 0, 0.0030027003,  0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0},
         {0, 0, 0, 0, 0, 0, 0, 0, -0.0030027003, 0, 0, 0, 0, 0, 0, 0, 0, 0,
          0, 0, 0, 0, 0, 0, 0, 0, 0.0030027003,  0, 0, 0, 0, 0, 0, 0, 0, 0},
         {0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, -0.02745326, 0, 0, 0, 0, 0, 0,
          0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0.02745326,  0, 0, 0, 0, 0, 0},
         {0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, -0.02745326, 0, 0, 0,
          0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0.02745326,  0, 0, 0},
         {0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, -0.02745326,
          0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0.02745326},
         {0, 0, -0.0030027003, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
          0, 0, 0.0030027003,  0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0},
         {0, 0, 0, 0, 0, -0.0030027003, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
          0, 0, 0, 0, 0, 0.0030027003,  0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0},
         {0, 0, 0, 0, 0, 0, 0, 0, -0.0030027003, 0, 0, 0, 0, 0, 0, 0, 0, 0,
          0, 0, 0, 0, 0, 0, 0, 0, 0.0030027003,  0, 0, 0, 0, 0, 0, 0, 0, 0},
         {0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, -0.02745326, 0, 0, 0, 0, 0, 0,
          0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0.02745326,  0, 0, 0, 0, 0, 0},
         {0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, -0.02745326, 0, 0, 0,
          0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0.02745326,  0, 0, 0},
         {0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, -0.02745326,
          0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0.02745326}});
    const auto expected_p_block_vector = UblasUtilities::CreateVector(
        {-0.0015013501, -0.0015013501, -0.0015013501, -0.01372663, -0.01372663, -0.01372663,
         -0.0015013501, -0.0015013501, -0.0015013501, -0.01372663, -0.01372663, -0.01372663});
    GeneralizedCouplingContributionTest<InterfaceThreeDimensionalSurface>(
        CreateHorizontal6Plus6NodedTriangleInterfaceElementWithUPwDoF, {CalculationContribution::PUCoupling},
        IsDiffOrderElement::No, 36, 12, expected_pu_block_matrix, expected_p_block_vector);
}

KRATOS_TEST_CASE_IN_SUITE(UPwTriangleInterfaceElement_6Plus6Element_PUCouplingContribution_DiffOrder,
                          KratosGeoMechanicsFastSuiteWithoutKernel)
{
    const auto expected_pu_block_matrix = UblasUtilities::CreateMatrix(
        {{0, 0, -0.0030027003, 0, 0, 0, 0, 0, 0, 0, 0, -0.01372663, 0, 0, 0, 0, 0, -0.01372663,
          0, 0, 0.0030027003,  0, 0, 0, 0, 0, 0, 0, 0, 0.01372663,  0, 0, 0, 0, 0, 0.01372663},
         {0, 0, 0, 0, 0, -0.0030027003, 0, 0, 0, 0, 0, -0.01372663, 0, 0, -0.01372663, 0, 0, 0,
          0, 0, 0, 0, 0, 0.0030027003,  0, 0, 0, 0, 0, 0.01372663,  0, 0, 0.01372663,  0, 0, 0},
         {0, 0, 0, 0, 0, 0, 0, 0, -0.0030027003, 0, 0, 0, 0, 0, -0.01372663, 0, 0, -0.01372663,
          0, 0, 0, 0, 0, 0, 0, 0, 0.0030027003,  0, 0, 0, 0, 0, 0.01372663,  0, 0, 0.01372663},
         {0, 0, -0.0030027003, 0, 0, 0, 0, 0, 0, 0, 0, -0.01372663, 0, 0, 0, 0, 0, -0.01372663,
          0, 0, 0.0030027003,  0, 0, 0, 0, 0, 0, 0, 0, 0.01372663,  0, 0, 0, 0, 0, 0.01372663},
         {0, 0, 0, 0, 0, -0.0030027003, 0, 0, 0, 0, 0, -0.01372663, 0, 0, -0.01372663, 0, 0, 0,
          0, 0, 0, 0, 0, 0.0030027003,  0, 0, 0, 0, 0, 0.01372663,  0, 0, 0.01372663,  0, 0, 0},
         {0, 0, 0, 0, 0, 0, 0, 0, -0.0030027003, 0, 0, 0, 0, 0, -0.01372663, 0, 0, -0.01372663,
          0, 0, 0, 0, 0, 0, 0, 0, 0.0030027003,  0, 0, 0, 0, 0, 0.01372663,  0, 0, 0.01372663}});
    const auto expected_p_block_vector = UblasUtilities::CreateVector(
        {-0.01522798, -0.01522798, -0.01522798, -0.01522798, -0.01522798, -0.01522798});
    GeneralizedCouplingContributionTest<InterfaceThreeDimensionalSurface>(
        CreateHorizontal6Plus6NodedTriangleInterfaceElementWithUPwDoF, {CalculationContribution::PUCoupling},
        IsDiffOrderElement::Yes, 36, 6, expected_pu_block_matrix, expected_p_block_vector);
}

KRATOS_TEST_CASE_IN_SUITE(UPwQuadrilateralInterfaceElement_4Plus4Element_PUCouplingContribution,
                          KratosGeoMechanicsFastSuiteWithoutKernel)
{
    const auto expected_pu_block_matrix =
        UblasUtilities::CreateMatrix({{0, 0, -0.04568394, 0, 0, 0, 0, 0, 0, 0, 0, 0,
                                       0, 0, 0.04568394,  0, 0, 0, 0, 0, 0, 0, 0, 0},
                                      {0, 0, 0, 0, 0, -0.04568394, 0, 0, 0, 0, 0, 0,
                                       0, 0, 0, 0, 0, 0.04568394,  0, 0, 0, 0, 0, 0},
                                      {0, 0, 0, 0, 0, 0, 0, 0, -0.04568394, 0, 0, 0,
                                       0, 0, 0, 0, 0, 0, 0, 0, 0.04568394,  0, 0, 0},
                                      {0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, -0.04568394,
                                       0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0.04568394},
                                      {0, 0, -0.04568394, 0, 0, 0, 0, 0, 0, 0, 0, 0,
                                       0, 0, 0.04568394,  0, 0, 0, 0, 0, 0, 0, 0, 0},
                                      {0, 0, 0, 0, 0, -0.04568394, 0, 0, 0, 0, 0, 0,
                                       0, 0, 0, 0, 0, 0.04568394,  0, 0, 0, 0, 0, 0},
                                      {0, 0, 0, 0, 0, 0, 0, 0, -0.04568394, 0, 0, 0,
                                       0, 0, 0, 0, 0, 0, 0, 0, 0.04568394,  0, 0, 0},
                                      {0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, -0.04568394,
                                       0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0.04568394}});
    const auto expected_p_block_vector =
        UblasUtilities::CreateVector({-0.02284197, -0.02284197, -0.02284197, -0.02284197,
                                      -0.02284197, -0.02284197, -0.02284197, -0.02284197});
    GeneralizedCouplingContributionTest<InterfaceThreeDimensionalSurface>(
        CreateHorizontal4Plus4NodedQuadrilateralInterfaceElementWithUPwDoF,
        {CalculationContribution::PUCoupling}, IsDiffOrderElement::No, 24, 8,
        expected_pu_block_matrix, expected_p_block_vector);
}

KRATOS_TEST_CASE_IN_SUITE(UPwQuadrilateralInterfaceElement_8Plus8Element_PUCouplingContribution,
                          KratosGeoMechanicsFastSuiteWithoutKernel)
{
    const auto expected_pu_block_matrix = UblasUtilities::CreateMatrix(
        {{0, 0, -0.0072132537, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
          0, 0, 0.0072132537,  0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0},
         {0, 0, 0, 0, 0, -0.0072132537, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
          0, 0, 0, 0, 0, 0.0072132537,  0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0},
         {0, 0, 0, 0, 0, 0, 0, 0, -0.0072132537, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
          0, 0, 0, 0, 0, 0, 0, 0, 0.0072132537,  0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0},
         {0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, -0.0072132537, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
          0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0.0072132537,  0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0},
         {0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, -0.038470686, 0, 0, 0, 0, 0, 0, 0, 0, 0,
          0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0.038470686,  0, 0, 0, 0, 0, 0, 0, 0, 0},
         {0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, -0.038470686, 0, 0, 0, 0, 0, 0,
          0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0.038470686,  0, 0, 0, 0, 0, 0},
         {0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, -0.038470686, 0, 0, 0,
          0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0.038470686,  0, 0, 0},
         {0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, -0.038470686,
          0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0.038470686},
         {0, 0, -0.0072132537, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
          0, 0, 0.0072132537,  0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0},
         {0, 0, 0, 0, 0, -0.0072132537, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
          0, 0, 0, 0, 0, 0.0072132537,  0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0},
         {0, 0, 0, 0, 0, 0, 0, 0, -0.0072132537, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
          0, 0, 0, 0, 0, 0, 0, 0, 0.0072132537,  0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0},
         {0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, -0.0072132537, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
          0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0.0072132537,  0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0},
         {0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, -0.038470686, 0, 0, 0, 0, 0, 0, 0, 0, 0,
          0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0.038470686,  0, 0, 0, 0, 0, 0, 0, 0, 0},
         {0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, -0.038470686, 0, 0, 0, 0, 0, 0,
          0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0.038470686,  0, 0, 0, 0, 0, 0},
         {0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, -0.038470686, 0, 0, 0,
          0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0.038470686,  0, 0, 0},
         {0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, -0.038470686,
          0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0.038470686}});
    const auto expected_p_block_vector = UblasUtilities::CreateVector(
        {-0.0036066268, -0.0036066268, -0.0036066268, -0.0036066268, -0.019235343, -0.019235343,
         -0.019235343, -0.019235343, -0.0036066268, -0.0036066268, -0.0036066268, -0.0036066268,
         -0.019235343, -0.019235343, -0.019235343, -0.019235343});

    GeneralizedCouplingContributionTest<InterfaceThreeDimensionalSurface>(
        CreateHorizontal8Plus8NodedQuadrilateralInterfaceElementWithUPwDoF,
        {CalculationContribution::PUCoupling}, IsDiffOrderElement::No, 48, 16,
        expected_pu_block_matrix, expected_p_block_vector);
}

KRATOS_TEST_CASE_IN_SUITE(UPwQuadrilateralInterfaceElement_8Plus8Element_PUCouplingContribution_DiffOrder,
                          KratosGeoMechanicsFastSuiteWithoutKernel)
{
    // clang-format off
    const auto expected_pu_block_matrix =
        UblasUtilities::CreateMatrix(
            {{0, 0, -0.0072132537, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, -0.019235343,  0, 0, 0, 0, 0, 0, 0, 0, -0.019235343,
                0, 0, 0.0072132537,  0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0.019235343,   0, 0, 0, 0, 0, 0, 0, 0, 0.019235343},
               {0, 0, 0, 0, 0, -0.0072132537, 0, 0, 0, 0, 0, 0, 0, 0, -0.019235343, 0, 0, -0.019235343, 0, 0, 0, 0, 0, 0,
               0, 0, 0, 0, 0, 0.0072132537, 0, 0, 0, 0, 0, 0, 0, 0, 0.019235343, 0, 0, 0.019235343, 0, 0, 0, 0, 0, 0},
               {0, 0, 0, 0, 0, 0, 0, 0, -0.0072132537, 0, 0, 0,0, 0, 0, 0, 0, -0.019235343, 0, 0, -0.019235343, 0, 0, 0,
               0, 0, 0, 0, 0, 0, 0, 0, 0.0072132537, 0, 0, 0, 0, 0, 0, 0, 0, 0.019235343, 0, 0, 0.019235343, 0, 0, 0},
               {0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, -0.0072132537, 0, 0, 0, 0, 0, 0, 0, 0, -0.019235343, 0, 0, -0.019235343,
                0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0.0072132537, 0, 0, 0, 0, 0, 0, 0, 0, 0.019235343, 0, 0, 0.019235343},
               {0, 0, -0.0072132537, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, -0.019235343,  0, 0, 0, 0, 0, 0, 0, 0, -0.019235343,
                0, 0, 0.0072132537,  0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0.019235343,   0, 0, 0, 0, 0, 0, 0, 0, 0.019235343},
               {0, 0, 0, 0, 0, -0.0072132537, 0, 0, 0, 0, 0, 0, 0, 0, -0.019235343, 0, 0, -0.019235343, 0, 0, 0, 0, 0, 0,
                0, 0, 0, 0, 0, 0.0072132537, 0, 0, 0, 0, 0, 0, 0, 0, 0.019235343, 0, 0, 0.019235343, 0, 0, 0, 0, 0, 0},
               {0, 0, 0, 0, 0, 0, 0, 0, -0.0072132537, 0, 0, 0, 0, 0, 0, 0, 0, -0.019235343, 0, 0, -0.019235343, 0, 0, 0,
                0, 0, 0, 0, 0, 0, 0, 0, 0.0072132537, 0, 0, 0, 0, 0, 0, 0, 0, 0.019235343, 0, 0, 0.019235343, 0, 0, 0},
               {0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, -0.0072132537, 0, 0, 0, 0, 0, 0, 0, 0, -0.019235343, 0, 0, -0.019235343,
                0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0.0072132537, 0, 0, 0, 0, 0, 0, 0, 0, 0.019235343, 0, 0, 0.019235343}});
    // clang-format on
    const auto expected_p_block_vector =
        UblasUtilities::CreateVector({-0.02284197, -0.02284197, -0.02284197, -0.02284197,
                                      -0.02284197, -0.02284197, -0.02284197, -0.02284197});

    GeneralizedCouplingContributionTest<InterfaceThreeDimensionalSurface>(
        CreateHorizontal8Plus8NodedQuadrilateralInterfaceElementWithUPwDoF,
        {CalculationContribution::PUCoupling}, IsDiffOrderElement::Yes, 48, 8,
        expected_pu_block_matrix, expected_p_block_vector);
}
} // namespace Kratos::Testing
