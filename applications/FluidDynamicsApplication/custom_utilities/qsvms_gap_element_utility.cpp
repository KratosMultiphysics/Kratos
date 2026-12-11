//     |  /           |
//     ' /   __| _` | __|  _ \   __|
//     . \  |   (   | |   (   |\__ `
//    _|\_\_|  \__,_|\__|\___/ ____/
//                    Multi-Physics
//
//   Fluid Dynamics Application
//
//   License:         BSD License
//                    Kratos default license: kratos/license.txt
//
//   Main author:     Nicolò Antonelli
//

#include "custom_utilities/qsvms_gap_element_utility.h"
#include "custom_elements/qs_vms.h"
#include "includes/kratos_components.h"
#include "custom_elements/data_containers/time_integrated_qs_vms/time_integrated_qs_vms_data.h"
#include "fluid_dynamics_application_variables.h"
#include "utilities/gap_quadrature_utility.h"
#include "integration/triangle_gauss_legendre_integration_points.h"

namespace Kratos
{
std::vector<Condition::Pointer> QSVMSGapElementUtility::CreateTwoPhaseInterfaceBatch(
    ModelPart& rWater, ModelPart& rAir, ModelPart& rDestination, ModelPart::IndexType FirstId,
    Properties::Pointer pProperties, const std::vector<ConnectorRecordType>& rSegments)
{
    KRATOS_TRY
    auto& r_root = rDestination.GetRootModelPart();
    KRATOS_ERROR_IF(&rWater.GetRootModelPart() != &r_root || &rAir.GetRootModelPart() != &r_root)
        << "Two-phase interface parts must share a root model part." << std::endl;
    KRATOS_ERROR_IF_NOT(pProperties) << "Two-phase interface requires properties." << std::endl;
    std::vector<Condition::Pointer> result;
    result.reserve(rSegments.size());
    try {
        for (std::size_t i = 0; i < rSegments.size(); ++i) {
            const auto& [water_id, air_id, endpoints] = rSegments[i];
            KRATOS_ERROR_IF(r_root.HasCondition(FirstId+i) || !rWater.HasElement(water_id) || !rAir.HasElement(air_id))
                << "Invalid two-phase interface condition ID or parent." << std::endl;
            auto& r_water = rWater.GetElement(water_id);
            auto& r_air = rAir.GetElement(air_id);
            std::vector<ModelPart::IndexType> ids;
            for (auto* p_parent : {&r_water, &r_air}) {
                KRATOS_ERROR_IF(p_parent->GetGeometry().size() != 4) << "Interface parents must be Q1." << std::endl;
                for (const auto& r_node : p_parent->GetGeometry()) ids.push_back(r_node.Id());
            }
            KRATOS_ERROR_IF(std::set<ModelPart::IndexType>(ids.begin(), ids.end()).size() != 8)
                << "Two-phase parents require independent nodes." << std::endl;
            auto p_condition = rDestination.CreateNewCondition("FluidTwoPhaseGapCouplingCondition2D8N", FirstId+i, ids, pProperties);
            result.push_back(p_condition);
            GlobalPointersVector<Element> parents;
            parents.push_back(GlobalPointer<Element>(&r_water));
            parents.push_back(GlobalPointer<Element>(&r_air));
            p_condition->SetValue(NEIGHBOUR_ELEMENTS, parents);
            Matrix coordinates = ZeroMatrix(2, 3);
            for (std::size_t k = 0; k < 2; ++k) for (std::size_t d = 0; d < 2; ++d) {
                KRATOS_ERROR_IF_NOT(std::isfinite(endpoints[k][d])) << "Non-finite interface endpoint." << std::endl;
                coordinates(k,d) = endpoints[k][d];
            }
            KRATOS_ERROR_IF(std::hypot(endpoints[1][0]-endpoints[0][0], endpoints[1][1]-endpoints[0][1]) <= 0.0)
                << "Zero-length two-phase interface." << std::endl;
            p_condition->SetValue(COUPLING_INTERFACE_COORDINATES, coordinates);
            p_condition->SetValue(GENERAL_CONTOUR_INTERFACE, true);
            p_condition->Set(ACTIVE, true);
        }
    } catch (...) {
        for (const auto& p_condition : result) r_root.RemoveConditionFromAllLevels(p_condition->Id());
        throw;
    }
    return result;
    KRATOS_CATCH("")
}

std::vector<Element::Pointer> QSVMSGapElementUtility::CreateTriangleBatch(
    ModelPart& rPhase, ModelPart& rDestination, ModelPart::IndexType FirstId,
    const std::vector<TriangleRecordType>& rTriangles)
{
    KRATOS_TRY
    KRATOS_ERROR_IF(&rPhase.GetRootModelPart() != &rDestination.GetRootModelPart())
        << "Gap parents and destination must share a root model part." << std::endl;
    std::vector<Element::Pointer> result;
    result.reserve(rTriangles.size());
    for (std::size_t i = 0; i < rTriangles.size(); ++i) {
        const auto& r_record = rTriangles[i];
        KRATOS_ERROR_IF(rDestination.GetRootModelPart().HasElement(FirstId+i))
            << "Gap element ID already exists: " << FirstId+i << std::endl;
        result.push_back(CreateTriangle(FirstId+i, rPhase.GetElement(std::get<0>(r_record)), std::get<1>(r_record)));
    }
    for (const auto& p_element : result) rDestination.AddElement(p_element);
    return result;
    KRATOS_CATCH("")
}

std::vector<Condition::Pointer> QSVMSGapElementUtility::CreateConnectorBatch(
    ModelPart& rPhase, ModelPart& rDestination, ModelPart::IndexType FirstId,
    Properties::Pointer pProperties, const std::vector<ConnectorRecordType>& rConnectors)
{
    KRATOS_TRY
    auto& r_root = rDestination.GetRootModelPart();
    KRATOS_ERROR_IF(&rPhase.GetRootModelPart() != &r_root)
        << "Gap parents and destination must share a root model part." << std::endl;
    KRATOS_ERROR_IF_NOT(pProperties) << "Gap connectors require properties." << std::endl;
    for (std::size_t i = 0; i < rConnectors.size(); ++i) {
        const auto& r_record = rConnectors[i];
        KRATOS_ERROR_IF(r_root.HasCondition(FirstId+i)) << "Gap connector ID already exists." << std::endl;
        KRATOS_ERROR_IF_NOT(rPhase.HasElement(std::get<0>(r_record)) && rPhase.HasElement(std::get<1>(r_record)))
            << "Gap connector parent is missing." << std::endl;
    }
    std::vector<Condition::Pointer> result;
    result.reserve(rConnectors.size());
    try {
        for (std::size_t i = 0; i < rConnectors.size(); ++i) {
            const auto& r_record = rConnectors[i];
            result.push_back(CreateConnector(rDestination, FirstId+i, rPhase.GetElement(std::get<0>(r_record)),
                rPhase.GetElement(std::get<1>(r_record)), pProperties, std::get<2>(r_record)));
        }
    } catch (...) {
        for (const auto& p_condition : result) r_root.RemoveConditionFromAllLevels(p_condition->Id());
        throw;
    }
    return result;
    KRATOS_CATCH("")
}

Condition::Pointer QSVMSGapElementUtility::CreateConnector(
    ModelPart& rDestination,
    Condition::IndexType NewId,
    Element& rFirst,
    Element& rSecond,
    Properties::Pointer pProperties,
    const std::array<std::array<double, 2>, 2>& rEndpoints)
{
    KRATOS_TRY
    KRATOS_ERROR_IF(&rFirst == &rSecond) << "Gap connector requires distinct parent elements." << std::endl;
    KRATOS_ERROR_IF_NOT(pProperties) << "Gap connector requires properties." << std::endl;
    for (const auto& r_point : rEndpoints) {
        KRATOS_ERROR_IF_NOT(std::isfinite(r_point[0]) && std::isfinite(r_point[1]))
            << "Gap connector coordinates must be finite." << std::endl;
    }
    KRATOS_ERROR_IF(std::hypot(rEndpoints[1][0]-rEndpoints[0][0], rEndpoints[1][1]-rEndpoints[0][1]) <= 0.0)
        << "Gap connector must have positive length." << std::endl;
    std::vector<ModelPart::IndexType> ids;
    std::set<ModelPart::IndexType> seen;
    for (const auto* p_parent : {&rFirst, &rSecond}) {
        KRATOS_ERROR_IF(p_parent->GetGeometry().size() != 4) << "Gap connector requires Q1 parents." << std::endl;
        for (const auto& r_node : p_parent->GetGeometry()) {
            if (seen.insert(r_node.Id()).second) ids.push_back(r_node.Id());
        }
    }
    auto p_condition = rDestination.CreateNewCondition("FluidPatchGapInterfaceCondition2D", NewId, ids, pProperties);
    GlobalPointersVector<Element> parents;
    parents.push_back(GlobalPointer<Element>(&rFirst));
    parents.push_back(GlobalPointer<Element>(&rSecond));
    p_condition->SetValue(NEIGHBOUR_ELEMENTS, parents);
    Matrix coordinates = ZeroMatrix(2, 3);
    for (std::size_t i = 0; i < 2; ++i) {
        for (std::size_t d = 0; d < 2; ++d) coordinates(i, d) = rEndpoints[i][d];
    }
    p_condition->SetValue(SURROGATE_BOUNDARY_FACE_COORDINATES, coordinates);
    p_condition->Set(ACTIVE, true);
    return p_condition;
    KRATOS_CATCH("")
}

Element::Pointer QSVMSGapElementUtility::CreateTriangle(
    Element::IndexType NewId,
    Element& rParent,
    const std::array<std::array<double, 2>, 3>& rVertices)
{
    KRATOS_TRY
    for (const auto& r_vertex : rVertices) {
        KRATOS_ERROR_IF_NOT(std::isfinite(r_vertex[0]) && std::isfinite(r_vertex[1]))
            << "Gap triangle coordinates must be finite." << std::endl;
    }
    const auto& a = rVertices[0];
    const auto& b = rVertices[1];
    const auto& c = rVertices[2];
    const double determinant = (b[0]-a[0])*(c[1]-a[1])-(b[1]-a[1])*(c[0]-a[0]);
    KRATOS_ERROR_IF_NOT(determinant > 0.0) << "Gap triangle must have positive orientation and area." << std::endl;
    Geometry<Node>::IntegrationPointsArrayType points;
    for (const auto& r_point : TriangleGaussLegendreIntegrationPoints2::IntegrationPoints()) {
        points.emplace_back(a[0]+r_point.X()*(b[0]-a[0])+r_point.Y()*(c[0]-a[0]),
                            a[1]+r_point.X()*(b[1]-a[1])+r_point.Y()*(c[1]-a[1]),
                            0.0, determinant*r_point.Weight());
    }
    auto p_geometry = GapQuadratureUtility::Create(rParent.GetGeometry(), points);
    auto p_element = Create(NewId, rParent, p_geometry);
    GlobalPointersVector<Element> parents;
    parents.push_back(GlobalPointer<Element>(&rParent));
    p_element->SetValue(NEIGHBOUR_ELEMENTS, parents);
    return p_element;
    KRATOS_CATCH("")
}

Element::Pointer QSVMSGapElementUtility::Create(
    Element::IndexType NewId,
    Element& rParent,
    Geometry<Node>::Pointer pQuadratureGeometry)
{
    KRATOS_TRY
    using QSVMSQ1 = QSVMS<TimeIntegratedQSVMSData<2, 4>>;
    KRATOS_ERROR_IF(dynamic_cast<QSVMSQ1*>(&rParent) == nullptr)
        << "Gap integration requires TimeIntegratedQSVMS2D4N." << std::endl;
    KRATOS_ERROR_IF_NOT(pQuadratureGeometry) << "Missing gap quadrature geometry." << std::endl;
    const auto& r_parent_geometry = rParent.GetGeometry();
    KRATOS_ERROR_IF(r_parent_geometry.PointsNumber() != 4 || pQuadratureGeometry->PointsNumber() != 4)
        << "Fluid gap integration requires four parent Q1 nodes." << std::endl;
    for (std::size_t i = 0; i < 4; ++i) {
        KRATOS_ERROR_IF(pQuadratureGeometry->pGetPoint(i) != r_parent_geometry.pGetPoint(i))
            << "Gap quadrature must use the parent nodes in parent order." << std::endl;
    }
    auto p_element = KratosComponents<Element>::Get("GapQSVMS2D4N").Create(
        NewId, pQuadratureGeometry, rParent.pGetProperties());
    // QSVMS reads this coefficient from the element rather than Properties.
    if (rParent.Has(C_SMAGORINSKY)) {
        p_element->SetValue(C_SMAGORINSKY, rParent.GetValue(C_SMAGORINSKY));
    }
    p_element->Set(ACTIVE, true);
    return p_element;
    KRATOS_CATCH("")
}
} // namespace Kratos
