// BSD License, Kratos default license: kratos/license.txt
#include <algorithm>
#include <cmath>
#include <set>
#include "custom_utilities/convection_predictor_gap_utility.h"
#include "fluid_dynamics_application_variables.h"
#include "includes/global_pointer_variables.h"
#include "utilities/multipatch_gap_utilities.h"
#include "utilities/gap_quadrature_utility.h"
#include "integration/triangle_gauss_legendre_integration_points.h"

namespace Kratos {
void ConvectionPredictorGapUtility::CreateTriangles(ModelPart& rPhase, ModelPart& rDestination,
    ModelPart::IndexType FirstId, const std::vector<TriangleRecord>& rTriangles)
{
    KRATOS_ERROR_IF(&rPhase.GetRootModelPart() != &rDestination.GetRootModelPart())
        << "Convection predictor parts must share a root." << std::endl;
    std::vector<Element::Pointer> elements;
    elements.reserve(rTriangles.size());
    for (std::size_t i = 0; i < rTriangles.size(); ++i) {
        const auto& record = rTriangles[i];
        KRATOS_ERROR_IF(rPhase.GetRootModelPart().HasElement(FirstId+i)) << "Convection gap element ID exists." << std::endl;
        elements.push_back(CreateTriangle(FirstId+i, rPhase.GetElement(std::get<0>(record)), std::get<1>(record)));
    }
    for (const auto& element : elements) rDestination.AddElement(element);
}

void ConvectionPredictorGapUtility::CreateConditions(ModelPart& rPhase, ModelPart& rDestination,
    ModelPart::IndexType FirstId, const std::vector<ConditionRecord>& rConditions)
{
    auto& root = rPhase.GetRootModelPart();
    KRATOS_ERROR_IF(&root != &rDestination.GetRootModelPart()) << "Convection predictor parts must share a root." << std::endl;
    for (std::size_t i = 0; i < rConditions.size(); ++i) {
        const auto& record = rConditions[i];
        KRATOS_ERROR_IF(root.HasCondition(FirstId+i) || !rPhase.HasElement(std::get<0>(record)) ||
            (std::get<1>(record) != 0 && !rPhase.HasElement(std::get<1>(record))))
            << "Invalid convection gap condition ID or parent." << std::endl;
    }
    std::vector<Condition::Pointer> conditions;
    try {
        for (std::size_t i = 0; i < rConditions.size(); ++i) {
            const auto& record = rConditions[i];
            Element* second = std::get<1>(record) == 0 ? nullptr : &rPhase.GetElement(std::get<1>(record));
            conditions.push_back(CreateCondition(rDestination, FirstId+i, rPhase.GetElement(std::get<0>(record)),
                                                 second, std::get<2>(record)));
        }
    } catch (...) {
        for (const auto& condition : conditions) root.RemoveConditionFromAllLevels(condition->Id());
        throw;
    }
}

Element::Pointer ConvectionPredictorGapUtility::CreateTriangle(ModelPart::IndexType Id, Element& rParent,
    const std::array<std::array<double, 2>, 3>& rVertices)
{
    const auto& a = rVertices[0]; const auto& b = rVertices[1]; const auto& c = rVertices[2];
    const double det = (b[0]-a[0])*(c[1]-a[1])-(b[1]-a[1])*(c[0]-a[0]);
    KRATOS_ERROR_IF_NOT(std::isfinite(det) && det > 0.0) << "Invalid convection gap triangle." << std::endl;
    Geometry<Node>::IntegrationPointsArrayType points;
    for (const auto& gp : TriangleGaussLegendreIntegrationPoints2::IntegrationPoints()) {
        points.emplace_back(a[0]+gp.X()*(b[0]-a[0])+gp.Y()*(c[0]-a[0]),
                            a[1]+gp.X()*(b[1]-a[1])+gp.Y()*(c[1]-a[1]), 0.0, det*gp.Weight());
    }
    auto geometry = GapQuadratureUtility::Create(rParent.GetGeometry(), points);
    return rParent.Create(Id, geometry, rParent.pGetProperties());
}

Condition::Pointer ConvectionPredictorGapUtility::CreateCondition(ModelPart& rDestination,
    ModelPart::IndexType Id, Element& rFirst, Element* pSecond,
    const std::array<std::array<double, 2>, 2>& rEndpoints)
{
    KRATOS_ERROR_IF(pSecond == &rFirst) << "Convection gap parents must be distinct." << std::endl;
    KRATOS_ERROR_IF_NOT(std::isfinite(rEndpoints[0][0]) && std::isfinite(rEndpoints[0][1]) &&
                        std::isfinite(rEndpoints[1][0]) && std::isfinite(rEndpoints[1][1]) &&
                        std::hypot(rEndpoints[1][0]-rEndpoints[0][0], rEndpoints[1][1]-rEndpoints[0][1]) > 0.0)
        << "Invalid convection gap segment." << std::endl;
    std::vector<ModelPart::IndexType> ids;
    std::set<ModelPart::IndexType> seen;
    GlobalPointersVector<Element> parents;
    for (auto* p_parent : {&rFirst, pSecond}) {
        if (!p_parent) continue;
        parents.push_back(GlobalPointer<Element>(p_parent));
        for (const auto& node : p_parent->GetGeometry()) if (seen.insert(node.Id()).second) ids.push_back(node.Id());
    }
    auto condition = rDestination.CreateNewCondition("ConvectionGapCondition2D", Id, ids, rFirst.pGetProperties());
    condition->SetValue(NEIGHBOUR_ELEMENTS, parents);
    Matrix segment = ZeroMatrix(2, 3);
    for (unsigned int i = 0; i < 2; ++i)
        for (unsigned int d = 0; d < 2; ++d) segment(i,d) = rEndpoints[i][d];
    condition->SetValue(SURROGATE_BOUNDARY_FACE_COORDINATES, segment);
    return condition;
}

void ConvectionPredictorGapUtility::Create(ModelPart& rPhase, ModelPart& rComputing,
                                            const Matrix& rContour, double Tolerance)
{
    auto& r_root = rPhase.GetRootModelPart();
    KRATOS_ERROR_IF(&r_root != &rComputing.GetRootModelPart() || rComputing.NumberOfElements() != 0)
        << "Convection predictor requires an empty computing submodelpart on the phase root." << std::endl;
    const auto data = FemMultipatchGapUtilities::BuildLevelSetPhase(rPhase, rContour, true, Tolerance);
    ModelPart::IndexType element_id = 1, condition_id = 1;
    for (const auto& r_element : r_root.Elements()) element_id = std::max(element_id, r_element.Id()+1);
    for (auto& r_element : rPhase.Elements()) rComputing.AddElement(rPhase.pGetElement(r_element.Id()));
    for (const auto& r_cell : data.Cells) {
        auto p_element = r_cell.pParent->Create(element_id++, r_cell.pQuadrature, r_cell.pParent->pGetProperties());
        rComputing.AddElement(p_element);
    }
    const auto create_condition = [&](const FemMultipatchGapUtilities::Segment& rSegment) {
        std::vector<ModelPart::IndexType> ids;
        std::set<ModelPart::IndexType> seen;
        GlobalPointersVector<Element> parents;
        for (const auto& p_parent : {rSegment.pFirst, rSegment.pSecond}) {
            if (!p_parent) continue;
            parents.push_back(GlobalPointer<Element>(p_parent.get()));
            for (const auto& r_node : p_parent->GetGeometry())
                if (seen.insert(r_node.Id()).second) ids.push_back(r_node.Id());
        }
        auto p_condition = rComputing.CreateNewCondition("ConvectionGapCondition2D", condition_id++, ids,
                                                        rSegment.pFirst->pGetProperties());
        p_condition->SetValue(NEIGHBOUR_ELEMENTS, parents);
        Matrix segment = ZeroMatrix(2,3);
        for (unsigned int d = 0; d < 3; ++d) {
            segment(0,d) = rSegment.Start[d];
            segment(1,d) = rSegment.End[d];
        }
        p_condition->SetValue(SURROGATE_BOUNDARY_FACE_COORDINATES, segment);
    };
    for (const auto& r_segment : data.Connectors) create_condition(r_segment);
    for (const auto& r_segment : data.Physical) create_condition(r_segment);
    std::set<ModelPart::IndexType> node_ids;
    for (const auto& r_element : rComputing.Elements())
        for (const auto& r_node : r_element.GetGeometry()) node_ids.insert(r_node.Id());
    for (const auto& r_condition : rComputing.Conditions())
        for (const auto& r_node : r_condition.GetGeometry()) node_ids.insert(r_node.Id());
    for (const auto id : node_ids) rComputing.AddNode(r_root.pGetNode(id));
}
}
