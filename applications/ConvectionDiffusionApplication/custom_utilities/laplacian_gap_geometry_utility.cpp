// BSD License, Kratos default license: kratos/license.txt
#include <algorithm>
#include <set>
#include "custom_utilities/laplacian_gap_geometry_utility.h"
#include "convection_diffusion_application_variables.h"
#include "utilities/multipatch_gap_utilities.h"
#include "utilities/gap_quadrature_utility.h"
#include "integration/triangle_gauss_legendre_integration_points.h"

namespace Kratos {
void LaplacianGapGeometryUtility::CreateGeneral(ModelPart& rPatch, ModelPart& rComputing,
    const std::vector<Id>& rBulkIds, const std::vector<Triangle>& rTriangles,
    const std::vector<Segment>& rSegments, Properties::Pointer pProperties)
{
    KRATOS_TRY
    auto& root = rPatch.GetRootModelPart();
    KRATOS_ERROR_IF(&root != &rComputing.GetRootModelPart() || &root == &rComputing ||
                    rComputing.NumberOfElements() || rComputing.NumberOfConditions())
        << "Invalid scalar general gap model parts." << std::endl;
    auto& volumes = rComputing.CreateSubModelPart("GapVolumes");
    auto& physical = rComputing.CreateSubModelPart("PhysicalInterfaces");
    auto& connectors = rComputing.CreateSubModelPart("GapInterfaces");
    Id next_element=1, next_condition=1;
    for (const auto& e : root.Elements()) next_element=std::max(next_element,e.Id()+1);
    for (const auto& c : root.Conditions()) next_condition=std::max(next_condition,c.Id()+1);
    for (const auto id : rBulkIds) rComputing.AddElement(rPatch.pGetElement(id));
    for (const auto& record : rTriangles) {
        auto& parent=rPatch.GetElement(std::get<0>(record));
        const auto& triangle=std::get<1>(record);
        const auto& a=triangle[0]; const auto& b=triangle[1]; const auto& c=triangle[2];
        const double det=(b[0]-a[0])*(c[1]-a[1])-(b[1]-a[1])*(c[0]-a[0]);
        KRATOS_ERROR_IF_NOT(det>0.0) << "Scalar gap triangle must have positive area." << std::endl;
        Geometry<Node>::IntegrationPointsArrayType points;
        for (const auto& p : TriangleGaussLegendreIntegrationPoints2::IntegrationPoints())
            points.emplace_back(a[0]+p.X()*(b[0]-a[0])+p.Y()*(c[0]-a[0]),
                                a[1]+p.X()*(b[1]-a[1])+p.Y()*(c[1]-a[1]),0.0,det*p.Weight());
        auto geometry=GapQuadratureUtility::Create(parent.GetGeometry(),points);
        volumes.AddElement(parent.Create(next_element++,geometry,parent.pGetProperties()));
    }
    for (const auto& record : rSegments) {
        const Id first=std::get<0>(record), second=std::get<1>(record);
        std::vector<Id> ids; std::set<Id> seen; GlobalPointersVector<Element> parents;
        for (const Id id : {first,second}) {
            if (!id) continue;
            auto& parent=rPatch.GetElement(id);
            parents.push_back(GlobalPointer<Element>(&parent));
            for (const auto& node : parent.GetGeometry()) if (seen.insert(node.Id()).second) ids.push_back(node.Id());
        }
        auto& part=second ? connectors : physical;
        auto condition=part.CreateNewCondition(second ? "LaplacianGapConnectorCondition2D" :
            "LaplacianGapDirichletCondition2D",next_condition++,ids,pProperties);
        condition->SetValue(NEIGHBOUR_ELEMENTS,parents);
        Matrix coordinates=ZeroMatrix(2,3);
        for (std::size_t d=0; d<2; ++d) {
            coordinates(0,d)=std::get<2>(record)[d]; coordinates(1,d)=std::get<3>(record)[d];
        }
        condition->SetValue(second ? SURROGATE_BOUNDARY_FACE_COORDINATES : GAP_INTERFACE_COORDINATES,coordinates);
    }
    std::set<Id> node_ids;
    for (const auto& e : rComputing.Elements()) for (const auto& n : e.GetGeometry()) node_ids.insert(n.Id());
    for (const auto& c : rComputing.Conditions()) for (const auto& n : c.GetGeometry()) node_ids.insert(n.Id());
    for (const auto id : node_ids) rComputing.AddNode(root.pGetNode(id));
    KRATOS_CATCH("")
}
void LaplacianGapGeometryUtility::Create(ModelPart& rPhase, ModelPart& rComputing, const Matrix& rContour,
                                      Properties::Pointer pConditionProperties, double Tolerance)
{
    KRATOS_TRY
    auto& r_root = rPhase.GetRootModelPart();
    KRATOS_ERROR_IF(&r_root != &rComputing.GetRootModelPart() || &r_root == &rComputing)
        << "Scalar gap model parts must share a root and computing must be a submodelpart." << std::endl;
    KRATOS_ERROR_IF(rComputing.NumberOfElements() || rComputing.NumberOfConditions() || rComputing.NumberOfSubModelParts())
        << "Scalar gap computing model part must be empty." << std::endl;
    const auto data = FemMultipatchGapUtilities::BuildLevelSetPhase(rPhase, rContour, false, Tolerance);
    auto& r_volume = rComputing.CreateSubModelPart("GapVolumes");
    auto& r_interface = rComputing.CreateSubModelPart("PhysicalInterfaces");
    auto& r_connectors = rComputing.CreateSubModelPart("GapInterfaces");
    ModelPart::IndexType element_id = 1, condition_id = 1;
    for (const auto& r_element : r_root.Elements()) element_id = std::max(element_id, r_element.Id() + 1);
    for (const auto& r_condition : r_root.Conditions()) condition_id = std::max(condition_id, r_condition.Id() + 1);
    for (auto& r_element : rPhase.Elements()) rComputing.AddElement(rPhase.pGetElement(r_element.Id()));
    for (const auto& r_cell : data.Cells) {
        auto p_element = r_cell.pParent->Create(element_id++, r_cell.pQuadrature, r_cell.pParent->pGetProperties());
        r_volume.AddElement(p_element);
    }
    const auto create = [&](const FemMultipatchGapUtilities::Segment& rSegment, ModelPart& rPart, bool Connector) {
        std::vector<ModelPart::IndexType> ids;
        std::set<ModelPart::IndexType> inserted;
        GlobalPointersVector<Element> parents;
        for (auto p_parent : {rSegment.pFirst, rSegment.pSecond}) {
            if (!p_parent) continue;
            parents.push_back(GlobalPointer<Element>(p_parent.get()));
            for (const auto& r_node : p_parent->GetGeometry())
                if (inserted.insert(r_node.Id()).second) ids.push_back(r_node.Id());
        }
        auto p_condition = rPart.CreateNewCondition(Connector ? "LaplacianGapConnectorCondition2D" :
                                                    "LaplacianGapDirichletCondition2D", condition_id++, ids,
                                                    pConditionProperties);
        p_condition->SetValue(NEIGHBOUR_ELEMENTS, parents);
        Matrix coordinates = ZeroMatrix(2, 3);
        for (std::size_t d = 0; d < 3; ++d) {
            coordinates(0, d) = rSegment.Start[d];
            coordinates(1, d) = rSegment.End[d];
        }
        p_condition->SetValue(Connector ? SURROGATE_BOUNDARY_FACE_COORDINATES : GAP_INTERFACE_COORDINATES,
                              coordinates);
    };
    for (const auto& r_segment : data.Physical) create(r_segment, r_interface, false);
    for (const auto& r_segment : data.Connectors) create(r_segment, r_connectors, true);
    std::set<ModelPart::IndexType> node_ids;
    for (const auto& r_element : rComputing.Elements())
        for (const auto& r_node : r_element.GetGeometry()) node_ids.insert(r_node.Id());
    for (const auto& r_condition : rComputing.Conditions())
        for (const auto& r_node : r_condition.GetGeometry()) node_ids.insert(r_node.Id());
    for (const auto id : node_ids) rComputing.AddNode(r_root.pGetNode(id));
    KRATOS_CATCH("")
}
}
