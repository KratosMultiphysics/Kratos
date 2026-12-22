// KRATOS___
//     //   ) )
//    //         ___      ___
//   //  ____  //___) ) //   ) )
//  //    / / //       //   / /
// ((____/ / ((____   ((___/ /  MECHANICS
//
//  License:         geo_mechanics_application/license.txt
//
//  Main authors:    Richard Faasse,
//                   Wijtze Pieter Kikstra

#include <algorithm>
#include <functional>
#include <iterator>
#include <set>
#include <unordered_set>

#include "custom_conditions/geo_seepage_condition.h"
#include "custom_utilities/seepage_boundary_utilities.h"
#include "geo_mechanics_application_variables.h"
#include "includes/variables.h"

namespace Kratos::Geo
{

namespace
{

void AccumulateWaterPressureEntries(const std::vector<Dof<double>*>& rElementDofs,
                                    const Vector&                    rElementRightHandSide,
                                    SeepageBoundaryUtilities::NodalFlowRateMap& rNodalFlowRates)
{
    for (auto i = std::size_t{0}; i < rElementDofs.size(); ++i) {
        if (rElementDofs[i]->GetVariable() != WATER_PRESSURE) continue;

        rNodalFlowRates[rElementDofs[i]->Id()] += rElementRightHandSide[i];
    }
}

} // namespace

SeepageBoundaryUtilities::NodalFlowRateMap SeepageBoundaryUtilities::CalculateNodalWaterFlowRates(
    ModelPart::ElementsContainerType& rElements, const ProcessInfo& rProcessInfo)
{
    auto result = NodalFlowRateMap{};

    for (auto& r_element : rElements) {
        if (!r_element.IsActive()) continue;

        auto dofs = std::vector<Dof<double>*>{};
        r_element.GetDofList(dofs, rProcessInfo);
        auto right_hand_side = Vector{};
        r_element.CalculateRightHandSide(right_hand_side, rProcessInfo);

        AccumulateWaterPressureEntries(dofs, right_hand_side, result);
    }

    return result;
}

void SeepageBoundaryUtilities::AssignNodalWaterFlowRates(ModelPart& rModelPart, const NodalFlowRateMap& rNodalFlowRates)
{
    for (auto& r_node : rModelPart.Nodes()) {
        r_node.FastGetSolutionStepValue(NODAL_WATER_FLOW_RATE) = 0.0;
    }

    for (const auto& [node_id, flow_rate] : rNodalFlowRates) {
        rModelPart.GetNode(node_id).FastGetSolutionStepValue(NODAL_WATER_FLOW_RATE) = flow_rate;
    }
}

namespace
{

struct NodeComparator {
    bool operator()(const Node* pLeft, const Node* pRight) const
    {
        return pLeft->Id() < pRight->Id();
    }
};

} // namespace

std::vector<Node*> SeepageBoundaryUtilities::CollectSeepageNodes(ModelPart& rModelPart)
{
    auto result = std::set<Node*, NodeComparator>{};

    for (auto& r_condition : rModelPart.Conditions()) {
        if (!dynamic_cast<const GeoSeepageCondition*>(&r_condition)) continue;

        std::ranges::transform(r_condition.GetGeometry(), std::inserter(result, result.end()),
                               [](Node& r_node) { return &r_node; });
    }

    return {result.begin(), result.end()};
}

ModelPart::ElementsContainerType SeepageBoundaryUtilities::CollectElementsConnectedToNodes(
    ModelPart::ElementsContainerType& rElements, const std::vector<Node*>& rNodes)
{
    auto node_ids = std::unordered_set<std::size_t>{};
    std::ranges::transform(rNodes, std::inserter(node_ids, node_ids.end()),
                           [](const auto* pNode) { return pNode->Id(); });

    auto is_connected = [&node_ids](const auto& rpElement) {
        return std::ranges::any_of(rpElement->GetGeometry(), [&node_ids](const auto& rNode) {
            return node_ids.contains(rNode.Id());
        });
    };

    auto result = ModelPart::ElementsContainerType{};
    std::ranges::copy_if(rElements.GetContainer(), std::back_inserter(result.GetContainer()), is_connected);
    return result;
}

namespace
{

using CandidatePredicateType = std::function<bool(const Node*)>;
using ScoreCalculatorType    = std::function<double(const Node*)>;

// Returns the node maximising the given score among the candidates, or nullptr when there are none.
// Candidates are visited in ascending node id order, and a strict comparison keeps the first of any
// tie, which makes the choice reproducible.
Node* SelectBestCandidate(const std::vector<Node*>&     rNodes,
                          const CandidatePredicateType& rIsCandidate,
                          const ScoreCalculatorType&    rScoreCalculator)
{
    // For filtering the candidates, we'd prefer to use std::views::filter, but unfortunately not
    // all compilers on GitHub support it yet. Therefore, we copy the candidates into a separate
    // vector.
    auto candidates = std::vector<Node*>{};
    std::ranges::copy_if(rNodes, std::back_inserter(candidates), rIsCandidate);
    auto first_score_less_than_second_score = [&rScoreCalculator](auto* pFirstNode, auto* pSecondNode) {
        return rScoreCalculator(pFirstNode) < rScoreCalculator(pSecondNode);
    };
    auto iter = std::ranges::max_element(candidates, first_score_less_than_second_score);
    return iter != candidates.end() ? *iter : nullptr;
}

double FlowRateOf(const Node& rNode, const SeepageBoundaryUtilities::NodalFlowRateMap& rNodalFlowRates)
{
    const auto it = rNodalFlowRates.find(rNode.Id());
    return it == rNodalFlowRates.end() ? 0.0 : it->second;
}

// A free node with negative water pressure is a candidate for fixing.
bool MustBeFixed(const Node& rNode)
{
    constexpr auto epsilon_2 =
        0.0; // This tolerance value implicitly assumes the units chosen by the user. Since it's set to zero, it's not immediately a problem, but it needs to be addressed in the future.
    return !rNode.IsFixed(WATER_PRESSURE) && rNode.FastGetSolutionStepValue(WATER_PRESSURE) < -epsilon_2;
}

// A prescribed node that carries an inflow is a candidate for releasing.
bool MustBeReleased(const Node& rNode, const SeepageBoundaryUtilities::NodalFlowRateMap& rNodalFlowRates)
{
    constexpr auto epsilon_1 =
        1e-11; // This tolerance value implicitly assumes the units chosen by the user. That needs to be addressed in the future.
    return rNode.IsFixed(WATER_PRESSURE) && FlowRateOf(rNode, rNodalFlowRates) < -epsilon_1;
}

void FixAtZeroWaterPressure(Node& rNode, int EchoLevel)
{
    KRATOS_INFO_IF("Switch", EchoLevel > 1)
        << "Node " << rNode.Id() << " switched to Dirichlet, because pressure was "
        << rNode.FastGetSolutionStepValue(WATER_PRESSURE) << "\n";
    rNode.FastGetSolutionStepValue(WATER_PRESSURE) = 0.0;
    rNode.Fix(WATER_PRESSURE);
}

void Release(Node& rNode, const SeepageBoundaryUtilities::NodalFlowRateMap& rNodalFlowRates, int EchoLevel)
{
    KRATOS_INFO_IF("Switch", EchoLevel > 1) << "Node " << rNode.Id() << " switched to Neumann, because flow rate was "
                                            << FlowRateOf(rNode, rNodalFlowRates) << "\n";
    rNode.Free(WATER_PRESSURE);
}

void PrintSeepageNodes(const std::vector<Node*>&                         rSeepageNodes,
                       const SeepageBoundaryUtilities::NodalFlowRateMap& rNodalFlowRates)
{
    for (const auto* p_node : rSeepageNodes) {
        KRATOS_INFO("Node") << p_node->Id()
                            << " pressure = " << p_node->FastGetSolutionStepValue(WATER_PRESSURE)
                            << ", fixed = " << p_node->IsFixed(WATER_PRESSURE)
                            << ", flow rate = " << FlowRateOf(*p_node, rNodalFlowRates) << "\n";
    }
}

} // namespace

bool SeepageBoundaryUtilities::SwitchOneSeepageNodeIfNeeded(const std::vector<Node*>& rSeepageNodes,
                                                            const NodalFlowRateMap& rNodalFlowRates,
                                                            int                     EchoLevel)
{
    if (EchoLevel > 1) PrintSeepageNodes(rSeepageNodes, rNodalFlowRates);

    auto is_candidate = CandidatePredicateType{[](const auto* pNode) { return MustBeFixed(*pNode); }};
    auto score_calculator = ScoreCalculatorType{
        [](const auto* pNode) { return -1.0 * pNode->FastGetSolutionStepValue(WATER_PRESSURE); }};
    if (auto* p_node = SelectBestCandidate(rSeepageNodes, is_candidate, score_calculator)) {
        FixAtZeroWaterPressure(*p_node, EchoLevel);
        return true;
    }

    // Otherwise release the prescribed node carrying the largest inflow.
    is_candidate = CandidatePredicateType{
        [&rNodalFlowRates](const auto* pNode) { return MustBeReleased(*pNode, rNodalFlowRates); }};
    score_calculator = ScoreCalculatorType{[&rNodalFlowRates](const auto* pNode) {
        return -1.0 * FlowRateOf(*pNode, rNodalFlowRates);
    }};
    if (auto* p_node = SelectBestCandidate(rSeepageNodes, is_candidate, score_calculator)) {
        Release(*p_node, rNodalFlowRates, EchoLevel);
        return true;
    }

    return false;
}

std::vector<Node*> SeepageBoundaryUtilities::SwitchAllSeepageNodesIfNeeded(const std::vector<Node*>& rSeepageNodes,
                                                                           const NodalFlowRateMap& rNodalFlowRates,
                                                                           int EchoLevel)
{
    if (EchoLevel > 1) PrintSeepageNodes(rSeepageNodes, rNodalFlowRates);

    auto result = std::vector<Node*>{};
    for (auto* p_node : rSeepageNodes) {
        if (MustBeFixed(*p_node)) {
            FixAtZeroWaterPressure(*p_node, EchoLevel);
            result.push_back(p_node);
        } else if (MustBeReleased(*p_node, rNodalFlowRates)) {
            Release(*p_node, rNodalFlowRates, EchoLevel);
            result.push_back(p_node);
        }
    }

    return result;
}

} // namespace Kratos::Geo
