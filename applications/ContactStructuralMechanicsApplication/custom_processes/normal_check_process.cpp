// KRATOS    ______            __             __  _____ __                  __                   __
//          / ____/___  ____  / /_____ ______/ /_/ ___// /________  _______/ /___  ___________ _/ /
//         / /   / __ \/ __ \/ __/ __ `/ ___/ __/\__ \/ __/ ___/ / / / ___/ __/ / / / ___/ __ `/ /
//        / /___/ /_/ / / / / /_/ /_/ / /__/ /_ ___/ / /_/ /  / /_/ / /__/ /_/ /_/ / /  / /_/ / /
//        \____/\____/_/ /_/\__/\__,_/\___/\__//____/\__/_/   \__,_/\___/\__/\__,_/_/   \__,_/_/  MECHANICS
//
//  License:         BSD License
//                   license: ContactStructuralMechanicsApplication/license.txt
//
//  Main authors:    Vicente Mataix Ferrandiz
//

// System includes
#include <algorithm>
#include <atomic>
#include <cmath>
#include <cstdint>
#include <limits>
#include <unordered_map>
#include <utility>
#include <vector>

// External includes

// Project includes
#include "utilities/variable_utils.h"
#include "utilities/mortar_utilities.h"
#include "utilities/normal_calculation_utils.h"
#include "utilities/parallel_utilities.h"
#include "custom_processes/normal_check_process.h"
#include "contact_structural_mechanics_application_variables.h"

namespace Kratos
{
namespace
{

using ElementGeometryType = Element::GeometryType;
using CoordsType = ElementGeometryType::CoordinatesArrayType;
using AdjacentElementEntry = std::pair<const Element*, double>;

struct ConditionCheckTLS
{
    CoordsType aux_coords;
    std::vector<AdjacentElementEntry> parent_elements;
    std::vector<AdjacentElementEntry> fallback_elements;
};

/**
 * @brief Checks whether every node of a geometry has the INTERFACE flag set.
 */
template <class TGeometryType>
bool AllNodesAreInterface(const TGeometryType& rGeometry)
{
    if (rGeometry.empty()) {
        return false;
    }
    for (std::size_t i_node = 0; i_node < rGeometry.size(); ++i_node) {
        if (rGeometry[i_node].IsNot(INTERFACE)) {
            return false;
        }
    }
    return true;
}

/**
 * @brief Computes a dimension-independent characteristic diameter (2 * inradius)
 *        for a solid 2D/3D element from its volume/area and boundary measure.
 */
template <class TGeometryType, class TBoundariesType>
double ComputeElementCharacteristicDiameter(
    const TGeometryType& rElemGeometry,
    const TBoundariesType& rBoundaries)
{
    double boundary_measure_sum = 0.0;
    for (std::size_t i_face = 0; i_face < rBoundaries.size(); ++i_face) {
        boundary_measure_sum += std::abs(rBoundaries[i_face].DomainSize());
    }

    if (boundary_measure_sum <= std::numeric_limits<double>::epsilon()) {
        return 0.0;
    }

    const double domain_measure = std::abs(rElemGeometry.DomainSize());
    const double local_dim = static_cast<double>(rElemGeometry.LocalSpaceDimension());
    return 2.0 * local_dim * domain_measure / boundary_measure_sum;
}

/**
 * @brief Computes the maximum perpendicular extent of an element's vertices
 *        from a reference point along a given unit normal direction.
 */
template <class TGeometryType>
double ComputeMaxNormalProjection(
    const TGeometryType& rElemGeometry,
    const CoordsType& rFaceCenter,
    const array_1d<double, 3>& rUnitNormal)
{
    double max_proj = 0.0;
    for (std::size_t i_node = 0; i_node < rElemGeometry.size(); ++i_node) {
        const array_1d<double, 3> delta = rElemGeometry[i_node].Coordinates() - rFaceCenter;
        const double proj = std::abs(inner_prod(delta, rUnitNormal));
        if (proj > max_proj) {
            max_proj = proj;
        }
    }
    return max_proj;
}

/**
 * @brief Returns true if every node of rCondGeometry belongs to rElemGeometry.
 */
template <class TCondGeometryType, class TElemGeometryType>
bool ElementContainsAllConditionNodes(
    const TCondGeometryType& rCondGeometry,
    const TElemGeometryType& rElemGeometry)
{
    for (std::size_t i_cond_node = 0; i_cond_node < rCondGeometry.size(); ++i_cond_node) {
        const auto cond_node_id = rCondGeometry[i_cond_node].Id();
        bool found = false;
        for (std::size_t i_elem_node = 0; i_elem_node < rElemGeometry.size(); ++i_elem_node) {
            if (rElemGeometry[i_elem_node].Id() == cond_node_id) {
                found = true;
                break;
            }
        }
        if (!found) {
            return false;
        }
    }
    return true;
}

} // unnamed namespace

/***********************************************************************************/
/***********************************************************************************/

void NormalCheckProcess::Execute()
{
    KRATOS_TRY

    // Proportion of characteristic element length used to perturb face/condition centers
    const double length_proportion = mParameters["length_proportion"].GetDouble();

    // Local-space tolerance for Geometry::IsInside checks
    const double check_threshold = mParameters["check_threshold"].GetDouble();

    auto& r_nodes_array = mrModelPart.Nodes();
    auto& r_elements_array = mrModelPart.Elements();
    auto& r_conditions_array = mrModelPart.Conditions();

    const std::size_t number_of_nodes = r_nodes_array.size();
    const std::size_t number_of_elements = r_elements_array.size();
    const std::size_t number_of_conditions = r_conditions_array.size();

    // Backup MARKER flag states: 0 = undefined, 1 = defined(false), 2 = defined(true)
    std::vector<std::uint8_t> nodes_marker_backup(number_of_nodes, 0);
    std::vector<std::uint8_t> elements_marker_backup(number_of_elements, 0);
    std::vector<std::uint8_t> conditions_marker_backup(number_of_conditions, 0);

    IndexPartition<std::size_t>(number_of_nodes).for_each([&](std::size_t i) {
        const auto it_node = r_nodes_array.begin() + i;
        if (it_node->IsDefined(MARKER)) {
            nodes_marker_backup[i] = it_node->Is(MARKER) ? 2 : 1;
        }
    });

    IndexPartition<std::size_t>(number_of_elements).for_each([&](std::size_t i) {
        const auto it_elem = r_elements_array.begin() + i;
        if (it_elem->IsDefined(MARKER)) {
            elements_marker_backup[i] = it_elem->Is(MARKER) ? 2 : 1;
        }
    });

    IndexPartition<std::size_t>(number_of_conditions).for_each([&](std::size_t i) {
        const auto it_cond = r_conditions_array.begin() + i;
        if (it_cond->IsDefined(MARKER)) {
            conditions_marker_backup[i] = it_cond->Is(MARKER) ? 2 : 1;
        }
    });

    // Clear MARKER flags before working
    VariableUtils().ResetFlag(MARKER, r_nodes_array);
    VariableUtils().ResetFlag(MARKER, r_elements_array);
    VariableUtils().ResetFlag(MARKER, r_conditions_array);

    // =========================================================================
    // PASS 1: Check solid elements touching the INTERFACE and invert any element
    //         whose boundary face normal points into its own volume.
    // =========================================================================
    CoordinatesArrayType aux_coords;
    std::atomic<std::size_t> inverted_elements_count{0};

    block_for_each(
        r_elements_array,
        aux_coords,
        [&length_proportion, &check_threshold, &inverted_elements_count](
            Element& rElem,
            CoordinatesArrayType& rAuxCoords) {
            const auto& r_geometry = rElem.GetGeometry();

            // Skip slender elements (beams, shells, membranes) and 1D elements
            if (r_geometry.WorkingSpaceDimension() > r_geometry.LocalSpaceDimension() ||
                r_geometry.LocalSpaceDimension() < 2) {
                return;
            }

            // Early exit for interior elements without enough INTERFACE nodes to form a face
            std::size_t interface_nodes_in_elem = 0;
            for (std::size_t i_node = 0; i_node < r_geometry.size(); ++i_node) {
                if (r_geometry[i_node].Is(INTERFACE)) {
                    ++interface_nodes_in_elem;
                }
            }
            if (interface_nodes_in_elem < r_geometry.LocalSpaceDimension()) {
                return;
            }

            // Store boundaries by value to ensure safe container lifetime across threads
            auto boundaries = r_geometry.GenerateBoundariesEntities();
            const double elem_char_diameter = ComputeElementCharacteristicDiameter(r_geometry, boundaries);
            if (elem_char_diameter <= std::numeric_limits<double>::epsilon()) {
                return;
            }

            for (std::size_t i_face = 0; i_face < boundaries.size(); ++i_face) {
                auto& r_face = boundaries[i_face];
                if (!AllNodesAreInterface(r_face)) {
                    continue;
                }

                const CoordinatesArrayType face_center = r_face.Center();
                r_face.PointLocalCoordinates(rAuxCoords, face_center);
                const array_1d<double, 3> face_normal = r_face.UnitNormal(rAuxCoords);
                if (norm_2(face_normal) <= std::numeric_limits<double>::epsilon()) {
                    continue;
                }

                const double max_normal_proj = ComputeMaxNormalProjection(r_geometry, face_center, face_normal);
                const double char_length = std::min(elem_char_diameter, max_normal_proj);
                if (char_length <= std::numeric_limits<double>::epsilon()) {
                    continue;
                }

                const CoordinatesArrayType perturbed_plus =
                    face_center + (length_proportion * char_length) * face_normal;
                const CoordinatesArrayType perturbed_minus =
                    face_center - (length_proportion * char_length) * face_normal;

                const bool plus_inside = r_geometry.IsInside(perturbed_plus, rAuxCoords, check_threshold);
                const bool minus_inside = r_geometry.IsInside(perturbed_minus, rAuxCoords, check_threshold);

                if (plus_inside && !minus_inside) {
                    rElem.Set(MARKER, true);
                    ++inverted_elements_count;
                    break; // Mark element for inversion at most once
                }
            }
        });

    if (inverted_elements_count.load() > 0) {
        KRATOS_INFO("NormalCheckProcess")
            << "Inverted normal detected in " << inverted_elements_count.load()
            << " solid element(s). Inverting element connectivity." << std::endl;

        MortarUtilities::InvertNormalForFlag<PointerVectorSet<Element, IndexedObject>>(
            r_elements_array, MARKER);
        VariableUtils().ResetFlag(MARKER, r_elements_array);
    }

    // =========================================================================
    // PASS 2: Directly check each INTERFACE condition's own center normal
    //         against its adjacent (now properly oriented) solid element(s).
    // =========================================================================

    // Tag nodes belonging to eligible surface/line conditions so we only index boundary elements
    block_for_each(r_conditions_array, [](Condition& rCond) {
        auto& r_cond_geom = rCond.GetGeometry();
        if (r_cond_geom.WorkingSpaceDimension() != r_cond_geom.LocalSpaceDimension() + 1) {
            return;
        }
        if (!AllNodesAreInterface(r_cond_geom)) {
            return;
        }

        for (std::size_t i_node = 0; i_node < r_cond_geom.size(); ++i_node) {
            r_cond_geom[i_node].SetLock();
            r_cond_geom[i_node].Set(MARKER, true);
            r_cond_geom[i_node].UnSetLock();
        }
    });

    // Compute characteristic diameters in parallel only for solid elements touching tagged condition nodes
    std::vector<double> elem_char_diameters(number_of_elements, 0.0);
    IndexPartition<std::size_t>(number_of_elements).for_each([&](std::size_t i) {
        const auto it_elem = r_elements_array.begin() + i;
        const auto& r_elem_geom = it_elem->GetGeometry();

        if (r_elem_geom.WorkingSpaceDimension() > r_elem_geom.LocalSpaceDimension() ||
            r_elem_geom.LocalSpaceDimension() < 2) {
            return;
        }

        bool touches_condition_node = false;
        for (std::size_t i_node = 0; i_node < r_elem_geom.size(); ++i_node) {
            if (r_elem_geom[i_node].Is(MARKER)) {
                touches_condition_node = true;
                break;
            }
        }
        if (!touches_condition_node) {
            return;
        }

        const auto boundaries = r_elem_geom.GenerateBoundariesEntities();
        elem_char_diameters[i] = ComputeElementCharacteristicDiameter(r_elem_geom, boundaries);
    });

    // Build map from condition node ID -> adjacent solid elements and their characteristic diameters
    std::unordered_map<IndexType, std::vector<AdjacentElementEntry>> node_to_elements;
    for (std::size_t i = 0; i < number_of_elements; ++i) {
        if (elem_char_diameters[i] <= std::numeric_limits<double>::epsilon()) {
            continue;
        }
        const Element* p_elem = &(*(r_elements_array.begin() + i));
        const auto& r_elem_geom = p_elem->GetGeometry();
        for (std::size_t i_node = 0; i_node < r_elem_geom.size(); ++i_node) {
            if (r_elem_geom[i_node].Is(MARKER)) {
                node_to_elements[r_elem_geom[i_node].Id()].emplace_back(p_elem, elem_char_diameters[i]);
            }
        }
    }

    // Clear temporary node MARKER flags
    VariableUtils().ResetFlag(MARKER, r_nodes_array);

    ConditionCheckTLS condition_tls;
    std::atomic<std::size_t> inverted_conditions_count{0};

    block_for_each(
        r_conditions_array,
        condition_tls,
        [&node_to_elements, &length_proportion, &check_threshold, &inverted_conditions_count](
            Condition& rCond,
            ConditionCheckTLS& rTLS) {
            const auto& r_cond_geom = rCond.GetGeometry();

            // Only check co-dimension 1 boundary conditions (2D line or 3D surface conditions)
            if (r_cond_geom.WorkingSpaceDimension() != r_cond_geom.LocalSpaceDimension() + 1) {
                return;
            }
            if (!AllNodesAreInterface(r_cond_geom)) {
                return;
            }

            rTLS.parent_elements.clear();
            rTLS.fallback_elements.clear();

            // Tier 1: Find solid element(s) containing all nodes of this condition (exact parent element)
            const auto it_first_adj = node_to_elements.find(r_cond_geom[0].Id());
            if (it_first_adj != node_to_elements.end()) {
                for (const auto& r_entry : it_first_adj->second) {
                    if (ElementContainsAllConditionNodes(r_cond_geom, r_entry.first->GetGeometry())) {
                        rTLS.parent_elements.push_back(r_entry);
                    }
                }
            }

            const CoordinatesArrayType cond_center = r_cond_geom.Center();

            // Tier 2: Fallback for non-conforming / hanging-node conditions sharing at least one node
            //         whose center lies on or inside an adjacent solid element
            if (rTLS.parent_elements.empty()) {
                for (std::size_t i_node = 0; i_node < r_cond_geom.size(); ++i_node) {
                    const auto it_adj = node_to_elements.find(r_cond_geom[i_node].Id());
                    if (it_adj == node_to_elements.end()) {
                        continue;
                    }
                    for (const auto& r_entry : it_adj->second) {
                        const bool already_added = std::any_of(
                            rTLS.fallback_elements.begin(),
                            rTLS.fallback_elements.end(),
                            [&r_entry](const AdjacentElementEntry& rExisting) {
                                return rExisting.first == r_entry.first;
                            });
                        if (!already_added &&
                            r_entry.first->GetGeometry().IsInside(cond_center, rTLS.aux_coords, check_threshold)) {
                            rTLS.fallback_elements.push_back(r_entry);
                        }
                    }
                }
            }

            const auto& r_candidate_elements =
                !rTLS.parent_elements.empty() ? rTLS.parent_elements : rTLS.fallback_elements;
            if (r_candidate_elements.empty()) {
                return;
            }

            r_cond_geom.PointLocalCoordinates(rTLS.aux_coords, cond_center);
            const array_1d<double, 3> cond_normal = r_cond_geom.UnitNormal(rTLS.aux_coords);
            if (norm_2(cond_normal) <= std::numeric_limits<double>::epsilon()) {
                return;
            }

            bool plus_inside = false;
            bool minus_inside = false;

            for (const auto& r_entry : r_candidate_elements) {
                const auto& r_elem_geom = r_entry.first->GetGeometry();
                const double max_normal_proj = ComputeMaxNormalProjection(r_elem_geom, cond_center, cond_normal);
                const double char_length = std::min(r_entry.second, max_normal_proj);
                if (char_length <= std::numeric_limits<double>::epsilon()) {
                    continue;
                }

                const CoordinatesArrayType perturbed_plus =
                    cond_center + (length_proportion * char_length) * cond_normal;
                const CoordinatesArrayType perturbed_minus =
                    cond_center - (length_proportion * char_length) * cond_normal;

                if (r_elem_geom.IsInside(perturbed_plus, rTLS.aux_coords, check_threshold)) {
                    plus_inside = true;
                }
                if (r_elem_geom.IsInside(perturbed_minus, rTLS.aux_coords, check_threshold)) {
                    minus_inside = true;
                }
            }

            // Flip only when +normal enters the adjacent solid and -normal points outside
            if (plus_inside && !minus_inside) {
                rCond.Set(MARKER, true);
                ++inverted_conditions_count;
            }
        });

    if (inverted_conditions_count.load() > 0) {
        KRATOS_INFO("NormalCheckProcess")
            << "Inverted normal detected in " << inverted_conditions_count.load()
            << " condition(s). Inverting condition connectivity." << std::endl;

        MortarUtilities::InvertNormalForFlag<PointerVectorSet<Condition, IndexedObject>>(
            r_conditions_array, MARKER);
    }

    // Reset working MARKER flags
    VariableUtils().ResetFlag(MARKER, r_nodes_array);
    VariableUtils().ResetFlag(MARKER, r_elements_array);
    VariableUtils().ResetFlag(MARKER, r_conditions_array);

    // Recompute unit normals on conditions and nodes from the verified geometries
    NormalCalculationUtils().CalculateUnitNormals<ModelPart::ConditionsContainerType>(mrModelPart, true);

    // Restore original MARKER states (undefined, false, or true)
    IndexPartition<std::size_t>(number_of_nodes).for_each([&](std::size_t i) {
        if (nodes_marker_backup[i] == 2) {
            (r_nodes_array.begin() + i)->Set(MARKER, true);
        } else if (nodes_marker_backup[i] == 1) {
            (r_nodes_array.begin() + i)->Set(MARKER, false);
        }
    });

    IndexPartition<std::size_t>(number_of_elements).for_each([&](std::size_t i) {
        if (elements_marker_backup[i] == 2) {
            (r_elements_array.begin() + i)->Set(MARKER, true);
        } else if (elements_marker_backup[i] == 1) {
            (r_elements_array.begin() + i)->Set(MARKER, false);
        }
    });

    IndexPartition<std::size_t>(number_of_conditions).for_each([&](std::size_t i) {
        if (conditions_marker_backup[i] == 2) {
            (r_conditions_array.begin() + i)->Set(MARKER, true);
        } else if (conditions_marker_backup[i] == 1) {
            (r_conditions_array.begin() + i)->Set(MARKER, false);
        }
    });

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

const Parameters NormalCheckProcess::GetDefaultParameters() const
{
    KRATOS_TRY

    const Parameters default_parameters = Parameters(R"(
    {
        "length_proportion" : 0.1,
        "check_threshold"   : 5.0e-7
    })");

    return default_parameters;

    KRATOS_CATCH("")
}

} // namespace Kratos