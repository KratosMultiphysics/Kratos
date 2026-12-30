//    |  /           |
//    ' /   __| _` | __|  _ \   __|
//    . \  |   (   | |   (   |\__ `
//   _|\_\_|  \__,_|\__|\___/ ____/
//                   Multi-Physics
//
//  License:         BSD License
//                   Kratos default license: kratos/license.txt
//
//  Main authors:    Uxue Chasco
//

// System includes
#include <array>


// External includes


// Project includes
#include "processes/find_global_nodal_neighbours_process.h"
#include "includes/global_pointer_variables.h"
#include "utilities/parallel_utilities.h"
#include "utilities/reduction_utilities.h"
#include "spatial_containers/bins_dynamic.h"
#include "utilities/rbf_shape_functions_utility.h"
#include "utilities/divide_triangle_3d_3.h"
#include "../../FluidDynamicsApplication/custom_utilities/fluid_auxiliary_utilities.h"
#include "../../FluidDynamicsApplication/fluid_dynamics_application_variables.h"

// Application includes
#include "hydraulic_fluid_auxiliary_utilities.h"

namespace Kratos
{
double HydraulicFluidAuxiliaryUtilities::CalculateWettedPetimeter(
    ModelPart &rModelPart,
    const Flags &rSkinFlag,
    const Variable<double>& rDistanceVariable,
    const bool IsHistorical)
{
    // Auxiliary function to have the posssibility of having non historical or hitorical inlet distance function.
    std::function<double(NodeType&, const Variable<double>&)> distance_getter;
    if (IsHistorical)
    {
        distance_getter = [](NodeType& rNode, const Variable<double>& rDistanceVariable) -> double {return rNode.FastGetSolutionStepValue(rDistanceVariable);};
    } else {
        distance_getter = [](NodeType& rNode, const Variable<double>& rDistanceVariable) -> double {return rNode.GetValue(rDistanceVariable);};
    }

    // Check that there are conditions and distance_inlet variable in the nodal database
    KRATOS_ERROR_IF(rModelPart.GetProcessInfo()[DOMAIN_SIZE] < 3 )<< "Wetted perimeter is only implemented for 3D." << std::endl;

    const auto &r_communicator = rModelPart.GetCommunicator();
    double wedded_perimeter = 0.0;
    if (r_communicator.LocalMesh().NumberOfNodes() != 0)
    {
        KRATOS_ERROR_IF(IsHistorical && !r_communicator.LocalMesh().NodesBegin()->SolutionStepsDataHas(AUX_DISTANCE)) << "Nodal solution step data has no \'AUX_DISTANCE\' variable. Wetted perimeter cannot be computed" << std::endl;

        // Create a vector where all the face edges id are stored.
        std::pair<int,int> aux_pair;
        std::unordered_map<std::pair<int, int>, EdgeDataContainer> edges_map;

        for (auto& r_cond : rModelPart.Conditions())
        {
            if (r_cond.Is(rSkinFlag))
            {
                auto& r_geom = r_cond.GetGeometry();
                const SizeType n_nodes = r_geom.PointsNumber();
                KRATOS_ERROR_IF(n_nodes != 3) << "This function only supports Triangle3D3N geometries." << std::endl;

                // Loop through pairs of nodes to identify unique edges
                for (IndexType i = 0; i < n_nodes - 1; ++i)
                {
                    const IndexType i_id = r_geom[i].Id();
                    for (IndexType j = i + 1; j < n_nodes; ++j)
                    {
                        const IndexType j_id = r_geom[j].Id();

                        // Ensure consistent ordering of node pairs for uniqueness
                        if (i_id < j_id) {
                            aux_pair = std::make_pair<int, int>(i_id, j_id);
                        } else{
                            aux_pair = std::make_pair<int, int>(j_id, i_id);
                        }

                        // Check if the edge is already in the map
                        auto found = edges_map.find(aux_pair);
                        // If not, create a new entry in the map
                        if (found == edges_map.end())
                        {
                            EdgeDataContainer edge_data;
                            edge_data.pNodeI = i_id < j_id ? r_geom(i) : r_geom(j);
                            edge_data.pNodeJ = i_id < j_id ? r_geom(j) : r_geom(i);
                            edge_data.NumberOfRepetitions = 1;
                            edges_map.insert(std::make_pair(aux_pair, edge_data));
                        }
                        // If the edge is already in the map, update the repetition count
                        else
                        {
                            auto &r_edge_data = found->second;
                            r_edge_data.NumberOfRepetitions += 1;
                        }
                    }
                }
            }
        }

        for (auto it = edges_map.begin(); it != edges_map.end();)
        {   // Delete all edges that have more than one repetition, since they are not part of the perimeter
            const auto& r_edge_data = it->second;
            if (r_edge_data.NumberOfRepetitions > 1) {
                it = edges_map.erase(it);
            } else {
                ++it;
            }
        }
        // Calculate de distance of each edge belonging to the perimeter.
        array_1d<double, 3> edge_vector;
        for (auto it = edges_map.begin(); it != edges_map.end(); ++it)
        {
            const auto& r_edge_data = it->second;
            const double distance_value_j = distance_getter(*(r_edge_data.pNodeJ), rDistanceVariable);
            const double distance_value_i = distance_getter(*(r_edge_data.pNodeI), rDistanceVariable);
            // Case 1: The edge is completly wetted
            if ((distance_value_i<0.0) && (distance_value_j<0.0) ){
                edge_vector = r_edge_data.pNodeJ->Coordinates() - r_edge_data.pNodeI->Coordinates();
                const double edge_length = norm_2(edge_vector);
                wedded_perimeter += edge_length;
            }
            // Case 2: The edge is cut. Interpolate the wetted distance.
            else if (distance_value_i * distance_value_j<0){

                const double phi_neg = distance_value_i<0? distance_value_i: distance_value_j;
                const double phi_pos = distance_value_i>0? distance_value_i: distance_value_j;
                const double distance_int = std::abs(phi_neg)/ (std::abs(phi_neg)+  std::abs(phi_pos));
                edge_vector = r_edge_data.pNodeJ->Coordinates() - r_edge_data.pNodeI->Coordinates();
                const double edge_length = norm_2(edge_vector);
                wedded_perimeter += distance_int*edge_length;
            }
        }
    }

    return wedded_perimeter;
}

double HydraulicFluidAuxiliaryUtilities::CalculateFreeSurfaceWidth(
    ModelPart& rModelPart,
    const Flags& rSkinFlag,
    const Variable<double>& rDistanceVariable,
    const bool IsHistorical)
{
    KRATOS_TRY

    const auto& r_communicator = rModelPart.GetCommunicator();
    double width = 0.0;

    // 2D: the free surface is a point of the inlet line. Its "width" is one (per unit thickness) for each crossing.
    if (rModelPart.GetProcessInfo()[DOMAIN_SIZE] == 2) {
        for (const auto& r_condition : r_communicator.LocalMesh().Conditions()) {
            if (!r_condition.Is(rSkinFlag)) {
                continue;
            }
            const auto& r_geometry = r_condition.GetGeometry();
            KRATOS_ERROR_IF(r_geometry.PointsNumber() != 2)
                << "Free-surface width in 2D only supports linear line conditions." << std::endl;
            const double d_0 = IsHistorical ? r_geometry[0].FastGetSolutionStepValue(rDistanceVariable) : r_geometry[0].GetValue(rDistanceVariable);
            const double d_1 = IsHistorical ? r_geometry[1].FastGetSolutionStepValue(rDistanceVariable) : r_geometry[1].GetValue(rDistanceVariable);
            if (d_0 * d_1 < 0.0) {
                width += 1.0;
            }
        }
        return r_communicator.GetDataCommunicator().SumAll(width);
    }

    KRATOS_ERROR_IF(rModelPart.GetProcessInfo()[DOMAIN_SIZE] != 3)
        << "Free-surface width requires a 2D or 3D inlet section." << std::endl;
    for (const auto& r_condition : r_communicator.LocalMesh().Conditions()) {
        if (!r_condition.Is(rSkinFlag)) {
            continue;
        }
        const auto& r_geometry = r_condition.GetGeometry();
        KRATOS_ERROR_IF(r_geometry.PointsNumber() != 3)
            << "Free-surface width only supports triangular conditions." << std::endl;

        array_1d<double, 3> distances = ZeroVector(3);
        bool has_water = false;
        for (IndexType i = 0; i < 3; ++i) {
            distances[i] = IsHistorical ? r_geometry[i].FastGetSolutionStepValue(rDistanceVariable)
                                       : r_geometry[i].GetValue(rDistanceVariable);
            has_water = has_water || distances[i] < 0.0;
        }
        // Count an interface on a shared edge only from its wet side.
        if (!has_water) {
            continue;
        }

        std::array<array_1d<double, 3>, 2> intersections{};
        SizeType number_of_intersections = 0;
        for (IndexType i = 0; i < 3; ++i) {
            if (distances[i] == 0.0) {
                intersections[number_of_intersections++] = r_geometry[i].Coordinates();
            }
        }
        for (IndexType i = 0; i < 3; ++i) {
            const IndexType j = (i + 1) % 3;
            if ((distances[i] < 0.0 && distances[j] > 0.0) ||
                (distances[i] > 0.0 && distances[j] < 0.0)) {
                const double fraction = distances[i] / (distances[i] - distances[j]);
                intersections[number_of_intersections++] = r_geometry[i].Coordinates()
                    + fraction * (r_geometry[j].Coordinates() - r_geometry[i].Coordinates());
            }
        }
        if (number_of_intersections == 2) {
            width += norm_2(intersections[1] - intersections[0]);
        }
    }
    return r_communicator.GetDataCommunicator().SumAll(width);

    KRATOS_CATCH("")
}

double HydraulicFluidAuxiliaryUtilities::CalculateWettedArea(
    ModelPart &rModelPart,
    const Flags &rSkinFlag,
    const Variable<double> &rDistanceVariable,
    bool IsHistorical)
{
    // Auxiliary function to have the posssibility of having non historical or hitorical inlet distance function.
    std::function<double(NodeType &, const Variable<double> &)> distance_getter;
    if (IsHistorical)
    {
        distance_getter = [](NodeType &rNode, const Variable<double> &rDistanceVariable) -> double
        { return rNode.FastGetSolutionStepValue(rDistanceVariable); };
    }
    else
    {
        distance_getter = [](NodeType &rNode, const Variable<double> &rDistanceVariable) -> double
        { return rNode.GetValue(rDistanceVariable); };
    }

    // 2D: the inlet is a line and the wetted "area" is the wetted length (per unit thickness)
    if (rModelPart.GetProcessInfo()[DOMAIN_SIZE] == 2) {
        double wetted_length = 0.0;
        for (const auto& r_cond : rModelPart.Conditions()) {
            if (!r_cond.Is(rSkinFlag)) {
                continue;
            }
            const auto& r_geom = r_cond.GetGeometry();
            KRATOS_ERROR_IF(r_geom.PointsNumber() != 2) << "Wetted area in 2D only supports linear line conditions." << std::endl;
            const double d_0 = r_geom[0].GetValue(rDistanceVariable);
            const double d_1 = r_geom[1].GetValue(rDistanceVariable);
            const double d_min = std::min(d_0, d_1);
            const double d_max = std::max(d_0, d_1);
            if (d_max < 0.0) {
                wetted_length += r_geom.Length();
            } else if (d_min < 0.0) {
                // Cut line: wet fraction from the linear distance
                wetted_length += r_geom.Length() * d_min / (d_min - d_max);
            }
        }
        return wetted_length;
    }

    // Auxiliary container for the fake Triangle2D3 geometries' points
    GeometryType::PointsArrayType aux_points;
    double wetted_area = 0.0;

    for (auto &r_cond : rModelPart.Conditions())
    {   // Create an auxiliary element based on the rskinflag condition.
        if (r_cond.Is(rSkinFlag))
        {
            std::vector<ModelPart::IndexType> elem_nodes_id;
            auto &r_geom = r_cond.GetGeometry();

            // Fill the points array and distances vector
            Vector aux_distances(3);
            for (IndexType i_nodes = 0; i_nodes < r_geom.PointsNumber(); i_nodes++)
            {
                aux_points.push_back(r_geom(i_nodes));
                aux_distances[i_nodes] = r_geom[i_nodes].GetValue(rDistanceVariable);
                // TODO: It should be posible to have an historical distance variable.
                // aux_distances[i_nodes] =distance_getter;
            }
            // Calculate the water area (wetted area) of the cut conditions
            if (FluidAuxiliaryUtilities::IsSplit(aux_distances))
            {
                auto p_splitting_util = Kratos::make_unique<DivideTriangle3D3<NodeType>>(r_geom, aux_distances);
                p_splitting_util->GenerateDivision();
                const auto& r_neg_subdivisions = p_splitting_util->GetNegativeSubdivisions();
                for (const auto& rp_neg_subdivision : r_neg_subdivisions) {
                    wetted_area += rp_neg_subdivision->Area();
                }
            }
            // Calculate the water area (wetted area)
            else if (FluidAuxiliaryUtilities::IsNegative(aux_distances))
            {
                wetted_area += r_geom.Area();
            }
            aux_points.clear();
        }
    }
    return wetted_area;
}

double HydraulicFluidAuxiliaryUtilities::InitialWaterDepth(ModelPart &rModelPart)
{

   //Determine the initial estimate for water depth by considering the average of the maximum and minimum coordinates.
    KRATOS_INFO("HydraulicFluidAuxiliaryUtilities") << "The water depth is assumed to be in the Z direction" << std::endl;
    // double max_value = std::numeric_limits<double>::lowest();
    // double min_value = std::numeric_limits<double>::max();
    // for (auto &r_node : rModelPart.Nodes())
    // {
    //     if (r_node.Z() > max_value)
    //     {
    //         max_value = r_node.Z();
    //     }
    //     if (r_node.Z() < min_value)
    //     {
    //         min_value = r_node.Z();
    //     }
    // }

    double min_value, max_value;
    std::tie(min_value, max_value) = block_for_each<CombinedReduction<MinReduction<double>,MaxReduction<double>>>(rModelPart.Nodes(), [](NodeType& rNode){
        return std::make_tuple(rNode.Z(), rNode.Z());
    });

    return 0.5 * std::abs(max_value - min_value);
}

void HydraulicFluidAuxiliaryUtilities::SetInletVelocity(
    ModelPart &rModelPart,
    double InletVelocity,
    const Variable<double> &rDistanceVariable)
{
    struct AuxTLS
    {
        array_1d<double,3> InletNorm;
        array_1d<double,3> InletVelocity;
    };

    block_for_each(rModelPart.Nodes(), AuxTLS(), [&](NodeType &rNode, AuxTLS &rTLS)
    {
        // Get TLS variables
        auto& inlet_norm = rTLS.InletNorm;
        auto& inlet_velocity = rTLS.InletVelocity;

        inlet_norm = rNode.GetValue(INLET_NORMAL);

        const double n_norm = norm_2(inlet_norm);
        // Orient the velocity vector in the opposite direction of the outer normal to ensure it is directed inwards.

        if (n_norm > 1.0e-12)
        {
            inlet_norm /= -n_norm;
        }
        else
        {
            KRATOS_WARNING("SetInletVelocity") << "Node " << rNode.Id() << " INLET_NORMAL is close to zero." << std::endl;
            inlet_norm /= -1.0;
        }
        //  Inlet velocity vector.
        inlet_velocity = inlet_norm * InletVelocity;

        //  Assign the velocity vector to each node representing water in the inlet condition and fix its value
        if (rNode.GetValue(rDistanceVariable) < 0.0)
        {
            rNode.FastGetSolutionStepValue(VELOCITY) =  inlet_velocity;
            rNode.Fix(VELOCITY_X);
            rNode.Fix(VELOCITY_Y);
            rNode.Fix(VELOCITY_Z);
        }
        else{
            // The air velocity in the inlet node is assumed to be null.
            rNode.FastGetSolutionStepValue(VELOCITY_X) = 0.0;
            rNode.FastGetSolutionStepValue(VELOCITY_Y) = 0.0;
            rNode.FastGetSolutionStepValue(VELOCITY_Z) = 0.0;
            rNode.Fix(VELOCITY_X);
            rNode.Fix(VELOCITY_Y);
            rNode.Fix(VELOCITY_Z);
        }
    });
}

double HydraulicFluidAuxiliaryUtilities::SubmergedInletCheck(
    ModelPart& rInletModelPart,
    const Variable<double>& rDistanceVariable,
    const double DeltaTime)
{
    KRATOS_TRY

    KRATOS_ERROR_IF_NOT(rInletModelPart.HasNodalSolutionStepVariable(DISTANCE_GRADIENT))
        << "DISTANCE_GRADIENT is not a historical variable of '" << rInletModelPart.FullName() << "'." << std::endl;

    double slope_sum = 0.0;
    double cut_conditions = 0.0;
    for (const auto& r_condition : rInletModelPart.GetCommunicator().LocalMesh().Conditions()) {
        const auto& r_geometry = r_condition.GetGeometry();
        SizeType n_positive = 0;
        for (const auto& r_node : r_geometry) {
            if (r_node.GetValue(rDistanceVariable) > 0.0) {
                ++n_positive;
            }
        }
        if (n_positive == 0 || n_positive == r_geometry.PointsNumber()) {
            continue;
        }

        // Cut condition: mean slope of the free surface along the inflow direction (INLET_NORMAL points outwards)
        double condition_slope = 0.0;
        for (const auto& r_node : r_geometry) {
            const array_1d<double, 3>& r_normal = r_node.GetValue(INLET_NORMAL);
            const double normal_norm = norm_2(r_normal);
            if (normal_norm > 1.0e-12) {
                condition_slope -= inner_prod(r_node.FastGetSolutionStepValue(DISTANCE_GRADIENT), r_normal) / normal_norm;
            }
        }
        slope_sum += condition_slope / r_geometry.PointsNumber();
        cut_conditions += 1.0;
    }

    const auto& r_data_comm = rInletModelPart.GetCommunicator().GetDataCommunicator();
    slope_sum = r_data_comm.SumAll(slope_sum);
    cut_conditions = r_data_comm.SumAll(cut_conditions);

    // The inlet free surface does not cross the inlet (dry or fully submerged inlet): no correction
    if (cut_conditions < 1.0) {
        return std::numeric_limits<double>::quiet_NaN();
    }
    const double mean_slope = slope_sum / cut_conditions;
    // TODO: The relaxation velocity should be a parameter of the process, not a hard-coded value done in order to be consistent in units with the distance variable (m/s). It is assumed to be 1 m/s for now.

    const double relaxation_velocity = 1.0;
    block_for_each(rInletModelPart.Nodes(), [&](NodeType& rNode){
        rNode.GetValue(rDistanceVariable) += relaxation_velocity * mean_slope * DeltaTime;
    });

    return mean_slope;

    KRATOS_CATCH("")
}

void HydraulicFluidAuxiliaryUtilities::FreeInlet(ModelPart& rModelPart)
{
    // Free the velocity. The DISTANCE (level set boundary condition) remains fixed while the inlet is active
    // and it is released by the inlet process at the end of its interval.
    block_for_each(rModelPart.Nodes(), [](NodeType &rNode){
        rNode.Free(VELOCITY_X);
        rNode.Free(VELOCITY_Y);
        rNode.Free(VELOCITY_Z);
    });
}
void HydraulicFluidAuxiliaryUtilities::SetInletFreeSurface(ModelPart &rModelPart, const Flags &rSkinFlag,  const Variable<double> &rDistanceVariable)
{
    // Assign the water depth (DISTANCE) to all nodes within the inlet model part to be equal to the water depth corresponding to a Froude number of 1 (&rDistanceVariable).
    block_for_each(rModelPart.Nodes(), [&](NodeType& rNode){
        if (rNode.Is(rSkinFlag)){
            double inlet_dist = rNode.GetValue(rDistanceVariable);
            rNode.FastGetSolutionStepValue(DISTANCE) = inlet_dist;
            rNode.Fix(DISTANCE);
        }
    });
}

void HydraulicFluidAuxiliaryUtilities::CalculateNonIntersectedElementsArtificialViscosity(
    ModelPart &rModelPart,
    double DynamicViscosityMax)
    {
    const auto &r_process_info = rModelPart.GetProcessInfo();

    block_for_each(rModelPart.Elements(), [&](Element &rElement)
    {
        double artificial_viscosity;
        // Check if the element is cut
        double neg_nodes = 0.0;
        double pos_nodes=0.0;
        for (auto &r_node : rElement.GetGeometry())
        {
            double distance = r_node.FastGetSolutionStepValue(DISTANCE);
            if (distance > 0)
            {
                pos_nodes += 1;
            }
            else
            {
                neg_nodes += 1;
            }
        }
        // Calculate the artificial viscosity
        if (neg_nodes > 0 && pos_nodes > 0)
        {
            // If the element is cut, the artificial viscosity is set to zero.
            artificial_viscosity = 0.0;
        }
        else
        {
            // If the element is NOT cut, the artificial viscosity is calculated.
            rElement.Calculate(ARTIFICIAL_DYNAMIC_VISCOSITY,artificial_viscosity ,r_process_info);
            if (artificial_viscosity > DynamicViscosityMax)
            {
                artificial_viscosity = DynamicViscosityMax;
            }
        }
        rElement.SetValue(ARTIFICIAL_DYNAMIC_VISCOSITY, artificial_viscosity);
    });
}

void HydraulicFluidAuxiliaryUtilities::ApplyOutletInflowLimiter(
    ModelPart &rModelPart,
    const Variable<array_1d<double, 3>>& rVariable,
    const Variable<array_1d<double, 3>>& rVariableNormal)
{

    block_for_each(rModelPart.Nodes(), [&](NodeType& rNode)
    {
        array_1d<double, 3>& r_velocity = rNode.FastGetSolutionStepValue(rVariable);
        // We use a non-historical variable in case rVariableNormal is not the NORMAL variable and an auxiliary variable is used
        const array_1d<double, 3>& r_normal = rNode.GetValue(rVariableNormal);
        const double norm_n = norm_2(r_normal);
        if (norm_n > 0.0)
        {
            array_1d<double, 3> n_unit = r_normal / norm_n;
            const double aux = inner_prod(r_velocity, n_unit);
            if (aux < 0.0)
            {
                noalias(r_velocity) -= aux * n_unit;
            }
        }
    });
}

std::size_t HydraulicFluidAuxiliaryUtilities::ImposeOutletPressure(
    ModelPart &rModelPart,
    const double ImposedLevel,
    const double Gravity)
{
    // The vertical direction is Y in 2D and Z in 3D
    const std::size_t vertical_component = rModelPart.GetProcessInfo()[DOMAIN_SIZE] == 2 ? 1 : 2;

    block_for_each(rModelPart.Nodes(), [&](NodeType &rNode){
        const double distance = rNode.FastGetSolutionStepValue(DISTANCE);
        const double depth = std::min(ImposedLevel - rNode.Coordinates()[vertical_component], -distance);
        double& r_external_pressure = rNode.FastGetSolutionStepValue(EXTERNAL_PRESSURE);
        if (distance < 0.0 && depth > 0.0) {
            r_external_pressure = Gravity * rNode.FastGetSolutionStepValue(DENSITY) * depth;
        } else {
            r_external_pressure = 0.0;
        }
    });

    //Number of dry nodes below the imposed level. This check is done in order to see if the imposed level is above the water level
    auto& r_communicator = rModelPart.GetCommunicator();
    const std::size_t dry_nodes = block_for_each<SumReduction<std::size_t>>(r_communicator.LocalMesh().Nodes(), [&](NodeType &rNode){
        const bool is_dry_below_level = rNode.FastGetSolutionStepValue(DISTANCE) > 0.0 && rNode.Coordinates()[vertical_component] < ImposedLevel;
        return is_dry_below_level ? std::size_t(1) : std::size_t(0);
    });
    return r_communicator.GetDataCommunicator().SumAll(static_cast<unsigned int>(dry_nodes));
}

} // namespace Kratos
