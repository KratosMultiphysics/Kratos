//    |  /           |
//    ' /   __| _` | __|  _ \   __|
//    . \  |   (   | |   (   |\__ `
//   _|\_\_|  \__,_|\__|\___/ ____/
//                   Multi-Physics
//
//  License:         BSD License
//                   Kratos default license: kratos/license.txt
//
//  Main authors:    Ruben Zorrilla
//

// System includes
#include <algorithm>
#include <limits>

// External includes

// Project includes
#include "containers/pointer_vector.h"
#include "includes/variables.h"
#include "includes/global_pointer_variables.h"
#include "modified_shape_functions/triangle_2d_3_modified_shape_functions.h"
#include "modified_shape_functions/triangle_3d_3_modified_shape_functions.h"
#include "modified_shape_functions/tetrahedra_3d_4_modified_shape_functions.h"
#include "utilities/element_size_calculator.h"
#include "utilities/mls_shape_functions_utility.h"
#include "utilities/plane_approximation_utility.h"
#include "utilities/rbf_shape_functions_utility.h"
#include "utilities/parallel_utilities.h"
#include "utilities/reduction_utilities.h"
#include "utilities/shifted_boundary_meshless_interface_utility.h"

namespace Kratos
{

namespace
{
    using GeometryType = ShiftedBoundaryMeshlessInterfaceUtility::GeometryType;
    using ModifiedShapeFunctionsFactoryType = ShiftedBoundaryMeshlessInterfaceUtility::ModifiedShapeFunctionsFactoryType;

    // Surrogate edge: active element and local index of the face shared with a non-active element
    using SurrogateEdgeType = std::pair<const Element*, std::size_t>;

    /**
     * @brief Add the surrogate edges of shell meshes (Triangle3D3) that contain the given surrogate boundary node
     * @param rNode Node to be checked
     * @param rSurrogateEdges Edges found so far, each edge is stored once
     */
    void AddSurrogateEdges(
        const Node& rNode,
        std::vector<SurrogateEdgeType>& rSurrogateEdges)
    {
        if (!rNode.Is(BOUNDARY) || !rNode.Has(NEIGHBOUR_ELEMENTS)) {
            return;
        }
        const auto& r_node_neighs = rNode.GetValue(NEIGHBOUR_ELEMENTS);
        for (std::size_t i_neigh = 0; i_neigh < r_node_neighs.size(); ++i_neigh) {
            const auto p_elem = r_node_neighs(i_neigh).get();
            if (p_elem == nullptr || !p_elem->Is(ACTIVE) || !p_elem->Has(NEIGHBOUR_ELEMENTS)) continue;
            const auto& r_geom = p_elem->GetGeometry();
            if (r_geom.GetGeometryType() != GeometryData::KratosGeometryType::Kratos_Triangle3D3) continue;
            const auto& r_face_neighs = p_elem->GetValue(NEIGHBOUR_ELEMENTS);
            for (std::size_t i_face = 0; i_face < 3; ++i_face) {
                if (r_geom[i_face].Id() == rNode.Id()) continue; // Face i is opposite to node i
                const auto p_neigh = r_face_neighs(i_face).get();
                if (p_neigh == nullptr || p_neigh->Is(ACTIVE)) continue;
                const SurrogateEdgeType edge(p_elem, i_face);
                if (std::find(rSurrogateEdges.begin(), rSurrogateEdges.end(), edge) == rSurrogateEdges.end()) {
                    rSurrogateEdges.push_back(edge);
                }
            }
        }
    }

    /**
     * @brief Penalty length of a cut shell element
     * Mean height 2A/|e| of the active elements over the surrogate edges e adjacent to the cut element
     * @param rCutElement Cut element
     * @param DefaultSize Size returned if there are no such edges (e.g. if the geometry is not a shell)
     */
    double CalculatePenaltyLength(
        const Element& rCutElement,
        const double DefaultSize)
    {
        std::vector<SurrogateEdgeType> surrogate_edges;
        for (const auto& r_node : rCutElement.GetGeometry()) {
            AddSurrogateEdges(r_node, surrogate_edges);
        }
        double sum = 0.0;
        for (const auto& r_edge : surrogate_edges) {
            const auto& r_geom = r_edge.first->GetGeometry();
            const std::size_t i_face = r_edge.second;
            sum += 2.0 * r_geom.Area() / norm_2(r_geom[(i_face + 1) % 3].Coordinates() - r_geom[(i_face + 2) % 3].Coordinates());
        }
        return surrogate_edges.empty() ? DefaultSize : sum / static_cast<double>(surrogate_edges.size());
    }

    /**
     * @brief Longest edge of a geometry
     */
    double CalculateLongestEdge(const GeometryType& rGeometry)
    {
        double h_max = 0.0;
        for (std::size_t a = 0; a < rGeometry.PointsNumber(); ++a) {
            for (std::size_t b = a + 1; b < rGeometry.PointsNumber(); ++b) {
                h_max = std::max(h_max, norm_2(rGeometry[a].Coordinates() - rGeometry[b].Coordinates()));
            }
        }
        return h_max;
    }

    /**
     * @brief Position of a node in the cloud (the cloud size if it is not found)
     */
    std::size_t FindCloudIndex(
        const PointerVector<Node>& rCloudNodes,
        const std::size_t NodeId)
    {
        std::size_t i_cl = 0;
        while (i_cl < rCloudNodes.size() && rCloudNodes[i_cl].Id() != NodeId) {
            ++i_cl;
        }
        return i_cl;
    }

    /**
     * @brief DSG shear coefficients [row][node] of the 3-node shell with respect to uz, rx and ry
     * @param rGeometry Shell triangle
     * @param rE1 First in-plane axis
     * @param rE2 Second in-plane axis
     */
    void CalculateDSGCoefficients(
        const GeometryType& rGeometry,
        const array_1d<double,3>& rE1,
        const array_1d<double,3>& rE2,
        double (&rUz)[2][3],
        double (&rRx)[2][3],
        double (&rRy)[2][3])
    {
        const array_1d<double,3> v_10 = rGeometry[1].Coordinates() - rGeometry[0].Coordinates();
        const array_1d<double,3> v_20 = rGeometry[2].Coordinates() - rGeometry[0].Coordinates();
        const double a = inner_prod(v_10, rE1);
        const double b = inner_prod(v_10, rE2);
        const double c = inner_prod(v_20, rE2);
        const double d = inner_prod(v_20, rE1);
        array_1d<double,3> cross;
        MathUtils<double>::CrossProduct(cross, v_10, v_20);
        const double area = 0.5 * norm_2(cross);
        const double A2 = 2.0 * area;

        rUz[0][0] = (b - c) / A2; rRx[0][0] = 0.0;            rRy[0][0] = area / A2;
        rUz[0][1] = c / A2;       rRx[0][1] = -b*c/2.0/A2;    rRy[0][1] = a*c/2.0/A2;
        rUz[0][2] = -b / A2;      rRx[0][2] = b*c/2.0/A2;     rRy[0][2] = -b*d/2.0/A2;
        rUz[1][0] = (d - a) / A2; rRx[1][0] = -area / A2;     rRy[1][0] = 0.0;
        rUz[1][1] = -d / A2;      rRx[1][1] = b*d/2.0/A2;     rRy[1][1] = -a*d/2.0/A2;
        rUz[1][2] = a / A2;       rRx[1][2] = -a*c/2.0/A2;    rRy[1][2] = a*d/2.0/A2;
    }

    /**
     * @brief Strain operator of the active shell element whose surrogate edge is closest to the given point
     * It is used for the flux of the Neumann term, Zorrilla et al. (2024), eq. (11)
     * @param rSurrogateEdges Candidate surrogate edges
     * @param rPoint Point on the boundary
     * @param rCloudNodes Cloud nodes of the condition
     * @param rE1 First axis of the local frame of the cut element
     * @param rE2 Second axis of the local frame of the cut element
     * @param rE3 Normal of the cut element
     * @return Rows 0-5: membrane and bending, 6-7: DSG shear times the Stenberg factor, 8-9: displacement-based shear
     */
    Matrix CalculateOwnFluxOperator(
        const std::vector<SurrogateEdgeType>& rSurrogateEdges,
        const array_1d<double,3>& rPoint,
        const PointerVector<Node>& rCloudNodes,
        const array_1d<double,3>& rE1,
        const array_1d<double,3>& rE2,
        const array_1d<double,3>& rE3)
    {
        // Find the closest surrogate edge and the local coordinate of the closest point on it
        double min_dist = std::numeric_limits<double>::max();
        std::size_t i_min = 0;
        double s_min = 0.0;
        for (std::size_t i = 0; i < rSurrogateEdges.size(); ++i) {
            const auto& r_edge_geom = rSurrogateEdges[i].first->GetGeometry();
            const std::size_t i_face = rSurrogateEdges[i].second;
            const array_1d<double,3> p_a = r_edge_geom[(i_face + 1) % 3].Coordinates();
            const array_1d<double,3> v_ab = r_edge_geom[(i_face + 2) % 3].Coordinates() - p_a;
            const double s = std::min(1.0, std::max(0.0, inner_prod(rPoint - p_a, v_ab) / inner_prod(v_ab, v_ab)));
            const double dist = norm_2(rPoint - p_a - s * v_ab);
            if (dist < min_dist) {
                min_dist = dist;
                i_min = i;
                s_min = s;
            }
        }
        const Element& r_elem = *rSurrogateEdges[i_min].first;
        const auto& r_geom = r_elem.GetGeometry();
        const std::size_t i_face = rSurrogateEdges[i_min].second;

        // Shape functions at the closest point and their gradients in the local frame
        double N[3] = {0.0, 0.0, 0.0};
        N[(i_face + 1) % 3] = 1.0 - s_min;
        N[(i_face + 2) % 3] = s_min;
        double x[3], y[3];
        for (std::size_t i = 0; i < 3; ++i) {
            const array_1d<double,3> d = r_geom[i].Coordinates() - r_geom[0].Coordinates();
            x[i] = inner_prod(d, rE1);
            y[i] = inner_prod(d, rE2);
        }
        const double det = (x[1] - x[0]) * (y[2] - y[0]) - (x[2] - x[0]) * (y[1] - y[0]);
        const double DN_Dx[3] = {(y[1] - y[2]) / det, (y[2] - y[0]) / det, (y[0] - y[1]) / det};
        const double DN_Dy[3] = {(x[2] - x[1]) / det, (x[0] - x[2]) / det, (x[1] - x[0]) / det};

        // DSG shear and Stenberg factor
        double uz[2][3], rx[2][3], ry[2][3];
        CalculateDSGCoefficients(r_geom, rE1, rE2, uz, rx, ry);
        const double h_e = CalculateLongestEdge(r_geom);
        const double t = r_elem.GetProperties()[THICKNESS];
        double alpha = 0.1;
        const double stenberg = t * t / (t * t + alpha * h_e * h_e);

        Matrix B = ZeroMatrix(10, 6 * rCloudNodes.size());
        for (std::size_t i = 0; i < 3; ++i) {
            const std::size_t i_cl = FindCloudIndex(rCloudNodes, r_geom[i].Id());
            KRATOS_ERROR_IF(i_cl == rCloudNodes.size()) << "Node " << r_geom[i].Id() << " is not in the condition cloud." << std::endl;
            const std::size_t u = 6 * i_cl;
            const std::size_t r = u + 3;
            for (std::size_t k = 0; k < 3; ++k) {
                B(0, u + k) = DN_Dx[i] * rE1[k];
                B(1, u + k) = DN_Dy[i] * rE2[k];
                B(2, u + k) = DN_Dy[i] * rE1[k] + DN_Dx[i] * rE2[k];
                B(3, r + k) = DN_Dx[i] * rE2[k];
                B(4, r + k) = -DN_Dy[i] * rE1[k];
                B(5, r + k) = -DN_Dx[i] * rE1[k] + DN_Dy[i] * rE2[k];
                for (std::size_t row = 0; row < 2; ++row) {
                    B(6 + row, u + k) = stenberg * uz[row][i] * rE3[k];
                    B(6 + row, r + k) = stenberg * (rx[row][i] * rE1[k] + ry[row][i] * rE2[k]);
                }
                B(8, u + k) = DN_Dx[i] * rE3[k];
                B(8, r + k) = N[i] * rE2[k];
                B(9, u + k) = DN_Dy[i] * rE3[k];
                B(9, r + k) = -N[i] * rE1[k];
            }
        }
        return B;
    }

    /**
     * @brief Check if current geometry is split
     * This method checks if current geometry is split from the nodal historical level set values
     * @param rGeometry Geometry to be checked
     * @param rLevelSetVariable Variable storing the level set function
     * @return true If split
     * @return false If not split
     */
    bool IsSplit(
        const GeometryType& rGeometry,
        const Variable<double>& rLevelSetVariable)
    {
        std::size_t n_neg = 0;
        std::size_t n_pos = 0;
        for (const auto& r_node : rGeometry) {
            if (r_node.FastGetSolutionStepValue(rLevelSetVariable) < 0.0) {
                n_neg++;
            } else {
                n_pos++;
            }
        }
        return (n_pos != 0 && n_neg != 0);
    }

    /**
     * @brief Check if current geometry is in negative side
     * This method checks if current geometry has negative level set value in all the nodes
     * @param rGeometry Geometry to be checked
     * @param rLevelSetVariable Variable storing the level set function
     * @return true If all nodes are negative
     * @return false If there is one or more positive nodes
     */
    bool IsNegative(
        const GeometryType& rGeometry,
        const Variable<double>& rLevelSetVariable)
    {
        std::size_t n_neg = 0;
        for (const auto& r_node : rGeometry) {
            if (r_node.FastGetSolutionStepValue(rLevelSetVariable) < 0.0) {
                n_neg++;
            }
        }
        return (n_neg == rGeometry.PointsNumber());
    }

    /**
     * @brief Set the nodal distances vector
     * This method saves the nodal historical values of level set in the provided vector
     * @param rGeometry Geometry from which the nodal values are retrieved
     * @param rLevelSetVariable Variable storing the level set function
     * @param rNodalDistances Vector container to store the distance values
     */
    void SetNodalDistancesVector(
        const GeometryType& rGeometry,
        const Variable<double>& rLevelSetVariable,
        Vector& rNodalDistances)
    {
        const std::size_t n_nodes = rGeometry.PointsNumber();
        if (rNodalDistances.size() != n_nodes) {
            rNodalDistances.resize(n_nodes);
        }
        std::size_t i = 0;
        for (const auto& r_node : rGeometry) {
            rNodalDistances[i++] = r_node.FastGetSolutionStepValue(rLevelSetVariable);
        }
        // Avoid degenerate sub-elements by moving nodal values with |phi| < 1e-6 h to +-1e-6 h (zero counts as positive)
        const double tolerance = 1.0e-6 * CalculateLongestEdge(rGeometry);
        for (std::size_t j = 0; j < n_nodes; ++j) {
            if (std::abs(rNodalDistances[j]) < tolerance) {
                rNodalDistances[j] = (rNodalDistances[j] < 0.0) ? -tolerance : tolerance;
            }
        }
    }

    /**
     * @brief Get the standard modified shape functions factory object
     * This function returns a prototype for the split shape functions calculation from the provided geometry
     * @param rGeometry Input geometry
     * @return ModifiedShapeFunctionsFactoryType Factory to be used for the split shape functions calculation
     */
    ModifiedShapeFunctionsFactoryType GetStandardModifiedShapeFunctionsFactory(const GeometryType& rGeometry)
    {
        switch (rGeometry.GetGeometryType()) {
            case GeometryData::KratosGeometryType::Kratos_Triangle2D3:
                return [](const GeometryType::Pointer pGeometry, const Vector& rNodalDistances)->ModifiedShapeFunctions::UniquePointer{
                    return Kratos::make_unique<Triangle2D3ModifiedShapeFunctions>(pGeometry, rNodalDistances);};
            case GeometryData::KratosGeometryType::Kratos_Tetrahedra3D4:
                return [](const GeometryType::Pointer pGeometry, const Vector& rNodalDistances)->ModifiedShapeFunctions::UniquePointer{
                    return Kratos::make_unique<Tetrahedra3D4ModifiedShapeFunctions>(pGeometry, rNodalDistances);};
            case GeometryData::KratosGeometryType::Kratos_Triangle3D3:
                return [](const GeometryType::Pointer pGeometry, const Vector& rNodalDistances)->ModifiedShapeFunctions::UniquePointer{
                    return Kratos::make_unique<Triangle3D3ModifiedShapeFunctions>(pGeometry, rNodalDistances);};
            default:
                KRATOS_ERROR << "Asking for a non-implemented modified shape functions geometry.";
        }
    }

    /**
     * @brief Computes an orthonormal local basis (base point, e1, e2) for the best-fit tangent
     * plane through a cloud of points that are genuinely embedded in 3D 
     * @param rPoints Matrix (n_points x 3) with the cloud point coordinates
     * @param rBasePoint Output: the plane's base point (centroid-like, from PlaneApproximationUtility)
     * @param rE1 Output: first in-plane orthonormal basis vector
     * @param rE2 Output: second in-plane orthonormal basis vector
     */
    void ComputeTangentPlaneBasis(
        const Matrix& rPoints,
        array_1d<double,3>& rBasePoint,
        array_1d<double,3>& rE1,
        array_1d<double,3>& rE2)
    {
        const std::size_t n_points = rPoints.size1();
        std::vector<array_1d<double,3>> points_vect(n_points);
        for (std::size_t i = 0; i < n_points; ++i) {
            points_vect[i] = row(rPoints, i);
        }

        array_1d<double,3> normal;
        PlaneApproximationUtility<3>::ComputePlaneApproximation(points_vect, rBasePoint, normal);
        normal /= norm_2(normal);

        // Pick the global axis least aligned with the normal to build a well-conditioned e1
        array_1d<double,3> aux_dir = ZeroVector(3);
        const std::size_t min_comp = std::abs(normal[0]) <= std::abs(normal[1])
            ? (std::abs(normal[0]) <= std::abs(normal[2]) ? 0 : 2)
            : (std::abs(normal[1]) <= std::abs(normal[2]) ? 1 : 2);
        aux_dir[min_comp] = 1.0;

        MathUtils<double>::CrossProduct(rE1, normal, aux_dir);
        rE1 /= norm_2(rE1);
        MathUtils<double>::CrossProduct(rE2, normal, rE1);
    }

    /**
     * @brief Projects a cloud of 3D points and an evaluation point onto their own best-fit
     * tangent plane, returning 2D local (u,v) coordinates
     */
    void ProjectOntoTangentPlane(
        const Matrix& rPoints,
        const array_1d<double,3>& rX,
        Matrix& rProjectedPoints,
        array_1d<double,3>& rProjectedX)
    {
        array_1d<double,3> base_point, e1, e2;
        ComputeTangentPlaneBasis(rPoints, base_point, e1, e2);

        const std::size_t n_points = rPoints.size1();
        rProjectedPoints.resize(n_points, 3, false);
        for (std::size_t i = 0; i < n_points; ++i) {
            const array_1d<double,3> rel = row(rPoints, i) - base_point;
            rProjectedPoints(i,0) = inner_prod(rel, e1);
            rProjectedPoints(i,1) = inner_prod(rel, e2);
            rProjectedPoints(i,2) = 0.0;
        }

        const array_1d<double,3> rel_x = rX - base_point;
        rProjectedX[0] = inner_prod(rel_x, e1);
        rProjectedX[1] = inner_prod(rel_x, e2);
        rProjectedX[2] = 0.0;
    }
}

    ShiftedBoundaryMeshlessInterfaceUtility::ShiftedBoundaryMeshlessInterfaceUtility(
        Model& rModel,
        Parameters ThisParameters)
    {
        // Validate input settings with defaults
        ThisParameters.ValidateAndAssignDefaults(GetDefaultParameters());

        // Retrieve the required model parts
        const std::string model_part_name = ThisParameters["model_part_name"].GetString();
        const std::string boundary_sub_model_part_name = ThisParameters["boundary_sub_model_part_name"].GetString();
        mpModelPart = &rModel.GetModelPart(model_part_name);
        if (mpModelPart->HasSubModelPart(boundary_sub_model_part_name)) {
            mpBoundarySubModelPart = &(mpModelPart->GetSubModelPart(boundary_sub_model_part_name));
            KRATOS_WARNING_IF("ShiftedBoundaryMeshlessInferfaceProcess", mpBoundarySubModelPart->NumberOfNodes() != 0) << "Provided SBM model part has nodes." << std::endl;
            KRATOS_WARNING_IF("ShiftedBoundaryMeshlessInferfaceProcess", mpBoundarySubModelPart->NumberOfElements() != 0) << "Provided SBM model part has elements." << std::endl;
            KRATOS_WARNING_IF("ShiftedBoundaryMeshlessInferfaceProcess", mpBoundarySubModelPart->NumberOfConditions() != 0) << "Provided SBM model part has conditions." << std::endl;
        } else {
            mpBoundarySubModelPart = &(mpModelPart->CreateSubModelPart(boundary_sub_model_part_name));
        }

        // Save a pointer to variable storing the level set
        const std::string levelset_variable_name = ThisParameters["levelset_variable_name"].GetString();
        if (KratosComponents<Variable<double>>::Has(levelset_variable_name)) {
            mpLevelSetVariable = &KratosComponents<Variable<double>>::Get(levelset_variable_name);
        } else {
            KRATOS_ERROR << "Provided 'levelset_variable_name' " << levelset_variable_name << " is not registered." << std::endl;
        }

        // Set the order of the MLS extension operator used in the MLS shape functions utility
        mMLSExtensionOperatorOrder = ThisParameters["mls_extension_operator_order"].GetInt();

        // If true, the basis is created such that it is conforming with the linear FE space of the surrogate boundary
        mConformingBasis = ThisParameters["conforming_basis"].GetBool();

        mNitscheFlag = ThisParameters["nitsche_flag"].GetBool();

        // If true, the basis is created such that the surrogate boundary gradient is kept
        const std::string ext_op_type = ThisParameters["extension_operator_type"].GetString();
        if (ext_op_type == "MLS") {
            mExtensionOperator = ExtensionOperator::MLS;
        } else if (ext_op_type == "RBF") {
            mExtensionOperator = ExtensionOperator::RBF;
        } else if (ext_op_type == "gradient_based") {
            mExtensionOperator = ExtensionOperator::GradientBased;
        } else {
            KRATOS_ERROR << "Wrong 'extension_operator_type' provided. Available options are 'MLS', 'RBF' and 'gradient_based'." << std::endl;
        }

        // Check that the basis settings are correct
        KRATOS_ERROR_IF(mExtensionOperator == ExtensionOperator::RBF && !mConformingBasis)
            << "'RBF' extension operator can only be used with conforming basis." << std::endl;
        KRATOS_ERROR_IF(mExtensionOperator == ExtensionOperator::GradientBased && !mConformingBasis)
            << "'gradient_based' extension operator can only be used with conforming basis." << std::endl;

        // Set the SBM condition prototype to be used in the condition creation
        if (!mNitscheFlag) {
            std::string interface_condition_name = ThisParameters["sbm_interface_condition_name"].GetString();
            KRATOS_ERROR_IF(interface_condition_name == "") << "SBM interface condition has not been provided." << std::endl;
            mpConditionPrototype = &KratosComponents<Condition>::Get(interface_condition_name);
        }
    };

    void ShiftedBoundaryMeshlessInterfaceUtility::CalculateExtensionOperator()
    {
        if (mExtensionOperator == ExtensionOperator::GradientBased) {
            CalculateGradientBasedConformingExtensionBasis();
        } else {
            if (mConformingBasis) {
                CalculateMeshlessBasedConformingExtensionBasis();
            } else {
                CalculateMeshlessBasedNonConformingExtensionBasis();
            }
        }
    }

    const Parameters ShiftedBoundaryMeshlessInterfaceUtility::GetDefaultParameters() const
    {
        const Parameters default_parameters = Parameters(R"({
            "model_part_name" : "",
            "boundary_sub_model_part_name" : "",
            "sbm_interface_condition_name" : "",
            "conforming_basis" : true,
            "nitsche_flag" : false,
            "extension_operator_type" : "MLS",
            "mls_extension_operator_order" : 1,
            "levelset_variable_name" : "DISTANCE"
        })" );

        return default_parameters;
    }

    void ShiftedBoundaryMeshlessInterfaceUtility::CalculateGradientBasedConformingExtensionBasis()
    {
        // Get DOMAIN_SIZE
        const auto& r_process_info = mpModelPart->GetProcessInfo();
        KRATOS_ERROR_IF_NOT(r_process_info.Has(DOMAIN_SIZE)) << "'DOMAIN_SIZE' not present in ProcessInfo container." << std::endl;
        std::size_t domain_size = r_process_info[DOMAIN_SIZE];

        // Set the required interface flags
        SetInterfaceFlags();

        // Create the nodal gradient projection weights
        // This means to build a gradient reconstruction for each node in the surrogate boundary from the positive neighbour values
        auto sur_bd_nodes_map = SetSurrogateBoundaryNodalGradientWeights();

        // Set the modified shape functions factory
        // Note that unique geometry in the mesh is assumed
        KRATOS_ERROR_IF_NOT(mpModelPart->NumberOfElements())
            << "There are no elements in background mesh model part '" << mpModelPart->FullName() << "'." << std::endl;
        const auto& r_begin_geom = mpModelPart->ElementsBegin()->GetGeometry();
        auto p_mod_sh_func_factory = GetStandardModifiedShapeFunctionsFactory(r_begin_geom);

        // Get the element size calculation function
        // Note that unique geometry in the mesh is assumed
        auto p_element_size_func = GetElementSizeFunction(r_begin_geom);

        // Get max condition id
        std::size_t max_cond_id = block_for_each<MaxReduction<std::size_t>>(mpModelPart->Conditions(), [](const Condition& rCondition){return rCondition.Id();});

        // Loop the elements to create the negative nodes basis
        NodesCloudMapType ext_op_map;
        for (auto& rElement : mpModelPart->Elements()) {

            // Check if the element is split
            const auto p_geom = rElement.pGetGeometry();
            if (IsSplit(*p_geom, *mpLevelSetVariable)) {
                // Find the intersected element negative nodes
                for (auto& r_node : *p_geom) {

                    // Check if the current node weight have been already computed
                    const std::size_t found = ext_op_map.count(&r_node);
                    if (r_node.IsNot(ACTIVE) && !found) {

                        // Get the neighbouring nodes that belong to the surrogate boundary
                        std::vector<std::size_t> bd_nodes_ids;
                        auto& r_neigh_vect = r_node.GetValue(NEIGHBOUR_NODES);
                        for (auto& r_bd_neigh : r_neigh_vect) {
                            if (r_bd_neigh.Is(BOUNDARY)) {
                                bd_nodes_ids.push_back(r_bd_neigh.Id());
                            }
                        }

                        // Calculate the weight of each surrogate node from its distance
                        // This is a weighted average between all the surrogate boundary nodes neighbouring the current extension node
                        double inv_tot_dist = 0.0;
                        std::size_t aux_i = 0;
                        Vector w_sur_nodes(bd_nodes_ids.size());
                        for (std::size_t bd_node_id : bd_nodes_ids) {
                            const auto p_sur_bd_node = mpModelPart->pGetNode(bd_node_id);
                            const double aux_dist = 1.0 / r_node.Distance(*p_sur_bd_node);
                            inv_tot_dist += aux_dist;
                            w_sur_nodes(aux_i) = aux_dist;
                            ++aux_i;
                        }
                        w_sur_nodes /= inv_tot_dist;

                        // Set the cloud weights
                        // In here we calculate the final weights for the extension operator
                        // Note that this includes the gradient projection from the surrogate nodes
                        aux_i = 0;
                        std::map<std::size_t, double> cloud_data_map;
                        for (std::size_t sur_bd_id : bd_nodes_ids) {
                            const double w_sur_node = w_sur_nodes(aux_i);
                            const auto p_sur_bd_node = mpModelPart->pGetNode(sur_bd_id);
                            const auto& r_sur_bd_dn_dx_data = sur_bd_nodes_map[sur_bd_id];
                            array_1d<double,3> proj_vect = r_node.Coordinates() - p_sur_bd_node->Coordinates();

                            // Add projected gradients weights
                            for (auto& dn_dx_data : r_sur_bd_dn_dx_data) {
                                // Calculate gradient edge projection
                                const auto& aux_dn_dx = dn_dx_data.second;
                                double dn_dx_proj_w = 0.0;
                                for (std::size_t d = 0; d < domain_size; ++d) {
                                    dn_dx_proj_w += aux_dn_dx[d] * proj_vect[d];
                                }
                                dn_dx_proj_w *= w_sur_node;

                                // Save current value
                                const std::size_t aux_id = dn_dx_data.first;
                                auto it_found = cloud_data_map.find(aux_id);
                                if (it_found != cloud_data_map.end()) {
                                    auto& r_val = it_found->second;
                                    r_val += dn_dx_proj_w;
                                } else {
                                    cloud_data_map.insert(std::make_pair(aux_id, dn_dx_proj_w));
                                }
                            }

                            // Add the current surrogate node weight
                            // Note that the "negative" node value is the surrogate nodes average one plus de nodal gradients average contribution
                            auto it_found = cloud_data_map.find(sur_bd_id);
                            if (it_found != cloud_data_map.end()) {
                                auto& r_val = it_found->second;
                                r_val += w_sur_node;
                            } else {
                                cloud_data_map.insert(std::make_pair(sur_bd_id, w_sur_node));
                            }

                            ++aux_i;
                        }

                        // Save the extension operator nodal data
                        std::size_t n_cl_nod = cloud_data_map.size();
                        double w_tot = 0.0;
                        CloudDataVectorType cloud_data_vector(n_cl_nod);
                        std::size_t i_cl_nod = 0;
                        for (auto& it_data : cloud_data_map) {
                            auto p_cl_node = mpModelPart->pGetNode(it_data.first);
                            auto i_data = std::make_pair(p_cl_node, it_data.second);
                            w_tot += it_data.second;
                            cloud_data_vector(i_cl_nod) = i_data;
                            i_cl_nod++;
                        }
                        KRATOS_ERROR_IF(std::abs(w_tot - 1.0 ) > 1.0e-12) << "Non-unit total weight " << w_tot << " for ext. operator in node " << r_node.Id() << std::endl;

                        auto ext_op_key_data = std::make_pair(&r_node, cloud_data_vector);
                        ext_op_map.insert(ext_op_key_data);
                    }
                }
            }
        }

        // Create the interface conditions
        //TODO: THIS CAN BE PARALLEL (WE JUST NEED TO MAKE CRITICAL THE CONDITION ID UPDATE)
        for (auto& rElement : mpModelPart->Elements()) {
            // Check if the element is split
            const auto p_geom = rElement.pGetGeometry();
            if (IsSplit(*p_geom, *mpLevelSetVariable)) {
                // Set up the distances vector
                const auto& r_geom = *p_geom;
                const std::size_t n_nodes = r_geom.PointsNumber();
                Vector nodal_distances(n_nodes);
                SetNodalDistancesVector(r_geom, *mpLevelSetVariable, nodal_distances);

                // Set the modified shape functions pointer and calculate the positive interface data
                auto p_mod_sh_func = p_mod_sh_func_factory(p_geom, nodal_distances);
                Vector pos_int_w;
                Matrix pos_int_N;
                std::vector<array_1d<double,3>> pos_int_n;
                typename ModifiedShapeFunctions::ShapeFunctionsGradientsType pos_int_DN_DX;
                //TODO: Add a method without the interface gradients
                p_mod_sh_func->ComputeInterfacePositiveSideShapeFunctionsAndGradientsValues(pos_int_N, pos_int_DN_DX, pos_int_w, GeometryData::IntegrationMethod::GI_GAUSS_2);
                p_mod_sh_func->ComputePositiveSideInterfaceAreaNormals(pos_int_n, GeometryData::IntegrationMethod::GI_GAUSS_2);

                // Calculate parent element size for the SBM BC imposition
                const double h = CalculatePenaltyLength(rElement, p_element_size_func(*p_geom));

                // Create an auxiliary set with all the cloud nodes that affect the current element
                NodesCloudSetType cloud_nodes_set;
                for (auto& r_node : r_geom) {
                    NodeType::Pointer p_node = &r_node;
                    if (r_node.Is(ACTIVE)) {
                        cloud_nodes_set.insert(p_node);
                    } else {
                        auto& r_ext_op_data = ext_op_map[p_node];
                        for (auto it_data = r_ext_op_data.begin(); it_data != r_ext_op_data.end(); ++it_data) {
                            auto& p_node = std::get<0>(*it_data);
                            cloud_nodes_set.insert(p_node);
                        }
                    }
                }

                // Save previous resuls in a pointer vector to be used in the creation of the condition
                // Note that the obtained cloud is sorted by id to properly get the extension operator data
                PointerVector<NodeType> cloud_nodes_vector;
                const std::size_t n_cloud_nodes = cloud_nodes_set.size();
                cloud_nodes_vector.resize(n_cloud_nodes);
                std::size_t aux_i = 0;
                for (auto it_set = cloud_nodes_set.begin(); it_set != cloud_nodes_set.end(); ++it_set) {
                    cloud_nodes_vector(aux_i++) = *it_set;
                }
                std::sort(cloud_nodes_vector.ptr_begin(), cloud_nodes_vector.ptr_end(), [](NodeType::Pointer& pNode1, NodeType::Pointer rNode2){return (pNode1->Id() < rNode2->Id());});

                // Iterate the interface Gauss pts.
                DenseVector<double> i_g_N;
                DenseMatrix<double> i_g_DN_DX;
                array_1d<double,3> i_g_coords;
                const std::size_t n_int_pts = pos_int_w.size();
                for (std::size_t i_g = 0; i_g < n_int_pts; ++i_g) {
                    // Calculate Gauss pt. coordinates
                    i_g_N = row(pos_int_N, i_g);
                    i_g_DN_DX = pos_int_DN_DX[i_g];
                    noalias(i_g_coords) = ZeroVector(3);
                    for (std::size_t i_node = 0; i_node < n_nodes; ++i_node) {
                        noalias(i_g_coords) += i_g_N[i_node] * r_geom[i_node].Coordinates();
                    }

                    // Initialize the extension operator containers
                    const std::size_t n_cl_nodes = cloud_nodes_vector.size();
                    const std::size_t n_dim = r_geom.WorkingSpaceDimension();
                    Vector N_container = ZeroVector(n_cl_nodes);
                    Matrix DN_DX_container = ZeroMatrix(n_cl_nodes, n_dim);

                    // Loop the nodes that are involved in the current element
                    for (std::size_t i_node = 0; i_node < n_nodes; ++i_node) {
                        const auto& r_node = r_geom[i_node];
                        if (r_node.Is(ACTIVE)) {
                            // If it is ACTIVE (positive) side add the standard shape function contribution
                            // Note that we need to check for the ids to match in the geometry as nodes in the map are mixed
                            for (std::size_t i_cl = 0; i_cl < n_cl_nodes; ++i_cl) {
                                auto& p_cl_node = cloud_nodes_vector(i_cl);
                                if (r_node.Id() == p_cl_node->Id()) {
                                    N_container(i_cl) += i_g_N(i_node);
                                    for (std::size_t d = 0; d < n_dim; ++d) {
                                        DN_DX_container(i_cl,d) += i_g_DN_DX(i_node,d);
                                    }
                                    break;
                                }
                            }
                        } else {
                            // Get the weight as the corresponding nodal shape function value
                            const double i_node_N = i_g_N(i_node);
                            const auto i_node_grad_N = row(i_g_DN_DX, i_node);

                            // If it is not ACTIVE (negative side) search for the extension operator data
                            auto p_node = r_geom(i_node);
                            auto& ext_op_data = ext_op_map[p_node];

                            // Loop the current negative node to get its extrapolation operator data and apply the weight to make the basis conformant
                            // Note that we need to check for the ids to match in the geometry as nodes in the map are mixed
                            for (auto it_data = ext_op_data.begin(); it_data != ext_op_data.end(); ++it_data) {
                                auto& r_node_data = *it_data;
                                std::size_t data_node_id = (std::get<0>(r_node_data))->Id();
                                for (std::size_t i_cl = 0; i_cl < n_cl_nodes; ++i_cl) {
                                    auto& p_cl_node = cloud_nodes_vector(i_cl);
                                    if (p_cl_node->Id() == data_node_id) {
                                        const double i_cl_node_N = std::get<1>(r_node_data);
                                        N_container(i_cl) += i_node_N * i_cl_node_N;
                                        for (std::size_t d = 0; d < n_dim; ++d) {
                                            DN_DX_container(i_cl,d) += i_node_grad_N(d) * i_cl_node_N;
                                        }
                                        break;
                                    }
                                }
                            }
                        }
                    }

                    double total_weights = 0.0;
                    for (std::size_t i = 0; i < cloud_nodes_vector.size(); ++i) {
                        total_weights += N_container(i);
                    }
                    KRATOS_ERROR_IF(std::abs(total_weights - 1.0) > 1.0e-12) << "Total weights is non-unit in split elem. " << rElement.Id() << std::endl;

                    // Create a new condition with a geometry made up with the basis nodes
                    auto p_prop = rElement.pGetProperties();
                    auto p_cond = mpConditionPrototype->Create(++max_cond_id, cloud_nodes_vector, p_prop);
                    p_cond->Set(ACTIVE, true);
                    mpBoundarySubModelPart->AddCondition(p_cond);

                    // Store the SBM BC data in the condition database
                    p_cond->SetValue(ELEMENT_H, h);
                    const double n_norm = norm_2(pos_int_n[i_g]);
                    p_cond->SetValue(NORMAL, pos_int_n[i_g] / n_norm);
                    p_cond->SetValue(INTEGRATION_WEIGHT, pos_int_w[i_g]);
                    p_cond->SetValue(INTEGRATION_COORDINATES, i_g_coords);
                    p_cond->SetValue(SHAPE_FUNCTIONS_VECTOR, N_container);
                    p_cond->SetValue(SHAPE_FUNCTIONS_GRADIENT_MATRIX, DN_DX_container);
                }
            }
        }
    }

    void ShiftedBoundaryMeshlessInterfaceUtility::CalculateMeshlessBasedConformingExtensionBasis()
    {
        // Set the required interface flags
        SetInterfaceFlags();

        // Set the modified shape functions factory
        // Note that unique geometry in the mesh is assumed
        KRATOS_ERROR_IF_NOT(mpModelPart->NumberOfElements())
            << "There are no elements in background mesh model part '" << mpModelPart->FullName() << "'." << std::endl;
        const auto& r_begin_geom = mpModelPart->ElementsBegin()->GetGeometry();
        auto p_mod_sh_func_factory = GetStandardModifiedShapeFunctionsFactory(r_begin_geom);

        // Get the MLS shape functions function
        auto p_meshless_sh_func =
        mExtensionOperator == ExtensionOperator::MLS ? GetMLSShapeFunctionsFunction(r_begin_geom) : GetRBFShapeFunctionsFunction();

        // Get the element size calculation function
        // Note that unique geometry in the mesh is assumed
        auto p_element_size_func = GetElementSizeFunction(r_begin_geom);

        // Get max condition id
        std::size_t max_cond_id = block_for_each<MaxReduction<std::size_t>>(mpModelPart->Conditions(), [](const Condition& rCondition){return rCondition.Id();});

        // Loop the elements to create the negative nodes extension basis
        NodesCloudMapType ext_op_map;
        for (auto& rElement : mpModelPart->Elements()) {
            // Check if the element is split
            const auto p_geom = rElement.pGetGeometry();
            if (IsSplit(*p_geom, *mpLevelSetVariable)) {
                // Find the intersected element negative nodes
                for (auto& r_node : *p_geom) {
                    const std::size_t found = ext_op_map.count(&r_node);
                    if (r_node.IsNot(ACTIVE) && !found) {
                        // Get the current negative node neighbours cloud
                        Matrix cloud_nodes_coordinates;
                        PointerVector<NodeType> cloud_nodes;
                        SetNegativeNodeSupportCloud(r_node, cloud_nodes, cloud_nodes_coordinates);

                        // Calculate the extension basis in the current negative node
                        Vector N_container;
                        const array_1d<double,3> r_coords = r_node.Coordinates();
                        const double kernel_rad = CalculateKernelRadius(cloud_nodes_coordinates, r_coords);
                        p_meshless_sh_func(cloud_nodes_coordinates, r_coords, kernel_rad, N_container);

                        // Save the extension operator nodal data
                        std::size_t n_cl_nod = cloud_nodes.size();
                        CloudDataVectorType cloud_data_vector(n_cl_nod);
                        for (std::size_t i_cl_nod = 0; i_cl_nod < n_cl_nod; ++i_cl_nod) {
                            auto p_cl_node = cloud_nodes(i_cl_nod);
                            auto i_data = std::make_pair(p_cl_node, N_container[i_cl_nod]);
                            cloud_data_vector(i_cl_nod) = i_data;
                        }

                        auto ext_op_key_data = std::make_pair(&r_node, cloud_data_vector);
                        ext_op_map.insert(ext_op_key_data);
                    }
                }
            }
        }

        // Create the interface conditions
        //TODO: THIS CAN BE PARALLEL (WE JUST NEED TO MAKE CRITICAL THE CONDITION ID UPDATE)
        for (auto& rElement : mpModelPart->Elements()) {
            // Check if the element is split
            const auto p_geom = rElement.pGetGeometry();
            if (IsSplit(*p_geom, *mpLevelSetVariable)) {
                // Set up the distances vector
                const auto& r_geom = *p_geom;
                const std::size_t n_nodes = r_geom.PointsNumber();
                Vector nodal_distances(n_nodes);
                SetNodalDistancesVector(r_geom, *mpLevelSetVariable, nodal_distances);

                // Local in-plane orthonormal frame of the parent (background) element
                array_1d<double,3> elem_local_e1 = r_geom[1].Coordinates() - r_geom[0].Coordinates();
                elem_local_e1 /= norm_2(elem_local_e1);
                array_1d<double,3> elem_local_normal;
                MathUtils<double>::CrossProduct(
                    elem_local_normal,
                    array_1d<double,3>(r_geom[1].Coordinates() - r_geom[0].Coordinates()),
                    array_1d<double,3>(r_geom[2].Coordinates() - r_geom[0].Coordinates()));
                elem_local_normal /= norm_2(elem_local_normal);
                array_1d<double,3> elem_local_e2;
                MathUtils<double>::CrossProduct(elem_local_e2, elem_local_normal, elem_local_e1);

                // Set the modified shape functions pointer and calculate the positive interface data
                auto p_mod_sh_func = p_mod_sh_func_factory(p_geom, nodal_distances);
                Vector pos_int_w;
                Matrix pos_int_N;
                std::vector<array_1d<double,3>> pos_int_n;
                typename ModifiedShapeFunctions::ShapeFunctionsGradientsType pos_int_DN_DX;
                //TODO: Add a method without the interface gradients
                p_mod_sh_func->ComputeInterfacePositiveSideShapeFunctionsAndGradientsValues(pos_int_N, pos_int_DN_DX, pos_int_w, GeometryData::IntegrationMethod::GI_GAUSS_2);
                p_mod_sh_func->ComputePositiveSideInterfaceAreaNormals(pos_int_n, GeometryData::IntegrationMethod::GI_GAUSS_2);

                // Calculate parent element size for the SBM BC imposition
                const double h = CalculatePenaltyLength(rElement, p_element_size_func(*p_geom));

                // Surrogate edges for the flux of the Neumann term. If the cut element touches none, search next to the
                // cloud nodes of its inactive nodes
                std::vector<SurrogateEdgeType> surrogate_edges;
                for (const auto& r_node : r_geom) {
                    AddSurrogateEdges(r_node, surrogate_edges);
                }
                if (surrogate_edges.empty()) {
                    for (std::size_t i_node = 0; i_node < n_nodes; ++i_node) {
                        if (r_geom[i_node].Is(ACTIVE)) continue;
                        for (const auto& r_data : ext_op_map[r_geom(i_node)]) {
                            AddSurrogateEdges(*std::get<0>(r_data), surrogate_edges);
                        }
                    }
                }

                // Create an auxiliary set with all the cloud nodes that affect the current element
                NodesCloudSetType cloud_nodes_set;
                for (auto& r_node : r_geom) {
                    NodeType::Pointer p_node = &r_node;
                    if (r_node.Is(ACTIVE)) {
                        cloud_nodes_set.insert(p_node);
                    } else {
                        auto& r_ext_op_data = ext_op_map[p_node];
                        for (auto it_data = r_ext_op_data.begin(); it_data != r_ext_op_data.end(); ++it_data) {
                            auto& p_node = std::get<0>(*it_data);
                            cloud_nodes_set.insert(p_node);
                        }
                    }
                }
                for (const auto& r_edge : surrogate_edges) {
                    for (std::size_t i = 0; i < 3; ++i) {
                        cloud_nodes_set.insert(r_edge.first->pGetGeometry()->operator()(i));
                    }
                }

                // Save previous resuls in a pointer vector to be used in the creation of the condition
                // Note that the obtained cloud is sorted by id to properly get the extension operator data
                PointerVector<NodeType> cloud_nodes_vector;
                const std::size_t n_cloud_nodes = cloud_nodes_set.size();
                cloud_nodes_vector.resize(n_cloud_nodes);
                std::size_t aux_i = 0;
                for (auto it_set = cloud_nodes_set.begin(); it_set != cloud_nodes_set.end(); ++it_set) {
                    cloud_nodes_vector(aux_i++) = *it_set;
                }
                std::sort(cloud_nodes_vector.ptr_begin(), cloud_nodes_vector.ptr_end(), [](NodeType::Pointer& pNode1, NodeType::Pointer rNode2){return (pNode1->Id() < rNode2->Id());});

                // DSG shear operator of the cut element, expanded to the cloud nodes
                Matrix dsg_shear_expanded = ZeroMatrix(2, 6 * n_cloud_nodes);
                {
                    double uz[2][3], rx[2][3], ry[2][3];
                    CalculateDSGCoefficients(r_geom, elem_local_e1, elem_local_e2, uz, rx, ry);

                    auto add_contribution = [&](const std::size_t NodeId, const double Weight, const std::size_t iParent) {
                        const std::size_t i_cl = FindCloudIndex(cloud_nodes_vector, NodeId);
                        if (i_cl == n_cloud_nodes) return;
                        for (std::size_t k = 0; k < 3; ++k) {
                            for (std::size_t row = 0; row < 2; ++row) {
                                dsg_shear_expanded(row, i_cl*6 + k) += Weight * uz[row][iParent] * elem_local_normal[k];
                                dsg_shear_expanded(row, i_cl*6 + 3 + k) += Weight * (
                                    rx[row][iParent] * elem_local_e1[k] + ry[row][iParent] * elem_local_e2[k]);
                            }
                        }
                    };

                    for (std::size_t i_parent = 0; i_parent < 3; ++i_parent) {
                        NodeType::Pointer p_parent_node = r_geom(i_parent);
                        if (p_parent_node->Is(ACTIVE)) {
                            add_contribution(p_parent_node->Id(), 1.0, i_parent);
                        } else {
                            for (const auto& r_node_data : ext_op_map[p_parent_node]) {
                                add_contribution(std::get<0>(r_node_data)->Id(), std::get<1>(r_node_data), i_parent);
                            }
                        }
                    }
                }

                // Iterate the interface Gauss pts.
                DenseVector<double> i_g_N;
                DenseMatrix<double> i_g_DN_DX;
                array_1d<double,3> i_g_coords;
                const std::size_t n_int_pts = pos_int_w.size();

                for (std::size_t i_g = 0; i_g < n_int_pts; ++i_g) {
                    // Calculate Gauss pt. coordinates
                    i_g_N = row(pos_int_N, i_g);
                    i_g_DN_DX = pos_int_DN_DX[i_g];
                    noalias(i_g_coords) = ZeroVector(3);
                    for (std::size_t i_node = 0; i_node < n_nodes; ++i_node) {
                        noalias(i_g_coords) += i_g_N[i_node] * r_geom[i_node].Coordinates();
                    }

                    // Initialize the extension operator containers
                    const std::size_t n_cl_nodes = cloud_nodes_vector.size();
                    const std::size_t n_dim = r_geom.LocalSpaceDimension(); // TODO
                    Vector N_container = ZeroVector(n_cl_nodes);
                    Matrix DN_DX_container = ZeroMatrix(n_cl_nodes, n_dim);

                    // Loop the nodes that are involved in the current element
                    for (std::size_t i_node = 0; i_node < n_nodes; ++i_node) {
                        const auto& r_node = r_geom[i_node];
                        if (r_node.Is(ACTIVE)) {
                            // If it is ACTIVE (positive) side add the standard shape function contribution
                            // Note that we need to check for the ids to match in the geometry as nodes in the map are mixed
                            for (std::size_t i_cl = 0; i_cl < n_cl_nodes; ++i_cl) {
                                auto& p_cl_node = cloud_nodes_vector(i_cl);
                                if (r_node.Id() == p_cl_node->Id()) {
                                    N_container(i_cl) += i_g_N(i_node);
                                    for (std::size_t d = 0; d < n_dim; ++d) {
                                        DN_DX_container(i_cl,d) += i_g_DN_DX(i_node,d);
                                    }
                                    break;
                                }
                            }
                        } else {
                            // Get the weight as the corresponding nodal shape function value
                            const double i_node_N = i_g_N(i_node);
                            const auto i_node_grad_N = row(i_g_DN_DX, i_node);

                            // If it is not ACTIVE (negative side) search for the extension operator data
                            auto p_node = r_geom(i_node);
                            auto& ext_op_data = ext_op_map[p_node];

                            // Loop the current negative node to get its extrapolation operator data and apply the weight to make the basis conformant
                            // Note that we need to check for the ids to match in the geometry as nodes in the map are mixed
                            for (auto it_data = ext_op_data.begin(); it_data != ext_op_data.end(); ++it_data) {
                                auto& r_node_data = *it_data;
                                std::size_t data_node_id = (std::get<0>(r_node_data))->Id();
                                for (std::size_t i_cl = 0; i_cl < n_cl_nodes; ++i_cl) {
                                    auto& p_cl_node = cloud_nodes_vector(i_cl);
                                    if (p_cl_node->Id() == data_node_id) {
                                        const double i_cl_node_N = std::get<1>(r_node_data);
                                        N_container(i_cl) += i_node_N * i_cl_node_N;
                                        for (std::size_t d = 0; d < n_dim; ++d) {
                                            DN_DX_container(i_cl,d) += i_node_grad_N(d) * i_cl_node_N;
                                        }
                                        break;
                                    }
                                }
                            }
                        }
                    }

                    // Nitsche imposes the BC directly inside the boundary element
                    if (!mNitscheFlag) {
                        // Create a new condition with a geometry made up with the basis nodes
                        auto p_prop = rElement.pGetProperties();
                        auto p_cond = mpConditionPrototype->Create(++max_cond_id, cloud_nodes_vector, p_prop);
                        p_cond->Set(ACTIVE, true);
                        mpBoundarySubModelPart->AddCondition(p_cond);

                        // Store the SBM BC data in the condition database
                        p_cond->SetValue(ELEMENT_H, h);
                        const double n_norm = norm_2(pos_int_n[i_g]);
                        p_cond->SetValue(NORMAL, pos_int_n[i_g] / n_norm);
                        p_cond->SetValue(INTEGRATION_WEIGHT, pos_int_w[i_g]);
                        p_cond->SetValue(INTEGRATION_COORDINATES, i_g_coords);
                        p_cond->SetValue(SHAPE_FUNCTIONS_VECTOR, N_container);
                        p_cond->SetValue(SHAPE_FUNCTIONS_GRADIENT_MATRIX, DN_DX_container);
                        p_cond->SetValue(LOCAL_AXIS_1, elem_local_e1);
                        p_cond->SetValue(LOCAL_AXIS_2, elem_local_e2);
                        p_cond->SetValue(SBM_DSG_SHEAR_OPERATOR, dsg_shear_expanded);
                        p_cond->SetValue(NODAL_H, CalculateLongestEdge(r_geom)); // For the Stenberg factor of the shear
                        if (!surrogate_edges.empty()) {
                            p_cond->SetValue(SBM_OWN_FLUX_OPERATOR, CalculateOwnFluxOperator(
                                surrogate_edges, i_g_coords, cloud_nodes_vector, elem_local_e1, elem_local_e2, elem_local_normal));
                        }
                    }
                }
            }
        }

        if (mNitscheFlag) {
            for (auto& rElement : mpModelPart->Elements()) {
                rElement.Set(ACTIVE, true);
            }
        }
    }

    void ShiftedBoundaryMeshlessInterfaceUtility::CalculateMeshlessBasedNonConformingExtensionBasis()
    {
        // Set the required interface flags
        SetInterfaceFlags();

        // Set the modified shape functions factory
        // Note that unique geometry in the mesh is assumed
        KRATOS_ERROR_IF_NOT(mpModelPart->NumberOfElements())
            << "There are no elements in background mesh model part '" << mpModelPart->FullName() << "'." << std::endl;
        const auto& r_begin_geom = mpModelPart->ElementsBegin()->GetGeometry();
        auto p_mod_sh_func_factory = GetStandardModifiedShapeFunctionsFactory(r_begin_geom);

        // Get the MLS shape functions function
        auto p_mls_sh_func = GetMLSShapeFunctionsAndGradientsFunction(r_begin_geom);

        // Get the element size calculation function
        // Note that unique geometry in the mesh is assumed
        auto p_element_size_func = GetElementSizeFunction(r_begin_geom);

        // Get max condition id
        std::size_t max_cond_id = block_for_each<MaxReduction<std::size_t>>(mpModelPart->Conditions(), [](const Condition& rCondition){return rCondition.Id();});

        // Loop the elements to find the intersected ones
        for (auto& rElement : mpModelPart->Elements()) {
            // Check if the element is split
            const auto p_geom = rElement.pGetGeometry();

            // If the element is split, get the interface Gauss pt. data
            // If the element is negative, it is deactivated to not be assembled
            if (IsSplit(*p_geom, *mpLevelSetVariable)) {
                // Set the meshless cloud of point support for the MLS
                Matrix cloud_nodes_coordinates;
                PointerVector<NodeType> cloud_nodes;
                SetSplitElementSupportCloud(rElement, cloud_nodes, cloud_nodes_coordinates);

                // Set up the distances vector
                const auto& r_geom = *p_geom;
                const std::size_t n_nodes = r_geom.PointsNumber();
                Vector nodal_distances(n_nodes);
                SetNodalDistancesVector(r_geom, *mpLevelSetVariable, nodal_distances);

                // Set the modified shape functions pointer and calculate the positive interface data
                auto p_mod_sh_func = p_mod_sh_func_factory(p_geom, nodal_distances);
                Vector pos_int_w;
                Matrix pos_int_N;
                std::vector<array_1d<double,3>> pos_int_n;
                typename ModifiedShapeFunctions::ShapeFunctionsGradientsType pos_int_DN_DX;
                //TODO: Add a method without the interface gradients
                p_mod_sh_func->ComputeInterfacePositiveSideShapeFunctionsAndGradientsValues(pos_int_N, pos_int_DN_DX, pos_int_w, GeometryData::IntegrationMethod::GI_GAUSS_2);
                p_mod_sh_func->ComputePositiveSideInterfaceAreaNormals(pos_int_n, GeometryData::IntegrationMethod::GI_GAUSS_2);

                // Calculate parent element size for the SBM BC imposition
                const double h = CalculatePenaltyLength(rElement, p_element_size_func(*p_geom));

                // Iterate the interface Gauss pts.
                DenseVector<double> i_g_N;
                array_1d<double,3> i_g_coords;
                const std::size_t n_int_pts = pos_int_w.size();
                for (std::size_t i_g = 0; i_g < n_int_pts; ++i_g) {
                    // Calculate Gauss pt. coordinates
                    i_g_N = row(pos_int_N, i_g);
                    noalias(i_g_coords) = ZeroVector(3);
                    for (std::size_t i_node = 0; i_node < n_nodes; ++i_node) {
                        noalias(i_g_coords) += i_g_N[i_node] * r_geom[i_node].Coordinates();
                    }

                    // Create a new condition with a geometry made up with the basis nodes
                    auto p_prop = rElement.pGetProperties();
                    auto p_cond = mpConditionPrototype->Create(++max_cond_id, cloud_nodes, p_prop);
                    p_cond->Set(ACTIVE, true);
                    mpBoundarySubModelPart->AddCondition(p_cond);

                    // Store the SBM BC data in the condition database
                    p_cond->SetValue(ELEMENT_H, h);
                    const double n_norm = norm_2(pos_int_n[i_g]);
                    p_cond->SetValue(NORMAL, pos_int_n[i_g] / n_norm);
                    p_cond->SetValue(INTEGRATION_WEIGHT, pos_int_w[i_g]);
                    p_cond->SetValue(INTEGRATION_COORDINATES, i_g_coords);

                    // Calculate the MLS shape functions and gradients and save in the database
                    Vector N_container;
                    Matrix DN_DX_container;
                    const double mls_kernel_rad = CalculateKernelRadius(cloud_nodes_coordinates, i_g_coords);
                    p_mls_sh_func(cloud_nodes_coordinates, i_g_coords, mls_kernel_rad, N_container, DN_DX_container);
                    p_cond->SetValue(SHAPE_FUNCTIONS_VECTOR, N_container);
                    p_cond->SetValue(SHAPE_FUNCTIONS_GRADIENT_MATRIX, DN_DX_container);
                }
            }
        }
    }

    void ShiftedBoundaryMeshlessInterfaceUtility::SetInterfaceFlags()
    {
        // Initialize flags to false
        block_for_each(mpModelPart->Nodes(), [](NodeType& rNode){
            rNode.Set(ACTIVE, false); // Nodes that belong to the elements to be assembled
            rNode.Set(BOUNDARY, false); // Nodes that belong to the surrogate boundary
            rNode.Set(INTERFACE, false); // Nodes that belong to the cloud of points
        });
        block_for_each(mpModelPart->Elements(), [](Element& rElement){
            rElement.Set(ACTIVE, false); // Elements in the positive distance region (the ones to be assembled)
            rElement.Set(BOUNDARY, false); // Intersected elements
            rElement.Set(INTERFACE, false); // Positive distance elements owning the surrogate boundary nodes
        });

        // Find active regions
        for (auto& rElement : mpModelPart->Elements()) {
            auto& r_geom = rElement.GetGeometry();
            if (IsSplit(r_geom, *mpLevelSetVariable)) {
                // Mark the intersected elements as BOUNDARY
                // The intersected elements are also flagged as non ACTIVE to avoid assembling them
                // Note that the split elements BC is applied by means of the extension operators
                rElement.Set(ACTIVE, false);
                rElement.Set(BOUNDARY, true);
                // Mark the positive intersected nodes as BOUNDARY
                for (auto& rNode : r_geom) {
                    if (!(rNode.FastGetSolutionStepValue(*mpLevelSetVariable) < 0.0)) {
                        rNode.Set(BOUNDARY, true);
                    }
                }
            } else if (IsNegative(r_geom, *mpLevelSetVariable)) {
                // Mark the negative element as non ACTIVE to avoid assembling it
                rElement.Set(ACTIVE, false);
            } else {
                // Mark the positive element as ACTIVE to assemble it
                rElement.Set(ACTIVE, true);
                // Mark the active element nodes as ACTIVE
                for (auto& rNode : r_geom) {
                    rNode.Set(ACTIVE, true);
                }
            }
        }

        // Find the surrogate boundary elements
        // Note that we rely on the fact that the neighbours are sorted according to the faces
        for (auto& rElement : mpModelPart->Elements()) {
            if (rElement.Is(BOUNDARY)) {
                const auto& r_geom = rElement.GetGeometry();
                const std::size_t n_faces = 3; // TODO r_geom.FacesNumber();
                auto& r_neigh_elems = rElement.GetValue(NEIGHBOUR_ELEMENTS);
                for (std::size_t i_face = 0; i_face < n_faces; ++i_face) {
                    // The neighbour corresponding to the current face is ACTIVE means that the current face is surrogate boundary
                    // Flag the current neighbour owning the surrogate face as INTERFACE
                    // The nodes will be flagged if required (MLS basis) when creating the cloud
                    auto p_neigh_elem = r_neigh_elems(i_face).get();
                    if (p_neigh_elem != nullptr) {
                        if (p_neigh_elem->Is(ACTIVE)) {
                            p_neigh_elem->Set(INTERFACE, true);
                        }
                    }
                }
            }
        }

        for (auto& rElement : mpModelPart->Elements()) {
            std::size_t counter = 0;
            if (rElement.Is(BOUNDARY))
            {
                auto& r_geom = rElement.GetGeometry();
                for (auto& rNode : r_geom)
                {
                    if (rNode.Is(BOUNDARY))
                    {
                        counter++;
                    }
                }
                if (counter == 1)
                {
                    rElement.Set(MARKER, true);
                }
            }
        }
    }

    ShiftedBoundaryMeshlessInterfaceUtility::MLSShapeFunctionsAndGradientsFunctionType ShiftedBoundaryMeshlessInterfaceUtility::GetMLSShapeFunctionsAndGradientsFunction(const GeometryType& rGeometry) const
    {
        if (rGeometry.GetGeometryType() == GeometryData::KratosGeometryType::Kratos_Triangle3D3) {
            // Surface genuinely embedded in 3D (e.g. a curved shell): project the cloud onto its
            // own best-fit tangent plane before calling the 2D MLS machinery
            switch (mMLSExtensionOperatorOrder) {
                case 1:
                    return [&](const Matrix& rPoints, const array_1d<double,3>& rX, const double h, Vector& rN, Matrix& rDN_DX){
                        Matrix proj_points; array_1d<double,3> proj_x;
                        ProjectOntoTangentPlane(rPoints, rX, proj_points, proj_x);
                        MLSShapeFunctionsUtility::CalculateShapeFunctionsAndGradients<2,1>(proj_points, proj_x, h, rN, rDN_DX);};
                case 2:
                    return [&](const Matrix& rPoints, const array_1d<double,3>& rX, const double h, Vector& rN, Matrix& rDN_DX){
                        Matrix proj_points; array_1d<double,3> proj_x;
                        ProjectOntoTangentPlane(rPoints, rX, proj_points, proj_x);
                        MLSShapeFunctionsUtility::CalculateShapeFunctionsAndGradients<2,2>(proj_points, proj_x, h, rN, rDN_DX);};
                default:
                    KRATOS_ERROR << "Wrong MLS extension operator order. Only linear (1) and quadratic (2) are supported.";
            }
        }
        switch (mpModelPart->GetProcessInfo()[DOMAIN_SIZE]) {
            case 2:
                switch (mMLSExtensionOperatorOrder) {
                    case 1:
                        return [&](const Matrix& rPoints, const array_1d<double,3>& rX, const double h, Vector& rN, Matrix& rDN_DX){
                            MLSShapeFunctionsUtility::CalculateShapeFunctionsAndGradients<2,1>(rPoints, rX, h, rN, rDN_DX);};
                    case 2:
                        return [&](const Matrix& rPoints, const array_1d<double,3>& rX, const double h, Vector& rN, Matrix& rDN_DX){
                            MLSShapeFunctionsUtility::CalculateShapeFunctionsAndGradients<2,2>(rPoints, rX, h, rN, rDN_DX);};
                    default:
                        KRATOS_ERROR << "Wrong MLS extension operator order. Only linear (1) and quadratic (2) are supported.";
                }
            case 3:
                switch (mMLSExtensionOperatorOrder) {
                    case 1:
                        return [&](const Matrix& rPoints, const array_1d<double,3>& rX, const double h, Vector& rN, Matrix& rDN_DX){
                            MLSShapeFunctionsUtility::CalculateShapeFunctionsAndGradients<3,1>(rPoints, rX, h, rN, rDN_DX);};
                    case 2:
                        return [&](const Matrix& rPoints, const array_1d<double,3>& rX, const double h, Vector& rN, Matrix& rDN_DX){
                            MLSShapeFunctionsUtility::CalculateShapeFunctionsAndGradients<3,2>(rPoints, rX, h, rN, rDN_DX);};
                    default:
                        KRATOS_ERROR << "Wrong MLS extension operator order. Only linear (1) and quadratic (2) are supported.";
                }
            default:
                KRATOS_ERROR << "Wrong domain size. MLS shape functions utility cannot be set.";
        }
    }

    ShiftedBoundaryMeshlessInterfaceUtility::MeshlessShapeFunctionsFunctionType ShiftedBoundaryMeshlessInterfaceUtility::GetMLSShapeFunctionsFunction(const GeometryType& rGeometry) const
    {
        if (rGeometry.GetGeometryType() == GeometryData::KratosGeometryType::Kratos_Triangle3D3) {
            switch (mMLSExtensionOperatorOrder) {
                case 1:
                    return [&](const Matrix& rPoints, const array_1d<double,3>& rX, const double h, Vector& rN){
                        Matrix proj_points; array_1d<double,3> proj_x;
                        ProjectOntoTangentPlane(rPoints, rX, proj_points, proj_x);
                        MLSShapeFunctionsUtility::CalculateShapeFunctions<2,1>(proj_points, proj_x, h, rN);};
                case 2:
                    return [&](const Matrix& rPoints, const array_1d<double,3>& rX, const double h, Vector& rN){
                        Matrix proj_points; array_1d<double,3> proj_x;
                        ProjectOntoTangentPlane(rPoints, rX, proj_points, proj_x);
                        MLSShapeFunctionsUtility::CalculateShapeFunctions<2,2>(proj_points, proj_x, h, rN);};
                default:
                    KRATOS_ERROR << "Wrong MLS extension operator order. Only linear (1) and quadratic (2) are supported.";
            }
        }
        switch (mpModelPart->GetProcessInfo()[DOMAIN_SIZE]) {
            case 2:
                switch (mMLSExtensionOperatorOrder) {
                    case 1:
                        return [&](const Matrix& rPoints, const array_1d<double,3>& rX, const double h, Vector& rN){
                            MLSShapeFunctionsUtility::CalculateShapeFunctions<2,1>(rPoints, rX, h, rN);};
                    case 2:
                        return [&](const Matrix& rPoints, const array_1d<double,3>& rX, const double h, Vector& rN){
                            MLSShapeFunctionsUtility::CalculateShapeFunctions<2,2>(rPoints, rX, h, rN);};
                    default:
                        KRATOS_ERROR << "Wrong MLS extension operator order. Only linear (1) and quadratic (2) are supported.";
                }
            case 3:
                switch (mMLSExtensionOperatorOrder) {
                    case 1:
                        return [&](const Matrix& rPoints, const array_1d<double,3>& rX, const double h, Vector& rN){
                            MLSShapeFunctionsUtility::CalculateShapeFunctions<3,1>(rPoints, rX, h, rN);};
                    case 2:
                        return [&](const Matrix& rPoints, const array_1d<double,3>& rX, const double h, Vector& rN){
                            MLSShapeFunctionsUtility::CalculateShapeFunctions<3,2>(rPoints, rX, h, rN);};
                    default:
                        KRATOS_ERROR << "Wrong MLS extension operator order. Only linear (1) and quadratic (2) are supported.";
                }
            default:
                KRATOS_ERROR << "Wrong domain size. MLS shape functions utility cannot be set.";
        }
    }

    ShiftedBoundaryMeshlessInterfaceUtility::MeshlessShapeFunctionsFunctionType ShiftedBoundaryMeshlessInterfaceUtility::GetRBFShapeFunctionsFunction() const
    {
        return [&](const Matrix& rPoints, const array_1d<double,3>& rX, const double h, Vector& rN){
            RBFShapeFunctionsUtility::CalculateShapeFunctions(rPoints, rX, h, rN);
        };
    }

    ShiftedBoundaryMeshlessInterfaceUtility::ElementSizeFunctionType ShiftedBoundaryMeshlessInterfaceUtility::GetElementSizeFunction(const GeometryType& rGeometry)
    {
        switch (rGeometry.GetGeometryType()) {
            case GeometryData::KratosGeometryType::Kratos_Triangle2D3:
                return [](const GeometryType& rGeometry)->double{return ElementSizeCalculator<2,3>::AverageElementSize(rGeometry);};
            case GeometryData::KratosGeometryType::Kratos_Tetrahedra3D4:
                return [](const GeometryType& rGeometry)->double{return ElementSizeCalculator<3,4>::AverageElementSize(rGeometry);};
            case GeometryData::KratosGeometryType::Kratos_Triangle3D3:
                return [](const GeometryType& rGeometry)->double{
                    const array_1d<double,3> edge10 = rGeometry[1].Coordinates() - rGeometry[0].Coordinates();
                    const array_1d<double,3> edge20 = rGeometry[2].Coordinates() - rGeometry[0].Coordinates();
                    array_1d<double,3> cross_prod;
                    MathUtils<double>::CrossProduct(cross_prod, edge10, edge20);
                    return std::sqrt(0.5 * norm_2(cross_prod));};
            default:
                KRATOS_ERROR << "Asking for a non-implemented modified shape functions geometry.";
        }
    }

    void ShiftedBoundaryMeshlessInterfaceUtility::SetSplitElementSupportCloud(
        const Element& rSplitElement,
        PointerVector<NodeType>& rCloudNodes,
        Matrix& rCloudCoordinates)
    {
        // Find the positive side support cloud of nodes
        // Note that we use an unordered_set to ensure that these are unique
        const auto& r_geometry = rSplitElement.GetGeometry();
        const std::size_t n_nodes = r_geometry.PointsNumber();
        const std::size_t n_layers = mMLSExtensionOperatorOrder;
        NodesCloudSetType aux_set;
        std::vector<NodeType::Pointer> cur_layer_nodes;
        std::vector<NodeType::Pointer> prev_layer_nodes;
        for (std::size_t i_node = 0; i_node < n_nodes; ++i_node) {
            auto p_node = r_geometry(i_node);
            if (p_node->Is(BOUNDARY)) {
                // Add current positive node to map
                aux_set.insert(p_node);
                prev_layer_nodes.push_back(p_node);

                // Add positive neighbours to map
                // Note that we check the order of the MLS interpolation to add nodes from enough interior layers
                for (std::size_t i_layer = 0; i_layer < n_layers; ++i_layer) {
                    for (auto& p_node : prev_layer_nodes) {
                        auto& r_pos_node_neigh = p_node->GetValue(NEIGHBOUR_NODES);
                        const std::size_t n_neigh = r_pos_node_neigh.size();
                        for (std::size_t i_neigh = 0; i_neigh < n_neigh; ++i_neigh) {
                            auto& r_neigh = r_pos_node_neigh[i_neigh];
                            if (r_neigh.Is(ACTIVE)) {
                                NodeType::Pointer p_neigh = &r_neigh;
                                p_neigh->Set(INTERFACE, true);
                                aux_set.insert(p_neigh);
                                cur_layer_nodes.push_back(p_neigh);
                            }
                        }
                    }

                    prev_layer_nodes = cur_layer_nodes;
                    cur_layer_nodes.clear();
                }

                prev_layer_nodes.clear();
            }
        }

        // Check that the current nodes are enough to perform the MLS calculation
        // If not sufficient, add the nodal neighbours of the current nodes to the cloud of points
        const std::size_t n_cloud_nodes_temp = aux_set.size();
        KRATOS_ERROR_IF(n_cloud_nodes_temp == 0) << "Degenerated case with no neighbours. Check if the element " << rSplitElement.Id() << " is intersected and isolated." << std::endl;
        if (n_cloud_nodes_temp < GetRequiredNumberOfPoints()) {
            NodesCloudSetType aux_extra_set(aux_set);
            for (auto it_set = aux_set.begin(); it_set != aux_set.end(); ++it_set) {
                auto& r_it_set_neighs = (*it_set)->GetValue(NEIGHBOUR_NODES);
                const std::size_t n_neigh = r_it_set_neighs.size();
                for (std::size_t i_neigh = 0; i_neigh < n_neigh; ++i_neigh) {
                    auto& r_neigh = r_it_set_neighs[i_neigh];
                    if (r_neigh.Is(ACTIVE)) {
                        NodeType::Pointer p_neigh = &r_neigh;
                        aux_extra_set.insert(p_neigh);
                    }
                }
            }
            aux_set = aux_extra_set;
        }

        // Sort the obtained nodes by id
        const std::size_t n_cloud_nodes = aux_set.size();
        rCloudNodes.resize(n_cloud_nodes);
        std::size_t aux_i = 0;
        for (auto it_set = aux_set.begin(); it_set != aux_set.end(); ++it_set) {
            rCloudNodes(aux_i++) = *it_set;
        }
        std::sort(rCloudNodes.ptr_begin(), rCloudNodes.ptr_end(), [](NodeType::Pointer& pNode1, NodeType::Pointer rNode2){return (pNode1->Id() < rNode2->Id());});

        // Fill the coordinates matrix
        array_1d<double,3> aux_coord;
        rCloudCoordinates.resize(n_cloud_nodes, 3);
        for (std::size_t i_node = 0; i_node < n_cloud_nodes; ++i_node) {
            noalias(aux_coord) = rCloudNodes[i_node].Coordinates();
            rCloudCoordinates(i_node, 0) = aux_coord[0];
            rCloudCoordinates(i_node, 1) = aux_coord[1];
            rCloudCoordinates(i_node, 2) = aux_coord[2];
        }
    }

    void ShiftedBoundaryMeshlessInterfaceUtility::SetNegativeNodeSupportCloud(
        const NodeType& rNegativeNode,
        PointerVector<NodeType>& rCloudNodes,
        Matrix& rCloudCoordinates)
    {
        // Find the positive side support cloud of nodes
        // Note that we use an unordered_set to ensure that these are unique
        NodesCloudSetType aux_set;
        std::vector<NodeType::Pointer> cur_layer_nodes;
        std::vector<NodeType::Pointer> prev_layer_nodes;
        // Shells use one layer less than the other geometries, in order to keep the cloud local
        const bool is_shell = mpModelPart->ElementsBegin()->GetGeometry().GetGeometryType() == GeometryData::KratosGeometryType::Kratos_Triangle3D3;
        const std::size_t n_layers = is_shell ? mMLSExtensionOperatorOrder : mMLSExtensionOperatorOrder + 1;

        // Find the negative nodes neighbours that are in the surrogate boundary
        // This is to find the first layer of positive nodes neighbouring a negative one
        auto& no_const_node = const_cast<NodeType&>(rNegativeNode);
        auto& r_nod_neigh = no_const_node.GetValue(NEIGHBOUR_NODES);
        const std::size_t n_neigh = r_nod_neigh.size();
        for (std::size_t i_neigh = 0; i_neigh < n_neigh; ++i_neigh) {
            auto& r_neigh = r_nod_neigh[i_neigh];
            if (r_neigh.Is(BOUNDARY)) {
                NodeType::Pointer p_node = &r_neigh;
                aux_set.insert(p_node);
                prev_layer_nodes.push_back(p_node);
            }
        }

        // Add first layer neighbours to map
        // Note that we check the order of the MLS interpolation to add nodes from enough interior layers
        for (std::size_t i_layer = 0; i_layer < n_layers; ++i_layer) {
            for (auto& p_node : prev_layer_nodes) {
                auto& r_pos_node_neigh = p_node->GetValue(NEIGHBOUR_NODES);
                const std::size_t n_neigh = r_pos_node_neigh.size();
                for (std::size_t i_neigh = 0; i_neigh < n_neigh; ++i_neigh) {
                    auto& r_neigh = r_pos_node_neigh[i_neigh];
                    if (r_neigh.Is(ACTIVE)) {
                        NodeType::Pointer p_neigh = &r_neigh;
                        p_neigh->Set(INTERFACE, true);
                        aux_set.insert(p_neigh);
                        cur_layer_nodes.push_back(p_neigh);
                    }
                }
            }

            prev_layer_nodes = cur_layer_nodes;
            cur_layer_nodes.clear();
        }

        // Check that the current nodes are enough to perform the MLS calculation
        // If not sufficient, add the nodal neighbours of the current nodes to the cloud of points
        const std::size_t n_cloud_nodes_temp = aux_set.size();
        KRATOS_ERROR_IF(n_cloud_nodes_temp == 0) << "Degenerated case with no neighbours. Check if the node " << rNegativeNode.Id() << " belongs to an intersected and isolated element." << std::endl;
        if (n_cloud_nodes_temp < GetRequiredNumberOfPoints()) {
            NodesCloudSetType aux_extra_set(aux_set);
            for (auto it_set = aux_set.begin(); it_set != aux_set.end(); ++it_set) {
                auto& r_it_set_neighs = (*it_set)->GetValue(NEIGHBOUR_NODES);
                const std::size_t n_neigh = r_it_set_neighs.size();
                for (std::size_t i_neigh = 0; i_neigh < n_neigh; ++i_neigh) {
                    auto& r_neigh = r_it_set_neighs[i_neigh];
                    if (r_neigh.Is(ACTIVE)) {
                        NodeType::Pointer p_neigh = &r_neigh;
                        aux_extra_set.insert(p_neigh);
                    }
                }
            }
            aux_set = aux_extra_set;
        }

        // Sort the obtained nodes by id
        const std::size_t n_cloud_nodes = aux_set.size();
        rCloudNodes.resize(n_cloud_nodes);
        std::size_t aux_i = 0;
        for (auto it_set = aux_set.begin(); it_set != aux_set.end(); ++it_set) {
            rCloudNodes(aux_i++) = *it_set;
        }
        std::sort(rCloudNodes.ptr_begin(), rCloudNodes.ptr_end(), [](NodeType::Pointer& pNode1, NodeType::Pointer rNode2){return (pNode1->Id() < rNode2->Id());});

        // Fill the coordinates matrix
        rCloudCoordinates.resize(n_cloud_nodes, 3);
        IndexPartition<std::size_t>(n_cloud_nodes).for_each(array_1d<double,3>(), [&rCloudNodes, &rCloudCoordinates](std::size_t iNode, array_1d<double,3>& rAuxCoordTLS){
            noalias(rAuxCoordTLS) = rCloudNodes[iNode].Coordinates();
            rCloudCoordinates(iNode, 0) = rAuxCoordTLS[0];
            rCloudCoordinates(iNode, 1) = rAuxCoordTLS[1];
            rCloudCoordinates(iNode, 2) = rAuxCoordTLS[2];
        });
    }

    double ShiftedBoundaryMeshlessInterfaceUtility::CalculateKernelRadius(
        const Matrix& rCloudCoordinates,
        const array_1d<double,3>& rOrigin)
    {
        const std::size_t n_nodes = rCloudCoordinates.size1();
        const double squared_rad = IndexPartition<std::size_t>(n_nodes).for_each<MaxReduction<double>>([&](std::size_t I){
            return std::pow(rCloudCoordinates(I,0) - rOrigin(0),2) + std::pow(rCloudCoordinates(I,1) - rOrigin(1),2) + std::pow(rCloudCoordinates(I,2) - rOrigin(2),2);
        });
        return std::sqrt(squared_rad);
    }

    std::size_t ShiftedBoundaryMeshlessInterfaceUtility::GetRequiredNumberOfPoints()
    {
        const std::size_t n_dim = mpModelPart->GetProcessInfo()[DOMAIN_SIZE]; //TO DO
        switch (n_dim) {
            case 2:
                switch (mMLSExtensionOperatorOrder) {
                    case 1:
                        return 3;
                    case 2:
                        return 6;
                    default:
                        KRATOS_ERROR << "Wrong MLS extension operator order. Only linear (1) and quadratic (2) are supported.";
                }
            case 3:
                switch (mMLSExtensionOperatorOrder) {
                    case 1:
                        return 4;
                    case 2:
                        return 10;
                    default:
                        KRATOS_ERROR << "Wrong MLS extension operator order. Only linear (1) and quadratic (2) are supported.";
                }
            default:
                KRATOS_ERROR << "Wrong domain size.";
        }
    }

    std::unordered_map<std::size_t, std::map<std::size_t, Vector>> ShiftedBoundaryMeshlessInterfaceUtility::SetSurrogateBoundaryNodalGradientWeights()
    {
        std::unordered_map<std::size_t, std::map<std::size_t, Vector>> sur_bd_nodes_map;
        for (auto& r_bd_node : mpModelPart->Nodes()) {
            auto it_found = sur_bd_nodes_map.find(r_bd_node.Id());
            if (it_found == sur_bd_nodes_map.end() && r_bd_node.Is(BOUNDARY)) {

                // Set an auxilary map to calculate the current node nodal gradient contributions
                std::map<std::size_t, Vector> neigh_dn_dx_map;

                // Calculate the nodal gradient coefficients in the ACTIVE elements neighbouring current node
                double w_total = 0.0;

                auto& r_elem_neigh_vect = r_bd_node.GetValue(NEIGHBOUR_ELEMENTS);
                for (std::size_t i_neigh = 0; i_neigh < r_elem_neigh_vect.size(); ++i_neigh) {
                    auto p_elem_neigh = r_elem_neigh_vect(i_neigh).get();
                    if (p_elem_neigh != nullptr && p_elem_neigh->Is(ACTIVE)) {

                        // Calculate the current element weight
                        const auto& r_geom = p_elem_neigh->GetGeometry();
                        const std::size_t n_nodes = r_geom.PointsNumber();
                        const double w = r_geom.DomainSize() / n_nodes;
                        w_total += w;

                        // Calculate the current element nodal gradient
                        // Note that in here we assume that the gradient is constant within the element (simplex geometries)
                        ShapeFunctionsGradientsType grad_N;
                        r_geom.ShapeFunctionsIntegrationPointsGradients(grad_N, GeometryData::IntegrationMethod::GI_GAUSS_1);

                        // Save the current element nodal weights
                        for (std::size_t i_node = 0; i_node < n_nodes; ++i_node) {
                            std::size_t aux_id = r_geom[i_node].Id();
                            const Vector r_node_dn_dx = row(grad_N[0], i_node);
                            auto it_found = neigh_dn_dx_map.find(aux_id);
                            if (it_found != neigh_dn_dx_map.end()) {
                                auto& r_val = it_found->second;
                                r_val += w*r_node_dn_dx;
                            } else {
                                neigh_dn_dx_map.insert(std::make_pair(aux_id, w*r_node_dn_dx));
                            }
                        }

                    }
                }

                // Divide current coefficients by the total weight
                for (auto& neigh_data : neigh_dn_dx_map) {
                    auto& r_val = neigh_data.second;
                    r_val /= w_total;
                }

                // Update the surrogate nodes data
                sur_bd_nodes_map.insert(std::make_pair(r_bd_node.Id(), neigh_dn_dx_map));
            }
        }

        return sur_bd_nodes_map;
    }

} // namespace Kratos.
