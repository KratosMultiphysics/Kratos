//
//    |  /           |
//    ' /   __| _` | __|  _ \   __|
//    . \  |   (   | |   (   |\__ `
//   _|\_\_|  \__,_|\__|\___/ ____/
//                   Multi-Physics
//
//  License:         BSD License
//                   Kratos default license: kratos/license.txt
//
//  Main authors:    Vicente Mataix Ferrandiz
//

// System includes
#include <algorithm>
#include <cmath>
#include <limits>
#include <vector>

// External includes

// Project includes
#include "containers/model.h"
#include "utilities/geometrical_projection_utilities.h"
#include "utilities/exact_mortar_segmentation_utility.h"
#include "utilities/tessellation_utilities/delaunator_utilities.h"
// DEBUG
#include "includes/gid_io.h"
#include "input_output/vtk_output.h"

namespace Kratos {

namespace {

/**
 * @brief Builds a strictly right-handed orthonormal triad (rTangentXi, rTangentEta, rUnitNormal)
 *        so forward/backward MortarUtilities::RotatePoint calls are exact isometries even when
 *        rSlaveNormal is an averaged nodal normal or the slave quad is warped in 3D.
 */
inline bool BuildOrthonormalTangentBasis(
    const Geometry<Node>& rSlaveGeometry,
    const IndexType RefNodeIndex,
    const array_1d<double, 3>& rSlaveNormal,
    array_1d<double, 3>& rUnitNormal,
    array_1d<double, 3>& rTangentXi,
    array_1d<double, 3>& rTangentEta
    )
{
    const double normal_norm = norm_2(rSlaveNormal);
    if (normal_norm <= 1.0e-15) {
        return false;
    }
    noalias(rUnitNormal) = rSlaveNormal / normal_norm;

    // Candidate tangent along primary edge/diagonal
    noalias(rTangentXi) = rSlaveGeometry[RefNodeIndex].Coordinates() - rSlaveGeometry[0].Coordinates();
    // Gram-Schmidt orthogonalization against rUnitNormal
    rTangentXi -= inner_prod(rTangentXi, rUnitNormal) * rUnitNormal;
    double xi_norm = norm_2(rTangentXi);

    // Fallback if primary edge is collapsed or nearly parallel to rUnitNormal
    if (xi_norm <= 1.0e-14) {
        for (IndexType i = 1; i < rSlaveGeometry.size(); ++i) {
            noalias(rTangentXi) = rSlaveGeometry[i].Coordinates() - rSlaveGeometry[0].Coordinates();
            rTangentXi -= inner_prod(rTangentXi, rUnitNormal) * rUnitNormal;
            xi_norm = norm_2(rTangentXi);
            if (xi_norm > 1.0e-14) {
                break;
            }
        }
    }

    // Final algebraic fallback using coordinate axis least aligned with rUnitNormal
    if (xi_norm <= 1.0e-14) {
        array_1d<double, 3> axis = ZeroVector(3);
        if (std::abs(rUnitNormal[0]) <= std::abs(rUnitNormal[1]) && std::abs(rUnitNormal[0]) <= std::abs(rUnitNormal[2])) {
            axis[0] = 1.0;
        } else if (std::abs(rUnitNormal[1]) <= std::abs(rUnitNormal[2])) {
            axis[1] = 1.0;
        } else {
            axis[2] = 1.0;
        }
        noalias(rTangentXi) = axis - inner_prod(axis, rUnitNormal) * rUnitNormal;
        xi_norm = norm_2(rTangentXi);
        if (xi_norm <= 1.0e-15) {
            return false;
        }
    }

    rTangentXi /= xi_norm;
    MathUtils<double>::CrossProduct(rTangentEta, rUnitNormal, rTangentXi);
    const double eta_norm = norm_2(rTangentEta);
    if (eta_norm <= 1.0e-15) {
        return false;
    }
    rTangentEta /= eta_norm;
    return true;
}

/**
 * @brief Estimates a scale-invariant characteristic length of a 2D-rotated polygon/element
 *        so point deduplication and area checks work across micro- and macro-scale meshes.
 */
inline double EstimateCharacteristicLength2D(
    const Geometry<Point>& rSlaveGeometry,
    const Geometry<Point>& rMasterGeometry
    )
{
    double min_x = std::numeric_limits<double>::max();
    double min_y = std::numeric_limits<double>::max();
    double max_x = std::numeric_limits<double>::lowest();
    double max_y = std::numeric_limits<double>::lowest();

    for (IndexType i = 0; i < rSlaveGeometry.size(); ++i) {
        const auto& c = rSlaveGeometry[i].Coordinates();
        min_x = std::min(min_x, c[0]);
        max_x = std::max(max_x, c[0]);
        min_y = std::min(min_y, c[1]);
        max_y = std::max(max_y, c[1]);
    }
    for (IndexType i = 0; i < rMasterGeometry.size(); ++i) {
        const auto& c = rMasterGeometry[i].Coordinates();
        min_x = std::min(min_x, c[0]);
        max_x = std::max(max_x, c[0]);
        min_y = std::min(min_y, c[1]);
        max_y = std::max(max_y, c[1]);
    }

    const double dx = max_x - min_x;
    const double dy = max_y - min_y;
    return std::max(std::sqrt(dx * dx + dy * dy), 1.0e-12);
}

/**
 * @brief Scale-aware 2D distance check for point deduplication in the rotated tangent plane.
 */
inline bool ArePointsCoincident2D(
    const Point& rA,
    const Point& rB,
    const double TolSq
    )
{
    const double dx = rA.X() - rB.X();
    const double dy = rA.Y() - rB.Y();
    return (dx * dx + dy * dy) <= TolSq;
}

/**
 * @brief Encodes the edge-intersection belonging hash consistently with mortar_classes.h enums.
 * @note In mortar_classes.h, PointBelongsQuadrilateral3D4NTriangle3D3N (TNumNodes=4, TNumNodesMaster=3)
 *       places the 4-node slave edge in the 1000/10000 slots and the 3-node master edge in the 10/100 slots
 *       (e.g., IntersectionQuadrilateral3D4NTriangle3D3N2301 = 32107), whereas (3,3), (4,4), and (3,4)
 *       place slave in 10/100 and master in 1000/10000.
 */
template<SizeType TNumNodes, SizeType TNumNodesMaster>
inline constexpr std::size_t ComputeIntersectionHash(
    const IndexType SlaveEdge0,
    const IndexType SlaveEdge1,
    const IndexType MasterEdge0,
    const IndexType MasterEdge1
    )
{
    if constexpr (TNumNodes == 4 && TNumNodesMaster == 3) {
        return (TNumNodesMaster + TNumNodes)
             + 10 * MasterEdge0 + 100 * MasterEdge1
             + 1000 * SlaveEdge0 + 10000 * SlaveEdge1;
    } else {
        return (TNumNodesMaster + TNumNodes)
             + 10 * SlaveEdge0 + 100 * SlaveEdge1
             + 1000 * MasterEdge0 + 10000 * MasterEdge1;
    }
}

/**
 * @brief Unified 2D line-on-line exact mortar segmentation for both TBelong = false and TBelong = true.
 */
template<bool TBelong, class TConditionArrayListType>
inline bool GetExactIntegrationLine2D(
    const Geometry<Node>& rOriginalSlaveGeometry,
    const array_1d<double, 3>& rSlaveNormal,
    const Geometry<Node>& rOriginalMasterGeometry,
    const array_1d<double, 3>& rMasterNormal,
    const double DistanceThreshold,
    const double ZeroToleranceFactor,
    const double ZeroTol,
    TConditionArrayListType& rConditionsPointsSlave
    )
{
    rConditionsPointsSlave.clear();
    if (rOriginalSlaveGeometry.size() != 2 || rOriginalMasterGeometry.size() != 2) {
        return false;
    }

    const double tolerance = 1.0e3 * ZeroToleranceFactor * ZeroTol;

    double total_weight = 0.0;
    array_1d<double, 2> auxiliar_coordinates = ZeroVector(2);
    array_1d<bool, 2> endpoint_assigned;
    endpoint_assigned[0] = false;
    endpoint_assigned[1] = false;

    array_1d<PointBelongsLine2D2N, 2> auxiliar_belong;
    auxiliar_belong[0] = PointBelongsLine2D2N::IntersectionLine2D2N;
    auxiliar_belong[1] = PointBelongsLine2D2N::IntersectionLine2D2N;

    Point projected_gp_global;
    Geometry<Node>::CoordinatesArrayType projected_gp_local = ZeroVector(3);

    // 1. Project slave nodes onto master geometry
    for (IndexType i_slave = 0; i_slave < 2; ++i_slave) {
        const array_1d<double, 3>& r_normal = rOriginalSlaveGeometry[i_slave].FastGetSolutionStepValue(NORMAL);

        const double distance = GeometricalProjectionUtilities::FastProjectDirection(
            rOriginalMasterGeometry,
            rOriginalSlaveGeometry[i_slave],
            projected_gp_global,
            r_normal,
            rMasterNormal
        );

        if (distance > DistanceThreshold) {
            return false;
        }

        const bool is_inside = rOriginalMasterGeometry.IsInside(
            projected_gp_global.Coordinates(), projected_gp_local, tolerance);

        if (is_inside) {
            if (i_slave == 0) {
                auxiliar_coordinates[0] = -1.0;
                endpoint_assigned[0] = true;
                auxiliar_belong[0] = PointBelongsLine2D2N::SlaveLine2D2N0;
            } else {
                auxiliar_coordinates[1] = 1.0;
                endpoint_assigned[1] = true;
                auxiliar_belong[1] = PointBelongsLine2D2N::SlaveLine2D2N1;
            }
        }
    }

    // 2. Check if full slave segment is covered; otherwise project master nodes onto slave
    if (endpoint_assigned[0] && endpoint_assigned[1]) {
        total_weight = 2.0;
    } else {
        std::vector<double> auxiliar_xi;
        std::vector<PointBelongsLine2D2N> auxiliar_master_belong;
        auxiliar_xi.reserve(2);
        auxiliar_master_belong.reserve(2);

        for (IndexType i_master = 0; i_master < 2; ++i_master) {
            projected_gp_local[0] = (i_master == 0) ? -1.0 : 1.0;
            double delta_xi = (i_master == 0) ? 0.5 : -0.5;
            const bool is_inside = GeometricalProjectionUtilities::ProjectIterativeLine2D(
                rOriginalSlaveGeometry,
                rOriginalMasterGeometry[i_master].Coordinates(),
                projected_gp_local,
                rSlaveNormal,
                tolerance,
                delta_xi
            );

            if (is_inside) {
                const double clamped_xi = std::clamp(projected_gp_local[0], -1.0, 1.0);
                const auto master_tag = static_cast<PointBelongsLine2D2N>(2 + i_master);
                auxiliar_xi.push_back(clamped_xi);
                auxiliar_master_belong.push_back(master_tag);

                if (!endpoint_assigned[1] && projected_gp_local[0] > (1.0 - tolerance)) {
                    auxiliar_coordinates[1] = 1.0;
                    endpoint_assigned[1] = true;
                    auxiliar_belong[1] = master_tag;
                } else if (!endpoint_assigned[0] && projected_gp_local[0] < (-1.0 + tolerance)) {
                    auxiliar_coordinates[0] = -1.0;
                    endpoint_assigned[0] = true;
                    auxiliar_belong[0] = master_tag;
                }
            }
        }

        if (auxiliar_xi.size() == 1 && (endpoint_assigned[0] || endpoint_assigned[1])) {
            if (endpoint_assigned[0] && !endpoint_assigned[1]) {
                auxiliar_coordinates[1] = auxiliar_xi[0];
                auxiliar_belong[1] = auxiliar_master_belong[0];
            } else if (endpoint_assigned[1] && !endpoint_assigned[0]) {
                auxiliar_coordinates[0] = auxiliar_xi[0];
                auxiliar_belong[0] = auxiliar_master_belong[0];
            } else {
                // Both endpoints got snapped (e.g. one slave node + one master node at opposite ends)
                if (auxiliar_coordinates[0] > auxiliar_coordinates[1]) {
                    std::swap(auxiliar_coordinates[0], auxiliar_coordinates[1]);
                    std::swap(auxiliar_belong[0], auxiliar_belong[1]);
                }
            }
        } else if (auxiliar_xi.size() == 2) {
            const IndexType idx_min = (auxiliar_xi[0] <= auxiliar_xi[1]) ? 0 : 1;
            const IndexType idx_max = 1 - idx_min;

            if (endpoint_assigned[0] && !endpoint_assigned[1]) {
                auxiliar_coordinates[1] = auxiliar_xi[idx_max];
                auxiliar_belong[1] = auxiliar_master_belong[idx_max];
            } else if (endpoint_assigned[1] && !endpoint_assigned[0]) {
                auxiliar_coordinates[0] = auxiliar_xi[idx_min];
                auxiliar_belong[0] = auxiliar_master_belong[idx_min];
            } else if (!endpoint_assigned[0] && !endpoint_assigned[1]) {
                auxiliar_coordinates[0] = auxiliar_xi[idx_min];
                auxiliar_coordinates[1] = auxiliar_xi[idx_max];
                auxiliar_belong[0] = auxiliar_master_belong[idx_min];
                auxiliar_belong[1] = auxiliar_master_belong[idx_max];
            }
        } else {
            return false;
        }

        // Ensure monotonic ordering against tiny tolerance jitter near a coincident endpoint
        if (auxiliar_coordinates[0] > auxiliar_coordinates[1] &&
            (auxiliar_coordinates[0] - auxiliar_coordinates[1]) <= 2.0 * tolerance) {
            return false;
        }

        total_weight = auxiliar_coordinates[1] - auxiliar_coordinates[0];
    }

    KRATOS_ERROR_IF(total_weight < -2.0 * tolerance)
        << "Wrong order of the 2D mortar local coordinates: " << auxiliar_coordinates << std::endl;
    KRATOS_ERROR_IF(total_weight > 2.0 + 2.0 * tolerance)
        << "Impossible 2D mortar weight higher than 2: " << auxiliar_coordinates << std::endl;

    total_weight = std::clamp(total_weight, 0.0, 2.0);

    if (total_weight > ZeroTol) {
        rConditionsPointsSlave.resize(1);
        if constexpr (TBelong) {
            array_1d<PointBelong<2>, 2> list_points;
            list_points[0].Coordinates() = ZeroVector(3);
            list_points[0].Coordinates()[0] = std::clamp(auxiliar_coordinates[0], -1.0, 1.0);
            list_points[0].SetBelong(auxiliar_belong[0]);

            list_points[1].Coordinates() = ZeroVector(3);
            list_points[1].Coordinates()[0] = std::clamp(auxiliar_coordinates[1], -1.0, 1.0);
            list_points[1].SetBelong(auxiliar_belong[1]);
            rConditionsPointsSlave[0] = list_points;
        } else {
            array_1d<Point, 2> list_points;
            list_points[0].Coordinates() = ZeroVector(3);
            list_points[0].Coordinates()[0] = std::clamp(auxiliar_coordinates[0], -1.0, 1.0);

            list_points[1].Coordinates() = ZeroVector(3);
            list_points[1].Coordinates()[0] = std::clamp(auxiliar_coordinates[1], -1.0, 1.0);
            rConditionsPointsSlave[0] = list_points;
        }
        return true;
    }

    rConditionsPointsSlave.clear();
    return false;
}

} // unnamed namespace

/***********************************************************************************/
/***********************************************************************************/

template <>
bool ExactMortarIntegrationUtility<2, 2, false>::GetExactIntegration(
    const GeometryType& rOriginalSlaveGeometry,
    const array_1d<double, 3>& rSlaveNormal,
    const GeometryType& rOriginalMasterGeometry,
    const array_1d<double, 3>& rMasterNormal,
    ConditionArrayListType& rConditionsPointsSlave
    )
{
    return GetExactIntegrationLine2D<false>(
        rOriginalSlaveGeometry, rSlaveNormal,
        rOriginalMasterGeometry, rMasterNormal,
        mDistanceThreshold, mZeroToleranceFactor, ZeroTolerance,
        rConditionsPointsSlave
    );
}

/***********************************************************************************/
/***********************************************************************************/

template <>
bool ExactMortarIntegrationUtility<3, 3, false>::GetExactIntegration(
    const GeometryType& rOriginalSlaveGeometry,
    const array_1d<double, 3>& rSlaveNormal,
    const GeometryType& rOriginalMasterGeometry,
    const array_1d<double, 3>& rMasterNormal,
    ConditionArrayListType& rConditionsPointsSlave
    )
{
    rConditionsPointsSlave.clear();
    if (rOriginalSlaveGeometry.size() != 3 || rOriginalMasterGeometry.size() != 3) {
        return false;
    }

    const Point slave_center = rOriginalSlaveGeometry.Center();

    array_1d<double, 3> unit_normal, slave_tangent_xi, slave_tangent_eta;
    if (!BuildOrthonormalTangentBasis(rOriginalSlaveGeometry, 1, rSlaveNormal, unit_normal, slave_tangent_xi, slave_tangent_eta)) {
        return false;
    }

    PointerVector<Point> points_array_slave(3);
    PointerVector<Point> points_array_master(3);

    Point aux_point;
    double distance = 0.0;

    for (IndexType i_node = 0; i_node < 3; ++i_node) {
        aux_point = GeometricalProjectionUtilities::FastProject(slave_center, rOriginalSlaveGeometry[i_node], unit_normal, distance);
        MortarUtilities::RotatePoint(aux_point, slave_center, slave_tangent_xi, slave_tangent_eta, false);
        points_array_slave(i_node) = Kratos::make_shared<Point>(aux_point);

        aux_point = GeometricalProjectionUtilities::FastProject(slave_center, rOriginalMasterGeometry[i_node], unit_normal, distance);
        if (distance > mDistanceThreshold) {
            return false;
        }
        MortarUtilities::RotatePoint(aux_point, slave_center, slave_tangent_xi, slave_tangent_eta, false);
        points_array_master(i_node) = Kratos::make_shared<Point>(aux_point);
    }

    Triangle3D3<Point> slave_geometry(points_array_slave);
    Triangle3D3<Point> master_geometry(points_array_master);

    array_1d<bool, 3> all_inside;
    CheckInside(all_inside, slave_geometry, master_geometry, mZeroToleranceFactor * ZeroTolerance);

    PointListType point_list;

    if (CheckAllInside(all_inside)) {
        rConditionsPointsSlave.resize(1);
        Point point;
        for (IndexType i_node = 0; i_node < 3; ++i_node) {
            aux_point = GeometricalProjectionUtilities::FastProject(slave_center, rOriginalMasterGeometry[i_node], unit_normal, distance);
            rOriginalSlaveGeometry.PointLocalCoordinates(point, aux_point);
            rConditionsPointsSlave[0][i_node] = point;
        }
        return true;
    } else {
        PushBackPoints(point_list, all_inside, master_geometry);
        CheckInside(all_inside, master_geometry, slave_geometry, mZeroToleranceFactor * ZeroTolerance);
        PushBackPoints(point_list, all_inside, slave_geometry);

        return TriangleIntersections<GeometryType>(
            rConditionsPointsSlave, point_list, rOriginalSlaveGeometry,
            slave_geometry, master_geometry, slave_tangent_xi, slave_tangent_eta, slave_center);
    }
}

/***********************************************************************************/
/***********************************************************************************/

template <>
bool ExactMortarIntegrationUtility<3, 4, false>::GetExactIntegration(
    const GeometryType& rOriginalSlaveGeometry,
    const array_1d<double, 3>& rSlaveNormal,
    const GeometryType& rOriginalMasterGeometry,
    const array_1d<double, 3>& rMasterNormal,
    ConditionArrayListType& rConditionsPointsSlave
    )
{
    rConditionsPointsSlave.clear();
    if (rOriginalSlaveGeometry.size() != 4 || rOriginalMasterGeometry.size() != 4) {
        return false;
    }

    const Point slave_center = rOriginalSlaveGeometry.Center();

    array_1d<double, 3> unit_normal, slave_tangent_xi, slave_tangent_eta;
    if (!BuildOrthonormalTangentBasis(rOriginalSlaveGeometry, 2, rSlaveNormal, unit_normal, slave_tangent_xi, slave_tangent_eta)) {
        return false;
    }

    PointerVector<Point> points_array_slave(4);
    PointerVector<Point> points_array_slave_not_rotated(4);
    PointerVector<Point> points_array_master(4);

    Point aux_point;
    double distance_slave = 0.0;
    double distance_master = 0.0;

    for (IndexType i_node = 0; i_node < 4; ++i_node) {
        aux_point = GeometricalProjectionUtilities::FastProject(slave_center, rOriginalSlaveGeometry[i_node], unit_normal, distance_slave);
        points_array_slave_not_rotated(i_node) = Kratos::make_shared<Point>(aux_point);
        MortarUtilities::RotatePoint(aux_point, slave_center, slave_tangent_xi, slave_tangent_eta, false);
        points_array_slave(i_node) = Kratos::make_shared<Point>(aux_point);

        aux_point = GeometricalProjectionUtilities::FastProject(slave_center, rOriginalMasterGeometry[i_node], unit_normal, distance_master);
        if (distance_master > mDistanceThreshold) {
            return false;
        }
        MortarUtilities::RotatePoint(aux_point, slave_center, slave_tangent_xi, slave_tangent_eta, false);
        points_array_master(i_node) = Kratos::make_shared<Point>(aux_point);
    }

    Quadrilateral3D4<Point> slave_geometry(points_array_slave);
    Quadrilateral3D4<Point> slave_geometry_not_rotated(points_array_slave_not_rotated);
    Quadrilateral3D4<Point> master_geometry(points_array_master);

    array_1d<bool, 4> all_inside;
    CheckInside(all_inside, slave_geometry, master_geometry, mZeroToleranceFactor * ZeroTolerance);

    PointListType point_list;

    if (CheckAllInside(all_inside)) {
        PushBackPoints(point_list, all_inside, master_geometry);
        return TriangleIntersections<GeometryPointType>(
            rConditionsPointsSlave, point_list, slave_geometry_not_rotated,
            slave_geometry, master_geometry, slave_tangent_xi, slave_tangent_eta, slave_center, true);
    } else {
        PushBackPoints(point_list, all_inside, master_geometry);
        CheckInside(all_inside, master_geometry, slave_geometry, mZeroToleranceFactor * ZeroTolerance);
        PushBackPoints(point_list, all_inside, slave_geometry);

        return TriangleIntersections<GeometryPointType>(
            rConditionsPointsSlave, point_list, slave_geometry_not_rotated,
            slave_geometry, master_geometry, slave_tangent_xi, slave_tangent_eta, slave_center);
    }
}

/***********************************************************************************/
/***********************************************************************************/

template <>
bool ExactMortarIntegrationUtility<3, 3, false, 4>::GetExactIntegration(
    const GeometryType& rOriginalSlaveGeometry,
    const array_1d<double, 3>& rSlaveNormal,
    const GeometryType& rOriginalMasterGeometry,
    const array_1d<double, 3>& rMasterNormal,
    ConditionArrayListType& rConditionsPointsSlave
    )
{
    rConditionsPointsSlave.clear();
    if (rOriginalSlaveGeometry.size() != 3 || rOriginalMasterGeometry.size() != 4) {
        return false;
    }

    const Point slave_center = rOriginalSlaveGeometry.Center();

    array_1d<double, 3> unit_normal, slave_tangent_xi, slave_tangent_eta;
    if (!BuildOrthonormalTangentBasis(rOriginalSlaveGeometry, 1, rSlaveNormal, unit_normal, slave_tangent_xi, slave_tangent_eta)) {
        return false;
    }

    PointerVector<Point> points_array_slave(3);
    PointerVector<Point> points_array_master(4);

    Point aux_point;
    double distance = 0.0;

    for (IndexType i_node = 0; i_node < 3; ++i_node) {
        aux_point = GeometricalProjectionUtilities::FastProject(slave_center, rOriginalSlaveGeometry[i_node], unit_normal, distance);
        MortarUtilities::RotatePoint(aux_point, slave_center, slave_tangent_xi, slave_tangent_eta, false);
        points_array_slave(i_node) = Kratos::make_shared<Point>(aux_point);
    }

    for (IndexType i_node = 0; i_node < 4; ++i_node) {
        aux_point = GeometricalProjectionUtilities::FastProject(slave_center, rOriginalMasterGeometry[i_node], unit_normal, distance);
        if (distance > mDistanceThreshold) {
            return false;
        }
        MortarUtilities::RotatePoint(aux_point, slave_center, slave_tangent_xi, slave_tangent_eta, false);
        points_array_master(i_node) = Kratos::make_shared<Point>(aux_point);
    }

    Triangle3D3<Point> slave_geometry(points_array_slave);
    Quadrilateral3D4<Point> master_geometry(points_array_master);

    array_1d<bool, 4> all_inside_master;
    CheckInside<4>(all_inside_master, slave_geometry, master_geometry, mZeroToleranceFactor * ZeroTolerance);

    PointListType point_list;

    // All 4 master quad nodes lie inside the slave triangle -> split quad into non-overlapping (0,1,2) + (0,2,3)
    if (CheckAllInside<4>(all_inside_master)) {
        rConditionsPointsSlave.resize(2);

        array_1d<Point, 4> master_local_on_slave;
        for (IndexType i_node = 0; i_node < 4; ++i_node) {
            aux_point = GeometricalProjectionUtilities::FastProject(slave_center, rOriginalMasterGeometry[i_node], unit_normal, distance);
            rOriginalSlaveGeometry.PointLocalCoordinates(master_local_on_slave[i_node], aux_point);
        }

        // Triangle 0: (0, 1, 2)
        rConditionsPointsSlave[0][0] = master_local_on_slave[0];
        rConditionsPointsSlave[0][1] = master_local_on_slave[1];
        rConditionsPointsSlave[0][2] = master_local_on_slave[2];

        // Triangle 1: (0, 2, 3)
        rConditionsPointsSlave[1][0] = master_local_on_slave[0];
        rConditionsPointsSlave[1][1] = master_local_on_slave[2];
        rConditionsPointsSlave[1][2] = master_local_on_slave[3];

        return true;
    } else {
        PushBackPoints<4>(point_list, all_inside_master, master_geometry);

        array_1d<bool, 3> all_inside_slave;
        CheckInside<3>(all_inside_slave, master_geometry, slave_geometry, mZeroToleranceFactor * ZeroTolerance);
        PushBackPoints<3>(point_list, all_inside_slave, slave_geometry);

        return TriangleIntersections<GeometryType>(
            rConditionsPointsSlave, point_list, rOriginalSlaveGeometry,
            slave_geometry, master_geometry, slave_tangent_xi, slave_tangent_eta, slave_center);
    }
}

/***********************************************************************************/
/***********************************************************************************/

template <>
bool ExactMortarIntegrationUtility<3, 4, false, 3>::GetExactIntegration(
    const GeometryType& rOriginalSlaveGeometry,
    const array_1d<double, 3>& rSlaveNormal,
    const GeometryType& rOriginalMasterGeometry,
    const array_1d<double, 3>& rMasterNormal,
    ConditionArrayListType& rConditionsPointsSlave
    )
{
    rConditionsPointsSlave.clear();
    if (rOriginalSlaveGeometry.size() != 4 || rOriginalMasterGeometry.size() != 3) {
        return false;
    }

    const Point slave_center = rOriginalSlaveGeometry.Center();

    array_1d<double, 3> unit_normal, slave_tangent_xi, slave_tangent_eta;
    if (!BuildOrthonormalTangentBasis(rOriginalSlaveGeometry, 2, rSlaveNormal, unit_normal, slave_tangent_xi, slave_tangent_eta)) {
        return false;
    }

    Point aux_point;
    double distance_slave = 0.0;
    double distance_master = 0.0;

    PointerVector<Point> points_array_slave(4);
    PointerVector<Point> points_array_slave_not_rotated(4);
    PointerVector<Point> points_array_master(3);

    for (IndexType i_node = 0; i_node < 4; ++i_node) {
        aux_point = GeometricalProjectionUtilities::FastProject(slave_center, rOriginalSlaveGeometry[i_node], unit_normal, distance_slave);
        points_array_slave_not_rotated(i_node) = Kratos::make_shared<Point>(aux_point);
        MortarUtilities::RotatePoint(aux_point, slave_center, slave_tangent_xi, slave_tangent_eta, false);
        points_array_slave(i_node) = Kratos::make_shared<Point>(aux_point);
    }

    for (IndexType i_node = 0; i_node < 3; ++i_node) {
        aux_point = GeometricalProjectionUtilities::FastProject(slave_center, rOriginalMasterGeometry[i_node], unit_normal, distance_master);
        if (distance_master > mDistanceThreshold) {
            return false;
        }
        MortarUtilities::RotatePoint(aux_point, slave_center, slave_tangent_xi, slave_tangent_eta, false);
        points_array_master(i_node) = Kratos::make_shared<Point>(aux_point);
    }

    Quadrilateral3D4<Point> slave_geometry(points_array_slave);
    Quadrilateral3D4<Point> slave_geometry_not_rotated(points_array_slave_not_rotated);
    Triangle3D3<Point> master_geometry(points_array_master);

    array_1d<bool, 3> all_inside_master;
    CheckInside<3>(all_inside_master, slave_geometry, master_geometry, mZeroToleranceFactor * ZeroTolerance);

    PointListType point_list;

    if (CheckAllInside<3>(all_inside_master)) {
        rConditionsPointsSlave.resize(1);
        Point point;
        for (IndexType i_node = 0; i_node < 3; ++i_node) {
            aux_point = GeometricalProjectionUtilities::FastProject(slave_center, rOriginalMasterGeometry[i_node], unit_normal, distance_master);
            slave_geometry_not_rotated.PointLocalCoordinates(point, aux_point);
            rConditionsPointsSlave[0][i_node] = point;
        }
        return true;
    } else {
        PushBackPoints<3>(point_list, all_inside_master, master_geometry);

        array_1d<bool, 4> all_inside_slave;
        CheckInside<4>(all_inside_slave, master_geometry, slave_geometry, mZeroToleranceFactor * ZeroTolerance);
        PushBackPoints<4>(point_list, all_inside_slave, slave_geometry);

        return TriangleIntersections<GeometryPointType>(
            rConditionsPointsSlave, point_list, slave_geometry_not_rotated,
            slave_geometry, master_geometry, slave_tangent_xi, slave_tangent_eta, slave_center);
    }
}

/***********************************************************************************/
/***********************************************************************************/

template <>
bool ExactMortarIntegrationUtility<2, 2, true>::GetExactIntegration(
    const GeometryType& rOriginalSlaveGeometry,
    const array_1d<double, 3>& rSlaveNormal,
    const GeometryType& rOriginalMasterGeometry,
    const array_1d<double, 3>& rMasterNormal,
    ConditionArrayListType& rConditionsPointsSlave
    )
{
    return GetExactIntegrationLine2D<true>(
        rOriginalSlaveGeometry, rSlaveNormal,
        rOriginalMasterGeometry, rMasterNormal,
        mDistanceThreshold, mZeroToleranceFactor, ZeroTolerance,
        rConditionsPointsSlave
    );
}

/***********************************************************************************/
/***********************************************************************************/

template <>
bool ExactMortarIntegrationUtility<3, 3, true>::GetExactIntegration(
    const GeometryType& rOriginalSlaveGeometry,
    const array_1d<double, 3>& rSlaveNormal,
    const GeometryType& rOriginalMasterGeometry,
    const array_1d<double, 3>& rMasterNormal,
    ConditionArrayListType& rConditionsPointsSlave
    )
{
    rConditionsPointsSlave.clear();
    if (rOriginalSlaveGeometry.size() != 3 || rOriginalMasterGeometry.size() != 3) {
        return false;
    }

    const Point slave_center = rOriginalSlaveGeometry.Center();

    array_1d<double, 3> unit_normal, slave_tangent_xi, slave_tangent_eta;
    if (!BuildOrthonormalTangentBasis(rOriginalSlaveGeometry, 1, rSlaveNormal, unit_normal, slave_tangent_xi, slave_tangent_eta)) {
        return false;
    }

    PointerVector<Point> points_array_slave(3);
    PointerVector<Point> points_array_master(3);

    Point aux_point;
    double distance = 0.0;

    for (IndexType i_node = 0; i_node < 3; ++i_node) {
        aux_point = GeometricalProjectionUtilities::FastProject(slave_center, rOriginalSlaveGeometry[i_node], unit_normal, distance);
        MortarUtilities::RotatePoint(aux_point, slave_center, slave_tangent_xi, slave_tangent_eta, false);
        points_array_slave(i_node) = Kratos::make_shared<Point>(aux_point);

        aux_point = GeometricalProjectionUtilities::FastProject(slave_center, rOriginalMasterGeometry[i_node], unit_normal, distance);
        if (distance > mDistanceThreshold) {
            return false;
        }
        MortarUtilities::RotatePoint(aux_point, slave_center, slave_tangent_xi, slave_tangent_eta, false);
        points_array_master(i_node) = Kratos::make_shared<Point>(aux_point);
    }

    Triangle3D3<Point> slave_geometry(points_array_slave);
    Triangle3D3<Point> master_geometry(points_array_master);

    array_1d<bool, 3> all_inside;
    CheckInside(all_inside, slave_geometry, master_geometry, mZeroToleranceFactor * ZeroTolerance);

    PointListType point_list;

    if (CheckAllInside(all_inside)) {
        rConditionsPointsSlave.resize(1);
        Point point;
        for (IndexType i_node = 0; i_node < 3; ++i_node) {
            aux_point = GeometricalProjectionUtilities::FastProject(slave_center, rOriginalMasterGeometry[i_node], unit_normal, distance);
            rOriginalSlaveGeometry.PointLocalCoordinates(point, aux_point);
            rConditionsPointsSlave[0][i_node] = PointBelong<3>(
                point.Coordinates(), static_cast<PointBelongsTriangle3D3N>(i_node + 3));
        }
        return true;
    } else {
        PushBackPoints(point_list, all_inside, master_geometry, PointBelongs::Master);
        CheckInside(all_inside, master_geometry, slave_geometry, mZeroToleranceFactor * ZeroTolerance);
        PushBackPoints(point_list, all_inside, slave_geometry, PointBelongs::Slave);

        return TriangleIntersections<GeometryType>(
            rConditionsPointsSlave, point_list, rOriginalSlaveGeometry,
            slave_geometry, master_geometry, slave_tangent_xi, slave_tangent_eta, slave_center);
    }
}

/***********************************************************************************/
/***********************************************************************************/

template <>
bool ExactMortarIntegrationUtility<3, 4, true>::GetExactIntegration(
    const GeometryType& rOriginalSlaveGeometry,
    const array_1d<double, 3>& rSlaveNormal,
    const GeometryType& rOriginalMasterGeometry,
    const array_1d<double, 3>& rMasterNormal,
    ConditionArrayListType& rConditionsPointsSlave
    )
{
    rConditionsPointsSlave.clear();
    if (rOriginalSlaveGeometry.size() != 4 || rOriginalMasterGeometry.size() != 4) {
        return false;
    }

    const Point slave_center = rOriginalSlaveGeometry.Center();

    array_1d<double, 3> unit_normal, slave_tangent_xi, slave_tangent_eta;
    if (!BuildOrthonormalTangentBasis(rOriginalSlaveGeometry, 2, rSlaveNormal, unit_normal, slave_tangent_xi, slave_tangent_eta)) {
        return false;
    }

    PointerVector<Point> points_array_slave(4);
    PointerVector<Point> points_array_slave_not_rotated(4);
    PointerVector<Point> points_array_master(4);

    Point aux_point;
    double distance_slave = 0.0;
    double distance_master = 0.0;

    for (IndexType i_node = 0; i_node < 4; ++i_node) {
        aux_point = GeometricalProjectionUtilities::FastProject(slave_center, rOriginalSlaveGeometry[i_node], unit_normal, distance_slave);
        points_array_slave_not_rotated(i_node) = Kratos::make_shared<Point>(aux_point);
        MortarUtilities::RotatePoint(aux_point, slave_center, slave_tangent_xi, slave_tangent_eta, false);
        points_array_slave(i_node) = Kratos::make_shared<Point>(aux_point);

        aux_point = GeometricalProjectionUtilities::FastProject(slave_center, rOriginalMasterGeometry[i_node], unit_normal, distance_master);
        if (distance_master > mDistanceThreshold) {
            return false;
        }
        MortarUtilities::RotatePoint(aux_point, slave_center, slave_tangent_xi, slave_tangent_eta, false);
        points_array_master(i_node) = Kratos::make_shared<Point>(aux_point);
    }

    Quadrilateral3D4<Point> slave_geometry(points_array_slave);
    Quadrilateral3D4<Point> slave_geometry_not_rotated(points_array_slave_not_rotated);
    Quadrilateral3D4<Point> master_geometry(points_array_master);

    array_1d<bool, 4> all_inside;
    CheckInside(all_inside, slave_geometry, master_geometry, mZeroToleranceFactor * ZeroTolerance);

    PointListType point_list;

    if (CheckAllInside(all_inside)) {
        PushBackPoints(point_list, all_inside, master_geometry, PointBelongs::Master);
        return TriangleIntersections<GeometryPointType>(
            rConditionsPointsSlave, point_list, slave_geometry_not_rotated,
            slave_geometry, master_geometry, slave_tangent_xi, slave_tangent_eta, slave_center, true);
    } else {
        PushBackPoints(point_list, all_inside, master_geometry, PointBelongs::Master);
        CheckInside(all_inside, master_geometry, slave_geometry, mZeroToleranceFactor * ZeroTolerance);
        PushBackPoints(point_list, all_inside, slave_geometry, PointBelongs::Slave);

        return TriangleIntersections<GeometryPointType>(
            rConditionsPointsSlave, point_list, slave_geometry_not_rotated,
            slave_geometry, master_geometry, slave_tangent_xi, slave_tangent_eta, slave_center);
    }
}

/***********************************************************************************/
/***********************************************************************************/

template <>
bool ExactMortarIntegrationUtility<3, 3, true, 4>::GetExactIntegration(
    const GeometryType& rOriginalSlaveGeometry,
    const array_1d<double, 3>& rSlaveNormal,
    const GeometryType& rOriginalMasterGeometry,
    const array_1d<double, 3>& rMasterNormal,
    ConditionArrayListType& rConditionsPointsSlave
    )
{
    rConditionsPointsSlave.clear();
    if (rOriginalSlaveGeometry.size() != 3 || rOriginalMasterGeometry.size() != 4) {
        return false;
    }

    const Point slave_center = rOriginalSlaveGeometry.Center();

    array_1d<double, 3> unit_normal, slave_tangent_xi, slave_tangent_eta;
    if (!BuildOrthonormalTangentBasis(rOriginalSlaveGeometry, 1, rSlaveNormal, unit_normal, slave_tangent_xi, slave_tangent_eta)) {
        return false;
    }

    PointerVector<Point> points_array_slave(3);
    PointerVector<Point> points_array_master(4);

    Point aux_point;
    double distance = 0.0;

    for (IndexType i_node = 0; i_node < 3; ++i_node) {
        aux_point = GeometricalProjectionUtilities::FastProject(slave_center, rOriginalSlaveGeometry[i_node], unit_normal, distance);
        MortarUtilities::RotatePoint(aux_point, slave_center, slave_tangent_xi, slave_tangent_eta, false);
        points_array_slave(i_node) = Kratos::make_shared<Point>(aux_point);
    }

    for (IndexType i_node = 0; i_node < 4; ++i_node) {
        aux_point = GeometricalProjectionUtilities::FastProject(slave_center, rOriginalMasterGeometry[i_node], unit_normal, distance);
        if (distance > mDistanceThreshold) {
            return false;
        }
        MortarUtilities::RotatePoint(aux_point, slave_center, slave_tangent_xi, slave_tangent_eta, false);
        points_array_master(i_node) = Kratos::make_shared<Point>(aux_point);
    }

    Triangle3D3<Point> slave_geometry(points_array_slave);
    Quadrilateral3D4<Point> master_geometry(points_array_master);

    array_1d<bool, 4> all_inside_master;
    CheckInside<4>(all_inside_master, slave_geometry, master_geometry, mZeroToleranceFactor * ZeroTolerance);

    PointListType point_list;

    // All 4 master quad nodes lie inside the slave triangle -> split quad into non-overlapping (0,1,2) + (0,2,3)
    if (CheckAllInside<4>(all_inside_master)) {
        rConditionsPointsSlave.resize(2);

        array_1d<PointBelong<3, 4>, 4> master_belong_pts;
        Point point;
        for (IndexType i_node = 0; i_node < 4; ++i_node) {
            aux_point = GeometricalProjectionUtilities::FastProject(slave_center, rOriginalMasterGeometry[i_node], unit_normal, distance);
            rOriginalSlaveGeometry.PointLocalCoordinates(point, aux_point);
            master_belong_pts[i_node] = PointBelong<3, 4>(
                point.Coordinates(),
                static_cast<PointBelongsTriangle3D3NQuadrilateral3D4N>(i_node + 3)
            );
        }

        // Triangle 0: Master nodes (0, 1, 2) -> Belong tags (3, 4, 5)
        rConditionsPointsSlave[0][0] = master_belong_pts[0];
        rConditionsPointsSlave[0][1] = master_belong_pts[1];
        rConditionsPointsSlave[0][2] = master_belong_pts[2];

        // Triangle 1: Master nodes (0, 2, 3) -> Belong tags (3, 5, 6)
        rConditionsPointsSlave[1][0] = master_belong_pts[0];
        rConditionsPointsSlave[1][1] = master_belong_pts[2];
        rConditionsPointsSlave[1][2] = master_belong_pts[3];

        return true;
    } else {
        PushBackPoints<4>(point_list, all_inside_master, master_geometry, PointBelongs::Master);

        array_1d<bool, 3> all_inside_slave;
        CheckInside<3>(all_inside_slave, master_geometry, slave_geometry, mZeroToleranceFactor * ZeroTolerance);
        PushBackPoints<3>(point_list, all_inside_slave, slave_geometry, PointBelongs::Slave);

        return TriangleIntersections<GeometryType>(
            rConditionsPointsSlave, point_list, rOriginalSlaveGeometry,
            slave_geometry, master_geometry, slave_tangent_xi, slave_tangent_eta, slave_center);
    }
}

/***********************************************************************************/
/***********************************************************************************/

template <>
bool ExactMortarIntegrationUtility<3, 4, true, 3>::GetExactIntegration(
    const GeometryType& rOriginalSlaveGeometry,
    const array_1d<double, 3>& rSlaveNormal,
    const GeometryType& rOriginalMasterGeometry,
    const array_1d<double, 3>& rMasterNormal,
    ConditionArrayListType& rConditionsPointsSlave
    )
{
    rConditionsPointsSlave.clear();
    if (rOriginalSlaveGeometry.size() != 4 || rOriginalMasterGeometry.size() != 3) {
        return false;
    }

    const Point slave_center = rOriginalSlaveGeometry.Center();

    array_1d<double, 3> unit_normal, slave_tangent_xi, slave_tangent_eta;
    if (!BuildOrthonormalTangentBasis(rOriginalSlaveGeometry, 2, rSlaveNormal, unit_normal, slave_tangent_xi, slave_tangent_eta)) {
        return false;
    }

    PointerVector<Point> points_array_slave(4);
    PointerVector<Point> points_array_slave_not_rotated(4);
    PointerVector<Point> points_array_master(3);

    Point aux_point;
    double distance_slave = 0.0;
    double distance_master = 0.0;

    for (IndexType i_node = 0; i_node < 4; ++i_node) {
        aux_point = GeometricalProjectionUtilities::FastProject(slave_center, rOriginalSlaveGeometry[i_node], unit_normal, distance_slave);
        points_array_slave_not_rotated(i_node) = Kratos::make_shared<Point>(aux_point);
        MortarUtilities::RotatePoint(aux_point, slave_center, slave_tangent_xi, slave_tangent_eta, false);
        points_array_slave(i_node) = Kratos::make_shared<Point>(aux_point);
    }

    for (IndexType i_node = 0; i_node < 3; ++i_node) {
        aux_point = GeometricalProjectionUtilities::FastProject(slave_center, rOriginalMasterGeometry[i_node], unit_normal, distance_master);
        if (distance_master > mDistanceThreshold) {
            return false;
        }
        MortarUtilities::RotatePoint(aux_point, slave_center, slave_tangent_xi, slave_tangent_eta, false);
        points_array_master(i_node) = Kratos::make_shared<Point>(aux_point);
    }

    Quadrilateral3D4<Point> slave_geometry(points_array_slave);
    Quadrilateral3D4<Point> slave_geometry_not_rotated(points_array_slave_not_rotated);
    Triangle3D3<Point> master_geometry(points_array_master);

    array_1d<bool, 3> all_inside_master;
    CheckInside<3>(all_inside_master, slave_geometry, master_geometry, mZeroToleranceFactor * ZeroTolerance);

    PointListType point_list;

    if (CheckAllInside<3>(all_inside_master)) {
        rConditionsPointsSlave.resize(1);

        Point point;
        for (IndexType i_node = 0; i_node < 3; ++i_node) {
            aux_point = GeometricalProjectionUtilities::FastProject(slave_center, rOriginalMasterGeometry[i_node], unit_normal, distance_master);
            slave_geometry_not_rotated.PointLocalCoordinates(point, aux_point);
            rConditionsPointsSlave[0][i_node] = PointBelong<4, 3>(
                point.Coordinates(),
                static_cast<PointBelongsQuadrilateral3D4NTriangle3D3N>(i_node + 4)
            );
        }

        return true;
    } else {
        PushBackPoints<3>(point_list, all_inside_master, master_geometry, PointBelongs::Master);

        array_1d<bool, 4> all_inside_slave;
        CheckInside<4>(all_inside_slave, master_geometry, slave_geometry, mZeroToleranceFactor * ZeroTolerance);
        PushBackPoints<4>(point_list, all_inside_slave, slave_geometry, PointBelongs::Slave);

        return TriangleIntersections<GeometryPointType>(
            rConditionsPointsSlave, point_list, slave_geometry_not_rotated,
            slave_geometry, master_geometry, slave_tangent_xi, slave_tangent_eta, slave_center);
    }
}

/***********************************************************************************/
/***********************************************************************************/

template<SizeType TDim, SizeType TNumNodes, bool TBelong, SizeType TNumNodesMaster>
bool ExactMortarIntegrationUtility<TDim, TNumNodes, TBelong, TNumNodesMaster>::GetExactIntegration(
    const GeometryType& rOriginalSlaveGeometry,
    const array_1d<double, 3>& rSlaveNormal,
    const GeometryType& rOriginalMasterGeometry,
    const array_1d<double, 3>& rMasterNormal,
    IntegrationPointsType& rIntegrationPointsSlave
    )
{
    rIntegrationPointsSlave.clear();

    ConditionArrayListType conditions_points_slave;
    const bool is_inside = GetExactIntegration(
        rOriginalSlaveGeometry, rSlaveNormal, rOriginalMasterGeometry, rMasterNormal, conditions_points_slave);

    if (!is_inside) {
        return false;
    }

    for (IndexType i_geom = 0; i_geom < conditions_points_slave.size(); ++i_geom) {
        PointerVector<Point> points_array(TDim);
        for (IndexType i_node = 0; i_node < TDim; ++i_node) {
            Point global_point;
            rOriginalSlaveGeometry.GlobalCoordinates(global_point, conditions_points_slave[i_geom][i_node]);
            points_array(i_node) = Kratos::make_shared<Point>(global_point);
        }

        DecompositionType decomp_geom(points_array);
        const GeometryPointType::IntegrationPointsArrayType& local_integration_slave =
            decomp_geom.IntegrationPoints(mAuxIntegrationMethod);

        for (unsigned int point_number = 0; point_number < local_integration_slave.size(); ++point_number) {
            const double weight = local_integration_slave[point_number].Weight();
            const auto local_point_decomp = Point{local_integration_slave[point_number].Coordinates()};
            Point local_point_parent;
            Point gp_global;
            decomp_geom.GlobalCoordinates(gp_global, local_point_decomp);
            rOriginalSlaveGeometry.PointLocalCoordinates(local_point_parent, gp_global);

            const double det_J = decomp_geom.DeterminantOfJacobian(local_point_decomp) * (TDim == 2 ? 2.0 : 1.0);

            const array_1d<double, 3>& coordinates = local_point_parent.Coordinates();
            rIntegrationPointsSlave.push_back(IntegrationPointType(coordinates[0], coordinates[1], weight * det_J));
        }
    }

    return !rIntegrationPointsSlave.empty();
}

/***********************************************************************************/
/***********************************************************************************/

template<SizeType TDim, SizeType TNumNodes, bool TBelong, SizeType TNumNodesMaster>
bool ExactMortarIntegrationUtility<TDim, TNumNodes, TBelong, TNumNodesMaster>::GetExactAreaIntegration(
    const GeometryType& rOriginalSlaveGeometry,
    const array_1d<double, 3>& rSlaveNormal,
    const GeometryType& rOriginalMasterGeometry,
    const array_1d<double, 3>& rMasterNormal,
    double& rArea
    )
{
    rArea = 0.0;
    ConditionArrayListType conditions_points_slave;
    const bool is_inside = GetExactIntegration(
        rOriginalSlaveGeometry, rSlaveNormal, rOriginalMasterGeometry, rMasterNormal, conditions_points_slave);
    if (is_inside) {
        GetTotalArea(rOriginalSlaveGeometry, conditions_points_slave, rArea);
    }

    return is_inside;
}

/***********************************************************************************/
/***********************************************************************************/

template<SizeType TDim, SizeType TNumNodes, bool TBelong, SizeType TNumNodesMaster>
void ExactMortarIntegrationUtility<TDim, TNumNodes, TBelong, TNumNodesMaster>::GetTotalArea(
    const GeometryType& rOriginalSlaveGeometry,
    ConditionArrayListType& rConditionsPointsSlave,
    double& rArea
    )
{
    rArea = 0.0;

    std::vector<Point::Pointer> points_array(TDim);
    Point global_point;
    for (IndexType i_geom = 0; i_geom < rConditionsPointsSlave.size(); ++i_geom) {
        for (IndexType i_node = 0; i_node < TDim; ++i_node) {
            rOriginalSlaveGeometry.GlobalCoordinates(global_point, rConditionsPointsSlave[i_geom][i_node]);
            points_array[i_node] = Kratos::make_shared<Point>(global_point);
        }

        DecompositionType decomp_geom(PointerVector<Point>{points_array});
        rArea += decomp_geom.Area();
    }
}

/***********************************************************************************/
/***********************************************************************************/

template<SizeType TDim, SizeType TNumNodes, bool TBelong, SizeType TNumNodesMaster>
bool ExactMortarIntegrationUtility<TDim, TNumNodes, TBelong, TNumNodesMaster>::TestGetExactIntegration(
    Condition::Pointer pSlaveCond,
    Condition::Pointer pMasterCond,
    Matrix& rCustomSolution
    )
{
    IntegrationPointsType integration_points_slave;

    const bool solution = GetExactIntegration(
        pSlaveCond->GetGeometry(), pSlaveCond->GetValue(NORMAL),
        pMasterCond->GetGeometry(), pMasterCond->GetValue(NORMAL),
        integration_points_slave
    );

    rCustomSolution.resize(integration_points_slave.size(), TDim, false);

    for (IndexType GP = 0; GP < integration_points_slave.size(); ++GP) {
        const array_1d<double, 3>& coordinates_gp = integration_points_slave[GP].Coordinates();
        rCustomSolution(GP, 0) = coordinates_gp[0];
        if constexpr (TDim == 2) {
            rCustomSolution(GP, 1) = integration_points_slave[GP].Weight();
        } else {
            rCustomSolution(GP, 1) = coordinates_gp[1];
            rCustomSolution(GP, 2) = integration_points_slave[GP].Weight();
        }
    }

    return solution;
}

/***********************************************************************************/
/***********************************************************************************/

template<SizeType TDim, SizeType TNumNodes, bool TBelong, SizeType TNumNodesMaster>
double ExactMortarIntegrationUtility<TDim, TNumNodes, TBelong, TNumNodesMaster>::TestGetExactAreaIntegration(
    Condition::Pointer pSlaveCond,
    Condition::Pointer pMasterCond
    )
{
    double area = 0.0;
    double local_area = 0.0;
    const bool is_inside = GetExactAreaIntegration(
        pSlaveCond->GetGeometry(), pSlaveCond->GetValue(NORMAL),
        pMasterCond->GetGeometry(), pMasterCond->GetValue(NORMAL),
        local_area
    );
    if (is_inside) {
        area += local_area;
    }

    return area;
}

/***********************************************************************************/
/***********************************************************************************/

template<SizeType TDim, SizeType TNumNodes, bool TBelong, SizeType TNumNodesMaster>
double ExactMortarIntegrationUtility<TDim, TNumNodes, TBelong, TNumNodesMaster>::TestGetExactAreaIntegration(
    ModelPart& rMainModelPart,
    Condition::Pointer pSlaveCond
    )
{
    double area = 0.0;

    if (pSlaveCond->Has(INDEX_MAP)) {
        IndexMap::Pointer indexes_map = pSlaveCond->GetValue(INDEX_MAP);

        for (auto it_pair = indexes_map->begin(); it_pair != indexes_map->end(); ++it_pair) {
            double local_area = 0.0;
            Condition::Pointer p_master_cond = rMainModelPart.pGetCondition(it_pair->first);
            const bool is_inside = GetExactAreaIntegration(
                pSlaveCond->GetGeometry(), pSlaveCond->GetValue(NORMAL),
                p_master_cond->GetGeometry(), p_master_cond->GetValue(NORMAL),
                local_area
            );
            if (is_inside) {
                area += local_area;
            }
        }
    } else if (pSlaveCond->Has(INDEX_SET)) {
        IndexSet::Pointer indexes_set = pSlaveCond->GetValue(INDEX_SET);

        for (auto it_pair = indexes_set->begin(); it_pair != indexes_set->end(); ++it_pair) {
            double local_area = 0.0;
            Condition::Pointer p_master_cond = rMainModelPart.pGetCondition(*it_pair);
            const bool is_inside = GetExactAreaIntegration(
                pSlaveCond->GetGeometry(), pSlaveCond->GetValue(NORMAL),
                p_master_cond->GetGeometry(), p_master_cond->GetValue(NORMAL),
                local_area
            );
            if (is_inside) {
                area += local_area;
            }
        }
    }

    return area;
}

/***********************************************************************************/
/***********************************************************************************/

template<SizeType TDim, SizeType TNumNodes, bool TBelong, SizeType TNumNodesMaster>
void ExactMortarIntegrationUtility<TDim, TNumNodes, TBelong, TNumNodesMaster>::TestIODebug(
    ModelPart& rMainModelPart,
    const std::string IOConsidered
    )
{
    if constexpr (TDim == 3) {
        Model& current_model = rMainModelPart.GetModel();
        if (current_model.HasModelPart("exact_mortar_aux_model_part")) {
            current_model.DeleteModelPart("exact_mortar_aux_model_part");
        }
        ModelPart& aux_model_part = current_model.CreateModelPart("exact_mortar_aux_model_part");

        aux_model_part.AddConditions(rMainModelPart.ConditionsBegin(), rMainModelPart.ConditionsEnd());

        for (auto& r_cond : rMainModelPart.Conditions()) {
            r_cond.Reset(VISITED);
        }

        IndexType node_counter = rMainModelPart.NumberOfNodes() + 1;
        IndexType cond_counter = rMainModelPart.NumberOfConditions() + 1;
        auto p_prop_slave = aux_model_part.CreateNewProperties(10001);

        const auto add_debug_triangles = [&](const GeometryType& rSlaveGeom, const ConditionArrayListType& rTris) {
            Point global_point;
            std::vector<Node::Pointer> points_array(TDim);
            for (IndexType i_geom = 0; i_geom < rTris.size(); ++i_geom) {
                for (IndexType i_node = 0; i_node < TDim; ++i_node) {
                    rSlaveGeom.GlobalCoordinates(global_point, rTris[i_geom][i_node]);
                    points_array[i_node] = aux_model_part.CreateNewNode(
                        node_counter++, global_point.X(), global_point.Y(), global_point.Z());
                }
                aux_model_part.CreateNewCondition(
                    "SurfaceCondition3D3N", cond_counter++, GeometryType::PointsArrayType{points_array}, p_prop_slave);
            }
        };

        for (auto& r_cond_slave : rMainModelPart.Conditions()) {
            const bool is_explicit_slave = r_cond_slave.IsDefined(SLAVE) && r_cond_slave.Is(SLAVE);
            if (r_cond_slave.IsDefined(SLAVE) && !is_explicit_slave) {
                continue;
            }

            auto& r_slave_geometry = r_cond_slave.GetGeometry();

            if (is_explicit_slave && r_cond_slave.Has(INDEX_MAP)) {
                IndexMap::Pointer indexes_map = r_cond_slave.GetValue(INDEX_MAP);
                for (auto it_pair = indexes_map->begin(); it_pair != indexes_map->end(); ++it_pair) {
                    Condition::Pointer p_master_cond = rMainModelPart.pGetCondition(it_pair->first);
                    ConditionArrayListType conditions_points_slave;
                    if (GetExactIntegration(
                            r_slave_geometry, r_cond_slave.GetValue(NORMAL),
                            p_master_cond->GetGeometry(), p_master_cond->GetValue(NORMAL),
                            conditions_points_slave)) {
                        add_debug_triangles(r_slave_geometry, conditions_points_slave);
                    }
                }
            } else if (is_explicit_slave && r_cond_slave.Has(INDEX_SET)) {
                IndexSet::Pointer indexes_set = r_cond_slave.GetValue(INDEX_SET);
                for (auto it_pair = indexes_set->begin(); it_pair != indexes_set->end(); ++it_pair) {
                    Condition::Pointer p_master_cond = rMainModelPart.pGetCondition(*it_pair);
                    ConditionArrayListType conditions_points_slave;
                    if (GetExactIntegration(
                            r_slave_geometry, r_cond_slave.GetValue(NORMAL),
                            p_master_cond->GetGeometry(), p_master_cond->GetValue(NORMAL),
                            conditions_points_slave)) {
                        add_debug_triangles(r_slave_geometry, conditions_points_slave);
                    }
                }
            } else {
                r_cond_slave.Set(VISITED, true);
                for (auto& r_cond_master : rMainModelPart.Conditions()) {
                    if (r_cond_slave.Id() != r_cond_master.Id() && r_cond_master.IsNot(VISITED)) {
                        ConditionArrayListType conditions_points_slave;
                        if (GetExactIntegration(
                                r_slave_geometry, r_cond_slave.GetValue(NORMAL),
                                r_cond_master.GetGeometry(), r_cond_master.GetValue(NORMAL),
                                conditions_points_slave)) {
                            add_debug_triangles(r_slave_geometry, conditions_points_slave);
                        }
                    }
                }
            }
        }

        for (auto& r_cond : rMainModelPart.Conditions()) {
            r_cond.Reset(VISITED);
        }

        if (IOConsidered == "GiD") {
            auto pgidio = Kratos::make_shared<GidIO<>>(
                "ExactMortarIntegrationUtilityDEBUG", GiD_PostBinary, SingleFile, WriteUndeformed, WriteConditionsOnly);
            pgidio->InitializeMesh(0);
            pgidio->WriteMesh(aux_model_part.GetMesh());
            pgidio->FinalizeMesh();
            pgidio->CloseResultFile();
        } else if (IOConsidered == "VTK") {
            Parameters parameters = Parameters(R"(
            {
                "model_part_name"                             : "exact_mortar_aux_model_part",
                "file_format"                                 : "ascii",
                "output_precision"                            : 7,
                "output_control_type"                         : "step",
                "output_frequency"                            : 1.0,
                "output_sub_model_parts"                      : false,
                "folder_name"                                 : ".",
                "custom_name_prefix"                          : "",
                "custom_name_postfix"                         : "",
                "save_output_files_in_folder"                 : true,
                "write_deformed_configuration"                : true,
                "write_ids"                                   : false,
                "nodal_solution_step_data_variables"          : [],
                "nodal_data_value_variables"                  : [],
                "nodal_flags"                                 : [],
                "element_data_value_variables"                : [],
                "element_flags"                               : [],
                "condition_data_value_variables"              : [],
                "condition_flags"                             : [],
                "gauss_point_variables_extrapolated_to_nodes" : [],
                "gauss_point_variables_in_elements"           : []
            })");
            VtkOutput(aux_model_part, parameters).PrintOutput();
        }

        current_model.DeleteModelPart("exact_mortar_aux_model_part");
    }
}

/***********************************************************************************/
/***********************************************************************************/

template<SizeType TDim, SizeType TNumNodes, bool TBelong, SizeType TNumNodesMaster>
void ExactMortarIntegrationUtility<TDim, TNumNodes, TBelong, TNumNodesMaster>::GetIntegrationMethod()
{
    switch (mIntegrationOrder) {
        case 1:
            mAuxIntegrationMethod = GeometryData::IntegrationMethod::GI_GAUSS_1;
            break;
        case 2:
            mAuxIntegrationMethod = GeometryData::IntegrationMethod::GI_GAUSS_2;
            break;
        case 3:
            mAuxIntegrationMethod = GeometryData::IntegrationMethod::GI_GAUSS_3;
            break;
        case 4:
            mAuxIntegrationMethod = GeometryData::IntegrationMethod::GI_GAUSS_4;
            break;
        case 5:
            mAuxIntegrationMethod = GeometryData::IntegrationMethod::GI_GAUSS_5;
            break;
        default:
            mAuxIntegrationMethod = GeometryData::IntegrationMethod::GI_GAUSS_2;
            break;
    }
}

/***********************************************************************************/
/***********************************************************************************/

template<SizeType TDim, SizeType TNumNodes, bool TBelong, SizeType TNumNodesMaster>
Geometry<Node>::IntegrationPointsArrayType ExactMortarIntegrationUtility<TDim, TNumNodes, TBelong, TNumNodesMaster>::GetIntegrationTriangle()
{
    switch (mIntegrationOrder) {
        case 1:
            return Quadrature<TriangleGaussLegendreIntegrationPoints1, 2, IntegrationPoint<3>>::GenerateIntegrationPoints();
        case 2:
            return Quadrature<TriangleGaussLegendreIntegrationPoints2, 2, IntegrationPoint<3>>::GenerateIntegrationPoints();
        case 3:
            return Quadrature<TriangleGaussLegendreIntegrationPoints3, 2, IntegrationPoint<3>>::GenerateIntegrationPoints();
        case 4:
            return Quadrature<TriangleGaussLegendreIntegrationPoints4, 2, IntegrationPoint<3>>::GenerateIntegrationPoints();
        case 5:
            return Quadrature<TriangleGaussLegendreIntegrationPoints5, 2, IntegrationPoint<3>>::GenerateIntegrationPoints();
        default:
            return Quadrature<TriangleGaussLegendreIntegrationPoints2, 2, IntegrationPoint<3>>::GenerateIntegrationPoints();
    }
}

/***********************************************************************************/
/***********************************************************************************/

template<SizeType TDim, SizeType TNumNodes, bool TBelong, SizeType TNumNodesMaster>
inline std::vector<IndexType> ExactMortarIntegrationUtility<TDim, TNumNodes, TBelong, TNumNodesMaster>::ComputeAnglesIndexes(
    PointListType& rPointList,
    const array_1d<double, 3>& rNormal
    ) const
{
    const SizeType list_size = rPointList.size();
    if (list_size <= 1) {
        return {};
    }

    std::vector<double> angles(list_size - 1, 0.0);
    const array_1d<double, 3>& ref_point_coordinates = rPointList[0].Coordinates();

    // Find first non-coincident vertex for a valid reference ray (guards 0/0 NaN)
    array_1d<double, 3> v = ZeroVector(3);
    double v_norm = 0.0;
    for (IndexType elem = 1; elem < list_size; ++elem) {
        noalias(v) = rPointList[elem].Coordinates() - ref_point_coordinates;
        v_norm = norm_2(v);
        if (v_norm > 1.0e-15) {
            v /= v_norm;
            break;
        }
    }

    if (v_norm <= 1.0e-15) {
        return MortarUtilities::SortIndexes<double>(angles);
    }

    array_1d<double, 3> n;
    MathUtils<double>::CrossProduct(n, rNormal, v);

    for (IndexType elem = 1; elem < list_size; ++elem) {
        angles[elem - 1] = AnglePoints(rPointList[0], rPointList[elem], v, n);
        if (angles[elem - 1] < 0.0) {
            const array_1d<double, 3> cand_v = rPointList[elem].Coordinates() - ref_point_coordinates;
            const double cand_norm = norm_2(cand_v);
            if (cand_norm > 1.0e-15) {
                noalias(v) = cand_v / cand_norm;
                MathUtils<double>::CrossProduct(n, rNormal, v);
                const double shift = angles[elem - 1];
                for (IndexType aux_elem = 0; aux_elem <= (elem - 1); ++aux_elem) {
                    angles[aux_elem] -= shift;
                }
            }
        }
    }

    return MortarUtilities::SortIndexes<double>(angles);
}

/***********************************************************************************/
/***********************************************************************************/

template<SizeType TDim, SizeType TNumNodes, bool TBelong, SizeType TNumNodesMaster>
inline void ExactMortarIntegrationUtility<TDim, TNumNodes, TBelong, TNumNodesMaster>::ComputeClippingIntersections(
    PointListType& rPointList,
    const GeometryPointType& rSlaveGeometry,
    const GeometryPointType& rMasterGeometry,
    const Point& rRefCenter
    )
{
    const double z_ref = rRefCenter.Coordinates()[2];
    const double char_len = EstimateCharacteristicLength2D(rSlaveGeometry, rMasterGeometry);
    const double dedup_tol = std::max(1.0e-12 * char_len, 1.0e-15);
    const double dedup_tol_sq = dedup_tol * dedup_tol;

    for (IndexType i_edge = 0; i_edge < TNumNodes; ++i_edge) {
        const IndexType ip_edge = (i_edge == (TNumNodes - 1)) ? 0 : i_edge + 1;
        for (IndexType j_edge = 0; j_edge < TNumNodesMaster; ++j_edge) {
            const IndexType jp_edge = (j_edge == (TNumNodesMaster - 1)) ? 0 : j_edge + 1;

            Point intersected_point;
            const bool intersected = Clipping2D(
                intersected_point,
                rSlaveGeometry[i_edge], rSlaveGeometry[ip_edge],
                rMasterGeometry[j_edge], rMasterGeometry[jp_edge]
            );

            if (intersected) {
                intersected_point.Coordinates()[2] = z_ref;

                bool add_point = true;
                for (IndexType iter = 0; iter < rPointList.size(); ++iter) {
                    if (CheckPoints(intersected_point, rPointList[iter]) ||
                        ArePointsCoincident2D(intersected_point, rPointList[iter], dedup_tol_sq)) {
                        add_point = false;
                        break;
                    }
                }

                if (add_point) {
                    // Compile-time branch avoids C2665 push_back conversion failure when TBelong == false
                    if constexpr (TBelong) {
                        const std::size_t hash = ComputeIntersectionHash<TNumNodes, TNumNodesMaster>(
                            i_edge, ip_edge, j_edge, jp_edge);
                        rPointList.push_back(
                            PointBelong<TNumNodes, TNumNodesMaster>(
                                intersected_point.Coordinates(), static_cast<BelongType>(hash)));
                    } else {
                        rPointList.push_back(intersected_point);
                    }
                }
            }
        }
    }
}

/***********************************************************************************/
/***********************************************************************************/

template<SizeType TDim, SizeType TNumNodes, bool TBelong, SizeType TNumNodesMaster>
template <class TGeometryType>
inline bool ExactMortarIntegrationUtility<TDim, TNumNodes, TBelong, TNumNodesMaster>::TriangleIntersections(
    ConditionArrayListType& rConditionsPointsSlave,
    PointListType& rPointList,
    const TGeometryType& rOriginalSlaveGeometry,
    const GeometryPointType& rSlaveGeometry,
    const GeometryPointType& rMasterGeometry,
    const array_1d<double, 3>& rSlaveTangentXi,
    const array_1d<double, 3>& rSlaveTangentEta,
    const Point& rRefCenter,
    const bool IsAllInside
    )
{
    rConditionsPointsSlave.clear();

    if (!IsAllInside) {
        ComputeClippingIntersections(rPointList, rSlaveGeometry, rMasterGeometry, rRefCenter);
    }

    // Scale-aware deduplication pass across inside nodes + clipped edge intersections
    // (CheckPoints uses a fixed 1e-15 absolute threshold that can miss ~1e-13 rotational roundoff)
    if (rPointList.size() > 1) {
        const double char_len = EstimateCharacteristicLength2D(rSlaveGeometry, rMasterGeometry);
        const double dedup_tol = std::max(1.0e-12 * char_len, 1.0e-15);
        const double dedup_tol_sq = dedup_tol * dedup_tol;

        PointListType unique_points;
        unique_points.reserve(rPointList.size());
        for (const auto& r_pt : rPointList) {
            bool duplicate = false;
            for (const auto& r_existing : unique_points) {
                if (ArePointsCoincident2D(r_pt, r_existing, dedup_tol_sq)) {
                    duplicate = true;
                    break;
                }
            }
            if (!duplicate) {
                unique_points.push_back(r_pt);
            }
        }
        rPointList.swap(unique_points);
    }

    const SizeType list_size = rPointList.size();
    if (list_size < 3) {
        return false;
    }

    Point local_point;
    std::vector<Point> aux_master_point_list(list_size);

    // Map polygon vertices to master local coordinates and slave local coordinates
    for (IndexType i_point_list = 0; i_point_list < list_size; ++i_point_list) {
        rMasterGeometry.PointLocalCoordinates(local_point, rPointList[i_point_list].Coordinates());
        aux_master_point_list[i_point_list].Coordinates() = local_point.Coordinates();

        MortarUtilities::RotatePoint(rPointList[i_point_list], rRefCenter, rSlaveTangentXi, rSlaveTangentEta, true);
        rOriginalSlaveGeometry.PointLocalCoordinates(local_point, rPointList[i_point_list].Coordinates());
        rPointList[i_point_list].Coordinates() = local_point.Coordinates();
    }

    const double min_param_double_area = std::max(mZeroToleranceFactor * ZeroTolerance, 1.0e-12);
    array_1d<double, 2> auxiliar_slave_center_local_coords;
    array_1d<double, 2> auxiliar_master_center_local_coords;

    if (mConsiderDelaunator) {
        // Safe triangulation call without Undefined Behavior reinterpret_cast on std::vector<PointBelong>
        std::vector<IndexType> triangles_list;
        if constexpr (TBelong) {
            std::vector<Point> plain_points;
            plain_points.reserve(list_size);
            for (const auto& r_pt : rPointList) {
                plain_points.emplace_back(r_pt.Coordinates());
            }
            triangles_list = DelaunatorUtilities::ComputeTrianglesConnectivity(plain_points);
        } else {
            triangles_list = DelaunatorUtilities::ComputeTrianglesConnectivity(rPointList);
        }

        rConditionsPointsSlave.reserve(triangles_list.size() / 3);
        ArrayTriangleType points_locals_slave;

        for (IndexType i = 0; i + 2 < triangles_list.size(); i += 3) {
            const IndexType idx0 = triangles_list[i];
            const IndexType idx1 = triangles_list[i + 1];
            const IndexType idx2 = triangles_list[i + 2];

            if (idx0 >= list_size || idx1 >= list_size || idx2 >= list_size) {
                continue;
            }

            const double ax = rPointList[idx0].X(), ay = rPointList[idx0].Y();
            const double bx = rPointList[idx1].X(), by = rPointList[idx1].Y();
            const double cx = rPointList[idx2].X(), cy = rPointList[idx2].Y();

            // Skip zero-area / collinear sliver triangles in both Debug and Release
            const double signed_double_area = (bx - ax) * (cy - ay) - (by - ay) * (cx - ax);
            if (std::abs(signed_double_area) <= min_param_double_area) {
                KRATOS_WARNING_IF("ExactMortarIntegrationUtility", mEchoLevel > 0)
                    << "Delaunator generated a degenerate zero-area intersection triangle, skipping." << std::endl;
                continue;
            }

            // Ensure sub-triangle centroid lies inside both slave and master domains (filters concave hull fills)
            auxiliar_slave_center_local_coords[0] = (1.0 / 3.0) * (ax + bx + cx);
            auxiliar_slave_center_local_coords[1] = (1.0 / 3.0) * (ay + by + cy);

            auxiliar_master_center_local_coords[0] = (1.0 / 3.0) * (
                aux_master_point_list[idx0].X() + aux_master_point_list[idx1].X() + aux_master_point_list[idx2].X());
            auxiliar_master_center_local_coords[1] = (1.0 / 3.0) * (
                aux_master_point_list[idx0].Y() + aux_master_point_list[idx1].Y() + aux_master_point_list[idx2].Y());

            if (!CheckCenterIsInside(auxiliar_slave_center_local_coords) ||
                !CheckCenterIsInside(auxiliar_master_center_local_coords, TNumNodesMaster)) {
                continue;
            }

            // Enforce positive counter-clockwise parametric orientation so DetJ > 0
            points_locals_slave[0] = rPointList[idx0];
            if (signed_double_area > 0.0) {
                points_locals_slave[1] = rPointList[idx1];
                points_locals_slave[2] = rPointList[idx2];
            } else {
                points_locals_slave[1] = rPointList[idx2];
                points_locals_slave[2] = rPointList[idx1];
            }

            rConditionsPointsSlave.push_back(points_locals_slave);
        }
    } else {
        // Planar fan triangulation in slave parametric space (2D coordinates in XY plane, normal = +Z)
        array_1d<double, 3> param_normal = ZeroVector(3);
        param_normal[2] = 1.0;

        const std::vector<IndexType> index_vector = ComputeAnglesIndexes(rPointList, param_normal);
        if (index_vector.size() + 1 < list_size) {
            return false;
        }

        rConditionsPointsSlave.reserve(list_size - 2);
        ArrayTriangleType points_locals_slave;

        for (IndexType elem = 0; elem < list_size - 2; ++elem) {
            const IndexType idx0 = 0;
            const IndexType idx1 = index_vector[elem] + 1;
            const IndexType idx2 = index_vector[elem + 1] + 1;

            const double ax = rPointList[idx0].X(), ay = rPointList[idx0].Y();
            const double bx = rPointList[idx1].X(), by = rPointList[idx1].Y();
            const double cx = rPointList[idx2].X(), cy = rPointList[idx2].Y();

            const double signed_double_area = (bx - ax) * (cy - ay) - (by - ay) * (cx - ax);
            if (std::abs(signed_double_area) <= min_param_double_area) {
                continue;
            }

            auxiliar_slave_center_local_coords[0] = (1.0 / 3.0) * (ax + bx + cx);
            auxiliar_slave_center_local_coords[1] = (1.0 / 3.0) * (ay + by + cy);

            auxiliar_master_center_local_coords[0] = (1.0 / 3.0) * (
                aux_master_point_list[idx0].X() + aux_master_point_list[idx1].X() + aux_master_point_list[idx2].X());
            auxiliar_master_center_local_coords[1] = (1.0 / 3.0) * (
                aux_master_point_list[idx0].Y() + aux_master_point_list[idx1].Y() + aux_master_point_list[idx2].Y());

            const bool center_is_inside =
                CheckCenterIsInside(auxiliar_slave_center_local_coords) &&
                CheckCenterIsInside(auxiliar_master_center_local_coords, TNumNodesMaster);

            if (!center_is_inside) {
                KRATOS_WARNING_IF("ExactMortarIntegrationUtility", mEchoLevel > 0)
                    << "Skipping sub-triangle outside slave/master domain (concave/degenerate clip)." << std::endl;
                continue;
            }

            points_locals_slave[0] = rPointList[idx0];
            if (signed_double_area > 0.0) {
                points_locals_slave[1] = rPointList[idx1];
                points_locals_slave[2] = rPointList[idx2];
            } else {
                points_locals_slave[1] = rPointList[idx2];
                points_locals_slave[2] = rPointList[idx1];
            }

            rConditionsPointsSlave.push_back(points_locals_slave);
        }
    }

    return !rConditionsPointsSlave.empty();
}

/***********************************************************************************/
/***********************************************************************************/

template<SizeType TDim, SizeType TNumNodes, bool TBelong, SizeType TNumNodesMaster>
inline bool ExactMortarIntegrationUtility<TDim, TNumNodes, TBelong, TNumNodesMaster>::CheckCenterIsInside(
    const array_1d<double, 2>& rAuxiliarCenterLocalCoordinates,
    const SizeType NumNodes
    )
{
    // Slightly relaxed tolerance (1e-6 in parametric [-1,1] / [0,1] space) prevents valid boundary
    // triangles on warped quads from being falsely discarded due to bilinear re-projection nonlinearity.
    static constexpr double ParametricTol = 1.0e-6;

    if (NumNodes == 3) {
        if (rAuxiliarCenterLocalCoordinates[0] >= -ParametricTol &&
            rAuxiliarCenterLocalCoordinates[0] <= (1.0 + ParametricTol) &&
            rAuxiliarCenterLocalCoordinates[1] >= -ParametricTol &&
            rAuxiliarCenterLocalCoordinates[1] <= (1.0 + ParametricTol) &&
            (rAuxiliarCenterLocalCoordinates[0] + rAuxiliarCenterLocalCoordinates[1]) <= (1.0 + ParametricTol)) {
            return true;
        }
    } else if (NumNodes == 4) {
        if (std::abs(rAuxiliarCenterLocalCoordinates[0]) <= (1.0 + ParametricTol) &&
            std::abs(rAuxiliarCenterLocalCoordinates[1]) <= (1.0 + ParametricTol)) {
            return true;
        }
    }

    return false;
}

/***********************************************************************************/
/***********************************************************************************/

template class ExactMortarIntegrationUtility<2, 2, false>;
template class ExactMortarIntegrationUtility<3, 3, false>;
template class ExactMortarIntegrationUtility<3, 4, false>;
template class ExactMortarIntegrationUtility<3, 3, false, 4>;
template class ExactMortarIntegrationUtility<3, 4, false, 3>;

template class ExactMortarIntegrationUtility<2, 2, true>;
template class ExactMortarIntegrationUtility<3, 3, true>;
template class ExactMortarIntegrationUtility<3, 4, true>;
template class ExactMortarIntegrationUtility<3, 3, true, 4>;
template class ExactMortarIntegrationUtility<3, 4, true, 3>;

}  // namespace Kratos.