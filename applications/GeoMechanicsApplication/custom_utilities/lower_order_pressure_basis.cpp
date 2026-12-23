// KRATOS___
//     //   ) )
//    //         ___      ___
//   //  ____  //___) ) //   ) )
//  //    / / //       //   / /
// ((____/ / ((____   ((___/ /  MECHANICS
//
//  License:         geo_mechanics_application/license.txt
//
//  Main authors:    Gennady Markelov
//

#include "custom_utilities/lower_order_pressure_basis.h"
#include "geometries/hexahedra_3d_8.h"
#include "geometries/line_2d_2.h"
#include "geometries/line_2d_3.h"
#include "geometries/line_2d_4.h"
#include "geometries/quadrilateral_2d_4.h"
#include "geometries/quadrilateral_3d_4.h"
#include "geometries/tetrahedra_3d_4.h"
#include "geometries/triangle_2d_10.h"
#include "geometries/triangle_2d_3.h"
#include "geometries/triangle_2d_6.h"
#include "geometries/triangle_3d_3.h"
#include "utilities/math_utils.h"

#include <algorithm>

namespace
{

using namespace Kratos;

struct LowerOrderDefinition {
    // Only used to evaluate the lower-order shape functions in local coordinates
    Geometry<Node>::Pointer  p_lower_order_geometry;
    std::vector<std::size_t> pressure_node_indices;
};

template <typename TLowerOrderGeometry>
LowerOrderDefinition MakeDefinition(const Geometry<Node>&           rDisplacementGeometry,
                                    const std::vector<std::size_t>& rPressureNodeIndices)
{
    auto nodes = PointerVector<Node>{};
    for (const auto index : rPressureNodeIndices) {
        nodes.push_back(rDisplacementGeometry.Points()(index));
    }
    return {Kratos::make_shared<TLowerOrderGeometry>(nodes), rPressureNodeIndices};
}

// Returns the edge node next to the corner with the lowest global Id, such that the elements on
// both sides of an edge choose the same node. Prototypes without nodes fall back to the first one.
std::size_t GetEdgeNodeNextToLowestIdCorner(const Geometry<Node>& rGeometry,
                                            std::size_t           CornerA,
                                            std::size_t           CornerB,
                                            std::size_t           EdgeNodeNextToA,
                                            std::size_t           EdgeNodeNextToB)
{
    const auto p_corner_a = rGeometry.Points()(CornerA);
    const auto p_corner_b = rGeometry.Points()(CornerB);
    if (!p_corner_a || !p_corner_b) return EdgeNodeNextToA;

    return p_corner_a->Id() < p_corner_b->Id() ? EdgeNodeNextToA : EdgeNodeNextToB;
}

LowerOrderDefinition MakeDefinitionForTriangle2D10(const Geometry<Node>& rDisplacementGeometry)
{
    // Quadratic pressure on the corners and one edge node per edge. The Triangle2D6 shape functions
    // only provide a quadratic basis, which is transformed to these nodes.
    return MakeDefinition<Triangle2D6<Node>>(
        rDisplacementGeometry, {0, 1, 2, GetEdgeNodeNextToLowestIdCorner(rDisplacementGeometry, 0, 1, 3, 4),
                                GetEdgeNodeNextToLowestIdCorner(rDisplacementGeometry, 1, 2, 5, 6),
                                GetEdgeNodeNextToLowestIdCorner(rDisplacementGeometry, 2, 0, 7, 8)});
}

LowerOrderDefinition GetLowerOrderDefinition(const Geometry<Node>& rDisplacementGeometry)
{
    switch (rDisplacementGeometry.GetGeometryType()) {
        using enum GeometryData::KratosGeometryType;
    case Kratos_Line2D3:
        return MakeDefinition<Line2D2<Node>>(rDisplacementGeometry, {0, 1});
    case Kratos_Line2D4:
        // Matches the edges of 10-noded triangles
        return MakeDefinition<Line2D3<Node>>(
            rDisplacementGeometry,
            {0, 1, GetEdgeNodeNextToLowestIdCorner(rDisplacementGeometry, 0, 1, 2, 3)});
    case Kratos_Line2D5:
        // Matches the edges of 15-noded triangles: the end nodes and the nodes at 1/4 and 3/4
        return MakeDefinition<Line2D4<Node>>(rDisplacementGeometry, {0, 1, 2, 4});
    case Kratos_Triangle2D6:
        return MakeDefinition<Triangle2D3<Node>>(rDisplacementGeometry, {0, 1, 2});
    case Kratos_Triangle2D10:
        return MakeDefinitionForTriangle2D10(rDisplacementGeometry);
    case Kratos_Triangle2D15:
        // Cubic pressure on the corners, the edge nodes at 1/4 and 3/4, and one interior node. The
        // edge nodes are symmetric, so neighbouring elements share the same pressure nodes. The
        // Triangle2D10 shape functions only provide a cubic basis, which is transformed to these nodes.
        return MakeDefinition<Triangle2D10<Node>>(rDisplacementGeometry, {0, 1, 2, 3, 5, 6, 8, 9, 11, 12});
    case Kratos_Triangle3D6:
        return MakeDefinition<Triangle3D3<Node>>(rDisplacementGeometry, {0, 1, 2});
    case Kratos_Quadrilateral2D8:
    case Kratos_Quadrilateral2D9:
        return MakeDefinition<Quadrilateral2D4<Node>>(rDisplacementGeometry, {0, 1, 2, 3});
    case Kratos_Quadrilateral3D8:
    case Kratos_Quadrilateral3D9:
        return MakeDefinition<Quadrilateral3D4<Node>>(rDisplacementGeometry, {0, 1, 2, 3});
    case Kratos_Tetrahedra3D10:
        return MakeDefinition<Tetrahedra3D4<Node>>(rDisplacementGeometry, {0, 1, 2, 3});
    case Kratos_Hexahedra3D20:
    case Kratos_Hexahedra3D27:
        return MakeDefinition<Hexahedra3D8<Node>>(rDisplacementGeometry, {0, 1, 2, 3, 4, 5, 6, 7});
    default:
        KRATOS_ERROR << "Lower-order pressure basis is not available for geometry type "
                     << rDisplacementGeometry.Name() << std::endl;
    }
}

Matrix CalculateLowerOrderShapeFunctionsAtDisplacementNodes(const Geometry<Node>& rDisplacementGeometry,
                                                            const Geometry<Node>& rLowerOrderGeometry)
{
    auto local_coordinates = Matrix{};
    rDisplacementGeometry.PointsLocalCoordinates(local_coordinates);

    auto result = Matrix{rDisplacementGeometry.PointsNumber(), rLowerOrderGeometry.PointsNumber()};
    auto shape_functions_values = Vector{};
    for (std::size_t i = 0; i < rDisplacementGeometry.PointsNumber(); ++i) {
        // a 3 long array is expected even for local space dimensions 1 and 2
        auto local_coordinate = array_1d<double, 3>{3, 0.0};
        std::ranges::copy(row(local_coordinates, i), local_coordinate.begin());
        rLowerOrderGeometry.ShapeFunctionsValues(shape_functions_values, local_coordinate);
        row(result, i) = shape_functions_values;
    }
    return result;
}

} // namespace

namespace Kratos
{

LowerOrderPressureBasis::LowerOrderPressureBasis(const Geometry<Node>& rDisplacementGeometry)
{
    KRATOS_TRY

    const auto definition = GetLowerOrderDefinition(rDisplacementGeometry);

    mWorkingSpaceDimension = rDisplacementGeometry.WorkingSpaceDimension();

    for (const auto index : definition.pressure_node_indices) {
        mPressureNodes.push_back(rDisplacementGeometry.Points()(index));
    }
    for (std::size_t i = 0; i < rDisplacementGeometry.PointsNumber(); ++i) {
        if (std::ranges::find(definition.pressure_node_indices, i) ==
            definition.pressure_node_indices.end()) {
            mNonPressureNodeIndices.push_back(i);
        }
    }

    const auto lower_order_values = CalculateLowerOrderShapeFunctionsAtDisplacementNodes(
        rDisplacementGeometry, *definition.p_lower_order_geometry);

    // Change of basis such that pressure shape function j equals one at pressure node j and zero
    // at the other pressure nodes
    const auto number_of_pressure_nodes = definition.pressure_node_indices.size();
    auto values_at_pressure_nodes = Matrix{number_of_pressure_nodes, number_of_pressure_nodes};
    for (std::size_t k = 0; k < number_of_pressure_nodes; ++k) {
        row(values_at_pressure_nodes, k) = row(lower_order_values, definition.pressure_node_indices[k]);
    }
    auto   inverse_of_values_at_pressure_nodes = Matrix{};
    double determinant                         = 0.0;
    MathUtils<double>::InvertMatrix(values_at_pressure_nodes, inverse_of_values_at_pressure_nodes, determinant);

    mTransformationMatrix = prod(lower_order_values, inverse_of_values_at_pressure_nodes);

    KRATOS_CATCH("")
}

const PointerVector<Node>& LowerOrderPressureBasis::GetPressureNodes() const
{
    return mPressureNodes;
}

std::size_t LowerOrderPressureBasis::GetNumberOfPressureNodes() const
{
    return mPressureNodes.size();
}

const std::vector<std::size_t>& LowerOrderPressureBasis::GetNonPressureNodeIndices() const
{
    return mNonPressureNodeIndices;
}

const Matrix& LowerOrderPressureBasis::GetTransformationMatrix() const
{
    return mTransformationMatrix;
}

Matrix LowerOrderPressureBasis::CalculateShapeFunctionsValues(const Matrix& rDisplacementShapeFunctionsValues) const
{
    return prod(rDisplacementShapeFunctionsValues, mTransformationMatrix);
}

Matrix LowerOrderPressureBasis::CalculateShapeFunctionsGradients(const Matrix& rDisplacementShapeFunctionsLocalGradients) const
{
    KRATOS_TRY

    const Matrix local_gradients = prod(trans(mTransformationMatrix), rDisplacementShapeFunctionsLocalGradients);

    const auto dimension = local_gradients.size2();
    KRATOS_ERROR_IF(dimension != mWorkingSpaceDimension)
        << "Pressure shape function gradients require equal local (" << dimension
        << ") and working space (" << mWorkingSpaceDimension << ") dimensions" << std::endl;
    auto jacobian = Matrix{dimension, dimension, 0.0};
    for (std::size_t k = 0; k < mPressureNodes.size(); ++k) {
        const auto& r_coordinates = mPressureNodes[k].Coordinates();
        for (std::size_t i = 0; i < dimension; ++i) {
            for (std::size_t j = 0; j < dimension; ++j) {
                jacobian(i, j) += r_coordinates[i] * local_gradients(k, j);
            }
        }
    }

    auto   inverse_of_jacobian = Matrix{};
    double determinant         = 0.0;
    MathUtils<double>::InvertMatrix(jacobian, inverse_of_jacobian, determinant);

    return prod(local_gradients, inverse_of_jacobian);

    KRATOS_CATCH("")
}

} // namespace Kratos
