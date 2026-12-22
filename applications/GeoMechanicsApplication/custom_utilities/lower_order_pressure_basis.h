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

#pragma once

#include "containers/pointer_vector.h"
#include "geometries/geometry.h"
#include "includes/kratos_export_api.h"
#include "includes/node.h"
#include "includes/ublas_interface.h"

#include <cstddef>
#include <vector>

namespace Kratos
{

/**
 * @brief Lower-order pressure interpolation of a different-order U-Pw element or condition.
 *
 * The pressure degrees of freedom live on a subset of the displacement nodes. The pressure shape
 * functions are expressed in terms of the displacement shape functions, Np = Nu * C, where
 * C(i, j) is the value of pressure shape function j at displacement node i. Consequently, the
 * pressure shape functions and their gradients are evaluated at the displacement integration
 * points. The gradients are mapped with the Jacobian of the geometry that is interpolated with the
 * pressure shape functions through the pressure nodes, such that a linear pressure field is
 * reproduced exactly, also when the displacement geometry is curved.
 *
 * For 10-noded triangles, the pressure node on each edge is the one next to the corner with the
 * lowest node Id, so the basis must be created once the node Ids are final.
 */
class KRATOS_API(GEO_MECHANICS_APPLICATION) LowerOrderPressureBasis
{
public:
    LowerOrderPressureBasis() = default;
    explicit LowerOrderPressureBasis(const Geometry<Node>& rDisplacementGeometry);

    [[nodiscard]] const PointerVector<Node>&      GetPressureNodes() const;
    [[nodiscard]] std::size_t                     GetNumberOfPressureNodes() const;
    [[nodiscard]] const std::vector<std::size_t>& GetNonPressureNodeIndices() const;
    [[nodiscard]] const Matrix&                   GetTransformationMatrix() const;

    /// @param rDisplacementShapeFunctionsValues Rows of displacement shape function values (e.g. one row per integration point)
    /// @return Pressure shape function values, one row per input row
    [[nodiscard]] Matrix CalculateShapeFunctionsValues(const Matrix& rDisplacementShapeFunctionsValues) const;

    /// @param rDisplacementShapeFunctionsLocalGradients Displacement shape function gradients with respect to the local coordinates (number of displacement nodes x dimension)
    /// @return Pressure shape function gradients with respect to the current coordinates (number of pressure nodes x dimension)
    [[nodiscard]] Matrix CalculateShapeFunctionsGradients(const Matrix& rDisplacementShapeFunctionsLocalGradients) const;

private:
    PointerVector<Node>      mPressureNodes;
    std::vector<std::size_t> mNonPressureNodeIndices;
    Matrix                   mTransformationMatrix;
};

} // namespace Kratos
