//    |  /           |
//    ' /   __| _` | __|  _ \   __|
//   _|\_\_|  \__,_|\__|\___/ ____/
//
//  License: BSD License, Kratos default license: kratos/license.txt
//

#pragma once

#include <algorithm>
#include <array>
#include <cmath>

#include "includes/define.h"

namespace Kratos {

/** Evaluate a Cartesian Q1 basis after exponential gap extrapolation limiting.
 *
 * The map is C1 at the onset distance. It is only piecewise differentiable
 * where the closest point changes from an edge to a corner; there the
 * derivative from the edge region is selected. Linear completeness is lost
 * outside the onset distance. Physical quadrature coordinates and weights
 * must not be replaced by the mapped coordinates.
 */
class GapQ1BasisRegularization
{
public:
    using PointType = std::array<double, 2>;
    using MatrixType = std::array<std::array<double, 2>, 2>;

    struct Result {
        PointType mapped_point{};
        MatrixType jacobian{};
        std::array<double, 4> values{};
        std::array<PointType, 4> gradients{};
    };

    static Result Evaluate(
        const PointType& rLower, const PointType& rUpper, const PointType& rPoint,
        const bool Enabled, const double OnsetFactor, const double DecayFactor)
    {
        KRATOS_ERROR_IF_NOT(std::isfinite(OnsetFactor) && OnsetFactor >= 0.0 &&
                            std::isfinite(DecayFactor) && DecayFactor > 0.0)
            << "Gap basis onset must be nonnegative and decay length positive and finite." << std::endl;
        for (std::size_t k = 0; k < 2; ++k) {
            KRATOS_ERROR_IF_NOT(std::isfinite(rLower[k]) && std::isfinite(rUpper[k]) &&
                                std::isfinite(rPoint[k]) && rUpper[k] > rLower[k])
                << "Gap basis requires finite coordinates and a nondegenerate Cartesian parent." << std::endl;
        }
        const double hx = rUpper[0] - rLower[0];
        const double hy = rUpper[1] - rLower[1];
        const double h = std::max(hx, hy);
        Result result;
        result.mapped_point = rPoint;
        result.jacobian = {{{1.0, 0.0}, {0.0, 1.0}}};
        const PointType closest{{std::clamp(rPoint[0], rLower[0], rUpper[0]),
                                 std::clamp(rPoint[1], rLower[1], rUpper[1])}};
        const PointType r{{rPoint[0] - closest[0], rPoint[1] - closest[1]}};
        const double distance = std::hypot(r[0], r[1]);
        const double onset = OnsetFactor * h;
        if (Enabled && distance > onset) {
            const double length = DecayFactor * h;
            const double exponent = -(distance - onset) / length;
            const double effective = onset - length * std::expm1(exponent);
            const double slope = std::exp(exponent);
            const double fraction = effective / distance;
            const PointType direction{{r[0] / distance, r[1] / distance}};
            for (std::size_t i = 0; i < 2; ++i) {
                result.mapped_point[i] = closest[i] + fraction * r[i];
                for (std::size_t j = 0; j < 2; ++j) {
                    // Equality selects the derivative from the edge region.
                    const double q = (rPoint[j] < rLower[j] || rPoint[j] > rUpper[j]) ? 1.0 : 0.0;
                    result.jacobian[i][j] = (i == j ? 1.0 - q + fraction * q : 0.0)
                        + (slope - fraction) * direction[i] * direction[j] * q;
                }
            }
        }
        const double s = (result.mapped_point[0] - rLower[0]) / hx;
        const double t = (result.mapped_point[1] - rLower[1]) / hy;
        result.values = {{(1.0-s)*(1.0-t), s*(1.0-t), s*t, (1.0-s)*t}};
        const std::array<PointType, 4> mapped_gradients{{
            {{-(1.0-t)/hx, -(1.0-s)/hy}}, {{(1.0-t)/hx, -s/hy}},
            {{t/hx, s/hy}}, {{-t/hx, (1.0-s)/hy}}}};
        for (std::size_t i = 0; i < 4; ++i) {
            for (std::size_t j = 0; j < 2; ++j) {
                result.gradients[i][j] = mapped_gradients[i][0] * result.jacobian[0][j]
                                       + mapped_gradients[i][1] * result.jacobian[1][j];
            }
        }
        return result;
    }
};
} // namespace Kratos
