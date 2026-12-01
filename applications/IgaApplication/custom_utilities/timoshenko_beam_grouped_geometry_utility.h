#pragma once

#include <algorithm>
#include <cmath>
#include <map>
#include <set>
#include <vector>
#include "geometries/quadrature_point_geometry.h"
#include "includes/node.h"

namespace Kratos
{
/** Group quadrature points from one smooth curve and material region before initializing beam history.
 * The grouped geometry stores the original quadrature weights, shape function values and
 * first parameter derivatives on the union of the control points. It has no parent geometry.
 */
class TimoshenkoBeamGroupedGeometryUtility
{
public:
    using GeometryType = Geometry<Node>;
    using GroupedGeometryType = QuadraturePointGeometry<Node, 3, 1, 1>;

    static GeometryType::Pointer Create(
        const GeometryType::GeometriesArrayType& rOriginalPoints)
    {
        KRATOS_ERROR_IF(rOriginalPoints.size() == 0) << "Empty grouped beam region.";
        std::vector<const GeometryType*> samples;
        std::map<GeometryType::IndexType, Node::Pointer> union_nodes;
        for (const auto& r_geometry : rOriginalPoints) {
            KRATOS_ERROR_IF(r_geometry.WorkingSpaceDimension() != 3 ||
                r_geometry.LocalSpaceDimension() != 1 ||
                r_geometry.IntegrationPointsNumber() != 1 || r_geometry.size() < 2)
                << "Grouped beam input must contain original one-point 3D curve geometries.";
            const auto& r_ip = r_geometry.IntegrationPoints()[0];
            for (std::size_t a = 0; a < 3; ++a) {
                KRATOS_ERROR_IF(!std::isfinite(r_ip[a])) << "Nonfinite quadrature coordinate.";
            }
            KRATOS_ERROR_IF(!std::isfinite(r_ip.Weight()) || r_ip.Weight() <= 0.0)
                << "Original quadrature weight must be finite and positive.";
            const auto& r_n = r_geometry.ShapeFunctionsValues();
            const auto& r_gradients = r_geometry.ShapeFunctionsLocalGradients();
            KRATOS_ERROR_IF(r_n.size1() != 1 || r_n.size2() != r_geometry.size() ||
                r_gradients.size() != 1) << "Missing original shape data.";
            const auto& r_dn = r_gradients[0];
            KRATOS_ERROR_IF(r_dn.size1() != r_geometry.size() || r_dn.size2() != 1)
                << "Grouped beam needs first parameter derivatives.";
            std::set<GeometryType::IndexType> local_ids;
            for (std::size_t i = 0; i < r_geometry.size(); ++i) {
                KRATOS_ERROR_IF(!std::isfinite(r_n(0, i)) || !std::isfinite(r_dn(i, 0)))
                    << "Nonfinite original shape data.";
                auto p_node = r_geometry.pGetPoint(i);
                KRATOS_ERROR_IF(!local_ids.insert(p_node->Id()).second)
                    << "Duplicate control point in an original sample.";
                const auto inserted = union_nodes.emplace(p_node->Id(), p_node);
                KRATOS_ERROR_IF(!inserted.second && inserted.first->second.get() != p_node.get())
                    << "One node ID refers to different control-point objects.";
            }
            samples.push_back(&r_geometry);
        }
        // Original span Gauss samples are increasing in xi. Canonical sorting
        // makes input enumeration immaterial; equal xi is ambiguous and rejected.
        std::sort(samples.begin(), samples.end(), [](const auto* pA, const auto* pB) {
            return pA->IntegrationPoints()[0][0] < pB->IntegrationPoints()[0][0];
        });
        for (std::size_t q = 1; q < samples.size(); ++q) {
            KRATOS_ERROR_IF(samples[q-1]->IntegrationPoints()[0][0] ==
                samples[q]->IntegrationPoints()[0][0]) << "Duplicate quadrature parameter in grouped region.";
        }

        GeometryType::PointsArrayType points;
        std::map<GeometryType::IndexType, std::size_t> columns;
        for (const auto& r_entry : union_nodes) {
            columns.emplace(r_entry.first, points.size());
            points.push_back(r_entry.second);
        }
        GeometryType::IntegrationPointsContainerType integration_points;
        GeometryType::ShapeFunctionsValuesContainerType values;
        GeometryType::ShapeFunctionsLocalGradientsContainerType derivatives;
        const auto method = static_cast<std::size_t>(GeometryData::IntegrationMethod::GI_GAUSS_1);
        integration_points[method].reserve(samples.size());
        values[method] = ZeroMatrix(samples.size(), points.size());
        derivatives[method].resize(samples.size(), false);
        for (std::size_t q = 0; q < samples.size(); ++q) {
            const auto& r_source = *samples[q];
            integration_points[method].push_back(r_source.IntegrationPoints()[0]);
            derivatives[method][q] = ZeroMatrix(points.size(), 1);
            for (std::size_t i = 0; i < r_source.size(); ++i) {
                const auto column = columns.at(r_source[i].Id());
                values[method](q, column) = r_source.ShapeFunctionsValues()(0, i);
                derivatives[method][q](column, 0) = r_source.ShapeFunctionDerivatives(1, 0)(i, 0);
            }
        }
        // This exact type is already registered by KratosApplication as
        // QuadraturePointGeometryPoint3D. Its serializer retains all these arrays.
        return Kratos::make_shared<GroupedGeometryType>(points, integration_points, values, derivatives);
    }
};
} // namespace Kratos
