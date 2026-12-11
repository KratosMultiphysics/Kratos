// BSD License, Kratos default license: kratos/license.txt
#include "containers/model.h"
#include "custom_utilities/p1_water_velocity_projection.h"
#include "tests/cpp_tests/fluid_dynamics_fast_suite.h"

namespace Kratos::Testing
{
namespace
{
using Projection = P1WaterVelocityProjection;
using Sampler = TwoFluidPhaseVelocitySampler;

ModelPart& ProjectionMesh(Model& rModel)
{
    auto& r_part = rModel.CreateModelPart("Transport");
    r_part.CreateNewNode(1, 0.0, 0.0, 0.0);
    r_part.CreateNewNode(2, 1.0, 0.0, 0.0);
    r_part.CreateNewNode(3, 1.0, 1.0, 0.0);
    r_part.CreateNewNode(4, 0.0, 1.0, 0.0);
    auto p_properties = r_part.CreateNewProperties(1);
    r_part.CreateNewElement("Element2D3N", 1, {1, 2, 3}, p_properties);
    r_part.CreateNewElement("Element2D3N", 2, {1, 3, 4}, p_properties);
    return r_part;
}

Sampler::ParentType ProjectionParent(const Sampler::VelocityType& rConstant)
{
    return {{{1, 0.0, 0.0, rConstant}, {2, 1.0, 0.0, rConstant},
             {3, 1.0, 1.0, rConstant}, {4, 0.0, 1.0, rConstant}}};
}
}

KRATOS_TEST_CASE_IN_SUITE(P1WaterProjectionPreservesConstantsAndReusesWeights, FluidDynamicsApplicationFastSuite)
{
    Model model;
    auto& r_mesh = ProjectionMesh(model);
    const Projection::Clipping::Polygon water{{0.0, 0.0}, {1.0, 0.0}, {1.0, 0.4}, {0.0, 0.4}};
    Sampler source({{water, ProjectionParent({2.0, -3.0, 0.0}), "gap"}}, "water", 1e-10);
    Projection projection(r_mesh);
    projection.Build(source);
    const auto values = projection.Apply(source);
    KRATOS_EXPECT_EQ(values.size(), 4);
    KRATOS_EXPECT_NEAR(projection.GetWaterArea(), 0.4, 1e-13);
    for (const auto& [id, value] : values) {
        KRATOS_EXPECT_NEAR(value[0], 2.0, 1e-12);
        KRATOS_EXPECT_NEAR(value[1], -3.0, 1e-12);
    }
    // Fractional and accepted fields have identical support and independent values.
    Sampler fractional({{water, ProjectionParent({-4.0, 5.0, 0.0}), "gap"}}, "fractional", 1e-10);
    for (const auto& [id, value] : projection.Apply(fractional)) {
        KRATOS_EXPECT_NEAR(value[0], -4.0, 1e-12);
        KRATOS_EXPECT_NEAR(value[1], 5.0, 1e-12);
    }
}

KRATOS_TEST_CASE_IN_SUITE(P1WaterProjectionCapturesDryNodeModeWithoutEnergyGain, FluidDynamicsApplicationFastSuite)
{
    Model model;
    auto& r_mesh = ProjectionMesh(model);
    const Projection::Clipping::Polygon water{{0.0, 0.0}, {1.0, 0.0}, {1.0, 0.4}, {0.0, 0.4}};
    auto parent = ProjectionParent({0.0, 0.0, 0.0});
    std::get<3>(parent[3])[1] = 1.0; // u_y = (1-x)y, invisible at the wet vertices.
    Sampler source({{water, parent, "gap"}}, "water", 1e-10);
    Projection projection(r_mesh);
    projection.Build(source);
    const auto values = projection.Apply(source);
    KRATOS_EXPECT_GT(values.at(4)[1], 0.0);
    double squared_norm = 0.0;
    for (const auto& r_element : r_mesh.Elements()) {
        const auto& g = r_element.GetGeometry();
        const Projection::Clipping::Polygon triangle{
            {g[0].X(), g[0].Y()}, {g[1].X(), g[1].Y()}, {g[2].X(), g[2].Y()}};
        const auto overlap = Projection::Clipping::IntersectConvex(water, triangle);
        for (std::size_t i = 1; i+1 < overlap.size(); ++i) {
            const auto& a = overlap[0];
            const Projection::Point ab{overlap[i][0]-a[0], overlap[i][1]-a[1]};
            const Projection::Point ac{overlap[i+1][0]-a[0], overlap[i+1][1]-a[1]};
            const double det = std::abs(ab[0]*ac[1]-ab[1]*ac[0]);
            for (const auto& q : TriangleGaussLegendreIntegrationPoints4::IntegrationPoints()) {
                Geometry<Node>::CoordinatesArrayType point = ZeroVector(3), local = ZeroVector(3);
                point[0] = a[0]+q.X()*ab[0]+q.Y()*ac[0];
                point[1] = a[1]+q.X()*ab[1]+q.Y()*ac[1];
                g.PointLocalCoordinates(local, point);
                Vector shape;
                g.ShapeFunctionsValues(shape, local);
                double velocity = 0.0;
                for (std::size_t j = 0; j < 3; ++j) velocity += shape[j]*values.at(g[j].Id())[1];
                squared_norm += det*q.Weight()*velocity*velocity;
            }
        }
    }
    KRATOS_EXPECT_GT(squared_norm, 0.0);
    // Exact norm of (1-x)y over [0,1] x [0,0.4].
    KRATOS_EXPECT_LE(squared_norm, std::pow(0.4, 3)/9.0 + 1e-13);
}

KRATOS_TEST_CASE_IN_SUITE(P1WaterProjectionUsesRegularizedParentBasis, FluidDynamicsApplicationFastSuite)
{
    Model model;
    auto& r_mesh = ProjectionMesh(model);
    auto parent = ProjectionParent({0.0, 0.0, 0.0});
    for (auto& node : parent) std::get<1>(node) -= 3.0;
    std::get<3>(parent[1])[0] = 1.0;
    std::get<3>(parent[2])[0] = 1.0;
    const Projection::Clipping::Polygon water{{0.0, 0.0}, {1.0, 0.0}, {1.0, 1.0}, {0.0, 1.0}};
    Sampler source({{water, parent, "gap"}}, "water", 1e-10);
    Projection projection(r_mesh);
    source.SetGapBasisRegularization(true, 1.0, 0.5);
    projection.Build(source);
    for (const auto& [id, value] : projection.Apply(source)) {
        KRATOS_EXPECT_GT(value[0], 2.4);
        KRATOS_EXPECT_LT(value[0], 2.5);
        KRATOS_EXPECT_EQ(value[1], 0.0);
    }
}

KRATOS_TEST_CASE_IN_SUITE(P1WaterProjectionRetainsSliversAndSingleIntegration, FluidDynamicsApplicationFastSuite)
{
    Model model;
    auto& r_mesh = ProjectionMesh(model);
    const auto parent = ProjectionParent({1.0, 2.0, 0.0});
    const double height = 1e-12;
    const Projection::Clipping::Polygon sliver{{0.0, 0.0}, {1.0, 0.0}, {1.0, height}, {0.0, height}};
    Sampler source({{sliver, parent, "gap"}}, "water", 1e-10);
    Projection projection(r_mesh);
    projection.Build(source);
    KRATOS_EXPECT_NEAR(projection.GetWaterArea(), height, 1e-23);
    for (const auto& [id, value] : projection.Apply(source)) {
        KRATOS_EXPECT_NEAR(value[0], 1.0, 1e-12);
        KRATOS_EXPECT_NEAR(value[1], 2.0, 1e-12);
    }
    // Disconnected pieces sharing the same parent are distinct physical support.
    const Projection::Clipping::Polygon bottom{{0.0, 0.0}, {1.0, 0.0}, {1.0, 0.2}, {0.0, 0.2}};
    const Projection::Clipping::Polygon top{{0.0, 0.8}, {1.0, 0.8}, {1.0, 1.0}, {0.0, 1.0}};
    Sampler disconnected({{bottom, parent, "gap"}, {top, parent, "gap"}}, "water", 1e-10);
    projection.Build(disconnected);
    KRATOS_EXPECT_NEAR(projection.GetWaterArea(), 0.4, 1e-13);
    for (const auto& [id, value] : projection.Apply(disconnected)) {
        KRATOS_EXPECT_NEAR(value[0], 1.0, 1e-12);
        KRATOS_EXPECT_NEAR(value[1], 2.0, 1e-12);
    }
}

} // namespace Kratos::Testing
