// BSD License, Kratos default license: kratos/license.txt

#include "custom_utilities/fixed_solid_polygon_clipping.h"
#include "custom_utilities/fixed_solid_phase_overlay.h"
#include "custom_utilities/fixed_solid_boundary_segments.h"
#include "custom_utilities/fixed_solid_gap_ownership.h"
#include "custom_utilities/fixed_solid_gap_assembly.h"
#include "custom_utilities/fixed_solid_boundary_assembly.h"
#include "custom_utilities/fixed_solid_interface_assembly.h"
#include "custom_utilities/fixed_solid_contour_clipping.h"
#include "custom_utilities/fixed_solid_level_set_area.h"
#include "custom_utilities/height_contour_extraction_utilities.h"
#include "custom_utilities/sbm_boundary_integration_utility.h"
#include "custom_constitutive/newtonian_2d_law.h"
#include "containers/model.h"
#include "tests/cpp_tests/fluid_dynamics_fast_suite.h"

#include <cmath>
#include <limits>

namespace Kratos::Testing {
namespace {

using Clipping = FixedSolidPolygonClipping;

std::array<double, 3> AreaAndMoments(const Clipping::Polygons& rPieces)
{
    std::array<double, 3> result{0.0, 0.0, 0.0};
    for (const auto& r_polygon : rPieces) {
        for (std::size_t i = 1; i+1 < r_polygon.size(); ++i) {
            const auto& r_a = r_polygon[0];
            const auto& r_b = r_polygon[i];
            const auto& r_c = r_polygon[i+1];
            const double area = 0.5*std::abs((r_b[0]-r_a[0])*(r_c[1]-r_a[1]) -
                                             (r_b[1]-r_a[1])*(r_c[0]-r_a[0]));
            result[0] += area;
            result[1] += area*(r_a[0]+r_b[0]+r_c[0])/3.0;
            result[2] += area*(r_a[1]+r_b[1]+r_c[1])/3.0;
        }
    }
    return result;
}
} // namespace

KRATOS_TEST_CASE_IN_SUITE(FixedSolidPolygonClippingAreaAndLinearMoments, FluidDynamicsApplicationFastSuite)
{
    const Clipping::Polygons fluid{{{0.0,0.0}, {1.0,0.0}, {1.0,1.0}, {0.0,1.0}}};
    const Clipping::Polygon solid{{0.25,0.0}, {0.75,0.0}, {0.75,0.5}, {0.25,0.5}};
    const auto result = AreaAndMoments(Clipping::Subtract(fluid, solid));
    KRATOS_EXPECT_NEAR(result[0], 0.75, 1e-12);
    KRATOS_EXPECT_NEAR(result[1], 0.375, 1e-12);
    KRATOS_EXPECT_NEAR(result[2], 0.4375, 1e-12);
}

KRATOS_TEST_CASE_IN_SUITE(FixedSolidHistoryVisibility, FluidDynamicsApplicationFastSuite)
{
    const Clipping::Polygon solid{{0.4,0.2}, {0.6,0.2}, {0.6,0.8}, {0.4,0.8}};
    KRATOS_EXPECT_TRUE(Clipping::SegmentCrossesInterior({0.3,0.5}, {0.7,0.5}, solid));
    KRATOS_EXPECT_TRUE(Clipping::SegmentCrossesInterior({0.3,0.5}, {0.5,0.5}, solid));
    KRATOS_EXPECT_FALSE(Clipping::SegmentCrossesInterior({0.3,0.5}, {0.4,0.5}, solid));
    KRATOS_EXPECT_FALSE(Clipping::SegmentCrossesInterior({0.3,0.2}, {0.7,0.2}, solid));
    KRATOS_EXPECT_FALSE(Clipping::SegmentCrossesInterior({0.3,0.1}, {0.7,0.1}, solid));
}

KRATOS_TEST_CASE_IN_SUITE(FixedSolidHarmonicCornerParentVisibility, FluidDynamicsApplicationFastSuite)
{
    // Saved air piece and nearest complete air parent from the body-fitted run.
    const Clipping::Polygon solid{{0.292,0.0}, {0.316,0.0}, {0.316,0.048}, {0.292,0.048}};
    const Clipping::Point parent_center{0.3207857142857143, 0.05287272727272727};
    const Clipping::Point corner{0.292, 0.048};
    const Clipping::Point below_corner{0.292, 0.04798126931495466};
    KRATOS_EXPECT_FALSE(Clipping::SegmentCrossesInterior(parent_center, corner, solid));
    KRATOS_EXPECT_TRUE(Clipping::SegmentCrossesInterior(parent_center, below_corner, solid));
}

KRATOS_TEST_CASE_IN_SUITE(FixedSolidPositiveAreaIntersectionClassification, FluidDynamicsApplicationFastSuite)
{
    Clipping::Polygon cell{{0.0,0.0}, {1.0,0.0}, {1.0,1.0}, {0.0,1.0}};
    const Clipping::Polygon edge_touch{{1.0,0.0}, {2.0,0.0}, {2.0,1.0}, {1.0,1.0}};
    const Clipping::Polygon corner_touch{{1.0,1.0}, {2.0,1.0}, {2.0,2.0}, {1.0,2.0}};
    const Clipping::Polygon thin_overlap{{1.0-1e-12,0.25}, {2.0,0.25},
                                         {2.0,0.75}, {1.0-1e-12,0.75}};
    const Clipping::Polygon contained{{0.25,0.25}, {0.75,0.25}, {0.75,0.75}, {0.25,0.75}};
    const Clipping::Polygon concave{{0.5,0.5}, {1.5,0.5}, {1.5,0.75},
                                    {0.75,0.75}, {0.75,1.5}, {0.5,1.5}};
    KRATOS_EXPECT_FALSE(Clipping::HasPositiveAreaIntersection(cell, edge_touch));
    KRATOS_EXPECT_FALSE(Clipping::HasPositiveAreaIntersection(cell, corner_touch));
    KRATOS_EXPECT_TRUE(Clipping::HasPositiveAreaIntersection(cell, thin_overlap));
    KRATOS_EXPECT_TRUE(Clipping::HasPositiveAreaIntersection(cell, contained));
    KRATOS_EXPECT_TRUE(Clipping::HasPositiveAreaIntersection(cell, concave));
    std::reverse(cell.begin(), cell.end());
    KRATOS_EXPECT_FALSE(Clipping::HasPositiveAreaIntersection(cell, edge_touch));
    KRATOS_EXPECT_TRUE(Clipping::HasPositiveAreaIntersection(cell, thin_overlap));
}

KRATOS_TEST_CASE_IN_SUITE(BodyFittedSolidNonuniformPhasePartition, FluidDynamicsApplicationFastSuite)
{
    Model model;
    auto& r_fluid = model.CreateModelPart("Fluid");
    auto& r_level = model.CreateModelPart("Level");
    r_level.AddNodalSolutionStepVariable(DISTANCE);
    auto p_fluid_properties = r_fluid.CreateNewProperties(1);
    auto p_level_properties = r_level.CreateNewProperties(1);
    const std::array<double, 4> xs{{0.0, 0.25, 0.75, 1.0}};
    const std::array<double, 3> ys{{0.0, 0.4, 1.0}};
    for (std::size_t j = 0; j < ys.size(); ++j) for (std::size_t i = 0; i < xs.size(); ++i) {
        const auto id = 4*j+i+1;
        r_fluid.CreateNewNode(id, xs[i], ys[j], 0.0);
        auto p_node = r_level.CreateNewNode(id, xs[i], ys[j], 0.0);
        p_node->FastGetSolutionStepValue(DISTANCE) = ys[j]-0.6;
    }
    std::size_t element_id = 0, triangle_id = 0;
    for (std::size_t j = 0; j < 2; ++j) for (std::size_t i = 0; i < 3; ++i) {
        if (j == 0 && i == 1) continue;
        const std::size_t a = 4*j+i+1;
        r_fluid.CreateNewElement("TimeIntegratedQSVMS2D4N", ++element_id, {a,a+1,a+5,a+4}, p_fluid_properties);
        r_level.CreateNewElement("Element2D3N", ++triangle_id, {a,a+1,a+5}, p_level_properties);
        r_level.CreateNewElement("Element2D3N", ++triangle_id, {a,a+5,a+4}, p_level_properties);
    }
    const Clipping::Polygons solids{{{0.25,0.0}, {0.75,0.0}, {0.75,0.4}, {0.25,0.4}}};
    const auto overlay = FixedSolidPhaseOverlay::Build(r_fluid, r_level, solids, 1e-10, true, true);
    KRATOS_EXPECT_NEAR(std::get<4>(overlay), 0.8, 1e-12);
    Clipping::Polygons water;
    Clipping::Polygons air;
    for (const auto& r_entry : std::get<0>(overlay))
        water.insert(water.end(), r_entry.second.begin(), r_entry.second.end());
    for (const auto& r_entry : std::get<1>(overlay))
        air.insert(air.end(), r_entry.second.begin(), r_entry.second.end());
    const auto water_moments = AreaAndMoments(water);
    const auto air_moments = AreaAndMoments(air);
    KRATOS_EXPECT_NEAR(water_moments[0], 0.4, 1e-12);
    KRATOS_EXPECT_NEAR(water_moments[1], 0.2, 1e-12);
    KRATOS_EXPECT_NEAR(water_moments[2], 0.14, 1e-12);
    KRATOS_EXPECT_NEAR(air_moments[0], 0.4, 1e-12);
    KRATOS_EXPECT_NEAR(air_moments[1], 0.2, 1e-12);
    KRATOS_EXPECT_NEAR(air_moments[2], 0.32, 1e-12);
}

KRATOS_TEST_CASE_IN_SUITE(BodyFittedSolidTankWallOwnership, FluidDynamicsApplicationFastSuite)
{
    Model model;
    auto& r_phase = model.CreateModelPart("Fluid");
    r_phase.CreateNewNode(1, 0.0, 0.0, 0.0);
    r_phase.CreateNewNode(2, 1.0, 0.0, 0.0);
    r_phase.CreateNewNode(3, 1.0, 1.0, 0.0);
    r_phase.CreateNewNode(4, 0.0, 1.0, 0.0);
    FixedSolidGapOwnership::Result ownership;
    std::get<0>(ownership) = {{42, {{0.2,0.0}, {0.7,0.0}, {0.7,0.4}, {0.2,0.4}}}};
    std::get<1>(ownership) = {7};
    const auto records = FixedSolidGapOwnership::TankBoundaryParents(r_phase, ownership, 0, 1e-10);
    KRATOS_EXPECT_EQ(records.size(), 1);
    if (records.size() != 1) return;
    KRATOS_EXPECT_EQ(std::get<1>(records[0]), 2);
    KRATOS_EXPECT_EQ(std::get<2>(records[0]), 7);
    KRATOS_EXPECT_NEAR(std::get<6>(records[0])[0], 0.0, 1e-12);
    KRATOS_EXPECT_NEAR(std::get<6>(records[0])[1], -1.0, 1e-12);
    KRATOS_EXPECT_NEAR(std::get<7>(records[0]), 0.5, 1e-12);
}

KRATOS_TEST_CASE_IN_SUITE(BodyFittedSolidInteriorWallParent, FluidDynamicsApplicationFastSuite)
{
    Model model;
    auto& r_phase = model.CreateModelPart("Fluid");
    auto p_properties = r_phase.CreateNewProperties(1);
    for (std::size_t j = 0; j < 3; ++j) for (std::size_t i = 0; i < 2; ++i)
        r_phase.CreateNewNode(2*j+i+1, static_cast<double>(i), 0.5*j, 0.0);
    r_phase.CreateNewElement("TimeIntegratedQSVMS2D4N", 1, {1,2,4,3}, p_properties);
    r_phase.CreateNewElement("TimeIntegratedQSVMS2D4N", 2, {3,4,6,5}, p_properties);
    using Connectivity = GeneralContourConnectivity;
    const std::vector<Connectivity::Piece> pieces{{1, {{0.0,0.0}, {1.0,0.0}, {1.0,0.5}, {0.0,0.5}}},
                                                   {2, {{0.0,0.5}, {1.0,0.5}, {1.0,1.0}, {0.0,1.0}}}};
    const std::map<ModelPart::IndexType, double> incomplete{{1, 1.0}, {2, 0.0}};
    const auto edges = Connectivity::FindSharedEdges(r_phase, pieces, 1e-10);
    const auto parents = Connectivity::AssignParents(r_phase, pieces, incomplete, edges, 1e-10, false, false);
    KRATOS_EXPECT_EQ(parents.size(), 2);
    if (parents.size() == 2) {
        KRATOS_EXPECT_EQ(parents[0], 2);
        KRATOS_EXPECT_EQ(parents[1], 2);
    }
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(
        Connectivity::AssignParents(r_phase, pieces, incomplete, edges, 1e-10, false, true),
        "none touches all required walls");
}

KRATOS_TEST_CASE_IN_SUITE(FixedSolidPolygonClippingConcaveAndOrientation, FluidDynamicsApplicationFastSuite)
{
    const Clipping::Polygons fluid{{{0.0,0.0}, {1.0,0.0}, {1.0,1.0}, {0.0,1.0}}};
    Clipping::Polygon solid{{0.2,0.2}, {0.8,0.2}, {0.8,0.4},
                            {0.4,0.4}, {0.4,0.8}, {0.2,0.8}};
    const auto first = AreaAndMoments(Clipping::Subtract(fluid, solid));
    std::reverse(solid.begin(), solid.end());
    const auto second = AreaAndMoments(Clipping::Subtract(fluid, solid));
    KRATOS_EXPECT_NEAR(first[0], 0.8, 1e-12);
    for (std::size_t i = 0; i < 3; ++i) KRATOS_EXPECT_NEAR(first[i], second[i], 1e-12);
}

KRATOS_TEST_CASE_IN_SUITE(FixedSolidPolygonClippingGridCornerExcludesInterior, FluidDynamicsApplicationFastSuite)
{
    // The 48x48 approach study reported a parentless piece near (0.6, 0.2).
    const double x0 = 28.0/48.0, x1 = 29.0/48.0;
    const double y0 = 9.0/48.0, y1 = 10.0/48.0;
    const Clipping::Polygons solids{{{0.4,0.2}, {0.6,0.2}, {0.6,0.8}, {0.4,0.8}}};
    const Clipping::Polygons triangles{{{x0,y0},{x1,y0},{x1,y1}},
                                       {{x0,y0},{x1,y1},{x0,y1}}};
    double fluid_area = 0.0;
    for (const auto& r_triangle : triangles) {
        for (const auto& r_piece : Clipping::Subtract({r_triangle}, solids[0])) {
            fluid_area += Clipping::Area(r_piece);
            Clipping::Point center{0.0,0.0};
            for (const auto& r_point : r_piece) {
                KRATOS_EXPECT_FALSE(Clipping::ContainsInteriorPoint(solids, r_point));
                center[0] += r_point[0]/r_piece.size();
                center[1] += r_point[1]/r_piece.size();
            }
            KRATOS_EXPECT_FALSE(Clipping::ContainsInteriorPoint(solids, center));
        }
    }
    const double expected_area = (x1-x0)*(y1-y0)-(0.6-x0)*(y1-0.2);
    KRATOS_EXPECT_NEAR(fluid_area, expected_area, 1e-15);
}

KRATOS_TEST_CASE_IN_SUITE(FixedSolidPolygonClippingRetainsThinPhysicalStrip, FluidDynamicsApplicationFastSuite)
{
    const Clipping::Polygon solid{{0.4,0.2}, {0.6,0.2}, {0.6,0.8}, {0.4,0.8}};
    const double right = 0.6 + 1e-12;
    const Clipping::Polygon strip{{0.6,0.3}, {right,0.3}, {right,0.4}, {0.6,0.4}};
    const auto pieces = Clipping::Subtract({strip}, solid);
    double area = 0.0;
    for (const auto& r_piece : pieces) area += Clipping::Area(r_piece);
    KRATOS_EXPECT_NEAR(area, (right-0.6)*0.1, 1e-20);
}

KRATOS_TEST_CASE_IN_SUITE(FixedSolidPhaseOverlayRemovesPointScaleRoundoff, FluidDynamicsApplicationFastSuite)
{
    const double x = 0.1461, y = 0.0626849;
    const double next_x = std::nextafter(x, std::numeric_limits<double>::infinity());
    const double next_y = std::nextafter(y, std::numeric_limits<double>::infinity());
    // The first triangle is a positive-area artifact only one ULP across.
    const Clipping::Polygon artifact{{x,y}, {next_x,y}, {x,next_y}};
    const Clipping::Polygon small_region{{x,y}, {x+1e-12,y}, {x,y+1e-12}};
    // A roundoff-width strip is still extended and must not be discarded.
    const Clipping::Polygon thin_strip{{x,y}, {x+1e-3,y}, {x+1e-3,next_y}, {x,next_y}};
    Clipping::Polygons pieces{artifact, small_region, thin_strip};
    KRATOS_EXPECT_TRUE(Clipping::Area(artifact) > 0.0);
    FixedSolidPhaseOverlay::RemoveRoundoffPointPieces(pieces);
    KRATOS_EXPECT_EQ(pieces.size(), 2);
    if (pieces.size() == 2) {
        KRATOS_EXPECT_EQ(pieces[0], small_region);
        KRATOS_EXPECT_EQ(pieces[1], thin_strip);
    }
}

KRATOS_TEST_CASE_IN_SUITE(FixedSolidPolygonClippingRejectsInvalidSolid, FluidDynamicsApplicationFastSuite)
{
    const Clipping::Polygons fluid{{{0.0,0.0}, {1.0,0.0}, {1.0,1.0}, {0.0,1.0}}};
    const Clipping::Polygon solid{{0.2,0.2}, {0.8,0.8}, {0.2,0.8}, {0.8,0.2}};
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(Clipping::Subtract(fluid, solid), "self-intersecting");
}

KRATOS_TEST_CASE_IN_SUITE(FixedSolidPhaseOverlayPartitionAtContact, FluidDynamicsApplicationFastSuite)
{
    Model model;
    auto& r_fluid = model.CreateModelPart("Fluid");
    auto p_fluid_properties = r_fluid.CreateNewProperties(1);
    auto& r_level_set = model.CreateModelPart("LevelSet");
    r_level_set.AddNodalSolutionStepVariable(DISTANCE);
    auto p_level_set_properties = r_level_set.CreateNewProperties(1);
    const std::array<Clipping::Point, 4> points{{{0.0,0.0}, {1.0,0.0}, {1.0,1.0}, {0.0,1.0}}};
    for (std::size_t i = 0; i < points.size(); ++i) {
        r_fluid.CreateNewNode(i+1, points[i][0], points[i][1], 0.0);
        r_level_set.CreateNewNode(i+1, points[i][0], points[i][1], 0.0);
    }
    r_fluid.CreateNewElement("Element2D4N", 1, {1,2,3,4}, p_fluid_properties);
    r_level_set.CreateNewElement("Element2D3N", 1, {1,2,3}, p_level_set_properties);
    r_level_set.CreateNewElement("Element2D3N", 2, {1,3,4}, p_level_set_properties);
    const Clipping::Polygon solid{{0.4,0.0}, {0.6,0.0}, {0.6,0.5}, {0.4,0.5}};
    for (const double height : {0.4, 0.7}) {
        for (auto& r_node : r_level_set.Nodes()) r_node.FastGetSolutionStepValue(DISTANCE) = r_node.Y()-height;
        const auto result = FixedSolidPhaseOverlay::Build(r_fluid, r_level_set, {solid}, 1e-10);
        const auto& r_water = std::get<0>(result).at(1);
        const auto& r_air = std::get<1>(result).at(1);
        KRATOS_EXPECT_NEAR(std::get<4>(result), 0.9, 1e-12);
        KRATOS_EXPECT_NEAR(std::get<2>(result).at(1), height == 0.4 ? 0.32 : 0.6, 1e-12);
        KRATOS_EXPECT_NEAR(std::get<3>(result).at(1), height == 0.4 ? 0.58 : 0.3, 1e-12);
        KRATOS_EXPECT_NEAR(FixedSolidLevelSetArea::WaterArea(r_level_set, {solid}),
                           height == 0.4 ? 0.32 : 0.6, 1e-12);
        const auto boundary = FixedSolidBoundarySegments::Build(r_fluid, result, {solid}, 1e-10);
        std::array<double, 2> phase_lengths{0.0, 0.0};
        double moment_x = 0.0, moment_y = 0.0;
        for (const auto& r_record : boundary) {
            KRATOS_EXPECT_EQ(std::get<0>(r_record), 0);
            const auto edge = std::get<1>(r_record);
            KRATOS_EXPECT_TRUE(edge >= 1 && edge <= 3);
            KRATOS_EXPECT_EQ(std::get<2>(r_record), 1);
            const auto phase = std::get<3>(r_record);
            const auto& r_a = std::get<4>(r_record);
            const auto& r_b = std::get<5>(r_record);
            const auto& r_normal = std::get<6>(r_record);
            const double weight = std::get<7>(r_record);
            KRATOS_EXPECT_GT(weight, 0.0);
            KRATOS_EXPECT_NEAR(weight, std::hypot(r_b[0]-r_a[0], r_b[1]-r_a[1]), 1e-12);
            KRATOS_EXPECT_NEAR(r_normal[0], edge == 1 ? -1.0 : (edge == 3 ? 1.0 : 0.0), 1e-12);
            KRATOS_EXPECT_NEAR(r_normal[1], edge == 2 ? -1.0 : 0.0, 1e-12);
            phase_lengths[phase] += weight;
            moment_x += weight*(r_a[0]+r_b[0])/2.0;
            moment_y += weight*(r_a[1]+r_b[1])/2.0;
        }
        KRATOS_EXPECT_NEAR(phase_lengths[0], height == 0.4 ? 0.8 : 1.2, 1e-12);
        KRATOS_EXPECT_NEAR(phase_lengths[1], height == 0.4 ? 0.4 : 0.0, 1e-12);
        KRATOS_EXPECT_NEAR(moment_x, 0.6, 1e-12);
        KRATOS_EXPECT_NEAR(moment_y, 0.35, 1e-12);
        for (const auto* p_pieces : {&r_water, &r_air}) {
            for (const auto& r_piece : *p_pieces) {
                const auto outside = Clipping::Subtract({r_piece}, solid);
                KRATOS_EXPECT_NEAR(AreaAndMoments(outside)[0], Clipping::Area(r_piece), 1e-12);
            }
        }
    }
}

KRATOS_TEST_CASE_IN_SUITE(FixedSolidBodyFittedOverlayPartition, FluidDynamicsApplicationFastSuite)
{
    Model model;
    auto& r_fluid = model.CreateModelPart("Fluid");
    auto p_fluid_properties = r_fluid.CreateNewProperties(1);
    r_fluid.CreateNewNode(1,0.0,0.0,0.0); r_fluid.CreateNewNode(2,2.0,0.0,0.0);
    r_fluid.CreateNewNode(3,2.0,2.0,0.0); r_fluid.CreateNewNode(4,0.0,2.0,0.0);
    r_fluid.CreateNewElement("Element2D4N", 1, {1,2,3,4}, p_fluid_properties);
    auto& r_level = model.CreateModelPart("Level");
    r_level.AddNodalSolutionStepVariable(DISTANCE);
    auto p_level_properties = r_level.CreateNewProperties(1);
    for (std::size_t j = 0; j < 3; ++j) for (std::size_t i = 0; i < 3; ++i) {
        auto p_node = r_level.CreateNewNode(3*j+i+1, i, j, 0.0);
        p_node->FastGetSolutionStepValue(DISTANCE) = static_cast<double>(j)-0.5;
    }
    std::size_t element_id = 1;
    for (std::size_t j = 0; j < 2; ++j) for (std::size_t i = 0; i < 2; ++i) {
        if (i == 1 && j == 1) continue;
        const std::size_t a = 3*j+i+1;
        r_level.CreateNewElement("Element2D3N", element_id++, {a,a+1,a+4}, p_level_properties);
        r_level.CreateNewElement("Element2D3N", element_id++, {a,a+4,a+3}, p_level_properties);
    }
    const Clipping::Polygons solid{{{1.0,1.0},{2.0,1.0},{2.0,2.0},{1.0,2.0}}};
    const auto result = FixedSolidPhaseOverlay::Build(r_fluid, r_level, solid, 1e-10, true);
    KRATOS_EXPECT_NEAR(std::get<2>(result).at(1), 1.0, 1e-12);
    KRATOS_EXPECT_NEAR(std::get<3>(result).at(1), 2.0, 1e-12);
    KRATOS_EXPECT_NEAR(std::get<4>(result), 3.0, 1e-12);
    KRATOS_EXPECT_NEAR(FixedSolidLevelSetArea::WaterArea(r_level, solid), 1.0, 1e-12);
    r_level.CreateNewElement("Element2D3N", element_id, {5,6,9}, p_level_properties);
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(
        FixedSolidPhaseOverlay::Build(r_fluid, r_level, solid, 1e-10, true), "overlaps a fixed solid");
}

KRATOS_TEST_CASE_IN_SUITE(FixedSolidPolygonClippingRejectsTouchingSolids, FluidDynamicsApplicationFastSuite)
{
    const Clipping::Polygons solids{{{0.0,0.0}, {0.5,0.0}, {0.5,0.5}, {0.0,0.5}},
                                    {{0.5,0.5}, {1.0,0.5}, {1.0,1.0}, {0.5,1.0}}};
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(Clipping::ValidateDisjoint(solids), "intersect or touch");
}

KRATOS_TEST_CASE_IN_SUITE(FixedSolidBoundaryRejectsMissingPhaseCoverage, FluidDynamicsApplicationFastSuite)
{
    Model model;
    auto& r_fluid = model.CreateModelPart("Fluid");
    r_fluid.CreateNewNode(1, 0.0, 0.0, 0.0);
    r_fluid.CreateNewNode(2, 1.0, 1.0, 0.0);
    const Clipping::Polygons solids{{{0.4,0.2}, {0.6,0.2}, {0.6,0.5}, {0.4,0.5}}};
    const FixedSolidPhaseOverlay::Result empty_overlay;
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(
        FixedSolidBoundarySegments::Build(r_fluid, empty_overlay, solids, 1e-10),
        "Incomplete fixed-solid boundary coverage");
}

KRATOS_TEST_CASE_IN_SUITE(FixedSolidSegmentVisibility, FluidDynamicsApplicationFastSuite)
{
    const Clipping::Polygon solid{{0.4,0.2}, {0.6,0.2}, {0.6,0.8}, {0.4,0.8}};
    KRATOS_EXPECT_TRUE(Clipping::SegmentCrossesInterior({0.2,0.5}, {0.8,0.5}, solid));
    KRATOS_EXPECT_FALSE(Clipping::SegmentCrossesInterior({0.2,0.1}, {0.8,0.1}, solid));
    KRATOS_EXPECT_FALSE(Clipping::SegmentCrossesInterior({0.4,0.2}, {0.6,0.2}, solid));
}

KRATOS_TEST_CASE_IN_SUITE(FixedSolidContourClippingAtContact, FluidDynamicsApplicationFastSuite)
{
    const Clipping::Polygons solids{{{0.4,0.2},{0.6,0.2},{0.6,0.8},{0.4,0.8}}};
    const Clipping::Polygons chains{{{0.0,0.5},{0.2,0.5},{1.0,0.5}}};
    const auto physical = FixedSolidContourClipping::Clip(chains, solids, 1e-10);
    KRATOS_EXPECT_EQ(physical.size(), 2);
    KRATOS_EXPECT_NEAR(physical[0].front()[0], 0.0, 1e-12);
    KRATOS_EXPECT_NEAR(physical[0].back()[0], 0.4, 1e-12);
    KRATOS_EXPECT_NEAR(physical[1].front()[0], 0.6, 1e-12);
    KRATOS_EXPECT_NEAR(physical[1].back()[0], 1.0, 1e-12);
    KRATOS_EXPECT_TRUE(Clipping::ContainsPoint(solids, {0.4,0.5}));
    KRATOS_EXPECT_TRUE(Clipping::ContainsPoint(solids, {0.5,0.5}));
    KRATOS_EXPECT_FALSE(Clipping::ContainsPoint(solids, {0.3,0.5}));
    KRATOS_EXPECT_FALSE(Clipping::ContainsInteriorPoint(solids, {0.4,0.5}));
    KRATOS_EXPECT_TRUE(Clipping::ContainsInteriorPoint(solids, {0.5,0.5}));
}

KRATOS_TEST_CASE_IN_SUITE(FixedSolidContourRejectsCoincidentBoundary, FluidDynamicsApplicationFastSuite)
{
    const Clipping::Polygons solids{{{0.4,0.2},{0.6,0.2},{0.6,0.8},{0.4,0.8}}};
    const Clipping::Polygons chains{{{0.4,0.3},{0.4,0.7}}};
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(FixedSolidContourClipping::Clip(chains, solids, 1e-10), "coincides");
}

KRATOS_TEST_CASE_IN_SUITE(FixedSolidContourIgnoresZeroTriangleInsideSolid, FluidDynamicsApplicationFastSuite)
{
    Model model;
    auto& r_part = model.CreateModelPart("LevelSet");
    r_part.AddNodalSolutionStepVariable(DISTANCE);
    auto p_properties = r_part.CreateNewProperties(1);
    r_part.CreateNewNode(1,0.2,0.2,0.0);
    r_part.CreateNewNode(2,0.4,0.2,0.0);
    r_part.CreateNewNode(3,0.2,0.4,0.0);
    r_part.CreateNewNode(4,1.2,0.2,0.0);
    r_part.CreateNewNode(5,1.8,0.2,0.0);
    r_part.CreateNewNode(6,1.2,0.8,0.0);
    r_part.GetNode(4).FastGetSolutionStepValue(DISTANCE) = -1.0;
    r_part.GetNode(5).FastGetSolutionStepValue(DISTANCE) = 1.0;
    r_part.GetNode(6).FastGetSolutionStepValue(DISTANCE) = -1.0;
    r_part.CreateNewElement("Element2D3N", 1, {1,2,3}, p_properties);
    r_part.CreateNewElement("Element2D3N", 2, {4,5,6}, p_properties);
    const Clipping::Polygons solids{{{0.0,0.0},{1.0,0.0},{1.0,1.0},{0.0,1.0}}};
    const auto excluded = FixedSolidLevelSetArea::SolidOnlyElements(r_part, solids);
    KRATOS_EXPECT_EQ(excluded.size(), 1);
    KRATOS_EXPECT_EQ(excluded[0], 1);
    const auto contour = HeightContourExtractionUtilities::Collect(r_part, 1e-10, excluded);
    KRATOS_EXPECT_EQ(std::get<1>(contour).size(), 1);
}

KRATOS_TEST_CASE_IN_SUITE(FixedSolidGapOwnershipAndQuadraturePartition, FluidDynamicsApplicationFastSuite)
{
    Model model;
    auto& r_fluid = model.CreateModelPart("Fluid");
    auto p_properties = r_fluid.CreateNewProperties(1);
    for (std::size_t j = 0; j < 5; ++j) for (std::size_t i = 0; i < 5; ++i) {
        r_fluid.CreateNewNode(5*j+i+1, 0.25*i, 0.25*j, 0.0);
    }
    for (std::size_t j = 0; j < 4; ++j) for (std::size_t i = 0; i < 4; ++i) {
        const std::size_t a = 5*j+i+1;
        r_fluid.CreateNewElement("TimeIntegratedQSVMS2D4N", 4*j+i+1, {a,a+1,a+6,a+5}, p_properties);
    }
    auto& r_level = model.CreateModelPart("Level");
    r_level.AddNodalSolutionStepVariable(DISTANCE);
    auto p_level_properties = r_level.CreateNewProperties(1);
    const std::array<Clipping::Point, 4> points{{{0.0,0.0}, {1.0,0.0}, {1.0,1.0}, {0.0,1.0}}};
    for (std::size_t i = 0; i < points.size(); ++i) {
        auto p_node = r_level.CreateNewNode(i+1, points[i][0], points[i][1], 0.0);
        p_node->FastGetSolutionStepValue(DISTANCE) = points[i][1]-0.6;
    }
    r_level.CreateNewElement("Element2D3N", 1, {1,2,3}, p_level_properties);
    r_level.CreateNewElement("Element2D3N", 2, {1,3,4}, p_level_properties);
    const Clipping::Polygons solids{{{0.4,0.0}, {0.6,0.0}, {0.6,0.2}, {0.4,0.2}}};
    const auto overlay = FixedSolidPhaseOverlay::Build(r_fluid, r_level, solids, 1e-10);
    const auto ownership = FixedSolidGapOwnership::Build(r_fluid, overlay, solids, 0, 1e-10);
    const auto& r_pieces = std::get<0>(ownership);
    const auto& r_parents = std::get<1>(ownership);
    const auto& r_bulk = std::get<3>(ownership);
    KRATOS_EXPECT_EQ(r_pieces.size(), r_parents.size());
    KRATOS_EXPECT_FALSE(r_bulk.empty());
    for (std::size_t i = 0; i < r_pieces.size(); ++i) {
        KRATOS_EXPECT_TRUE(r_bulk.count(r_parents[i]) > 0);
        const auto& r_geometry = r_fluid.GetElement(r_parents[i]).GetGeometry();
        Clipping::Point center{0.0, 0.0};
        Clipping::Polygon parent_polygon;
        for (const auto& r_node : r_geometry) {
            center[0] += 0.25*r_node.X(); center[1] += 0.25*r_node.Y();
            parent_polygon.push_back({r_node.X(), r_node.Y()});
        }
        KRATOS_EXPECT_FALSE(Clipping::HasPositiveAreaIntersection(parent_polygon, solids[0]));
        for (const auto& r_point : std::get<1>(r_pieces[i])) {
            KRATOS_EXPECT_FALSE(Clipping::SegmentCrossesInterior(center, r_point, solids[0]));
        }
    }
    Clipping::Polygons partition;
    for (const auto id : r_bulk) {
        Clipping::Polygon polygon;
        for (const auto& r_node : r_fluid.GetElement(id).GetGeometry()) polygon.push_back({r_node.X(),r_node.Y()});
        partition.push_back(std::move(polygon));
    }
    for (const auto& r_triangle : std::get<4>(ownership)) {
        const auto& r_vertices = std::get<1>(r_triangle);
        partition.emplace_back(r_vertices.begin(), r_vertices.end());
    }
    const auto moments = AreaAndMoments(partition);
    KRATOS_EXPECT_NEAR(moments[0], 0.56, 1e-12);
    KRATOS_EXPECT_NEAR(moments[1], 0.28, 1e-12);
    KRATOS_EXPECT_NEAR(moments[2], 0.176, 1e-12);
    KRATOS_EXPECT_FALSE(std::get<5>(ownership).empty());
    const auto boundary = FixedSolidBoundarySegments::Build(r_fluid, overlay, solids, 1e-10);
    const auto owned_boundary = FixedSolidGapOwnership::AssignBoundaryParents(boundary, ownership, 0, 1e-10);
    double boundary_length = 0.0;
    for (const auto& r_record : owned_boundary) {
        KRATOS_EXPECT_TRUE(r_bulk.count(std::get<2>(r_record)) > 0);
        boundary_length += std::get<7>(r_record);
    }
    KRATOS_EXPECT_NEAR(boundary_length, 0.6, 1e-12);
    auto& r_bulk_part = r_fluid.CreateSubModelPart("Bulk");
    auto& r_gap_part = r_fluid.CreateSubModelPart("Gap");
    auto& r_connectors = r_fluid.CreateSubModelPart("Connectors");
    FixedSolidGapAssembly::BuildPhase(r_fluid, r_bulk_part, r_gap_part, r_connectors, p_properties, ownership);
    KRATOS_EXPECT_EQ(r_bulk_part.NumberOfElements(), r_bulk.size());
    KRATOS_EXPECT_EQ(r_gap_part.NumberOfElements(), std::get<4>(ownership).size());
    KRATOS_EXPECT_EQ(r_connectors.NumberOfConditions(), std::get<5>(ownership).size());
}

KRATOS_TEST_CASE_IN_SUITE(FixedSolidCutParentUsesPhysicalWaterOnly, FluidDynamicsApplicationFastSuite)
{
    Model model;
    auto& r_fluid = model.CreateModelPart("Fluid");
    auto p_properties = r_fluid.CreateNewProperties(1);
    r_fluid.CreateNewNode(1, 0.0, 0.0, 0.0);
    r_fluid.CreateNewNode(2, 1.0, 0.0, 0.0);
    r_fluid.CreateNewNode(3, 1.0, 1.0, 0.0);
    r_fluid.CreateNewNode(4, 0.0, 1.0, 0.0);
    r_fluid.CreateNewElement("TimeIntegratedQSVMS2D4N", 1, {1, 2, 3, 4}, p_properties);
    FixedSolidPhaseOverlay::PieceMap water{{1, {{{0.,0.}, {1.,0.}, {1.,0.8}, {0.,0.8}}}}};
    FixedSolidPhaseOverlay::PieceMap air{{1, {{{0.,0.8}, {1.,0.8}, {1.,1.}, {0.,1.}}}}};
    const FixedSolidPhaseOverlay::Result overlay{water, air, {{1, 0.8}}, {{1, 0.2}}, 1.0};
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(
        FixedSolidGapOwnership::Build(r_fluid, overlay, {}, 0, 1e-10, false),
        "no connected admissible parent");
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(
        FixedSolidGapOwnership::Build(r_fluid, overlay, {}, 0, 1e-10, false, true, 0.81),
        "no connected admissible parent");
    const auto ownership = FixedSolidGapOwnership::Build(r_fluid, overlay, {}, 0, 1e-10, false, true, 0.8);
    KRATOS_EXPECT_TRUE(std::get<3>(ownership).empty());
    KRATOS_EXPECT_EQ(std::get<1>(ownership)[0], 1);
    Clipping::Polygons partition;
    for (const auto& r_record : std::get<4>(ownership)) {
        const auto& r_triangle = std::get<1>(r_record);
        partition.emplace_back(r_triangle.begin(), r_triangle.end());
    }
    const auto moments = AreaAndMoments(partition);
    KRATOS_EXPECT_NEAR(moments[0], 0.8, 1e-12);
    KRATOS_EXPECT_NEAR(moments[1], 0.4, 1e-12);
    KRATOS_EXPECT_NEAR(moments[2], 0.32, 1e-12);
    const auto adaptive = FixedSolidGapOwnership::Build(r_fluid, overlay, {}, 0, 1e-10, false, true, 0.9, 0.5);
    KRATOS_EXPECT_EQ(std::get<1>(adaptive)[0], 1);
    KRATOS_EXPECT_TRUE(std::get<3>(adaptive).empty());
    KRATOS_EXPECT_TRUE(!std::get<4>(adaptive).empty());
    const auto below_minimum = FixedSolidGapOwnership::Build(r_fluid, overlay, {}, 0, 1e-10, false, true, 0.9, 0.85);
    KRATOS_EXPECT_EQ(std::get<1>(below_minimum)[0], 1);
    KRATOS_EXPECT_NEAR(AreaAndMoments([&]() {
        Clipping::Polygons partition;
        for (const auto& r_record : std::get<4>(below_minimum)) {
            const auto& r_triangle = std::get<1>(r_record);
            partition.emplace_back(r_triangle.begin(), r_triangle.end());
        }
        return partition;
    }())[0], 0.8, 1e-12);
    FixedSolidPhaseOverlay::PieceMap disconnected{{1, {
        {{0.,0.}, {1.,0.}, {1.,0.4}, {0.,0.4}},
        {{0.,0.6}, {1.,0.6}, {1.,1.}, {0.,1.}}}}};
    const FixedSolidPhaseOverlay::Result disconnected_overlay{disconnected, air, {{1, 0.8}}, {{1, 0.2}}, 1.0};
    const auto shared = FixedSolidGapOwnership::Build(r_fluid, disconnected_overlay, {}, 0, 1e-10, false, true, 0.2);
    KRATOS_EXPECT_EQ(std::get<1>(shared).size(), 2);
    KRATOS_EXPECT_EQ(std::get<1>(shared)[0], 1);
    KRATOS_EXPECT_EQ(std::get<1>(shared)[1], 1);
    KRATOS_EXPECT_TRUE(std::get<2>(shared).empty());
    KRATOS_EXPECT_TRUE(std::get<5>(shared).empty());
    Clipping::Polygons disconnected_triangles;
    for (const auto& r_record : std::get<4>(shared)) {
        const auto& r_triangle = std::get<1>(r_record);
        disconnected_triangles.emplace_back(r_triangle.begin(), r_triangle.end());
    }
    KRATOS_EXPECT_NEAR(AreaAndMoments(disconnected_triangles)[0], 0.8, 1e-12);
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(
        FixedSolidGapOwnership::Build(r_fluid, disconnected_overlay, {}, 0, 1e-10, false, true, 0.7),
        "no connected admissible parent");
}

KRATOS_TEST_CASE_IN_SUITE(FixedSolidAdaptiveParentAroundObstacleCorner, FluidDynamicsApplicationFastSuite)
{
    Model model;
    auto& r_fluid = model.CreateModelPart("Fluid");
    auto p_properties = r_fluid.CreateNewProperties(1);
    for (std::size_t j = 0; j < 3; ++j) {
        for (std::size_t i = 0; i < 4; ++i)
            r_fluid.CreateNewNode(1 + 4*j + i, static_cast<double>(i), static_cast<double>(j), 0.0);
    }
    r_fluid.CreateNewElement("TimeIntegratedQSVMS2D4N", 1, {1, 2, 6, 5}, p_properties);
    r_fluid.CreateNewElement("TimeIntegratedQSVMS2D4N", 2, {3, 4, 8, 7}, p_properties);
    r_fluid.CreateNewElement("TimeIntegratedQSVMS2D4N", 3, {5, 6, 10, 9}, p_properties);
    r_fluid.CreateNewElement("TimeIntegratedQSVMS2D4N", 4, {6, 7, 11, 10}, p_properties);
    r_fluid.CreateNewElement("TimeIntegratedQSVMS2D4N", 5, {7, 8, 12, 11}, p_properties);
    const Clipping::Polygons solids{{{1.,0.}, {2.,0.}, {2.,1.}, {1.,1.}}};
    FixedSolidPhaseOverlay::PieceMap water{
        {1, {{{0.,0.95}, {1.,0.95}, {1.,1.}, {0.,1.}}}},
        {2, {{{2.,0.7}, {3.,0.7}, {3.,1.}, {2.,1.}}}},
        {3, {{{0.,1.}, {1.,1.}, {1.,1.05}, {0.,1.05}}}},
        {4, {{{1.,1.}, {2.,1.}, {2.,1.05}, {1.,1.05}}}},
        {5, {{{2.,1.}, {3.,1.}, {3.,1.05}, {2.,1.05}}}}};
    FixedSolidPhaseOverlay::PieceMap air{{1, {}}, {2, {}}, {3, {}}, {4, {}}, {5, {}}};
    const FixedSolidPhaseOverlay::Result overlay{water, air,
        {{1,.05}, {2,.3}, {3,.05}, {4,.05}, {5,.05}},
        {{1,.95}, {2,.7}, {3,.95}, {4,.95}, {5,.95}}, 5.0};
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(
        FixedSolidGapOwnership::Build(r_fluid, overlay, solids, 0, 1e-10, false, true, 0.5),
        "no connected admissible parent");
    const auto crossing = FixedSolidGapOwnership::Build(r_fluid, overlay, solids, 0, 1e-10, false, true, 0.5, 0.1);
    KRATOS_EXPECT_EQ(std::get<1>(crossing)[0], 2);
    const Clipping::Point parent_center{2.5, 0.5}, target_point{0., 0.95};
    KRATOS_EXPECT_TRUE(Clipping::SegmentCrossesInterior(parent_center, target_point, solids[0]));
    Clipping::Polygons triangles;
    for (const auto& r_record : std::get<4>(crossing)) {
        const auto& r_triangle = std::get<1>(r_record);
        triangles.emplace_back(r_triangle.begin(), r_triangle.end());
    }
    KRATOS_EXPECT_NEAR(AreaAndMoments(triangles)[0], 0.5, 1e-12);
    // Raising the adaptive minimum leaves only visible, below-minimum support.
    const auto visible = FixedSolidGapOwnership::Build(r_fluid, overlay, solids, 0, 1e-10, false, true, 0.5, 0.4);
    KRATOS_EXPECT_EQ(std::get<1>(visible)[0], 1);
}

KRATOS_TEST_CASE_IN_SUITE(FixedSolidAdaptiveParentOwnsLocalWater, FluidDynamicsApplicationFastSuite)
{
    Model model;
    auto& r_fluid = model.CreateModelPart("Fluid");
    auto p_properties = r_fluid.CreateNewProperties(1);
    for (std::size_t x = 0; x <= 6; ++x) {
        r_fluid.CreateNewNode(x+1, static_cast<double>(x), 0.0, 0.0);
        r_fluid.CreateNewNode(x+8, static_cast<double>(x), 1.0, 0.0);
    }
    for (std::size_t x = 0; x < 6; ++x) {
        const std::size_t element_id = x == 0 ? 3 : (x == 1 ? 2 : (x == 2 ? 1 : x+1));
        r_fluid.CreateNewElement("TimeIntegratedQSVMS2D4N", element_id,
            {x+1, x+2, x+9, x+8}, p_properties);
    }
    // Piece 1 is visited before piece 2 activates its cell as a local parent.
    FixedSolidPhaseOverlay::PieceMap water{
        {1, {{{2.,0.}, {3.,0.}, {3.,0.4}, {2.,0.4}}}},
        {2, {{{1.,0.}, {2.,0.}, {2.,0.05}, {1.,0.05}}}},
        {3, {{{0.,0.}, {1.,0.}, {1.,0.05}, {0.,0.05}}}},
        {4, {{{3.,0.}, {4.,0.}, {4.,0.4}, {3.,0.4}}}},
        {5, {{{4.,0.}, {5.,0.}, {5.,0.4}, {4.,0.4}}}},
        {6, {{{5.,0.}, {6.,0.}, {6.,0.8}, {5.,0.8}}}}};
    FixedSolidPhaseOverlay::PieceMap air{{1, {}}, {2, {}}, {3, {}}, {4, {}}, {5, {}}, {6, {}}};
    const FixedSolidPhaseOverlay::Result overlay{water, air,
        {{1,.4}, {2,.05}, {3,.05}, {4,.4}, {5,.4}, {6,.8}},
        {{1,.6}, {2,.95}, {3,.95}, {4,.6}, {5,.6}, {6,.2}}, 6.0};
    const auto ownership = FixedSolidGapOwnership::Build(r_fluid, overlay, {}, 0, 1e-10, false, true, 0.5, 0.1);
    const auto& r_pieces = std::get<0>(ownership);
    const auto& r_parents = std::get<1>(ownership);
    KRATOS_EXPECT_EQ(r_parents[0], 1);
    KRATOS_EXPECT_EQ(r_parents[1], 1);
    KRATOS_EXPECT_EQ(r_parents[5], 6);
    // The 40% bottom-wall cell owns its local water even when the 80%
    // standard parent is already active. The 5% cell retains the fallback.
    KRATOS_EXPECT_EQ(r_parents[3], 4);
    KRATOS_EXPECT_NE(r_parents[1], 2);
    Clipping::Polygons partition;
    double local_area = 0.0;
    for (const auto& r_record : std::get<4>(ownership)) {
        const auto& r_triangle = std::get<1>(r_record);
        partition.emplace_back(r_triangle.begin(), r_triangle.end());
        if (std::get<0>(r_record) == 1) local_area += Clipping::Area(partition.back());
    }
    KRATOS_EXPECT_NEAR(AreaAndMoments(partition)[0], 2.1, 1e-12);
    KRATOS_EXPECT_TRUE(local_area >= 0.4 - 1e-12);
    KRATOS_EXPECT_EQ(r_pieces.size(), r_parents.size());
}

KRATOS_TEST_CASE_IN_SUITE(FixedSolidGapOwnershipResolvesSharedCutParent, FluidDynamicsApplicationFastSuite)
{
    Model model;
    auto& r_fluid = model.CreateModelPart("Fluid");
    auto p_properties = r_fluid.CreateNewProperties(1);
    for (std::size_t x = 0; x < 4; ++x) {
        r_fluid.CreateNewNode(x+1, static_cast<double>(x), 0.0, 0.0);
        r_fluid.CreateNewNode(x+5, static_cast<double>(x), 1.0, 0.0);
    }
    for (std::size_t x = 0; x < 3; ++x) {
        r_fluid.CreateNewElement("TimeIntegratedQSVMS2D4N", x+1,
            {x+1, x+2, x+6, x+5}, p_properties);
    }
    FixedSolidPhaseOverlay::PieceMap water{
        {1, {{{0.,0.}, {1.,0.}, {1.,1.}, {0.,1.}}}},
        {2, {{{1.,0.}, {1.4,0.}, {1.4,1.}, {1.,1.}},
             {{1.6,0.}, {2.,0.}, {2.,1.}, {1.6,1.}}}},
        {3, {{{2.,0.}, {3.,0.}, {3.,1.}, {2.,1.}}}}};
    FixedSolidPhaseOverlay::PieceMap air{
        {1, {}}, {2, {{{1.4,0.}, {1.6,0.}, {1.6,1.}, {1.4,1.}}}}, {3, {}}};
    const FixedSolidPhaseOverlay::Result overlay{
        water, air, {{1, 1.0}, {2, 0.8}, {3, 1.0}},
        {{1, 0.0}, {2, 0.2}, {3, 0.0}}, 3.0};
    const auto ownership = FixedSolidGapOwnership::Build(r_fluid, overlay, {}, 0, 1e-10, false, true, 0.5);
    const auto& r_pieces = std::get<0>(ownership);
    const auto& r_parents = std::get<1>(ownership);
    KRATOS_EXPECT_EQ(r_pieces.size(), 4);
    KRATOS_EXPECT_EQ(std::get<3>(ownership).size(), 2);
    for (std::size_t i = 0; i < r_pieces.size(); ++i) {
        const auto& r_polygon = std::get<1>(r_pieces[i]);
        const ModelPart::IndexType expected = r_polygon[0][0] < 1.5 ? 1 : 3;
        KRATOS_EXPECT_EQ(r_parents[i], expected);
    }
    Clipping::Polygons partition;
    for (const auto& r_record : std::get<4>(ownership)) {
        const auto& r_triangle = std::get<1>(r_record);
        partition.emplace_back(r_triangle.begin(), r_triangle.end());
    }
    const auto moments = AreaAndMoments(partition);
    KRATOS_EXPECT_NEAR(moments[0], 0.8, 1e-12);
    KRATOS_EXPECT_NEAR(moments[1], 1.2, 1e-12);
    KRATOS_EXPECT_NEAR(moments[2], 0.4, 1e-12);
}

KRATOS_TEST_CASE_IN_SUITE(FixedSolidGapOwnershipManyPiecesShareCutParent, FluidDynamicsApplicationFastSuite)
{
    Model model;
    auto& r_fluid = model.CreateModelPart("Fluid");
    auto p_properties = r_fluid.CreateNewProperties(1);
    for (std::size_t x = 0; x < 4; ++x) {
        r_fluid.CreateNewNode(x+1, static_cast<double>(x), 0.0, 0.0);
        r_fluid.CreateNewNode(x+5, static_cast<double>(x), 1.0, 0.0);
    }
    for (std::size_t x = 0; x < 3; ++x)
        r_fluid.CreateNewElement("TimeIntegratedQSVMS2D4N", x+1, {x+1, x+2, x+6, x+5}, p_properties);
    FixedSolidPhaseOverlay::PieceMap water{
        {1, {{{0.,0.}, {1.,0.}, {1.,1.}, {0.,1.}}}},
        {2, {}},
        {3, {{{2.,0.}, {3.,0.}, {3.,1.}, {2.,1.}}}}};
    constexpr std::size_t subdivisions = 64;
    for (std::size_t j = 0; j < subdivisions; ++j) {
        const double y0 = static_cast<double>(j)/subdivisions;
        const double y1 = static_cast<double>(j+1)/subdivisions;
        water[2].push_back({{1.,y0}, {1.4,y0}, {1.4,y1}, {1.,y1}});
        water[2].push_back({{1.6,y0}, {2.,y0}, {2.,y1}, {1.6,y1}});
    }
    FixedSolidPhaseOverlay::PieceMap air{
        {1, {}}, {2, {{{1.4,0.}, {1.6,0.}, {1.6,1.}, {1.4,1.}}}}, {3, {}}};
    const FixedSolidPhaseOverlay::Result overlay{
        water, air, {{1,1.0}, {2,0.8}, {3,1.0}}, {{1,0.0}, {2,0.2}, {3,0.0}}, 3.0};
    const auto ownership = FixedSolidGapOwnership::Build(r_fluid, overlay, {}, 0, 1e-10,
                                                         false, true, 0.5);
    KRATOS_EXPECT_EQ(std::get<0>(ownership).size(), 2*subdivisions+2);
    for (std::size_t i = 0; i < std::get<0>(ownership).size(); ++i) {
        const auto& r_polygon = std::get<1>(std::get<0>(ownership)[i]);
        KRATOS_EXPECT_EQ(std::get<1>(ownership)[i], r_polygon[0][0] < 1.5 ? 1 : 3);
    }
}

KRATOS_TEST_CASE_IN_SUITE(FixedSolidGapOwnershipAdjacentCompleteAirCell, FluidDynamicsApplicationFastSuite)
{
    Model model;
    auto& r_fluid = model.CreateModelPart("Fluid");
    auto p_properties = r_fluid.CreateNewProperties(1);
    for (std::size_t j = 0; j < 5; ++j) for (std::size_t i = 0; i < 5; ++i) {
        r_fluid.CreateNewNode(5*j+i+1, 0.25*i, 0.25*j, 0.0);
    }
    for (std::size_t j = 0; j < 4; ++j) for (std::size_t i = 0; i < 4; ++i) {
        const std::size_t a = 5*j+i+1;
        r_fluid.CreateNewElement("TimeIntegratedQSVMS2D4N", 4*j+i+1, {a,a+1,a+6,a+5}, p_properties);
    }
    auto& r_level = model.CreateModelPart("Level");
    r_level.AddNodalSolutionStepVariable(DISTANCE);
    auto p_level_properties = r_level.CreateNewProperties(1);
    const std::array<Clipping::Point, 4> points{{{0.0,0.0}, {1.0,0.0}, {1.0,1.0}, {0.0,1.0}}};
    for (std::size_t i = 0; i < points.size(); ++i) {
        auto p_node = r_level.CreateNewNode(i+1, points[i][0], points[i][1], 0.0);
        p_node->FastGetSolutionStepValue(DISTANCE) = points[i][0]-0.4;
    }
    r_level.CreateNewElement("Element2D3N", 1, {1,2,3}, p_level_properties);
    r_level.CreateNewElement("Element2D3N", 2, {1,3,4}, p_level_properties);
    const Clipping::Polygons solids{{{0.75,0.0}, {1.0,0.0}, {1.0,0.25}, {0.75,0.25}}};
    const auto overlay = FixedSolidPhaseOverlay::Build(r_fluid, r_level, solids, 1e-10);
    const auto ownership = FixedSolidGapOwnership::Build(r_fluid, overlay, solids, 1, 1e-10);
    const auto& r_pieces = std::get<0>(ownership);
    const auto& r_parents = std::get<1>(ownership);
    const auto& r_bulk = std::get<3>(ownership);
    KRATOS_EXPECT_TRUE(r_bulk.count(3) > 0);
    KRATOS_EXPECT_FALSE(r_bulk.count(4) > 0);
    bool found_cut_piece = false;
    for (std::size_t i = 0; i < r_pieces.size(); ++i) {
        KRATOS_EXPECT_TRUE(r_bulk.count(r_parents[i]) > 0);
        if (std::get<0>(r_pieces[i]) == 2) {
            found_cut_piece = true;
            KRATOS_EXPECT_EQ(r_parents[i], 3);
        }
        const auto& r_parent = r_fluid.GetElement(r_parents[i]).GetGeometry();
        Clipping::Polygon parent_polygon;
        Clipping::Point center{0.0, 0.0};
        for (const auto& r_node : r_parent) {
            parent_polygon.push_back({r_node.X(), r_node.Y()});
            center[0] += 0.25*r_node.X();
            center[1] += 0.25*r_node.Y();
        }
        KRATOS_EXPECT_FALSE(Clipping::HasPositiveAreaIntersection(parent_polygon, solids[0]));
        for (const auto& r_point : std::get<1>(r_pieces[i])) {
            KRATOS_EXPECT_FALSE(Clipping::SegmentCrossesInterior(center, r_point, solids[0]));
        }
    }
    KRATOS_EXPECT_TRUE(found_cut_piece);
    Clipping::Polygons partition;
    for (const auto id : r_bulk) {
        Clipping::Polygon polygon;
        for (const auto& r_node : r_fluid.GetElement(id).GetGeometry()) polygon.push_back({r_node.X(),r_node.Y()});
        partition.push_back(std::move(polygon));
    }
    for (const auto& r_triangle : std::get<4>(ownership)) {
        const auto& r_vertices = std::get<1>(r_triangle);
        partition.emplace_back(r_vertices.begin(), r_vertices.end());
    }
    const auto moments = AreaAndMoments(partition);
    KRATOS_EXPECT_NEAR(moments[0], 0.5375, 1e-12);
    KRATOS_EXPECT_NEAR(moments[1], 0.3653125, 1e-12);
    KRATOS_EXPECT_NEAR(moments[2], 0.2921875, 1e-12);
    const auto boundary = FixedSolidBoundarySegments::Build(r_fluid, overlay, solids, 1e-10);
    const auto owned_boundary = FixedSolidGapOwnership::AssignBoundaryParents(boundary, ownership, 1, 1e-10);
    double length = 0.0;
    for (const auto& r_record : owned_boundary) {
        KRATOS_EXPECT_TRUE(r_bulk.count(std::get<2>(r_record)) > 0);
        const auto edge = std::get<1>(r_record);
        const auto& r_normal = std::get<6>(r_record);
        KRATOS_EXPECT_TRUE(edge == 2 || edge == 3);
        KRATOS_EXPECT_NEAR(r_normal[0], edge == 3 ? 1.0 : 0.0, 1e-12);
        KRATOS_EXPECT_NEAR(r_normal[1], edge == 2 ? -1.0 : 0.0, 1e-12);
        length += std::get<7>(r_record);
    }
    KRATOS_EXPECT_NEAR(length, 0.5, 1e-12);
    for (const auto& r_connector : std::get<5>(ownership)) {
        KRATOS_EXPECT_TRUE(r_bulk.count(std::get<0>(r_connector)) > 0);
        KRATOS_EXPECT_TRUE(r_bulk.count(std::get<1>(r_connector)) > 0);
        KRATOS_EXPECT_TRUE(std::get<0>(r_connector) != std::get<1>(r_connector));
    }
}

KRATOS_TEST_CASE_IN_SUITE(FixedSolidNoSlipBoundaryQuadratureAndAssembly, FluidDynamicsApplicationFastSuite)
{
    Model model;
    auto& r_part = model.CreateModelPart("Fluid");
    r_part.AddNodalSolutionStepVariable(VELOCITY);
    r_part.AddNodalSolutionStepVariable(PRESSURE);
    r_part.GetProcessInfo()[DOMAIN_SIZE] = 2;
    r_part.GetProcessInfo()[BDF_COEFFICIENTS] = ZeroVector(3);
    auto p_properties = r_part.CreateNewProperties(1);
    p_properties->SetValue(DYNAMIC_VISCOSITY, 1.0);
    p_properties->SetValue(PENALTY_COEFFICIENT, 20.0);
    p_properties->SetValue(CONSTITUTIVE_LAW, Kratos::make_shared<Newtonian2DLaw>());
    r_part.CreateNewNode(1,0.0,0.0,0.0);
    r_part.CreateNewNode(2,1.0,0.0,0.0);
    r_part.CreateNewNode(3,1.0,1.0,0.0);
    r_part.CreateNewNode(4,0.0,1.0,0.0);
    r_part.CreateNewElement("TimeIntegratedQSVMS2D4N", 1, {1,2,3,4}, p_properties);
    auto& r_boundary = r_part.CreateSubModelPart("Boundary");
    using Record = FixedSolidGapOwnership::BoundaryRecord;
    const std::vector<Record> records{{0,1,1,0,{1.2,0.2},{1.2,0.8},{1.0,0.0},0.6}};
    const auto conditions = FixedSolidBoundaryAssembly::BuildNoSlip(r_part, r_boundary, records, 1e-10);
    KRATOS_EXPECT_EQ(conditions.size(), 1);
    auto& r_condition = *conditions[0];
    r_condition.Initialize(r_part.GetProcessInfo());
    double weight = 0.0;
    for (std::size_t i = 0; i < 2; ++i) {
        const auto data = SbmBoundaryIntegrationUtility::CalculateIntegrationPointData(r_condition, i);
        KRATOS_EXPECT_NEAR(data.EvaluationPoint.X(), 1.2, 1e-12);
        KRATOS_EXPECT_NEAR(data.Normal[0], 1.0, 1e-12);
        KRATOS_EXPECT_NEAR(data.Normal[1], 0.0, 1e-12);
        KRATOS_EXPECT_NEAR(sum(data.ShapeFunctions), 1.0, 1e-12);
        KRATOS_EXPECT_NEAR(data.ShapeFunctions[0]+data.ShapeFunctions[3], -0.2, 1e-12);
        weight += data.Weight;
    }
    KRATOS_EXPECT_NEAR(weight, 0.6, 1e-12);
    Matrix lhs;
    Vector rhs;
    r_condition.CalculateLocalSystem(lhs, rhs, r_part.GetProcessInfo());
    KRATOS_EXPECT_NEAR(norm_2(rhs), 0.0, 1e-12);
    KRATOS_EXPECT_GT(norm_frobenius(lhs), 0.0);
    for (auto& r_node : r_part.Nodes()) r_node.FastGetSolutionStepValue(VELOCITY)[0] = 1.0;
    r_condition.CalculateLocalSystem(lhs, rhs, r_part.GetProcessInfo());
    KRATOS_EXPECT_GT(norm_2(rhs), 0.0);
    r_condition.Set(SLIP, true);
    for (auto& r_node : r_part.Nodes()) {
        r_node.FastGetSolutionStepValue(VELOCITY)[0] = 0.0;
        r_node.FastGetSolutionStepValue(VELOCITY)[1] = 1.0;
    }
    r_condition.CalculateLocalSystem(lhs, rhs, r_part.GetProcessInfo());
    KRATOS_EXPECT_NEAR(norm_2(rhs), 0.0, 1e-12);
    for (auto& r_node : r_part.Nodes()) {
        r_node.FastGetSolutionStepValue(VELOCITY)[0] = 1.0;
        r_node.FastGetSolutionStepValue(VELOCITY)[1] = 0.0;
    }
    r_condition.CalculateLocalSystem(lhs, rhs, r_part.GetProcessInfo());
    KRATOS_EXPECT_GT(norm_2(rhs), 0.0);
}

KRATOS_TEST_CASE_IN_SUITE(FixedSolidTwoPhaseInterfaceClippedAtObstacle, FluidDynamicsApplicationFastSuite)
{
    using Ownership = FixedSolidGapOwnership::Result;
    Ownership water, air;
    std::get<0>(water) = {{1,{{0.0,0.0},{0.4,0.0},{0.4,0.5},{0.0,0.5}}},
                          {2,{{0.6,0.0},{1.0,0.0},{1.0,0.5},{0.6,0.5}}}};
    std::get<1>(water) = {1,2};
    std::get<0>(air) = {{3,{{0.0,0.5},{0.4,0.5},{0.4,1.0},{0.0,1.0}}},
                        {4,{{0.6,0.5},{1.0,0.5},{1.0,1.0},{0.6,1.0}}}};
    std::get<1>(air) = {3,4};
    const Clipping::Polygons contour{{{0.0,0.5},{1.0,0.5}}};
    const Clipping::Polygons solids{{{0.4,0.2},{0.6,0.2},{0.6,0.8},{0.4,0.8}}};
    const auto segments = FixedSolidInterfaceAssembly::Prepare(contour,solids,water,air,1e-10);
    KRATOS_EXPECT_EQ(segments.size(), 2);
    double length = 0.0;
    for (const auto& r_segment : segments) {
        const auto& r_ends = std::get<2>(r_segment);
        KRATOS_EXPECT_GT(r_ends[0][0], r_ends[1][0]);
        length += std::hypot(r_ends[1][0]-r_ends[0][0],r_ends[1][1]-r_ends[0][1]);
    }
    KRATOS_EXPECT_NEAR(length,0.8,1e-12);

    Model model;
    auto& r_root = model.CreateModelPart("Fluid");
    r_root.AddNodalSolutionStepVariable(VELOCITY);
    r_root.AddNodalSolutionStepVariable(PRESSURE);
    r_root.AddNodalSolutionStepVariable(ACCELERATION);
    r_root.GetProcessInfo()[BDF_COEFFICIENTS] = ZeroVector(3);
    auto p_material = r_root.CreateNewProperties(1);
    p_material->SetValue(DYNAMIC_VISCOSITY, 1.0);
    auto p_coupling = r_root.CreateNewProperties(2);
    p_coupling->SetValue(PENALTY_COEFFICIENT, 40.0);
    auto& r_water = r_root.CreateSubModelPart("Water");
    auto& r_air = r_root.CreateSubModelPart("Air");
    for (std::size_t k = 0; k < 4; ++k) {
        auto& r_phase = k < 2 ? r_water : r_air;
        const double x0 = k%2 == 0 ? 0.0 : 0.6;
        const double x1 = k%2 == 0 ? 0.4 : 1.0;
        const std::array<Clipping::Point,4> points{{{x0,0.0},{x1,0.0},{x1,1.0},{x0,1.0}}};
        std::vector<ModelPart::IndexType> ids;
        for (std::size_t j = 0; j < 4; ++j) {
            auto p_node = r_phase.CreateNewNode(4*k+j+1, points[j][0], points[j][1], 0.0);
            p_node->AddDof(VELOCITY_X); p_node->AddDof(VELOCITY_Y); p_node->AddDof(PRESSURE);
            ids.push_back(p_node->Id());
        }
        r_phase.CreateNewElement("Element2D4N", k+1, ids, p_material);
    }
    auto& r_interface = r_root.CreateSubModelPart("Interface");
    const auto conditions = FixedSolidInterfaceAssembly::Build(
        r_water,r_air,r_interface,p_coupling,contour,solids,water,air,1e-10);
    KRATOS_EXPECT_EQ(conditions.size(), 2);
    for (const auto& p_condition : conditions) {
        Matrix lhs;
        Vector rhs;
        p_condition->CalculateLocalSystem(lhs,rhs,r_root.GetProcessInfo());
        KRATOS_EXPECT_EQ(lhs.size1(), 24);
        KRATOS_EXPECT_GT(norm_frobenius(lhs), 0.0);
        KRATOS_EXPECT_NEAR(norm_2(rhs), 0.0, 1e-12);
    }
}
} // namespace Kratos::Testing
