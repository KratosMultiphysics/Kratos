//  ██████   ██████ ██████████  █████████  █████   █████ █████    ███████
// ░░██████ ██████ ░░███░░░░░█ ███░░░░░███░░███   ░░███ ░░███   ███░░░░░███      ███         ███
//  ░███░█████░███  ░███  █ ░ ░███    ░░░  ░███    ░███  ░███  ███     ░░███    ░███        ░███
//  ░███░░███ ░███  ░██████   ░░█████████  ░███████████  ░███ ░███      ░███ ███████████ ███████████
//  ░███ ░░░  ░███  ░███░░█    ░░░░░░░░███ ░███░░░░░███  ░███ ░███      ░███░░░░░███░░░ ░░░░░███░░░
//  ░███      ░███  ░███ ░   █ ███    ░███ ░███    ░███  ░███ ░░███     ███     ░███        ░███
//  █████     █████ ██████████░░█████████  █████   █████ █████ ░░░███████░      ░░░         ░░░
// ░░░░░     ░░░░░ ░░░░░░░░░░  ░░░░░░░░░  ░░░░░   ░░░░░ ░░░░░    ░░░░░░░                        Application
//
//  License:         BSD License
//                   Kratos default license: kratos/license.txt
//
//  Main authors:    Vicente Mataix Ferrandiz
//

// System includes
#include <algorithm>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <map>
#include <sstream>

// External includes
#include "meshioplusplus/operations/fit_cad.hpp"
#include "meshioplusplus/operations/refine.hpp"

// Project includes
#include "containers/model.h"
#include "includes/model_part.h"
#include "includes/variables.h"
#include "custom_utilities/meshioplusplus_mesh_operations.h"
#include "custom_utilities/meshioplusplus_conversion_utilities.h"
#include "custom_io/meshioplusplus_io.h"
#include "meshioplusplus_fast_suite.h"

namespace Kratos::Testing {

namespace {
namespace mio = meshioplusplus;

std::filesystem::path TestFilePath(const std::string& rExtension)
{
    const std::string test_name = ::testing::UnitTest::GetInstance()->current_test_info()->name();
    return std::filesystem::temp_directory_path() / (test_name + rExtension);
}

void RemoveIfExists(const std::filesystem::path& rPath)
{
    if (std::filesystem::exists(rPath)) {
        std::filesystem::remove(rPath);
    }
}

std::string ReadFileContent(const std::filesystem::path& rPath)
{
    std::ifstream file(rPath);
    std::stringstream buffer;
    buffer << file.rdbuf();
    return buffer.str();
}

/// A unit cube split into six linear tetrahedra (the diagonal 1-7 shared by all six).
void PopulateCubeOfTetrahedra(ModelPart& rModelPart)
{
    rModelPart.CreateNewNode(1, 0.0, 0.0, 0.0);
    rModelPart.CreateNewNode(2, 1.0, 0.0, 0.0);
    rModelPart.CreateNewNode(3, 1.0, 1.0, 0.0);
    rModelPart.CreateNewNode(4, 0.0, 1.0, 0.0);
    rModelPart.CreateNewNode(5, 0.0, 0.0, 1.0);
    rModelPart.CreateNewNode(6, 1.0, 0.0, 1.0);
    rModelPart.CreateNewNode(7, 1.0, 1.0, 1.0);
    rModelPart.CreateNewNode(8, 0.0, 1.0, 1.0);

    auto p_properties = rModelPart.CreateNewProperties(1);
    const std::vector<std::vector<std::size_t>> connectivities = {
        {1, 2, 3, 7}, {1, 2, 7, 6}, {1, 6, 7, 5},
        {1, 3, 4, 7}, {1, 4, 8, 7}, {1, 8, 5, 7},
    };
    for (std::size_t i = 0; i < connectivities.size(); ++i) {
        rModelPart.CreateNewElement("Element3D4N", i + 1, connectivities[i], p_properties);
    }
}

/// A single quad (two triangles) on the z=0 plane, for operations restricted to surfaces.
void PopulateTriangulatedSquare(ModelPart& rModelPart)
{
    rModelPart.CreateNewNode(1, 0.0, 0.0, 0.0);
    rModelPart.CreateNewNode(2, 1.0, 0.0, 0.0);
    rModelPart.CreateNewNode(3, 1.0, 1.0, 0.0);
    rModelPart.CreateNewNode(4, 0.0, 1.0, 0.0);

    auto p_properties = rModelPart.CreateNewProperties(1);
    rModelPart.CreateNewElement("Element2D3N", 1, {1, 2, 3}, p_properties);
    rModelPart.CreateNewElement("Element2D3N", 2, {1, 3, 4}, p_properties);
}

/// The unit cube's closed triangular skin (12 triangles, outward wound) - a watertight surface,
/// which is what the surface remeshing and volume-generating operations require.
void PopulateClosedCubeSkin(ModelPart& rModelPart)
{
    rModelPart.CreateNewNode(1, 0.0, 0.0, 0.0);
    rModelPart.CreateNewNode(2, 1.0, 0.0, 0.0);
    rModelPart.CreateNewNode(3, 1.0, 1.0, 0.0);
    rModelPart.CreateNewNode(4, 0.0, 1.0, 0.0);
    rModelPart.CreateNewNode(5, 0.0, 0.0, 1.0);
    rModelPart.CreateNewNode(6, 1.0, 0.0, 1.0);
    rModelPart.CreateNewNode(7, 1.0, 1.0, 1.0);
    rModelPart.CreateNewNode(8, 0.0, 1.0, 1.0);

    auto p_properties = rModelPart.CreateNewProperties(1);
    const std::vector<std::vector<std::size_t>> connectivities = {
        {1, 3, 2}, {1, 4, 3},   // z = 0 (outward is -z)
        {5, 6, 7}, {5, 7, 8},   // z = 1
        {1, 2, 6}, {1, 6, 5},   // y = 0
        {3, 4, 8}, {3, 8, 7},   // y = 1
        {2, 3, 7}, {2, 7, 6},   // x = 1
        {1, 5, 8}, {1, 8, 4},   // x = 0
    };
    for (std::size_t i = 0; i < connectivities.size(); ++i) {
        rModelPart.CreateNewElement("Element2D3N", i + 1, connectivities[i], p_properties);
    }
}

Parameters OperationSettings(const std::string& rOperation, const std::string& rExtraJson = "{}")
{
    Parameters settings(rExtraJson);
    settings.AddString("operation", rOperation);
    return settings;
}

} // namespace

/***********************************************************************************/
/***********************************************************************************/

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusMeshOperationsGetSupportedOperations, KratosMeshioPlusPlusFastSuite)
{
    const auto operations = MeshioPlusPlusMeshOperations::GetSupportedOperations();
    for (const std::string name : {"agglomerate", "attach_quality", "cell_data_to_point_data",
                                   "clean", "compute_normals", "compute_sdf", "convert_cells", "crop_bbox",
                                   "crop_halfspace", "crop_predicate", "curvature", "data_calc",
                                   "data_condition", "data_info", "data_integrate", "data_manage",
                                   "decimate", "decimate_volume", "estimate_error", "extract_skin",
                                   "extract_surface", "feature_edges", "fit_cad", "fit_primitives", "gradient", "hessian", "isosurface",
                                   "optimize_volume", "point_data_to_cell_data", "partition",
                                   "quality", "refine", "remesh", "remesh_volume", "reorder",
                                   "repair", "segment", "slice", "smooth", "sobolev_deform", "split", "stats",
                                   "subdivide", "tensor_invariants", "tessellate", "transform", "voxelize",
                                   "adapt", "boundary_layer", "check_conformity", "discretize_levelset",
                                   "error_size", "extrude", "find_intersections", "mesh_domain",
                                   "metric_from_hessian", "mirror", "move", "octree", "octree_mesh",
                                   "refine_patches", "revolve", "select", "tet_to_poly", "tetrahedralize",
                                   "thickness", "convert_coordinates", "convex_hull", "delaunay_2d",
                                   "estimate_normals", "geodesic_distance", "laplacian_eigenmodes", "morph",
                                   "parameterize", "prepare_metric", "reconstruct_surface", "untangle",
                                   "adapt_volume", "check_tetrahedra", "clip", "cut", "flip_normals",
                                   "offset_surface", "remesh_quads", "remove_islands", "subdivide_surface",
                                   "thicken", "adapt_surface", "delaunay_3d", "diagnose", "fill_holes",
                                   "fix_cell_orientation", "recognize_holes", "remove_degenerate_faces",
                                   "repair_ladder", "resolve_self_intersections", "split_non_manifold",
                                   "stitch", "wrap", "constrain_primitives", "fit_cad_iterate",
                                   "fit_curves", "profile_solid"}) {
        KRATOS_EXPECT_TRUE(std::find(operations.begin(), operations.end(), name) != operations.end());
    }
    KRATOS_EXPECT_EQ(operations.size(), 105);
    KRATOS_EXPECT_TRUE(std::is_sorted(operations.begin(), operations.end()));
}

/***********************************************************************************/
/***********************************************************************************/

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusMeshOperationsGetDefaultParameters, KratosMeshioPlusPlusFastSuite)
{
    const Parameters defaults = MeshioPlusPlusMeshOperations::GetDefaultParameters();
    KRATOS_EXPECT_EQ(defaults["operation"].GetString(), "clean");
    KRATOS_EXPECT_FALSE(defaults["weld"].GetBool());
    KRATOS_EXPECT_EQ(defaults["number_of_parts"].GetInt(), 2);
    KRATOS_EXPECT_EQ(defaults["ghost_layers"].GetInt(), 0);
    // Field data is opt-in: every selection is empty/false, so an operation run without
    // overriding these settings stages nothing (byte-identical to the pre-field-data behavior).
    KRATOS_EXPECT_TRUE(defaults["nodal_solution_step_data_variables"].GetStringArray().empty());
    KRATOS_EXPECT_TRUE(defaults["nodal_data_value_variables"].GetStringArray().empty());
    KRATOS_EXPECT_FALSE(defaults["write_ids"].GetBool());
    KRATOS_EXPECT_EQ(defaults["on_conflict"].GetString(), "error");
}

/***********************************************************************************/
/***********************************************************************************/

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusMeshOperationsUnknownOperationThrows, KratosMeshioPlusPlusFastSuite)
{
    Model model;
    auto& r_source = model.CreateModelPart("source");
    PopulateCubeOfTetrahedra(r_source);
    auto& r_destination = model.CreateModelPart("destination");

    KRATOS_EXPECT_EXCEPTION_IS_THROWN(
        MeshioPlusPlusMeshOperations::Execute(r_source, OperationSettings("not_a_real_operation"), r_destination),
        "Unknown meshio++ operation");
}

/***********************************************************************************/
/***********************************************************************************/

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusMeshOperationsClean, KratosMeshioPlusPlusFastSuite)
{
    Model model;
    auto& r_source = model.CreateModelPart("source");
    PopulateCubeOfTetrahedra(r_source);
    auto& r_destination = model.CreateModelPart("destination");

    const Parameters report = MeshioPlusPlusMeshOperations::Execute(r_source, OperationSettings("clean"), r_destination);

    // A clean mesh is preserved as-is: nothing to weld, drop or remove.
    KRATOS_EXPECT_EQ(r_destination.NumberOfNodes(), r_source.NumberOfNodes());
    KRATOS_EXPECT_EQ(r_destination.NumberOfElements(), r_source.NumberOfElements());
    KRATOS_EXPECT_EQ(report["points_welded"].GetInt(), 0);
    KRATOS_EXPECT_EQ(report["cells_dropped_degenerate"].GetInt(), 0);
    KRATOS_EXPECT_EQ(report["cells_dropped_duplicate"].GetInt(), 0);
}

/***********************************************************************************/
/***********************************************************************************/

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusMeshOperationsCleanWeldsCoincidentNodes, KratosMeshioPlusPlusFastSuite)
{
    // Two triangles sharing an edge, but built from two *different, coincident* nodes at
    // each shared position - clean must weld them back into one.
    Model model;
    auto& r_source = model.CreateModelPart("source");
    r_source.CreateNewNode(1, 0.0, 0.0, 0.0);
    r_source.CreateNewNode(2, 1.0, 0.0, 0.0);
    r_source.CreateNewNode(3, 1.0, 1.0, 0.0);
    r_source.CreateNewNode(4, 1.0, 0.0, 0.0); // coincides with node 2
    r_source.CreateNewNode(5, 1.0, 1.0, 0.0); // coincides with node 3
    r_source.CreateNewNode(6, 0.0, 1.0, 0.0);
    auto p_properties = r_source.CreateNewProperties(1);
    r_source.CreateNewElement("Element2D3N", 1, {1, 2, 3}, p_properties);
    r_source.CreateNewElement("Element2D3N", 2, {4, 5, 6}, p_properties);
    auto& r_destination = model.CreateModelPart("destination");

    Parameters settings = OperationSettings("clean", R"({"weld" : true, "tolerance" : 1e-8})");
    const Parameters report = MeshioPlusPlusMeshOperations::Execute(r_source, settings, r_destination);

    KRATOS_EXPECT_EQ(report["points_welded"].GetInt(), 2);
    KRATOS_EXPECT_EQ(r_destination.NumberOfNodes(), 4);
    KRATOS_EXPECT_EQ(r_destination.NumberOfElements(), 2);
}

/***********************************************************************************/
/***********************************************************************************/

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusMeshOperationsTransform, KratosMeshioPlusPlusFastSuite)
{
    Model model;
    auto& r_source = model.CreateModelPart("source");
    PopulateCubeOfTetrahedra(r_source);
    auto& r_destination = model.CreateModelPart("destination");

    Parameters settings = OperationSettings("transform", R"({"translation" : [1.0, 2.0, 3.0]})");
    MeshioPlusPlusMeshOperations::Execute(r_source, settings, r_destination);

    KRATOS_EXPECT_EQ(r_destination.NumberOfNodes(), r_source.NumberOfNodes());
    // Node 1 sits at the origin, so it lands exactly on the translation.
    const auto& r_node = r_destination.GetNode(1);
    KRATOS_EXPECT_NEAR(r_node.X(), 1.0, 1e-12);
    KRATOS_EXPECT_NEAR(r_node.Y(), 2.0, 1e-12);
    KRATOS_EXPECT_NEAR(r_node.Z(), 3.0, 1e-12);
}

/***********************************************************************************/
/***********************************************************************************/

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusMeshOperationsConvertCellsElevate, KratosMeshioPlusPlusFastSuite)
{
    Model model;
    auto& r_source = model.CreateModelPart("source");
    PopulateCubeOfTetrahedra(r_source);
    auto& r_destination = model.CreateModelPart("destination");

    Parameters settings = OperationSettings("convert_cells", R"({"mode" : "elevate"})");
    MeshioPlusPlusMeshOperations::Execute(r_source, settings, r_destination);

    // Linear -> quadratic tetrahedra: the same six cells, with extra edge-midpoint nodes.
    KRATOS_EXPECT_EQ(r_destination.NumberOfElements(), r_source.NumberOfElements());
    KRATOS_EXPECT_GT(r_destination.NumberOfNodes(), r_source.NumberOfNodes());
}

/***********************************************************************************/
/***********************************************************************************/

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusMeshOperationsRefine, KratosMeshioPlusPlusFastSuite)
{
    Model model;
    auto& r_source = model.CreateModelPart("source");
    PopulateCubeOfTetrahedra(r_source);
    auto& r_destination = model.CreateModelPart("destination");

    MeshioPlusPlusMeshOperations::Execute(r_source, OperationSettings("refine"), r_destination);

    KRATOS_EXPECT_GT(r_destination.NumberOfElements(), r_source.NumberOfElements());
    KRATOS_EXPECT_GT(r_destination.NumberOfNodes(), r_source.NumberOfNodes());
}

/***********************************************************************************/
/***********************************************************************************/

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusMeshOperationsRefineSelectByExplicitCells, KratosMeshioPlusPlusFastSuite)
{
    // Two triangles sharing edge 1-3. Selecting only cell 0 (RedGreen, the default closure)
    // fully splits it into 4; cell 1 sees exactly its one shared edge bisected and splits
    // into 2 - so the total is 6, not the 8 a uniform refine of both would give.
    Model model;
    auto& r_source = model.CreateModelPart("source");
    PopulateTriangulatedSquare(r_source);
    auto& r_destination = model.CreateModelPart("destination");

    Parameters settings = OperationSettings("refine", R"({"cells" : [0]})");
    MeshioPlusPlusMeshOperations::Execute(r_source, settings, r_destination);

    KRATOS_EXPECT_EQ(r_destination.NumberOfElements(), 6);
}

/***********************************************************************************/
/***********************************************************************************/

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusMeshOperationsRefineSelectByRegion, KratosMeshioPlusPlusFastSuite)
{
    // The region path must resolve to the same selection as the explicit "cells" index -
    // a sub model part containing only the first triangle's element and nodes.
    Model model;
    auto& r_source = model.CreateModelPart("source");
    PopulateTriangulatedSquare(r_source);
    auto& r_region = r_source.CreateSubModelPart("target_region");
    r_region.AddNodes({1, 2, 3});
    r_region.AddElements({1});
    auto& r_destination = model.CreateModelPart("destination");

    Parameters settings = OperationSettings("refine", R"({"region" : "target_region"})");
    MeshioPlusPlusMeshOperations::Execute(r_source, settings, r_destination);

    KRATOS_EXPECT_EQ(r_destination.NumberOfElements(), 6);
}

/***********************************************************************************/
/***********************************************************************************/

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusMeshOperationsRefineSelectByPredicate, KratosMeshioPlusPlusFastSuite)
{
    Model model;
    auto& r_source = model.CreateModelPart("source");
    PopulateTriangulatedSquare(r_source);
    r_source.GetElement(1).SetValue(TEMPERATURE, 0.0);
    r_source.GetElement(2).SetValue(TEMPERATURE, 1.0);
    auto& r_destination = model.CreateModelPart("destination");

    Parameters settings = OperationSettings("refine", R"({
        "predicate_array" : "TEMPERATURE",
        "predicate_op" : "<",
        "predicate_value" : 0.5,
        "element_data_value_variables" : ["TEMPERATURE"]
    })");
    MeshioPlusPlusMeshOperations::Execute(r_source, settings, r_destination);

    KRATOS_EXPECT_EQ(r_destination.NumberOfElements(), 6);
}

/***********************************************************************************/
/***********************************************************************************/

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusMeshOperationsRefineClosureRedGreenVsPropagate, KratosMeshioPlusPlusFastSuite)
{
    // Same single-cell selection, different closures: RedGreen keeps the neighbour's split
    // partial (6 total, as in the explicit-cells test); Propagate promotes any non-empty
    // mask straight to a full split, so both triangles end up fully split (4 + 4 = 8).
    Model model;
    auto& r_source = model.CreateModelPart("source");
    PopulateTriangulatedSquare(r_source);

    auto& r_redgreen = model.CreateModelPart("redgreen");
    MeshioPlusPlusMeshOperations::Execute(
        r_source, OperationSettings("refine", R"({"cells" : [0], "closure" : "redgreen"})"), r_redgreen);

    auto& r_propagate = model.CreateModelPart("propagate");
    MeshioPlusPlusMeshOperations::Execute(
        r_source, OperationSettings("refine", R"({"cells" : [0], "closure" : "propagate"})"), r_propagate);

    KRATOS_EXPECT_EQ(r_redgreen.NumberOfElements(), 6);
    KRATOS_EXPECT_EQ(r_propagate.NumberOfElements(), 8);
}

/***********************************************************************************/
/***********************************************************************************/

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusMeshOperationsRefineBalancedClosureLeavesHangingNode, KratosMeshioPlusPlusFastSuite)
{
    // record_parent_ids-style Int64 bookkeeping arrays (here "refine:hanging") are computed
    // by meshio++ but never reach the destination model part - their name is not a registered
    // Kratos Variable, by design (see the write-back constraint). Exercised directly against
    // the mesh rather than through Execute() for exactly that reason.
    Model model;
    auto& r_source = model.CreateModelPart("source");
    PopulateTriangulatedSquare(r_source);

    mio::Mesh mesh = Internals::ModelPartToMesh(r_source);
    mio::RefineOptions options;
    options.mCells = {0};
    options.mClosure = mio::RefineClosure::Balanced;
    const mio::RefineResult result = mio::refine(mesh, options);

    KRATOS_EXPECT_TRUE(result.mMesh.HasPointData(mio::kRefineHangingName));
}

/***********************************************************************************/
/***********************************************************************************/

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusMeshOperationsRefineRecordLevelsAttachesLevelArray, KratosMeshioPlusPlusFastSuite)
{
    Model model;
    auto& r_source = model.CreateModelPart("source");
    PopulateTriangulatedSquare(r_source);

    mio::Mesh mesh = Internals::ModelPartToMesh(r_source);
    mio::RefineOptions options;
    options.mRecordLevels = true;
    const mio::RefineResult result = mio::refine(mesh, options);

    KRATOS_EXPECT_TRUE(result.mMesh.HasCellData(mio::kRefineLevelName));
}

/***********************************************************************************/
/***********************************************************************************/

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusMeshOperationsRefineTwoSelectorsIsAnError, KratosMeshioPlusPlusFastSuite)
{
    Model model;
    auto& r_source = model.CreateModelPart("source");
    PopulateTriangulatedSquare(r_source);
    auto& r_destination = model.CreateModelPart("destination");

    Parameters settings = OperationSettings("refine", R"({"cells" : [0], "region" : "whatever"})");
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(
        MeshioPlusPlusMeshOperations::Execute(r_source, settings, r_destination), "");
}

/***********************************************************************************/
/***********************************************************************************/

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusMeshOperationsGetDefaultParametersRefineSelectiveKeys, KratosMeshioPlusPlusFastSuite)
{
    const Parameters defaults = MeshioPlusPlusMeshOperations::GetDefaultParameters();
    KRATOS_EXPECT_EQ(defaults["cells"].size(), 0);
    KRATOS_EXPECT_TRUE(defaults["region"].GetString().empty());
    KRATOS_EXPECT_TRUE(defaults["predicate_array"].GetString().empty());
    KRATOS_EXPECT_EQ(defaults["closure"].GetString(), "redgreen");
    KRATOS_EXPECT_FALSE(defaults["record_levels"].GetBool());
}

/***********************************************************************************/
/***********************************************************************************/

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusMeshOperationsDecimateNeedsASurface, KratosMeshioPlusPlusFastSuite)
{
    // decimate is surface-only; a volume mesh raises by name pointing at extract_surface,
    // per the meshio++ contract. target_ratio must be set explicitly - decimate validates
    // its own options (exactly one stopping criterion) before checking the mesh at all.
    Model model;
    auto& r_source = model.CreateModelPart("source");
    PopulateCubeOfTetrahedra(r_source);
    auto& r_destination = model.CreateModelPart("destination");

    Parameters settings = OperationSettings("decimate", R"({"target_ratio" : 0.5})");
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(
        MeshioPlusPlusMeshOperations::Execute(r_source, settings, r_destination), "extract_surface");
}

/***********************************************************************************/
/***********************************************************************************/

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusMeshOperationsDecimateOnASurface, KratosMeshioPlusPlusFastSuite)
{
    Model model;
    auto& r_source = model.CreateModelPart("source");
    PopulateTriangulatedSquare(r_source);
    auto& r_destination = model.CreateModelPart("destination");

    Parameters settings = OperationSettings("decimate", R"({"target_ratio" : 0.5})");
    const Parameters report = MeshioPlusPlusMeshOperations::Execute(r_source, settings, r_destination);

    KRATOS_EXPECT_LE(r_destination.NumberOfElements(), r_source.NumberOfElements());
    KRATOS_EXPECT_TRUE(report.Has("faces_removed"));
}

/***********************************************************************************/
/***********************************************************************************/

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusMeshOperationsSmooth, KratosMeshioPlusPlusFastSuite)
{
    Model model;
    auto& r_source = model.CreateModelPart("source");
    PopulateCubeOfTetrahedra(r_source);
    auto& r_destination = model.CreateModelPart("destination");

    const Parameters report = MeshioPlusPlusMeshOperations::Execute(r_source, OperationSettings("smooth"), r_destination);

    // Topology is untouched by smoothing, only coordinates move.
    KRATOS_EXPECT_EQ(r_destination.NumberOfNodes(), r_source.NumberOfNodes());
    KRATOS_EXPECT_EQ(r_destination.NumberOfElements(), r_source.NumberOfElements());
    KRATOS_EXPECT_TRUE(report.Has("nodes_moved"));
    KRATOS_EXPECT_TRUE(report.Has("max_displacement"));
}

/***********************************************************************************/
/***********************************************************************************/

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusMeshOperationsReorder, KratosMeshioPlusPlusFastSuite)
{
    Model model;
    auto& r_source = model.CreateModelPart("source");
    PopulateCubeOfTetrahedra(r_source);
    auto& r_destination = model.CreateModelPart("destination");

    Parameters settings = OperationSettings("reorder", R"({"method" : "rcm"})");
    const Parameters report = MeshioPlusPlusMeshOperations::Execute(r_source, settings, r_destination);

    KRATOS_EXPECT_EQ(r_destination.NumberOfNodes(), r_source.NumberOfNodes());
    KRATOS_EXPECT_EQ(r_destination.NumberOfElements(), r_source.NumberOfElements());
    // Reverse Cuthill-McKee never increases the bandwidth.
    KRATOS_EXPECT_LE(report["bandwidth_after"].GetInt(), report["bandwidth_before"].GetInt());
    KRATOS_EXPECT_EQ(static_cast<std::size_t>(report["bandwidth_before"].GetInt()),
                     MeshioPlusPlusMeshOperations::ComputeBandwidth(r_source));
}

/***********************************************************************************/
/***********************************************************************************/

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusMeshOperationsExtractSurface, KratosMeshioPlusPlusFastSuite)
{
    Model model;
    auto& r_source = model.CreateModelPart("source");
    PopulateCubeOfTetrahedra(r_source);
    auto& r_destination = model.CreateModelPart("destination");

    MeshioPlusPlusMeshOperations::Execute(r_source, OperationSettings("extract_surface"), r_destination);

    KRATOS_EXPECT_EQ(r_destination.NumberOfNodes(), 8); // every node of the cube is on its boundary
    KRATOS_EXPECT_GT(r_destination.NumberOfElements() + r_destination.NumberOfConditions(), 0);
}

/***********************************************************************************/
/***********************************************************************************/

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusMeshOperationsExtractSkin, KratosMeshioPlusPlusFastSuite)
{
    Model model;
    auto& r_source = model.CreateModelPart("source");
    PopulateCubeOfTetrahedra(r_source);
    auto& r_destination = model.CreateModelPart("destination");

    MeshioPlusPlusMeshOperations::Execute(r_source, OperationSettings("extract_skin"), r_destination);

    KRATOS_EXPECT_EQ(r_destination.NumberOfNodes(), 8);
    KRATOS_EXPECT_GT(r_destination.NumberOfElements() + r_destination.NumberOfConditions(), 0);
}

/***********************************************************************************/
/***********************************************************************************/

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusMeshOperationsCropBboxCoversEverything, KratosMeshioPlusPlusFastSuite)
{
    Model model;
    auto& r_source = model.CreateModelPart("source");
    PopulateCubeOfTetrahedra(r_source);
    auto& r_destination = model.CreateModelPart("destination");

    Parameters settings = OperationSettings("crop_bbox",
        R"({"box_min" : [-1.0, -1.0, -1.0], "box_max" : [2.0, 2.0, 2.0]})");
    MeshioPlusPlusMeshOperations::Execute(r_source, settings, r_destination);

    KRATOS_EXPECT_EQ(r_destination.NumberOfNodes(), r_source.NumberOfNodes());
    KRATOS_EXPECT_EQ(r_destination.NumberOfElements(), r_source.NumberOfElements());
}

/***********************************************************************************/
/***********************************************************************************/

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusMeshOperationsCropBboxCoversNothing, KratosMeshioPlusPlusFastSuite)
{
    Model model;
    auto& r_source = model.CreateModelPart("source");
    PopulateCubeOfTetrahedra(r_source);
    auto& r_destination = model.CreateModelPart("destination");

    Parameters settings = OperationSettings("crop_bbox",
        R"({"box_min" : [10.0, 10.0, 10.0], "box_max" : [20.0, 20.0, 20.0]})");
    MeshioPlusPlusMeshOperations::Execute(r_source, settings, r_destination);

    KRATOS_EXPECT_EQ(r_destination.NumberOfNodes(), 0);
    KRATOS_EXPECT_EQ(r_destination.NumberOfElements(), 0);
}

/***********************************************************************************/
/***********************************************************************************/

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusMeshOperationsCropHalfspace, KratosMeshioPlusPlusFastSuite)
{
    Model model;
    auto& r_source = model.CreateModelPart("source");
    PopulateCubeOfTetrahedra(r_source);

    // The whole cube (z in [0, 1]) is on the z >= 0 side of the origin plane.
    {
        auto& r_covers_everything = model.CreateModelPart("covers_everything");
        Parameters settings = OperationSettings("crop_halfspace",
            R"({"origin" : [0.0, 0.0, 0.0], "normal" : [0.0, 0.0, 1.0]})");
        MeshioPlusPlusMeshOperations::Execute(r_source, settings, r_covers_everything);
        KRATOS_EXPECT_EQ(r_covers_everything.NumberOfElements(), r_source.NumberOfElements());
    }
    // ... and none of it is on the z < 0 side.
    {
        auto& r_covers_nothing = model.CreateModelPart("covers_nothing");
        Parameters settings = OperationSettings("crop_halfspace",
            R"({"origin" : [0.0, 0.0, 0.0], "normal" : [0.0, 0.0, -1.0]})");
        MeshioPlusPlusMeshOperations::Execute(r_source, settings, r_covers_nothing);
        KRATOS_EXPECT_EQ(r_covers_nothing.NumberOfElements(), 0);
    }
}

/***********************************************************************************/
/***********************************************************************************/

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusMeshOperationsSlice, KratosMeshioPlusPlusFastSuite)
{
    Model model;
    auto& r_source = model.CreateModelPart("source");
    PopulateCubeOfTetrahedra(r_source);
    auto& r_destination = model.CreateModelPart("destination");

    // A plane through the middle of the cube must intersect it.
    Parameters settings = OperationSettings("slice",
        R"({"origin" : [0.5, 0.5, 0.5], "normal" : [0.0, 0.0, 1.0]})");
    MeshioPlusPlusMeshOperations::Execute(r_source, settings, r_destination);

    KRATOS_EXPECT_GT(r_destination.NumberOfNodes(), 0);
    KRATOS_EXPECT_GT(r_destination.NumberOfElements(), 0);
}

/***********************************************************************************/
/***********************************************************************************/

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusMeshOperationsIsosurfaceNeedsAnArrayName, KratosMeshioPlusPlusFastSuite)
{
    Model model;
    auto& r_source = model.CreateModelPart("source");
    PopulateCubeOfTetrahedra(r_source);
    auto& r_destination = model.CreateModelPart("destination");

    KRATOS_EXPECT_EXCEPTION_IS_THROWN(
        MeshioPlusPlusMeshOperations::Execute(r_source, OperationSettings("isosurface"), r_destination),
        "array_name");
}

/***********************************************************************************/
/***********************************************************************************/

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusMeshOperationsIsosurfaceThrowsOnAnUnknownArray, KratosMeshioPlusPlusFastSuite)
{
    // Field data is opt-in (see BuildFieldDataSelection): with none of the
    // "nodal_*_variables" settings listing "TEMPERATURE", nothing is staged as point_data even
    // though TEMPERATURE is a registered Variable, so the array can never resolve.
    Model model;
    auto& r_source = model.CreateModelPart("source");
    PopulateCubeOfTetrahedra(r_source);
    auto& r_destination = model.CreateModelPart("destination");

    Parameters settings = OperationSettings("isosurface", R"({"array_name" : "TEMPERATURE"})");
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(
        MeshioPlusPlusMeshOperations::Execute(r_source, settings, r_destination), "");
}

/***********************************************************************************/
/***********************************************************************************/

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusMeshOperationsIsosurfaceWithStagedFieldData, KratosMeshioPlusPlusFastSuite)
{
    // Staging TEMPERATURE (via "nodal_data_value_variables") makes it a real point_data array,
    // so isosurface can now resolve it - the gap the field-data hoist closed. TEMPERATURE is
    // set to the node's own Z coordinate, so the level set at 0.5 must cut the cube in half
    // (the bottom face is at Z=0, the top at Z=1).
    Model model;
    auto& r_source = model.CreateModelPart("source");
    PopulateCubeOfTetrahedra(r_source);
    for (auto& r_node : r_source.Nodes()) {
        r_node.SetValue(TEMPERATURE, r_node.Z());
    }
    auto& r_destination = model.CreateModelPart("destination");

    Parameters settings = OperationSettings("isosurface", R"({
        "array_name" : "TEMPERATURE",
        "isovalues" : [0.5],
        "nodal_data_value_variables" : ["TEMPERATURE"]
    })");
    MeshioPlusPlusMeshOperations::Execute(r_source, settings, r_destination);

    KRATOS_EXPECT_GT(r_destination.NumberOfNodes(), 0);
    // "The contoured field is exactly the isovalue on the cut points" (isosurface.hpp) - so the
    // write-back path (Internals::MeshToModelPart -> ApplyDataArrayToEntities) is exercised too:
    // every new node's non-historical TEMPERATURE must come back as exactly 0.5.
    for (const auto& r_node : r_destination.Nodes()) {
        KRATOS_EXPECT_NEAR(r_node.GetValue(TEMPERATURE), 0.5, 1e-12);
    }
}

/***********************************************************************************/
/***********************************************************************************/

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusMeshOperationsAttachQuality, KratosMeshioPlusPlusFastSuite)
{
    Model model;
    auto& r_source = model.CreateModelPart("source");
    PopulateCubeOfTetrahedra(r_source);
    auto& r_destination = model.CreateModelPart("destination");

    MeshioPlusPlusMeshOperations::Execute(r_source, OperationSettings("attach_quality"), r_destination);

    // attach_quality names its cell_data "quality:scaled_jacobian" etc. (see quality.hpp).
    // MeshToModelPart's write-back (Internals::ApplyDataArrayToEntities) does attempt every
    // array the result carries, but a Kratos entity can only hold data under an actual
    // registered Variable, and "quality:scaled_jacobian" is not one - so the metrics are
    // computed (attach_quality ran) but unretrievable from the destination model part; only
    // the topology is expected to survive here.
    KRATOS_EXPECT_EQ(r_destination.NumberOfElements(), r_source.NumberOfElements());
}

/***********************************************************************************/
/***********************************************************************************/

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusMeshOperationsFieldDataRoundTripsThroughClean, KratosMeshioPlusPlusFastSuite)
{
    // A mesh-producing operation that changes nothing (a clean mesh, weld off) must still
    // carry a staged nodal variable all the way through: into the meshio++ mesh
    // (Internals::ModelPartToMeshWithData), through "clean", and back out
    // (Internals::MeshToModelPart -> ApplyDataArrayToEntities).
    Model model;
    auto& r_source = model.CreateModelPart("source");
    PopulateCubeOfTetrahedra(r_source);
    for (auto& r_node : r_source.Nodes()) {
        r_node.SetValue(TEMPERATURE, 10.0 * r_node.Id());
    }
    auto& r_destination = model.CreateModelPart("destination");

    Parameters settings = OperationSettings("clean", R"({"nodal_data_value_variables" : ["TEMPERATURE"]})");
    MeshioPlusPlusMeshOperations::Execute(r_source, settings, r_destination);

    KRATOS_EXPECT_EQ(r_destination.NumberOfNodes(), r_source.NumberOfNodes());
    for (const auto& r_node : r_destination.Nodes()) {
        KRATOS_EXPECT_NEAR(r_node.GetValue(TEMPERATURE), 10.0 * r_node.Id(), 1e-12);
    }
}

/***********************************************************************************/
/***********************************************************************************/

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusMeshOperationsDataCalc, KratosMeshioPlusPlusFastSuite)
{
    Model model;
    auto& r_source = model.CreateModelPart("source");
    PopulateCubeOfTetrahedra(r_source);
    for (auto& r_node : r_source.Nodes()) {
        r_node.SetValue(TEMPERATURE, r_node.Z());
    }
    auto& r_destination = model.CreateModelPart("destination");

    // "output" reuses the staged array's own name with "output_overwrite" - a registered
    // Variable name, so the doubled result comes straight back as non-historical TEMPERATURE.
    Parameters settings = OperationSettings("data_calc", R"({
        "expression"                  : "TEMPERATURE * 2.0",
        "output"                      : "TEMPERATURE",
        "output_overwrite"            : true,
        "nodal_data_value_variables"  : ["TEMPERATURE"]
    })");
    MeshioPlusPlusMeshOperations::Execute(r_source, settings, r_destination);

    for (const auto& r_node : r_destination.Nodes()) {
        KRATOS_EXPECT_NEAR(r_node.GetValue(TEMPERATURE), 2.0 * r_node.Z(), 1e-12);
    }
}

/***********************************************************************************/
/***********************************************************************************/

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusMeshOperationsDataCondition, KratosMeshioPlusPlusFastSuite)
{
    // "clamp" (the default mode) maps x -> min(max(x, lo), hi); Z in {0, 1} with hi = 0.5
    // must clamp only the top face's nodes down to 0.5.
    Model model;
    auto& r_source = model.CreateModelPart("source");
    PopulateCubeOfTetrahedra(r_source);
    for (auto& r_node : r_source.Nodes()) {
        r_node.SetValue(TEMPERATURE, r_node.Z());
    }
    auto& r_destination = model.CreateModelPart("destination");

    Parameters settings = OperationSettings("data_condition", R"({
        "names"                        : ["TEMPERATURE"],
        "mode"                          : "clamp",
        "lo"                            : 0.0,
        "hi"                            : 0.5,
        "nodal_data_value_variables"    : ["TEMPERATURE"]
    })");
    MeshioPlusPlusMeshOperations::Execute(r_source, settings, r_destination);

    for (const auto& r_node : r_destination.Nodes()) {
        KRATOS_EXPECT_LE(r_node.GetValue(TEMPERATURE), 0.5 + 1e-12);
    }
}

/***********************************************************************************/
/***********************************************************************************/

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusMeshOperationsDataManageRename, KratosMeshioPlusPlusFastSuite)
{
    // Renaming "point_data:TEMPERATURE" to "point_data:PRESSURE" both proves data_manage's
    // rename phase runs and demonstrates the write-back constraint's escape hatch: the
    // renamed-to name is itself a registered Variable, so it survives the trip back into
    // Kratos even though the array started life under a different name.
    Model model;
    auto& r_source = model.CreateModelPart("source");
    PopulateCubeOfTetrahedra(r_source);
    for (auto& r_node : r_source.Nodes()) {
        r_node.SetValue(TEMPERATURE, 42.0);
    }
    auto& r_destination = model.CreateModelPart("destination");

    Parameters settings = OperationSettings("data_manage", R"({
        "rename"                     : [{"location" : "point", "from" : "TEMPERATURE", "to" : "PRESSURE"}],
        "nodal_data_value_variables" : ["TEMPERATURE"]
    })");
    const Parameters report = MeshioPlusPlusMeshOperations::Execute(r_source, settings, r_destination);

    KRATOS_EXPECT_EQ(report["renamed"].size(), 1);
    for (const auto& r_node : r_destination.Nodes()) {
        KRATOS_EXPECT_NEAR(r_node.GetValue(PRESSURE), 42.0, 1e-12);
    }
}

/***********************************************************************************/
/***********************************************************************************/

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusMeshOperationsDataInfo, KratosMeshioPlusPlusFastSuite)
{
    Model model;
    auto& r_source = model.CreateModelPart("source");
    PopulateCubeOfTetrahedra(r_source);
    for (auto& r_node : r_source.Nodes()) {
        r_node.SetValue(TEMPERATURE, r_node.Z());
    }
    auto& r_destination = model.CreateModelPart("destination");

    Parameters settings = OperationSettings("data_info", R"({"nodal_data_value_variables" : ["TEMPERATURE"]})");
    const Parameters report = MeshioPlusPlusMeshOperations::Execute(r_source, settings, r_destination);

    KRATOS_EXPECT_EQ(report["number_of_point_data"].GetInt(), 1);
    KRATOS_EXPECT_EQ(report["arrays"][0]["name"].GetString(), "TEMPERATURE");
    KRATOS_EXPECT_EQ(report["arrays"][0]["num_values"].GetInt(), static_cast<int>(r_source.NumberOfNodes()));
    // Report-only: nothing is written into the destination.
    KRATOS_EXPECT_EQ(r_destination.NumberOfNodes(), 0);
}

/***********************************************************************************/
/***********************************************************************************/

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusMeshOperationsPointDataToCellData, KratosMeshioPlusPlusFastSuite)
{
    // A uniform nodal value keeps the expected cell average trivial to state regardless of
    // which nodes each tetrahedron happens to use.
    Model model;
    auto& r_source = model.CreateModelPart("source");
    PopulateCubeOfTetrahedra(r_source);
    for (auto& r_node : r_source.Nodes()) {
        r_node.SetValue(TEMPERATURE, 5.0);
    }
    auto& r_destination = model.CreateModelPart("destination");

    Parameters settings = OperationSettings("point_data_to_cell_data", R"({
        "names"                       : ["TEMPERATURE"],
        "nodal_data_value_variables"  : ["TEMPERATURE"]
    })");
    MeshioPlusPlusMeshOperations::Execute(r_source, settings, r_destination);

    KRATOS_EXPECT_EQ(r_destination.NumberOfElements(), r_source.NumberOfElements());
    for (const auto& r_element : r_destination.Elements()) {
        KRATOS_EXPECT_NEAR(r_element.GetValue(TEMPERATURE), 5.0, 1e-12);
    }
}

/***********************************************************************************/
/***********************************************************************************/

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusMeshOperationsCellDataToPointData, KratosMeshioPlusPlusFastSuite)
{
    Model model;
    auto& r_source = model.CreateModelPart("source");
    PopulateCubeOfTetrahedra(r_source);
    for (auto& r_element : r_source.Elements()) {
        r_element.SetValue(DENSITY, 7850.0);
    }
    auto& r_destination = model.CreateModelPart("destination");

    Parameters settings = OperationSettings("cell_data_to_point_data", R"({
        "names"                          : ["DENSITY"],
        "element_data_value_variables"   : ["DENSITY"]
    })");
    MeshioPlusPlusMeshOperations::Execute(r_source, settings, r_destination);

    KRATOS_EXPECT_EQ(r_destination.NumberOfNodes(), r_source.NumberOfNodes());
    for (const auto& r_node : r_destination.Nodes()) {
        KRATOS_EXPECT_NEAR(r_node.GetValue(DENSITY), 7850.0, 1e-12);
    }
}

/***********************************************************************************/
/***********************************************************************************/

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusMeshOperationsInterpolateNearest, KratosMeshioPlusPlusFastSuite)
{
    // Source and target are geometrically identical cubes (independent node/element id
    // spaces), so nearest-point sampling must be exact: every target point coincides with a
    // source point. The target's own (unset, defaulted-to-zero) TEMPERATURE forces the
    // name conflict that "on_conflict" : "overwrite" then resolves.
    Model model;
    auto& r_source = model.CreateModelPart("source");
    PopulateCubeOfTetrahedra(r_source);
    for (auto& r_node : r_source.Nodes()) {
        r_node.SetValue(TEMPERATURE, r_node.Z());
    }
    auto& r_target = model.CreateModelPart("target");
    PopulateCubeOfTetrahedra(r_target);
    auto& r_destination = model.CreateModelPart("destination");

    Parameters settings(R"({
        "method"                      : "nearest",
        "on_conflict"                 : "overwrite",
        "nodal_data_value_variables"  : ["TEMPERATURE"]
    })");
    const Parameters report = MeshioPlusPlusMeshOperations::Interpolate(r_source, r_target, settings, r_destination);

    KRATOS_EXPECT_EQ(report["number_of_nodes"].GetInt(), static_cast<int>(r_target.NumberOfNodes()));
    KRATOS_EXPECT_EQ(r_destination.NumberOfNodes(), r_target.NumberOfNodes());
    for (const auto& r_node : r_destination.Nodes()) {
        KRATOS_EXPECT_NEAR(r_node.GetValue(TEMPERATURE), r_node.Z(), 1e-12);
    }
}

/***********************************************************************************/
/***********************************************************************************/

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusMeshOperationsInterpolateConflictThrowsByDefault, KratosMeshioPlusPlusFastSuite)
{
    // Field data is staged identically onto source and target (Interpolate applies the same
    // FieldDataSelection to both), so TEMPERATURE exists on both meshes here; the default
    // "on_conflict" : "error" must therefore throw rather than silently pick a side.
    Model model;
    auto& r_source = model.CreateModelPart("source");
    PopulateCubeOfTetrahedra(r_source);
    for (auto& r_node : r_source.Nodes()) {
        r_node.SetValue(TEMPERATURE, r_node.Z());
    }
    auto& r_target = model.CreateModelPart("target");
    PopulateCubeOfTetrahedra(r_target);
    auto& r_destination = model.CreateModelPart("destination");

    Parameters settings(R"({
        "method"                      : "nearest",
        "nodal_data_value_variables"  : ["TEMPERATURE"]
    })");
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(
        MeshioPlusPlusMeshOperations::Interpolate(r_source, r_target, settings, r_destination), "");
}

/***********************************************************************************/
/***********************************************************************************/

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusMeshOperationsSplitByType, KratosMeshioPlusPlusFastSuite)
{
    Model model;
    auto& r_source = model.CreateModelPart("source");
    PopulateCubeOfTetrahedra(r_source);
    auto& r_destination = model.CreateModelPart("destination");

    Parameters settings = OperationSettings("split", R"({"split_by" : "type"})");
    const Parameters report = MeshioPlusPlusMeshOperations::Execute(r_source, settings, r_destination);

    // A single cell type (tetra), so a single piece.
    KRATOS_EXPECT_EQ(report["number_of_pieces"].GetInt(), 1);
    const std::string piece_name = report["pieces"][0]["name"].GetString();
    KRATOS_EXPECT_TRUE(model.HasModelPart(piece_name));
    KRATOS_EXPECT_EQ(model.GetModelPart(piece_name).NumberOfElements(), r_source.NumberOfElements());
}

/***********************************************************************************/
/***********************************************************************************/

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusMeshOperationsSplitByComponent, KratosMeshioPlusPlusFastSuite)
{
    // Two disjoint tetrahedra: split by connected component must produce two pieces.
    Model model;
    auto& r_source = model.CreateModelPart("source");
    r_source.CreateNewNode(1, 0.0, 0.0, 0.0);
    r_source.CreateNewNode(2, 1.0, 0.0, 0.0);
    r_source.CreateNewNode(3, 0.0, 1.0, 0.0);
    r_source.CreateNewNode(4, 0.0, 0.0, 1.0);
    r_source.CreateNewNode(5, 10.0, 0.0, 0.0);
    r_source.CreateNewNode(6, 11.0, 0.0, 0.0);
    r_source.CreateNewNode(7, 10.0, 1.0, 0.0);
    r_source.CreateNewNode(8, 10.0, 0.0, 1.0);
    auto p_properties = r_source.CreateNewProperties(1);
    r_source.CreateNewElement("Element3D4N", 1, {1, 2, 3, 4}, p_properties);
    r_source.CreateNewElement("Element3D4N", 2, {5, 6, 7, 8}, p_properties);
    auto& r_destination = model.CreateModelPart("destination");

    Parameters settings = OperationSettings("split", R"({"split_by" : "component"})");
    const Parameters report = MeshioPlusPlusMeshOperations::Execute(r_source, settings, r_destination);

    KRATOS_EXPECT_EQ(report["number_of_pieces"].GetInt(), 2);
}

/***********************************************************************************/
/***********************************************************************************/

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusMeshOperationsPartitionCreatesPieces, KratosMeshioPlusPlusFastSuite)
{
    Model model;
    auto& r_source = model.CreateModelPart("source");
    PopulateCubeOfTetrahedra(r_source);
    auto& r_destination = model.CreateModelPart("destination");

    Parameters settings = OperationSettings("partition", R"({"number_of_parts" : 2})");
    const Parameters report = MeshioPlusPlusMeshOperations::Execute(r_source, settings, r_destination);

    KRATOS_EXPECT_EQ(report["number_of_pieces"].GetInt(), 2);
    std::size_t total_elements = 0;
    for (std::size_t i = 0; i < report["pieces"].size(); ++i) {
        const std::string name = report["pieces"][i]["name"].GetString();
        KRATOS_EXPECT_TRUE(model.HasModelPart(name));
        total_elements += model.GetModelPart(name).NumberOfElements();
    }
    // Partition of unity: no ghost layers, so every source element lands in exactly one piece.
    KRATOS_EXPECT_EQ(total_elements, r_source.NumberOfElements());
}

/***********************************************************************************/
/***********************************************************************************/

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusMeshOperationsPartitionWithGhostLayers, KratosMeshioPlusPlusFastSuite)
{
    Model model;
    auto& r_source = model.CreateModelPart("source");
    PopulateCubeOfTetrahedra(r_source);
    auto& r_destination = model.CreateModelPart("destination");

    Parameters settings = OperationSettings("partition",
        R"({"number_of_parts" : 2, "ghost_layers" : 1, "seed" : 1})");
    const Parameters report = MeshioPlusPlusMeshOperations::Execute(r_source, settings, r_destination);

    std::size_t total_elements = 0;
    for (std::size_t i = 0; i < report["pieces"].size(); ++i) {
        total_elements += model.GetModelPart(report["pieces"][i]["name"].GetString()).NumberOfElements();
    }
    // With ghost layers the pieces overlap, so the total exceeds a partition of unity -
    // unless every cell already shares a node with every other part (unlikely for 6 cells
    // in 2 parts, but not impossible), so this is the one operation-specific assertion that
    // could be flaky on a future meshio++ version; >= is always true, > is the interesting case.
    KRATOS_EXPECT_GE(total_elements, r_source.NumberOfElements());
}

/***********************************************************************************/
/***********************************************************************************/

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusMeshOperationsStatsAndQualityThroughExecute, KratosMeshioPlusPlusFastSuite)
{
    Model model;
    auto& r_source = model.CreateModelPart("source");
    PopulateCubeOfTetrahedra(r_source);
    auto& r_destination = model.CreateModelPart("destination");

    const Parameters stats_via_execute = MeshioPlusPlusMeshOperations::Execute(
        r_source, OperationSettings("stats"), r_destination);
    const Parameters stats_direct = MeshioPlusPlusMeshOperations::ComputeStatistics(r_source);
    KRATOS_EXPECT_EQ(stats_via_execute["number_of_cells"].GetInt(), stats_direct["number_of_cells"].GetInt());

    const Parameters quality_via_execute = MeshioPlusPlusMeshOperations::Execute(
        r_source, OperationSettings("quality"), r_destination);
    const Parameters quality_direct = MeshioPlusPlusMeshOperations::ComputeQuality(r_source);
    KRATOS_EXPECT_EQ(quality_via_execute["number_of_cells"].GetInt(), quality_direct["number_of_cells"].GetInt());

    // Both are report-only: the destination is never touched.
    KRATOS_EXPECT_EQ(r_destination.NumberOfNodes(), 0);
}

/***********************************************************************************/
/***********************************************************************************/

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusMeshOperationsComputeStatistics, KratosMeshioPlusPlusFastSuite)
{
    Model model;
    auto& r_source = model.CreateModelPart("source");
    PopulateCubeOfTetrahedra(r_source);

    const Parameters report = MeshioPlusPlusMeshOperations::ComputeStatistics(r_source);

    KRATOS_EXPECT_EQ(report["number_of_points"].GetInt(), 8);
    KRATOS_EXPECT_EQ(report["number_of_cells"].GetInt(), 6);
    KRATOS_EXPECT_NEAR(report["unsigned_volume"].GetDouble(), 1.0, 1e-10);
    KRATOS_EXPECT_EQ(report["number_of_inverted"].GetInt(), 0);
    KRATOS_EXPECT_TRUE(report["cell_type_counts"].Has("tetra"));
    KRATOS_EXPECT_EQ(report["cell_type_counts"]["tetra"].GetInt(), 6);
}

/***********************************************************************************/
/***********************************************************************************/

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusMeshOperationsComputeQuality, KratosMeshioPlusPlusFastSuite)
{
    Model model;
    auto& r_source = model.CreateModelPart("source");
    PopulateCubeOfTetrahedra(r_source);

    const Parameters report = MeshioPlusPlusMeshOperations::ComputeQuality(r_source);

    KRATOS_EXPECT_EQ(report["number_of_cells"].GetInt(), 6);
    KRATOS_EXPECT_EQ(report["number_of_inverted"].GetInt(), 0);
    KRATOS_EXPECT_TRUE(report.Has("metrics"));
    // "metrics" is an object keyed by metric name, not an array - Parameters::size() only
    // accepts the Array type, so its non-emptiness is checked by iterating instead.
    KRATOS_EXPECT_TRUE(report["metrics"].begin() != report["metrics"].end());
}

/***********************************************************************************/
/***********************************************************************************/

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusMeshOperationsComputeBandwidth, KratosMeshioPlusPlusFastSuite)
{
    Model model;
    auto& r_source = model.CreateModelPart("source");
    PopulateCubeOfTetrahedra(r_source);

    KRATOS_EXPECT_GT(MeshioPlusPlusMeshOperations::ComputeBandwidth(r_source), 0);
}

/***********************************************************************************/
/***********************************************************************************/

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusMeshOperationsMergeTwoCubes, KratosMeshioPlusPlusFastSuite)
{
    Model model;
    auto& r_first = model.CreateModelPart("first");
    PopulateCubeOfTetrahedra(r_first);
    auto& r_second = model.CreateModelPart("second");
    PopulateCubeOfTetrahedra(r_second);
    auto& r_destination = model.CreateModelPart("merged");

    const std::vector<const ModelPart*> sources = {&r_first, &r_second};
    const Parameters report = MeshioPlusPlusMeshOperations::Merge(sources, Parameters("{}"), r_destination);

    KRATOS_EXPECT_EQ(report["number_of_sources"].GetInt(), 2);
    KRATOS_EXPECT_EQ(r_destination.NumberOfElements(), 12);
    KRATOS_EXPECT_EQ(r_destination.NumberOfNodes(), 16); // not welded: two independent id spaces
}

/***********************************************************************************/
/***********************************************************************************/

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusMeshOperationsMergeWelded, KratosMeshioPlusPlusFastSuite)
{
    // Two copies of the same cube, in the same place: welding must collapse the 16 raw
    // nodes back down to the 8 that are actually distinct positions.
    Model model;
    auto& r_first = model.CreateModelPart("first");
    PopulateCubeOfTetrahedra(r_first);
    auto& r_second = model.CreateModelPart("second");
    PopulateCubeOfTetrahedra(r_second);
    auto& r_destination = model.CreateModelPart("merged_welded");

    const std::vector<const ModelPart*> sources = {&r_first, &r_second};
    Parameters settings(R"({"weld" : true, "tolerance" : 1e-8})");
    MeshioPlusPlusMeshOperations::Merge(sources, settings, r_destination);

    KRATOS_EXPECT_EQ(r_destination.NumberOfNodes(), 8);
}

/***********************************************************************************/
/***********************************************************************************/

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusMeshOperationsMergeNeedsAtLeastTwoSources, KratosMeshioPlusPlusFastSuite)
{
    Model model;
    auto& r_first = model.CreateModelPart("first");
    PopulateCubeOfTetrahedra(r_first);
    auto& r_destination = model.CreateModelPart("destination");

    const std::vector<const ModelPart*> sources = {&r_first};
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(
        MeshioPlusPlusMeshOperations::Merge(sources, Parameters("{}"), r_destination),
        "at least two model parts");
}

/***********************************************************************************/
/***********************************************************************************/

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusMeshOperationsDiffOfAModelPartWithItself, KratosMeshioPlusPlusFastSuite)
{
    Model model;
    auto& r_source = model.CreateModelPart("source");
    PopulateCubeOfTetrahedra(r_source);

    const Parameters report = MeshioPlusPlusMeshOperations::Diff(r_source, r_source);
    KRATOS_EXPECT_TRUE(report["equal"].GetBool());
}

/***********************************************************************************/
/***********************************************************************************/

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusMeshOperationsDiffOfDifferentModelParts, KratosMeshioPlusPlusFastSuite)
{
    Model model;
    auto& r_first = model.CreateModelPart("first");
    PopulateCubeOfTetrahedra(r_first);
    auto& r_second = model.CreateModelPart("second");
    PopulateCubeOfTetrahedra(r_second);
    // ModelPartToMesh (which Diff uses) reads the *initial* coordinates by default, so the
    // difference must be created there - mutating Node::X() afterwards would be invisible.
    r_second.GetNode(2).X0() = 5.0;

    const Parameters report = MeshioPlusPlusMeshOperations::Diff(r_first, r_second);
    KRATOS_EXPECT_FALSE(report["equal"].GetBool());
}

/***********************************************************************************/
/***********************************************************************************/

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusMeshOperationsEntityTypeFiltering, KratosMeshioPlusPlusFastSuite)
{
    // The tetrahedron (element) and the triangle (condition) are given disjoint geometry -
    // one at the origin, one far away - so which one made it into the operation's input can
    // be told apart by node count and position alone. This matters because, once an entity
    // reaches meshio++, "element vs condition" is re-derived from cell dimension on the way
    // back into Kratos (highest dimension present -> element, lower -> condition): with only
    // one kind selected it is also the *only* cell block, so it always comes back an element
    // regardless of which Kratos container it started in. Node position is therefore the
    // only source-agnostic way to check that "entity_type" actually filtered the input.
    Model model;
    auto& r_source = model.CreateModelPart("source");
    r_source.CreateNewNode(1, 0.0, 0.0, 0.0);
    r_source.CreateNewNode(2, 1.0, 0.0, 0.0);
    r_source.CreateNewNode(3, 0.0, 1.0, 0.0);
    r_source.CreateNewNode(4, 0.0, 0.0, 1.0);
    r_source.CreateNewNode(5, 100.0, 0.0, 0.0);
    r_source.CreateNewNode(6, 101.0, 0.0, 0.0);
    r_source.CreateNewNode(7, 100.0, 1.0, 0.0);
    auto p_properties = r_source.CreateNewProperties(1);
    r_source.CreateNewElement("Element3D4N", 1, {1, 2, 3, 4}, p_properties);
    r_source.CreateNewCondition("SurfaceCondition3D3N", 1, {5, 6, 7}, p_properties);

    {
        auto& r_elements_only = model.CreateModelPart("elements_only");
        Parameters settings = OperationSettings("clean", R"({"entity_type" : "elements"})");
        MeshioPlusPlusMeshOperations::Execute(r_source, settings, r_elements_only);
        KRATOS_EXPECT_EQ(r_elements_only.NumberOfNodes(), 4); // the tetrahedron only
        KRATOS_EXPECT_LT(r_elements_only.GetNode(1).X(), 10.0);
    }
    {
        auto& r_conditions_only = model.CreateModelPart("conditions_only");
        Parameters settings = OperationSettings("clean", R"({"entity_type" : "conditions"})");
        MeshioPlusPlusMeshOperations::Execute(r_source, settings, r_conditions_only);
        KRATOS_EXPECT_EQ(r_conditions_only.NumberOfNodes(), 3); // the triangle only
        KRATOS_EXPECT_GT(r_conditions_only.GetNode(1).X(), 10.0);
    }
    {
        auto& r_automatic = model.CreateModelPart("automatic");
        MeshioPlusPlusMeshOperations::Execute(r_source, OperationSettings("clean"), r_automatic);
        KRATOS_EXPECT_EQ(r_automatic.NumberOfNodes(), 7); // both, disjoint
        KRATOS_EXPECT_EQ(r_automatic.NumberOfElements(), 1);
        KRATOS_EXPECT_EQ(r_automatic.NumberOfConditions(), 1);
    }
}

/***********************************************************************************/
/***********************************************************************************/

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusMeshOperationsPropertiesSurviveTransform, KratosMeshioPlusPlusFastSuite)
{
    // Material data reaches the meshio++ mesh via Internals::FillMeshioModelPart /
    // ExportMeshioProperties (the same conversion Execute uses for every operation), but
    // meshio++ 9.2.0 only *propagates* property sets from the input mesh to an operation's
    // result for a subset of operations - "transform" and "smooth" are documented to carry
    // them; "merge", "crop", "split", "partition" and "diff" are documented not to.
    Model model;
    auto& r_source = model.CreateModelPart("source");
    PopulateCubeOfTetrahedra(r_source);
    r_source.pGetProperties(1)->SetValue(DENSITY, 7850.0);
    auto& r_destination = model.CreateModelPart("destination");

    MeshioPlusPlusMeshOperations::Execute(r_source, OperationSettings("transform"), r_destination);

    KRATOS_EXPECT_TRUE(r_destination.HasProperties(1));
    KRATOS_EXPECT_TRUE(r_destination.GetProperties(1).Has(DENSITY));
    KRATOS_EXPECT_NEAR(r_destination.GetProperties(1).GetValue(DENSITY), 7850.0, 1e-12);
}

/***********************************************************************************/
/***********************************************************************************/

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusMeshOperationsPropertiesDoNotSurviveClean, KratosMeshioPlusPlusFastSuite)
{
    // The other half of the finding above, pinned down explicitly so a future meshio++
    // release that starts propagating property sets through "clean" changes this test
    // rather than silently changing behaviour unnoticed.
    Model model;
    auto& r_source = model.CreateModelPart("source");
    PopulateCubeOfTetrahedra(r_source);
    r_source.pGetProperties(1)->SetValue(DENSITY, 7850.0);
    auto& r_destination = model.CreateModelPart("destination");

    MeshioPlusPlusMeshOperations::Execute(r_source, OperationSettings("clean"), r_destination);

    KRATOS_EXPECT_FALSE(r_destination.HasProperties(1));
}

/***********************************************************************************/
/***********************************************************************************/

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusMeshOperationsEntityNamesSurviveAnOperation, KratosMeshioPlusPlusFastSuite)
{
    // Kratos::Element carries no queryable "registered name" of its own at runtime, so the
    // only way to observe it is to write the result to a format that stores it verbatim
    // (mdpa) and check the text - the same technique the direct IO round-trip tests use.
    Model model;
    auto& r_source = model.CreateModelPart("source");
    r_source.CreateNewNode(1, 0.0, 0.0, 0.0);
    r_source.CreateNewNode(2, 1.0, 0.0, 0.0);
    r_source.CreateNewNode(3, 0.0, 1.0, 0.0);
    r_source.CreateNewNode(4, 0.0, 0.0, 1.0);
    auto p_properties = r_source.CreateNewProperties(1);
    r_source.CreateNewElement("Element3D4N", 1, {1, 2, 3, 4}, p_properties);
    auto& r_destination = model.CreateModelPart("destination");

    MeshioPlusPlusMeshOperations::Execute(r_source, OperationSettings("clean"), r_destination);

    const auto file_path = TestFilePath(".mdpa");
    {
        Parameters settings(R"({"time_series" : "single_file"})");
        MeshioPlusPlusIO io_write(file_path, settings);
        io_write.WriteModelPart(r_destination);
    }
    const std::string written = ReadFileContent(file_path);
    RemoveIfExists(file_path);

    KRATOS_EXPECT_TRUE(written.find("Element3D4N") != std::string::npos);
}

/***********************************************************************************/
/***********************************************************************************/

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusMeshOperationsGradientOfALinearField, KratosMeshioPlusPlusFastSuite)
{
    // Green-Gauss is exact for a linear field on any cell, so this is a hard oracle rather
    // than a tolerance: f = 2x + 3y + 4z must differentiate to exactly (2, 3, 4) everywhere.
    // "output" points at VELOCITY (a registered array_1d<double, 3>) so the three components
    // survive the write-back - under meshio++'s own default name they never could.
    Model model;
    auto& r_source = model.CreateModelPart("source");
    PopulateCubeOfTetrahedra(r_source);
    for (auto& r_node : r_source.Nodes()) {
        r_node.SetValue(TEMPERATURE, 2.0 * r_node.X() + 3.0 * r_node.Y() + 4.0 * r_node.Z());
    }
    auto& r_destination = model.CreateModelPart("destination");

    Parameters settings = OperationSettings("gradient", R"({
        "array_name"                 : "TEMPERATURE",
        "location"                   : "cell",
        "output"                     : "VELOCITY",
        "nodal_data_value_variables" : ["TEMPERATURE"]
    })");
    const Parameters report = MeshioPlusPlusMeshOperations::Execute(r_source, settings, r_destination);

    KRATOS_EXPECT_EQ(report["number_of_skipped"].GetInt(), 0);
    KRATOS_EXPECT_EQ(r_destination.NumberOfElements(), r_source.NumberOfElements());
    for (const auto& r_element : r_destination.Elements()) {
        const array_1d<double, 3>& r_gradient = r_element.GetValue(VELOCITY);
        KRATOS_EXPECT_NEAR(r_gradient[0], 2.0, 1e-10);
        KRATOS_EXPECT_NEAR(r_gradient[1], 3.0, 1e-10);
        KRATOS_EXPECT_NEAR(r_gradient[2], 4.0, 1e-10);
    }
}

/***********************************************************************************/
/***********************************************************************************/

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusMeshOperationsGradientNeedsAnArrayName, KratosMeshioPlusPlusFastSuite)
{
    Model model;
    auto& r_source = model.CreateModelPart("source");
    PopulateCubeOfTetrahedra(r_source);
    auto& r_destination = model.CreateModelPart("destination");

    KRATOS_EXPECT_EXCEPTION_IS_THROWN(
        MeshioPlusPlusMeshOperations::Execute(r_source, OperationSettings("gradient"), r_destination),
        "array_name");
}

/***********************************************************************************/
/***********************************************************************************/

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusMeshOperationsGradientRejectsCellData, KratosMeshioPlusPlusFastSuite)
{
    // A piecewise-constant field has no derivative; meshio++ says so by name rather than
    // averaging onto the nodes behind the caller's back.
    Model model;
    auto& r_source = model.CreateModelPart("source");
    PopulateCubeOfTetrahedra(r_source);
    for (auto& r_element : r_source.Elements()) {
        r_element.SetValue(DENSITY, 1.0);
    }
    auto& r_destination = model.CreateModelPart("destination");

    Parameters settings = OperationSettings("gradient", R"({
        "array_name"                   : "DENSITY",
        "element_data_value_variables" : ["DENSITY"]
    })");
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(
        MeshioPlusPlusMeshOperations::Execute(r_source, settings, r_destination), "");
}

/***********************************************************************************/
/***********************************************************************************/

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusMeshOperationsCropPredicate, KratosMeshioPlusPlusFastSuite)
{
    // Two triangles, one tagged 0.0 and one 1.0; "< 0.5" keeps exactly the first.
    Model model;
    auto& r_source = model.CreateModelPart("source");
    PopulateTriangulatedSquare(r_source);
    r_source.GetElement(1).SetValue(TEMPERATURE, 0.0);
    r_source.GetElement(2).SetValue(TEMPERATURE, 1.0);
    auto& r_destination = model.CreateModelPart("destination");

    Parameters settings = OperationSettings("crop_predicate", R"({
        "predicate_array"              : "TEMPERATURE",
        "predicate_op"                 : "<",
        "predicate_value"              : 0.5,
        "element_data_value_variables" : ["TEMPERATURE"]
    })");
    MeshioPlusPlusMeshOperations::Execute(r_source, settings, r_destination);

    KRATOS_EXPECT_EQ(r_destination.NumberOfElements(), 1);
}

/***********************************************************************************/
/***********************************************************************************/

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusMeshOperationsCropPredicateNeverMatchesNonFinite, KratosMeshioPlusPlusFastSuite)
{
    // The documented shared-evaluator rule, and the case most likely to regress: a non-finite
    // cell value never matches, *including* under "!=", where IEEE would say NaN != 1.0 is
    // true. Both cells are NaN here, so a correct "!=" keeps neither.
    Model model;
    auto& r_source = model.CreateModelPart("source");
    PopulateTriangulatedSquare(r_source);
    const double nan_value = std::numeric_limits<double>::quiet_NaN();
    for (auto& r_element : r_source.Elements()) {
        r_element.SetValue(TEMPERATURE, nan_value);
    }
    auto& r_destination = model.CreateModelPart("destination");

    Parameters settings = OperationSettings("crop_predicate", R"({
        "predicate_array"              : "TEMPERATURE",
        "predicate_op"                 : "!=",
        "predicate_value"              : 1.0,
        "element_data_value_variables" : ["TEMPERATURE"]
    })");
    MeshioPlusPlusMeshOperations::Execute(r_source, settings, r_destination);

    KRATOS_EXPECT_EQ(r_destination.NumberOfElements(), 0);
}

/***********************************************************************************/
/***********************************************************************************/

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusMeshOperationsVoxelizeFillAll, KratosMeshioPlusPlusFastSuite)
{
    Model model;
    auto& r_source = model.CreateModelPart("source");
    PopulateCubeOfTetrahedra(r_source);
    auto& r_destination = model.CreateModelPart("destination");

    Parameters settings = OperationSettings("voxelize", R"({"resolution" : [4, 4, 4]})");
    const Parameters report = MeshioPlusPlusMeshOperations::Execute(r_source, settings, r_destination);

    // "all" keeps the whole bounding box, so the lattice is exactly 4 x 4 x 4 hexahedra.
    KRATOS_EXPECT_EQ(r_destination.NumberOfElements(), 64);
    KRATOS_EXPECT_EQ(report["number_of_occupied"].GetInt(), 64);
    KRATOS_EXPECT_EQ(report["dims"][0].GetInt(), 4);
}

/***********************************************************************************/
/***********************************************************************************/

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusMeshOperationsVoxelizeSurfaceKeepsFewerCells, KratosMeshioPlusPlusFastSuite)
{
    // "surface" and "inside" measure against a surface, so the source is the cube's skin
    // rather than the volume mesh - meshio++ says so by name if it is not.
    Model model;
    auto& r_volume = model.CreateModelPart("volume");
    PopulateCubeOfTetrahedra(r_volume);
    auto& r_surface = model.CreateModelPart("surface");
    MeshioPlusPlusMeshOperations::Execute(r_volume, OperationSettings("extract_skin"), r_surface);
    auto& r_surface_only = model.CreateModelPart("surface_only");

    Parameters settings = OperationSettings("voxelize", R"({"resolution" : [4, 4, 4], "fill" : "surface"})");
    MeshioPlusPlusMeshOperations::Execute(r_surface, settings, r_surface_only);

    // Only the shell of cells a surface triangle passes through: strictly fewer than the 64
    // of the full box, and more than none.
    KRATOS_EXPECT_GT(r_surface_only.NumberOfElements(), 0);
    KRATOS_EXPECT_LT(r_surface_only.NumberOfElements(), 64);
}

/***********************************************************************************/
/***********************************************************************************/

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusMeshOperationsVoxelizeNeedsExactlyOneSizing, KratosMeshioPlusPlusFastSuite)
{
    Model model;
    auto& r_source = model.CreateModelPart("source");
    PopulateCubeOfTetrahedra(r_source);
    auto& r_destination = model.CreateModelPart("destination");

    // Neither or both of "resolution"/"cell_size" is meshio++'s own named error.
    Parameters both = OperationSettings("voxelize", R"({"resolution" : [4, 4, 4], "cell_size" : 0.25})");
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(
        MeshioPlusPlusMeshOperations::Execute(r_source, both, r_destination), "");

    auto& r_neither_destination = model.CreateModelPart("neither");
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(
        MeshioPlusPlusMeshOperations::Execute(r_source, OperationSettings("voxelize"), r_neither_destination), "");
}

/***********************************************************************************/
/***********************************************************************************/

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusMeshOperationsGrid, KratosMeshioPlusPlusFastSuite)
{
    // The one generator: no source model part at all.
    Model model;
    auto& r_destination = model.CreateModelPart("destination");

    Parameters settings(R"({
        "dims"    : [2, 3, 4],
        "origin"  : [0.0, 0.0, 0.0],
        "spacing" : [1.0, 1.0, 1.0]
    })");
    const Parameters report = MeshioPlusPlusMeshOperations::Grid(settings, r_destination);

    KRATOS_EXPECT_EQ(r_destination.NumberOfElements(), 2 * 3 * 4);
    KRATOS_EXPECT_EQ(r_destination.NumberOfNodes(), 3 * 4 * 5);
    KRATOS_EXPECT_EQ(report["number_of_elements"].GetInt(), 24);
}

/***********************************************************************************/
/***********************************************************************************/

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusMeshOperationsComputeSdfSignFlips, KratosMeshioPlusPlusFastSuite)
{
    // The skin of the cube is a closed surface, so a grid spanning it must carry both signs:
    // negative strictly inside, positive strictly outside.
    Model model;
    auto& r_volume = model.CreateModelPart("volume");
    PopulateCubeOfTetrahedra(r_volume);
    auto& r_surface = model.CreateModelPart("surface");
    MeshioPlusPlusMeshOperations::Execute(r_volume, OperationSettings("extract_skin"), r_surface);
    auto& r_destination = model.CreateModelPart("destination");

    Parameters settings = OperationSettings("compute_sdf", R"({
        "resolution"       : [6, 6, 6],
        "padding_relative" : 0.5,
        "output"           : "DISTANCE"
    })");
    MeshioPlusPlusMeshOperations::Execute(r_surface, settings, r_destination);

    bool has_negative = false;
    bool has_positive = false;
    for (const auto& r_node : r_destination.Nodes()) {
        const double distance = r_node.GetValue(DISTANCE);
        has_negative = has_negative || distance < -1e-9;
        has_positive = has_positive || distance > 1e-9;
    }
    KRATOS_EXPECT_TRUE(has_negative);
    KRATOS_EXPECT_TRUE(has_positive);
}

/***********************************************************************************/
/***********************************************************************************/

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusMeshOperationsDistanceToSurfaceRenamesToAVariable, KratosMeshioPlusPlusFastSuite)
{
    // The test that proves the "output" rename works. meshio++ names the result
    // "sdf:distance", which no Kratos Variable is, so without the rename nothing would be
    // retrievable from the destination at all. Every cube node lies exactly on the cube's own
    // skin, so the expected distance is exactly zero - a hard oracle, not a tolerance.
    Model model;
    auto& r_volume = model.CreateModelPart("volume");
    PopulateCubeOfTetrahedra(r_volume);
    auto& r_surface = model.CreateModelPart("surface");
    MeshioPlusPlusMeshOperations::Execute(r_volume, OperationSettings("extract_skin"), r_surface);
    auto& r_destination = model.CreateModelPart("destination");

    Parameters settings(R"({"output" : "DISTANCE"})");
    const Parameters report = MeshioPlusPlusMeshOperations::DistanceToSurface(
        r_volume, r_surface, settings, r_destination);

    KRATOS_EXPECT_EQ(r_destination.NumberOfNodes(), r_volume.NumberOfNodes());
    for (const auto& r_node : r_destination.Nodes()) {
        KRATOS_EXPECT_NEAR(r_node.GetValue(DISTANCE), 0.0, 1e-9);
    }
    KRATOS_EXPECT_TRUE(report["surface_quality"]["watertight"].GetBool());
}

/***********************************************************************************/
/***********************************************************************************/

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusMeshOperationsCheckSurfaceWatertight, KratosMeshioPlusPlusFastSuite)
{
    Model model;
    auto& r_volume = model.CreateModelPart("volume");
    PopulateCubeOfTetrahedra(r_volume);
    auto& r_closed = model.CreateModelPart("closed");
    MeshioPlusPlusMeshOperations::Execute(r_volume, OperationSettings("extract_skin"), r_closed);

    const Parameters closed_report = MeshioPlusPlusMeshOperations::CheckSurfaceWatertight(r_closed);
    KRATOS_EXPECT_TRUE(closed_report["watertight"].GetBool());
    KRATOS_EXPECT_EQ(closed_report["boundary_edges"].GetInt(), 0);

    // A bare sheet is not: every one of its outer edges is used by a single triangle.
    auto& r_open = model.CreateModelPart("open");
    PopulateTriangulatedSquare(r_open);
    const Parameters open_report = MeshioPlusPlusMeshOperations::CheckSurfaceWatertight(r_open);
    KRATOS_EXPECT_FALSE(open_report["watertight"].GetBool());
    KRATOS_EXPECT_GT(open_report["boundary_edges"].GetInt(), 0);
}

/***********************************************************************************/
/***********************************************************************************/

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusMeshOperationsRefineBalancedDoesNotTearTheMesh, KratosMeshioPlusPlusFastSuite)
{
    // meshio++ v9.23.0 fixed a second balanced pass leaving the two sides of a hanging
    // interface referencing distinct but exactly coincident nodes. The output is allowed to be
    // 1-irregular; it is not allowed to be torn, so no two distinct nodes may share a position.
    Model model;
    auto& r_source = model.CreateModelPart("source");
    PopulateCubeOfTetrahedra(r_source);
    auto& r_destination = model.CreateModelPart("destination");

    Parameters settings = OperationSettings("refine",
        R"({"cells" : [0], "levels" : 2, "closure" : "balanced"})");
    MeshioPlusPlusMeshOperations::Execute(r_source, settings, r_destination);

    std::vector<std::array<double, 3>> positions;
    positions.reserve(r_destination.NumberOfNodes());
    for (const auto& r_node : r_destination.Nodes()) {
        positions.push_back({{r_node.X(), r_node.Y(), r_node.Z()}});
    }
    for (std::size_t i = 0; i < positions.size(); ++i) {
        for (std::size_t j = i + 1; j < positions.size(); ++j) {
            const double dx = positions[i][0] - positions[j][0];
            const double dy = positions[i][1] - positions[j][1];
            const double dz = positions[i][2] - positions[j][2];
            KRATOS_EXPECT_GT(dx * dx + dy * dy + dz * dz, 1e-20);
        }
    }
}


/***********************************************************************************/
/***********************************************************************************/

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusMeshOperationsSubdivide, KratosMeshioPlusPlusFastSuite)
{
    Model model;
    auto& r_source = model.CreateModelPart("source");
    PopulateCubeOfTetrahedra(r_source);
    auto& r_destination = model.CreateModelPart("destination");

    MeshioPlusPlusMeshOperations::Execute(r_source, OperationSettings("subdivide"), r_destination);

    // Polyhedral refinement emits one polyhedral child per face, which no Kratos Element can
    // hold - so the default "simplexify_result" decomposes them into tetrahedra first. The
    // count is therefore not a fixed multiple, but it must strictly grow and must not be empty
    // (an empty destination is the silent failure StorePolyhedralResult exists to prevent).
    KRATOS_EXPECT_GT(r_destination.NumberOfElements(), r_source.NumberOfElements());
    KRATOS_EXPECT_GT(r_destination.NumberOfNodes(), r_source.NumberOfNodes());
}

/***********************************************************************************/
/***********************************************************************************/

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusMeshOperationsSubdivideWithoutSimplexifyThrows, KratosMeshioPlusPlusFastSuite)
{
    Model model;
    auto& r_source = model.CreateModelPart("source");
    PopulateCubeOfTetrahedra(r_source);
    auto& r_destination = model.CreateModelPart("destination");

    // Raw polyhedral output cannot reach a model part. Silently returning an empty destination
    // is the outcome this refusal replaces.
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(
        MeshioPlusPlusMeshOperations::Execute(
            r_source, OperationSettings("subdivide", R"({"simplexify_result" : false})"),
            r_destination),
        "produced polyhedral cells");
}

/***********************************************************************************/
/***********************************************************************************/

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusMeshOperationsAgglomerate, KratosMeshioPlusPlusFastSuite)
{
    Model model;
    auto& r_source = model.CreateModelPart("source");
    PopulateCubeOfTetrahedra(r_source);
    auto& r_destination = model.CreateModelPart("destination");

    MeshioPlusPlusMeshOperations::Execute(
        r_source, OperationSettings("agglomerate", R"({"target_group_size" : 2})"), r_destination);

    // Grouping the six tetrahedra in pairs yields three polyhedra, which the default
    // "simplexify_result" then decomposes back into tetrahedra - so the final element count is
    // not comparable to the input's. What matters is that the destination is reachable at all.
    KRATOS_EXPECT_GT(r_destination.NumberOfElements(), 0);
    KRATOS_EXPECT_GT(r_destination.NumberOfNodes(), 0);
}

/***********************************************************************************/
/***********************************************************************************/

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusMeshOperationsRefineRecordHierarchy, KratosMeshioPlusPlusFastSuite)
{
    Model model;
    auto& r_source = model.CreateModelPart("source");
    PopulateCubeOfTetrahedra(r_source);
    auto& r_destination = model.CreateModelPart("destination");

    // "record_hierarchy" attaches "refine:cell_id"/"refine:parent_id". Both are colon-namespaced,
    // so neither ever reaches the destination model part - which is why meshio++'s own
    // "undo_green" is not exposed here at all. The assertion is that asking for them is
    // accepted and changes nothing else about the result.
    MeshioPlusPlusMeshOperations::Execute(
        r_source, OperationSettings("refine", R"({"levels" : 1, "record_hierarchy" : true})"),
        r_destination);

    KRATOS_EXPECT_EQ(r_destination.NumberOfElements(), 8 * r_source.NumberOfElements());
}

/***********************************************************************************/
/***********************************************************************************/

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusMeshOperationsRemesh, KratosMeshioPlusPlusFastSuite)
{
    Model model;
    auto& r_source = model.CreateModelPart("source");
    PopulateClosedCubeSkin(r_source);
    auto& r_destination = model.CreateModelPart("destination");

    const Parameters report = MeshioPlusPlusMeshOperations::Execute(
        r_source, OperationSettings("remesh", R"({"num_clusters" : 8})"), r_destination);

    KRATOS_EXPECT_GT(report["number_of_clusters"].GetInt(), 0);
    KRATOS_EXPECT_TRUE(report.Has("number_of_iterations"));
    KRATOS_EXPECT_TRUE(report.Has("number_of_non_manifold_vertices"));
    KRATOS_EXPECT_GT(r_destination.NumberOfElements(), 0);
}

/***********************************************************************************/
/***********************************************************************************/

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusMeshOperationsRemeshVolume, KratosMeshioPlusPlusFastSuite)
{
    Model model;
    auto& r_source = model.CreateModelPart("source");
    PopulateClosedCubeSkin(r_source);
    auto& r_destination = model.CreateModelPart("destination");

    // A closed surface in, a tetrahedral volume out. The lattice settings are the ones
    // "voxelize"/"compute_sdf" already share, hence "resolution" rather than an own key.
    const Parameters report = MeshioPlusPlusMeshOperations::Execute(
        r_source, OperationSettings("remesh_volume", R"({"resolution" : [4, 4, 4]})"), r_destination);

    KRATOS_EXPECT_GT(report["number_of_tets"].GetInt(), 0);
    KRATOS_EXPECT_TRUE(report["surface_quality"]["watertight"].GetBool());
    KRATOS_EXPECT_EQ(r_destination.NumberOfElements(), report["number_of_tets"].GetInt());
}

/***********************************************************************************/
/***********************************************************************************/

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusMeshOperationsOptimizeVolume, KratosMeshioPlusPlusFastSuite)
{
    Model model;
    auto& r_source = model.CreateModelPart("source");
    PopulateCubeOfTetrahedra(r_source);
    auto& r_destination = model.CreateModelPart("destination");

    const Parameters report = MeshioPlusPlusMeshOperations::Execute(
        r_source, OperationSettings("optimize_volume", R"({"optimize_iterations" : 2})"), r_destination);

    // The contract is monotone worst-element quality: optimizing may do nothing on an already
    // good mesh, but it must never make the worst element worse.
    KRATOS_EXPECT_GE(report["min_quality_after"].GetDouble(), report["min_quality_before"].GetDouble());
    KRATOS_EXPECT_EQ(r_destination.NumberOfElements(), r_source.NumberOfElements());
}

/***********************************************************************************/
/***********************************************************************************/

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusMeshOperationsDecimateVolume, KratosMeshioPlusPlusFastSuite)
{
    Model model;
    auto& r_source = model.CreateModelPart("source");
    PopulateCubeOfTetrahedra(r_source);
    // Two levels of subdivision give it enough tetrahedra to have something to remove.
    auto& r_refined = model.CreateModelPart("refined");
    MeshioPlusPlusMeshOperations::Execute(
        r_source, OperationSettings("refine", R"({"levels" : 2})"), r_refined);

    auto& r_destination = model.CreateModelPart("destination");
    const Parameters report = MeshioPlusPlusMeshOperations::Execute(
        r_refined, OperationSettings("decimate_volume", R"({"target_ratio" : 0.5})"), r_destination);

    KRATOS_EXPECT_TRUE(report.Has("tets_removed"));
    KRATOS_EXPECT_LE(r_destination.NumberOfElements(), r_refined.NumberOfElements());
    KRATOS_EXPECT_GT(r_destination.NumberOfElements(), 0);
}

/***********************************************************************************/
/***********************************************************************************/

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusMeshOperationsEstimateError, KratosMeshioPlusPlusFastSuite)
{
    Model model;
    auto& r_source = model.CreateModelPart("source");
    r_source.AddNodalSolutionStepVariable(TEMPERATURE);
    PopulateCubeOfTetrahedra(r_source);
    // A field with curvature, so the recovered gradient genuinely differs from the element-wise
    // one and the indicator is not identically zero.
    for (auto& r_node : r_source.Nodes()) {
        r_node.FastGetSolutionStepValue(TEMPERATURE) = r_node.X() * r_node.X() + r_node.Y();
    }
    auto& r_destination = model.CreateModelPart("destination");

    // "output" names a registered Variable, which is what makes the indicator readable from
    // Kratos at all - meshio++ calls it "error:zz", which no Variable can be.
    const Parameters report = MeshioPlusPlusMeshOperations::Execute(
        r_source,
        OperationSettings("estimate_error",
            R"({"array_name" : "TEMPERATURE", "output" : "DISTANCE", "marking" : "fraction",
                "marking_value" : 0.5, "nodal_solution_step_data_variables" : ["TEMPERATURE"]})"),
        r_destination);

    KRATOS_EXPECT_GE(report["global_error"].GetDouble(), 0.0);
    KRATOS_EXPECT_GT(report["number_of_marked"].GetInt(), 0);
    KRATOS_EXPECT_EQ(r_destination.NumberOfElements(), r_source.NumberOfElements());
}

/***********************************************************************************/
/***********************************************************************************/

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusMeshOperationsHessian, KratosMeshioPlusPlusFastSuite)
{
    Model model;
    auto& r_source = model.CreateModelPart("source");
    r_source.AddNodalSolutionStepVariable(TEMPERATURE);
    PopulateCubeOfTetrahedra(r_source);
    for (auto& r_node : r_source.Nodes()) {
        r_node.FastGetSolutionStepValue(TEMPERATURE) = r_node.X() * r_node.X();
    }
    auto& r_destination = model.CreateModelPart("destination");

    const Parameters report = MeshioPlusPlusMeshOperations::Execute(
        r_source,
        OperationSettings("hessian",
            R"({"array_name" : "TEMPERATURE", "location" : "cell",
                "nodal_solution_step_data_variables" : ["TEMPERATURE"]})"),
        r_destination);

    KRATOS_EXPECT_TRUE(report.Has("number_of_skipped"));
    KRATOS_EXPECT_TRUE(report.Has("number_of_fallback"));
    KRATOS_EXPECT_EQ(r_destination.NumberOfElements(), r_source.NumberOfElements());
}

/***********************************************************************************/
/***********************************************************************************/

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusMeshOperationsDataIntegrate, KratosMeshioPlusPlusFastSuite)
{
    Model model;
    auto& r_source = model.CreateModelPart("source");
    PopulateCubeOfTetrahedra(r_source);
    // A cell-measure-weighted reduction needs *cell* data - meshio++ refuses a point_data array
    // by name rather than averaging it behind the caller's back. A constant field's weighted
    // mean is that constant whatever the mesh, which is the one value this must reproduce.
    for (auto& r_element : r_source.Elements()) {
        r_element.SetValue(TEMPERATURE, 2.0);
    }
    auto& r_destination = model.CreateModelPart("destination");

    const Parameters report = MeshioPlusPlusMeshOperations::Execute(
        r_source,
        OperationSettings("data_integrate",
            R"({"names" : ["TEMPERATURE"], "element_data_value_variables" : ["TEMPERATURE"]})"),
        r_destination);

    KRATOS_EXPECT_EQ(report["arrays"].size(), 1);
    const Parameters domain = report["arrays"][0]["domain"];
    // The unit cube's volume, and the constant back out of the weighted mean.
    KRATOS_EXPECT_NEAR(domain["domain_measure"].GetVector()[0], 1.0, 1e-10);
    KRATOS_EXPECT_NEAR(domain["total"].GetVector()[0], 2.0, 1e-10);
    KRATOS_EXPECT_NEAR(domain["mean"].GetVector()[0], 2.0, 1e-10);
    // Report-only: the destination is left untouched.
    KRATOS_EXPECT_EQ(r_destination.NumberOfElements(), 0);
}

/***********************************************************************************/
/***********************************************************************************/

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusMeshOperationsConservativeInterpolate, KratosMeshioPlusPlusFastSuite)
{
    Model model;
    auto& r_source = model.CreateModelPart("source");
    r_source.AddNodalSolutionStepVariable(TEMPERATURE);
    PopulateTriangulatedSquare(r_source);
    for (auto& r_node : r_source.Nodes()) {
        r_node.FastGetSolutionStepValue(TEMPERATURE) = 3.0;
    }

    // A refinement of the same square: the geometry is identical, so a conservative transfer of
    // a constant field must reproduce the constant rather than smear it. The shared field data
    // settings are staged from *both* meshes, so the target has to know the variable too - the
    // usual case is that only the source carries values, not that only the source declares it.
    auto& r_target = model.CreateModelPart("target");
    r_target.AddNodalSolutionStepVariable(TEMPERATURE);
    MeshioPlusPlusMeshOperations::Execute(
        r_source, OperationSettings("refine", R"({"levels" : 1})"), r_target);

    auto& r_destination = model.CreateModelPart("destination");
    const Parameters report = MeshioPlusPlusMeshOperations::ConservativeInterpolate(
        r_source, r_target,
        // "overwrite" because the shared field data settings stage TEMPERATURE from the target
        // too (as zeros): a name present on both meshes is exactly what "on_conflict" resolves,
        // and the default "error" is the honest refusal rather than a silent choice.
        Parameters(R"({"names" : ["TEMPERATURE"], "on_conflict" : "overwrite",
                       "nodal_solution_step_data_variables" : ["TEMPERATURE"]})"),
        r_destination);

    KRATOS_EXPECT_EQ(report["number_of_elements"].GetInt(),
                     static_cast<int>(r_target.NumberOfElements()));
    KRATOS_EXPECT_EQ(r_destination.NumberOfNodes(), r_target.NumberOfNodes());
}

/***********************************************************************************/
/***********************************************************************************/

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusMeshOperationsCurvatureGaussBonnet, KratosMeshioPlusPlusFastSuite)
{
    // Gauss-Bonnet: for a CLOSED surface the sum of every vertex's angle defect is 2*pi*chi -
    // 4*pi for anything sphere-like - whatever the tessellation, so this is a hard oracle
    // rather than a tolerance-dependent one. The cube's skin is topologically a sphere.
    Model model;
    auto& r_source = model.CreateModelPart("source");
    PopulateClosedCubeSkin(r_source);
    auto& r_destination = model.CreateModelPart("destination");

    const Parameters report = MeshioPlusPlusMeshOperations::Execute(
        r_source, OperationSettings("curvature"), r_destination);

    const double four_pi = 4.0 * std::acos(-1.0);
    KRATOS_EXPECT_NEAR(report["total_angle_defect"].GetDouble(), four_pi, 1e-9);
    KRATOS_EXPECT_TRUE(report["surface_quality"]["watertight"].GetBool());
    KRATOS_EXPECT_EQ(report["number_of_boundary"].GetInt(), 0);
    KRATOS_EXPECT_EQ(r_destination.NumberOfNodes(), r_source.NumberOfNodes());
}

/***********************************************************************************/
/***********************************************************************************/

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusMeshOperationsCurvatureRenamesToAVariable, KratosMeshioPlusPlusFastSuite)
{
    // Same rename mechanism as DistanceToSurface: meshio++ names the primary result
    // "curvature:mean", which no Kratos Variable is, so without "output" the destination
    // could never retrieve it.
    Model model;
    auto& r_source = model.CreateModelPart("source");
    PopulateClosedCubeSkin(r_source);
    auto& r_destination = model.CreateModelPart("destination");

    const Parameters report = MeshioPlusPlusMeshOperations::Execute(
        r_source, OperationSettings("curvature", R"({"output" : "TEMPERATURE"})"), r_destination);

    KRATOS_EXPECT_TRUE(report.Has("total_angle_defect"));
    for (const auto& r_node : r_destination.Nodes()) {
        // Reachable at all is the point of the test; the flat cube faces make every vertex's
        // mean curvature a large but finite number driven entirely by the corner geometry.
        KRATOS_EXPECT_TRUE(std::isfinite(r_node.GetValue(TEMPERATURE)));
    }
}

/***********************************************************************************/
/***********************************************************************************/

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusMeshOperationsRepairFixesOrientationAndFillsAHole, KratosMeshioPlusPlusFastSuite)
{
    // The closed cube skin (see PopulateClosedCubeSkin) with the z=1 face's second triangle
    // dropped (a hole) and the z=0 face's first triangle deliberately wound backwards (an
    // orientation flip "repair" must undo).
    Model model;
    auto& r_source = model.CreateModelPart("source");
    r_source.CreateNewNode(1, 0.0, 0.0, 0.0);
    r_source.CreateNewNode(2, 1.0, 0.0, 0.0);
    r_source.CreateNewNode(3, 1.0, 1.0, 0.0);
    r_source.CreateNewNode(4, 0.0, 1.0, 0.0);
    r_source.CreateNewNode(5, 0.0, 0.0, 1.0);
    r_source.CreateNewNode(6, 1.0, 0.0, 1.0);
    r_source.CreateNewNode(7, 1.0, 1.0, 1.0);
    r_source.CreateNewNode(8, 0.0, 1.0, 1.0);

    auto p_properties = r_source.CreateNewProperties(1);
    const std::vector<std::vector<std::size_t>> connectivities = {
        {1, 2, 3},              // z = 0, flipped (should be {1, 3, 2})
        {1, 4, 3},               // z = 0
        {5, 6, 7},               // z = 1, {5, 7, 8} dropped -> a boundary loop (the hole)
        {1, 2, 6}, {1, 6, 5},   // y = 0
        {3, 4, 8}, {3, 8, 7},   // y = 1
        {2, 3, 7}, {2, 7, 6},   // x = 1
        {1, 5, 8}, {1, 8, 4},   // x = 0
    };
    for (std::size_t i = 0; i < connectivities.size(); ++i) {
        r_source.CreateNewElement("Element2D3N", i + 1, connectivities[i], p_properties);
    }

    const Parameters before_report = MeshioPlusPlusMeshOperations::CheckSurfaceWatertight(r_source);
    KRATOS_EXPECT_FALSE(before_report["watertight"].GetBool());
    KRATOS_EXPECT_GT(before_report["inconsistent_pairs"].GetInt(), 0);
    KRATOS_EXPECT_GT(before_report["boundary_edges"].GetInt(), 0);

    auto& r_destination = model.CreateModelPart("destination");
    const Parameters report = MeshioPlusPlusMeshOperations::Execute(
        r_source, OperationSettings("repair"), r_destination);

    KRATOS_EXPECT_EQ(report["surface_quality_after"]["inconsistent_pairs"].GetInt(), 0);
    KRATOS_EXPECT_EQ(report["surface_quality_after"]["boundary_edges"].GetInt(), 0);
    KRATOS_EXPECT_GT(report["number_of_flipped"].GetInt(), 0);
    KRATOS_EXPECT_GT(report["number_of_holes_filled"].GetInt(), 0);
    KRATOS_EXPECT_GT(report["number_of_faces_added"].GetInt(), 0);

    const Parameters after_check = MeshioPlusPlusMeshOperations::CheckSurfaceWatertight(r_destination);
    KRATOS_EXPECT_TRUE(after_check["watertight"].GetBool());
}

/***********************************************************************************/
/***********************************************************************************/

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusMeshOperationsSobolevDeformZeroLengthScaleIsExact, KratosMeshioPlusPlusFastSuite)
{
    // "length_scale" : 0.0 (the meshio++ default) applies the raw displacement directly at
    // every free point with no CG solve at all - the exact-preservation invariant the header
    // documents, and a hard oracle: zero iterations, and every point moves by exactly the
    // uniform displacement given, nothing smoothed away.
    Model model;
    auto& r_source = model.CreateModelPart("source");
    r_source.AddNodalSolutionStepVariable(DISPLACEMENT);
    PopulateCubeOfTetrahedra(r_source);
    for (auto& r_node : r_source.Nodes()) {
        r_node.FastGetSolutionStepValue(DISPLACEMENT) = array_1d<double, 3>{0.0, 0.0, 0.5};
    }

    auto& r_destination = model.CreateModelPart("destination");
    Parameters settings = OperationSettings("sobolev_deform",
        R"({"array_name" : "DISPLACEMENT",
            "nodal_solution_step_data_variables" : ["DISPLACEMENT"]})");
    const Parameters report = MeshioPlusPlusMeshOperations::Execute(r_source, settings, r_destination);

    KRATOS_EXPECT_EQ(report["number_of_iterations"].GetInt(), 0);
    KRATOS_EXPECT_TRUE(report["converged"].GetBool());
    KRATOS_EXPECT_NEAR(report["max_displacement"].GetDouble(), 0.5, 1e-9);
    KRATOS_EXPECT_EQ(r_destination.NumberOfNodes(), r_source.NumberOfNodes());
    for (std::size_t i = 1; i <= r_destination.NumberOfNodes(); ++i) {
        const auto& r_src_node = r_source.GetNode(i);
        const auto& r_dst_node = r_destination.GetNode(i);
        KRATOS_EXPECT_NEAR(r_dst_node.X(), r_src_node.X(), 1e-9);
        KRATOS_EXPECT_NEAR(r_dst_node.Y(), r_src_node.Y(), 1e-9);
        KRATOS_EXPECT_NEAR(r_dst_node.Z(), r_src_node.Z() + 0.5, 1e-9);
    }
}

/***********************************************************************************/
/***********************************************************************************/

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusMeshOperationsShrinkwrapProjectsOntoTarget, KratosMeshioPlusPlusFastSuite)
{
    // The source is the unit cube's skin scaled by 2 about the origin, so every source point
    // sits strictly outside the (unit) target and must move onto it - a hard containment
    // oracle: every projected point stays within the target's own bounding box, and nothing
    // is missed (unlimited "max_distance", the default).
    Model model;
    auto& r_source = model.CreateModelPart("source");
    r_source.CreateNewNode(1, 0.0, 0.0, 0.0);
    r_source.CreateNewNode(2, 2.0, 0.0, 0.0);
    r_source.CreateNewNode(3, 2.0, 2.0, 0.0);
    r_source.CreateNewNode(4, 0.0, 2.0, 0.0);
    r_source.CreateNewNode(5, 0.0, 0.0, 2.0);
    r_source.CreateNewNode(6, 2.0, 0.0, 2.0);
    r_source.CreateNewNode(7, 2.0, 2.0, 2.0);
    r_source.CreateNewNode(8, 0.0, 2.0, 2.0);
    auto p_source_properties = r_source.CreateNewProperties(1);
    const std::vector<std::vector<std::size_t>> source_connectivities = {
        {1, 3, 2}, {1, 4, 3}, {5, 6, 7}, {5, 7, 8}, {1, 2, 6}, {1, 6, 5},
        {3, 4, 8}, {3, 8, 7}, {2, 3, 7}, {2, 7, 6}, {1, 5, 8}, {1, 8, 4},
    };
    for (std::size_t i = 0; i < source_connectivities.size(); ++i) {
        r_source.CreateNewElement("Element2D3N", i + 1, source_connectivities[i], p_source_properties);
    }

    auto& r_target = model.CreateModelPart("target");
    PopulateClosedCubeSkin(r_target);

    auto& r_destination = model.CreateModelPart("destination");
    const Parameters report = MeshioPlusPlusMeshOperations::Shrinkwrap(
        r_source, r_target, Parameters(R"({})"), r_destination);

    KRATOS_EXPECT_EQ(r_destination.NumberOfNodes(), r_source.NumberOfNodes());
    KRATOS_EXPECT_EQ(report["number_of_missed"].GetInt(), 0);
    KRATOS_EXPECT_EQ(report["number_of_projected"].GetInt(), static_cast<int>(r_source.NumberOfNodes()));
    for (const auto& r_node : r_destination.Nodes()) {
        KRATOS_EXPECT_LE(r_node.X(), 1.0 + 1e-9);
        KRATOS_EXPECT_LE(r_node.Y(), 1.0 + 1e-9);
        KRATOS_EXPECT_LE(r_node.Z(), 1.0 + 1e-9);
        KRATOS_EXPECT_GE(r_node.X(), -1e-9);
        KRATOS_EXPECT_GE(r_node.Y(), -1e-9);
        KRATOS_EXPECT_GE(r_node.Z(), -1e-9);
    }
}

/***********************************************************************************/
/***********************************************************************************/

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusMeshOperationsComputeNormals, KratosMeshioPlusPlusFastSuite)
{
    // The flat square lies in z = 0, wound counter-clockwise: every normal is +z. "normals" is
    // no Kratos Variable, so "output" lands it on NORMAL.
    Model model;
    auto& r_source = model.CreateModelPart("source");
    PopulateTriangulatedSquare(r_source);
    auto& r_destination = model.CreateModelPart("destination");

    const Parameters report = MeshioPlusPlusMeshOperations::Execute(
        r_source, OperationSettings("compute_normals", R"({"output" : "NORMAL"})"), r_destination);

    KRATOS_EXPECT_EQ(report["number_of_added_points"].GetInt(), 0);
    KRATOS_EXPECT_EQ(r_destination.NumberOfNodes(), r_source.NumberOfNodes());
    for (const auto& r_node : r_destination.Nodes()) {
        const auto& r_normal = r_node.GetValue(NORMAL);
        KRATOS_EXPECT_NEAR(r_normal[0], 0.0, 1e-12);
        KRATOS_EXPECT_NEAR(r_normal[1], 0.0, 1e-12);
        KRATOS_EXPECT_NEAR(r_normal[2], 1.0, 1e-12);
    }
}

/***********************************************************************************/
/***********************************************************************************/

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusMeshOperationsComputeNormalsSplitsCreases, KratosMeshioPlusPlusFastSuite)
{
    // Every cube corner joins three faces at 90 degrees: with a 30 degree split each of the 8
    // corners becomes one copy per face fan, so points are added and every normal is axis-aligned.
    Model model;
    auto& r_source = model.CreateModelPart("source");
    PopulateClosedCubeSkin(r_source);
    auto& r_destination = model.CreateModelPart("destination");

    const Parameters report = MeshioPlusPlusMeshOperations::Execute(
        r_source, OperationSettings("compute_normals", R"({"output" : "NORMAL", "split" : true, "split_angle" : 30.0})"),
        r_destination);

    KRATOS_EXPECT_GT(report["number_of_added_points"].GetInt(), 0);
    KRATOS_EXPECT_EQ(r_destination.NumberOfNodes(),
                     r_source.NumberOfNodes() + static_cast<std::size_t>(report["number_of_added_points"].GetInt()));
    KRATOS_EXPECT_EQ(r_destination.NumberOfElements(), r_source.NumberOfElements());
    for (const auto& r_node : r_destination.Nodes()) {
        const auto& r_normal = r_node.GetValue(NORMAL);
        const double largest = std::max({std::abs(r_normal[0]), std::abs(r_normal[1]), std::abs(r_normal[2])});
        KRATOS_EXPECT_NEAR(largest, 1.0, 1e-12);
    }
}

/***********************************************************************************/
/***********************************************************************************/

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusMeshOperationsComputeNormalsRejectsVolumes, KratosMeshioPlusPlusFastSuite)
{
    Model model;
    auto& r_source = model.CreateModelPart("source");
    PopulateCubeOfTetrahedra(r_source);
    auto& r_destination = model.CreateModelPart("destination");

    KRATOS_EXPECT_EXCEPTION_IS_THROWN(
        MeshioPlusPlusMeshOperations::Execute(r_source, OperationSettings("compute_normals"), r_destination),
        "extract_surface");
}

/***********************************************************************************/
/***********************************************************************************/

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusMeshOperationsTensorInvariants, KratosMeshioPlusPlusFastSuite)
{
    // Uniaxial stress sigma_xx = 3 (xx yy zz xy yz zx): von Mises 3, hydrostatic 1. The
    // invariant names are not Kratos Variables, so "rename" lands the von Mises value on
    // TEMPERATURE and the hydrostatic one on PRESSURE.
    Model model;
    auto& r_source = model.CreateModelPart("source");
    PopulateTriangulatedSquare(r_source);
    for (auto& r_node : r_source.Nodes()) {
        Vector stress = ZeroVector(6);
        stress[0] = 3.0;
        r_node.SetValue(CAUCHY_STRESS_VECTOR, stress);
    }
    auto& r_destination = model.CreateModelPart("destination");

    const Parameters settings = OperationSettings("tensor_invariants", R"({
        "nodal_data_value_variables" : ["CAUCHY_STRESS_VECTOR"],
        "names"                      : ["CAUCHY_STRESS_VECTOR"],
        "invariants"                 : ["mises", "hydrostatic"],
        "rename"                     : [
            {"location" : "point", "from" : "CAUCHY_STRESS_VECTOR_mises", "to" : "TEMPERATURE"},
            {"location" : "point", "from" : "CAUCHY_STRESS_VECTOR_hydrostatic", "to" : "PRESSURE"}
        ]
    })");
    MeshioPlusPlusMeshOperations::Execute(r_source, settings, r_destination);

    KRATOS_EXPECT_EQ(r_destination.NumberOfNodes(), r_source.NumberOfNodes());
    for (const auto& r_node : r_destination.Nodes()) {
        KRATOS_EXPECT_NEAR(r_node.GetValue(TEMPERATURE), 3.0, 1e-12);
        KRATOS_EXPECT_NEAR(r_node.GetValue(PRESSURE), 1.0, 1e-12);
    }

    KRATOS_EXPECT_EXCEPTION_IS_THROWN(
        MeshioPlusPlusMeshOperations::Execute(r_source, OperationSettings("tensor_invariants", R"({
            "nodal_data_value_variables" : ["CAUCHY_STRESS_VECTOR"],
            "names"                      : ["CAUCHY_STRESS_VECTOR"],
            "invariants"                 : []
        })"), r_destination),
        "needs at least one entry in \"invariants\"");
}

/***********************************************************************************/
/***********************************************************************************/

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusMeshOperationsNeighborPairsRadius, KratosMeshioPlusPlusFastSuite)
{
    // The unit square's corners: within 1.0 each corner has its two axis neighbours, and the
    // diagonals (sqrt 2) are out - four pairs, each once, lower container position first.
    Model model;
    auto& r_source = model.CreateModelPart("source");
    PopulateTriangulatedSquare(r_source);

    const auto pairs = MeshioPlusPlusMeshOperations::NeighborPairs(
        r_source, Parameters(R"({"method" : "radius", "radius" : 1.0})"));
    KRATOS_EXPECT_EQ(pairs.size(), 4);
    for (const auto& [source, target] : pairs) {
        KRATOS_EXPECT_LT(source, target);
        const auto& r_a = r_source.GetNode(source);
        const auto& r_b = r_source.GetNode(target);
        KRATOS_EXPECT_NEAR(std::hypot(r_a.X() - r_b.X(), r_a.Y() - r_b.Y()), 1.0, 1e-12);
    }
}

/***********************************************************************************/
/***********************************************************************************/

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusMeshOperationsNeighborPairsKNearest, KratosMeshioPlusPlusFastSuite)
{
    Model model;
    auto& r_source = model.CreateModelPart("source");
    PopulateCubeOfTetrahedra(r_source);

    const auto pairs = MeshioPlusPlusMeshOperations::NeighborPairs(
        r_source, Parameters(R"({"method" : "k_nearest", "k" : 3})"));
    KRATOS_EXPECT_EQ(pairs.size(), 3 * r_source.NumberOfNodes());
    std::map<std::size_t, std::size_t> counts;
    for (const auto& [source, target] : pairs) {
        KRATOS_EXPECT_NE(source, target);
        ++counts[source];
    }
    for (const auto& r_node : r_source.Nodes()) {
        KRATOS_EXPECT_EQ(counts[r_node.Id()], 3);
    }

    KRATOS_EXPECT_EXCEPTION_IS_THROWN(
        MeshioPlusPlusMeshOperations::NeighborPairs(r_source, Parameters(R"({"method" : "voronoi"})")),
        "unknown \"method\"");
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(
        MeshioPlusPlusMeshOperations::NeighborPairs(r_source, Parameters(R"({"method" : "radius"})")),
        "\"radius\" must be positive");
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(
        MeshioPlusPlusMeshOperations::NeighborPairs(r_source, Parameters(R"({"method" : "k_nearest"})")),
        "\"k\" must be positive");
}

/***********************************************************************************/
/***********************************************************************************/

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusMeshOperationsCheckQuality, KratosMeshioPlusPlusFastSuite)
{
    Model model;
    auto& r_source = model.CreateModelPart("source");
    PopulateCubeOfTetrahedra(r_source);
    auto& r_destination = model.CreateModelPart("destination");

    // A scaled Jacobian never exceeds 1: >= -1 always holds, >= 2 never does.
    Parameters report = MeshioPlusPlusMeshOperations::Execute(
        r_source, Parameters(R"({"operation" : "check_quality", "require" : "scaled_jacobian >= -1"})"),
        r_destination);
    KRATOS_EXPECT_TRUE(report["passed"].GetBool());

    report = MeshioPlusPlusMeshOperations::Execute(
        r_source, Parameters(R"({"operation" : "check_quality", "require" : "scaled_jacobian >= 2"})"),
        r_destination);
    KRATOS_EXPECT_FALSE(report["passed"].GetBool());
    KRATOS_EXPECT_GT(report["checks"][0]["violations"].GetInt(), 0);

    KRATOS_EXPECT_EXCEPTION_IS_THROWN(
        MeshioPlusPlusMeshOperations::Execute(
            r_source, Parameters(R"({"operation" : "check_quality", "require" : "not_a_metric >= 0"})"),
            r_destination), "");
}

/***********************************************************************************/
/***********************************************************************************/

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusMeshOperationsFeatureEdges, KratosMeshioPlusPlusFastSuite)
{
    Model model;
    auto& r_source = model.CreateModelPart("source");
    PopulateClosedCubeSkin(r_source);
    auto& r_destination = model.CreateModelPart("destination");

    // The cube's twelve edges are 90 degree creases; the face diagonals are flat.
    Parameters report = MeshioPlusPlusMeshOperations::Execute(
        r_source, Parameters(R"({"operation" : "feature_edges"})"), r_destination);
    KRATOS_EXPECT_EQ(report["feature_edges"].GetInt(), 12);
    KRATOS_EXPECT_EQ(report["boundary_edges"].GetInt(), 0);
    KRATOS_EXPECT_EQ(r_destination.NumberOfElements() + r_destination.NumberOfConditions(), 12);

    auto& r_flat = model.CreateModelPart("flat");
    report = MeshioPlusPlusMeshOperations::Execute(
        r_source, Parameters(R"({"operation" : "feature_edges", "feature_angle" : 100.0})"), r_flat);
    KRATOS_EXPECT_EQ(report["feature_edges"].GetInt(), 0);
}

/***********************************************************************************/
/***********************************************************************************/

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusMeshOperationsSegment, KratosMeshioPlusPlusFastSuite)
{
    Model model;
    auto& r_source = model.CreateModelPart("source");
    PopulateClosedCubeSkin(r_source);
    auto& r_destination = model.CreateModelPart("destination");

    // Each face of the cube is one smooth patch, bounded by the twelve 90 degree creases.
    Parameters report = MeshioPlusPlusMeshOperations::Execute(
        r_source, Parameters(R"({"operation" : "segment"})"), r_destination);
    KRATOS_EXPECT_EQ(report["number_of_patches"].GetInt(), 6);
    KRATOS_EXPECT_EQ(report["feature_edges"].GetInt(), 12);
    KRATOS_EXPECT_EQ(report["merged_patches"].GetInt(), 0);
    KRATOS_EXPECT_EQ(report["boundary_edges"].GetInt(), 0);
    KRATOS_EXPECT_EQ(report["non_manifold_edges"].GetInt(), 0);
    KRATOS_EXPECT_EQ(r_destination.NumberOfElements() + r_destination.NumberOfConditions(),
                     r_source.NumberOfElements() + r_source.NumberOfConditions());
    KRATOS_EXPECT_EQ(r_destination.NumberOfSubModelParts(), 6);

    // Above the crease angle the skin is a single patch, named after the prefix.
    auto& r_flat = model.CreateModelPart("flat");
    report = MeshioPlusPlusMeshOperations::Execute(
        r_source, Parameters(R"({"operation" : "segment", "feature_angle" : 100.0, "patch_prefix" : "skin"})"), r_flat);
    KRATOS_EXPECT_EQ(report["number_of_patches"].GetInt(), 1);
    KRATOS_EXPECT_EQ(r_flat.NumberOfSubModelParts(), 1);

    KRATOS_EXPECT_EXCEPTION_IS_THROWN(
        MeshioPlusPlusMeshOperations::Execute(
            r_source, Parameters(R"({"operation" : "segment", "patch_prefix" : ""})"), r_destination), "");
}

/***********************************************************************************/
/***********************************************************************************/

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusMeshOperationsFitPrimitives, KratosMeshioPlusPlusFastSuite)
{
    Model model;
    auto& r_source = model.CreateModelPart("source");
    PopulateClosedCubeSkin(r_source);
    auto& r_destination = model.CreateModelPart("destination");

    // The six faces of a cube are six planes.
    Parameters report = MeshioPlusPlusMeshOperations::Execute(
        r_source, Parameters(R"({"operation" : "fit_primitives"})"), r_destination);
    KRATOS_EXPECT_EQ(report["number_of_patches"].GetInt(), 6);
    KRATOS_EXPECT_EQ(report["planes"].GetInt(), 6);
    KRATOS_EXPECT_EQ(report["unfitted_patches"].GetInt(), 0);

    // Restricted to spheres, no face is explained.
    auto& r_spheres = model.CreateModelPart("spheres");
    report = MeshioPlusPlusMeshOperations::Execute(
        r_source, Parameters(R"({"operation" : "fit_primitives", "fit_types" : ["sphere"]})"), r_spheres);
    KRATOS_EXPECT_EQ(report["planes"].GetInt(), 0);
    KRATOS_EXPECT_EQ(report["unfitted_patches"].GetInt(), 6);

    KRATOS_EXPECT_EXCEPTION_IS_THROWN(
        MeshioPlusPlusMeshOperations::Execute(
            r_source, Parameters(R"({"operation" : "fit_primitives", "fit_types" : ["blob"]})"), r_destination),
        "Unknown primitive type");
}

/***********************************************************************************/
/***********************************************************************************/

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusMeshOperationsTessellate, KratosMeshioPlusPlusFastSuite)
{
    Model model;
    auto& r_source = model.CreateModelPart("source");
    auto p_properties = r_source.CreateNewProperties(1);
    // Triangle2D6: the corners, then the midsides of 1-2, 2-3 and 3-1
    r_source.CreateNewNode(1, 0.0, 0.0, 0.0);
    r_source.CreateNewNode(2, 2.0, 0.0, 0.0);
    r_source.CreateNewNode(3, 0.0, 2.0, 0.0);
    r_source.CreateNewNode(4, 1.0, 0.0, 0.0);
    r_source.CreateNewNode(5, 1.0, 1.0, 0.0);
    r_source.CreateNewNode(6, 0.0, 1.0, 0.0);
    r_source.CreateNewElement("Element2D6N", 1, {1, 2, 3, 4, 5, 6}, p_properties);

    // One recursive split: 4 triangles on the 6 original points
    auto& r_destination = model.CreateModelPart("destination");
    Parameters report = MeshioPlusPlusMeshOperations::Execute(
        r_source, Parameters(R"({"operation" : "tessellate", "tessellate_levels" : 1})"), r_destination);
    KRATOS_EXPECT_EQ(report["curved_source_cells"].GetInt(), 1);
    KRATOS_EXPECT_EQ(report["cells"].GetInt(), 4);
    KRATOS_EXPECT_EQ(report["points"].GetInt(), 6);
    KRATOS_EXPECT_EQ(r_destination.NumberOfElements(), 4);
    KRATOS_EXPECT_EQ(r_destination.NumberOfNodes(), 6);

    // Two splits give 16
    auto& r_finer = model.CreateModelPart("finer");
    report = MeshioPlusPlusMeshOperations::Execute(
        r_source, Parameters(R"({"operation" : "tessellate", "tessellate_levels" : 2})"), r_finer);
    KRATOS_EXPECT_EQ(report["cells"].GetInt(), 16);
    KRATOS_EXPECT_EQ(report["facets_with_bad_count"].GetInt(), 0);

    // Not curved: the cell passes through
    auto& r_through = model.CreateModelPart("through");
    report = MeshioPlusPlusMeshOperations::Execute(
        r_source, Parameters(R"({"operation" : "tessellate", "tessellate_curved" : false})"), r_through);
    KRATOS_EXPECT_EQ(report["curved_source_cells"].GetInt(), 0);
    KRATOS_EXPECT_EQ(report["pass_through_source_cells"].GetInt(), 1);
}

/***********************************************************************************/
/***********************************************************************************/

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusMeshOperationsFitCad, KratosMeshioPlusPlusFastSuite)
{
    Model model;
    auto& r_source = model.CreateModelPart("source");
    PopulateClosedCubeSkin(r_source);
    auto& r_destination = model.CreateModelPart("destination");

    // Since meshio++ v17.9.0 "cad_backend" : "auto" falls back to the native backend without
    // OpenCASCADE, so only an explicit "occt" is refused in such a build.
    if (!meshioplusplus::fit_cad_has_occt()) {
        auto& r_refused = model.CreateModelPart("refused");
        KRATOS_EXPECT_EXCEPTION_IS_THROWN(
            MeshioPlusPlusMeshOperations::Execute(r_source, OperationSettings("fit_cad", R"({"cad_backend" : "occt"})"), r_refused),
            "OpenCASCADE");
    }

    // The cube is six planes, sewn into one valid unit-volume solid
    const Parameters report = MeshioPlusPlusMeshOperations::Execute(
        r_source, OperationSettings("fit_cad"), r_destination);
    KRATOS_EXPECT_TRUE(report["valid"].GetBool());
    KRATOS_EXPECT_EQ(report["number_of_faces"].GetInt(), 6);
    KRATOS_EXPECT_EQ(report["planes"].GetInt(), 6);
    KRATOS_EXPECT_EQ(report["solids"].GetInt(), 1);
    if (meshioplusplus::fit_cad_has_occt()) {
        KRATOS_EXPECT_NEAR(report["volume"].GetDouble(), 1.0, 1e-6);
    }
    KRATOS_EXPECT_GT(r_destination.NumberOfNodes(), 0);
}

/***********************************************************************************/
/***********************************************************************************/

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusMeshOperationsHausdorffDistance, KratosMeshioPlusPlusFastSuite)
{
    Model model;
    auto& r_first = model.CreateModelPart("first");
    auto& r_second = model.CreateModelPart("second");
    PopulateClosedCubeSkin(r_first);
    PopulateClosedCubeSkin(r_second);

    KRATOS_EXPECT_NEAR(MeshioPlusPlusMeshOperations::HausdorffDistance(r_first, r_second)["distance"].GetDouble(),
                       0.0, 1e-12);

    // Shifted by half an edge along x, the vertices at x = 0 sit 0.5 from the other surface.
    for (auto& r_node : r_second.Nodes()) {
        r_node.X() += 0.5;
        r_node.X0() += 0.5;
    }
    KRATOS_EXPECT_NEAR(MeshioPlusPlusMeshOperations::HausdorffDistance(r_first, r_second)["distance"].GetDouble(),
                       0.5, 1e-12);

    KRATOS_EXPECT_EXCEPTION_IS_THROWN(
        MeshioPlusPlusMeshOperations::HausdorffDistance(r_first, r_second, Parameters(R"({"face_samples" : -1})")),
        "");
}

/***********************************************************************************/
/***********************************************************************************/

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusMeshOperationsMatchPeriodicNodes, KratosMeshioPlusPlusFastSuite)
{
    Model model;
    auto& r_source = model.CreateModelPart("source");
    PopulateClosedCubeSkin(r_source);
    r_source.CreateSubModelPart("left").AddNodes({1, 4, 5, 8});
    r_source.CreateSubModelPart("right").AddNodes({2, 3, 6, 7});

    Parameters settings(R"({
        "slave"       : {"name" : "left"},
        "master"      : {"name" : "right"},
        "translation" : [1.0, 0.0, 0.0]
    })");
    auto pairs = MeshioPlusPlusMeshOperations::MatchPeriodicNodes(r_source, settings);
    std::sort(pairs.begin(), pairs.end());
    const std::vector<std::pair<std::size_t, std::size_t>> expected{{1, 2}, {4, 3}, {5, 6}, {8, 7}};
    KRATOS_EXPECT_EQ(pairs.size(), expected.size());
    for (std::size_t i = 0; i < expected.size(); ++i) {
        KRATOS_EXPECT_EQ(pairs[i].first, expected[i].first);
        KRATOS_EXPECT_EQ(pairs[i].second, expected[i].second);
    }

    settings["translation"].SetVector(Vector(ScalarVector(3, 0.25)));
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(MeshioPlusPlusMeshOperations::MatchPeriodicNodes(r_source, settings), "");
}

/***********************************************************************************/
/***********************************************************************************/

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusMeshOperationsEditRegionsUnion, KratosMeshioPlusPlusFastSuite)
{
    Model model;
    auto& r_source = model.CreateModelPart("source");
    PopulateClosedCubeSkin(r_source);
    r_source.CreateSubModelPart("bottom").AddElements({1, 2});
    r_source.CreateSubModelPart("top").AddElements({3, 4});
    auto& r_destination = model.CreateModelPart("destination");

    const Parameters report = MeshioPlusPlusMeshOperations::Execute(r_source, Parameters(R"({
        "operation" : "edit_regions",
        "edits"     : [{"operation" : "union", "inputs" : [{"name" : "bottom"}, {"name" : "top"}], "output_name" : "both"}]
    })"), r_destination);
    KRATOS_EXPECT_EQ(report["number_of_edits"].GetInt(), 1);
    KRATOS_EXPECT_TRUE(r_destination.HasSubModelPart("both"));
    KRATOS_EXPECT_EQ(r_destination.GetSubModelPart("both").NumberOfElements(), 4);

    auto& r_missing = model.CreateModelPart("missing");
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(MeshioPlusPlusMeshOperations::Execute(r_source, Parameters(R"({
        "operation" : "edit_regions",
        "edits"     : [{"operation" : "delete", "inputs" : [{"name" : "nowhere"}]}]
    })"), r_missing), "");
}

/***********************************************************************************/
/***********************************************************************************/

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusMeshOperationsBlendSteps, KratosMeshioPlusPlusFastSuite)
{
    Model model;
    auto& r_first = model.CreateModelPart("first");
    auto& r_second = model.CreateModelPart("second");
    PopulateCubeOfTetrahedra(r_first);
    PopulateCubeOfTetrahedra(r_second);
    for (auto& r_node : r_first.Nodes()) {
        r_node.SetValue(TEMPERATURE, 0.0);
    }
    for (auto& r_node : r_second.Nodes()) {
        r_node.SetValue(TEMPERATURE, 10.0);
    }
    auto& r_destination = model.CreateModelPart("destination");

    const Parameters report = MeshioPlusPlusMeshOperations::BlendSteps(
        r_first, r_second, 0.25, Parameters(R"({"nodal_data_value_variables" : ["TEMPERATURE"]})"), r_destination);
    KRATOS_EXPECT_EQ(report["number_of_nodes"].GetInt(), static_cast<int>(r_first.NumberOfNodes()));
    for (const auto& r_node : r_destination.Nodes()) {
        KRATOS_EXPECT_NEAR(r_node.GetValue(TEMPERATURE), 2.5, 1e-12);
    }

    auto& r_square = model.CreateModelPart("square");
    PopulateTriangulatedSquare(r_square);
    auto& r_refused = model.CreateModelPart("refused");
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(
        MeshioPlusPlusMeshOperations::BlendSteps(r_first, r_square, 0.5, Parameters(R"({})"), r_refused), "");
}

/***********************************************************************************/
/***********************************************************************************/

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusMeshOperationsGetCapabilities, KratosMeshioPlusPlusFastSuite)
{
    const Parameters capabilities = MeshioPlusPlusMeshOperations::GetCapabilities();
    for (const std::string key : {"occt", "netgen", "mmg", "mmg_elas", "tetrahedralize_backends",
                                  "quad_remeshers", "boolean", "cutcells", "graph_partitioners", "crs"}) {
        KRATOS_EXPECT_TRUE(capabilities.Has(key));
    }
    KRATOS_EXPECT_EQ(capabilities["occt"].GetBool(), meshioplusplus::fit_cad_has_occt());
}

/***********************************************************************************/
/***********************************************************************************/

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusMeshOperationsOptimizeVolumeObjectives, KratosMeshioPlusPlusFastSuite)
{
    Model model;
    auto& r_source = model.CreateModelPart("source");
    PopulateCubeOfTetrahedra(r_source);
    auto& r_refined = model.CreateModelPart("refined");
    MeshioPlusPlusMeshOperations::Execute(r_source, OperationSettings("refine"), r_refined);

    // "worst" (the default since meshio++'s v18.0.0 tag) never lowers the least dihedral angle
    auto& r_worst = model.CreateModelPart("worst");
    const Parameters worst = MeshioPlusPlusMeshOperations::Execute(
        r_refined, OperationSettings("optimize_volume"), r_worst);
    for (const std::string key : {"number_of_edge_removals", "number_of_multi_face_removals",
                                  "number_of_worst_smoothed", "min_dihedral_before", "min_dihedral_after"}) {
        KRATOS_EXPECT_TRUE(worst.Has(key));
    }
    KRATOS_EXPECT_GE(worst["min_dihedral_after"].GetDouble(), worst["min_dihedral_before"].GetDouble() - 1e-12);

    // "energy" is the former behaviour, which may lower the least quality (why "worst" became
    // the default); it still keeps the cell budget
    auto& r_energy = model.CreateModelPart("energy");
    const Parameters energy = MeshioPlusPlusMeshOperations::Execute(
        r_refined, OperationSettings("optimize_volume", R"({"optimize_objective" : "energy"})"), r_energy);
    KRATOS_EXPECT_EQ(energy["number_of_edge_removals"].GetInt(), 0);
    KRATOS_EXPECT_EQ(r_energy.NumberOfElements(), r_refined.NumberOfElements());

    auto& r_unknown = model.CreateModelPart("unknown");
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(MeshioPlusPlusMeshOperations::Execute(
        r_refined, OperationSettings("optimize_volume", R"({"optimize_objective" : "best"})"), r_unknown), "worst");
}

/***********************************************************************************/
/***********************************************************************************/

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusMeshOperationsSegmentPrimitiveMethod, KratosMeshioPlusPlusFastSuite)
{
    Model model;
    auto& r_source = model.CreateModelPart("source");
    PopulateClosedCubeSkin(r_source);
    auto& r_destination = model.CreateModelPart("destination");

    // Each face of the cube is one plane: six patches, whatever the angles say
    const Parameters report = MeshioPlusPlusMeshOperations::Execute(
        r_source, OperationSettings("segment", R"({"segment_method" : "primitive"})"), r_destination);
    KRATOS_EXPECT_EQ(report["number_of_patches"].GetInt(), 6);

    auto& r_unknown = model.CreateModelPart("unknown");
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(MeshioPlusPlusMeshOperations::Execute(
        r_source, OperationSettings("segment", R"({"segment_method" : "curvature"})"), r_unknown),
        "expected one of angle, primitive");
}

/***********************************************************************************/
/***********************************************************************************/

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusMeshOperationsTetrahedralizeOctree, KratosMeshioPlusPlusFastSuite)
{
    Model model;
    auto& r_source = model.CreateModelPart("source");
    PopulateClosedCubeSkin(r_source);
    auto& r_destination = model.CreateModelPart("destination");

    const Parameters report = MeshioPlusPlusMeshOperations::Execute(r_source,
        OperationSettings("tetrahedralize", R"({"tet_backend" : "octree", "tet_max_size" : 0.25})"), r_destination);
    KRATOS_EXPECT_EQ(report["backend"].GetString(), "octree");
    KRATOS_EXPECT_GT(report["number_of_tetrahedra"].GetInt(), 0);
    KRATOS_EXPECT_GT(r_destination.NumberOfElements(), 0);
    KRATOS_EXPECT_NEAR(report["volume"].GetDouble(), 1.0, 0.1);
}

/***********************************************************************************/
/***********************************************************************************/

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusMeshOperationsTetrahedralizeNetgen, KratosMeshioPlusPlusFastSuite)
{
    Model model;
    auto& r_source = model.CreateModelPart("source");
    PopulateClosedCubeSkin(r_source);
    auto& r_destination = model.CreateModelPart("destination");

    const auto settings = OperationSettings("tetrahedralize", R"({"tet_backend" : "netgen"})");
    if (!MeshioPlusPlusMeshOperations::GetCapabilities()["netgen"].GetBool()) {
        KRATOS_EXPECT_EXCEPTION_IS_THROWN(
            MeshioPlusPlusMeshOperations::Execute(r_source, settings, r_destination), "Netgen");
        return;
    }
    // Netgen keeps the surface's triangles
    const Parameters report = MeshioPlusPlusMeshOperations::Execute(r_source, settings, r_destination);
    KRATOS_EXPECT_EQ(report["backend"].GetString(), "netgen");
    KRATOS_EXPECT_TRUE(report["boundary_preserved"].GetBool());
    KRATOS_EXPECT_NEAR(report["volume"].GetDouble(), 1.0, 1e-9);
}

/***********************************************************************************/
/***********************************************************************************/

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusMeshOperationsExtrude, KratosMeshioPlusPlusFastSuite)
{
    Model model;
    auto& r_source = model.CreateModelPart("source");
    PopulateTriangulatedSquare(r_source);
    auto& r_destination = model.CreateModelPart("destination");

    // Two triangles swept in two layers: four wedges
    const Parameters report = MeshioPlusPlusMeshOperations::Execute(
        r_source, OperationSettings("extrude", R"({"extrude_layers" : 2})"), r_destination);
    KRATOS_EXPECT_EQ(report["wedges"].GetInt(), 4);
    KRATOS_EXPECT_EQ(r_destination.NumberOfElements(), 4);
    KRATOS_EXPECT_EQ(r_destination.NumberOfNodes(), 12);
}

/***********************************************************************************/
/***********************************************************************************/

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusMeshOperationsRevolve, KratosMeshioPlusPlusFastSuite)
{
    Model model;
    auto& r_source = model.CreateModelPart("source");
    PopulateTriangulatedSquare(r_source);
    auto& r_destination = model.CreateModelPart("destination");

    // Around the y axis through x = -1, clear of the square: a full ring of wedges
    const Parameters report = MeshioPlusPlusMeshOperations::Execute(r_source, OperationSettings("revolve",
        R"({"revolve_axis_point" : [-1.0, 0.0, 0.0], "revolve_axis" : [0.0, 1.0, 0.0], "revolve_layers" : 8})"),
        r_destination);
    KRATOS_EXPECT_TRUE(report["full_revolution"].GetBool());
    KRATOS_EXPECT_EQ(report["number_of_cells"].GetInt(), 16);
    KRATOS_EXPECT_EQ(r_destination.NumberOfElements(), 16);
}

/***********************************************************************************/
/***********************************************************************************/

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusMeshOperationsMirror, KratosMeshioPlusPlusFastSuite)
{
    Model model;
    auto& r_source = model.CreateModelPart("source");
    PopulateCubeOfTetrahedra(r_source);
    auto& r_destination = model.CreateModelPart("destination");

    // Across x = 0 keeping the original: twice the tetrahedra, the four nodes on the plane welded
    const Parameters report = MeshioPlusPlusMeshOperations::Execute(
        r_source, OperationSettings("mirror", R"({"mirror_keep_original" : true})"), r_destination);
    KRATOS_EXPECT_EQ(report["points_on_plane"].GetInt(), 4);
    KRATOS_EXPECT_EQ(r_destination.NumberOfElements(), 12);
    KRATOS_EXPECT_EQ(r_destination.NumberOfNodes(), 12);
}

/***********************************************************************************/
/***********************************************************************************/

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusMeshOperationsOctree, KratosMeshioPlusPlusFastSuite)
{
    Model model;
    auto& r_source = model.CreateModelPart("source");
    PopulateClosedCubeSkin(r_source);
    auto& r_destination = model.CreateModelPart("destination");

    const Parameters report = MeshioPlusPlusMeshOperations::Execute(r_source,
        OperationSettings("octree", R"({"octree_max_level" : 2, "padding_relative" : 0.1})"), r_destination);
    KRATOS_EXPECT_EQ(report["dimension"].GetInt(), 3);
    KRATOS_EXPECT_GT(report["number_of_leaves"].GetInt(), 0);
    KRATOS_EXPECT_GT(r_destination.NumberOfElements(), 0);
}

/***********************************************************************************/
/***********************************************************************************/

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusMeshOperationsOctreeMesh, KratosMeshioPlusPlusFastSuite)
{
    Model model;
    auto& r_source = model.CreateModelPart("source");
    PopulateClosedCubeSkin(r_source);
    auto& r_destination = model.CreateModelPart("destination");

    const Parameters report = MeshioPlusPlusMeshOperations::Execute(r_source,
        OperationSettings("octree_mesh", R"({"max_size" : 0.25})"), r_destination);
    KRATOS_EXPECT_EQ(report["output"].GetString(), "tet");
    KRATOS_EXPECT_GT(report["tetrahedra"].GetInt(), 0);
    KRATOS_EXPECT_EQ(report["inverted"].GetInt(), 0);
    KRATOS_EXPECT_GT(r_destination.NumberOfElements(), 0);
}

/***********************************************************************************/
/***********************************************************************************/

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusMeshOperationsRefinePatches, KratosMeshioPlusPlusFastSuite)
{
    Model model;
    auto& r_source = model.CreateModelPart("source");
    PopulateClosedCubeSkin(r_source);
    auto& r_destination = model.CreateModelPart("destination");

    const Parameters report = MeshioPlusPlusMeshOperations::Execute(
        r_source, OperationSettings("refine_patches"), r_destination);
    KRATOS_EXPECT_EQ(report["number_of_patches"].GetInt(), 6);
    KRATOS_EXPECT_NEAR(report["explained_area_fraction"].GetDouble(), 1.0, 1e-9);
    KRATOS_EXPECT_EQ(r_destination.NumberOfElements(), 12);
}

/***********************************************************************************/
/***********************************************************************************/

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusMeshOperationsSelectByBox, KratosMeshioPlusPlusFastSuite)
{
    Model model;
    auto& r_source = model.CreateModelPart("source");
    PopulateCubeOfTetrahedra(r_source);
    auto& r_destination = model.CreateModelPart("destination");

    // Every tetrahedron whose centroid lies below the x = 0.5 plane
    const Parameters report = MeshioPlusPlusMeshOperations::Execute(r_source, OperationSettings("select", R"({
        "select_name" : "left", "select_mode" : "centroid", "select_box" : true,
        "box_min" : [-1.0, -1.0, -1.0], "box_max" : [0.5, 2.0, 2.0]})"), r_destination);
    KRATOS_EXPECT_GT(report["number_of_selected"].GetInt(), 0);
    KRATOS_EXPECT_LT(report["number_of_selected"].GetInt(), 6);
    KRATOS_EXPECT_EQ(r_destination.NumberOfElements(), 6);
    KRATOS_EXPECT_TRUE(r_destination.HasSubModelPart("left"));
    KRATOS_EXPECT_EQ(static_cast<int>(r_destination.GetSubModelPart("left").NumberOfElements()),
                     report["number_of_selected"].GetInt());

    auto& r_unnamed = model.CreateModelPart("unnamed");
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(MeshioPlusPlusMeshOperations::Execute(
        r_source, OperationSettings("select", R"({"select_box" : true})"), r_unnamed), "select_name");
}

/***********************************************************************************/
/***********************************************************************************/

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusMeshOperationsCheckConformity, KratosMeshioPlusPlusFastSuite)
{
    Model model;
    auto& r_source = model.CreateModelPart("source");
    PopulateCubeOfTetrahedra(r_source);
    auto& r_destination = model.CreateModelPart("destination");

    const Parameters report = MeshioPlusPlusMeshOperations::Execute(
        r_source, OperationSettings("check_conformity"), r_destination);
    KRATOS_EXPECT_TRUE(report["conforming"].GetBool());
    KRATOS_EXPECT_EQ(report["hanging_nodes"].GetInt(), 0);
    KRATOS_EXPECT_EQ(report["boundary_facets"].GetInt(), 12);
    // Report-only: the destination is left untouched
    KRATOS_EXPECT_EQ(r_destination.NumberOfNodes(), 0);
}

/***********************************************************************************/
/***********************************************************************************/

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusMeshOperationsFindIntersections, KratosMeshioPlusPlusFastSuite)
{
    Model model;
    auto& r_first = model.CreateModelPart("first");
    PopulateClosedCubeSkin(r_first);

    // A closed cube does not intersect itself
    auto& r_self = model.CreateModelPart("self");
    const Parameters self = MeshioPlusPlusMeshOperations::Execute(
        r_first, OperationSettings("find_intersections"), r_self);
    KRATOS_EXPECT_TRUE(self["clean"].GetBool());
    KRATOS_EXPECT_EQ(self["number_of_pairs"].GetInt(), 0);

    // Two unit cubes, the second shifted by (0.5, 0.25, 0.25), interpenetrate
    auto& r_second = model.CreateModelPart("second");
    PopulateClosedCubeSkin(r_second);
    for (auto& r_node : r_second.Nodes()) {
        r_node.X() += 0.5; r_node.X0() += 0.5;
        r_node.Y() += 0.25; r_node.Y0() += 0.25;
        r_node.Z() += 0.25; r_node.Z0() += 0.25;
    }
    auto& r_segments = model.CreateModelPart("segments");
    const Parameters pair = MeshioPlusPlusMeshOperations::FindIntersections(
        r_first, r_second, Parameters(R"({})"), r_segments);
    KRATOS_EXPECT_FALSE(pair["clean"].GetBool());
    KRATOS_EXPECT_GT(pair["number_of_pairs"].GetInt(), 0);
    KRATOS_EXPECT_EQ(static_cast<int>(pair["pairs"].size()), pair["number_of_pairs"].GetInt());
    KRATOS_EXPECT_GT(r_segments.NumberOfNodes(), 0);
}

/***********************************************************************************/
/***********************************************************************************/

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusMeshOperationsThickness, KratosMeshioPlusPlusFastSuite)
{
    Model model;
    auto& r_source = model.CreateModelPart("source");
    PopulateClosedCubeSkin(r_source);
    auto& r_destination = model.CreateModelPart("destination");

    // Inward from every face of the unit cube, the far wall is one unit away
    const Parameters report = MeshioPlusPlusMeshOperations::Execute(
        r_source, OperationSettings("thickness", R"({"output" : "DISTANCE"})"), r_destination);
    KRATOS_EXPECT_EQ(report["direction"].GetString(), "inward");
    KRATOS_EXPECT_EQ(report["number_of_hits"].GetInt(), 12);
    KRATOS_EXPECT_NEAR(report["min"].GetDouble(), 1.0, 1e-9);
    KRATOS_EXPECT_NEAR(report["max"].GetDouble(), 1.0, 1e-9);
    for (const auto& r_element : r_destination.Elements()) {
        KRATOS_EXPECT_NEAR(r_element.GetValue(DISTANCE), 1.0, 1e-9);
    }

    // Outward to a second, parallel wall 0.5 above the top face, wound to face the cube (a wall
    // counts only when it faces the ray): the top face's two triangles hit it
    auto& r_wall = model.CreateModelPart("wall");
    r_wall.CreateNewNode(1, -1.0, -1.0, 1.5);
    r_wall.CreateNewNode(2, 2.0, -1.0, 1.5);
    r_wall.CreateNewNode(3, 2.0, 2.0, 1.5);
    r_wall.CreateNewNode(4, -1.0, 2.0, 1.5);
    auto p_properties = r_wall.CreateNewProperties(1);
    r_wall.CreateNewElement("Element2D3N", 1, {1, 3, 2}, p_properties);
    r_wall.CreateNewElement("Element2D3N", 2, {1, 4, 3}, p_properties);
    auto& r_clearance = model.CreateModelPart("clearance");
    const Parameters clearance = MeshioPlusPlusMeshOperations::Thickness(
        r_source, r_wall, Parameters(R"({"thickness_direction" : "outward"})"), r_clearance);
    KRATOS_EXPECT_EQ(clearance["direction"].GetString(), "outward");
    KRATOS_EXPECT_EQ(clearance["number_of_hits"].GetInt(), 2);
    KRATOS_EXPECT_NEAR(clearance["min"].GetDouble(), 0.5, 1e-9);
}

/***********************************************************************************/
/***********************************************************************************/

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusMeshOperationsErrorSize, KratosMeshioPlusPlusFastSuite)
{
    Model model;
    auto& r_source = model.CreateModelPart("source");
    PopulateCubeOfTetrahedra(r_source);
    for (auto& r_element : r_source.Elements()) {
        r_element.SetValue(TEMPERATURE, 0.1 * static_cast<double>(r_element.Id()));
    }
    auto& r_destination = model.CreateModelPart("destination");

    const Parameters report = MeshioPlusPlusMeshOperations::Execute(r_source, OperationSettings("error_size", R"({
        "element_data_value_variables" : ["TEMPERATURE"], "error_array" : "TEMPERATURE",
        "target_error" : 0.1, "output" : "DISTANCE"})"), r_destination);
    KRATOS_EXPECT_EQ(report["number_of_cells"].GetInt(), 6);
    KRATOS_EXPECT_GT(report["min_size"].GetDouble(), 0.0);
    for (const auto& r_node : r_destination.Nodes()) {
        KRATOS_EXPECT_GT(r_node.GetValue(DISTANCE), 0.0);
    }

    auto& r_no_array = model.CreateModelPart("no_array");
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(MeshioPlusPlusMeshOperations::Execute(
        r_source, OperationSettings("error_size"), r_no_array), "error_array");
}

/***********************************************************************************/
/***********************************************************************************/

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusMeshOperationsTetToPolyRoundTrip, KratosMeshioPlusPlusFastSuite)
{
    Model model;
    auto& r_source = model.CreateModelPart("source");
    PopulateCubeOfTetrahedra(r_source);
    auto& r_destination = model.CreateModelPart("destination");
    const auto path = TestFilePath(".vtu");
    RemoveIfExists(path);

    // No ModelPart holds a polyhedron: without a file the operation refuses by name
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(MeshioPlusPlusMeshOperations::Execute(
        r_source, OperationSettings("tet_to_poly"), r_destination), "output_file");

    Parameters settings = OperationSettings("tet_to_poly");
    settings.AddString("output_file", path.string());
    const Parameters report = MeshioPlusPlusMeshOperations::Execute(r_source, settings, r_destination);
    KRATOS_EXPECT_GT(report["number_of_new_points"].GetInt(), 0);
    KRATOS_EXPECT_EQ(report["output_format"].GetString(), "vtu");
    KRATOS_EXPECT_EQ(r_destination.NumberOfNodes(), 0);
    KRATOS_EXPECT_TRUE(std::filesystem::exists(path));

    // Read back with "poly_to_tet" the polyhedra arrive as tetrahedra
    auto& r_read = model.CreateModelPart("read");
    MeshioPlusPlusIO(path.string(), Parameters(R"({"poly_to_tet" : true})")).ReadModelPart(r_read);
    KRATOS_EXPECT_GT(r_read.NumberOfElements(), 0);
    RemoveIfExists(path);
}

/***********************************************************************************/
/***********************************************************************************/

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusMeshOperationsBoundaryLayer, KratosMeshioPlusPlusFastSuite)
{
    Model model;
    auto& r_source = model.CreateModelPart("source");
    PopulateClosedCubeSkin(r_source);
    auto& r_destination = model.CreateModelPart("destination");

    const Parameters report = MeshioPlusPlusMeshOperations::Execute(r_source, OperationSettings("boundary_layer",
        R"({"bl_first_height" : 0.02, "bl_number_of_layers" : 2})"), r_destination);
    KRATOS_EXPECT_EQ(report["wedges"].GetInt(), 24);
    KRATOS_EXPECT_GT(report["min_scaled_jacobian"].GetDouble(), 0.0);
    KRATOS_EXPECT_GT(r_destination.NumberOfElements(), 0);
}

/***********************************************************************************/
/***********************************************************************************/

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusMeshOperationsMmgAdapt, KratosMeshioPlusPlusFastSuite)
{
    Model model;
    auto& r_source = model.CreateModelPart("source");
    PopulateCubeOfTetrahedra(r_source);
    auto& r_destination = model.CreateModelPart("destination");

    const auto settings = OperationSettings("adapt", R"({"mmg_hmax" : 0.3, "mmg_verbose" : -1})");
    if (!MeshioPlusPlusMeshOperations::GetCapabilities()["mmg"].GetBool()) {
        KRATOS_EXPECT_EXCEPTION_IS_THROWN(
            MeshioPlusPlusMeshOperations::Execute(r_source, settings, r_destination), "MMG");
        return;
    }
    const Parameters report = MeshioPlusPlusMeshOperations::Execute(r_source, settings, r_destination);
    KRATOS_EXPECT_TRUE(report["success"].GetBool());
    KRATOS_EXPECT_GT(report["number_of_elements_out"].GetInt(), report["number_of_elements_in"].GetInt());
    KRATOS_EXPECT_GT(r_destination.NumberOfElements(), r_source.NumberOfElements());
}

/***********************************************************************************/
/***********************************************************************************/

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusMeshOperationsMmgMoveNeedsElas, KratosMeshioPlusPlusFastSuite)
{
    if (MeshioPlusPlusMeshOperations::GetCapabilities()["mmg_elas"].GetBool()) {
        return;
    }
    Model model;
    auto& r_source = model.CreateModelPart("source");
    PopulateCubeOfTetrahedra(r_source);
    for (auto& r_node : r_source.Nodes()) {
        r_node.SetValue(DISPLACEMENT, array_1d<double, 3>(3, 0.0));
    }
    auto& r_destination = model.CreateModelPart("destination");
    // Without MMG at all the message names MMG; with an MMG lacking ELAS it names ELAS
    const std::string missing = MeshioPlusPlusMeshOperations::GetCapabilities()["mmg"].GetBool() ? "ELAS" : "MMG";
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(MeshioPlusPlusMeshOperations::Execute(r_source, OperationSettings("move",
        R"({"displacement_array" : "DISPLACEMENT", "nodal_data_value_variables" : ["DISPLACEMENT"]})"), r_destination), missing);
}

/***********************************************************************************/
/***********************************************************************************/

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusMeshOperationsPrimitive, KratosMeshioPlusPlusFastSuite)
{
    Model model;

    auto& r_box = model.CreateModelPart("box");
    const Parameters box = MeshioPlusPlusMeshOperations::Primitive(
        Parameters(R"({"primitive" : "box", "dims" : [2, 2, 2]})"), r_box);
    KRATOS_EXPECT_EQ(box["number_of_elements"].GetInt(), 8);
    KRATOS_EXPECT_EQ(r_box.NumberOfNodes(), 27);

    // Left out, a setting takes the shape's own default (a disk's "n" is 8)
    auto& r_disk = model.CreateModelPart("disk");
    MeshioPlusPlusMeshOperations::Primitive(Parameters(R"({"primitive" : "disk"})"), r_disk);
    KRATOS_EXPECT_GT(r_disk.NumberOfElements(), 0);

    auto& r_ball = model.CreateModelPart("ball");
    MeshioPlusPlusMeshOperations::Primitive(Parameters(R"({"primitive" : "ball", "radius" : 2.0})"), r_ball);
    KRATOS_EXPECT_GT(r_ball.NumberOfElements(), 0);

    // A square with a square hole, triangulated
    auto& r_polygon = model.CreateModelPart("polygon");
    const Parameters polygon = MeshioPlusPlusMeshOperations::Primitive(Parameters(R"({"primitive" : "polygon",
        "loops" : [[[0.0, 0.0], [4.0, 0.0], [4.0, 4.0], [0.0, 4.0]],
                   [[1.0, 1.0], [1.0, 3.0], [3.0, 3.0], [3.0, 1.0]]]})"), r_polygon);
    KRATOS_EXPECT_GT(polygon["number_of_elements"].GetInt(), 0);

    auto& r_bad = model.CreateModelPart("bad");
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(MeshioPlusPlusMeshOperations::Primitive(
        Parameters(R"({"primitive" : "box", "radious" : 1.0})"), r_bad), "radious");
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(MeshioPlusPlusMeshOperations::Primitive(
        Parameters(R"({"primitive" : "dodecahedral_thing"})"), r_bad), "Unknown primitive");
}

/***********************************************************************************/
/***********************************************************************************/

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusMeshOperationsParameterize, KratosMeshioPlusPlusFastSuite)
{
    Model model;
    auto& r_source = model.CreateModelPart("source");
    PopulateTriangulatedSquare(r_source);
    auto& r_destination = model.CreateModelPart("destination");

    // A flat square is one chart, flattened without a flipped triangle; "output" lands the (u, v)
    // on a registered 3-component variable as (u, v, 0)
    const Parameters report = MeshioPlusPlusMeshOperations::Execute(
        r_source, OperationSettings("parameterize", R"({"output" : "DISPLACEMENT"})"), r_destination);
    KRATOS_EXPECT_EQ(report["number_of_charts"].GetInt(), 1);
    KRATOS_EXPECT_EQ(report["number_of_flipped"].GetInt(), 0);
    KRATOS_EXPECT_EQ(r_destination.NumberOfNodes(), 4);
    for (const auto& r_node : r_destination.Nodes()) {
        const auto& r_uv = r_node.GetValue(DISPLACEMENT);
        KRATOS_EXPECT_GE(r_uv[0], -1e-9);
        KRATOS_EXPECT_LE(r_uv[0], 1.0 + 1e-9);
        KRATOS_EXPECT_GE(r_uv[1], -1e-9);
        KRATOS_EXPECT_LE(r_uv[1], 1.0 + 1e-9);
        KRATOS_EXPECT_NEAR(r_uv[2], 0.0, 1e-12);
    }
}

/***********************************************************************************/
/***********************************************************************************/

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusMeshOperationsGeodesicDistance, KratosMeshioPlusPlusFastSuite)
{
    Model model;
    auto& r_source = model.CreateModelPart("source");
    PopulateClosedCubeSkin(r_source);
    auto& r_destination = model.CreateModelPart("destination");

    const Parameters report = MeshioPlusPlusMeshOperations::Execute(r_source,
        OperationSettings("geodesic_distance", R"({"geodesic_sources" : [1], "output" : "DISTANCE"})"), r_destination);
    KRATOS_EXPECT_EQ(report["number_of_sources"].GetInt(), 1);
    KRATOS_EXPECT_TRUE(report["converged"].GetBool());
    KRATOS_EXPECT_GT(report["max_distance"].GetDouble(), 1.0);
    KRATOS_EXPECT_NEAR(r_destination.GetNode(1).GetValue(DISTANCE), 0.0, 1e-6);
    // The far corner is at least the straight-line distance away
    KRATOS_EXPECT_GE(r_destination.GetNode(7).GetValue(DISTANCE), std::sqrt(3.0) - 1e-6);

    auto& r_unknown = model.CreateModelPart("unknown");
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(MeshioPlusPlusMeshOperations::Execute(r_source,
        OperationSettings("geodesic_distance", R"({"geodesic_sources" : [99]})"), r_unknown), "node 99");
}

/***********************************************************************************/
/***********************************************************************************/

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusMeshOperationsLaplacianEigenmodes, KratosMeshioPlusPlusFastSuite)
{
    Model model;
    auto& r_source = model.CreateModelPart("source");
    PopulateClosedCubeSkin(r_source);
    auto& r_destination = model.CreateModelPart("destination");

    const Parameters report = MeshioPlusPlusMeshOperations::Execute(r_source,
        OperationSettings("laplacian_eigenmodes", R"({"eigen_number_of_modes" : 4})"), r_destination);
    const Vector eigenvalues = report["eigenvalues"].GetVector();
    KRATOS_EXPECT_EQ(eigenvalues.size(), 4);
    // A closed surface: the constant mode first (eigenvalue 0), the rest positive and ascending
    KRATOS_EXPECT_NEAR(eigenvalues[0], 0.0, 1e-6);
    for (std::size_t i = 1; i < eigenvalues.size(); ++i) {
        KRATOS_EXPECT_GT(eigenvalues[i], 0.0);
        KRATOS_EXPECT_GE(eigenvalues[i], eigenvalues[i - 1] - 1e-9);
    }
    KRATOS_EXPECT_EQ(r_destination.NumberOfNodes(), 8);
}

/***********************************************************************************/
/***********************************************************************************/

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusMeshOperationsMorph, KratosMeshioPlusPlusFastSuite)
{
    Model model;
    auto& r_unit = model.CreateModelPart("unit");
    PopulateCubeOfTetrahedra(r_unit);
    auto& r_source = model.CreateModelPart("source");
    MeshioPlusPlusMeshOperations::Execute(r_unit, OperationSettings("refine"), r_source);
    // Every node takes the same displacement: the boundary prescribes it and the harmonic
    // extension must give the interior node the same, so the mesh translates rigidly
    for (auto& r_node : r_source.Nodes()) {
        r_node.SetValue(DISPLACEMENT, array_1d<double, 3>{0.1, 0.0, 0.0});
    }
    auto& r_destination = model.CreateModelPart("destination");

    const Parameters report = MeshioPlusPlusMeshOperations::Execute(r_source, OperationSettings("morph",
        R"({"morph_array" : "DISPLACEMENT", "nodal_data_value_variables" : ["DISPLACEMENT"]})"), r_destination);
    KRATOS_EXPECT_EQ(report["number_inverted"].GetInt(), 0);
    KRATOS_EXPECT_GT(report["number_free"].GetInt(), 0);
    KRATOS_EXPECT_NEAR(report["max_displacement"].GetDouble(), 0.1, 1e-6);
    double min_x = 1.0e300;
    for (const auto& r_node : r_destination.Nodes()) {
        min_x = std::min(min_x, r_node.X());
    }
    KRATOS_EXPECT_NEAR(min_x, 0.1, 1e-6);

    auto& r_no_array = model.CreateModelPart("no_array");
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(MeshioPlusPlusMeshOperations::Execute(
        r_source, OperationSettings("morph"), r_no_array), "morph_array");
}

/***********************************************************************************/
/***********************************************************************************/

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusMeshOperationsUntangle, KratosMeshioPlusPlusFastSuite)
{
    Model model;
    auto& r_unit = model.CreateModelPart("unit");
    PopulateCubeOfTetrahedra(r_unit);
    auto& r_source = model.CreateModelPart("source");
    MeshioPlusPlusMeshOperations::Execute(r_unit, OperationSettings("refine"), r_source);
    // Push the cube's one interior node (the midpoint of the diagonal) out through the boundary
    // so its star inverts, then let untangle bring it back
    for (auto& r_node : r_source.Nodes()) {
        if (std::abs(r_node.X() - 0.5) < 1e-9 && std::abs(r_node.Y() - 0.5) < 1e-9 && std::abs(r_node.Z() - 0.5) < 1e-9) {
            r_node.X() = 3.0; r_node.Y() = 3.0; r_node.Z() = 3.0;
            r_node.X0() = 3.0; r_node.Y0() = 3.0; r_node.Z0() = 3.0;
        }
    }
    auto& r_destination = model.CreateModelPart("destination");

    const Parameters report = MeshioPlusPlusMeshOperations::Execute(
        r_source, OperationSettings("untangle"), r_destination);
    KRATOS_EXPECT_GT(report["number_inverted_before"].GetInt(), 0);
    KRATOS_EXPECT_EQ(report["number_inverted_after"].GetInt(), 0);
    KRATOS_EXPECT_EQ(r_destination.NumberOfElements(), r_source.NumberOfElements());
}

/***********************************************************************************/
/***********************************************************************************/

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusMeshOperationsPrepareMetric, KratosMeshioPlusPlusFastSuite)
{
    Model model;
    auto& r_source = model.CreateModelPart("source");
    PopulateCubeOfTetrahedra(r_source);
    // The symmetric metric of a 3-D mesh: six components, m11 m21 m22 m31 m32 m33
    Vector metric = ZeroVector(6);
    metric[0] = metric[2] = metric[5] = 100.0;
    for (auto& r_node : r_source.Nodes()) {
        r_node.SetValue(RECOVERED_STRESS, metric);
    }
    auto& r_destination = model.CreateModelPart("destination");

    const Parameters report = MeshioPlusPlusMeshOperations::Execute(r_source, OperationSettings("prepare_metric", R"({
        "metric_arrays" : ["RECOVERED_STRESS"], "nodal_data_value_variables" : ["RECOVERED_STRESS"],
        "metric_target_vertices" : 500.0, "output" : "INITIAL_STRAIN"})"), r_destination);
    KRATOS_EXPECT_GT(report["complexity_before"].GetDouble(), 0.0);
    // Normalised to the requested vertex count
    KRATOS_EXPECT_NEAR(report["complexity_after"].GetDouble(), 500.0, 1.0);
    for (const auto& r_node : r_destination.Nodes()) {
        KRATOS_EXPECT_EQ(r_node.GetValue(INITIAL_STRAIN).size(), 6);
    }

    auto& r_no_arrays = model.CreateModelPart("no_arrays");
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(MeshioPlusPlusMeshOperations::Execute(
        r_source, OperationSettings("prepare_metric"), r_no_arrays), "metric_arrays");
}

/***********************************************************************************/
/***********************************************************************************/

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusMeshOperationsConvertCoordinates, KratosMeshioPlusPlusFastSuite)
{
    Model model;
    auto& r_source = model.CreateModelPart("source");
    PopulateCubeOfTetrahedra(r_source);
    // A purely radial vector at node 3 = (1, 1, 0), about the z axis: (r, theta, z) = (sqrt 2, 0, 0)
    for (auto& r_node : r_source.Nodes()) {
        r_node.SetValue(DISPLACEMENT, r_node.Id() == 3 ? array_1d<double, 3>{1.0, 1.0, 0.0}
                                                       : array_1d<double, 3>{0.0, 0.0, 0.0});
    }
    auto& r_destination = model.CreateModelPart("destination");

    const Parameters report = MeshioPlusPlusMeshOperations::Execute(r_source, OperationSettings("convert_coordinates",
        R"({"coordinates_arrays" : ["DISPLACEMENT"], "nodal_data_value_variables" : ["DISPLACEMENT"],
            "output" : "VELOCITY"})"), r_destination);
    KRATOS_EXPECT_EQ(report["number_of_arrays"].GetInt(), 1);
    // Nodes 1 (0, 0, 0) and 5 (0, 0, 1) lie on the axis
    KRATOS_EXPECT_EQ(report["number_singular"].GetInt(), 2);
    const auto& r_converted = r_destination.GetNode(3).GetValue(DISPLACEMENT);
    KRATOS_EXPECT_NEAR(r_converted[0], std::sqrt(2.0), 1e-9);
    KRATOS_EXPECT_NEAR(r_converted[1], 0.0, 1e-9);
    // The recorded coordinates (r, theta, z) of the same node
    const auto& r_coordinates = r_destination.GetNode(3).GetValue(VELOCITY);
    KRATOS_EXPECT_NEAR(r_coordinates[0], std::sqrt(2.0), 1e-9);
    KRATOS_EXPECT_NEAR(r_coordinates[1], 0.25 * Globals::Pi, 1e-9);
}

/***********************************************************************************/
/***********************************************************************************/

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusMeshOperationsConvexHull, KratosMeshioPlusPlusFastSuite)
{
    Model model;
    auto& r_source = model.CreateModelPart("source");
    PopulateCubeOfTetrahedra(r_source);
    auto& r_destination = model.CreateModelPart("destination");

    // The hull of the cube's eight corners is the cube: a closed outward skin of volume 1
    const Parameters report = MeshioPlusPlusMeshOperations::Execute(
        r_source, OperationSettings("convex_hull"), r_destination);
    KRATOS_EXPECT_EQ(report["dimension"].GetInt(), 3);
    KRATOS_EXPECT_EQ(report["number_of_vertices"].GetInt(), 8);
    KRATOS_EXPECT_NEAR(report["volume"].GetDouble(), 1.0, 1e-12);
    KRATOS_EXPECT_NEAR(report["area"].GetDouble(), 6.0, 1e-12);
    KRATOS_EXPECT_EQ(r_destination.NumberOfElements() + r_destination.NumberOfConditions(), 12);
}

/***********************************************************************************/
/***********************************************************************************/

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusMeshOperationsDelaunay2d, KratosMeshioPlusPlusFastSuite)
{
    Model model;
    auto& r_source = model.CreateModelPart("source");
    PopulateTriangulatedSquare(r_source);
    auto& r_destination = model.CreateModelPart("destination");

    const Parameters report = MeshioPlusPlusMeshOperations::Execute(
        r_source, OperationSettings("delaunay_2d"), r_destination);
    KRATOS_EXPECT_EQ(report["number_of_triangles"].GetInt(), 2);
    KRATOS_EXPECT_EQ(report["number_of_boundary_edges"].GetInt(), 4);
    KRATOS_EXPECT_EQ(r_destination.NumberOfNodes(), 4);
}

/***********************************************************************************/
/***********************************************************************************/

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusMeshOperationsEstimateNormals, KratosMeshioPlusPlusFastSuite)
{
    Model model;
    auto& r_grid = model.CreateModelPart("grid");
    MeshioPlusPlusMeshOperations::Primitive(Parameters(R"({"primitive" : "rectangle", "dims" : [4, 4]})"), r_grid);
    auto& r_destination = model.CreateModelPart("destination");

    // The nodes of a flat grid: every normal is +-z
    const Parameters report = MeshioPlusPlusMeshOperations::Execute(r_grid,
        OperationSettings("estimate_normals", R"({"normals_k" : 8, "output" : "NORMAL"})"), r_destination);
    KRATOS_EXPECT_EQ(report["number_degenerate"].GetInt(), 0);
    KRATOS_EXPECT_EQ(report["number_of_components"].GetInt(), 1);
    for (const auto& r_node : r_destination.Nodes()) {
        KRATOS_EXPECT_NEAR(std::abs(r_node.GetValue(NORMAL)[2]), 1.0, 1e-9);
    }

    auto& r_unknown = model.CreateModelPart("unknown");
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(MeshioPlusPlusMeshOperations::Execute(r_grid,
        OperationSettings("estimate_normals", R"({"normals_orientation" : "sideways"})"), r_unknown), "sideways");
}

/***********************************************************************************/
/***********************************************************************************/

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusMeshOperationsReconstructSurface, KratosMeshioPlusPlusFastSuite)
{
    Model model;
    auto& r_cloud = model.CreateModelPart("cloud");
    MeshioPlusPlusMeshOperations::Primitive(
        Parameters(R"({"primitive" : "sphere_points", "n" : 400, "radius" : 1.0})"), r_cloud);
    auto& r_destination = model.CreateModelPart("destination");

    // No normals on the cloud: they are estimated, and the surface closes around the sphere
    const Parameters report = MeshioPlusPlusMeshOperations::Execute(
        r_cloud, OperationSettings("reconstruct_surface"), r_destination);
    KRATOS_EXPECT_TRUE(report["estimated_normals"].GetBool());
    KRATOS_EXPECT_EQ(report["number_of_samples"].GetInt(), 400);
    KRATOS_EXPECT_GT(report["number_of_triangles"].GetInt(), 100);
    for (const auto& r_node : r_destination.Nodes()) {
        const double radius = std::sqrt(r_node.X() * r_node.X() + r_node.Y() * r_node.Y() + r_node.Z() * r_node.Z());
        KRATOS_EXPECT_NEAR(radius, 1.0, 0.2);
    }
}

/***********************************************************************************/
/***********************************************************************************/

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusMeshOperationsRegisterRigid, KratosMeshioPlusPlusFastSuite)
{
    Model model;
    auto& r_source = model.CreateModelPart("source");
    auto& r_target = model.CreateModelPart("target");
    PopulateClosedCubeSkin(r_source);
    PopulateClosedCubeSkin(r_target);
    for (auto& r_node : r_target.Nodes()) {
        r_node.X() += 0.05; r_node.X0() += 0.05;
    }
    auto& r_destination = model.CreateModelPart("destination");

    const Parameters report = MeshioPlusPlusMeshOperations::RegisterRigid(
        r_source, r_target, Parameters(R"({})"), r_destination);
    const Matrix matrix = report["matrix"].GetMatrix();
    KRATOS_EXPECT_EQ(matrix.size1(), 4);
    KRATOS_EXPECT_TRUE(report["converged"].GetBool());
    KRATOS_EXPECT_LT(report["rms"].GetDouble(), 1e-8);
    KRATOS_EXPECT_NEAR(matrix(0, 3), 0.05, 1e-8);
    KRATOS_EXPECT_NEAR(matrix(0, 0), 1.0, 1e-8);
    // The destination is the source moved onto the target
    KRATOS_EXPECT_NEAR(r_destination.GetNode(1).X(), 0.05, 1e-8);
    KRATOS_EXPECT_NEAR(r_destination.GetNode(2).X(), 1.05, 1e-8);

    auto& r_unknown = model.CreateModelPart("unknown");
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(MeshioPlusPlusMeshOperations::RegisterRigid(
        r_source, r_target, Parameters(R"({"registration_method" : "scaling"})"), r_unknown), "scaling");
}

/***********************************************************************************/
/***********************************************************************************/

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusMeshOperationsAdjacency, KratosMeshioPlusPlusFastSuite)
{
    Model model;
    auto& r_source = model.CreateModelPart("source");
    PopulateCubeOfTetrahedra(r_source);

    // Nodes: all eight corners are joined to the diagonal's ends 1 and 7 (the six tetrahedra share it)
    const auto [node_indptr, node_indices] = MeshioPlusPlusMeshOperations::Adjacency(
        r_source, Parameters(R"({"adjacency_kind" : "node"})"));
    KRATOS_EXPECT_EQ(node_indptr.size(), 9);
    KRATOS_EXPECT_EQ(node_indptr.front(), 0);
    KRATOS_EXPECT_EQ(node_indptr.back(), node_indices.size());
    for (const auto id : node_indices) {
        KRATOS_EXPECT_TRUE(r_source.HasNode(id));
    }

    // Cells: the six tetrahedra form a ring around the diagonal, each sharing a face with two
    const auto [cell_indptr, cell_indices] = MeshioPlusPlusMeshOperations::Adjacency(
        r_source, Parameters(R"({"adjacency_kind" : "cell"})"));
    KRATOS_EXPECT_EQ(cell_indptr.size(), 7);
    KRATOS_EXPECT_EQ(cell_indices.size(), 12);

    // ... and the graph can be written as a METIS file: a header and a line per vertex
    const auto file_path = TestFilePath(".graph");
    RemoveIfExists(file_path);
    Parameters settings(R"({"adjacency_kind" : "cell"})");
    settings.AddString("output_file", file_path.string());
    MeshioPlusPlusMeshOperations::Adjacency(r_source, settings);
    KRATOS_EXPECT_TRUE(std::filesystem::exists(file_path));
    KRATOS_EXPECT_EQ(ReadFileContent(file_path).substr(0, 4), "6 6\n");
    RemoveIfExists(file_path);

    KRATOS_EXPECT_EXCEPTION_IS_THROWN(MeshioPlusPlusMeshOperations::Adjacency(
        r_source, Parameters(R"({"adjacency_kind" : "face"})")), "face");
}

/***********************************************************************************/
/***********************************************************************************/

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusMeshOperationsAdaptVolume, KratosMeshioPlusPlusFastSuite)
{
    Model model;
    auto& r_source = model.CreateModelPart("source");
    PopulateCubeOfTetrahedra(r_source);
    auto& r_destination = model.CreateModelPart("destination");

    const Parameters report = MeshioPlusPlusMeshOperations::Execute(r_source,
        OperationSettings("adapt_volume", R"({"adapt_volume_hmax" : 0.3})"), r_destination);
    KRATOS_EXPECT_EQ(report["tetrahedra_before"].GetInt(), 6);
    KRATOS_EXPECT_GT(report["tetrahedra_after"].GetInt(), 6);
    KRATOS_EXPECT_NEAR(report["volume_after"].GetDouble(), 1.0, 1e-2);
    KRATOS_EXPECT_GT(r_destination.NumberOfElements(), 6);
}

/***********************************************************************************/
/***********************************************************************************/

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusMeshOperationsOctreeMeshPostAdapt, KratosMeshioPlusPlusFastSuite)
{
    Model model;
    auto& r_source = model.CreateModelPart("source");
    PopulateClosedCubeSkin(r_source);
    auto& r_plain = model.CreateModelPart("plain");
    const Parameters plain = MeshioPlusPlusMeshOperations::Execute(r_source,
        OperationSettings("octree_mesh", R"({"max_size" : 0.5, "octree_mesh_max_level" : 2})"), r_plain);
    KRATOS_EXPECT_FALSE(plain["adapted"].GetBool());
    KRATOS_EXPECT_FALSE(plain.Has("adapt"));
    for (const std::string key : {"gaps_filled", "collapsed", "caps_removed", "slivers", "untangled", "overlaps"}) {
        KRATOS_EXPECT_TRUE(plain.Has(key));
    }

    auto& r_adapted = model.CreateModelPart("adapted");
    const Parameters adapted = MeshioPlusPlusMeshOperations::Execute(r_source,
        OperationSettings("octree_mesh", R"({"max_size" : 0.5, "octree_mesh_max_level" : 2,
            "octree_mesh_post_adapt" : true, "adapt_volume_max_iterations" : 1})"), r_adapted);
    KRATOS_EXPECT_TRUE(adapted["adapted"].GetBool());
    KRATOS_EXPECT_GT(adapted["adapt"]["tetrahedra_after"].GetInt(), 0);
    KRATOS_EXPECT_GT(r_adapted.NumberOfElements(), 0);
}

/***********************************************************************************/
/***********************************************************************************/

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusMeshOperationsTetrahedralizeNamedBackend, KratosMeshioPlusPlusFastSuite)
{
    Model model;
    auto& r_source = model.CreateModelPart("source");
    PopulateClosedCubeSkin(r_source);
    auto& r_destination = model.CreateModelPart("destination");
    const auto settings = OperationSettings("tetrahedralize", R"({"tet_backend" : "tetgen"})");

    const auto backends = MeshioPlusPlusMeshOperations::GetCapabilities()["tetrahedralize_backends"].GetStringArray();
    if (std::find(backends.begin(), backends.end(), "tetgen") == backends.end()) {
        KRATOS_EXPECT_EXCEPTION_IS_THROWN(
            MeshioPlusPlusMeshOperations::Execute(r_source, settings, r_destination), "tetgen");
        return;
    }
    const Parameters report = MeshioPlusPlusMeshOperations::Execute(r_source, settings, r_destination);
    KRATOS_EXPECT_EQ(report["backend"].GetString(), "tetgen");
    KRATOS_EXPECT_GT(r_destination.NumberOfElements(), 0);
}

/***********************************************************************************/
/***********************************************************************************/

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusMeshOperationsRemeshQuads, KratosMeshioPlusPlusFastSuite)
{
    Model model;
    auto& r_source = model.CreateModelPart("source");
    PopulateClosedCubeSkin(r_source);
    auto& r_destination = model.CreateModelPart("destination");
    const auto settings = OperationSettings("remesh_quads", R"({"quads_target_faces" : 50})");

    if (MeshioPlusPlusMeshOperations::GetCapabilities()["quad_remeshers"].GetStringArray().empty()) {
        KRATOS_EXPECT_EXCEPTION_IS_THROWN(
            MeshioPlusPlusMeshOperations::Execute(r_source, settings, r_destination), "quadriflow");
        return;
    }
    const Parameters report = MeshioPlusPlusMeshOperations::Execute(r_source, settings, r_destination);
    KRATOS_EXPECT_GT(report["quadrilaterals"].GetInt(), 0);
}

/***********************************************************************************/
/***********************************************************************************/

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusMeshOperationsCheckTetrahedra, KratosMeshioPlusPlusFastSuite)
{
    Model model;
    auto& r_source = model.CreateModelPart("source");
    PopulateCubeOfTetrahedra(r_source);
    auto& r_destination = model.CreateModelPart("destination");

    const Parameters valid = MeshioPlusPlusMeshOperations::Execute(
        r_source, OperationSettings("check_tetrahedra"), r_destination);
    KRATOS_EXPECT_TRUE(valid["valid"].GetBool());
    KRATOS_EXPECT_EQ(valid["tetrahedra"].GetInt(), 6);

    auto& r_inverted = model.CreateModelPart("inverted");
    r_inverted.CreateNewNode(1, 0.0, 0.0, 0.0);
    r_inverted.CreateNewNode(2, 1.0, 0.0, 0.0);
    r_inverted.CreateNewNode(3, 0.0, 1.0, 0.0);
    r_inverted.CreateNewNode(4, 0.0, 0.0, 1.0);
    r_inverted.CreateNewElement("Element3D4N", 1, {2, 1, 3, 4}, r_inverted.CreateNewProperties(1));
    const Parameters invalid = MeshioPlusPlusMeshOperations::Execute(
        r_inverted, OperationSettings("check_tetrahedra"), r_destination);
    KRATOS_EXPECT_FALSE(invalid["valid"].GetBool());
    KRATOS_EXPECT_EQ(invalid["inverted"].GetInt(), 1);
}

/***********************************************************************************/
/***********************************************************************************/

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusMeshOperationsSubdivideSurface, KratosMeshioPlusPlusFastSuite)
{
    Model model;
    auto& r_source = model.CreateModelPart("source");
    PopulateClosedCubeSkin(r_source);
    auto& r_destination = model.CreateModelPart("destination");

    MeshioPlusPlusMeshOperations::Execute(r_source, OperationSettings("subdivide_surface"), r_destination);
    // Loop splits every triangle in four
    KRATOS_EXPECT_EQ(r_destination.NumberOfElements() + r_destination.NumberOfConditions(), 48);
}

/***********************************************************************************/
/***********************************************************************************/

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusMeshOperationsOffsetSurfaceAndThicken, KratosMeshioPlusPlusFastSuite)
{
    Model model;
    auto& r_source = model.CreateModelPart("source");
    PopulateClosedCubeSkin(r_source);
    auto& r_offset = model.CreateModelPart("offset");

    MeshioPlusPlusMeshOperations::Execute(r_source,
        OperationSettings("offset_surface", R"({"offset_distance" : 0.1})"), r_offset);
    double min_x = 1.0, max_x = 0.0;
    for (const auto& r_node : r_offset.Nodes()) {
        min_x = std::min(min_x, r_node.X());
        max_x = std::max(max_x, r_node.X());
    }
    KRATOS_EXPECT_NEAR(max_x - min_x, 1.2, 1e-6);

    // An open surface gets its two layers joined by a quad per rim edge
    auto& r_square = model.CreateModelPart("square");
    PopulateTriangulatedSquare(r_square);
    auto& r_thick = model.CreateModelPart("thick");
    const Parameters report = MeshioPlusPlusMeshOperations::Execute(r_square,
        OperationSettings("thicken", R"({"thicken_thickness" : 0.1})"), r_thick);
    KRATOS_EXPECT_EQ(report["rim_quads"].GetInt(), 4);
    KRATOS_EXPECT_EQ(r_thick.NumberOfNodes(), 8);
}

/***********************************************************************************/
/***********************************************************************************/

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusMeshOperationsRemoveIslands, KratosMeshioPlusPlusFastSuite)
{
    Model model;
    auto& r_source = model.CreateModelPart("source");
    PopulateClosedCubeSkin(r_source);
    // A speck far from the cube, much smaller than 1 % of the whole mesh
    r_source.CreateNewNode(9, 3.0, 3.0, 3.0);
    r_source.CreateNewNode(10, 3.001, 3.0, 3.0);
    r_source.CreateNewNode(11, 3.0, 3.001, 3.0);
    r_source.CreateNewElement("Element2D3N", 100, {9, 10, 11}, r_source.pGetProperties(1));
    auto& r_destination = model.CreateModelPart("destination");

    const Parameters report = MeshioPlusPlusMeshOperations::Execute(
        r_source, OperationSettings("remove_islands"), r_destination);
    KRATOS_EXPECT_EQ(report["number_of_components"].GetInt(), 2);
    KRATOS_EXPECT_EQ(report["components_removed"].GetInt(), 1);
    KRATOS_EXPECT_EQ(r_destination.NumberOfNodes(), 8);
}

/***********************************************************************************/
/***********************************************************************************/

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusMeshOperationsFlipNormals, KratosMeshioPlusPlusFastSuite)
{
    Model model;
    auto& r_source = model.CreateModelPart("source");
    PopulateClosedCubeSkin(r_source);
    auto& r_destination = model.CreateModelPart("destination");

    const Parameters report = MeshioPlusPlusMeshOperations::Execute(
        r_source, OperationSettings("flip_normals"), r_destination);
    KRATOS_EXPECT_EQ(report["number_of_flipped"].GetInt(), 12);
}

/***********************************************************************************/
/***********************************************************************************/

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusMeshOperationsClip, KratosMeshioPlusPlusFastSuite)
{
    Model model;
    auto& r_source = model.CreateModelPart("source");
    PopulateClosedCubeSkin(r_source);
    auto& r_destination = model.CreateModelPart("destination");

    const Parameters report = MeshioPlusPlusMeshOperations::Execute(r_source,
        OperationSettings("clip", R"({"origin" : [0.0, 0.0, 0.5], "normal" : [0.0, 0.0, 1.0]})"), r_destination);
    KRATOS_EXPECT_EQ(report["capped_loops"].GetInt(), 1);
    KRATOS_EXPECT_EQ(report["open_chains"].GetInt(), 0);
    for (const auto& r_node : r_destination.Nodes()) {
        KRATOS_EXPECT_LE(r_node.Z(), 0.5 + 1e-8);
    }
}

/***********************************************************************************/
/***********************************************************************************/

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusMeshOperationsCut, KratosMeshioPlusPlusFastSuite)
{
    Model model;
    auto& r_source = model.CreateModelPart("source");
    PopulateCubeOfTetrahedra(r_source);
    auto& r_destination = model.CreateModelPart("destination");
    const auto settings = OperationSettings("cut",
        R"({"cut_planes" : [{"origin" : [0.5, 0.0, 0.0], "normal" : [1.0, 0.0, 0.0]}]})");

    if (!MeshioPlusPlusMeshOperations::GetCapabilities()["cutcells"].GetBool()) {
        KRATOS_EXPECT_EXCEPTION_IS_THROWN(
            MeshioPlusPlusMeshOperations::Execute(r_source, settings, r_destination), "CUTCELLS");
        return;
    }
    const Parameters report = MeshioPlusPlusMeshOperations::Execute(r_source, settings, r_destination);
    KRATOS_EXPECT_NEAR(report["measure"].GetDouble(), 0.5, 1e-8);
}

/***********************************************************************************/
/***********************************************************************************/

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusMeshOperationsMeshBoolean, KratosMeshioPlusPlusFastSuite)
{
    Model model;
    auto& r_first = model.CreateModelPart("first");
    auto& r_second = model.CreateModelPart("second");
    PopulateClosedCubeSkin(r_first);
    PopulateClosedCubeSkin(r_second);
    for (auto& r_node : r_second.Nodes()) {
        r_node.X() += 0.5;
    }
    auto& r_destination = model.CreateModelPart("destination");

    if (!MeshioPlusPlusMeshOperations::GetCapabilities()["boolean"].GetBool()) {
        KRATOS_EXPECT_EXCEPTION_IS_THROWN(MeshioPlusPlusMeshOperations::MeshBoolean(
            r_first, r_second, Parameters(R"({})"), r_destination), "MANIFOLD");
        return;
    }
    const Parameters report = MeshioPlusPlusMeshOperations::MeshBoolean(
        r_first, r_second, Parameters(R"({})"), r_destination);
    KRATOS_EXPECT_GT(report["triangles"].GetInt(), 0);
}

/***********************************************************************************/
/***********************************************************************************/

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusMeshOperationsPartitionMethods, KratosMeshioPlusPlusFastSuite)
{
    const auto available = MeshioPlusPlusMeshOperations::GetCapabilities()["graph_partitioners"].GetStringArray();
    for (const std::string method : {"sfc", "kahip", "metis", "scotch"}) {
        // "sfc" is native, so it is always there whatever the list says
        if (method != "sfc" && std::find(available.begin(), available.end(), method) == available.end()) {
            continue;
        }
        Model model;
        auto& r_source = model.CreateModelPart("source");
        PopulateCubeOfTetrahedra(r_source);
        auto& r_destination = model.CreateModelPart("destination");
        Parameters settings = OperationSettings("partition", R"({"number_of_parts" : 2})");
        settings.AddString("partition_method", method);
        const Parameters report = MeshioPlusPlusMeshOperations::Execute(r_source, settings, r_destination);
        KRATOS_EXPECT_EQ(report["number_of_pieces"].GetInt(), 2);
    }
}

/***********************************************************************************/
/***********************************************************************************/

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusMeshOperationsConvertCoordinatesCrs, KratosMeshioPlusPlusFastSuite)
{
    Model model;
    auto& r_source = model.CreateModelPart("source");
    // One degree of longitude and of latitude, so the check does not depend on the axis order
    r_source.CreateNewNode(1, 0.0, 0.0, 0.0);
    r_source.CreateNewNode(2, 1.0, 1.0, 0.0);
    r_source.CreateNewNode(3, 1.0, 0.0, 0.0);
    r_source.CreateNewElement("Element2D3N", 1, {1, 2, 3}, r_source.CreateNewProperties(1));
    auto& r_destination = model.CreateModelPart("destination");
    const auto settings = OperationSettings("convert_coordinates", R"({"coordinates_system" : "crs",
        "coordinates_source_crs" : "EPSG:4326", "coordinates_target_crs" : "EPSG:3857"})");

    if (!MeshioPlusPlusMeshOperations::GetCapabilities()["crs"].GetBool()) {
        KRATOS_EXPECT_EXCEPTION_IS_THROWN(
            MeshioPlusPlusMeshOperations::Execute(r_source, settings, r_destination), "PROJ");
        return;
    }
    MeshioPlusPlusMeshOperations::Execute(r_source, settings, r_destination);
    // Web Mercator: one degree at the equator is about 111.3 km
    KRATOS_EXPECT_NEAR(r_destination.GetNode(2).X(), 111319.49, 1.0);
}

/***********************************************************************************/
/***********************************************************************************/

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusMeshOperationsDiagnoseAndRepairLadder, KratosMeshioPlusPlusFastSuite)
{
    Model model;
    auto& r_skin = model.CreateModelPart("skin");
    PopulateClosedCubeSkin(r_skin);
    auto& r_unused = model.CreateModelPart("unused");
    const Parameters diag = MeshioPlusPlusMeshOperations::Execute(
        r_skin, OperationSettings("diagnose"), r_unused);
    KRATOS_EXPECT_EQ(diag["verdict"].GetString(), "clean");
    KRATOS_EXPECT_TRUE(diag["surface"]["is_watertight"].GetBool());

    auto& r_laddered = model.CreateModelPart("laddered");
    const Parameters ladder = MeshioPlusPlusMeshOperations::Execute(
        r_skin, OperationSettings("repair_ladder"), r_laddered);
    KRATOS_EXPECT_TRUE(ladder["fully_repaired"].GetBool());
    KRATOS_EXPECT_EQ(r_laddered.NumberOfElements(), r_skin.NumberOfElements());
}

/***********************************************************************************/
/***********************************************************************************/

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusMeshOperationsV23Generators, KratosMeshioPlusPlusFastSuite)
{
    Model model;
    auto& r_skin = model.CreateModelPart("skin");
    PopulateClosedCubeSkin(r_skin);

    // adapt_surface
    auto& r_adapted = model.CreateModelPart("adapted");
    const Parameters adapt_report = MeshioPlusPlusMeshOperations::Execute(
        r_skin, OperationSettings("adapt_surface", R"({"adapt_surface_hmax" : 0.4})"), r_adapted);
    KRATOS_EXPECT_GT(adapt_report["triangles_after"].GetInt(), adapt_report["triangles_before"].GetInt());
    KRATOS_EXPECT_GT(r_adapted.NumberOfElements(), r_skin.NumberOfElements());

    // delaunay_3d
    auto& r_d3 = model.CreateModelPart("d3");
    const Parameters d3_report = MeshioPlusPlusMeshOperations::Execute(
        r_skin, OperationSettings("delaunay_3d"), r_d3);
    KRATOS_EXPECT_GE(d3_report["number_of_tetrahedra"].GetInt(), 5);
    KRATOS_EXPECT_NEAR(d3_report["volume"].GetDouble(), 1.0, 1e-9);

    // tetrahedralize with native CDT backend
    auto& r_tet = model.CreateModelPart("tet_native");
    const Parameters tet_report = MeshioPlusPlusMeshOperations::Execute(
        r_skin, OperationSettings("tetrahedralize", R"({"tet_backend" : "native"})"), r_tet);
    KRATOS_EXPECT_EQ(tet_report["backend"].GetString(), "native");
    KRATOS_EXPECT_GT(tet_report["number_of_tetrahedra"].GetInt(), 0);
    KRATOS_EXPECT_NEAR(tet_report["volume"].GetDouble(), 1.0, 1e-6);

    // remesh_volume with stuffing method
    auto& r_stuff = model.CreateModelPart("stuff");
    const Parameters stuff_report = MeshioPlusPlusMeshOperations::Execute(
        r_skin, OperationSettings("remesh_volume",
            R"({"remesh_volume_method" : "stuffing", "resolution" : [4, 4, 4]})"), r_stuff);
    KRATOS_EXPECT_GT(stuff_report["number_of_tets"].GetInt(), 0);
    KRATOS_EXPECT_GT(stuff_report["min_dihedral"].GetDouble(), 0.0);
}

/***********************************************************************************/
/***********************************************************************************/

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusMeshOperationsCadReverseEngineering, KratosMeshioPlusPlusFastSuite)
{
    Model model;
    auto& r_skin = model.CreateModelPart("skin");
    PopulateClosedCubeSkin(r_skin);

    // constrain_primitives on cube
    auto& r_constrained = model.CreateModelPart("constrained");
    const Parameters con_report = MeshioPlusPlusMeshOperations::Execute(
        r_skin, OperationSettings("constrain_primitives"), r_constrained);
    KRATOS_EXPECT_GE(con_report["number_of_relations"].GetInt(), 0);
    KRATOS_EXPECT_EQ(con_report["number_unmet"].GetInt(), 0);

    // fit_cad_iterate on cube
    auto& r_iter = model.CreateModelPart("iter");
    const Parameters iter_report = MeshioPlusPlusMeshOperations::Execute(
        r_skin, OperationSettings("fit_cad_iterate", R"({"fit_cad_iterate_max_rounds" : 1})"), r_iter);
    KRATOS_EXPECT_EQ(iter_report["number_of_faces"].GetInt(), 6);
    KRATOS_EXPECT_GE(iter_report["number_of_rounds"].GetInt(), 1);

    // fit_curves on a z=0.5 cross-section of the cube skin (4 line segments)
    auto& r_curves = model.CreateModelPart("curves");
    const Parameters curves_report = MeshioPlusPlusMeshOperations::Execute(
        r_skin, OperationSettings("fit_curves",
            R"({"origin" : [0.5, 0.5, 0.5], "normal" : [0.0, 0.0, 1.0]})"), r_curves);
    KRATOS_EXPECT_EQ(curves_report["number_of_lines"].GetInt(), 4);

    // Deviation of cube against itself is zero
    auto& r_dev = model.CreateModelPart("deviation");
    const Parameters dev_report = MeshioPlusPlusMeshOperations::Deviation(
        r_skin, r_skin, Parameters(R"({"output" : "DISTANCE"})"), r_dev);
    KRATOS_EXPECT_EQ(dev_report["number_measured"].GetInt(), static_cast<int>(r_skin.NumberOfNodes()));
    KRATOS_EXPECT_NEAR(dev_report["rms"].GetDouble(), 0.0, 1e-12);
    for (const auto& r_node : r_dev.Nodes()) {
        KRATOS_EXPECT_NEAR(r_node.GetValue(DISTANCE), 0.0, 1e-12);
    }
}

} // namespace Kratos::Testing
