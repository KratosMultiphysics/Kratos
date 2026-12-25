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
#include <filesystem>
#include <fstream>
#include <sstream>

// External includes

// Project includes
#include "containers/model.h"
#include "includes/variables.h"
#include "custom_io/meshioplusplus_io.h"
#include "custom_utilities/meshioplusplus_conversion_utilities.h"
#include "custom_utilities/meshioplusplus_mesh_operations.h"
#include "meshioplusplus/formats/pvtu.hpp"
#include "meshioplusplus/operations/partition.hpp"
#include "meshioplusplus_fast_suite.h"

namespace Kratos::Testing {

namespace {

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

/// Removes a ParaView index (.pvtu/.pvtp/.pvd) together with the sibling directory named after
/// its stem that holds its pieces.
void RemoveIndexAndPieces(const std::filesystem::path& rPath)
{
    RemoveIfExists(rPath);
    auto pieces_directory = rPath;
    pieces_directory.replace_extension();
    std::filesystem::remove_all(pieces_directory);
}

/// Creates 5 nodes, 2 tetrahedra elements and 1 triangle condition
void PopulateTetrahedraModelPart(ModelPart& rModelPart)
{
    auto p_properties = rModelPart.CreateNewProperties(1);
    rModelPart.CreateNewNode(1, 0.0, 0.0, 0.0);
    rModelPart.CreateNewNode(2, 1.0, 0.0, 0.0);
    rModelPart.CreateNewNode(3, 0.0, 1.0, 0.0);
    rModelPart.CreateNewNode(4, 0.0, 0.0, 1.0);
    rModelPart.CreateNewNode(5, 1.0, 1.0, 1.0);
    rModelPart.CreateNewElement("Element3D4N", 1, {1, 2, 3, 4}, p_properties);
    rModelPart.CreateNewElement("Element3D4N", 2, {2, 3, 4, 5}, p_properties);
    rModelPart.CreateNewCondition("SurfaceCondition3D3N", 1, {1, 2, 3}, p_properties);
}

/// Creates 4 nodes and 2 triangle elements (a planar surface mesh)
void PopulateTriangleModelPart(ModelPart& rModelPart)
{
    auto p_properties = rModelPart.CreateNewProperties(1);
    rModelPart.CreateNewNode(1, 0.0, 0.0, 0.0);
    rModelPart.CreateNewNode(2, 1.0, 0.0, 0.0);
    rModelPart.CreateNewNode(3, 1.0, 1.0, 0.0);
    rModelPart.CreateNewNode(4, 0.0, 1.0, 0.0);
    rModelPart.CreateNewElement("Element2D3N", 1, {1, 2, 3}, p_properties);
    rModelPart.CreateNewElement("Element2D3N", 2, {1, 3, 4}, p_properties);
}

void ExpectSameMesh(const ModelPart& rExpected, const ModelPart& rActual)
{
    KRATOS_EXPECT_EQ(rExpected.NumberOfNodes(), rActual.NumberOfNodes());
    KRATOS_EXPECT_EQ(rExpected.NumberOfElements(), rActual.NumberOfElements());
    KRATOS_EXPECT_EQ(rExpected.NumberOfConditions(), rActual.NumberOfConditions());

    auto it_expected = rExpected.NodesBegin();
    auto it_actual = rActual.NodesBegin();
    for (; it_expected != rExpected.NodesEnd(); ++it_expected, ++it_actual) {
        KRATOS_EXPECT_NEAR(it_expected->X(), it_actual->X(), 1e-12);
        KRATOS_EXPECT_NEAR(it_expected->Y(), it_actual->Y(), 1e-12);
        KRATOS_EXPECT_NEAR(it_expected->Z(), it_actual->Z(), 1e-12);
    }

    auto it_expected_elem = rExpected.ElementsBegin();
    auto it_actual_elem = rActual.ElementsBegin();
    for (; it_expected_elem != rExpected.ElementsEnd(); ++it_expected_elem, ++it_actual_elem) {
        const auto& r_expected_geom = it_expected_elem->GetGeometry();
        const auto& r_actual_geom = it_actual_elem->GetGeometry();
        KRATOS_EXPECT_EQ(r_expected_geom.size(), r_actual_geom.size());
        for (std::size_t i = 0; i < r_expected_geom.size(); ++i) {
            KRATOS_EXPECT_EQ(r_expected_geom[i].Id(), r_actual_geom[i].Id());
        }
    }
}

void WriteReadRoundTrip(const std::string& rExtension)
{
    Model model;
    auto& r_write_model_part = model.CreateModelPart("write");
    auto& r_read_model_part = model.CreateModelPart("read");
    PopulateTetrahedraModelPart(r_write_model_part);

    const auto file_path = TestFilePath(rExtension);
    {
        Parameters settings(R"({"time_series" : "single_file"})");
        MeshioPlusPlusIO io_write(file_path, settings);
        io_write.WriteModelPart(r_write_model_part);
    }
    {
        MeshioPlusPlusIO io_read(file_path);
        io_read.ReadModelPart(r_read_model_part);
    }
    RemoveIfExists(file_path);

    ExpectSameMesh(r_write_model_part, r_read_model_part);
}

std::string ReadFileContent(const std::filesystem::path& rPath)
{
    std::ifstream file(rPath);
    std::stringstream buffer;
    buffer << file.rdbuf();
    return buffer.str();
}

std::size_t CountOccurrences(const std::string& rContent, const std::string& rToken)
{
    std::size_t count = 0;
    std::size_t position = rContent.find(rToken);
    while (position != std::string::npos) {
        ++count;
        position = rContent.find(rToken, position + rToken.size());
    }
    return count;
}

} // namespace

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusIOFormatIntrospection, KratosMeshioPlusPlusFastSuite)
{
    // The self-contained formats must always be present
    const auto supported_formats = MeshioPlusPlusIO::GetSupportedFormats();
    for (const std::string name : {"vtu", "vtk", "gmsh", "stl", "obj", "xdmf", "abaqus", "medit",
                                   "ensight", "vtp", "triangle", "svg", "tikz"}) {
        KRATOS_EXPECT_TRUE(std::find(supported_formats.begin(), supported_formats.end(), name) != supported_formats.end());
    }

    // openfoam round-trips since meshio++ v9.20.0 added the polyMesh writer; it was read-only
    // before, and this assertion is pinned in both directions so a regression is visible.
    const auto read_formats = MeshioPlusPlusIO::GetSupportedReadFormats();
    const auto write_formats = MeshioPlusPlusIO::GetSupportedWriteFormats();
    KRATOS_EXPECT_TRUE(std::find(read_formats.begin(), read_formats.end(), "openfoam") != read_formats.end());
    KRATOS_EXPECT_TRUE(std::find(write_formats.begin(), write_formats.end(), "openfoam") != write_formats.end());

    // svg and tikz were write-only until meshio++ v16.39.0 added their readers
    for (const std::string name : {"svg", "tikz"}) {
        KRATOS_EXPECT_TRUE(std::find(write_formats.begin(), write_formats.end(), name) != write_formats.end());
        KRATOS_EXPECT_TRUE(std::find(read_formats.begin(), read_formats.end(), name) != read_formats.end());
    }

    // Name <-> enum round trips
    KRATOS_EXPECT_EQ(static_cast<int>(MeshioPlusPlusIO::FormatFromString("gmsh")),
                     static_cast<int>(MeshioPlusPlusIO::Format::GMSH));
    KRATOS_EXPECT_EQ(MeshioPlusPlusIO::FormatName(MeshioPlusPlusIO::Format::GMSH), "gmsh");
    KRATOS_EXPECT_EQ(static_cast<int>(MeshioPlusPlusIO::FormatFromString("auto")),
                     static_cast<int>(MeshioPlusPlusIO::Format::AUTOMATIC));

    // Name <-> enum round trips of the newer formats
    KRATOS_EXPECT_EQ(static_cast<int>(MeshioPlusPlusIO::FormatFromString("ensight")),
                     static_cast<int>(MeshioPlusPlusIO::Format::ENSIGHT));
    KRATOS_EXPECT_EQ(MeshioPlusPlusIO::FormatName(MeshioPlusPlusIO::Format::ENSIGHT), "ensight");
    KRATOS_EXPECT_EQ(static_cast<int>(MeshioPlusPlusIO::FormatFromString("vtp")),
                     static_cast<int>(MeshioPlusPlusIO::Format::VTP));
    KRATOS_EXPECT_EQ(MeshioPlusPlusIO::FormatName(MeshioPlusPlusIO::Format::TIKZ), "tikz");

    // vti/vts/vtr/vtm (meshio++ v11.6.0's VTK XML structured/multiblock family)
    KRATOS_EXPECT_EQ(static_cast<int>(MeshioPlusPlusIO::FormatFromString("vti")),
                     static_cast<int>(MeshioPlusPlusIO::Format::VTI));
    KRATOS_EXPECT_EQ(MeshioPlusPlusIO::FormatName(MeshioPlusPlusIO::Format::VTI), "vti");
    KRATOS_EXPECT_EQ(static_cast<int>(MeshioPlusPlusIO::FormatFromString("vts")),
                     static_cast<int>(MeshioPlusPlusIO::Format::VTS));
    KRATOS_EXPECT_EQ(MeshioPlusPlusIO::FormatName(MeshioPlusPlusIO::Format::VTS), "vts");
    KRATOS_EXPECT_EQ(static_cast<int>(MeshioPlusPlusIO::FormatFromString("vtr")),
                     static_cast<int>(MeshioPlusPlusIO::Format::VTR));
    KRATOS_EXPECT_EQ(MeshioPlusPlusIO::FormatName(MeshioPlusPlusIO::Format::VTR), "vtr");
    KRATOS_EXPECT_EQ(static_cast<int>(MeshioPlusPlusIO::FormatFromString("vtm")),
                     static_cast<int>(MeshioPlusPlusIO::Format::VTM));
    KRATOS_EXPECT_EQ(MeshioPlusPlusIO::FormatName(MeshioPlusPlusIO::Format::VTM), "vtm");
    KRATOS_EXPECT_EQ(static_cast<int>(MeshioPlusPlusIO::ResolveFormat("mesh.vtm")),
                     static_cast<int>(MeshioPlusPlusIO::Format::VTM));
    KRATOS_EXPECT_EQ(static_cast<int>(MeshioPlusPlusIO::FormatFromString("vtpd")),
                     static_cast<int>(MeshioPlusPlusIO::Format::VTPD));
    KRATOS_EXPECT_EQ(MeshioPlusPlusIO::FormatName(MeshioPlusPlusIO::Format::VTPD), "vtpd");
    KRATOS_EXPECT_EQ(static_cast<int>(MeshioPlusPlusIO::ResolveFormat("mesh.vtpd")),
                     static_cast<int>(MeshioPlusPlusIO::Format::VTPD));
    KRATOS_EXPECT_EQ(static_cast<int>(MeshioPlusPlusIO::FormatFromString("dxf")),
                     static_cast<int>(MeshioPlusPlusIO::Format::DXF));
    KRATOS_EXPECT_EQ(static_cast<int>(MeshioPlusPlusIO::ResolveFormat("sketch.dxf")),
                     static_cast<int>(MeshioPlusPlusIO::Format::DXF));
    KRATOS_EXPECT_EQ(static_cast<int>(MeshioPlusPlusIO::FormatFromString("openscad")),
                     static_cast<int>(MeshioPlusPlusIO::Format::OPENSCAD));
    KRATOS_EXPECT_EQ(static_cast<int>(MeshioPlusPlusIO::ResolveFormat("part.scad")),
                     static_cast<int>(MeshioPlusPlusIO::Format::OPENSCAD));

    // Extension resolution
    KRATOS_EXPECT_EQ(static_cast<int>(MeshioPlusPlusIO::ResolveFormat("mesh.vtu")),
                     static_cast<int>(MeshioPlusPlusIO::Format::VTU));
    KRATOS_EXPECT_EQ(static_cast<int>(MeshioPlusPlusIO::ResolveFormat("mesh.msh")),
                     static_cast<int>(MeshioPlusPlusIO::Format::GMSH));
    KRATOS_EXPECT_EQ(static_cast<int>(MeshioPlusPlusIO::ResolveFormat("mesh.case")),
                     static_cast<int>(MeshioPlusPlusIO::Format::ENSIGHT));
    KRATOS_EXPECT_EQ(static_cast<int>(MeshioPlusPlusIO::ResolveFormat("mesh.vtp")),
                     static_cast<int>(MeshioPlusPlusIO::Format::VTP));
    // .node/.ele keep resolving to tetgen; triangle needs the "format" setting
    KRATOS_EXPECT_EQ(static_cast<int>(MeshioPlusPlusIO::ResolveFormat("mesh.node")),
                     static_cast<int>(MeshioPlusPlusIO::Format::TETGEN));
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(MeshioPlusPlusIO::ResolveFormat("mesh.unknown_extension"),
                                      "Cannot resolve a format");

    // Unknown names throw with the supported list
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(MeshioPlusPlusIO::FormatFromString("not_a_format"),
                                      "Unknown format");

    // Availability is consistent: self-contained always, optional ones report their state
    KRATOS_EXPECT_TRUE(MeshioPlusPlusIO::IsFormatAvailable(MeshioPlusPlusIO::Format::VTU));
    KRATOS_EXPECT_TRUE(MeshioPlusPlusIO::IsFormatAvailable(MeshioPlusPlusIO::Format::AUTOMATIC));
}

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusIOWriteReadVtu, KratosMeshioPlusPlusFastSuite)
{
    WriteReadRoundTrip(".vtu");
}

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusIOWriteReadGmsh, KratosMeshioPlusPlusFastSuite)
{
    WriteReadRoundTrip(".msh");
}

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusIOWriteReadMed, KratosMeshioPlusPlusFastSuite)
{
    if (!MeshioPlusPlusIO::IsFormatAvailable(MeshioPlusPlusIO::Format::MED)) {
        GTEST_SKIP() << "med requires an HDF5-enabled build";
    }
    WriteReadRoundTrip(".med");
}

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusIOWriteReadEnsight, KratosMeshioPlusPlusFastSuite)
{
    Model model;
    auto& r_write_model_part = model.CreateModelPart("write");
    auto& r_read_model_part = model.CreateModelPart("read");
    PopulateTetrahedraModelPart(r_write_model_part);

    // EnSight writes a .case file plus a sibling .geo file
    const auto file_path = TestFilePath(".case");
    auto geo_path = file_path;
    geo_path.replace_extension(".geo");
    {
        Parameters settings(R"({"time_series" : "single_file"})");
        MeshioPlusPlusIO io_write(file_path, settings);
        io_write.WriteModelPart(r_write_model_part);
    }
    KRATOS_EXPECT_TRUE(std::filesystem::exists(geo_path));
    {
        MeshioPlusPlusIO io_read(file_path);
        io_read.ReadModelPart(r_read_model_part);
    }
    RemoveIfExists(file_path);
    RemoveIfExists(geo_path);

    ExpectSameMesh(r_write_model_part, r_read_model_part);
}

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusIOWriteReadVtp, KratosMeshioPlusPlusFastSuite)
{
    // vtp is a surface (PolyData) format: round trip a triangle mesh
    Model model;
    auto& r_write_model_part = model.CreateModelPart("write");
    auto& r_read_model_part = model.CreateModelPart("read");
    PopulateTriangleModelPart(r_write_model_part);

    const auto file_path = TestFilePath(".vtp");
    {
        Parameters settings(R"({"time_series" : "single_file"})");
        MeshioPlusPlusIO io_write(file_path, settings);
        io_write.WriteModelPart(r_write_model_part);
    }
    {
        MeshioPlusPlusIO io_read(file_path);
        io_read.ReadModelPart(r_read_model_part);
    }
    RemoveIfExists(file_path);

    ExpectSameMesh(r_write_model_part, r_read_model_part);
}

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusIOWriteReadVti, KratosMeshioPlusPlusFastSuite)
{
    // vti (ImageData) needs a uniform lattice to write: Grid is the one generator that always
    // produces one.
    Model model;
    auto& r_write_model_part = model.CreateModelPart("write");
    Parameters grid_settings(R"({"dims" : [2, 2, 2], "origin" : [0.0, 0.0, 0.0], "spacing" : [1.0, 1.0, 1.0]})");
    MeshioPlusPlusMeshOperations::Grid(grid_settings, r_write_model_part);

    auto& r_read_model_part = model.CreateModelPart("read");
    const auto file_path = TestFilePath(".vti");
    {
        Parameters settings(R"({"time_series" : "single_file"})");
        MeshioPlusPlusIO io_write(file_path, settings);
        io_write.WriteModelPart(r_write_model_part);
    }
    {
        MeshioPlusPlusIO io_read(file_path);
        io_read.ReadModelPart(r_read_model_part);
    }
    RemoveIfExists(file_path);

    KRATOS_EXPECT_EQ(r_read_model_part.NumberOfNodes(), r_write_model_part.NumberOfNodes());
    KRATOS_EXPECT_EQ(r_read_model_part.NumberOfElements(), r_write_model_part.NumberOfElements());
}

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusIOWriteReadVts, KratosMeshioPlusPlusFastSuite)
{
    // vts (StructuredGrid) also needs a lattice to write, exactly like vti - see its Format
    // enum entry.
    Model model;
    auto& r_write_model_part = model.CreateModelPart("write");
    Parameters grid_settings(R"({"dims" : [2, 2, 2], "origin" : [0.0, 0.0, 0.0], "spacing" : [1.0, 1.0, 1.0]})");
    MeshioPlusPlusMeshOperations::Grid(grid_settings, r_write_model_part);

    auto& r_read_model_part = model.CreateModelPart("read");
    const auto file_path = TestFilePath(".vts");
    {
        Parameters settings(R"({"time_series" : "single_file"})");
        MeshioPlusPlusIO io_write(file_path, settings);
        io_write.WriteModelPart(r_write_model_part);
    }
    {
        MeshioPlusPlusIO io_read(file_path);
        io_read.ReadModelPart(r_read_model_part);
    }
    RemoveIfExists(file_path);

    KRATOS_EXPECT_EQ(r_read_model_part.NumberOfNodes(), r_write_model_part.NumberOfNodes());
    KRATOS_EXPECT_EQ(r_read_model_part.NumberOfElements(), r_write_model_part.NumberOfElements());
}

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusIOWriteReadVtr, KratosMeshioPlusPlusFastSuite)
{
    // vtr (RectilinearGrid): writing still needs a uniform lattice (its per-axis coordinate
    // arrays are only recovered from one via the same lattice detection vti/vts use), though
    // its reader is fully general and would also accept a graded one.
    Model model;
    auto& r_write_model_part = model.CreateModelPart("write");
    Parameters grid_settings(R"({"dims" : [2, 2, 2], "origin" : [0.0, 0.0, 0.0], "spacing" : [1.0, 1.0, 1.0]})");
    MeshioPlusPlusMeshOperations::Grid(grid_settings, r_write_model_part);

    auto& r_read_model_part = model.CreateModelPart("read");
    const auto file_path = TestFilePath(".vtr");
    {
        Parameters settings(R"({"time_series" : "single_file"})");
        MeshioPlusPlusIO io_write(file_path, settings);
        io_write.WriteModelPart(r_write_model_part);
    }
    {
        MeshioPlusPlusIO io_read(file_path);
        io_read.ReadModelPart(r_read_model_part);
    }
    RemoveIfExists(file_path);

    KRATOS_EXPECT_EQ(r_read_model_part.NumberOfNodes(), r_write_model_part.NumberOfNodes());
    KRATOS_EXPECT_EQ(r_read_model_part.NumberOfElements(), r_write_model_part.NumberOfElements());
}

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusIOWriteReadVtm, KratosMeshioPlusPlusFastSuite)
{
    // vtm (MultiBlock) has no lattice requirement, but writes one .vtu piece PER CELL BLOCK,
    // each independently pruned to its own referenced points and merged back with no welding -
    // a mesh with more than one block (PopulateTetrahedraModelPart's tetrahedra elements plus
    // triangle condition) would duplicate the points the two blocks share, so this uses a
    // single-block (tetrahedra-only) mesh instead, for which counts are preserved exactly.
    Model model;
    auto& r_write_model_part = model.CreateModelPart("write");
    auto& r_read_model_part = model.CreateModelPart("read");
    auto p_properties = r_write_model_part.CreateNewProperties(1);
    r_write_model_part.CreateNewNode(1, 0.0, 0.0, 0.0);
    r_write_model_part.CreateNewNode(2, 1.0, 0.0, 0.0);
    r_write_model_part.CreateNewNode(3, 0.0, 1.0, 0.0);
    r_write_model_part.CreateNewNode(4, 0.0, 0.0, 1.0);
    r_write_model_part.CreateNewNode(5, 1.0, 1.0, 1.0);
    r_write_model_part.CreateNewElement("Element3D4N", 1, {1, 2, 3, 4}, p_properties);
    r_write_model_part.CreateNewElement("Element3D4N", 2, {2, 3, 4, 5}, p_properties);

    const auto file_path = TestFilePath(".vtm");
    {
        Parameters settings(R"({"time_series" : "single_file"})");
        MeshioPlusPlusIO io_write(file_path, settings);
        io_write.WriteModelPart(r_write_model_part);
    }
    {
        MeshioPlusPlusIO io_read(file_path);
        io_read.ReadModelPart(r_read_model_part);
    }
    RemoveIfExists(file_path);

    KRATOS_EXPECT_EQ(r_read_model_part.NumberOfNodes(), r_write_model_part.NumberOfNodes());
    KRATOS_EXPECT_EQ(r_read_model_part.NumberOfElements(), r_write_model_part.NumberOfElements());
}

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusIOTriangleFormat, KratosMeshioPlusPlusFastSuite)
{
    // Shewchuk Triangle .node/.ele pair: 4 nodes, 2 triangles (1-based indices).
    // The .node/.ele extensions resolve to tetgen, so the format is explicit.
    const auto node_path = TestFilePath(".node");
    auto ele_path = node_path;
    ele_path.replace_extension(".ele");
    {
        std::ofstream node_file(node_path);
        node_file << R"(4 2 0 0
1 0.0 0.0
2 1.0 0.0
3 1.0 1.0
4 0.0 1.0
)";
        std::ofstream ele_file(ele_path);
        ele_file << R"(2 3 0
1 1 2 3
2 1 3 4
)";
    }

    Model model;
    auto& r_model_part = model.CreateModelPart("read");
    {
        Parameters settings(R"({"format" : "triangle"})");
        MeshioPlusPlusIO io_read(node_path, settings);
        io_read.ReadModelPart(r_model_part);
    }
    RemoveIfExists(node_path);
    RemoveIfExists(ele_path);

    KRATOS_EXPECT_EQ(r_model_part.NumberOfNodes(), 4);
    KRATOS_EXPECT_EQ(r_model_part.NumberOfElements(), 2);
    for (const auto& r_node : r_model_part.Nodes()) {
        KRATOS_EXPECT_NEAR(r_node.Z(), 0.0, 1e-12); // 2D points are zero-padded
    }

    // Writing is not supported from Kratos (nodes are staged as 3D points)
    auto& r_write_model_part = model.CreateModelPart("write");
    PopulateTriangleModelPart(r_write_model_part);
    const auto write_path = TestFilePath("_write.node");
    Parameters write_settings(R"({"format" : "triangle", "time_series" : "single_file"})");
    MeshioPlusPlusIO io_write(write_path, write_settings);
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(io_write.WriteModelPart(r_write_model_part),
                                      "can only write 2D points");
}

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusIOWriteSvgAndTikz, KratosMeshioPlusPlusFastSuite)
{
    Model model;
    auto& r_model_part = model.CreateModelPart("write");
    PopulateTriangleModelPart(r_model_part);

    for (const std::string extension : {".svg", ".tikz"}) {
        const auto file_path = TestFilePath(extension);
        {
            Parameters settings(R"({"time_series" : "single_file"})");
            MeshioPlusPlusIO io_write(file_path, settings);
            io_write.WriteModelPart(r_model_part);
        }
        KRATOS_EXPECT_TRUE(std::filesystem::exists(file_path));
        KRATOS_EXPECT_TRUE(std::filesystem::file_size(file_path) > 0);

        // svg/tikz read back what the writers emit (meshio++ v16.39.0), as a planar drawing
        auto& r_read = model.CreateModelPart("read" + extension.substr(1));
        MeshioPlusPlusIO io_read(file_path);
        io_read.ReadModelPart(r_read);
        KRATOS_EXPECT_EQ(r_read.NumberOfNodes(), r_model_part.NumberOfNodes());
        KRATOS_EXPECT_EQ(r_read.NumberOfElements(), r_model_part.NumberOfElements());
        RemoveIfExists(file_path);
    }
}

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusIOWriteStep, KratosMeshioPlusPlusFastSuite)
{
    // step writes the skin of a volume mesh as a faceted solid (meshio++ v16.39.0); it is read
    // back only by a meshio++ built with OpenCASCADE (v16.42.0), like iges
    Model model;
    auto& r_model_part = model.CreateModelPart("write");
    PopulateTetrahedraModelPart(r_model_part);

    for (const std::string extension : {".step", ".stp"}) {
        const auto file_path = TestFilePath(extension);
        {
            Parameters settings(R"({"time_series" : "single_file"})");
            MeshioPlusPlusIO io_write(file_path, settings);
            io_write.WriteModelPart(r_model_part);
        }
        KRATOS_EXPECT_TRUE(std::filesystem::exists(file_path));
        std::ifstream file(file_path);
        std::string first_line;
        std::getline(file, first_line);
        KRATOS_EXPECT_TRUE(first_line.find("ISO-10303-21") != std::string::npos);
        RemoveIfExists(file_path);
    }

    const auto read_formats = MeshioPlusPlusIO::GetSupportedReadFormats();
    const auto write_formats = MeshioPlusPlusIO::GetSupportedWriteFormats();
    KRATOS_EXPECT_TRUE(std::find(write_formats.begin(), write_formats.end(), "step") != write_formats.end());
    // The registry lists the readers a build carries: step and iges come and go together
    const bool reads_step = std::find(read_formats.begin(), read_formats.end(), "step") != read_formats.end();
    const bool reads_iges = std::find(read_formats.begin(), read_formats.end(), "iges") != read_formats.end();
    KRATOS_EXPECT_EQ(reads_step, reads_iges);
    KRATOS_EXPECT_TRUE(std::find(write_formats.begin(), write_formats.end(), "iges") == write_formats.end());
}

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusIOFormatsAbi30, KratosMeshioPlusPlusFastSuite)
{
    // The formats meshio++ v16.42.0 - v17.3.0 added to the registry, and which way they go
    const auto read_formats = MeshioPlusPlusIO::GetSupportedReadFormats();
    const auto write_formats = MeshioPlusPlusIO::GetSupportedWriteFormats();
    const auto contains = [](const std::vector<std::string>& rNames, const std::string& rName) {
        return std::find(rNames.begin(), rNames.end(), rName) != rNames.end();
    };
    for (const std::string name : {"cad_json", "neuroglancer"}) {
        KRATOS_EXPECT_TRUE(contains(read_formats, name));
        KRATOS_EXPECT_TRUE(contains(write_formats, name));
    }
    // The solver results files are all written since v17.3.0, ansys_rst_cyclic excepted
    for (const std::string name : {"abaqus_fil", "ansys_rst", "lsdyna_binout", "lsdyna_d3plot", "marc_t19",
                                   "nastran_op2", "radioss_anim", "xplt"}) {
        KRATOS_EXPECT_TRUE(contains(read_formats, name));
        KRATOS_EXPECT_TRUE(contains(write_formats, name));
    }
    KRATOS_EXPECT_FALSE(contains(write_formats, "ansys_rst_cyclic"));

    // Name <-> enum, including the compound extension of Kratos CAD JSON
    KRATOS_EXPECT_EQ(MeshioPlusPlusIO::FormatName(MeshioPlusPlusIO::Format::CAD_JSON), "cad_json");
    KRATOS_EXPECT_EQ(MeshioPlusPlusIO::FormatName(MeshioPlusPlusIO::Format::IGES), "iges");
    KRATOS_EXPECT_EQ(MeshioPlusPlusIO::FormatName(MeshioPlusPlusIO::Format::NEUROGLANCER), "neuroglancer");
    KRATOS_EXPECT_EQ(static_cast<int>(MeshioPlusPlusIO::FormatFromString("cad_json")),
                     static_cast<int>(MeshioPlusPlusIO::Format::CAD_JSON));
    KRATOS_EXPECT_EQ(static_cast<int>(MeshioPlusPlusIO::ResolveFormat("part.cad.json")),
                     static_cast<int>(MeshioPlusPlusIO::Format::CAD_JSON));
    KRATOS_EXPECT_EQ(static_cast<int>(MeshioPlusPlusIO::ResolveFormat("part.igs")),
                     static_cast<int>(MeshioPlusPlusIO::Format::IGES));
}

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusIOStlSkinOfVolumeMesh, KratosMeshioPlusPlusFastSuite)
{
    // 2 tetrahedra sharing one face: the boundary skin holds 6 triangles
    Model model;
    auto& r_model_part = model.CreateModelPart("write");
    PopulateTetrahedraModelPart(r_model_part);

    const auto file_path = TestFilePath(".stl");
    auto count_read_triangles = [&model, &file_path](const std::string& rName) {
        auto& r_read = model.CreateModelPart(rName);
        MeshioPlusPlusIO(file_path).ReadModelPart(r_read);
        return r_read.NumberOfElements();
    };

    { // default: the extracted boundary skin of the volume mesh is written
        Parameters settings(R"({"time_series" : "single_file"})");
        MeshioPlusPlusIO(file_path, settings).WriteModelPart(r_model_part);
        KRATOS_EXPECT_EQ(count_read_triangles("read_skin"), 6);
    }
    { // the skin path is also honored by the ascii/binary override
        Parameters settings(R"({"time_series" : "single_file", "file_format" : "binary"})");
        MeshioPlusPlusIO(file_path, settings).WriteModelPart(r_model_part);
        KRATOS_EXPECT_EQ(count_read_triangles("read_skin_binary"), 6);
    }
    { // "skin" off: legacy behavior, only the existing triangle condition is written
        Parameters settings(R"({"time_series" : "single_file", "skin" : false})");
        MeshioPlusPlusIO(file_path, settings).WriteModelPart(r_model_part);
        KRATOS_EXPECT_EQ(count_read_triangles("read_no_skin"), 1);
    }
    RemoveIfExists(file_path);
}

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusIOReadGmshPhysicalTagsAsSubModelParts, KratosMeshioPlusPlusFastSuite)
{
    // Gmsh 2.2 ASCII: one tetrahedron with physical tag 1, one triangle with
    // physical tag 2. The physical tags must become sub model parts.
    const auto file_path = TestFilePath(".msh");
    {
        std::ofstream file(file_path);
        file << R"($MeshFormat
2.2 0 8
$EndMeshFormat
$Nodes
4
1 0 0 0
2 1 0 0
3 0 1 0
4 0 0 1
$EndNodes
$Elements
2
1 4 2 1 1 1 2 3 4
2 2 2 2 2 1 2 3
$EndElements
)";
    }

    Model model;
    auto& r_model_part = model.CreateModelPart("read");
    {
        MeshioPlusPlusIO io_read(file_path);
        io_read.ReadModelPart(r_model_part);
    }
    RemoveIfExists(file_path);

    KRATOS_EXPECT_EQ(r_model_part.NumberOfNodes(), 4);
    KRATOS_EXPECT_EQ(r_model_part.NumberOfElements(), 1);   // the tetrahedron (highest dimension)
    KRATOS_EXPECT_EQ(r_model_part.NumberOfConditions(), 1); // the triangle

    KRATOS_EXPECT_TRUE(r_model_part.HasSubModelPart("gmsh_physical_1"));
    KRATOS_EXPECT_TRUE(r_model_part.HasSubModelPart("gmsh_physical_2"));
    const auto& r_volume = r_model_part.GetSubModelPart("gmsh_physical_1");
    const auto& r_surface = r_model_part.GetSubModelPart("gmsh_physical_2");
    KRATOS_EXPECT_EQ(r_volume.NumberOfElements(), 1);
    KRATOS_EXPECT_EQ(r_volume.NumberOfNodes(), 4);
    KRATOS_EXPECT_EQ(r_surface.NumberOfConditions(), 1);
    KRATOS_EXPECT_EQ(r_surface.NumberOfNodes(), 3);
}

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusIOMdpaDoesNotInventGmshPhysicalSubModelParts, KratosMeshioPlusPlusFastSuite)
{
    // In .mdpa a "gmsh:physical" tag is how a properties id is stored, not a physical
    // group, so it must not become a sub model part - unlike in a real gmsh file, which
    // MeshioPlusPlusIOReadGmshPhysicalTagsAsSubModelParts covers.
    const auto file_path = TestFilePath(".mdpa");

    Model model;
    auto& r_written = model.CreateModelPart("written");
    PopulateTetrahedraModelPart(r_written);
    r_written.CreateSubModelPart("Structure").AddElements({1, 2});
    {
        Parameters settings(R"({"time_series" : "single_file"})");
        MeshioPlusPlusIO io_write(file_path, settings);
        io_write.WriteModelPart(r_written);
    }

    auto& r_read = model.CreateModelPart("read");
    {
        MeshioPlusPlusIO io_read(file_path);
        io_read.ReadModelPart(r_read);
    }
    RemoveIfExists(file_path);

    for (const auto& r_sub_model_part : r_read.SubModelParts()) {
        KRATOS_EXPECT_TRUE(r_sub_model_part.Name().rfind("gmsh_physical_", 0) != 0);
    }
    // The deck's own group still survives.
    KRATOS_EXPECT_TRUE(r_read.HasSubModelPart("Structure"));
    KRATOS_EXPECT_EQ(r_read.GetSubModelPart("Structure").NumberOfElements(), 2);
}

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusIOMdpaPropertiesRoundTrip, KratosMeshioPlusPlusFastSuite)
{
    // Material data must survive Kratos -> .mdpa -> Kratos: the write side exports the
    // Properties values (ExportMeshioProperties) and the read side assigns them back
    // (ApplyMeshioProperty). Before meshio++ 9.2.0 the values were dropped in transit and
    // only the properties ids survived.
    const auto file_path = TestFilePath(".mdpa");

    Model model;
    auto& r_written = model.CreateModelPart("written");
    PopulateTetrahedraModelPart(r_written);
    auto p_properties = r_written.pGetProperties(1);
    p_properties->SetValue(DENSITY, 7850.0);
    p_properties->SetValue(DOMAIN_SIZE, 3);
    array_1d<double, 3> gravity = ZeroVector(3);
    gravity[2] = -9.81;
    p_properties->SetValue(VOLUME_ACCELERATION, gravity);
    {
        Parameters settings(R"({"time_series" : "single_file"})");
        MeshioPlusPlusIO io_write(file_path, settings);
        io_write.WriteModelPart(r_written);
    }

    auto& r_read = model.CreateModelPart("read");
    {
        MeshioPlusPlusIO io_read(file_path);
        io_read.ReadModelPart(r_read);
    }
    RemoveIfExists(file_path);

    KRATOS_EXPECT_TRUE(r_read.HasProperties(1));
    const auto& r_read_properties = r_read.GetProperties(1);
    KRATOS_EXPECT_TRUE(r_read_properties.Has(DENSITY));
    KRATOS_EXPECT_NEAR(r_read_properties.GetValue(DENSITY), 7850.0, 1e-12);
    KRATOS_EXPECT_TRUE(r_read_properties.Has(DOMAIN_SIZE));
    KRATOS_EXPECT_EQ(r_read_properties.GetValue(DOMAIN_SIZE), 3);
    KRATOS_EXPECT_TRUE(r_read_properties.Has(VOLUME_ACCELERATION));
    KRATOS_EXPECT_VECTOR_NEAR(r_read_properties.GetValue(VOLUME_ACCELERATION), gravity, 1e-12);
}

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusIOCloseOutputReleasesTheSeries, KratosMeshioPlusPlusFastSuite)
{
    // A live writer finalizes on destruction, which would recreate an output deleted
    // underneath it - and since the series is opened in append mode, the next run would
    // then continue a series believed deleted. CloseOutput() ends it deterministically.
    const auto file_path = TestFilePath(".xdmf");
    RemoveIfExists(file_path);

    Model model;
    auto& r_model_part = model.CreateModelPart("main");
    PopulateTetrahedraModelPart(r_model_part);

    Parameters settings(R"({"xdmf_data_format" : "XML"})");
    MeshioPlusPlusIO io(file_path, settings.Clone());
    io.WriteModelPart(r_model_part);
    io.WriteModelPart(r_model_part);

    io.CloseOutput();
    KRATOS_EXPECT_TRUE(std::filesystem::exists(file_path));
    KRATOS_EXPECT_EQ(CountOccurrences(ReadFileContent(file_path), "<Time Value="), 2);

    // With the series released, deleting the file really deletes it: the still-alive IO
    // must not resurrect it, and a further write starts a fresh series rather than
    // appending to a stale one.
    RemoveIfExists(file_path);
    io.CloseOutput(); // idempotent
    KRATOS_EXPECT_FALSE(std::filesystem::exists(file_path));

    io.WriteModelPart(r_model_part);
    io.CloseOutput();
    KRATOS_EXPECT_EQ(CountOccurrences(ReadFileContent(file_path), "<Time Value="), 1);
    RemoveIfExists(file_path);
}

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusIOFileSeries, KratosMeshioPlusPlusFastSuite)
{
    Model model;
    auto& r_model_part = model.CreateModelPart("write");
    PopulateTetrahedraModelPart(r_model_part);
    auto& r_process_info = r_model_part.GetProcessInfo();

    const auto file_path = TestFilePath(".vtu");
    auto labeled_path = [&file_path](const std::string& rLabel) {
        auto path = file_path;
        path.replace_extension();
        path += "_" + rLabel + ".vtu";
        return path;
    };

    {
        MeshioPlusPlusIO io_write(file_path); // "time_series" default: automatic -> file series for vtu
        r_process_info[STEP] = 1;
        io_write.WriteModelPart(r_model_part);
        r_process_info[STEP] = 2;
        io_write.WriteModelPart(r_model_part);
    }

    KRATOS_EXPECT_TRUE(std::filesystem::exists(labeled_path("1")));
    KRATOS_EXPECT_TRUE(std::filesystem::exists(labeled_path("2")));
    KRATOS_EXPECT_FALSE(std::filesystem::exists(file_path)); // only labeled files are written

    RemoveIfExists(labeled_path("1"));
    RemoveIfExists(labeled_path("2"));
}

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusIOFileSeriesTimeValues, KratosMeshioPlusPlusFastSuite)
{
    // GetNumberOfTimeSteps/GetTimeValues/GetTimeStepIndex must also see a file series: the
    // common case (every format but XDMF), where mFileName itself is never written and
    // registry_read_metadata has no single file to summarize.
    Model model;
    auto& r_model_part = model.CreateModelPart("write");
    PopulateTetrahedraModelPart(r_model_part);
    auto& r_process_info = r_model_part.GetProcessInfo();

    const auto file_path = TestFilePath(".vtu");
    auto labeled_path = [&file_path](const std::string& rLabel) {
        auto path = file_path;
        path.replace_extension();
        path += "_" + rLabel + ".vtu";
        return path;
    };

    for (const int step : {1, 2, 5}) {
        MeshioPlusPlusIO io_write(file_path);
        r_process_info[STEP] = step;
        io_write.WriteModelPart(r_model_part);
    }

    {
        MeshioPlusPlusIO io_read(file_path);
        KRATOS_EXPECT_EQ(io_read.GetNumberOfTimeSteps(), 3);
        const auto time_values = io_read.GetTimeValues();
        KRATOS_EXPECT_EQ(time_values.size(), 3);
        // Ascending order, regardless of write order (5 was written after 1 and 2 - the
        // filesystem does not enumerate entries in creation order).
        KRATOS_EXPECT_NEAR(time_values[0], 1.0, 1e-9);
        KRATOS_EXPECT_NEAR(time_values[1], 2.0, 1e-9);
        KRATOS_EXPECT_NEAR(time_values[2], 5.0, 1e-9);
        KRATOS_EXPECT_EQ(io_read.GetTimeStepIndex(2.0), 1);
        KRATOS_EXPECT_EQ(io_read.GetTimeStepIndex(3.0), -1);
    }

    RemoveIfExists(labeled_path("1"));
    RemoveIfExists(labeled_path("2"));
    RemoveIfExists(labeled_path("5"));
}

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusIOSingleFileOverwrites, KratosMeshioPlusPlusFastSuite)
{
    Model model;
    auto& r_model_part = model.CreateModelPart("write");
    PopulateTetrahedraModelPart(r_model_part);

    const auto file_path = TestFilePath(".vtu");
    {
        Parameters settings(R"({"time_series" : "single_file"})");
        MeshioPlusPlusIO io_write(file_path, settings);
        io_write.WriteModelPart(r_model_part);
        io_write.WriteModelPart(r_model_part); // overwrites the same file
    }
    KRATOS_EXPECT_TRUE(std::filesystem::exists(file_path));
    RemoveIfExists(file_path);
}

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusIOXdmfTimeSeriesAppend, KratosMeshioPlusPlusFastSuite)
{
    Model model;
    auto& r_model_part = model.CreateModelPart("write");
    r_model_part.AddNodalSolutionStepVariable(TEMPERATURE);
    PopulateTetrahedraModelPart(r_model_part);
    auto& r_process_info = r_model_part.GetProcessInfo();

    const auto file_path = TestFilePath(".xdmf");
    Parameters settings(R"({
        "output_control_type"                : "time",
        "xdmf_data_format"                   : "XML",
        "nodal_solution_step_data_variables" : ["TEMPERATURE"]
    })");

    {
        MeshioPlusPlusIO io_write(file_path, settings.Clone());
        for (int step = 1; step <= 3; ++step) {
            r_process_info[TIME] = 0.1 * step;
            for (auto& r_node : r_model_part.Nodes()) {
                r_node.FastGetSolutionStepValue(TEMPERATURE) = step * r_node.Id();
            }
            io_write.WriteModelPart(r_model_part); // first call writes the mesh, later ones append
        }
    }

    std::string content = ReadFileContent(file_path);
    KRATOS_EXPECT_EQ(CountOccurrences(content, "<Time Value="), 3);
    KRATOS_EXPECT_EQ(CountOccurrences(content, "Name=\"mesh\""), 1);
    KRATOS_EXPECT_EQ(CountOccurrences(content, "Name=\"TEMPERATURE\""), 3);
    KRATOS_EXPECT_EQ(CountOccurrences(content, "CollectionType=\"Temporal\""), 1);

    { // A NEW IO on the same file must detect the existing "buffer" and extend it
        MeshioPlusPlusIO io_append(file_path, settings.Clone());
        r_process_info[TIME] = 0.4;
        io_append.WriteModelPart(r_model_part);
    }

    content = ReadFileContent(file_path);
    KRATOS_EXPECT_EQ(CountOccurrences(content, "<Time Value="), 4);
    KRATOS_EXPECT_EQ(CountOccurrences(content, "Name=\"mesh\""), 1); // the mesh is not rewritten

    RemoveIfExists(file_path);
}

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusIOWritePointData, KratosMeshioPlusPlusFastSuite)
{
    Model model;
    auto& r_model_part = model.CreateModelPart("write");
    PopulateTetrahedraModelPart(r_model_part);
    for (auto& r_node : r_model_part.Nodes()) {
        r_node.SetValue(PRESSURE, 2.0 * r_node.Id());
        r_node.SetValue(VELOCITY, array_1d<double, 3>{1.0, 2.0, 3.0});
    }

    const auto file_path = TestFilePath(".vtu");
    {
        Parameters settings(R"({
            "time_series"                : "single_file",
            "nodal_data_value_variables" : ["PRESSURE", "VELOCITY"]
        })");
        MeshioPlusPlusIO io_write(file_path, settings);
        io_write.WriteModelPart(r_model_part);
    }

    // The variable names must appear as point data arrays in the vtu file
    const std::string content = ReadFileContent(file_path);
    KRATOS_EXPECT_TRUE(content.find("PRESSURE") != std::string::npos);
    KRATOS_EXPECT_TRUE(content.find("VELOCITY") != std::string::npos);
    RemoveIfExists(file_path);
}

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusIOInvalidSettings, KratosMeshioPlusPlusFastSuite)
{
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(
        MeshioPlusPlusIO("mesh.vtu", Parameters(R"({"format" : "not_a_format"})")),
        "Unknown format");
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(
        MeshioPlusPlusIO("mesh.vtu", Parameters(R"({"time_series" : "wrong"})")),
        "Unknown \"time_series\" setting");
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(
        MeshioPlusPlusIO("mesh.vtu", Parameters(R"({"entity_type" : "wrong"})")),
        "Unknown \"entity_type\" setting");
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(
        MeshioPlusPlusIO("mesh.vtu", Parameters(R"({"file_format" : "wrong"})")),
        "Unknown \"file_format\" setting");

    // Reading a non-existent file must fail with a clear message
    Model model;
    auto& r_model_part = model.CreateModelPart("read");
    MeshioPlusPlusIO io_read("definitely_missing_file.vtu");
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(io_read.ReadModelPart(r_model_part), "does not exist");
}

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusIOEntityType, KratosMeshioPlusPlusFastSuite)
{
    Model model;
    auto& r_write_model_part = model.CreateModelPart("write");
    PopulateTetrahedraModelPart(r_write_model_part); // 2 tetrahedra + 1 triangle condition
    const auto file_path = TestFilePath(".vtu");

    { // only elements: the read-back file holds the 2 tetrahedra
        Parameters settings(R"({"time_series" : "single_file", "entity_type" : "element"})");
        MeshioPlusPlusIO(file_path, settings).WriteModelPart(r_write_model_part);
        auto& r_read = model.CreateModelPart("read_element");
        MeshioPlusPlusIO(file_path).ReadModelPart(r_read);
        KRATOS_EXPECT_EQ(r_read.NumberOfElements(), 2);
        KRATOS_EXPECT_EQ(r_read.NumberOfConditions(), 0);
    }
    { // only conditions: the file holds the triangle (its highest dimension)
        Parameters settings(R"({"time_series" : "single_file", "entity_type" : "condition"})");
        MeshioPlusPlusIO(file_path, settings).WriteModelPart(r_write_model_part);
        auto& r_read = model.CreateModelPart("read_condition");
        MeshioPlusPlusIO(file_path).ReadModelPart(r_read);
        KRATOS_EXPECT_EQ(r_read.NumberOfElements(), 1); // the triangle is now the max dimension
        KRATOS_EXPECT_EQ(r_read.NumberOfConditions(), 0);
    }
    { // automatic (default): both
        Parameters settings(R"({"time_series" : "single_file"})");
        MeshioPlusPlusIO(file_path, settings).WriteModelPart(r_write_model_part);
        auto& r_read = model.CreateModelPart("read_automatic");
        MeshioPlusPlusIO(file_path).ReadModelPart(r_read);
        KRATOS_EXPECT_EQ(r_read.NumberOfElements(), 2);
        KRATOS_EXPECT_EQ(r_read.NumberOfConditions(), 1);
    }
    RemoveIfExists(file_path);
}

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusIODeformedConfiguration, KratosMeshioPlusPlusFastSuite)
{
    Model model;
    auto& r_write_model_part = model.CreateModelPart("write");
    PopulateTetrahedraModelPart(r_write_model_part);
    for (auto& r_node : r_write_model_part.Nodes()) {
        r_node.X() = r_node.X0() + 0.5; // move the mesh
    }
    const auto file_path = TestFilePath(".vtu");

    { // default: the initial configuration (X0) is written
        Parameters settings(R"({"time_series" : "single_file"})");
        MeshioPlusPlusIO(file_path, settings).WriteModelPart(r_write_model_part);
        auto& r_read = model.CreateModelPart("read_initial");
        MeshioPlusPlusIO(file_path).ReadModelPart(r_read);
        auto it_write = r_write_model_part.NodesBegin();
        for (const auto& r_node : r_read.Nodes()) {
            KRATOS_EXPECT_NEAR(r_node.X(), it_write->X0(), 1e-12);
            ++it_write;
        }
    }
    { // deformed: the current coordinates are written
        Parameters settings(R"({"time_series" : "single_file", "write_deformed_configuration" : true})");
        MeshioPlusPlusIO(file_path, settings).WriteModelPart(r_write_model_part);
        auto& r_read = model.CreateModelPart("read_deformed");
        MeshioPlusPlusIO(file_path).ReadModelPart(r_read);
        auto it_write = r_write_model_part.NodesBegin();
        for (const auto& r_node : r_read.Nodes()) {
            KRATOS_EXPECT_NEAR(r_node.X(), it_write->X0() + 0.5, 1e-12);
            ++it_write;
        }
    }
    RemoveIfExists(file_path);
}

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusIOWriteIds, KratosMeshioPlusPlusFastSuite)
{
    Model model;
    auto& r_model_part = model.CreateModelPart("write");
    PopulateTetrahedraModelPart(r_model_part);

    const auto file_path = TestFilePath(".vtu");
    Parameters settings(R"({"time_series" : "single_file", "write_ids" : true})");
    MeshioPlusPlusIO(file_path, settings).WriteModelPart(r_model_part);

    const std::string content = ReadFileContent(file_path);
    KRATOS_EXPECT_TRUE(content.find("KRATOS_NODE_ID") != std::string::npos);
    KRATOS_EXPECT_TRUE(content.find("KRATOS_ELEMENT_ID") != std::string::npos);
    KRATOS_EXPECT_TRUE(content.find("KRATOS_CONDITION_ID") != std::string::npos);
    KRATOS_EXPECT_TRUE(content.find("PROPERTIES_ID") != std::string::npos);
    RemoveIfExists(file_path);
}

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusIOFlags, KratosMeshioPlusPlusFastSuite)
{
    Model model;
    auto& r_model_part = model.CreateModelPart("write");
    PopulateTetrahedraModelPart(r_model_part);
    for (auto& r_node : r_model_part.Nodes()) {
        r_node.Set(TO_ERASE, true); // defined on every node -> no -1 values
    }
    r_model_part.ElementsBegin()->Set(ACTIVE, false);

    const auto file_path = TestFilePath(".xdmf");
    Parameters settings(R"({
        "xdmf_data_format" : "XML",
        "nodal_flags"      : ["TO_ERASE"],
        "element_flags"    : ["ACTIVE"],
        "condition_flags"  : ["TO_ERASE"]
    })");
    MeshioPlusPlusIO(file_path, settings).WriteModelPart(r_model_part);

    const std::string content = ReadFileContent(file_path);
    KRATOS_EXPECT_TRUE(content.find("Name=\"TO_ERASE\"") != std::string::npos);
    KRATOS_EXPECT_TRUE(content.find("Name=\"ACTIVE\"") != std::string::npos);
    KRATOS_EXPECT_EQ(CountOccurrences(content, "Center=\"Cell\""), 2); // ACTIVE + condition TO_ERASE
    RemoveIfExists(file_path);
}

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusIOCellData, KratosMeshioPlusPlusFastSuite)
{
    Model model;
    auto& r_model_part = model.CreateModelPart("write");
    PopulateTetrahedraModelPart(r_model_part);
    for (auto& r_element : r_model_part.Elements()) {
        r_element.SetValue(PRESSURE, 2.0 * r_element.Id());
    }
    for (auto& r_condition : r_model_part.Conditions()) {
        r_condition.SetValue(TEMPERATURE, 3.0 * r_condition.Id());
    }

    const auto file_path = TestFilePath(".vtu");
    Parameters settings(R"({
        "time_series"                    : "single_file",
        "element_data_value_variables"   : ["PRESSURE"],
        "condition_data_value_variables" : ["TEMPERATURE"]
    })");
    MeshioPlusPlusIO(file_path, settings).WriteModelPart(r_model_part);

    const std::string content = ReadFileContent(file_path);
    KRATOS_EXPECT_TRUE(content.find("PRESSURE") != std::string::npos);
    KRATOS_EXPECT_TRUE(content.find("TEMPERATURE") != std::string::npos);
    RemoveIfExists(file_path);
}

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusIOVariableTypes, KratosMeshioPlusPlusFastSuite)
{
    Model model;
    auto& r_model_part = model.CreateModelPart("write");
    PopulateTetrahedraModelPart(r_model_part);
    for (auto& r_node : r_model_part.Nodes()) {
        r_node.SetValue(PARTITION_INDEX, static_cast<int>(r_node.Id()));      // int
        r_node.SetValue(BDF_COEFFICIENTS, Vector(4, 1.0));                    // Vector (4 components)
        r_node.SetValue(VELOCITY, array_1d<double, 3>{1.0, 2.0, 3.0});        // array_1d<double, 3>
    }

    const auto file_path = TestFilePath(".vtu");
    Parameters settings(R"({
        "time_series"                : "single_file",
        "nodal_data_value_variables" : ["PARTITION_INDEX", "BDF_COEFFICIENTS", "VELOCITY",
                                        "GREEN_LAGRANGE_STRAIN_TENSOR"]
    })");
    // The Matrix variable is unsupported: it must only warn, not throw
    MeshioPlusPlusIO(file_path, settings).WriteModelPart(r_model_part);

    const std::string content = ReadFileContent(file_path);
    KRATOS_EXPECT_TRUE(content.find("PARTITION_INDEX") != std::string::npos);
    KRATOS_EXPECT_TRUE(content.find("BDF_COEFFICIENTS") != std::string::npos);
    KRATOS_EXPECT_TRUE(content.find("VELOCITY") != std::string::npos);
    KRATOS_EXPECT_TRUE(content.find("GREEN_LAGRANGE_STRAIN_TENSOR") == std::string::npos);
    RemoveIfExists(file_path);
}

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusIOFileFormatOverride, KratosMeshioPlusPlusFastSuite)
{
    Model model;
    auto& r_model_part = model.CreateModelPart("write");
    PopulateTetrahedraModelPart(r_model_part);
    const auto file_path = TestFilePath(".vtu");

    { // ascii vtu
        Parameters settings(R"({"time_series" : "single_file", "file_format" : "ascii"})");
        MeshioPlusPlusIO(file_path, settings).WriteModelPart(r_model_part);
        const std::string content = ReadFileContent(file_path);
        KRATOS_EXPECT_TRUE(content.find("format=\"ascii\"") != std::string::npos);
    }
    { // binary vtu
        Parameters settings(R"({"time_series" : "single_file", "file_format" : "binary"})");
        MeshioPlusPlusIO(file_path, settings).WriteModelPart(r_model_part);
        const std::string content = ReadFileContent(file_path);
        KRATOS_EXPECT_TRUE(content.find("format=\"ascii\"") == std::string::npos);
    }
    RemoveIfExists(file_path);

    { // formats without an ascii/binary variant warn and use their default
        const auto su2_path = TestFilePath(".su2");
        Parameters settings(R"({"time_series" : "single_file", "file_format" : "ascii"})");
        MeshioPlusPlusIO(su2_path, settings).WriteModelPart(r_model_part);
        KRATOS_EXPECT_TRUE(std::filesystem::exists(su2_path));
        RemoveIfExists(su2_path);
    }
}

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusIONamePrefixPostfix, KratosMeshioPlusPlusFastSuite)
{
    Model model;
    auto& r_model_part = model.CreateModelPart("write");
    PopulateTetrahedraModelPart(r_model_part);
    r_model_part.GetProcessInfo()[STEP] = 7;

    const auto file_path = TestFilePath(".vtu");
    Parameters settings(R"({"custom_name_prefix" : "pre_", "custom_name_postfix" : "_post"})");
    MeshioPlusPlusIO(file_path, settings).WriteModelPart(r_model_part); // file series (automatic)

    auto expected_path = file_path.parent_path() /
        ("pre_" + file_path.stem().string() + "_post_7" + file_path.extension().string());
    KRATOS_EXPECT_TRUE(std::filesystem::exists(expected_path));
    RemoveIfExists(expected_path);
}

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusIOOutputSubModelParts, KratosMeshioPlusPlusFastSuite)
{
    Model model;
    auto& r_model_part = model.CreateModelPart("write");
    PopulateTetrahedraModelPart(r_model_part);
    auto& r_volume = r_model_part.CreateSubModelPart("Volume");
    r_volume.AddNodes({1, 2, 3, 4, 5});
    r_volume.AddElements({1, 2});
    auto& r_surface = r_model_part.CreateSubModelPart("Surface");
    r_surface.AddNodes({1, 2, 3});
    r_surface.AddConditions({1});
    r_model_part.GetProcessInfo()[STEP] = 1;

    { // file series: one file per target and step
        const auto file_path = TestFilePath(".vtu");
        Parameters settings(R"({"output_sub_model_parts" : true})");
        MeshioPlusPlusIO(file_path, settings).WriteModelPart(r_model_part);

        auto labeled = [&file_path](const std::string& rSuffix) {
            return file_path.parent_path() / (file_path.stem().string() + rSuffix + "_1.vtu");
        };
        KRATOS_EXPECT_TRUE(std::filesystem::exists(labeled("")));
        KRATOS_EXPECT_TRUE(std::filesystem::exists(labeled("_write_Volume")));
        KRATOS_EXPECT_TRUE(std::filesystem::exists(labeled("_write_Surface")));
        RemoveIfExists(labeled(""));
        RemoveIfExists(labeled("_write_Volume"));
        RemoveIfExists(labeled("_write_Surface"));
    }
    { // transient XDMF: one time-series file per target
        const auto file_path = TestFilePath(".xdmf");
        auto target = [&file_path](const std::string& rSuffix) {
            return file_path.parent_path() / (file_path.stem().string() + rSuffix + ".xdmf");
        };

        // The IO must be destroyed before the files are inspected and removed: the meshio++
        // time series writer finalizes on destruction, which would recreate a file deleted
        // while it is still alive - and the next run would then append to that stale series.
        {
            Parameters settings(R"({"output_sub_model_parts" : true, "xdmf_data_format" : "XML"})");
            MeshioPlusPlusIO io_write(file_path, settings);
            io_write.WriteModelPart(r_model_part);
            io_write.WriteModelPart(r_model_part);
        }

        for (const std::string suffix : {"", "_write_Volume", "_write_Surface"}) {
            KRATOS_EXPECT_TRUE(std::filesystem::exists(target(suffix)));
            KRATOS_EXPECT_EQ(CountOccurrences(ReadFileContent(target(suffix)), "<Time Value="), 2);
            RemoveIfExists(target(suffix));
        }
    }
}

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusIOGaussPointVariables, KratosMeshioPlusPlusFastSuite)
{
    Model model;
    auto& r_model_part = model.CreateModelPart("write");
    PopulateTetrahedraModelPart(r_model_part);

    const auto file_path = TestFilePath(".vtu");
    // The generic core entities return no integration point results: the
    // in-elements variable must be skipped with a warning (not throw), and the
    // extrapolation process must run producing (zero-valued) nodal data.
    Parameters settings(R"({
        "time_series"                                 : "single_file",
        "gauss_point_variables_in_elements"           : ["CAUCHY_STRESS_VECTOR"],
        "gauss_point_variables_extrapolated_to_nodes" : ["TEMPERATURE"]
    })");
    MeshioPlusPlusIO(file_path, settings).WriteModelPart(r_model_part);

    const std::string content = ReadFileContent(file_path);
    KRATOS_EXPECT_TRUE(content.find("CAUCHY_STRESS_VECTOR") == std::string::npos); // skipped
    KRATOS_EXPECT_TRUE(content.find("TEMPERATURE") != std::string::npos);          // extrapolated nodal data
    RemoveIfExists(file_path);
}

/***********************************************************************************/
/***********************************************************************************/

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusIOReadsGappedMdpaNodeIds, KratosMeshioPlusPlusFastSuite)
{
    // Real Kratos decks routinely have gaps - a sub model part extraction, an entity removal
    // or a deck merge all leave them, which is why ModelPart keys entities in a hash map.
    // The C++ mdpa reader rejected anything but 1..n outright until meshio++ v9.13.0, even
    // under mLenient, so this deck was simply unreadable from this application.
    const auto file_path = TestFilePath(".mdpa");
    {
        std::ofstream deck(file_path);
        deck << "Begin Properties 0\n"
             << "End Properties\n\n"
             << "Begin Nodes\n"
             << "    7   0.0   0.0   0.0\n"
             << "   42   1.0   0.0   0.0\n"
             << "   99   0.0   1.0   0.0\n"
             << "End Nodes\n\n"
             << "Begin Elements Element2D3N\n"
             << "    1   0   7   42   99\n"
             << "End Elements\n";
    }

    Model model;
    auto& r_model_part = model.CreateModelPart("read_back");
    MeshioPlusPlusIO(file_path).ReadModelPart(r_model_part);
    RemoveIfExists(file_path);

    KRATOS_EXPECT_EQ(r_model_part.NumberOfNodes(), 3);
    KRATOS_EXPECT_EQ(r_model_part.NumberOfElements(), 1);
}

/***********************************************************************************/
/***********************************************************************************/

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusIOWriteMdpaIdsPreservesOriginalIds, KratosMeshioPlusPlusFastSuite)
{
    // The mdpa writer renumbers to 1..n unless the mesh carries "mdpa:id". The ids here are
    // chosen so they cannot collide with the coordinates (0.0 / 1.0) anywhere in the file,
    // which makes a plain substring search a sound differential oracle.
    Model model;
    auto& r_source = model.CreateModelPart("source");
    r_source.CreateNewNode(7, 0.0, 0.0, 0.0);
    r_source.CreateNewNode(42, 1.0, 0.0, 0.0);
    r_source.CreateNewNode(99, 0.0, 1.0, 0.0);
    auto p_properties = r_source.CreateNewProperties(0);
    r_source.CreateNewElement("Element2D3N", 55, {7, 42, 99}, p_properties);

    const auto preserved_path = TestFilePath("_preserved.mdpa");
    {
        Parameters settings(R"({"time_series" : "single_file", "write_mdpa_ids" : true})");
        MeshioPlusPlusIO(preserved_path, settings).WriteModelPart(r_source);
    }
    const std::string preserved = ReadFileContent(preserved_path);
    RemoveIfExists(preserved_path);

    const auto renumbered_path = TestFilePath("_renumbered.mdpa");
    {
        Parameters settings(R"({"time_series" : "single_file"})");
        MeshioPlusPlusIO(renumbered_path, settings).WriteModelPart(r_source);
    }
    const std::string renumbered = ReadFileContent(renumbered_path);
    RemoveIfExists(renumbered_path);

    KRATOS_EXPECT_TRUE(preserved.find("99") != std::string::npos);
    KRATOS_EXPECT_TRUE(preserved.find("42") != std::string::npos);
    // Without the setting the very same model part is renumbered, so those ids are gone.
    KRATOS_EXPECT_TRUE(renumbered.find("99") == std::string::npos);
    KRATOS_EXPECT_TRUE(renumbered.find("42") == std::string::npos);
}

/***********************************************************************************/
/***********************************************************************************/

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusIOMdpaKeepExtraBlocks, KratosMeshioPlusPlusFastSuite)
{
    // A top-level table and a Constraints block are refused by default. With
    // "mdpa_keep_extra_blocks" the deck is read through MdpaInfo instead: the nodes and the
    // element arrive, and GetMdpaInfo reports the two blocks a model part cannot hold.
    const auto file_path = TestFilePath(".mdpa");
    RemoveIfExists(file_path);
    {
        std::ofstream file(file_path);
        file << "Begin Nodes\n1 0.0 0.0 0.0\n2 1.0 0.0 0.0\n3 0.0 1.0 0.0\n4 0.0 0.0 1.0\n"
             << "End Nodes\n\n"
             << "Begin Table 1 TIME VELOCITY\n0.0 0.0\n1.0 1.0\nEnd Table\n\n"
             << "Begin Elements Element3D4N\n1 0 1 2 3 4\nEnd Elements\n\n"
             << "Begin Constraints\n1 LinearMasterSlaveConstraint 1 2\nEnd Constraints\n";
    }

    Model model;
    {
        auto& r_strict = model.CreateModelPart("strict");
        MeshioPlusPlusIO io_read(file_path);
        KRATOS_EXPECT_EXCEPTION_IS_THROWN(io_read.ReadModelPart(r_strict), "");
    }
    {
        auto& r_kept = model.CreateModelPart("kept");
        Parameters settings(R"({"mdpa_keep_extra_blocks" : true})");
        MeshioPlusPlusIO io_read(file_path, settings);
        KRATOS_EXPECT_FALSE(io_read.GetMdpaInfo()["recognised"].GetBool());
        io_read.ReadModelPart(r_kept);
        KRATOS_EXPECT_EQ(r_kept.NumberOfNodes(), 4);
        KRATOS_EXPECT_EQ(r_kept.NumberOfElements(), 1);
        const Parameters info = io_read.GetMdpaInfo();
        KRATOS_EXPECT_TRUE(info["recognised"].GetBool());
        KRATOS_EXPECT_EQ(info["number_of_tables"].GetInt(), 1);
        KRATOS_EXPECT_EQ(info["raw_blocks"].size(), 1);
        KRATOS_EXPECT_EQ(info["number_of_sub_model_part_geometry_ids"].GetInt(), 0);
        KRATOS_EXPECT_EQ(info["number_of_sub_model_part_constraint_ids"].GetInt(), 0);
    }

    RemoveIfExists(file_path);
}

/***********************************************************************************/
/***********************************************************************************/

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusIOMdpaSubModelPartGeometryAndConstraintIds, KratosMeshioPlusPlusFastSuite)
{
    // The geometry and constraint ids a sub model part lists (meshio++ v16.29.0) are kept in
    // MdpaInfo, nested parts included, and GetMdpaInfo counts them.
    const auto file_path = TestFilePath(".mdpa");
    RemoveIfExists(file_path);
    {
        std::ofstream file(file_path);
        file << "Begin Nodes\n1 0.0 0.0 0.0\n2 1.0 0.0 0.0\n3 0.0 1.0 0.0\n4 0.0 0.0 1.0\n"
             << "End Nodes\n\n"
             << "Begin Elements Element3D4N\n1 0 1 2 3 4\nEnd Elements\n\n"
             << "Begin Geometries Triangle3D3\n17 1 2 3\nEnd Geometries\n\n"
             << "Begin Constraints LinearMasterSlaveConstraint\n"
             << "91 1 DISPLACEMENT_X 2 DISPLACEMENT_X 1.0 0.0\nEnd Constraints\n\n"
             << "Begin SubModelPart Extra\n"
             << "    Begin SubModelPart Inner\n"
             << "        Begin SubModelPartGeometries\n17\n        End SubModelPartGeometries\n"
             << "        Begin SubModelPartConstraints\n91\n        End SubModelPartConstraints\n"
             << "    End SubModelPart\n"
             << "End SubModelPart\n";
    }

    Model model;
    auto& r_model_part = model.CreateModelPart("kept");
    Parameters settings(R"({"mdpa_keep_extra_blocks" : true})");
    MeshioPlusPlusIO io_read(file_path, settings);
    io_read.ReadModelPart(r_model_part);
    KRATOS_EXPECT_EQ(r_model_part.NumberOfNodes(), 4);
    KRATOS_EXPECT_EQ(r_model_part.NumberOfElements(), 1);
    const Parameters info = io_read.GetMdpaInfo();
    KRATOS_EXPECT_TRUE(info["recognised"].GetBool());
    KRATOS_EXPECT_EQ(info["number_of_geometry_blocks"].GetInt(), 1);
    KRATOS_EXPECT_EQ(info["number_of_sub_model_part_geometry_ids"].GetInt(), 1);
    KRATOS_EXPECT_EQ(info["number_of_sub_model_part_constraint_ids"].GetInt(), 1);

    RemoveIfExists(file_path);
}

/***********************************************************************************/
/***********************************************************************************/

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusIOLenientSkipsUnsupportedConstructs, KratosMeshioPlusPlusFastSuite)
{
    // "Begin Geometries" is a construct the C++ mdpa reader cannot represent: strict (the
    // default "lenient" : false) throws naming it, "lenient" warns and skips it instead,
    // leaving the rest of the deck - the nodes and the element - readable.
    const auto file_path = TestFilePath(".mdpa");
    RemoveIfExists(file_path);
    {
        std::ofstream file(file_path);
        file << "Begin Nodes\n1 0.0 0.0 0.0\n2 1.0 0.0 0.0\n3 0.0 1.0 0.0\n4 0.0 0.0 1.0\n"
             << "End Nodes\n\n"
             << "Begin Geometries\nSomeGeometry 1 1 2 3 4\nEnd Geometries\n\n"
             << "Begin Elements Element3D4N\n1 0 1 2 3 4\nEnd Elements\n";
    }

    Model model;
    {
        auto& r_strict = model.CreateModelPart("strict");
        MeshioPlusPlusIO io_read(file_path);
        KRATOS_EXPECT_EXCEPTION_IS_THROWN(io_read.ReadModelPart(r_strict), "Geometries");
    }
    {
        auto& r_lenient = model.CreateModelPart("lenient");
        Parameters settings(R"({"lenient" : true})");
        MeshioPlusPlusIO io_read(file_path, settings);
        io_read.ReadModelPart(r_lenient);
        KRATOS_EXPECT_EQ(r_lenient.NumberOfNodes(), 4);
        KRATOS_EXPECT_EQ(r_lenient.NumberOfElements(), 1);
    }

    RemoveIfExists(file_path);
}

/***********************************************************************************/
/***********************************************************************************/

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusIOTimeStepOutOfRangeThrows, KratosMeshioPlusPlusFastSuite)
{
    // Tecplot's reader calls ReadOptions::ResolveTimeStep unconditionally, even for a
    // non-transient file (no SOLUTIONTIME), unlike gmsh/EnSight which skip the call entirely
    // when the file carries no timeline at all - so "time_step" 0 (the default, a no-op)
    // still reads normally, and any other value throws by name instead of silently reading
    // step 0, proof "time_step" actually reaches the reader through the new registry_read()
    // call rather than being silently ignored.
    // The C++ tecplot writer supports a single cell type, so this uses tetrahedra only
    // (PopulateTetrahedraModelPart also carries a triangle condition, which it would refuse).
    Model model;
    auto& r_write_model_part = model.CreateModelPart("write");
    auto p_properties = r_write_model_part.CreateNewProperties(1);
    r_write_model_part.CreateNewNode(1, 0.0, 0.0, 0.0);
    r_write_model_part.CreateNewNode(2, 1.0, 0.0, 0.0);
    r_write_model_part.CreateNewNode(3, 0.0, 1.0, 0.0);
    r_write_model_part.CreateNewNode(4, 0.0, 0.0, 1.0);
    r_write_model_part.CreateNewNode(5, 1.0, 1.0, 1.0);
    r_write_model_part.CreateNewElement("Element3D4N", 1, {1, 2, 3, 4}, p_properties);
    r_write_model_part.CreateNewElement("Element3D4N", 2, {2, 3, 4, 5}, p_properties);
    const auto file_path = TestFilePath(".dat");
    {
        Parameters settings(R"({"time_series" : "single_file"})");
        MeshioPlusPlusIO(file_path, settings).WriteModelPart(r_write_model_part);
    }

    {
        auto& r_read = model.CreateModelPart("read_default");
        MeshioPlusPlusIO io_read(file_path);
        io_read.ReadModelPart(r_read);
        KRATOS_EXPECT_EQ(r_read.NumberOfNodes(), r_write_model_part.NumberOfNodes());
    }
    {
        auto& r_read = model.CreateModelPart("read_out_of_range");
        Parameters settings(R"({"time_step" : 3})");
        MeshioPlusPlusIO io_read(file_path, settings);
        KRATOS_EXPECT_EXCEPTION_IS_THROWN(io_read.ReadModelPart(r_read), "time step");
    }

    RemoveIfExists(file_path);
}

/***********************************************************************************/
/***********************************************************************************/

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusIOSniffFormat, KratosMeshioPlusPlusFastSuite)
{
    // Identifies the format from content, not extension: written through a deliberately
    // misleading suffix, an OFF mesh is still reported as "off".
    Model model;
    auto& r_source = model.CreateModelPart("source");
    r_source.CreateNewNode(1, 0.0, 0.0, 0.0);
    r_source.CreateNewNode(2, 1.0, 0.0, 0.0);
    r_source.CreateNewNode(3, 0.0, 1.0, 0.0);
    auto p_properties = r_source.CreateNewProperties(0);
    r_source.CreateNewElement("Element2D3N", 1, {1, 2, 3}, p_properties);

    const auto file_path = TestFilePath(".misleading_suffix");
    {
        Parameters settings(R"({"format" : "off", "time_series" : "single_file"})");
        MeshioPlusPlusIO(file_path, settings).WriteModelPart(r_source);
    }
    const std::string sniffed = MeshioPlusPlusIO::SniffFormat(file_path);
    RemoveIfExists(file_path);
    KRATOS_EXPECT_EQ(sniffed, "off");

    // Deliberately conservative: it answers "" rather than guessing. mdpa carries no
    // signature the sniffer recognizes, so a Kratos deck is exactly such a case.
    const auto opaque_path = TestFilePath(".opaque");
    {
        std::ofstream deck(opaque_path);
        deck << "Begin Nodes\n    1   0.0   0.0   0.0\nEnd Nodes\n";
    }
    const std::string unknown = MeshioPlusPlusIO::SniffFormat(opaque_path);
    RemoveIfExists(opaque_path);
    KRATOS_EXPECT_TRUE(unknown.empty());
}


/***********************************************************************************/
/***********************************************************************************/

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusIOGidFormatIsKnown, KratosMeshioPlusPlusFastSuite)
{
    // gid is registered in meshio++'s registry both ways, so it must reach this IO's own enum -
    // without the entry, resolving a ".post.msh" path throws instead of writing.
    KRATOS_EXPECT_EQ(MeshioPlusPlusIO::FormatFromString("gid"), MeshioPlusPlusIO::Format::GID);
    KRATOS_EXPECT_EQ(MeshioPlusPlusIO::FormatName(MeshioPlusPlusIO::Format::GID), "gid");
    KRATOS_EXPECT_EQ(MeshioPlusPlusIO::ResolveFormat("results.post.msh"), MeshioPlusPlusIO::Format::GID);
    // The compound extension must beat ".msh"'s own entry, which resolves to gmsh.
    KRATOS_EXPECT_EQ(MeshioPlusPlusIO::ResolveFormat("results.msh"), MeshioPlusPlusIO::Format::GMSH);

    const auto read_formats = MeshioPlusPlusIO::GetSupportedReadFormats();
    KRATOS_EXPECT_TRUE(std::find(read_formats.begin(), read_formats.end(), "gid") != read_formats.end());
}

/***********************************************************************************/
/***********************************************************************************/

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusIOGidRoundTrip, KratosMeshioPlusPlusFastSuite)
{
    if (!MeshioPlusPlusIO::IsFormatAvailable(MeshioPlusPlusIO::Format::GID)) {
        GTEST_SKIP() << "This build has no gidpost (GiD writing needs zlib)";
    }

    Model model;
    auto& r_write_model_part = model.CreateModelPart("write");
    auto& r_read_model_part = model.CreateModelPart("read");
    PopulateTetrahedraModelPart(r_write_model_part);

    // The ascii flavour writes a .post.msh/.post.res sibling pair.
    const auto file_path = TestFilePath(".post.msh");
    const auto results_path = TestFilePath(".post.res");
    RemoveIfExists(file_path);
    RemoveIfExists(results_path);
    {
        Parameters settings(R"({"time_series" : "single_file", "gid_mode" : "ascii"})");
        MeshioPlusPlusIO io_write(file_path, settings);
        io_write.WriteModelPart(r_write_model_part);
    }
    KRATOS_EXPECT_TRUE(std::filesystem::exists(file_path));

    MeshioPlusPlusIO io_read(file_path);
    io_read.ReadModelPart(r_read_model_part);
    KRATOS_EXPECT_EQ(r_read_model_part.NumberOfNodes(), r_write_model_part.NumberOfNodes());
    KRATOS_EXPECT_GT(r_read_model_part.NumberOfElements(), 0);

    RemoveIfExists(file_path);
    RemoveIfExists(results_path);
}

/***********************************************************************************/
/***********************************************************************************/

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusIOGidCompoundExtensionFileSeries, KratosMeshioPlusPlusFastSuite)
{
    if (!MeshioPlusPlusIO::IsFormatAvailable(MeshioPlusPlusIO::Format::GID)) {
        GTEST_SKIP() << "This build has no gidpost (GiD writing needs zlib)";
    }

    Model model;
    auto& r_model_part = model.CreateModelPart("write");
    PopulateTetrahedraModelPart(r_model_part);
    r_model_part.GetProcessInfo()[STEP] = 3;

    // std::filesystem splits at the last dot, which would give "TestName.post_3.msh" - a name no
    // longer resolving to gid at all. The label must land before the compound extension.
    const auto base_path = TestFilePath(".post.msh");
    const auto expected = std::filesystem::temp_directory_path() /
        (std::string(::testing::UnitTest::GetInstance()->current_test_info()->name()) + "_3.post.msh");
    RemoveIfExists(expected);
    {
        Parameters settings(R"({"time_series" : "file_series", "gid_mode" : "ascii"})");
        MeshioPlusPlusIO io_write(base_path, settings);
        io_write.WriteModelPart(r_model_part);
    }

    KRATOS_EXPECT_TRUE(std::filesystem::exists(expected));
    KRATOS_EXPECT_EQ(MeshioPlusPlusIO::ResolveFormat(expected), MeshioPlusPlusIO::Format::GID);

    RemoveIfExists(expected);
    RemoveIfExists(expected.parent_path() / (expected.stem().stem().string() + ".post.res"));
}

/***********************************************************************************/
/***********************************************************************************/

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusIOGidTimeSeries, KratosMeshioPlusPlusFastSuite)
{
    if (!MeshioPlusPlusIO::IsFormatAvailable(MeshioPlusPlusIO::Format::GID)) {
        GTEST_SKIP() << "This build has no gidpost (GiD writing needs zlib)";
    }

    Model model;
    auto& r_model_part = model.CreateModelPart("write");
    r_model_part.AddNodalSolutionStepVariable(TEMPERATURE);
    PopulateTetrahedraModelPart(r_model_part);

    const auto file_path = TestFilePath(".post.msh");
    const auto results_path = TestFilePath(".post.res");
    RemoveIfExists(file_path);
    RemoveIfExists(results_path);

    constexpr int number_of_steps = 3;
    {
        Parameters settings(R"({"gid_mode" : "ascii", "output_control_type" : "time",
                                "nodal_solution_step_data_variables" : ["TEMPERATURE"]})");
        MeshioPlusPlusIO io_write(file_path, settings);
        for (int step = 0; step < number_of_steps; ++step) {
            r_model_part.GetProcessInfo()[TIME] = 0.5 * (step + 1);
            for (auto& r_node : r_model_part.Nodes()) {
                r_node.FastGetSolutionStepValue(TEMPERATURE) = step * 10.0 + r_node.X();
            }
            io_write.WriteModelPart(r_model_part);
        }
        // Nothing is on disk until here: write_gid_series pulls every step at once.
        KRATOS_EXPECT_FALSE(std::filesystem::exists(file_path));
        io_write.CloseOutput();
    }
    KRATOS_EXPECT_TRUE(std::filesystem::exists(file_path));

    // gid gained a metadata reader in v10.19.0, so the step count comes back without a full read.
    const MeshioPlusPlusIO io_read(file_path);
    KRATOS_EXPECT_EQ(io_read.GetNumberOfTimeSteps(), number_of_steps);
    const std::vector<double> time_values = io_read.GetTimeValues();
    KRATOS_EXPECT_EQ(time_values.size(), static_cast<std::size_t>(number_of_steps));
    KRATOS_EXPECT_NEAR(time_values.front(), 0.5, 1e-9);
    KRATOS_EXPECT_NEAR(time_values.back(), 1.5, 1e-9);

    RemoveIfExists(file_path);
    RemoveIfExists(results_path);
}

/***********************************************************************************/
/***********************************************************************************/

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusIOGidUnknownModeThrows, KratosMeshioPlusPlusFastSuite)
{
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(
        MeshioPlusPlusIO(TestFilePath(".post.msh"), Parameters(R"({"gid_mode" : "not_a_mode"})")),
        "Unknown \"gid_mode\" setting");
}

/***********************************************************************************/
/***********************************************************************************/

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusIOUnknownProvenanceModeThrows, KratosMeshioPlusPlusFastSuite)
{
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(
        MeshioPlusPlusIO(TestFilePath(".vtu"), Parameters(R"({"provenance" : "sometimes"})")),
        "Unknown \"provenance\" setting");
}

/***********************************************************************************/
/***********************************************************************************/

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusIOProvenanceRoundTrip, KratosMeshioPlusPlusFastSuite)
{
    Model model;
    auto& r_model_part = model.CreateModelPart("MyStructure");
    PopulateTetrahedraModelPart(r_model_part);

    // vtu carries the block as an XML comment; provenance is on by default upstream, so this is
    // asserting that the Kratos source line reaches it, not that the block exists at all.
    const auto file_path = TestFilePath(".vtu");
    RemoveIfExists(file_path);
    {
        Parameters settings(R"({"time_series" : "single_file", "provenance" : "best_effort"})");
        MeshioPlusPlusIO io_write(file_path, settings);
        io_write.WriteModelPart(r_model_part);
    }

    const MeshioPlusPlusIO io_read(file_path);
    const Parameters provenance = io_read.GetProvenance();
    KRATOS_EXPECT_TRUE(provenance["recognised"].GetBool());
    KRATOS_EXPECT_FALSE(provenance["lines"].GetStringArray().empty());

    RemoveIfExists(file_path);
}

/***********************************************************************************/
/***********************************************************************************/

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusIOProvenanceNotRecognised, KratosMeshioPlusPlusFastSuite)
{
    Model model;
    auto& r_model_part = model.CreateModelPart("read");

    // An mdpa this IO never wrote: the honest answer is "no block of mine", not an empty guess.
    const auto file_path = TestFilePath(".mdpa");
    RemoveIfExists(file_path);
    {
        std::ofstream file(file_path);
        file << "Begin Nodes\n1 0.0 0.0 0.0\n2 1.0 0.0 0.0\n3 0.0 1.0 0.0\n4 0.0 0.0 1.0\n"
             << "End Nodes\n\nBegin Elements Element3D4N\n1 0 1 2 3 4\nEnd Elements\n";
    }

    const MeshioPlusPlusIO io_read(file_path);
    KRATOS_EXPECT_FALSE(io_read.GetProvenance()["recognised"].GetBool());

    RemoveIfExists(file_path);
}

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusIOFormatIntrospectionAbi16, KratosMeshioPlusPlusFastSuite)
{
    // The formats meshio++ v14.0.0 - v16.1.0 added, and which way they go
    const auto read_formats = MeshioPlusPlusIO::GetSupportedReadFormats();
    const auto write_formats = MeshioPlusPlusIO::GetSupportedWriteFormats();
    const auto contains = [](const std::vector<std::string>& rNames, const std::string& rName) {
        return std::find(rNames.begin(), rNames.end(), rName) != rNames.end();
    };
    for (const std::string name : {"pvtu", "pvtp", "pvd", "pcd", "xyz", "lsdyna", "code_aster", "mphbin"}) {
        KRATOS_EXPECT_TRUE(contains(read_formats, name));
        KRATOS_EXPECT_TRUE(contains(write_formats, name));
    }
    // CalculiX results are written since meshio++ v16.39.0, MSC Nastran HDF5 results since
    // v17.3.0, and glTF is write-only
    KRATOS_EXPECT_TRUE(contains(read_formats, "frd"));
    KRATOS_EXPECT_TRUE(contains(write_formats, "frd"));
    // glTF is read too since meshio++ v17.1.0
    KRATOS_EXPECT_TRUE(contains(write_formats, "gltf"));
    KRATOS_EXPECT_TRUE(contains(read_formats, "gltf"));
    if (MeshioPlusPlusIO::IsFormatAvailable(MeshioPlusPlusIO::Format::VTKHDF)) {
        KRATOS_EXPECT_TRUE(contains(read_formats, "vtkhdf"));
        KRATOS_EXPECT_TRUE(contains(write_formats, "vtkhdf"));
        KRATOS_EXPECT_TRUE(contains(read_formats, "nastran_h5"));
        KRATOS_EXPECT_TRUE(contains(write_formats, "nastran_h5"));
    }

    // Name <-> enum
    KRATOS_EXPECT_EQ(static_cast<int>(MeshioPlusPlusIO::FormatFromString("code_aster")),
                     static_cast<int>(MeshioPlusPlusIO::Format::CODE_ASTER));
    KRATOS_EXPECT_EQ(MeshioPlusPlusIO::FormatName(MeshioPlusPlusIO::Format::NASTRAN_H5), "nastran_h5");
    KRATOS_EXPECT_EQ(MeshioPlusPlusIO::FormatName(MeshioPlusPlusIO::Format::XYZ), "xyz");

    // Every extension upstream now claims must resolve - an unknown name would throw here
    const std::vector<std::pair<std::string, MeshioPlusPlusIO::Format>> extensions = {
        {"mesh.k", MeshioPlusPlusIO::Format::LSDYNA},
        {"mesh.key", MeshioPlusPlusIO::Format::LSDYNA},
        {"mesh.mail", MeshioPlusPlusIO::Format::CODE_ASTER},
        {"mesh.mphbin", MeshioPlusPlusIO::Format::MPHBIN},
        {"mesh.pcd", MeshioPlusPlusIO::Format::PCD},
        {"mesh.xyz", MeshioPlusPlusIO::Format::XYZ},
        {"mesh.txt", MeshioPlusPlusIO::Format::XYZ},
        {"mesh.glb", MeshioPlusPlusIO::Format::GLTF},
        {"mesh.gltf", MeshioPlusPlusIO::Format::GLTF},
        {"mesh.pvtu", MeshioPlusPlusIO::Format::PVTU},
        {"mesh.pvtp", MeshioPlusPlusIO::Format::PVTP},
        {"mesh.pvd", MeshioPlusPlusIO::Format::PVD},
        {"mesh.frd", MeshioPlusPlusIO::Format::FRD},
        {"mesh.uff", MeshioPlusPlusIO::Format::UNV},
        {"mesh.vtkhdf", MeshioPlusPlusIO::Format::VTKHDF},
        {"mesh.h5", MeshioPlusPlusIO::Format::NASTRAN_H5},
    };
    for (const auto& [r_path, format] : extensions) {
        KRATOS_EXPECT_EQ(static_cast<int>(MeshioPlusPlusIO::ResolveFormat(r_path)), static_cast<int>(format));
    }
    // GiD's compound extension still wins over nastran_h5's ".h5"
    KRATOS_EXPECT_EQ(static_cast<int>(MeshioPlusPlusIO::ResolveFormat("results.post.h5")),
                     static_cast<int>(MeshioPlusPlusIO::Format::GID));
}

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusIOWriteReadLsDyna, KratosMeshioPlusPlusFastSuite)
{
    WriteReadRoundTrip(".k");
}

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusIOWriteReadCodeAster, KratosMeshioPlusPlusFastSuite)
{
    WriteReadRoundTrip(".mail");
}

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusIOWriteReadMphbin, KratosMeshioPlusPlusFastSuite)
{
    WriteReadRoundTrip(".mphbin");
}

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusIOWriteReadVtkhdf, KratosMeshioPlusPlusFastSuite)
{
    if (!MeshioPlusPlusIO::IsFormatAvailable(MeshioPlusPlusIO::Format::VTKHDF)) {
        GTEST_SKIP() << "vtkhdf requires an HDF5-enabled build";
    }
    WriteReadRoundTrip(".vtkhdf");
}

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusIOWriteReadPvtu, KratosMeshioPlusPlusFastSuite)
{
    Model model;
    auto& r_write_model_part = model.CreateModelPart("write");
    auto& r_read_model_part = model.CreateModelPart("read");
    PopulateTetrahedraModelPart(r_write_model_part);

    // No "partition:part" cell data: the index names a single piece in its sibling directory
    const auto file_path = TestFilePath(".pvtu");
    {
        Parameters settings(R"({"time_series" : "single_file"})");
        MeshioPlusPlusIO io_write(file_path, settings);
        io_write.WriteModelPart(r_write_model_part);
    }
    auto pieces_directory = file_path;
    pieces_directory.replace_extension();
    KRATOS_EXPECT_TRUE(std::filesystem::is_directory(pieces_directory));
    {
        MeshioPlusPlusIO io_read(file_path);
        io_read.ReadModelPart(r_read_model_part);
    }
    RemoveIndexAndPieces(file_path);

    ExpectSameMesh(r_write_model_part, r_read_model_part);
}

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusIOWriteReadPvtp, KratosMeshioPlusPlusFastSuite)
{
    Model model;
    auto& r_write_model_part = model.CreateModelPart("write");
    auto& r_read_model_part = model.CreateModelPart("read");
    PopulateTriangleModelPart(r_write_model_part);

    const auto file_path = TestFilePath(".pvtp");
    {
        Parameters settings(R"({"time_series" : "single_file", "file_format" : "ascii"})");
        MeshioPlusPlusIO io_write(file_path, settings);
        io_write.WriteModelPart(r_write_model_part);
    }
    {
        MeshioPlusPlusIO io_read(file_path);
        io_read.ReadModelPart(r_read_model_part);
    }
    RemoveIndexAndPieces(file_path);

    ExpectSameMesh(r_write_model_part, r_read_model_part);
}

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusIOPointClouds, KratosMeshioPlusPlusFastSuite)
{
    // pcd (every DATA mode) and xyz keep the points only
    const std::vector<std::pair<std::string, std::string>> cases = {
        {".pcd", R"({"time_series" : "single_file"})"},
        {".pcd", R"({"time_series" : "single_file", "file_format" : "ascii"})"},
        {".pcd", R"({"time_series" : "single_file", "pcd_compressed" : true, "pcd_float64_points" : true})"},
        {".xyz", R"({"time_series" : "single_file"})"},
    };
    for (const auto& [r_extension, r_settings] : cases) {
        Model model;
        auto& r_write_model_part = model.CreateModelPart("write");
        auto& r_read_model_part = model.CreateModelPart("read");
        PopulateTetrahedraModelPart(r_write_model_part);

        const auto file_path = TestFilePath(r_extension);
        {
            MeshioPlusPlusIO io_write(file_path, Parameters(r_settings));
            io_write.WriteModelPart(r_write_model_part);
        }
        {
            MeshioPlusPlusIO io_read(file_path);
            io_read.ReadModelPart(r_read_model_part);
        }
        RemoveIfExists(file_path);

        KRATOS_EXPECT_EQ(r_read_model_part.NumberOfNodes(), r_write_model_part.NumberOfNodes());
        auto it_read = r_read_model_part.NodesBegin();
        for (const auto& r_node : r_write_model_part.Nodes()) {
            KRATOS_EXPECT_NEAR(r_node.X(), it_read->X(), 1e-6);
            KRATOS_EXPECT_NEAR(r_node.Y(), it_read->Y(), 1e-6);
            KRATOS_EXPECT_NEAR(r_node.Z(), it_read->Z(), 1e-6);
            ++it_read;
        }
    }
}

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusIOPcdCompressedIsBinaryCompressed, KratosMeshioPlusPlusFastSuite)
{
    Model model;
    auto& r_model_part = model.CreateModelPart("write");
    PopulateTetrahedraModelPart(r_model_part);

    const auto file_path = TestFilePath(".pcd");
    {
        MeshioPlusPlusIO io_write(file_path, Parameters(R"({"time_series" : "single_file", "pcd_compressed" : true})"));
        io_write.WriteModelPart(r_model_part);
    }
    const std::string content = ReadFileContent(file_path);
    RemoveIfExists(file_path);
    KRATOS_EXPECT_NE(content.find("DATA binary_compressed"), std::string::npos);
}

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusIOGltfWrite, KratosMeshioPlusPlusFastSuite)
{
    Model model;
    auto& r_model_part = model.CreateModelPart("write");
    PopulateTetrahedraModelPart(r_model_part);
    for (auto& r_node : r_model_part.Nodes()) {
        r_node.SetValue(TEMPERATURE, static_cast<double>(r_node.Id()));
    }

    // A .glb is the binary container: a 12-byte header opening with the "glTF" magic
    const auto file_path = TestFilePath(".glb");
    {
        Parameters settings(R"({
            "time_series"                : "single_file",
            "nodal_data_value_variables" : ["TEMPERATURE"],
            "gltf_settings"              : {
                "color_by" : "TEMPERATURE",
                "cmap"     : "coolwarm",
                "range"    : [0.0, 5.0],
                "up_axis"  : "z"
            }
        })");
        MeshioPlusPlusIO io_write(file_path, settings);
        io_write.WriteModelPart(r_model_part);
    }
    const std::string content = ReadFileContent(file_path);
    RemoveIfExists(file_path);
    KRATOS_EXPECT_TRUE(content.size() > 12);
    KRATOS_EXPECT_EQ(content.substr(0, 4), "glTF");

    // The glTF names are validated at construction, like every other enumerated setting
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(
        MeshioPlusPlusIO(file_path, Parameters(R"({"gltf_settings" : {"container" : "zip"}})")),
        "Invalid \"gltf_settings\"");
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(
        MeshioPlusPlusIO(file_path, Parameters(R"({"gltf_settings" : {"range" : [1.0]}})")),
        "must be empty (automatic) or [min, max]");
}

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusIOOpenFoamBinaryWrite, KratosMeshioPlusPlusFastSuite)
{
    Model model;
    auto& r_write_model_part = model.CreateModelPart("write");
    auto& r_read_model_part = model.CreateModelPart("read");
    PopulateTetrahedraModelPart(r_write_model_part);

    const auto case_directory = std::filesystem::temp_directory_path() / "MeshioPlusPlusIOOpenFoamBinaryWrite";
    std::filesystem::remove_all(case_directory);
    std::filesystem::create_directories(case_directory);
    const auto file_path = case_directory / "case.foam";
    {
        Parameters settings(R"({
            "time_series"         : "single_file",
            "file_format"         : "binary",
            "entity_type"         : "element",
            "openfoam_label_bits" : 64
        })");
        MeshioPlusPlusIO io_write(file_path, settings);
        io_write.WriteModelPart(r_write_model_part);
    }
    const std::string owner = ReadFileContent(case_directory / "constant" / "polyMesh" / "owner");
    KRATOS_EXPECT_NE(owner.find("binary"), std::string::npos);
    KRATOS_EXPECT_NE(owner.find("label=64"), std::string::npos);
    {
        MeshioPlusPlusIO io_read(file_path);
        io_read.ReadModelPart(r_read_model_part);
    }
    std::filesystem::remove_all(case_directory);

    KRATOS_EXPECT_EQ(r_read_model_part.NumberOfNodes(), r_write_model_part.NumberOfNodes());
    KRATOS_EXPECT_EQ(r_read_model_part.NumberOfElements(), r_write_model_part.NumberOfElements());

    KRATOS_EXPECT_EXCEPTION_IS_THROWN(
        MeshioPlusPlusIO(file_path, Parameters(R"({"openfoam_label_bits" : 16})")),
        "\"openfoam_label_bits\" must be 32 or 64");
}

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusIOPvdTimeSeries, KratosMeshioPlusPlusFastSuite)
{
    Model model;
    auto& r_model_part = model.CreateModelPart("write");
    r_model_part.AddNodalSolutionStepVariable(TEMPERATURE);
    PopulateTetrahedraModelPart(r_model_part);
    auto& r_process_info = r_model_part.GetProcessInfo();

    const auto file_path = TestFilePath(".pvd");
    RemoveIndexAndPieces(file_path);
    Parameters settings(R"({
        "output_control_type"                : "time",
        "nodal_solution_step_data_variables" : ["TEMPERATURE"]
    })");
    {
        MeshioPlusPlusIO io_write(file_path, settings.Clone());
        for (int step = 1; step <= 3; ++step) {
            r_process_info[TIME] = 0.25 * step;
            for (auto& r_node : r_model_part.Nodes()) {
                r_node.FastGetSolutionStepValue(TEMPERATURE) = step * r_node.Id();
            }
            io_write.WriteModelPart(r_model_part);
        }
        io_write.CloseOutput();
    }

    // One index, not a file series: the steps are its DataSets
    KRATOS_EXPECT_EQ(CountOccurrences(ReadFileContent(file_path), "<DataSet"), 3);

    MeshioPlusPlusIO io_read(file_path);
    const auto time_values = io_read.GetTimeValues();
    KRATOS_EXPECT_EQ(time_values.size(), 3);
    for (std::size_t i = 0; i < time_values.size(); ++i) {
        KRATOS_EXPECT_NEAR(time_values[i], 0.25 * (i + 1), 1e-12);
    }

    // "time_step" selects a step of the collection
    Model read_model;
    auto& r_read_model_part = read_model.CreateModelPart("read");
    MeshioPlusPlusIO io_step(file_path, Parameters(R"({"time_step" : -1})"));
    io_step.ReadModelPart(r_read_model_part);
    KRATOS_EXPECT_EQ(r_read_model_part.NumberOfNodes(), r_model_part.NumberOfNodes());

    RemoveIndexAndPieces(file_path);
}

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusIOVtkhdfTimeSeries, KratosMeshioPlusPlusFastSuite)
{
    if (!MeshioPlusPlusIO::IsFormatAvailable(MeshioPlusPlusIO::Format::VTKHDF)) {
        GTEST_SKIP() << "vtkhdf requires an HDF5-enabled build";
    }

    Model model;
    auto& r_model_part = model.CreateModelPart("write");
    r_model_part.AddNodalSolutionStepVariable(TEMPERATURE);
    PopulateTetrahedraModelPart(r_model_part);
    auto& r_process_info = r_model_part.GetProcessInfo();

    const auto file_path = TestFilePath(".vtkhdf");
    RemoveIfExists(file_path);
    Parameters settings(R"({
        "output_control_type"                : "time",
        "nodal_solution_step_data_variables" : ["TEMPERATURE"]
    })");
    {
        MeshioPlusPlusIO io_write(file_path, settings.Clone());
        for (int step = 1; step <= 3; ++step) {
            r_process_info[TIME] = 0.1 * step;
            for (auto& r_node : r_model_part.Nodes()) {
                r_node.FastGetSolutionStepValue(TEMPERATURE) = step * r_node.Id();
            }
            io_write.WriteModelPart(r_model_part);
        }
    }
    KRATOS_EXPECT_EQ(MeshioPlusPlusIO(file_path).GetNumberOfTimeSteps(), 3);

    { // A NEW IO on the same file must continue the series rather than restart it
        MeshioPlusPlusIO io_append(file_path, settings.Clone());
        r_process_info[TIME] = 0.4;
        io_append.WriteModelPart(r_model_part);
    }
    const auto time_values = MeshioPlusPlusIO(file_path).GetTimeValues();
    KRATOS_EXPECT_EQ(time_values.size(), 4);
    KRATOS_EXPECT_NEAR(time_values.back(), 0.4, 1e-12);

    RemoveIfExists(file_path);
}

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusIOPartitionedPiecesAndGhosts, KratosMeshioPlusPlusFastSuite)
{
    // A 4 x 1 x 1 hexahedra lattice cut into two parts with one ghost layer, written the way
    // meshio++'s own "partition" command writes it: one .pvtu over both pieces, halo included.
    Model model;
    auto& r_source = model.CreateModelPart("source");
    Parameters grid_settings(R"({"dims" : [4, 1, 1], "origin" : [0.0, 0.0, 0.0], "spacing" : [1.0, 1.0, 1.0]})");
    MeshioPlusPlusMeshOperations::Grid(grid_settings, r_source);
    const std::size_t number_of_cells = r_source.NumberOfElements();
    KRATOS_EXPECT_EQ(number_of_cells, 4);

    const auto mesh = Internals::ModelPartToMeshWithData(r_source, true, false, false, Internals::FieldDataSelection());
    meshioplusplus::PartitionOptions options;
    options.mNParts = 2;
    options.mGhostLayers = 1;
    const auto result = meshioplusplus::partition(mesh, options);
    std::vector<const meshioplusplus::Mesh*> pieces;
    for (const auto& r_piece : result.mPieces) {
        pieces.push_back(&r_piece.mMesh);
    }

    const auto file_path = TestFilePath(".pvtu");
    RemoveIndexAndPieces(file_path);
    meshioplusplus::write_pvtu_pieces_codec(file_path.string(), pieces, true, meshioplusplus::detail::VtkCodec::None);

    const auto read = [&file_path](const std::string& rSettings) {
        Model read_model;
        auto& r_model_part = read_model.CreateModelPart("read");
        MeshioPlusPlusIO io(file_path, Parameters(rSettings));
        io.ReadModelPart(r_model_part);
        return r_model_part.NumberOfElements();
    };

    // Kept, the halo duplicates cells across the pieces; dropped, every cell is owned once
    const std::size_t merged_with_ghosts = read(R"({})");
    const std::size_t merged_without_ghosts = read(R"({"ghosts" : "drop"})");
    KRATOS_EXPECT_EQ(merged_without_ghosts, number_of_cells);
    KRATOS_EXPECT_GT(merged_with_ghosts, merged_without_ghosts);

    // One piece at a time, owned cells only: the two halves add up to the whole
    const std::size_t first = read(R"({"select_piece" : true, "piece" : 0, "ghosts" : "drop"})");
    const std::size_t last = read(R"({"select_piece" : true, "piece" : -1, "ghosts" : "drop"})");
    KRATOS_EXPECT_GT(first, 0);
    KRATOS_EXPECT_GT(last, 0);
    KRATOS_EXPECT_EQ(first + last, number_of_cells);

    KRATOS_EXPECT_EXCEPTION_IS_THROWN(
        MeshioPlusPlusIO(file_path, Parameters(R"({"ghosts" : "hide"})")),
        "Unknown \"ghosts\" setting");

    RemoveIndexAndPieces(file_path);
}

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusIOFormatIntrospectionV16_13, KratosMeshioPlusPlusFastSuite)
{
    const auto read_formats = MeshioPlusPlusIO::GetSupportedReadFormats();
    const auto write_formats = MeshioPlusPlusIO::GetSupportedWriteFormats();
    const auto contains = [](const std::vector<std::string>& rNames, const std::string& rName) {
        return std::find(rNames.begin(), rNames.end(), rName) != rNames.end();
    };

    // The interchange formats of meshio++ v16.2 - v16.13 read and write, and the Marc and
    // Radioss decks too since v16.17
    for (const std::string name : {"elmer", "febio", "femap", "libmesh", "mfem", "patran", "z88",
                                   "marc", "radioss"}) {
        KRATOS_EXPECT_TRUE(contains(read_formats, name));
        KRATOS_EXPECT_TRUE(contains(write_formats, name));
    }
    // The solver results files were read only until meshio++ v17.3.0 wrote them (the Radioss
    // time history since v16.39.0); the cyclic Ansys expansion is the one that still is
    for (const std::string name : {"abaqus_fil", "ansys_rst", "lsdyna_binout", "lsdyna_d3plot",
                                   "marc_t19", "nastran_op2", "radioss_anim", "radioss_th", "xplt"}) {
        KRATOS_EXPECT_TRUE(contains(read_formats, name));
        KRATOS_EXPECT_TRUE(contains(write_formats, name));
    }
    KRATOS_EXPECT_TRUE(contains(read_formats, "ansys_rst_cyclic"));
    KRATOS_EXPECT_FALSE(contains(write_formats, "ansys_rst_cyclic"));

    // Name <-> enum of the new entries
    KRATOS_EXPECT_EQ(static_cast<int>(MeshioPlusPlusIO::FormatFromString("ansys_rst_cyclic")),
                     static_cast<int>(MeshioPlusPlusIO::Format::ANSYS_RST_CYCLIC));
    KRATOS_EXPECT_EQ(MeshioPlusPlusIO::FormatName(MeshioPlusPlusIO::Format::LSDYNA_D3PLOT), "lsdyna_d3plot");
    KRATOS_EXPECT_EQ(MeshioPlusPlusIO::FormatName(MeshioPlusPlusIO::Format::Z88), "z88");

    // Extensions and the fixed file names meshio++ matches before any extension
    const std::vector<std::pair<std::string, MeshioPlusPlusIO::Format>> paths = {
        {"model.fil", MeshioPlusPlusIO::Format::ABAQUS_FIL},
        {"model.cdb", MeshioPlusPlusIO::Format::ANSYSINP},
        {"model.pat", MeshioPlusPlusIO::Format::PATRAN},
        {"model.neu", MeshioPlusPlusIO::Format::FEMAP},
        {"model.xda", MeshioPlusPlusIO::Format::LIBMESH},
        {"model.xda.bz2", MeshioPlusPlusIO::Format::LIBMESH},
        {"model.t19", MeshioPlusPlusIO::Format::MARC_T19},
        {"model.feb", MeshioPlusPlusIO::Format::FEBIO},
        {"model.xplt", MeshioPlusPlusIO::Format::XPLT},
        {"model.rst", MeshioPlusPlusIO::Format::ANSYS_RST},
        {"model.op2", MeshioPlusPlusIO::Format::NASTRAN_OP2},
        {"model.rad", MeshioPlusPlusIO::Format::RADIOSS},
        {"model.plt", MeshioPlusPlusIO::Format::TECPLOT},
        {"model.bp", MeshioPlusPlusIO::Format::VTX},
        {"model.szplt", MeshioPlusPlusIO::Format::SZPLT},
        {"d3plot", MeshioPlusPlusIO::Format::LSDYNA_D3PLOT},
        {"binout", MeshioPlusPlusIO::Format::LSDYNA_BINOUT},
        {"runT01", MeshioPlusPlusIO::Format::RADIOSS_TH},
        {"runA001", MeshioPlusPlusIO::Format::RADIOSS_ANIM},
        {"z88i1.txt", MeshioPlusPlusIO::Format::Z88},
    };
    for (const auto& [r_path, format] : paths) {
        KRATOS_EXPECT_EQ(static_cast<int>(MeshioPlusPlusIO::ResolveFormat(r_path)), static_cast<int>(format));
    }

    // A format behind a missing optional dependency says which one
    if (!MeshioPlusPlusIO::IsFormatAvailable(MeshioPlusPlusIO::Format::SZPLT)) {
        KRATOS_EXPECT_EXCEPTION_IS_THROWN(MeshioPlusPlusIO::FormatFromString("szplt"), "TecIO");
    }
    if (!MeshioPlusPlusIO::IsFormatAvailable(MeshioPlusPlusIO::Format::VTX)) {
        KRATOS_EXPECT_EXCEPTION_IS_THROWN(MeshioPlusPlusIO::FormatFromString("vtx"), "ADIOS2");
    }
}

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusIOReadOnlyResultsFormatRefusesWrites, KratosMeshioPlusPlusFastSuite)
{
    Model model;
    auto& r_model_part = model.CreateModelPart("write");
    PopulateTetrahedraModelPart(r_model_part);
    // ansys_rst_cyclic is the one results format meshio++ still only reads, and has no extension
    // of its own: it is chosen by name
    MeshioPlusPlusIO io(TestFilePath(".rst"),
                        Parameters(R"({"time_series" : "single_file", "format" : "ansys_rst_cyclic"})"));
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(io.WriteModelPart(r_model_part), "read-only or unknown");
}

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusIOWriteReadFebio, KratosMeshioPlusPlusFastSuite)
{
    // FEBio has no boundary elements: the triangle condition is written as a <Surface> of
    // the tetrahedra's faces, and a surface reads back as a side set (cell, local facet) -
    // which a Kratos sub model part cannot hold, so it is kept as a region but creates no
    // condition. The volume mesh itself round-trips exactly.
    Model model;
    auto& r_write_model_part = model.CreateModelPart("write");
    auto& r_read_model_part = model.CreateModelPart("read");
    PopulateTetrahedraModelPart(r_write_model_part);

    const auto file_path = TestFilePath(".feb");
    {
        MeshioPlusPlusIO io_write(file_path, Parameters(R"({"time_series" : "single_file"})"));
        io_write.WriteModelPart(r_write_model_part);
    }
    {
        MeshioPlusPlusIO io_read(file_path);
        io_read.ReadModelPart(r_read_model_part);
    }
    RemoveIfExists(file_path);

    KRATOS_EXPECT_EQ(r_read_model_part.NumberOfNodes(), r_write_model_part.NumberOfNodes());
    KRATOS_EXPECT_EQ(r_read_model_part.NumberOfElements(), r_write_model_part.NumberOfElements());
    KRATOS_EXPECT_EQ(r_read_model_part.NumberOfConditions(), 0);
    auto it_read = r_read_model_part.ElementsBegin();
    for (const auto& r_element : r_write_model_part.Elements()) {
        for (std::size_t i = 0; i < r_element.GetGeometry().size(); ++i) {
            KRATOS_EXPECT_EQ(r_element.GetGeometry()[i].Id(), it_read->GetGeometry()[i].Id());
        }
        ++it_read;
    }
}

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusIOWriteReadFemap, KratosMeshioPlusPlusFastSuite)
{
    WriteReadRoundTrip(".neu");
}

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusIOWriteReadPatran, KratosMeshioPlusPlusFastSuite)
{
    WriteReadRoundTrip(".pat");
}

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusIOWriteReadLibmesh, KratosMeshioPlusPlusFastSuite)
{
    // ASCII, XDR, and ASCII compressed: the encoding comes from the name alone
    WriteReadRoundTrip(".xda");
    WriteReadRoundTrip(".xdr");
    WriteReadRoundTrip(".xda.gz");
#ifdef MESHIOPLUSPLUS_HAS_BZIP2
    WriteReadRoundTrip(".xda.bz2");
#endif
}

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusIOWriteReadMfem, KratosMeshioPlusPlusFastSuite)
{
    // ".mesh" is Medit by default; writing MFEM needs the format named, and reading it back
    // needs nothing - meshio++ recognises the "MFEM " header of an existing file.
    Model model;
    auto& r_write_model_part = model.CreateModelPart("write");
    auto& r_read_model_part = model.CreateModelPart("read");
    PopulateTetrahedraModelPart(r_write_model_part);

    const auto file_path = TestFilePath(".mesh");
    {
        MeshioPlusPlusIO io_write(file_path, Parameters(R"({"time_series" : "single_file", "format" : "mfem"})"));
        io_write.WriteModelPart(r_write_model_part);
    }
    KRATOS_EXPECT_EQ(static_cast<int>(MeshioPlusPlusIO::ResolveFormat(file_path)),
                     static_cast<int>(MeshioPlusPlusIO::Format::MFEM));
    {
        MeshioPlusPlusIO io_read(file_path);
        io_read.ReadModelPart(r_read_model_part);
    }
    RemoveIfExists(file_path);

    ExpectSameMesh(r_write_model_part, r_read_model_part);
}

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusIOMfemGridFunctions, KratosMeshioPlusPlusFastSuite)
{
    // Kratos results handed to MFEM as a grid function next to the mesh, and read back
    Model model;
    auto& r_write_model_part = model.CreateModelPart("write");
    auto& r_read_model_part = model.CreateModelPart("read");
    PopulateTetrahedraModelPart(r_write_model_part);
    for (auto& r_node : r_write_model_part.Nodes()) {
        r_node.SetValue(TEMPERATURE, 10.0 * r_node.Id());
    }

    const auto file_path = TestFilePath(".mesh");
    auto grid_function_path = file_path;
    grid_function_path.replace_extension(".TEMPERATURE.gf");
    {
        Parameters settings(R"({
            "time_series"                : "single_file",
            "format"                     : "mfem",
            "entity_type"                : "element",
            "nodal_data_value_variables" : ["TEMPERATURE"],
            "mfem_grid_functions_write"  : true
        })");
        MeshioPlusPlusIO io_write(file_path, settings);
        io_write.WriteModelPart(r_write_model_part);
    }
    KRATOS_EXPECT_TRUE(std::filesystem::exists(grid_function_path));
    {
        Parameters settings(R"({"read_field_data" : true, "mfem_grid_functions" : []})");
        Parameters grid_function(R"({"name" : "TEMPERATURE"})");
        grid_function.AddString("path", grid_function_path.string());
        settings["mfem_grid_functions"].Append(grid_function);
        MeshioPlusPlusIO io_read(file_path, settings);
        io_read.ReadModelPart(r_read_model_part);
    }
    RemoveIfExists(file_path);
    RemoveIfExists(grid_function_path);

    KRATOS_EXPECT_EQ(r_read_model_part.NumberOfNodes(), r_write_model_part.NumberOfNodes());
    for (const auto& r_node : r_read_model_part.Nodes()) {
        KRATOS_EXPECT_NEAR(r_node.GetValue(TEMPERATURE), 10.0 * r_node.Id(), 1e-12);
    }

    KRATOS_EXPECT_EXCEPTION_IS_THROWN(
        MeshioPlusPlusIO(file_path, Parameters(R"({"mfem_grid_functions" : [{"name" : "T"}]})")),
        "must be {\"name\" : <string>, \"path\" : <string>}");
}

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusIOWriteReadZ88, KratosMeshioPlusPlusFastSuite)
{
    // Z88 goes by its fixed file names. A 3-D deck holds no triangles, so the model part is
    // tetrahedra only.
    Model model;
    auto& r_write_model_part = model.CreateModelPart("write");
    auto& r_read_model_part = model.CreateModelPart("read");
    PopulateTetrahedraModelPart(r_write_model_part);

    const auto directory = std::filesystem::temp_directory_path() / "MeshioPlusPlusIOWriteReadZ88";
    std::filesystem::remove_all(directory);
    std::filesystem::create_directories(directory);
    const auto file_path = directory / "z88i1.txt";
    {
        Parameters settings(R"({"time_series" : "single_file", "entity_type" : "element", "z88_stubs" : true})");
        MeshioPlusPlusIO io_write(file_path, settings);
        io_write.WriteModelPart(r_write_model_part);
    }
    KRATOS_EXPECT_TRUE(std::filesystem::exists(directory / "z88i5.txt"));
    {
        MeshioPlusPlusIO io_read(file_path, Parameters(R"({"z88_results" : false})"));
        io_read.ReadModelPart(r_read_model_part);
    }
    std::filesystem::remove_all(directory);

    KRATOS_EXPECT_EQ(r_read_model_part.NumberOfNodes(), r_write_model_part.NumberOfNodes());
    KRATOS_EXPECT_EQ(r_read_model_part.NumberOfElements(), r_write_model_part.NumberOfElements());
}

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusIOWriteReadElmerDirectory, KratosMeshioPlusPlusFastSuite)
{
    // An Elmer mesh is a directory with no extension: writing names the format, reading finds
    // it from the directory's content.
    Model model;
    auto& r_write_model_part = model.CreateModelPart("write");
    auto& r_read_model_part = model.CreateModelPart("read");
    PopulateTetrahedraModelPart(r_write_model_part);

    const auto directory = std::filesystem::temp_directory_path() / "MeshioPlusPlusIOWriteReadElmerDirectory";
    std::filesystem::remove_all(directory);
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(
        MeshioPlusPlusIO(directory, Parameters(R"({"time_series" : "single_file"})")).WriteModelPart(r_write_model_part),
        "Set the \"format\" setting explicitly");
    {
        MeshioPlusPlusIO io_write(directory, Parameters(R"({"time_series" : "single_file", "format" : "elmer"})"));
        io_write.WriteModelPart(r_write_model_part);
    }
    KRATOS_EXPECT_TRUE(std::filesystem::exists(directory / "mesh.header"));
    KRATOS_EXPECT_EQ(MeshioPlusPlusIO::SniffFormat(directory.string()), "elmer");
    KRATOS_EXPECT_EQ(static_cast<int>(MeshioPlusPlusIO::ResolveFormat(directory)),
                     static_cast<int>(MeshioPlusPlusIO::Format::ELMER));
    {
        MeshioPlusPlusIO io_read(directory);
        io_read.ReadModelPart(r_read_model_part);
    }
    std::filesystem::remove_all(directory);

    KRATOS_EXPECT_EQ(r_read_model_part.NumberOfNodes(), r_write_model_part.NumberOfNodes());
    KRATOS_EXPECT_EQ(r_read_model_part.NumberOfElements(), r_write_model_part.NumberOfElements());
    KRATOS_EXPECT_EQ(r_read_model_part.NumberOfConditions(), r_write_model_part.NumberOfConditions());
}

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusIOWriteReadRadioss, KratosMeshioPlusPlusFastSuite)
{
    // The OpenRadioss starter deck; the triangle condition is a /SH3N shell, read back as a
    // lower-dimensional cell, so the round trip is exact
    WriteReadRoundTrip(".rad");
}

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusIOWriteReadMarc, KratosMeshioPlusPlusFastSuite)
{
    // ".dat" is Tecplot's for a write; a Marc deck is written by naming the format, and read
    // back by content
    Model model;
    auto& r_write_model_part = model.CreateModelPart("write");
    auto& r_read_model_part = model.CreateModelPart("read");
    PopulateTetrahedraModelPart(r_write_model_part);

    const auto file_path = TestFilePath(".dat");
    {
        MeshioPlusPlusIO io_write(file_path, Parameters(R"({"time_series" : "single_file", "format" : "marc"})"));
        io_write.WriteModelPart(r_write_model_part);
    }
    KRATOS_EXPECT_EQ(static_cast<int>(MeshioPlusPlusIO::ResolveFormat(file_path)),
                     static_cast<int>(MeshioPlusPlusIO::Format::MARC));
    {
        MeshioPlusPlusIO io_read(file_path);
        io_read.ReadModelPart(r_read_model_part);
    }
    RemoveIfExists(file_path);

    KRATOS_EXPECT_EQ(r_read_model_part.NumberOfNodes(), r_write_model_part.NumberOfNodes());
    KRATOS_EXPECT_EQ(r_read_model_part.NumberOfElements(), r_write_model_part.NumberOfElements());
}

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusIORadiossStubs, KratosMeshioPlusPlusFastSuite)
{
    Model model;
    auto& r_model_part = model.CreateModelPart("write");
    PopulateTetrahedraModelPart(r_model_part);

    const auto file_path = TestFilePath(".rad");
    {
        Parameters settings(R"({"time_series" : "single_file", "entity_type" : "element", "radioss_stubs" : true})");
        MeshioPlusPlusIO io_write(file_path, settings);
        io_write.WriteModelPart(r_model_part);
    }
    const std::string content = ReadFileContent(file_path);
    RemoveIfExists(file_path);
    KRATOS_EXPECT_NE(content.find("/MAT/LAW1"), std::string::npos);
    KRATOS_EXPECT_NE(content.find("/PROP/"), std::string::npos);
}

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusIOWriteResolvesAmongWriters, KratosMeshioPlusPlusFastSuite)
{
    // A write never takes its format from what the path already holds: an existing MFEM .mesh
    // reads as MFEM, but writing to it with an automatic format writes Medit
    Model model;
    auto& r_model_part = model.CreateModelPart("write");
    PopulateTetrahedraModelPart(r_model_part);

    const auto file_path = TestFilePath(".mesh");
    {
        MeshioPlusPlusIO io_write(file_path, Parameters(R"({"time_series" : "single_file", "format" : "mfem"})"));
        io_write.WriteModelPart(r_model_part);
    }
    KRATOS_EXPECT_EQ(static_cast<int>(MeshioPlusPlusIO::ResolveFormat(file_path)),
                     static_cast<int>(MeshioPlusPlusIO::Format::MFEM));
    {
        MeshioPlusPlusIO io_write(file_path, Parameters(R"({"time_series" : "single_file"})"));
        io_write.WriteModelPart(r_model_part);
    }
    const std::string content = ReadFileContent(file_path);
    RemoveIfExists(file_path);
    KRATOS_EXPECT_EQ(content.find("MFEM"), std::string::npos);
    KRATOS_EXPECT_NE(content.find("MeshVersionFormatted"), std::string::npos);
}

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusIORawAppendedVtu, KratosMeshioPlusPlusFastSuite)
{
    Model model;
    auto& r_write_model_part = model.CreateModelPart("write");
    auto& r_read_model_part = model.CreateModelPart("read");
    PopulateTetrahedraModelPart(r_write_model_part);

    const auto file_path = TestFilePath(".vtu");
    {
        MeshioPlusPlusIO io_write(file_path, Parameters(R"({"time_series" : "single_file", "file_format" : "raw_appended"})"));
        io_write.WriteModelPart(r_write_model_part);
    }
    KRATOS_EXPECT_NE(ReadFileContent(file_path).find("<AppendedData encoding=\"raw\""), std::string::npos);
    {
        MeshioPlusPlusIO io_read(file_path);
        io_read.ReadModelPart(r_read_model_part);
    }
    RemoveIfExists(file_path);
    ExpectSameMesh(r_write_model_part, r_read_model_part);

    // Only .vtu has it; asking elsewhere is an error, not a silent fallback
    const auto vtk_path = TestFilePath(".vtk");
    MeshioPlusPlusIO io_vtk(vtk_path, Parameters(R"({"time_series" : "single_file", "file_format" : "raw_appended"})"));
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(io_vtk.WriteModelPart(r_write_model_part), "raw_appended");
    RemoveIfExists(vtk_path);
}

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusIOEnsightFortranBinary, KratosMeshioPlusPlusFastSuite)
{
    Model model;
    auto& r_write_model_part = model.CreateModelPart("write");
    auto& r_read_model_part = model.CreateModelPart("read");
    PopulateTetrahedraModelPart(r_write_model_part);

    const auto file_path = TestFilePath(".case");
    auto geo_path = file_path;
    geo_path.replace_extension(".geo");
    {
        MeshioPlusPlusIO io_write(file_path, Parameters(R"({"time_series" : "single_file", "ensight_fortran" : true})"));
        io_write.WriteModelPart(r_write_model_part);
    }
    // A Fortran record opens with its 4-byte length, where C binary starts with "C Binary"
    const std::string geometry = ReadFileContent(geo_path);
    KRATOS_EXPECT_TRUE(geometry.size() > 4);
    KRATOS_EXPECT_NE(geometry.substr(0, 8), "C Binary");
    {
        MeshioPlusPlusIO io_read(file_path);
        io_read.ReadModelPart(r_read_model_part);
    }
    RemoveIfExists(file_path);
    RemoveIfExists(geo_path);

    ExpectSameMesh(r_write_model_part, r_read_model_part);
}

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusIOFemapTimeSeries, KratosMeshioPlusPlusFastSuite)
{
    Model model;
    auto& r_model_part = model.CreateModelPart("write");
    r_model_part.AddNodalSolutionStepVariable(TEMPERATURE);
    PopulateTetrahedraModelPart(r_model_part);
    auto& r_process_info = r_model_part.GetProcessInfo();

    const auto file_path = TestFilePath(".neu");
    RemoveIfExists(file_path);
    Parameters settings(R"({
        "output_control_type"                : "time",
        "nodal_solution_step_data_variables" : ["TEMPERATURE"]
    })");
    {
        MeshioPlusPlusIO io_write(file_path, settings.Clone());
        for (int step = 1; step <= 3; ++step) {
            r_process_info[TIME] = 0.5 * step;
            for (auto& r_node : r_model_part.Nodes()) {
                r_node.FastGetSolutionStepValue(TEMPERATURE) = step * r_node.Id();
            }
            io_write.WriteModelPart(r_model_part);
        }
        io_write.CloseOutput();
    }

    // One neutral file, not a file series
    KRATOS_EXPECT_TRUE(std::filesystem::exists(file_path));
    const auto time_values = MeshioPlusPlusIO(file_path).GetTimeValues();
    KRATOS_EXPECT_EQ(time_values.size(), 3);
    for (std::size_t i = 0; i < time_values.size(); ++i) {
        KRATOS_EXPECT_NEAR(time_values[i], 0.5 * (i + 1), 1e-12);
    }

    Model read_model;
    auto& r_read_model_part = read_model.CreateModelPart("read");
    MeshioPlusPlusIO io_step(file_path, Parameters(R"({"time_step" : -1})"));
    io_step.ReadModelPart(r_read_model_part);
    KRATOS_EXPECT_EQ(r_read_model_part.NumberOfNodes(), r_model_part.NumberOfNodes());

    RemoveIfExists(file_path);
}

/***********************************************************************************/
/***********************************************************************************/

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusIOWriteStepFaces, KratosMeshioPlusPlusFastSuite)
{
    // "step_faces" (meshio++ v17.9.0): "planar" merges the cube's coplanar facets into its six
    // faces, "facet" writes one face per triangle, the only behaviour before v17.9.0
    Model model;
    auto& r_model_part = model.CreateModelPart("cube");
    auto p_properties = r_model_part.CreateNewProperties(1);
    r_model_part.CreateNewNode(1, 0.0, 0.0, 0.0);
    r_model_part.CreateNewNode(2, 1.0, 0.0, 0.0);
    r_model_part.CreateNewNode(3, 1.0, 1.0, 0.0);
    r_model_part.CreateNewNode(4, 0.0, 1.0, 0.0);
    r_model_part.CreateNewNode(5, 0.0, 0.0, 1.0);
    r_model_part.CreateNewNode(6, 1.0, 0.0, 1.0);
    r_model_part.CreateNewNode(7, 1.0, 1.0, 1.0);
    r_model_part.CreateNewNode(8, 0.0, 1.0, 1.0);
    const std::vector<std::vector<std::size_t>> connectivities = {
        {1, 3, 2}, {1, 4, 3}, {5, 6, 7}, {5, 7, 8}, {1, 2, 6}, {1, 6, 5},
        {3, 4, 8}, {3, 8, 7}, {2, 3, 7}, {2, 7, 6}, {1, 5, 8}, {1, 8, 4}};
    for (std::size_t i = 0; i < connectivities.size(); ++i) {
        r_model_part.CreateNewElement("Element2D3N", i + 1, connectivities[i], p_properties);
    }

    const auto count_faces = [](const std::filesystem::path& rPath) {
        std::ifstream file(rPath);
        std::stringstream buffer;
        buffer << file.rdbuf();
        const std::string content = buffer.str();
        std::size_t count = 0;
        for (std::size_t position = content.find("ADVANCED_FACE("); position != std::string::npos;
             position = content.find("ADVANCED_FACE(", position + 1)) {
            ++count;
        }
        return count;
    };

    const auto file_path = TestFilePath(".step");
    for (const auto& [faces, expected] : std::vector<std::pair<std::string, std::size_t>>{{"planar", 6}, {"facet", 12}}) {
        Parameters settings(R"({"time_series" : "single_file"})");
        settings.AddString("step_faces", faces);
        MeshioPlusPlusIO(file_path, settings).WriteModelPart(r_model_part);
        KRATOS_EXPECT_EQ(count_faces(file_path), expected);
        RemoveIfExists(file_path);
    }

    Parameters bad(R"({"time_series" : "single_file", "step_faces" : "curved"})");
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(MeshioPlusPlusIO(file_path, bad).WriteModelPart(r_model_part), "step_faces");
    RemoveIfExists(file_path);
}

/***********************************************************************************/
/***********************************************************************************/

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusIOFormatsAbi37, KratosMeshioPlusPlusFastSuite)
{
    // medit_sol, the Medit solution file (.sol/.solb) meshio++ v17.23.0 added both ways
    const auto read_formats = MeshioPlusPlusIO::GetSupportedReadFormats();
    const auto write_formats = MeshioPlusPlusIO::GetSupportedWriteFormats();
    KRATOS_EXPECT_TRUE(std::find(read_formats.begin(), read_formats.end(), "medit_sol") != read_formats.end());
    KRATOS_EXPECT_TRUE(std::find(write_formats.begin(), write_formats.end(), "medit_sol") != write_formats.end());
    KRATOS_EXPECT_EQ(static_cast<int>(MeshioPlusPlusIO::FormatFromString("medit_sol")),
                     static_cast<int>(MeshioPlusPlusIO::Format::MEDIT_SOL));
    KRATOS_EXPECT_EQ(MeshioPlusPlusIO::FormatName(MeshioPlusPlusIO::Format::MEDIT_SOL), "medit_sol");
    KRATOS_EXPECT_TRUE(MeshioPlusPlusIO::IsFormatAvailable(MeshioPlusPlusIO::Format::MEDIT_SOL));
}

/***********************************************************************************/
/***********************************************************************************/

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusIOReadsMdpaEndWithName, KratosMeshioPlusPlusFastSuite)
{
    // Kratos decks may close a block with its entity name ("End Elements // Element2D3N"),
    // which the mdpa reader accepts since meshio++ v17.9.0
    const auto file_path = TestFilePath(".mdpa");
    {
        std::ofstream deck(file_path);
        deck << "Begin Properties 0\n"
             << "End Properties\n\n"
             << "Begin Nodes\n"
             << "    1   0.0   0.0   0.0\n"
             << "    2   1.0   0.0   0.0\n"
             << "    3   0.0   1.0   0.0\n"
             << "End Nodes\n\n"
             << "Begin Elements Element2D3N\n"
             << "    1   0   1   2   3\n"
             << "End Elements // Element2D3N\n";
    }

    Model model;
    auto& r_model_part = model.CreateModelPart("read_back");
    MeshioPlusPlusIO(file_path).ReadModelPart(r_model_part);
    RemoveIfExists(file_path);
    KRATOS_EXPECT_EQ(r_model_part.NumberOfNodes(), 3);
    KRATOS_EXPECT_EQ(r_model_part.NumberOfElements(), 1);
}

/***********************************************************************************/
/***********************************************************************************/

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusIOResultsWriteOptions, KratosMeshioPlusPlusFastSuite)
{
    // The per-format write options of meshio++ v17.4.0-v17.5.0 reach the files
    Model model;
    auto& r_model_part = model.CreateModelPart("write");
    PopulateTetrahedraModelPart(r_model_part);

    // xplt: a compressed plot file is written (and read back) like an uncompressed one
    const auto xplt_path = TestFilePath(".xplt");
    MeshioPlusPlusIO(xplt_path, Parameters(R"({"time_series" : "single_file", "xplt_compress" : true})"))
        .WriteModelPart(r_model_part);
    KRATOS_EXPECT_TRUE(std::filesystem::exists(xplt_path));
    auto& r_xplt = model.CreateModelPart("xplt");
    MeshioPlusPlusIO(xplt_path).ReadModelPart(r_xplt);
    KRATOS_EXPECT_EQ(r_xplt.NumberOfNodes(), r_model_part.NumberOfNodes());
    RemoveIfExists(xplt_path);

    // binout: 4-byte words
    const auto binout_path = TestFilePath(".binout");
    MeshioPlusPlusIO(binout_path, Parameters(R"({"time_series" : "single_file", "format" : "lsdyna_binout", "binout_word_size" : 4})"))
        .WriteModelPart(r_model_part);
    KRATOS_EXPECT_TRUE(std::filesystem::exists(binout_path));
    RemoveIfExists(binout_path);
}

/***********************************************************************************/
/***********************************************************************************/

KRATOS_TEST_CASE_IN_SUITE(MeshioPlusPlusIOMdpaWriteKeepsEntityNamesAndKinds, KratosMeshioPlusPlusFastSuite)
{
    // A model part written to .mdpa keeps its own entity names and which ones are conditions:
    // the triangle condition used to come out as "Begin Elements Element3D3N"
    Model model;
    auto& r_model_part = model.CreateModelPart("write");
    PopulateTetrahedraModelPart(r_model_part);
    const auto file_path = TestFilePath(".mdpa");
    MeshioPlusPlusIO(file_path, Parameters(R"({"time_series" : "single_file"})")).WriteModelPart(r_model_part);
    std::ifstream file(file_path);
    std::stringstream buffer;
    buffer << file.rdbuf();
    const std::string written = buffer.str();
    KRATOS_EXPECT_TRUE(written.find("Begin Elements Element3D4N") != std::string::npos);
    KRATOS_EXPECT_TRUE(written.find("Begin Conditions SurfaceCondition3D3N") != std::string::npos);
    KRATOS_EXPECT_TRUE(written.find("Element3D3N") == std::string::npos);

    auto& r_read = model.CreateModelPart("read");
    MeshioPlusPlusIO(file_path).ReadModelPart(r_read);
    RemoveIfExists(file_path);
    KRATOS_EXPECT_EQ(r_read.NumberOfElements(), 2);
    KRATOS_EXPECT_EQ(r_read.NumberOfConditions(), 1);
}

} // namespace Kratos::Testing
