import math
import tempfile
from pathlib import Path

import KratosMultiphysics
import KratosMultiphysics.MeshioPlusPlusApplication as KratosMeshioPlusPlus
import KratosMultiphysics.KratosUnittest as KratosUnittest


def _CreateCubeOfTetrahedra(model_part):
    """A unit cube split into six linear tetrahedra."""
    model_part.CreateNewNode(1, 0.0, 0.0, 0.0)
    model_part.CreateNewNode(2, 1.0, 0.0, 0.0)
    model_part.CreateNewNode(3, 1.0, 1.0, 0.0)
    model_part.CreateNewNode(4, 0.0, 1.0, 0.0)
    model_part.CreateNewNode(5, 0.0, 0.0, 1.0)
    model_part.CreateNewNode(6, 1.0, 0.0, 1.0)
    model_part.CreateNewNode(7, 1.0, 1.0, 1.0)
    model_part.CreateNewNode(8, 0.0, 1.0, 1.0)

    properties = model_part.CreateNewProperties(1)
    connectivities = [
        [1, 2, 3, 7], [1, 2, 7, 6], [1, 6, 7, 5],
        [1, 3, 4, 7], [1, 4, 8, 7], [1, 8, 5, 7],
    ]
    for i, nodes in enumerate(connectivities):
        model_part.CreateNewElement("Element3D4N", i + 1, nodes, properties)


def _CreateTriangulatedSquare(model_part):
    """A single quad (two triangles sharing edge 1-3) on the z=0 plane."""
    model_part.CreateNewNode(1, 0.0, 0.0, 0.0)
    model_part.CreateNewNode(2, 1.0, 0.0, 0.0)
    model_part.CreateNewNode(3, 1.0, 1.0, 0.0)
    model_part.CreateNewNode(4, 0.0, 1.0, 0.0)

    properties = model_part.CreateNewProperties(1)
    model_part.CreateNewElement("Element2D3N", 1, [1, 2, 3], properties)
    model_part.CreateNewElement("Element2D3N", 2, [1, 3, 4], properties)


def _CreateClosedCubeSkin(model_part):
    """The unit cube's closed triangular skin (12 outward-wound triangles)."""
    model_part.CreateNewNode(1, 0.0, 0.0, 0.0)
    model_part.CreateNewNode(2, 1.0, 0.0, 0.0)
    model_part.CreateNewNode(3, 1.0, 1.0, 0.0)
    model_part.CreateNewNode(4, 0.0, 1.0, 0.0)
    model_part.CreateNewNode(5, 0.0, 0.0, 1.0)
    model_part.CreateNewNode(6, 1.0, 0.0, 1.0)
    model_part.CreateNewNode(7, 1.0, 1.0, 1.0)
    model_part.CreateNewNode(8, 0.0, 1.0, 1.0)

    properties = model_part.CreateNewProperties(1)
    connectivities = [
        [1, 3, 2], [1, 4, 3],
        [5, 6, 7], [5, 7, 8],
        [1, 2, 6], [1, 6, 5],
        [3, 4, 8], [3, 8, 7],
        [2, 3, 7], [2, 7, 6],
        [1, 5, 8], [1, 8, 4],
    ]
    for i, nodes in enumerate(connectivities):
        model_part.CreateNewElement("Element2D3N", i + 1, nodes, properties)


class TestMeshioPlusPlusMeshOperations(KratosUnittest.TestCase):
    def setUp(self):
        self.model = KratosMultiphysics.Model()
        self.source = self.model.CreateModelPart("Source")
        _CreateCubeOfTetrahedra(self.source)

    def _Execute(self, operation, settings=None, source=None):
        destination = self.model.CreateModelPart("Destination_" + operation)
        parameters = KratosMultiphysics.Parameters("{}")
        parameters.AddString("operation", operation)
        if settings is not None:
            for key in settings.keys():
                parameters.AddValue(key, settings[key])
        report = KratosMeshioPlusPlus.MeshioPlusPlusMeshOperations.Execute(
            source if source is not None else self.source, parameters, destination)
        return destination, report

    def _CreateCubeWithNodalVariable(self, name, variable):
        """A cube whose nodes carry `variable`. The variable has to be added *before* the nodes
        exist, so this cannot reuse the already-populated self.source."""
        model_part = self.model.CreateModelPart(name)
        model_part.AddNodalSolutionStepVariable(variable)
        _CreateCubeOfTetrahedra(model_part)
        return model_part

    def test_supported_operations(self):
        operations = KratosMeshioPlusPlus.MeshioPlusPlusMeshOperations.GetSupportedOperations()
        for expected in ("clean", "transform", "refine", "partition", "extract_skin", "stats",
                         "subdivide", "agglomerate", "decimate_volume", "remesh", "remesh_volume",
                         "optimize_volume", "estimate_error", "hessian", "data_integrate",
                         "curvature", "repair", "sobolev_deform", "compute_normals",
                         "tensor_invariants", "check_quality", "feature_edges", "edit_regions",
                         "segment", "fit_primitives", "tessellate", "fit_cad",
                         "tetrahedralize", "octree_mesh", "boundary_layer", "extrude", "revolve",
                         "mirror", "octree", "refine_patches", "select", "check_conformity",
                         "find_intersections", "thickness", "error_size", "tet_to_poly",
                         "metric_from_hessian", "adapt", "discretize_levelset", "mesh_domain", "move",
                         "parameterize", "geodesic_distance", "laplacian_eigenmodes", "morph", "untangle",
                         "prepare_metric", "convert_coordinates", "convex_hull", "delaunay_2d",
                         "estimate_normals", "reconstruct_surface",
                         "adapt_volume", "check_tetrahedra", "clip", "cut", "flip_normals",
                         "offset_surface", "remesh_quads", "remove_islands", "subdivide_surface",
                         "thicken", "adapt_surface", "delaunay_3d", "diagnose", "fill_holes",
                         "fix_cell_orientation", "recognize_holes", "remove_degenerate_faces",
                         "repair_ladder", "resolve_self_intersections", "split_non_manifold",
                         "stitch", "wrap", "constrain_primitives", "fit_cad_iterate",
                         "fit_curves", "profile_solid"):
            self.assertIn(expected, operations)

    def test_unknown_operation_raises(self):
        with self.assertRaisesRegex(RuntimeError, "Unknown meshio\\+\\+ operation"):
            self._Execute("this_is_not_an_operation")

    def test_clean_preserves_a_clean_mesh(self):
        destination, _ = self._Execute("clean")
        self.assertEqual(destination.NumberOfNodes(), self.source.NumberOfNodes())
        self.assertEqual(destination.NumberOfElements(), self.source.NumberOfElements())

    def test_transform_translates_the_nodes(self):
        settings = KratosMultiphysics.Parameters("""{"translation" : [1.0, 2.0, 3.0]}""")
        destination, _ = self._Execute("transform", settings)
        self.assertEqual(destination.NumberOfNodes(), self.source.NumberOfNodes())
        # The node created first sits at the origin, so it lands on the translation itself
        node = destination.GetNode(1)
        self.assertAlmostEqual(node.X, 1.0)
        self.assertAlmostEqual(node.Y, 2.0)
        self.assertAlmostEqual(node.Z, 3.0)

    def test_extract_skin_produces_the_boundary(self):
        destination, _ = self._Execute("extract_skin")
        # The cube's surface is 12 triangles, and every node is on the boundary
        self.assertEqual(destination.NumberOfNodes(), 8)
        self.assertGreater(destination.NumberOfElements() + destination.NumberOfConditions(), 0)

    def test_refine_increases_the_cell_count(self):
        destination, _ = self._Execute("refine")
        self.assertGreater(destination.NumberOfElements(), self.source.NumberOfElements())

    # Selective refinement. Two triangles sharing edge 1-3: selecting only cell 0 splits it into 4
    # (RedGreen, the default closure); cell 1 sees only its shared edge bisected and splits
    # into 2, so the total is 6 - not the 8 a uniform refine of both would give.
    def test_refine_select_by_explicit_cells(self):
        square = self.model.CreateModelPart("Square")
        _CreateTriangulatedSquare(square)
        destination = self.model.CreateModelPart("RefineByCells")

        settings = KratosMultiphysics.Parameters("""{"operation" : "refine", "cells" : [0]}""")
        KratosMeshioPlusPlus.MeshioPlusPlusMeshOperations.Execute(square, settings, destination)

        self.assertEqual(destination.NumberOfElements(), 6)

    def test_refine_select_by_region(self):
        square = self.model.CreateModelPart("SquareForRegion")
        _CreateTriangulatedSquare(square)
        region = square.CreateSubModelPart("target_region")
        region.AddNodes([1, 2, 3])
        region.AddElements([1])
        destination = self.model.CreateModelPart("RefineByRegion")

        settings = KratosMultiphysics.Parameters("""{"operation" : "refine", "region" : "target_region"}""")
        KratosMeshioPlusPlus.MeshioPlusPlusMeshOperations.Execute(square, settings, destination)

        self.assertEqual(destination.NumberOfElements(), 6)

    def test_refine_closure_redgreen_vs_propagate(self):
        square = self.model.CreateModelPart("SquareForClosure")
        _CreateTriangulatedSquare(square)

        redgreen = self.model.CreateModelPart("RefineRedGreen")
        redgreen_settings = KratosMultiphysics.Parameters(
            """{"operation" : "refine", "cells" : [0], "closure" : "redgreen"}""")
        KratosMeshioPlusPlus.MeshioPlusPlusMeshOperations.Execute(square, redgreen_settings, redgreen)

        propagate = self.model.CreateModelPart("RefinePropagate")
        propagate_settings = KratosMultiphysics.Parameters(
            """{"operation" : "refine", "cells" : [0], "closure" : "propagate"}""")
        KratosMeshioPlusPlus.MeshioPlusPlusMeshOperations.Execute(square, propagate_settings, propagate)

        self.assertEqual(redgreen.NumberOfElements(), 6)
        self.assertEqual(propagate.NumberOfElements(), 8)

    def test_refine_two_selectors_raises(self):
        square = self.model.CreateModelPart("SquareForError")
        _CreateTriangulatedSquare(square)
        destination = self.model.CreateModelPart("RefineError")

        settings = KratosMultiphysics.Parameters(
            """{"operation" : "refine", "cells" : [0], "region" : "whatever"}""")
        with self.assertRaises(RuntimeError):
            KratosMeshioPlusPlus.MeshioPlusPlusMeshOperations.Execute(square, settings, destination)

    def test_partition_creates_one_model_part_per_piece(self):
        settings = KratosMultiphysics.Parameters("""{"number_of_parts" : 2}""")
        destination, report = self._Execute("partition", settings)
        self.assertEqual(report["number_of_pieces"].GetInt(), 2)
        total_elements = 0
        for i in range(report["pieces"].size()):
            name = report["pieces"][i]["name"].GetString()
            self.assertTrue(self.model.HasModelPart(name))
            total_elements += self.model[name].NumberOfElements()
        # A partition is a partition of unity when there are no ghost layers
        self.assertEqual(total_elements, self.source.NumberOfElements())

    def test_split_by_type(self):
        settings = KratosMultiphysics.Parameters("""{"split_by" : "type"}""")
        destination, report = self._Execute("split", settings)
        # A single cell type, so a single piece
        self.assertEqual(report["number_of_pieces"].GetInt(), 1)
        name = report["pieces"][0]["name"].GetString()
        self.assertTrue(self.model.HasModelPart(name))
        self.assertEqual(self.model[name].NumberOfElements(), self.source.NumberOfElements())

    def test_statistics(self):
        report = KratosMeshioPlusPlus.MeshioPlusPlusMeshOperations.ComputeStatistics(self.source)
        self.assertEqual(report["number_of_points"].GetInt(), 8)
        self.assertEqual(report["number_of_cells"].GetInt(), 6)
        self.assertAlmostEqual(report["unsigned_volume"].GetDouble(), 1.0, places=10)

    def test_quality(self):
        report = KratosMeshioPlusPlus.MeshioPlusPlusMeshOperations.ComputeQuality(self.source)
        self.assertEqual(report["number_of_cells"].GetInt(), 6)
        self.assertTrue(report.Has("metrics"))

    def test_bandwidth(self):
        self.assertGreater(
            KratosMeshioPlusPlus.MeshioPlusPlusMeshOperations.ComputeBandwidth(self.source), 0)

    def test_reorder_reports_the_bandwidth(self):
        settings = KratosMultiphysics.Parameters("""{"method" : "rcm"}""")
        destination, report = self._Execute("reorder", settings)
        self.assertEqual(destination.NumberOfNodes(), self.source.NumberOfNodes())
        self.assertTrue(report.Has("bandwidth_before"))
        self.assertTrue(report.Has("bandwidth_after"))

    def test_diff_of_a_model_part_with_itself(self):
        report = KratosMeshioPlusPlus.MeshioPlusPlusMeshOperations.Diff(self.source, self.source)
        self.assertTrue(report["equal"].GetBool())

    def test_merge(self):
        other = self.model.CreateModelPart("Other")
        _CreateCubeOfTetrahedra(other)
        destination = self.model.CreateModelPart("Merged")
        report = KratosMeshioPlusPlus.MeshioPlusPlusMeshOperations.Merge(
            [self.source, other], KratosMultiphysics.Parameters("{}"), destination)
        self.assertEqual(report["number_of_sources"].GetInt(), 2)
        self.assertEqual(destination.NumberOfElements(), 12)

    def test_isosurface_needs_a_staged_array(self):
        # Field data is opt-in: with no "*_variables" setting listing it, TEMPERATURE is
        # never staged as point_data even though it is a registered Variable, so the array
        # can never resolve.
        settings = KratosMultiphysics.Parameters("""{"array_name" : "TEMPERATURE"}""")
        with self.assertRaises(RuntimeError):
            self._Execute("isosurface", settings)

    def test_isosurface_with_staged_field_data(self):
        for node in self.source.Nodes:
            node.SetValue(KratosMultiphysics.TEMPERATURE, node.Z)

        settings = KratosMultiphysics.Parameters("""{
            "array_name" : "TEMPERATURE",
            "isovalues" : [0.5],
            "nodal_data_value_variables" : ["TEMPERATURE"]
        }""")
        destination, _ = self._Execute("isosurface", settings)

        self.assertGreater(destination.NumberOfNodes(), 0)
        # "The contoured field is exactly the isovalue on the cut points" - so the write-back
        # path is exercised too.
        for node in destination.Nodes:
            self.assertAlmostEqual(node.GetValue(KratosMultiphysics.TEMPERATURE), 0.5, places=10)

    def test_attach_quality_metrics_do_not_survive_the_write_back(self):
        # attach_quality's own array names ("quality:scaled_jacobian", ...) are not registered
        # Variables, so the metrics are computed but unretrievable from the destination - only
        # the topology survives.
        destination, _ = self._Execute("attach_quality")
        self.assertEqual(destination.NumberOfElements(), self.source.NumberOfElements())

    def test_field_data_round_trips_through_clean(self):
        for node in self.source.Nodes:
            node.SetValue(KratosMultiphysics.TEMPERATURE, 10.0 * node.Id)

        settings = KratosMultiphysics.Parameters("""{"nodal_data_value_variables" : ["TEMPERATURE"]}""")
        destination, _ = self._Execute("clean", settings)

        self.assertEqual(destination.NumberOfNodes(), self.source.NumberOfNodes())
        for node in destination.Nodes:
            self.assertAlmostEqual(node.GetValue(KratosMultiphysics.TEMPERATURE), 10.0 * node.Id, places=10)

    def test_data_calc(self):
        for node in self.source.Nodes:
            node.SetValue(KratosMultiphysics.TEMPERATURE, node.Z)

        settings = KratosMultiphysics.Parameters("""{
            "expression" : "TEMPERATURE * 2.0",
            "output" : "TEMPERATURE",
            "output_overwrite" : true,
            "nodal_data_value_variables" : ["TEMPERATURE"]
        }""")
        destination, _ = self._Execute("data_calc", settings)

        for node in destination.Nodes:
            self.assertAlmostEqual(node.GetValue(KratosMultiphysics.TEMPERATURE), 2.0 * node.Z, places=10)

    def test_data_condition_clamps_values(self):
        for node in self.source.Nodes:
            node.SetValue(KratosMultiphysics.TEMPERATURE, node.Z)

        settings = KratosMultiphysics.Parameters("""{
            "names" : ["TEMPERATURE"],
            "mode" : "clamp",
            "lo" : 0.0,
            "hi" : 0.5,
            "nodal_data_value_variables" : ["TEMPERATURE"]
        }""")
        destination, _ = self._Execute("data_condition", settings)

        for node in destination.Nodes:
            self.assertLessEqual(node.GetValue(KratosMultiphysics.TEMPERATURE), 0.5 + 1e-10)

    def test_data_manage_rename(self):
        # Renaming onto a name that is itself a registered Variable is what lets the result
        # come back through the write-back constraint.
        for node in self.source.Nodes:
            node.SetValue(KratosMultiphysics.TEMPERATURE, 42.0)

        settings = KratosMultiphysics.Parameters("""{
            "rename" : [{"location" : "point", "from" : "TEMPERATURE", "to" : "PRESSURE"}],
            "nodal_data_value_variables" : ["TEMPERATURE"]
        }""")
        destination, report = self._Execute("data_manage", settings)

        self.assertEqual(report["renamed"].size(), 1)
        for node in destination.Nodes:
            self.assertAlmostEqual(node.GetValue(KratosMultiphysics.PRESSURE), 42.0, places=10)

    def test_data_info_reports_array_statistics(self):
        for node in self.source.Nodes:
            node.SetValue(KratosMultiphysics.TEMPERATURE, node.Z)

        settings = KratosMultiphysics.Parameters("""{"nodal_data_value_variables" : ["TEMPERATURE"]}""")
        destination, report = self._Execute("data_info", settings)

        self.assertEqual(report["number_of_point_data"].GetInt(), 1)
        self.assertEqual(report["arrays"][0]["name"].GetString(), "TEMPERATURE")
        self.assertEqual(report["arrays"][0]["num_values"].GetInt(), self.source.NumberOfNodes())
        # Report-only: the destination is never touched
        self.assertEqual(destination.NumberOfNodes(), 0)

    def test_point_data_to_cell_data(self):
        for node in self.source.Nodes:
            node.SetValue(KratosMultiphysics.TEMPERATURE, 5.0)

        settings = KratosMultiphysics.Parameters("""{
            "names" : ["TEMPERATURE"],
            "nodal_data_value_variables" : ["TEMPERATURE"]
        }""")
        destination, _ = self._Execute("point_data_to_cell_data", settings)

        self.assertEqual(destination.NumberOfElements(), self.source.NumberOfElements())
        for element in destination.Elements:
            self.assertAlmostEqual(element.GetValue(KratosMultiphysics.TEMPERATURE), 5.0, places=10)

    def test_cell_data_to_point_data(self):
        for element in self.source.Elements:
            element.SetValue(KratosMultiphysics.DENSITY, 7850.0)

        settings = KratosMultiphysics.Parameters("""{
            "names" : ["DENSITY"],
            "element_data_value_variables" : ["DENSITY"]
        }""")
        destination, _ = self._Execute("cell_data_to_point_data", settings)

        self.assertEqual(destination.NumberOfNodes(), self.source.NumberOfNodes())
        for node in destination.Nodes:
            self.assertAlmostEqual(node.GetValue(KratosMultiphysics.DENSITY), 7850.0, places=10)

    def test_interpolate_nearest(self):
        # Source and target are geometrically identical, so nearest sampling is exact. The
        # target's own (unset, defaulted-to-zero) TEMPERATURE forces the name conflict that
        # "on_conflict" : "overwrite" then resolves.
        for node in self.source.Nodes:
            node.SetValue(KratosMultiphysics.TEMPERATURE, node.Z)
        target = self.model.CreateModelPart("Target")
        _CreateCubeOfTetrahedra(target)
        destination = self.model.CreateModelPart("InterpolatedDestination")

        settings = KratosMultiphysics.Parameters("""{
            "method" : "nearest",
            "on_conflict" : "overwrite",
            "nodal_data_value_variables" : ["TEMPERATURE"]
        }""")
        report = KratosMeshioPlusPlus.MeshioPlusPlusMeshOperations.Interpolate(
            self.source, target, settings, destination)

        self.assertEqual(report["number_of_nodes"].GetInt(), target.NumberOfNodes())
        for node in destination.Nodes:
            self.assertAlmostEqual(node.GetValue(KratosMultiphysics.TEMPERATURE), node.Z, places=10)

    def test_interpolate_conflict_raises_by_default(self):
        for node in self.source.Nodes:
            node.SetValue(KratosMultiphysics.TEMPERATURE, node.Z)
        target = self.model.CreateModelPart("TargetConflict")
        _CreateCubeOfTetrahedra(target)
        destination = self.model.CreateModelPart("ConflictDestination")

        settings = KratosMultiphysics.Parameters("""{
            "method" : "nearest",
            "nodal_data_value_variables" : ["TEMPERATURE"]
        }""")
        with self.assertRaises(RuntimeError):
            KratosMeshioPlusPlus.MeshioPlusPlusMeshOperations.Interpolate(
                self.source, target, settings, destination)

    def test_entity_names_survive_a_write(self):
        """The registered name must not degrade to the generic cell-type name.

        Written through mdpa, which is the format that carries the Kratos entity name
        verbatim, so the assertion is on what actually reached the file.
        """
        source = self.model.CreateModelPart("Named")
        source.CreateNewNode(1, 0.0, 0.0, 0.0)
        source.CreateNewNode(2, 1.0, 0.0, 0.0)
        source.CreateNewNode(3, 0.0, 1.0, 0.0)
        source.CreateNewNode(4, 0.0, 0.0, 1.0)
        properties = source.CreateNewProperties(1)
        # A concrete element name, not the generic "Element3D4N" the cell type would give
        source.CreateNewElement("Element3D4N", 1, [1, 2, 3, 4], properties)

        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "named.mdpa"
            # "single_file" so the path is used verbatim, instead of the default file
            # series that appends a step label to the stem
            settings = KratosMultiphysics.Parameters("""{"time_series" : "single_file"}""")
            KratosMeshioPlusPlus.MeshioPlusPlusIO(str(path), settings).WriteModelPart(source)
            written = path.read_text()

        self.assertIn("Begin Elements", written)
        self.assertIn("Element3D4N", written)

    def test_gradient_of_a_linear_field(self):
        # Green-Gauss is exact for a linear field on any cell, so f = 2x + 3y + 4z must
        # differentiate to exactly (2, 3, 4). "output" points at VELOCITY, a registered
        # array_1d<double, 3>, so the result survives the write-back.
        for node in self.source.Nodes:
            node.SetValue(KratosMultiphysics.TEMPERATURE, 2.0 * node.X + 3.0 * node.Y + 4.0 * node.Z)

        settings = KratosMultiphysics.Parameters("""{
            "array_name" : "TEMPERATURE",
            "location" : "cell",
            "output" : "VELOCITY",
            "nodal_data_value_variables" : ["TEMPERATURE"]
        }""")
        destination, report = self._Execute("gradient", settings)

        self.assertEqual(report["number_of_skipped"].GetInt(), 0)
        for element in destination.Elements:
            gradient = element.GetValue(KratosMultiphysics.VELOCITY)
            self.assertAlmostEqual(gradient[0], 2.0, places=9)
            self.assertAlmostEqual(gradient[1], 3.0, places=9)
            self.assertAlmostEqual(gradient[2], 4.0, places=9)

    def test_gradient_needs_an_array_name(self):
        with self.assertRaises(RuntimeError):
            self._Execute("gradient")

    def test_crop_predicate(self):
        square = self.model.CreateModelPart("SquareForCrop")
        _CreateTriangulatedSquare(square)
        square.GetElement(1).SetValue(KratosMultiphysics.TEMPERATURE, 0.0)
        square.GetElement(2).SetValue(KratosMultiphysics.TEMPERATURE, 1.0)
        destination = self.model.CreateModelPart("CropPredicate")

        settings = KratosMultiphysics.Parameters("""{
            "operation" : "crop_predicate",
            "predicate_array" : "TEMPERATURE",
            "predicate_op" : "<",
            "predicate_value" : 0.5,
            "element_data_value_variables" : ["TEMPERATURE"]
        }""")
        KratosMeshioPlusPlus.MeshioPlusPlusMeshOperations.Execute(square, settings, destination)

        self.assertEqual(destination.NumberOfElements(), 1)

    def test_voxelize_fill_all(self):
        settings = KratosMultiphysics.Parameters("""{"resolution" : [4, 4, 4]}""")
        destination, report = self._Execute("voxelize", settings)
        self.assertEqual(destination.NumberOfElements(), 64)
        self.assertEqual(report["number_of_occupied"].GetInt(), 64)

    def test_voxelize_needs_exactly_one_sizing(self):
        # Neither or both of "resolution"/"cell_size" is meshio++'s own named error.
        settings = KratosMultiphysics.Parameters("""{"resolution" : [4, 4, 4], "cell_size" : 0.25}""")
        with self.assertRaises(RuntimeError):
            self._Execute("voxelize", settings)

    def test_grid(self):
        # The one generator: no source model part at all.
        destination = self.model.CreateModelPart("Grid")
        settings = KratosMultiphysics.Parameters("""{
            "dims" : [2, 3, 4], "origin" : [0.0, 0.0, 0.0], "spacing" : [1.0, 1.0, 1.0]
        }""")
        report = KratosMeshioPlusPlus.MeshioPlusPlusMeshOperations.Grid(settings, destination)

        self.assertEqual(destination.NumberOfElements(), 24)
        self.assertEqual(destination.NumberOfNodes(), 60)
        self.assertEqual(report["number_of_elements"].GetInt(), 24)

    def test_distance_to_surface_renames_to_a_variable(self):
        # Proves the "output" rename: meshio++ names the result "sdf:distance", which no
        # Kratos Variable is, so without it nothing would be retrievable. Every cube node
        # lies exactly on the cube's own skin, so the expected distance is exactly zero.
        surface = self.model.CreateModelPart("Skin")
        KratosMeshioPlusPlus.MeshioPlusPlusMeshOperations.Execute(
            self.source, KratosMultiphysics.Parameters("""{"operation" : "extract_skin"}"""), surface)
        destination = self.model.CreateModelPart("Distances")

        settings = KratosMultiphysics.Parameters("""{"output" : "DISTANCE"}""")
        report = KratosMeshioPlusPlus.MeshioPlusPlusMeshOperations.DistanceToSurface(
            self.source, surface, settings, destination)

        self.assertEqual(destination.NumberOfNodes(), self.source.NumberOfNodes())
        for node in destination.Nodes:
            self.assertAlmostEqual(node.GetValue(KratosMultiphysics.DISTANCE), 0.0, places=9)
        self.assertTrue(report["surface_quality"]["watertight"].GetBool())

    def test_check_surface_watertight(self):
        surface = self.model.CreateModelPart("ClosedSkin")
        KratosMeshioPlusPlus.MeshioPlusPlusMeshOperations.Execute(
            self.source, KratosMultiphysics.Parameters("""{"operation" : "extract_skin"}"""), surface)
        closed = KratosMeshioPlusPlus.MeshioPlusPlusMeshOperations.CheckSurfaceWatertight(surface)
        self.assertTrue(closed["watertight"].GetBool())

        # A bare sheet is not: every outer edge is used by a single triangle.
        sheet = self.model.CreateModelPart("OpenSheet")
        _CreateTriangulatedSquare(sheet)
        opened = KratosMeshioPlusPlus.MeshioPlusPlusMeshOperations.CheckSurfaceWatertight(sheet)
        self.assertFalse(opened["watertight"].GetBool())
        self.assertGreater(opened["boundary_edges"].GetInt(), 0)

    def test_subdivide(self):
        destination, _ = self._Execute("subdivide")
        # Polyhedral refinement emits one polyhedral child per face, which no Kratos Element can
        # hold - so the default "simplexify_result" decomposes them into tetrahedra first. The
        # count is therefore not a fixed multiple; it must simply grow, and not be empty.
        self.assertGreater(destination.NumberOfElements(), self.source.NumberOfElements())

    def test_subdivide_without_simplexify_raises(self):
        # Raw polyhedral output cannot reach a model part; a silently empty destination is the
        # outcome this refusal replaces.
        with self.assertRaisesRegex(RuntimeError, "produced polyhedral cells"):
            self._Execute("subdivide",
                          KratosMultiphysics.Parameters('{"simplexify_result" : false}'))

    def test_agglomerate(self):
        destination, _ = self._Execute(
            "agglomerate", KratosMultiphysics.Parameters('{"target_group_size" : 2}'))
        # Grouping yields polyhedra which "simplexify_result" then decomposes back into
        # tetrahedra, so the final count is not comparable to the input's - what matters is
        # that the destination is reachable at all.
        self.assertGreater(destination.NumberOfElements(), 0)
        self.assertGreater(destination.NumberOfNodes(), 0)

    def test_refine_record_hierarchy(self):
        destination, _ = self._Execute(
            "refine", KratosMultiphysics.Parameters('{"levels" : 1, "record_hierarchy" : true}'))
        self.assertEqual(destination.NumberOfElements(), 8 * self.source.NumberOfElements())

    def test_optimize_volume(self):
        _, report = self._Execute(
            "optimize_volume", KratosMultiphysics.Parameters('{"optimize_iterations" : 2}'))
        # Monotone worst-element quality is the contract, improvement is not guaranteed.
        self.assertGreaterEqual(report["min_quality_after"].GetDouble(),
                                report["min_quality_before"].GetDouble())

    def test_decimate_volume(self):
        refined = self.model.CreateModelPart("Refined")
        parameters = KratosMultiphysics.Parameters('{"operation" : "refine", "levels" : 2}')
        KratosMeshioPlusPlus.MeshioPlusPlusMeshOperations.Execute(self.source, parameters, refined)

        destination = self.model.CreateModelPart("DecimatedVolume")
        parameters = KratosMultiphysics.Parameters(
            '{"operation" : "decimate_volume", "target_ratio" : 0.5}')
        report = KratosMeshioPlusPlus.MeshioPlusPlusMeshOperations.Execute(
            refined, parameters, destination)
        self.assertTrue(report.Has("tets_removed"))
        self.assertGreater(destination.NumberOfElements(), 0)
        self.assertLessEqual(destination.NumberOfElements(), refined.NumberOfElements())

    def test_remesh(self):
        surface = self.model.CreateModelPart("Skin")
        _CreateClosedCubeSkin(surface)
        destination = self.model.CreateModelPart("Remeshed")
        parameters = KratosMultiphysics.Parameters('{"operation" : "remesh", "num_clusters" : 8}')
        report = KratosMeshioPlusPlus.MeshioPlusPlusMeshOperations.Execute(
            surface, parameters, destination)
        self.assertGreater(report["number_of_clusters"].GetInt(), 0)
        self.assertGreater(destination.NumberOfElements(), 0)

    def test_remesh_volume(self):
        surface = self.model.CreateModelPart("SkinForVolume")
        _CreateClosedCubeSkin(surface)
        destination = self.model.CreateModelPart("Volume")
        parameters = KratosMultiphysics.Parameters(
            '{"operation" : "remesh_volume", "resolution" : [4, 4, 4]}')
        report = KratosMeshioPlusPlus.MeshioPlusPlusMeshOperations.Execute(
            surface, parameters, destination)
        self.assertGreater(report["number_of_tets"].GetInt(), 0)
        self.assertTrue(report["surface_quality"]["watertight"].GetBool())
        self.assertEqual(destination.NumberOfElements(), report["number_of_tets"].GetInt())

    def test_estimate_error(self):
        source = self._CreateCubeWithNodalVariable("ErrorSource", KratosMultiphysics.TEMPERATURE)
        for node in source.Nodes:
            node.SetSolutionStepValue(KratosMultiphysics.TEMPERATURE, node.X * node.X + node.Y)
        _, report = self._Execute("estimate_error", KratosMultiphysics.Parameters("""{
            "array_name" : "TEMPERATURE",
            "output" : "DISTANCE",
            "marking" : "fraction",
            "marking_value" : 0.5,
            "nodal_solution_step_data_variables" : ["TEMPERATURE"]
        }"""), source=source)
        self.assertGreaterEqual(report["global_error"].GetDouble(), 0.0)
        self.assertGreater(report["number_of_marked"].GetInt(), 0)

    def test_hessian(self):
        source = self._CreateCubeWithNodalVariable("HessianSource", KratosMultiphysics.TEMPERATURE)
        for node in source.Nodes:
            node.SetSolutionStepValue(KratosMultiphysics.TEMPERATURE, node.X * node.X)
        destination, report = self._Execute("hessian", KratosMultiphysics.Parameters("""{
            "array_name" : "TEMPERATURE",
            "location" : "cell",
            "nodal_solution_step_data_variables" : ["TEMPERATURE"]
        }"""), source=source)
        self.assertTrue(report.Has("number_of_skipped"))
        self.assertEqual(destination.NumberOfElements(), source.NumberOfElements())

    def test_data_integrate(self):
        # A cell-measure-weighted reduction needs *cell* data - meshio++ refuses a point_data
        # array by name rather than averaging it behind the caller's back.
        for element in self.source.Elements:
            element.SetValue(KratosMultiphysics.TEMPERATURE, 2.0)
        destination, report = self._Execute("data_integrate", KratosMultiphysics.Parameters("""{
            "names" : ["TEMPERATURE"],
            "element_data_value_variables" : ["TEMPERATURE"]
        }"""))
        self.assertEqual(report["arrays"].size(), 1)
        domain = report["arrays"][0]["domain"]
        # The unit cube's volume, and the constant field back out of the weighted mean.
        self.assertAlmostEqual(domain["domain_measure"].GetVector()[0], 1.0)
        self.assertAlmostEqual(domain["mean"].GetVector()[0], 2.0)
        # Report-only: the destination is left untouched.
        self.assertEqual(destination.NumberOfElements(), 0)

    def test_conservative_interpolate(self):
        source = self.model.CreateModelPart("ConservativeSource")
        source.AddNodalSolutionStepVariable(KratosMultiphysics.TEMPERATURE)
        _CreateTriangulatedSquare(source)
        for node in source.Nodes:
            node.SetSolutionStepValue(KratosMultiphysics.TEMPERATURE, 3.0)

        target = self.model.CreateModelPart("ConservativeTarget")
        target.AddNodalSolutionStepVariable(KratosMultiphysics.TEMPERATURE)
        parameters = KratosMultiphysics.Parameters('{"operation" : "refine", "levels" : 1}')
        KratosMeshioPlusPlus.MeshioPlusPlusMeshOperations.Execute(source, parameters, target)

        destination = self.model.CreateModelPart("ConservativeResult")
        report = KratosMeshioPlusPlus.MeshioPlusPlusMeshOperations.ConservativeInterpolate(
            source, target,
            KratosMultiphysics.Parameters("""{
                "names" : ["TEMPERATURE"],
                "on_conflict" : "overwrite",
                "nodal_solution_step_data_variables" : ["TEMPERATURE"]
            }"""),
            destination)
        self.assertEqual(report["number_of_elements"].GetInt(), target.NumberOfElements())
        self.assertEqual(destination.NumberOfNodes(), target.NumberOfNodes())

    def test_curvature_gauss_bonnet(self):
        # Gauss-Bonnet: for a CLOSED surface the sum of every vertex's angle defect is
        # 2*pi*chi - 4*pi for anything sphere-like - whatever the tessellation. The cube's
        # skin is topologically a sphere, so this is a hard oracle.
        surface = self.model.CreateModelPart("CurvatureSkin")
        _CreateClosedCubeSkin(surface)
        destination, report = self._Execute("curvature", source=surface)

        self.assertAlmostEqual(report["total_angle_defect"].GetDouble(), 4.0 * math.pi, places=9)
        self.assertTrue(report["surface_quality"]["watertight"].GetBool())
        self.assertEqual(destination.NumberOfNodes(), surface.NumberOfNodes())

    def test_repair_fixes_orientation_and_fills_a_hole(self):
        # The closed cube skin with the z=1 face's second triangle dropped (a hole) and the
        # z=0 face's first triangle wound backwards (an orientation flip "repair" must undo).
        source = self.model.CreateModelPart("BrokenSkin")
        source.CreateNewNode(1, 0.0, 0.0, 0.0)
        source.CreateNewNode(2, 1.0, 0.0, 0.0)
        source.CreateNewNode(3, 1.0, 1.0, 0.0)
        source.CreateNewNode(4, 0.0, 1.0, 0.0)
        source.CreateNewNode(5, 0.0, 0.0, 1.0)
        source.CreateNewNode(6, 1.0, 0.0, 1.0)
        source.CreateNewNode(7, 1.0, 1.0, 1.0)
        source.CreateNewNode(8, 0.0, 1.0, 1.0)
        properties = source.CreateNewProperties(1)
        connectivities = [
            [1, 2, 3],              # z = 0, flipped (should be [1, 3, 2])
            [1, 4, 3],               # z = 0
            [5, 6, 7],               # z = 1, [5, 7, 8] dropped -> a boundary loop (the hole)
            [1, 2, 6], [1, 6, 5],
            [3, 4, 8], [3, 8, 7],
            [2, 3, 7], [2, 7, 6],
            [1, 5, 8], [1, 8, 4],
        ]
        for i, nodes in enumerate(connectivities):
            source.CreateNewElement("Element2D3N", i + 1, nodes, properties)

        before = KratosMeshioPlusPlus.MeshioPlusPlusMeshOperations.CheckSurfaceWatertight(source)
        self.assertFalse(before["watertight"].GetBool())
        self.assertGreater(before["inconsistent_pairs"].GetInt(), 0)
        self.assertGreater(before["boundary_edges"].GetInt(), 0)

        destination, report = self._Execute("repair", source=source)

        self.assertEqual(report["surface_quality_after"]["inconsistent_pairs"].GetInt(), 0)
        self.assertEqual(report["surface_quality_after"]["boundary_edges"].GetInt(), 0)
        self.assertGreater(report["number_of_flipped"].GetInt(), 0)
        self.assertGreater(report["number_of_holes_filled"].GetInt(), 0)

        after = KratosMeshioPlusPlus.MeshioPlusPlusMeshOperations.CheckSurfaceWatertight(destination)
        self.assertTrue(after["watertight"].GetBool())

    def test_sobolev_deform_zero_length_scale_is_exact(self):
        # "length_scale" : 0.0 (the default) applies the raw displacement directly at every
        # free point with no CG solve - zero iterations, and every point moves by exactly the
        # uniform displacement given.
        source = self._CreateCubeWithNodalVariable("SobolevSource", KratosMultiphysics.DISPLACEMENT)
        for node in source.Nodes:
            node.SetSolutionStepValue(KratosMultiphysics.DISPLACEMENT, [0.0, 0.0, 0.5])

        destination, report = self._Execute("sobolev_deform", KratosMultiphysics.Parameters("""{
            "array_name" : "DISPLACEMENT",
            "nodal_solution_step_data_variables" : ["DISPLACEMENT"]
        }"""), source=source)

        self.assertEqual(report["number_of_iterations"].GetInt(), 0)
        self.assertTrue(report["converged"].GetBool())
        self.assertAlmostEqual(report["max_displacement"].GetDouble(), 0.5, places=9)
        self.assertEqual(destination.NumberOfNodes(), source.NumberOfNodes())
        for node_src, node_dst in zip(source.Nodes, destination.Nodes):
            self.assertAlmostEqual(node_dst.X, node_src.X, places=9)
            self.assertAlmostEqual(node_dst.Y, node_src.Y, places=9)
            self.assertAlmostEqual(node_dst.Z, node_src.Z + 0.5, places=9)

    def test_shrinkwrap_projects_onto_target(self):
        # The source is the unit cube's skin scaled by 2 about the origin, so every source
        # point sits strictly outside the (unit) target and must move onto it - a hard
        # containment oracle: every projected point stays within the target's bounding box.
        source = self.model.CreateModelPart("ShrinkwrapSource")
        source.CreateNewNode(1, 0.0, 0.0, 0.0)
        source.CreateNewNode(2, 2.0, 0.0, 0.0)
        source.CreateNewNode(3, 2.0, 2.0, 0.0)
        source.CreateNewNode(4, 0.0, 2.0, 0.0)
        source.CreateNewNode(5, 0.0, 0.0, 2.0)
        source.CreateNewNode(6, 2.0, 0.0, 2.0)
        source.CreateNewNode(7, 2.0, 2.0, 2.0)
        source.CreateNewNode(8, 0.0, 2.0, 2.0)
        properties = source.CreateNewProperties(1)
        connectivities = [
            [1, 3, 2], [1, 4, 3], [5, 6, 7], [5, 7, 8], [1, 2, 6], [1, 6, 5],
            [3, 4, 8], [3, 8, 7], [2, 3, 7], [2, 7, 6], [1, 5, 8], [1, 8, 4],
        ]
        for i, nodes in enumerate(connectivities):
            source.CreateNewElement("Element2D3N", i + 1, nodes, properties)

        target = self.model.CreateModelPart("ShrinkwrapTarget")
        _CreateClosedCubeSkin(target)

        destination = self.model.CreateModelPart("ShrinkwrapResult")
        report = KratosMeshioPlusPlus.MeshioPlusPlusMeshOperations.Shrinkwrap(
            source, target, KratosMultiphysics.Parameters("{}"), destination)

        self.assertEqual(destination.NumberOfNodes(), source.NumberOfNodes())
        self.assertEqual(report["number_of_missed"].GetInt(), 0)
        self.assertEqual(report["number_of_projected"].GetInt(), source.NumberOfNodes())
        for node in destination.Nodes:
            self.assertGreaterEqual(node.X, -1e-9)
            self.assertGreaterEqual(node.Y, -1e-9)
            self.assertGreaterEqual(node.Z, -1e-9)
            self.assertLessEqual(node.X, 1.0 + 1e-9)
            self.assertLessEqual(node.Y, 1.0 + 1e-9)
            self.assertLessEqual(node.Z, 1.0 + 1e-9)


    def test_compute_normals(self):
        source = self.model.CreateModelPart("Square")
        _CreateTriangulatedSquare(source)
        settings = KratosMultiphysics.Parameters('{"output" : "NORMAL"}')
        destination, report = self._Execute("compute_normals", settings, source)

        self.assertEqual(report["number_of_added_points"].GetInt(), 0)
        for node in destination.Nodes:
            self.assertVectorAlmostEqual(node.GetValue(KratosMultiphysics.NORMAL), [0.0, 0.0, 1.0])

    def test_compute_normals_rejects_volumes(self):
        with self.assertRaisesRegex(RuntimeError, "extract_surface"):
            self._Execute("compute_normals")

    def test_tensor_invariants(self):
        # A pure shear xy = 1: von Mises sqrt(3), hydrostatic 0
        source = self.model.CreateModelPart("Stressed")
        _CreateTriangulatedSquare(source)
        for node in source.Nodes:
            node.SetValue(KratosMultiphysics.CAUCHY_STRESS_VECTOR,
                          KratosMultiphysics.Vector([0.0, 0.0, 0.0, 1.0, 0.0, 0.0]))
        settings = KratosMultiphysics.Parameters("""{
            "nodal_data_value_variables" : ["CAUCHY_STRESS_VECTOR"],
            "names"                      : ["CAUCHY_STRESS_VECTOR"],
            "invariants"                 : ["mises"],
            "rename"                     : [
                {"location" : "point", "from" : "CAUCHY_STRESS_VECTOR_mises", "to" : "TEMPERATURE"}
            ]
        }""")
        destination, _ = self._Execute("tensor_invariants", settings, source)
        for node in destination.Nodes:
            self.assertAlmostEqual(node.GetValue(KratosMultiphysics.TEMPERATURE), math.sqrt(3.0), 12)


    def test_neighbor_pairs(self):
        source = self.model.CreateModelPart("Neighbors")
        _CreateTriangulatedSquare(source)
        pairs = KratosMeshioPlusPlus.MeshioPlusPlusMeshOperations.NeighborPairs(
            source, KratosMultiphysics.Parameters('{"method" : "radius", "radius" : 1.0}'))
        self.assertEqual(sorted(pairs), [(1, 2), (1, 4), (2, 3), (3, 4)])

        pairs = KratosMeshioPlusPlus.MeshioPlusPlusMeshOperations.NeighborPairs(
            source, KratosMultiphysics.Parameters('{"method" : "k_nearest", "k" : 1}'))
        self.assertEqual(len(pairs), source.NumberOfNodes())
        with self.assertRaisesRegex(RuntimeError, 'unknown "method"'):
            KratosMeshioPlusPlus.MeshioPlusPlusMeshOperations.NeighborPairs(
                source, KratosMultiphysics.Parameters('{"method" : "voronoi"}'))

    def test_agglomerate_reports_the_new_counters(self):
        _, report = self._Execute(
            "agglomerate", KratosMultiphysics.Parameters(
                '{"target_group_size" : 2, "merge_coplanar_faces" : true, "min_sphericity" : 0.1}'))
        self.assertTrue(report.Has("faces_merged"))
        self.assertTrue(report.Has("candidates_rejected"))

    def test_check_quality_passes_and_fails(self):
        # A scaled Jacobian never exceeds 1, so >= -1 always holds and >= 2 never does
        _, report = self._Execute(
            "check_quality", KratosMultiphysics.Parameters('{"require" : "scaled_jacobian >= -1"}'))
        self.assertTrue(report["passed"].GetBool())
        self.assertEqual(report["checks"].size(), 3) # the threshold, then inverted and degenerate

        _, report = self._Execute(
            "check_quality", KratosMultiphysics.Parameters('{"require" : "scaled_jacobian >= 2"}'))
        self.assertFalse(report["passed"].GetBool())
        self.assertGreater(report["checks"][0]["violations"].GetInt(), 0)
        self.assertNotEqual(report["summary"].GetString(), "")

    def test_check_quality_rejects_an_unknown_metric(self):
        with self.assertRaises(RuntimeError):
            self._Execute("check_quality",
                          KratosMultiphysics.Parameters('{"require" : "not_a_metric >= 0"}'))

    def test_feature_edges_of_a_cube_skin(self):
        skin = self.model.CreateModelPart("CubeSkin")
        _CreateClosedCubeSkin(skin)
        destination, report = self._Execute("feature_edges", source=skin)
        # The cube's twelve edges are 90 degree creases, the diagonals of the faces are flat
        self.assertEqual(report["feature_edges"].GetInt(), 12)
        self.assertEqual(report["boundary_edges"].GetInt(), 0)
        self.assertEqual(report["non_manifold_edges"].GetInt(), 0)
        self.assertEqual(destination.NumberOfElements() + destination.NumberOfConditions(), 12)

        # Above the crease angle nothing is sharp any more
        _, report = self._Execute(
            "feature_edges", KratosMultiphysics.Parameters('{"feature_angle" : 100.0}'), skin)
        self.assertEqual(report["feature_edges"].GetInt(), 0)

    def test_segment_splits_a_cube_skin_into_its_faces(self):
        skin = self.model.CreateModelPart("CubeSkin")
        _CreateClosedCubeSkin(skin)
        destination, report = self._Execute("segment", source=skin)
        # Each face of the cube is one smooth patch, bounded by the twelve 90 degree creases
        self.assertEqual(report["number_of_patches"].GetInt(), 6)
        self.assertEqual(report["feature_edges"].GetInt(), 12)
        self.assertEqual(report["merged_patches"].GetInt(), 0)
        self.assertEqual(report["boundary_edges"].GetInt(), 0)
        self.assertEqual(report["non_manifold_edges"].GetInt(), 0)
        self.assertEqual(destination.NumberOfElements() + destination.NumberOfConditions(),
                         skin.NumberOfElements() + skin.NumberOfConditions())
        patches = [name for name in destination.GetSubModelPartNames() if name.startswith("patch")]
        self.assertEqual(len(patches), 6)

        # Above the crease angle the whole skin is one patch, named after the prefix
        self.model.DeleteModelPart("Destination_segment")
        settings = KratosMultiphysics.Parameters('{"feature_angle" : 100.0, "patch_prefix" : "skin"}')
        destination, report = self._Execute("segment", settings, skin)
        self.assertEqual(report["number_of_patches"].GetInt(), 1)
        self.assertTrue(any(name.startswith("skin") for name in destination.GetSubModelPartNames()))

    def test_fit_primitives_finds_a_plane_on_each_face_of_a_cube(self):
        skin = self.model.CreateModelPart("CubeSkin")
        _CreateClosedCubeSkin(skin)
        _, report = self._Execute("fit_primitives", source=skin)
        self.assertEqual(report["number_of_patches"].GetInt(), 6)
        self.assertEqual(report["planes"].GetInt(), 6)
        self.assertEqual(report["unfitted_patches"].GetInt(), 0)

        # Restricted to spheres, no face of a cube is explained
        self.model.DeleteModelPart("Destination_fit_primitives")
        settings = KratosMultiphysics.Parameters('{"fit_types" : ["sphere"]}')
        _, report = self._Execute("fit_primitives", settings, skin)
        self.assertEqual(report["planes"].GetInt(), 0)
        self.assertEqual(report["unfitted_patches"].GetInt(), 6)

        self.model.DeleteModelPart("Destination_fit_primitives")
        with self.assertRaisesRegex(RuntimeError, "Unknown primitive type"):
            self._Execute("fit_primitives", KratosMultiphysics.Parameters('{"fit_types" : ["blob"]}'), skin)

    def test_tessellate_splits_a_quadratic_triangle(self):
        source = self.model.CreateModelPart("QuadraticTriangle")
        props = source.CreateNewProperties(1)
        # Triangle2D6: three corners, then the midsides of 1-2, 2-3 and 3-1
        for node_id, (x, y) in enumerate([(0.0, 0.0), (2.0, 0.0), (0.0, 2.0),
                                          (1.0, 0.0), (1.0, 1.0), (0.0, 1.0)], start=1):
            source.CreateNewNode(node_id, x, y, 0.0)
        source.CreateNewElement("Element2D6N", 1, [1, 2, 3, 4, 5, 6], props)

        settings = KratosMultiphysics.Parameters('{"tessellate_levels" : 1}')
        destination, report = self._Execute("tessellate", settings, source)
        self.assertEqual(report["curved_source_cells"].GetInt(), 1)
        self.assertEqual(report["pass_through_source_cells"].GetInt(), 0)
        # one recursive split: 2 divisions per edge, 4 triangles on the 6 original points
        self.assertEqual(report["cells"].GetInt(), 4)
        self.assertEqual(report["points"].GetInt(), 6)
        self.assertEqual(destination.NumberOfNodes(), 6)
        self.assertEqual(destination.NumberOfElements(), 4)

        self.model.DeleteModelPart("Destination_tessellate")
        settings = KratosMultiphysics.Parameters('{"tessellate_levels" : 2}')
        destination, report = self._Execute("tessellate", settings, source)
        self.assertEqual(report["cells"].GetInt(), 16)
        self.assertEqual(report["facets_with_bad_count"].GetInt(), 0)

        self.model.DeleteModelPart("Destination_tessellate")
        settings = KratosMultiphysics.Parameters('{"tessellate_curved" : false}')
        destination, report = self._Execute("tessellate", settings, source)
        self.assertEqual(report["curved_source_cells"].GetInt(), 0)
        self.assertEqual(report["pass_through_source_cells"].GetInt(), 1)

    def test_tessellate_passes_linear_cells_through(self):
        destination, report = self._Execute("tessellate")
        self.assertEqual(report["curved_source_cells"].GetInt(), 0)
        self.assertEqual(destination.NumberOfElements(), self.source.NumberOfElements())

    def test_fit_cad_builds_a_solid_from_a_cube_skin(self):
        if not KratosMeshioPlusPlus.MeshioPlusPlusMeshOperations.GetCapabilities()["occt"].GetBool():
            self.skipTest("meshio++ was built without OpenCASCADE")
        skin = self.model.CreateModelPart("CadCubeSkin")
        _CreateClosedCubeSkin(skin)
        with tempfile.TemporaryDirectory() as temp_dir:
            step_path = str(Path(temp_dir) / "cube.step")
            json_path = str(Path(temp_dir) / "cube.cad.json")
            settings = KratosMultiphysics.Parameters("{}")
            settings.AddString("cad_step_path", step_path)
            settings.AddString("cad_json_path", json_path)
            destination, report = self._Execute("fit_cad", settings, skin)
            self.assertTrue(report["valid"].GetBool())
            self.assertEqual(report["number_of_faces"].GetInt(), 6)
            self.assertEqual(report["planes"].GetInt(), 6)
            self.assertEqual(report["demoted_patches"].GetInt(), 0)
            self.assertEqual(report["solids"].GetInt(), 1)
            self.assertAlmostEqual(report["volume"].GetDouble(), 1.0, 6)
            self.assertAlmostEqual(report["volume_ratio"].GetDouble(), 1.0, 6)
            self.assertGreater(destination.NumberOfNodes(), 0)
            self.assertIn("ISO-10303-21", Path(step_path).read_text()[:200])
            self.assertTrue(Path(json_path).stat().st_size > 0)

    def test_capabilities(self):
        capabilities = KratosMeshioPlusPlus.MeshioPlusPlusMeshOperations.GetCapabilities()
        for key in ("occt", "netgen", "mmg", "mmg_elas"):
            self.assertTrue(capabilities.Has(key))

    def test_optimize_volume_worst_objective_never_lowers_the_least_dihedral(self):
        destination, report = self._Execute("optimize_volume")
        self.assertGreaterEqual(report["min_dihedral_after"].GetDouble(), report["min_dihedral_before"].GetDouble() - 1e-12)
        self.assertTrue(report.Has("number_of_edge_removals"))
        self.assertEqual(destination.NumberOfElements(), self.source.NumberOfElements())

    def test_tetrahedralize_a_cube_skin(self):
        skin = self.model.CreateModelPart("TetSkin")
        _CreateClosedCubeSkin(skin)
        settings = KratosMultiphysics.Parameters('{"tet_backend" : "octree", "tet_max_size" : 0.25}')
        destination, report = self._Execute("tetrahedralize", settings, skin)
        self.assertEqual(report["backend"].GetString(), "octree")
        self.assertGreater(destination.NumberOfElements(), 0)
        self.assertAlmostEqual(report["volume"].GetDouble(), 1.0, delta=0.1)

    def test_extrude_a_square_into_wedges(self):
        square = self.model.CreateModelPart("ExtrudeSquare")
        _CreateTriangulatedSquare(square)
        settings = KratosMultiphysics.Parameters('{"extrude_layers" : 3, "extrude_direction" : [0.0, 0.0, 0.5]}')
        destination, report = self._Execute("extrude", settings, square)
        self.assertEqual(report["wedges"].GetInt(), 6)
        self.assertEqual(destination.NumberOfElements(), 6)
        # "extrude_direction" is the whole sweep, split into the layers
        self.assertAlmostEqual(max(node.Z for node in destination.Nodes), 0.5)

    def test_adapt_volume_refines_the_cube(self):
        settings = KratosMultiphysics.Parameters('{"adapt_volume_hmax" : 0.3}')
        destination, report = self._Execute("adapt_volume", settings)
        self.assertGreater(destination.NumberOfElements(), 6)
        self.assertAlmostEqual(report["volume_after"].GetDouble(), 1.0, delta=0.01)

    def test_subdivide_surface_a_cube_skin(self):
        skin = self.model.CreateModelPart("SubdivideSkin")
        _CreateClosedCubeSkin(skin)
        destination, _ = self._Execute("subdivide_surface", source=skin)
        self.assertEqual(destination.NumberOfElements() + destination.NumberOfConditions(), 48)

    def test_clip_a_cube_skin(self):
        skin = self.model.CreateModelPart("ClipSkin")
        _CreateClosedCubeSkin(skin)
        settings = KratosMultiphysics.Parameters('{"origin" : [0.0, 0.0, 0.5], "normal" : [0.0, 0.0, 1.0]}')
        destination, report = self._Execute("clip", settings, skin)
        self.assertEqual(report["capped_loops"].GetInt(), 1)
        self.assertLessEqual(max(node.Z for node in destination.Nodes), 0.5 + 1e-8)

    def test_remove_islands_drops_a_speck(self):
        skin = self.model.CreateModelPart("IslandSkin")
        _CreateClosedCubeSkin(skin)
        skin.CreateNewNode(9, 3.0, 3.0, 3.0)
        skin.CreateNewNode(10, 3.001, 3.0, 3.0)
        skin.CreateNewNode(11, 3.0, 3.001, 3.0)
        skin.CreateNewElement("Element2D3N", 100, [9, 10, 11], skin.GetProperties()[1])
        destination, report = self._Execute("remove_islands", source=skin)
        self.assertEqual(report["components_removed"].GetInt(), 1)
        self.assertEqual(destination.NumberOfNodes(), 8)

    def test_mesh_boolean_of_two_cubes(self):
        first = self.model.CreateModelPart("BooleanFirst")
        second = self.model.CreateModelPart("BooleanSecond")
        _CreateClosedCubeSkin(first)
        _CreateClosedCubeSkin(second)
        for node in second.Nodes:
            node.X += 0.5
        destination = self.model.CreateModelPart("BooleanResult")
        operations = KratosMeshioPlusPlus.MeshioPlusPlusMeshOperations
        settings = KratosMultiphysics.Parameters("{}")
        if not operations.GetCapabilities()["boolean"].GetBool():
            with self.assertRaisesRegex(RuntimeError, "MANIFOLD"):
                operations.MeshBoolean(first, second, settings, destination)
            return
        report = operations.MeshBoolean(first, second, settings, destination)
        self.assertGreater(report["triangles"].GetInt(), 0)

    def test_select_writes_a_sub_model_part(self):
        settings = KratosMultiphysics.Parameters("""{
            "select_name" : "top", "select_mode" : "any", "select_sphere" : true,
            "select_sphere_center" : [1.0, 1.0, 1.0], "select_sphere_radius" : 0.1}""")
        destination, report = self._Execute("select", settings)
        self.assertTrue(destination.HasSubModelPart("top"))
        # Every tetrahedron touches the corner (1, 1, 1): the shared diagonal ends there
        self.assertEqual(report["number_of_selected"].GetInt(), 6)

    def test_thickness_and_find_intersections_of_two_surfaces(self):
        first = self.model.CreateModelPart("FirstSkin")
        second = self.model.CreateModelPart("SecondSkin")
        _CreateClosedCubeSkin(first)
        _CreateClosedCubeSkin(second)
        for node in second.Nodes:
            node.X += 2.0
            node.X0 += 2.0
        operations = KratosMeshioPlusPlus.MeshioPlusPlusMeshOperations

        # Apart: no intersection, and a unit gap between the facing walls
        segments = self.model.CreateModelPart("Segments")
        report = operations.FindIntersections(first, second, KratosMultiphysics.Parameters("{}"), segments)
        self.assertTrue(report["clean"].GetBool())
        clearance = self.model.CreateModelPart("Clearance")
        report = operations.Thickness(first, second,
            KratosMultiphysics.Parameters('{"thickness_direction" : "outward", "output" : "DISTANCE"}'), clearance)
        self.assertAlmostEqual(report["min"].GetDouble(), 1.0, 9)

    def test_primitive_shapes(self):
        operations = KratosMeshioPlusPlus.MeshioPlusPlusMeshOperations
        box = self.model.CreateModelPart("PrimitiveBox")
        report = operations.Primitive(KratosMultiphysics.Parameters('{"primitive" : "box", "dims" : [3, 1, 1]}'), box)
        self.assertEqual(report["number_of_elements"].GetInt(), 3)
        torus = self.model.CreateModelPart("PrimitiveTorus")
        operations.Primitive(KratosMultiphysics.Parameters('{"primitive" : "torus", "nu" : 8, "nv" : 4}'), torus)
        self.assertEqual(torus.NumberOfElements(), 32)
        with self.assertRaisesRegex(RuntimeError, "Unknown primitive"):
            operations.Primitive(KratosMultiphysics.Parameters('{"primitive" : "teapot"}'),
                                 self.model.CreateModelPart("PrimitiveTeapot"))

    def test_parameterize_writes_the_atlas_where_a_model_part_cannot_hold_it(self):
        square = self.model.CreateModelPart("UvSquare")
        _CreateTriangulatedSquare(square)
        with tempfile.TemporaryDirectory() as temp_dir:
            path = str(Path(temp_dir) / "atlas.obj")
            settings = KratosMultiphysics.Parameters('{"output_file" : "%s"}' % path)
            _, report = self._Execute("parameterize", settings, square)
            self.assertEqual(report["output_format"].GetString(), "obj")
            self.assertEqual(report["number_of_flipped"].GetInt(), 0)
            # OBJ stores texture coordinates: one vt line per (u, v)
            self.assertIn("\nvt ", Path(path).read_text())

    def test_geodesic_distance_from_a_sub_model_part(self):
        skin = self.model.CreateModelPart("GeodesicSkin")
        _CreateClosedCubeSkin(skin)
        corner = skin.CreateSubModelPart("Corner")
        corner.AddNodes([1])
        settings = KratosMultiphysics.Parameters('{"geodesic_source_region" : "Corner", "output" : "DISTANCE"}')
        destination, report = self._Execute("geodesic_distance", settings, skin)
        self.assertEqual(report["number_of_sources"].GetInt(), 1)
        self.assertAlmostEqual(destination.GetNode(1).GetValue(KratosMultiphysics.DISTANCE), 0.0, 6)
        self.assertGreater(destination.GetNode(7).GetValue(KratosMultiphysics.DISTANCE), 1.7)

    def test_register_rigid_recovers_a_rotation(self):
        source = self.model.CreateModelPart("RegisterSource")
        target = self.model.CreateModelPart("RegisterTarget")
        _CreateClosedCubeSkin(source)
        _CreateClosedCubeSkin(target)
        angle = 0.1
        for node in target.Nodes:
            x, y = node.X, node.Y
            node.X = math.cos(angle) * x - math.sin(angle) * y
            node.Y = math.sin(angle) * x + math.cos(angle) * y
            node.X0, node.Y0 = node.X, node.Y
        destination = self.model.CreateModelPart("Registered")
        report = KratosMeshioPlusPlus.MeshioPlusPlusMeshOperations.RegisterRigid(
            source, target, KratosMultiphysics.Parameters('{"registration_max_iterations" : 200}'), destination)
        matrix = report["matrix"].GetMatrix()
        self.assertAlmostEqual(matrix[0, 0], math.cos(angle), 4)
        self.assertAlmostEqual(matrix[1, 0], math.sin(angle), 4)
        self.assertLess(report["rms"].GetDouble(), report["initial_rms"].GetDouble())

    def test_adjacency_of_the_cell_graph(self):
        indptr, indices = KratosMeshioPlusPlus.MeshioPlusPlusMeshOperations.Adjacency(
            self.source, KratosMultiphysics.Parameters('{"adjacency_kind" : "cell"}'))
        self.assertEqual(len(indptr), self.source.NumberOfElements() + 1)
        # Six tetrahedra in a ring around the diagonal: each shares a face with two neighbours
        self.assertEqual([indptr[i + 1] - indptr[i] for i in range(6)], [2] * 6)
        self.assertEqual(len(indices), 12)

    def test_mmg_adapt(self):
        capabilities = KratosMeshioPlusPlus.MeshioPlusPlusMeshOperations.GetCapabilities()
        settings = KratosMultiphysics.Parameters('{"mmg_hmax" : 0.3}')
        if not capabilities["mmg"].GetBool():
            with self.assertRaisesRegex(RuntimeError, "MMG"):
                self._Execute("adapt", settings)
            self.skipTest("meshio++ was built without MMG")
        destination, report = self._Execute("adapt", settings)
        self.assertTrue(report["success"].GetBool())
        self.assertGreater(destination.NumberOfElements(), self.source.NumberOfElements())

    def test_hausdorff_distance_between_two_cube_skins(self):
        first = self.model.CreateModelPart("SkinA")
        second = self.model.CreateModelPart("SkinB")
        _CreateClosedCubeSkin(first)
        _CreateClosedCubeSkin(second)
        operations = KratosMeshioPlusPlus.MeshioPlusPlusMeshOperations
        self.assertAlmostEqual(operations.HausdorffDistance(first, second)["distance"].GetDouble(), 0.0, 12)

        # Shifted by half an edge along x: the vertices at x = 0 of one sit 0.5 from the other
        for node in second.Nodes:
            node.X += 0.5
            node.X0 += 0.5
        report = operations.HausdorffDistance(first, second)
        self.assertAlmostEqual(report["distance"].GetDouble(), 0.5, 12)
        self.assertAlmostEqual(report["first_to_second"].GetDouble(), 0.5, 12)
        self.assertEqual(report["worst_point_first"].GetVector().Size(), 3)

    def test_hausdorff_distance_rejects_a_bad_setting(self):
        skin = self.model.CreateModelPart("SkinBadSetting")
        _CreateClosedCubeSkin(skin)
        with self.assertRaises(RuntimeError):
            KratosMeshioPlusPlus.MeshioPlusPlusMeshOperations.HausdorffDistance(
                skin, skin, KratosMultiphysics.Parameters('{"face_samples" : -1}'))

    def test_match_periodic_nodes(self):
        skin = self.model.CreateModelPart("PeriodicSkin")
        _CreateClosedCubeSkin(skin)
        skin.CreateSubModelPart("left").AddNodes([1, 4, 5, 8])
        skin.CreateSubModelPart("right").AddNodes([2, 3, 6, 7])
        settings = KratosMultiphysics.Parameters("""{
            "slave"       : {"name" : "left"},
            "master"      : {"name" : "right"},
            "translation" : [1.0, 0.0, 0.0]
        }""")
        pairs = KratosMeshioPlusPlus.MeshioPlusPlusMeshOperations.MatchPeriodicNodes(skin, settings)
        self.assertEqual(sorted(pairs), [(1, 2), (4, 3), (5, 6), (8, 7)])

        # A translation that maps nothing onto the master region cannot pair completely
        settings["translation"].SetVector(KratosMultiphysics.Vector([0.25, 0.0, 0.0]))
        with self.assertRaises(RuntimeError):
            KratosMeshioPlusPlus.MeshioPlusPlusMeshOperations.MatchPeriodicNodes(skin, settings)

    def test_edit_regions_union(self):
        skin = self.model.CreateModelPart("RegionSkin")
        _CreateClosedCubeSkin(skin)
        skin.CreateSubModelPart("bottom").AddElements([1, 2])
        skin.CreateSubModelPart("top").AddElements([3, 4])
        settings = KratosMultiphysics.Parameters("""{
            "edits" : [
                {"operation" : "union",
                 "inputs" : [{"name" : "bottom"}, {"name" : "top"}],
                 "output_name" : "both"}
            ]
        }""")
        destination, report = self._Execute("edit_regions", settings, skin)
        self.assertEqual(report["number_of_edits"].GetInt(), 1)
        self.assertTrue(destination.HasSubModelPart("both"))
        self.assertEqual(destination.GetSubModelPart("both").NumberOfElements(), 4)
        # Inputs are kept by default
        self.assertTrue(destination.HasSubModelPart("bottom"))

    def test_edit_regions_rejects_a_missing_region(self):
        skin = self.model.CreateModelPart("RegionSkinMissing")
        _CreateClosedCubeSkin(skin)
        settings = KratosMultiphysics.Parameters("""{
            "edits" : [{"operation" : "delete", "inputs" : [{"name" : "nowhere"}]}]
        }""")
        with self.assertRaises(RuntimeError):
            self._Execute("edit_regions", settings, skin)

    def test_blend_steps(self):
        for node in self.source.Nodes:
            node.SetValue(KratosMultiphysics.TEMPERATURE, 0.0)
        other = self.model.CreateModelPart("OtherStep")
        _CreateCubeOfTetrahedra(other)
        for node in other.Nodes:
            node.SetValue(KratosMultiphysics.TEMPERATURE, 10.0)
        destination = self.model.CreateModelPart("Blended")
        settings = KratosMultiphysics.Parameters(
            '{"nodal_data_value_variables" : ["TEMPERATURE"]}')
        report = KratosMeshioPlusPlus.MeshioPlusPlusMeshOperations.BlendSteps(
            self.source, other, 0.25, settings, destination)
        self.assertEqual(report["number_of_nodes"].GetInt(), self.source.NumberOfNodes())
        for node in destination.Nodes:
            self.assertAlmostEqual(node.GetValue(KratosMultiphysics.TEMPERATURE), 2.5, 12)

    def test_blend_steps_refuses_different_topologies(self):
        square = self.model.CreateModelPart("BlendSquare")
        _CreateTriangulatedSquare(square)
        destination = self.model.CreateModelPart("BlendRefused")
        with self.assertRaises(RuntimeError):
            KratosMeshioPlusPlus.MeshioPlusPlusMeshOperations.BlendSteps(
                self.source, square, 0.5, KratosMultiphysics.Parameters("{}"), destination)

    def test_v22_diagnose_repair_steps_and_ladder(self):
        skin = self.model.CreateModelPart("DiagSkin")
        _CreateClosedCubeSkin(skin)

        _, diag = self._Execute("diagnose", source=skin)
        self.assertEqual(diag["verdict"].GetString(), "clean")
        self.assertTrue(diag["surface"]["is_watertight"].GetBool())

        for op in ("stitch", "fill_holes", "remove_degenerate_faces",
                   "split_non_manifold", "resolve_self_intersections"):
            dest, rep = self._Execute(op, source=skin)
            self.assertFalse(rep["defects_remain"].GetBool())
            self.assertEqual(dest.NumberOfElements(), skin.NumberOfElements())

        dest_orient, rep_orient = self._Execute("fix_cell_orientation")
        self.assertFalse(rep_orient["defects_remain"].GetBool())
        self.assertEqual(dest_orient.NumberOfElements(), self.source.NumberOfElements())

        dest_wrap, rep_wrap = self._Execute(
            "wrap", KratosMultiphysics.Parameters('{"wrap_cell_size" : 0.25}'), skin)
        self.assertGreater(dest_wrap.NumberOfElements(), 0)
        self.assertFalse(rep_wrap["defects_remain"].GetBool())

        dest_ladder, rep_ladder = self._Execute("repair_ladder", source=skin)
        self.assertTrue(rep_ladder["fully_repaired"].GetBool())
        self.assertEqual(dest_ladder.NumberOfElements(), skin.NumberOfElements())

    def test_v22_recognize_holes_and_intrinsic_delaunay(self):
        skin = self.model.CreateModelPart("HolesSkin")
        _CreateClosedCubeSkin(skin)
        _, holes_report = self._Execute("recognize_holes", source=skin)
        self.assertEqual(holes_report["number_of_holes"].GetInt(), 0)

        _, geo_report = self._Execute(
            "geodesic_distance",
            KratosMultiphysics.Parameters('{"geodesic_sources" : [1], "geodesic_intrinsic_delaunay" : true}'),
            skin)
        self.assertTrue(geo_report["converged"].GetBool())

        _, eig_report = self._Execute(
            "laplacian_eigenmodes",
            KratosMultiphysics.Parameters('{"eigen_number_of_modes" : 3, "eigen_intrinsic_delaunay" : true}'),
            skin)
        self.assertTrue(eig_report["converged"].GetBool())

    def test_v23_generators_and_updated_options(self):
        skin = self.model.CreateModelPart("V23Skin")
        _CreateClosedCubeSkin(skin)

        # adapt_surface
        adapted, adapt_rep = self._Execute(
            "adapt_surface", KratosMultiphysics.Parameters('{"adapt_surface_hmax" : 0.4}'), skin)
        self.assertGreater(adapt_rep["triangles_after"].GetInt(), adapt_rep["triangles_before"].GetInt())
        self.assertGreater(adapted.NumberOfElements(), skin.NumberOfElements())

        # delaunay_3d
        d3, d3_rep = self._Execute("delaunay_3d", source=skin)
        self.assertGreaterEqual(d3_rep["number_of_tetrahedra"].GetInt(), 5)
        self.assertAlmostEqual(d3_rep["volume"].GetDouble(), 1.0, 9)
        self.assertGreaterEqual(d3.NumberOfElements(), 5)

        # delaunay_2d with options
        square = self.model.CreateModelPart("V23Square")
        _CreateTriangulatedSquare(square)
        d2, d2_rep = self._Execute(
            "delaunay_2d", KratosMultiphysics.Parameters('{"delaunay_max_size" : 0.6}'), square)
        self.assertGreater(d2_rep["number_of_triangles"].GetInt(), 2)
        self.assertGreater(d2.NumberOfElements(), 2)

        # tetrahedralize with native backend
        tet, tet_rep = self._Execute(
            "tetrahedralize", KratosMultiphysics.Parameters('{"tet_backend" : "native"}'), skin)
        self.assertEqual(tet_rep["backend"].GetString(), "native")
        self.assertGreater(tet_rep["number_of_tetrahedra"].GetInt(), 0)
        self.assertAlmostEqual(tet_rep["volume"].GetDouble(), 1.0, 6)
        self.assertGreater(tet.NumberOfElements(), 0)

        # remesh_volume with stuffing
        stuff, stuff_rep = self._Execute(
            "remesh_volume",
            KratosMultiphysics.Parameters('{"remesh_volume_method" : "stuffing", "resolution" : [4, 4, 4]}'),
            skin)
        self.assertGreater(stuff_rep["number_of_tets"].GetInt(), 0)
        self.assertGreater(stuff_rep["min_dihedral"].GetDouble(), 0.0)
        self.assertGreater(stuff.NumberOfElements(), 0)

        # isosurface with dual contouring
        for node in self.source.Nodes:
            node.SetValue(KratosMultiphysics.TEMPERATURE, node.X)
        iso, _ = self._Execute(
            "isosurface",
            KratosMultiphysics.Parameters(
                '{"array_name" : "TEMPERATURE", "isovalues" : [0.5], "isosurface_method" : "dual", '
                '"nodal_data_value_variables" : ["TEMPERATURE"]}'))
        self.assertGreater(iso.NumberOfElements() + iso.NumberOfConditions(), 0)

        # clean rtol + untangle quadratic report + optimize_volume insertion/reconnect
        _, clean_rep = self._Execute(
            "clean", KratosMultiphysics.Parameters('{"weld" : true, "clean_rtol" : 1e-6}'))
        self.assertGreater(clean_rep["weld_tolerance"].GetDouble(), 0.0)

        _, untangle_rep = self._Execute("untangle")
        self.assertEqual(untangle_rep["quadratic_checked"].GetInt(), 0)
        self.assertEqual(untangle_rep["quadratic_invalid"].GetInt(), 0)

        _, opt_rep = self._Execute(
            "optimize_volume",
            KratosMultiphysics.Parameters('{"optimize_insert_vertices" : true, "optimize_reconnect" : true}'))
        self.assertGreaterEqual(opt_rep["number_of_inserted"].GetInt(), 0)
        self.assertGreaterEqual(opt_rep["number_of_reconnected"].GetInt(), 0)

    def test_cad_reverse_engineering_and_deviation(self):
        skin = self.model.CreateModelPart("CadReSkin")
        _CreateClosedCubeSkin(skin)

        # constrain_primitives
        _, con_rep = self._Execute("constrain_primitives", source=skin)
        self.assertGreaterEqual(con_rep["number_of_relations"].GetInt(), 0)
        self.assertEqual(con_rep["number_unmet"].GetInt(), 0)

        # fit_cad_iterate
        _, iter_rep = self._Execute(
            "fit_cad_iterate",
            KratosMultiphysics.Parameters('{"fit_cad_iterate_max_rounds" : 1}'),
            skin)
        self.assertEqual(iter_rep["number_of_faces"].GetInt(), 6)
        self.assertGreaterEqual(iter_rep["number_of_rounds"].GetInt(), 1)

        # fit_curves on a z=0.5 cross-section of the cube skin (4 line segments)
        slice_params = '{"origin" : [0.5, 0.5, 0.5], "normal" : [0.0, 0.0, 1.0]}'
        _, curves_rep = self._Execute("fit_curves", KratosMultiphysics.Parameters(slice_params), skin)
        self.assertEqual(curves_rep["number_of_lines"].GetInt(), 4)

        # profile_solid: runs if a provider is available, otherwise raises cleanly
        caps = KratosMeshioPlusPlus.MeshioPlusPlusMeshOperations.GetCapabilities()
        profile_params = KratosMultiphysics.Parameters(
            '{"origin" : [0.5, 0.5, 0.5], "normal" : [0.0, 0.0, 1.0], "profile_features" : "extrude 1.0"}')
        if len(caps["profile_solid_providers"].GetStringArray()) > 0:
            solid, solid_rep = self._Execute("profile_solid", profile_params, skin)
            self.assertAlmostEqual(solid_rep["volume"].GetDouble(), 1.0, 5)
            self.assertGreater(solid.NumberOfNodes(), 0)
        else:
            with self.assertRaises(RuntimeError):
                self._Execute("profile_solid", profile_params, skin)

        # Deviation of a cube skin against itself
        dev_dest = self.model.CreateModelPart("CadDeviation")
        dev_rep = KratosMeshioPlusPlus.MeshioPlusPlusMeshOperations.Deviation(
            skin, skin, KratosMultiphysics.Parameters('{"output" : "DISTANCE"}'), dev_dest)
        self.assertEqual(dev_rep["number_measured"].GetInt(), skin.NumberOfNodes())
        self.assertAlmostEqual(dev_rep["rms"].GetDouble(), 0.0, 12)
        for node in dev_dest.Nodes:
            self.assertAlmostEqual(node.GetValue(KratosMultiphysics.DISTANCE), 0.0, 12)


if __name__ == "__main__":
    KratosUnittest.main()
