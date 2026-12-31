# Import necessary modules from KratosMultiphysics
import KratosMultiphysics
import KratosMultiphysics.MeshioPlusPlusApplication as KratosMeshioPlusPlus
import KratosMultiphysics.KratosUnittest as KratosUnittest
import KratosMultiphysics.kratos_utilities as kratos_utils

# Import the pathlib and tempfile modules
from pathlib import Path
import tempfile

def _PopulateModelPart(model_part):
    """Creates 5 nodes, 2 tetrahedra elements and 1 triangle condition."""
    props = model_part.CreateNewProperties(1)
    model_part.CreateNewNode(1, 0.0, 0.0, 0.0)
    model_part.CreateNewNode(2, 1.0, 0.0, 0.0)
    model_part.CreateNewNode(3, 0.0, 1.0, 0.0)
    model_part.CreateNewNode(4, 0.0, 0.0, 1.0)
    model_part.CreateNewNode(5, 1.0, 1.0, 1.0)
    model_part.CreateNewElement("Element3D4N", 1, [1, 2, 3, 4], props)
    model_part.CreateNewElement("Element3D4N", 2, [2, 3, 4, 5], props)
    model_part.CreateNewCondition("SurfaceCondition3D3N", 1, [1, 2, 3], props)

def _PopulateClosedTetrahedronSkin(model_part):
    """The closed, outward-wound triangular skin of a tetrahedron."""
    props = model_part.CreateNewProperties(1)
    model_part.CreateNewNode(1, 0.0, 0.0, 0.0)
    model_part.CreateNewNode(2, 1.0, 0.0, 0.0)
    model_part.CreateNewNode(3, 0.0, 1.0, 0.0)
    model_part.CreateNewNode(4, 0.0, 0.0, 1.0)
    for i, nodes in enumerate([[1, 3, 2], [1, 2, 4], [2, 3, 4], [3, 1, 4]]):
        model_part.CreateNewElement("Element2D3N", i + 1, nodes, props)

class TestMeshioPlusPlusIO(KratosUnittest.TestCase):
    """Tests for the meshio++-based multi-format IO."""

    def setUp(self):
        self.model = KratosMultiphysics.Model()

    def testLengthUnitIsStatedOnWriteAndReportedOnRead(self):
        # meshio++ v18.1.0 records a mesh's length unit (metres per unit) for the formats that
        # carry one: a Radioss deck names it in /BEGIN. The field data name is colon-namespaced
        # and never reaches the model part, hence GetLengthUnit()
        single_file = '{"time_series" : "single_file"%s}'
        model_part = self.model.CreateModelPart("Unit")
        _PopulateModelPart(model_part)
        with tempfile.TemporaryDirectory() as temp_dir:
            for unit in (0.001, 0.0254):
                path = str(Path(temp_dir) / "unit.rad")
                settings = KratosMultiphysics.Parameters(single_file % (', "length_unit" : %s' % unit))
                KratosMeshioPlusPlus.MeshioPlusPlusIO(path, settings).WriteModelPart(model_part)
                reader = KratosMeshioPlusPlus.MeshioPlusPlusIO(path)
                reader.ReadModelPart(self.model.CreateModelPart("UnitRead%d" % round(unit * 10000)))
                self.assertAlmostEqual(reader.GetLengthUnit(), unit, 12)

            # No unit stated, none read back
            path = str(Path(temp_dir) / "none.vtu")
            KratosMeshioPlusPlus.MeshioPlusPlusIO(path, KratosMultiphysics.Parameters(single_file % "")).WriteModelPart(model_part)
            reader = KratosMeshioPlusPlus.MeshioPlusPlusIO(path)
            self.assertEqual(reader.GetLengthUnit(), 0.0)
            reader.ReadModelPart(self.model.CreateModelPart("NoUnitRead"))
            self.assertEqual(reader.GetLengthUnit(), 0.0)

        with self.assertRaisesRegex(RuntimeError, "length_unit"):
            with tempfile.TemporaryDirectory() as temp_dir:
                settings = KratosMultiphysics.Parameters(single_file % ', "length_unit" : -1.0')
                KratosMeshioPlusPlus.MeshioPlusPlusIO(str(Path(temp_dir) / "bad.vtu"), settings).WriteModelPart(model_part)

    def testCompressedFilesAreReadTransparently(self):
        # meshio++ v18.1.0 strips the compression suffix to infer the format, decompresses to a
        # private temporary file and reads that
        import bz2
        import gzip
        model_part = self.model.CreateModelPart("ToCompress")
        _PopulateModelPart(model_part)
        single_file = KratosMultiphysics.Parameters('{"time_series" : "single_file"}')
        with tempfile.TemporaryDirectory() as temp_dir:
            plain = Path(temp_dir) / "mesh.vtu"
            KratosMeshioPlusPlus.MeshioPlusPlusIO(str(plain), single_file).WriteModelPart(model_part)
            for suffix, opener in ((".gz", gzip.open), (".bz2", bz2.open)):
                compressed = Path(temp_dir) / ("mesh.vtu" + suffix)
                with opener(compressed, "wb") as out:
                    out.write(plain.read_bytes())
                read_back = self.model.CreateModelPart("Compressed" + suffix.strip("."))
                try:
                    KratosMeshioPlusPlus.MeshioPlusPlusIO(str(compressed)).ReadModelPart(read_back)
                except RuntimeError as error:
                    # A codec the meshio++ build lacks is named in the error
                    self.assertIn("MESHIOPLUSPLUS_WITH_", str(error))
                    self.assertNotEqual(suffix, ".gz")
                    continue
                self.assertEqual(read_back.NumberOfNodes(), model_part.NumberOfNodes())
                self.assertEqual(read_back.NumberOfElements(), model_part.NumberOfElements())
                self.assertEqual(read_back.NumberOfConditions(), model_part.NumberOfConditions())

    @KratosUnittest.skipUnless(kratos_utils.CheckIfApplicationsAvailable("StructuralMechanicsApplication"),
                               "StructuralMechanicsApplication is not compiled")
    def testStructuralLoadConditionsRoundTrip(self):
        # The point, line and surface load conditions of StructuralMechanicsApplication map to
        # meshio++ cell types since v17.9.0; before, a model part holding them could not be written.
        import KratosMultiphysics.StructuralMechanicsApplication  # registers the conditions
        model_part = self.model.CreateModelPart("Loads")
        _PopulateModelPart(model_part)
        model_part.RemoveConditionFromAllLevels(1)
        model_part.CreateNewNode(6, 1.0, 0.0, -1.0)
        model_part.CreateNewNode(7, 0.0, 0.0, -1.0)
        props = model_part.GetProperties(1)
        model_part.CreateNewCondition("PointLoadCondition3D1N", 1, [5], props)
        model_part.CreateNewCondition("LineLoadCondition3D2N", 2, [1, 2], props)
        model_part.CreateNewCondition("SurfaceLoadCondition3D3N", 3, [1, 2, 3], props)
        model_part.CreateNewCondition("SurfaceLoadCondition3D4N", 4, [1, 2, 6, 7], props)

        single_file = KratosMultiphysics.Parameters('{"time_series" : "single_file"}')
        with tempfile.TemporaryDirectory() as temp_dir:
            # mdpa keeps the registered names
            mdpa = str(Path(temp_dir) / "loads.mdpa")
            KratosMeshioPlusPlus.MeshioPlusPlusIO(mdpa, single_file).WriteModelPart(model_part)
            deck = Path(mdpa).read_text()
            for name in ("PointLoadCondition3D1N", "LineLoadCondition3D2N",
                         "SurfaceLoadCondition3D3N", "SurfaceLoadCondition3D4N"):
                self.assertIn("Begin Conditions " + name, deck)
            from_mdpa = self.model.CreateModelPart("LoadsFromMdpa")
            KratosMeshioPlusPlus.MeshioPlusPlusIO(mdpa).ReadModelPart(from_mdpa)
            self.assertEqual(from_mdpa.NumberOfConditions(), 4)
            self.assertEqual(from_mdpa.NumberOfElements(), 2)

            # vtu keeps the cell types: one vertex, line, triangle and quad condition
            vtu = str(Path(temp_dir) / "loads.vtu")
            KratosMeshioPlusPlus.MeshioPlusPlusIO(vtu, single_file).WriteModelPart(model_part)
            from_vtu = self.model.CreateModelPart("LoadsFromVtu")
            KratosMeshioPlusPlus.MeshioPlusPlusIO(vtu).ReadModelPart(from_vtu)
            self.assertEqual(from_vtu.NumberOfConditions(), 4)
            self.assertEqual(sorted(len(c.GetNodes()) for c in from_vtu.Conditions), [1, 2, 3, 4])

        # ... and an operation carries them through
        destination = self.model.CreateModelPart("LoadsCleaned")
        settings = KratosMultiphysics.Parameters('{"operation" : "clean"}')
        KratosMeshioPlusPlus.MeshioPlusPlusMeshOperations.Execute(model_part, settings, destination)
        self.assertEqual(destination.NumberOfConditions(), 4)

    def testFormatIntrospection(self):
        supported = KratosMeshioPlusPlus.MeshioPlusPlusIO.GetSupportedFormats()
        for name in ("vtu", "vtk", "gmsh", "stl", "obj", "xdmf", "ensight", "vtp", "triangle"):
            self.assertIn(name, supported)

        read_formats = KratosMeshioPlusPlus.MeshioPlusPlusIO.GetSupportedReadFormats()
        write_formats = KratosMeshioPlusPlus.MeshioPlusPlusIO.GetSupportedWriteFormats()
        # openfoam round-trips since meshio++ v9.20.0 added the polyMesh writer; it was
        # read-only before, so both directions are pinned.
        self.assertIn("openfoam", read_formats)
        self.assertIn("openfoam", write_formats)
        self.assertIn("gid", read_formats)
        self.assertIn("gid", write_formats)
        for name in ("svg", "tikz"):              # readable since meshio++ v16.39.0
            self.assertIn(name, write_formats)
            self.assertIn(name, read_formats)

    def testFormatEnum(self):
        Format = KratosMeshioPlusPlus.MeshioPlusPlusIO.Format
        self.assertEqual(KratosMeshioPlusPlus.MeshioPlusPlusIO.FormatFromString("vtu"), Format.VTU)
        self.assertEqual(KratosMeshioPlusPlus.MeshioPlusPlusIO.FormatFromString("auto"), Format.AUTOMATIC)
        self.assertEqual(KratosMeshioPlusPlus.MeshioPlusPlusIO.FormatFromString("ensight"), Format.ENSIGHT)
        self.assertEqual(KratosMeshioPlusPlus.MeshioPlusPlusIO.FormatFromString("vtp"), Format.VTP)
        self.assertEqual(KratosMeshioPlusPlus.MeshioPlusPlusIO.FormatFromString("triangle"), Format.TRIANGLE)
        self.assertEqual(KratosMeshioPlusPlus.MeshioPlusPlusIO.FormatName(Format.GMSH), "gmsh")
        self.assertEqual(KratosMeshioPlusPlus.MeshioPlusPlusIO.FormatName(Format.SVG), "svg")
        self.assertEqual(KratosMeshioPlusPlus.MeshioPlusPlusIO.FormatName(Format.TIKZ), "tikz")
        self.assertEqual(KratosMeshioPlusPlus.MeshioPlusPlusIO.ResolveFormat("some_mesh.vtu"), Format.VTU)
        self.assertEqual(KratosMeshioPlusPlus.MeshioPlusPlusIO.ResolveFormat("some_mesh.case"), Format.ENSIGHT)
        self.assertEqual(KratosMeshioPlusPlus.MeshioPlusPlusIO.ResolveFormat("some_mesh.vtp"), Format.VTP)
        # GiD's compound extension has to beat ".msh"'s own entry, which is gmsh.
        self.assertEqual(KratosMeshioPlusPlus.MeshioPlusPlusIO.FormatFromString("gid"), Format.GID)
        self.assertEqual(KratosMeshioPlusPlus.MeshioPlusPlusIO.FormatName(Format.GID), "gid")
        self.assertEqual(KratosMeshioPlusPlus.MeshioPlusPlusIO.ResolveFormat("results.post.msh"), Format.GID)
        self.assertEqual(KratosMeshioPlusPlus.MeshioPlusPlusIO.ResolveFormat("results.msh"), Format.GMSH)
        self.assertTrue(KratosMeshioPlusPlus.MeshioPlusPlusIO.IsFormatAvailable(Format.VTU))
        with self.assertRaisesRegex(RuntimeError, "Unknown format"):
            KratosMeshioPlusPlus.MeshioPlusPlusIO.FormatFromString("not_a_format")

        # vti/vts/vtr/vtm/vtpd (VTK XML structured/multiblock/partitioned family)
        for name, format_value in (("vti", Format.VTI), ("vts", Format.VTS),
                                   ("vtr", Format.VTR), ("vtm", Format.VTM),
                                   ("vtpd", Format.VTPD)):
            self.assertEqual(KratosMeshioPlusPlus.MeshioPlusPlusIO.FormatFromString(name), format_value)
            self.assertEqual(KratosMeshioPlusPlus.MeshioPlusPlusIO.FormatName(format_value), name)
        self.assertEqual(KratosMeshioPlusPlus.MeshioPlusPlusIO.ResolveFormat("mesh.vtm"), Format.VTM)
        self.assertEqual(KratosMeshioPlusPlus.MeshioPlusPlusIO.ResolveFormat("mesh.vtpd"), Format.VTPD)
        self.assertEqual(KratosMeshioPlusPlus.MeshioPlusPlusIO.FormatFromString("dxf"), Format.DXF)
        self.assertEqual(KratosMeshioPlusPlus.MeshioPlusPlusIO.ResolveFormat("sketch.dxf"), Format.DXF)
        self.assertEqual(KratosMeshioPlusPlus.MeshioPlusPlusIO.FormatFromString("openscad"), Format.OPENSCAD)
        self.assertEqual(KratosMeshioPlusPlus.MeshioPlusPlusIO.ResolveFormat("part.scad"), Format.OPENSCAD)

    def testWriteReadRoundTripVtu(self):
        self._RunWriteReadRoundTrip(".vtu")

    def testWriteReadRoundTripGmsh(self):
        self._RunWriteReadRoundTrip(".msh")

    def testWriteReadRoundTripVti(self):
        self._RunLatticeWriteReadRoundTrip(".vti")

    def testWriteReadRoundTripVts(self):
        self._RunLatticeWriteReadRoundTrip(".vts")

    def testWriteReadRoundTripVtr(self):
        self._RunLatticeWriteReadRoundTrip(".vtr")

    def testWriteReadRoundTripVtm(self):
        # vtm (MultiBlock) writes one .vtu piece PER CELL BLOCK, each independently pruned to
        # its own referenced points and merged back with no welding - a mesh with more than one
        # block (_PopulateModelPart's tetrahedra elements plus triangle condition) would
        # duplicate the points the two blocks share, so this uses a single-block
        # (tetrahedra-only) mesh instead, for which counts are preserved exactly.
        write_model_part = self.model.CreateModelPart("write_vtm")
        read_model_part = self.model.CreateModelPart("read_vtm")
        properties = write_model_part.CreateNewProperties(1)
        write_model_part.CreateNewNode(1, 0.0, 0.0, 0.0)
        write_model_part.CreateNewNode(2, 1.0, 0.0, 0.0)
        write_model_part.CreateNewNode(3, 0.0, 1.0, 0.0)
        write_model_part.CreateNewNode(4, 0.0, 0.0, 1.0)
        write_model_part.CreateNewNode(5, 1.0, 1.0, 1.0)
        write_model_part.CreateNewElement("Element3D4N", 1, [1, 2, 3, 4], properties)
        write_model_part.CreateNewElement("Element3D4N", 2, [2, 3, 4, 5], properties)

        with tempfile.TemporaryDirectory() as temp_dir:
            file_name = str(Path(temp_dir) / "round_trip.vtm")
            write_settings = KratosMultiphysics.Parameters("""{"time_series" : "single_file"}""")
            KratosMeshioPlusPlus.MeshioPlusPlusIO(file_name, write_settings).WriteModelPart(write_model_part)
            KratosMeshioPlusPlus.MeshioPlusPlusIO(file_name).ReadModelPart(read_model_part)

        self.assertEqual(write_model_part.NumberOfNodes(), read_model_part.NumberOfNodes())
        self.assertEqual(write_model_part.NumberOfElements(), read_model_part.NumberOfElements())

    def testWriteReadRoundTripVtpd(self):
        """vtpd (VTK XML PartitionedDataSet, meshio++ v22.0.0) round-trip."""
        write_model_part = self.model.CreateModelPart("write_vtpd")
        read_model_part = self.model.CreateModelPart("read_vtpd")
        properties = write_model_part.CreateNewProperties(1)
        write_model_part.CreateNewNode(1, 0.0, 0.0, 0.0)
        write_model_part.CreateNewNode(2, 1.0, 0.0, 0.0)
        write_model_part.CreateNewNode(3, 0.0, 1.0, 0.0)
        write_model_part.CreateNewNode(4, 0.0, 0.0, 1.0)
        write_model_part.CreateNewNode(5, 1.0, 1.0, 1.0)
        write_model_part.CreateNewElement("Element3D4N", 1, [1, 2, 3, 4], properties)
        write_model_part.CreateNewElement("Element3D4N", 2, [2, 3, 4, 5], properties)

        with tempfile.TemporaryDirectory() as temp_dir:
            file_name = str(Path(temp_dir) / "round_trip.vtpd")
            write_settings = KratosMultiphysics.Parameters("""{"time_series" : "single_file"}""")
            KratosMeshioPlusPlus.MeshioPlusPlusIO(file_name, write_settings).WriteModelPart(write_model_part)
            KratosMeshioPlusPlus.MeshioPlusPlusIO(file_name).ReadModelPart(read_model_part)

        self.assertEqual(write_model_part.NumberOfNodes(), read_model_part.NumberOfNodes())
        self.assertEqual(write_model_part.NumberOfElements(), read_model_part.NumberOfElements())

    def testWriteReadRoundTripVtp(self):
        """vtp is a surface (PolyData) format: round trip a triangle mesh."""
        write_model_part = self.model.CreateModelPart("write_vtp")
        read_model_part = self.model.CreateModelPart("read_vtp")
        props = write_model_part.CreateNewProperties(1)
        write_model_part.CreateNewNode(1, 0.0, 0.0, 0.0)
        write_model_part.CreateNewNode(2, 1.0, 0.0, 0.0)
        write_model_part.CreateNewNode(3, 1.0, 1.0, 0.0)
        write_model_part.CreateNewNode(4, 0.0, 1.0, 0.0)
        write_model_part.CreateNewElement("Element2D3N", 1, [1, 2, 3], props)
        write_model_part.CreateNewElement("Element2D3N", 2, [1, 3, 4], props)

        with tempfile.TemporaryDirectory() as temp_dir:
            file_name = str(Path(temp_dir) / "round_trip.vtp")
            write_settings = KratosMultiphysics.Parameters("""{"time_series" : "single_file"}""")
            KratosMeshioPlusPlus.MeshioPlusPlusIO(file_name, write_settings).WriteModelPart(write_model_part)
            KratosMeshioPlusPlus.MeshioPlusPlusIO(file_name).ReadModelPart(read_model_part)

        self.assertEqual(write_model_part.NumberOfNodes(), read_model_part.NumberOfNodes())
        self.assertEqual(write_model_part.NumberOfElements(), read_model_part.NumberOfElements())

    def testWriteReadRoundTripEnsight(self):
        """EnSight writes a .case file plus a sibling .geo file."""
        write_model_part = self.model.CreateModelPart("write_ensight")
        read_model_part = self.model.CreateModelPart("read_ensight")
        _PopulateModelPart(write_model_part)

        with tempfile.TemporaryDirectory() as temp_dir:
            file_name = str(Path(temp_dir) / "round_trip.case")
            write_settings = KratosMultiphysics.Parameters("""{"time_series" : "single_file"}""")
            KratosMeshioPlusPlus.MeshioPlusPlusIO(file_name, write_settings).WriteModelPart(write_model_part)
            self.assertTrue((Path(temp_dir) / "round_trip.geo").exists())
            KratosMeshioPlusPlus.MeshioPlusPlusIO(file_name).ReadModelPart(read_model_part)

        self.assertEqual(write_model_part.NumberOfNodes(), read_model_part.NumberOfNodes())
        self.assertEqual(write_model_part.NumberOfElements(), read_model_part.NumberOfElements())
        self.assertEqual(write_model_part.NumberOfConditions(), read_model_part.NumberOfConditions())

    def testStlSkinOfVolumeMesh(self):
        """STL writes the boundary skin of a volume mesh by default ("skin" opts out)."""
        model_part = self.model.CreateModelPart("skin_write")
        _PopulateModelPart(model_part)  # 2 tetrahedra sharing a face: 6 skin triangles

        with tempfile.TemporaryDirectory() as temp_dir:
            file_name = str(Path(temp_dir) / "skin.stl")

            settings = KratosMultiphysics.Parameters("""{"time_series" : "single_file"}""")
            KratosMeshioPlusPlus.MeshioPlusPlusIO(file_name, settings).WriteModelPart(model_part)
            read_skin = self.model.CreateModelPart("skin_read")
            KratosMeshioPlusPlus.MeshioPlusPlusIO(file_name).ReadModelPart(read_skin)
            self.assertEqual(read_skin.NumberOfElements(), 6)

            settings = KratosMultiphysics.Parameters("""{"time_series" : "single_file", "skin" : false}""")
            KratosMeshioPlusPlus.MeshioPlusPlusIO(file_name, settings).WriteModelPart(model_part)
            read_no_skin = self.model.CreateModelPart("no_skin_read")
            KratosMeshioPlusPlus.MeshioPlusPlusIO(file_name).ReadModelPart(read_no_skin)
            self.assertEqual(read_no_skin.NumberOfElements(), 1)  # only the existing triangle condition

    def testWriteReadRoundTripMed(self):
        Format = KratosMeshioPlusPlus.MeshioPlusPlusIO.Format
        if not KratosMeshioPlusPlus.MeshioPlusPlusIO.IsFormatAvailable(Format.MED):
            self.skipTest("med requires an HDF5-enabled build")
        self._RunWriteReadRoundTrip(".med")

    def _RunWriteReadRoundTrip(self, extension):
        write_model_part = self.model.CreateModelPart("write" + extension.replace(".", "_"))
        read_model_part = self.model.CreateModelPart("read" + extension.replace(".", "_"))
        _PopulateModelPart(write_model_part)

        with tempfile.TemporaryDirectory() as temp_dir:
            file_name = str(Path(temp_dir) / ("round_trip" + extension))
            write_settings = KratosMultiphysics.Parameters("""{"time_series" : "single_file"}""")
            KratosMeshioPlusPlus.MeshioPlusPlusIO(file_name, write_settings).WriteModelPart(write_model_part)
            KratosMeshioPlusPlus.MeshioPlusPlusIO(file_name).ReadModelPart(read_model_part)

        self.assertEqual(write_model_part.NumberOfNodes(), read_model_part.NumberOfNodes())
        self.assertEqual(write_model_part.NumberOfElements(), read_model_part.NumberOfElements())
        self.assertEqual(write_model_part.NumberOfConditions(), read_model_part.NumberOfConditions())
        for node_write, node_read in zip(write_model_part.Nodes, read_model_part.Nodes):
            self.assertAlmostEqual(node_write.X, node_read.X, 12)
            self.assertAlmostEqual(node_write.Y, node_read.Y, 12)
            self.assertAlmostEqual(node_write.Z, node_read.Z, 12)

    def _RunLatticeWriteReadRoundTrip(self, extension):
        # vti/vts/vtr all need a uniform lattice to write: Grid is the one generator that
        # always produces one.
        write_model_part = self.model.CreateModelPart("write" + extension.replace(".", "_"))
        read_model_part = self.model.CreateModelPart("read" + extension.replace(".", "_"))
        grid_settings = KratosMultiphysics.Parameters("""{
            "dims" : [2, 2, 2], "origin" : [0.0, 0.0, 0.0], "spacing" : [1.0, 1.0, 1.0]
        }""")
        KratosMeshioPlusPlus.MeshioPlusPlusMeshOperations.Grid(grid_settings, write_model_part)

        with tempfile.TemporaryDirectory() as temp_dir:
            file_name = str(Path(temp_dir) / ("round_trip" + extension))
            write_settings = KratosMultiphysics.Parameters("""{"time_series" : "single_file"}""")
            KratosMeshioPlusPlus.MeshioPlusPlusIO(file_name, write_settings).WriteModelPart(write_model_part)
            KratosMeshioPlusPlus.MeshioPlusPlusIO(file_name).ReadModelPart(read_model_part)

        self.assertEqual(write_model_part.NumberOfNodes(), read_model_part.NumberOfNodes())
        self.assertEqual(write_model_part.NumberOfElements(), read_model_part.NumberOfElements())

    def testXdmfTimeSeries(self):
        model_part = self.model.CreateModelPart("transient")
        model_part.AddNodalSolutionStepVariable(KratosMultiphysics.TEMPERATURE)
        _PopulateModelPart(model_part)

        settings = KratosMultiphysics.Parameters("""{
            "output_control_type"                : "time",
            "xdmf_data_format"                   : "XML",
            "nodal_solution_step_data_variables" : ["TEMPERATURE"]
        }""")

        with tempfile.TemporaryDirectory() as temp_dir:
            file_name = str(Path(temp_dir) / "transient.xdmf")
            meshio_io = KratosMeshioPlusPlus.MeshioPlusPlusIO(file_name, settings.Clone())
            for step in range(1, 4):
                model_part.ProcessInfo[KratosMultiphysics.TIME] = 0.1 * step
                for node in model_part.Nodes:
                    node.SetSolutionStepValue(KratosMultiphysics.TEMPERATURE, step * node.Id)
                meshio_io.WriteModelPart(model_part)

            with open(file_name) as xdmf_file:
                content = xdmf_file.read()
            self.assertEqual(content.count("<Time Value="), 3)
            self.assertEqual(content.count('Name="mesh"'), 1)
            self.assertEqual(content.count('Name="TEMPERATURE"'), 3)

            # A new IO on the same file extends the existing time series
            appending_io = KratosMeshioPlusPlus.MeshioPlusPlusIO(file_name, settings.Clone())
            model_part.ProcessInfo[KratosMultiphysics.TIME] = 0.4
            appending_io.WriteModelPart(model_part)

            with open(file_name) as xdmf_file:
                content = xdmf_file.read()
            self.assertEqual(content.count("<Time Value="), 4)
            self.assertEqual(content.count('Name="mesh"'), 1)

            # Release the series before the temporary directory is removed: a live writer
            # finalizes on destruction and would recreate the file underneath it.
            meshio_io.CloseOutput()
            appending_io.CloseOutput()

    def testMdpaPropertiesRoundTrip(self):
        """Material data survives Kratos -> .mdpa -> Kratos, values included."""
        write_model_part = self.model.CreateModelPart("props_write")
        _PopulateModelPart(write_model_part)
        props = write_model_part.GetProperties()[1]
        props.SetValue(KratosMultiphysics.DENSITY, 7850.0)
        props.SetValue(KratosMultiphysics.DOMAIN_SIZE, 3)
        props.SetValue(KratosMultiphysics.VOLUME_ACCELERATION, [0.0, 0.0, -9.81])

        settings = KratosMultiphysics.Parameters("""{"time_series" : "single_file"}""")

        with tempfile.TemporaryDirectory() as temp_dir:
            file_name = str(Path(temp_dir) / "materials.mdpa")
            KratosMeshioPlusPlus.MeshioPlusPlusIO(file_name, settings.Clone()).WriteModelPart(write_model_part)

            read_model_part = self.model.CreateModelPart("props_read")
            KratosMeshioPlusPlus.MeshioPlusPlusIO(file_name).ReadModelPart(read_model_part)

            self.assertTrue(read_model_part.HasProperties(1))
            read_props = read_model_part.GetProperties()[1]
            self.assertAlmostEqual(read_props.GetValue(KratosMultiphysics.DENSITY), 7850.0)
            self.assertEqual(read_props.GetValue(KratosMultiphysics.DOMAIN_SIZE), 3)
            self.assertVectorAlmostEqual(
                read_props.GetValue(KratosMultiphysics.VOLUME_ACCELERATION), [0.0, 0.0, -9.81])

            # In .mdpa a "gmsh:physical" tag stores the properties id, not a physical
            # group, so it must not be turned into a sub model part.
            for sub_model_part in read_model_part.SubModelParts:
                self.assertFalse(sub_model_part.Name.startswith("gmsh_physical_"))

    def testCloseOutput(self):
        """CloseOutput() ends the series, so deleting the output really deletes it."""
        model_part = self.model.CreateModelPart("closing")
        _PopulateModelPart(model_part)

        settings = KratosMultiphysics.Parameters("""{"xdmf_data_format" : "XML"}""")

        with tempfile.TemporaryDirectory() as temp_dir:
            file_name = Path(temp_dir) / "closing.xdmf"
            meshio_io = KratosMeshioPlusPlus.MeshioPlusPlusIO(str(file_name), settings.Clone())
            meshio_io.WriteModelPart(model_part)
            meshio_io.WriteModelPart(model_part)
            meshio_io.CloseOutput()

            self.assertTrue(file_name.is_file())
            self.assertEqual(file_name.read_text().count("<Time Value="), 2)

            # The still-alive IO must not resurrect the deleted output, and a further write
            # starts a fresh series instead of appending to a stale one.
            kratos_utils.DeleteFileIfExisting(str(file_name))
            meshio_io.CloseOutput()  # idempotent
            self.assertFalse(file_name.is_file())

            meshio_io.WriteModelPart(model_part)
            meshio_io.CloseOutput()
            self.assertEqual(file_name.read_text().count("<Time Value="), 1)

    def testReadThroughPythonSolver(self):
        """The simulation-loop entry point: any meshio++ format as "input_type"."""
        from KratosMultiphysics.python_solver import PythonSolver

        write_model_part = self.model.CreateModelPart("solver_write")
        _PopulateModelPart(write_model_part)

        with tempfile.TemporaryDirectory() as temp_dir:
            file_name = str(Path(temp_dir) / "solver_input.vtu")
            write_settings = KratosMultiphysics.Parameters("""{"time_series" : "single_file"}""")
            KratosMeshioPlusPlus.MeshioPlusPlusIO(file_name, write_settings).WriteModelPart(write_model_part)

            for input_type in ("vtu", "meshio", "auto"):
                read_model_part = self.model.CreateModelPart("solver_read_" + input_type)
                solver = PythonSolver(self.model, KratosMultiphysics.Parameters("""{"echo_level" : 0}"""))
                import_settings = KratosMultiphysics.Parameters("""{
                    "input_type"     : "%s",
                    "input_filename" : "%s"
                }""" % (input_type, file_name.replace("\\", "/")))
                solver._ImportModelPart(read_model_part, import_settings)
                self.assertEqual(read_model_part.NumberOfNodes(), write_model_part.NumberOfNodes())
                self.assertEqual(read_model_part.NumberOfElements(), write_model_part.NumberOfElements())

    def testEntityType(self):
        write_model_part = self.model.CreateModelPart("entity_type_write")
        _PopulateModelPart(write_model_part)

        with tempfile.TemporaryDirectory() as temp_dir:
            file_name = str(Path(temp_dir) / "entity_type.vtu")
            settings = KratosMultiphysics.Parameters("""{
                "time_series" : "single_file",
                "entity_type" : "element"
            }""")
            KratosMeshioPlusPlus.MeshioPlusPlusIO(file_name, settings).WriteModelPart(write_model_part)
            read_model_part = self.model.CreateModelPart("entity_type_read")
            KratosMeshioPlusPlus.MeshioPlusPlusIO(file_name).ReadModelPart(read_model_part)
            self.assertEqual(read_model_part.NumberOfElements(), 2)   # only the tetrahedra were written
            self.assertEqual(read_model_part.NumberOfConditions(), 0)

    def testFileSeriesTimeValues(self):
        """GetNumberOfTimeSteps/GetTimeValues/GetTimeStepIndex must also detect a file
        series (every format but XDMF): mFileName itself is never written in that case."""
        model_part = self.model.CreateModelPart("series_write")
        _PopulateModelPart(model_part)

        with tempfile.TemporaryDirectory() as temp_dir:
            file_name = str(Path(temp_dir) / "series.vtu")
            for step in (1, 2, 5):
                model_part.ProcessInfo[KratosMultiphysics.STEP] = step
                KratosMeshioPlusPlus.MeshioPlusPlusIO(file_name).WriteModelPart(model_part)

            meshio_io = KratosMeshioPlusPlus.MeshioPlusPlusIO(file_name)
            self.assertEqual(meshio_io.GetNumberOfTimeSteps(), 3)
            self.assertVectorAlmostEqual(meshio_io.GetTimeValues(), [1.0, 2.0, 5.0])
            self.assertEqual(meshio_io.GetTimeStepIndex(2.0), 1)
            self.assertEqual(meshio_io.GetTimeStepIndex(3.0), -1)

    def testWriteIdsAndCellData(self):
        model_part = self.model.CreateModelPart("ids_write")
        _PopulateModelPart(model_part)
        for element in model_part.Elements:
            element.SetValue(KratosMultiphysics.PRESSURE, 2.0 * element.Id)

        with tempfile.TemporaryDirectory() as temp_dir:
            file_name = str(Path(temp_dir) / "ids.vtu")
            settings = KratosMultiphysics.Parameters("""{
                "time_series"                  : "single_file",
                "file_format"                  : "ascii",
                "write_ids"                    : true,
                "nodal_flags"                  : ["TO_ERASE"],
                "element_data_value_variables" : ["PRESSURE"]
            }""")
            KratosMeshioPlusPlus.MeshioPlusPlusIO(file_name, settings).WriteModelPart(model_part)
            with open(file_name) as vtu_file:
                content = vtu_file.read()
            for token in ("KRATOS_NODE_ID", "KRATOS_ELEMENT_ID", "PROPERTIES_ID", "TO_ERASE", "PRESSURE"):
                self.assertIn(token, content)
            self.assertIn('format="ascii"', content)  # the "file_format" override

    def testOutputSubModelParts(self):
        model_part = self.model.CreateModelPart("smp_write")
        _PopulateModelPart(model_part)
        volume = model_part.CreateSubModelPart("Volume")
        volume.AddNodes([1, 2, 3, 4, 5])
        volume.AddElements([1, 2])
        model_part.ProcessInfo[KratosMultiphysics.STEP] = 1

        with tempfile.TemporaryDirectory() as temp_dir:
            file_name = str(Path(temp_dir) / "smp.vtu")
            settings = KratosMultiphysics.Parameters("""{"output_sub_model_parts" : true}""")
            KratosMeshioPlusPlus.MeshioPlusPlusIO(file_name, settings).WriteModelPart(model_part)
            produced = sorted(f.name for f in Path(temp_dir).iterdir())
            self.assertEqual(produced, ["smp_1.vtu", "smp_smp_write_Volume_1.vtu"])

    def testUnsupportedInputTypeMessage(self):
        from KratosMultiphysics.python_solver import PythonSolver
        model_part = self.model.CreateModelPart("wrong_input_type")
        solver = PythonSolver(self.model, KratosMultiphysics.Parameters("""{"echo_level" : 0}"""))
        import_settings = KratosMultiphysics.Parameters("""{
            "input_type"     : "not_a_format",
            "input_filename" : "irrelevant"
        }""")
        with self.assertRaisesRegex(Exception, 'nsupported "input_type"'):
            solver._ImportModelPart(model_part, import_settings)

    def testReadsGappedMdpaNodeIds(self):
        """Real Kratos decks routinely have gaps; the C++ reader rejected them before v9.13.0."""
        deck = """Begin Properties 0
End Properties

Begin Nodes
    7   0.0   0.0   0.0
   42   1.0   0.0   0.0
   99   0.0   1.0   0.0
End Nodes

Begin Elements Element2D3N
    1   0   7   42   99
End Elements
"""
        with tempfile.TemporaryDirectory() as temp_dir:
            path = Path(temp_dir) / "gapped.mdpa"
            path.write_text(deck)

            model_part = self.model.CreateModelPart("gapped")
            KratosMeshioPlusPlus.MeshioPlusPlusIO(str(path)).ReadModelPart(model_part)

        self.assertEqual(model_part.NumberOfNodes(), 3)
        self.assertEqual(model_part.NumberOfElements(), 1)

    def testWriteMdpaIdsPreservesOriginalIds(self):
        """The mdpa writer renumbers to 1..n unless the mesh carries "mdpa:id"."""
        source = self.model.CreateModelPart("gapped_source")
        source.CreateNewNode(7, 0.0, 0.0, 0.0)
        source.CreateNewNode(42, 1.0, 0.0, 0.0)
        source.CreateNewNode(99, 0.0, 1.0, 0.0)
        properties = source.CreateNewProperties(0)
        source.CreateNewElement("Element2D3N", 55, [7, 42, 99], properties)

        with tempfile.TemporaryDirectory() as temp_dir:
            preserved_path = Path(temp_dir) / "preserved.mdpa"
            settings = KratosMultiphysics.Parameters(
                """{"time_series" : "single_file", "write_mdpa_ids" : true}""")
            KratosMeshioPlusPlus.MeshioPlusPlusIO(str(preserved_path), settings).WriteModelPart(source)
            preserved = preserved_path.read_text()

            renumbered_path = Path(temp_dir) / "renumbered.mdpa"
            settings = KratosMultiphysics.Parameters("""{"time_series" : "single_file"}""")
            KratosMeshioPlusPlus.MeshioPlusPlusIO(str(renumbered_path), settings).WriteModelPart(source)
            renumbered = renumbered_path.read_text()

        # The ids cannot collide with the coordinates (0.0 / 1.0), so a substring search is
        # a sound differential oracle here.
        self.assertIn("99", preserved)
        self.assertIn("42", preserved)
        self.assertNotIn("99", renumbered)
        self.assertNotIn("42", renumbered)

    def testLenientSkipsUnsupportedConstructs(self):
        """"Begin Geometries" is unsupported: strict throws naming it, "lenient" skips it."""
        deck = """Begin Nodes
1 0.0 0.0 0.0
2 1.0 0.0 0.0
3 0.0 1.0 0.0
4 0.0 0.0 1.0
End Nodes

Begin Geometries
SomeGeometry 1 1 2 3 4
End Geometries

Begin Elements Element3D4N
1 0 1 2 3 4
End Elements
"""
        with tempfile.TemporaryDirectory() as temp_dir:
            path = Path(temp_dir) / "unsupported.mdpa"
            path.write_text(deck)

            strict = self.model.CreateModelPart("strict")
            with self.assertRaisesRegex(RuntimeError, "Geometries"):
                KratosMeshioPlusPlus.MeshioPlusPlusIO(str(path)).ReadModelPart(strict)

            lenient = self.model.CreateModelPart("lenient")
            settings = KratosMultiphysics.Parameters("""{"lenient" : true}""")
            KratosMeshioPlusPlus.MeshioPlusPlusIO(str(path), settings).ReadModelPart(lenient)

        self.assertEqual(lenient.NumberOfNodes(), 4)
        self.assertEqual(lenient.NumberOfElements(), 1)

    def testMdpaKeepExtraBlocksReportsWhatAModelPartCannotHold(self):
        """A top-level table and a Constraints block are refused by default, and with
        "mdpa_keep_extra_blocks" they are read through MdpaInfo and reported, not transferred."""
        deck = """Begin Nodes
1 0.0 0.0 0.0
2 1.0 0.0 0.0
3 0.0 1.0 0.0
4 0.0 0.0 1.0
End Nodes

Begin Table 1 TIME VELOCITY
0.0 0.0
1.0 1.0
End Table

Begin Elements Element3D4N
1 0 1 2 3 4
End Elements

Begin Constraints
1 LinearMasterSlaveConstraint 1 2
End Constraints
"""
        with tempfile.TemporaryDirectory() as temp_dir:
            path = Path(temp_dir) / "extra_blocks.mdpa"
            path.write_text(deck)

            strict = self.model.CreateModelPart("strict_extra")
            with self.assertRaises(RuntimeError):
                KratosMeshioPlusPlus.MeshioPlusPlusIO(str(path)).ReadModelPart(strict)

            kept = self.model.CreateModelPart("kept_extra")
            settings = KratosMultiphysics.Parameters("""{"mdpa_keep_extra_blocks" : true}""")
            io = KratosMeshioPlusPlus.MeshioPlusPlusIO(str(path), settings)
            self.assertFalse(io.GetMdpaInfo()["recognised"].GetBool())
            io.ReadModelPart(kept)

        self.assertEqual(kept.NumberOfNodes(), 4)
        self.assertEqual(kept.NumberOfElements(), 1)
        info = io.GetMdpaInfo()
        self.assertTrue(info["recognised"].GetBool())
        self.assertEqual(info["number_of_tables"].GetInt(), 1)
        self.assertEqual(info["raw_blocks"].size(), 1)
        self.assertIn("Constraints", info["raw_blocks"][0].GetString())
        self.assertEqual(info["number_of_sub_model_part_geometry_ids"].GetInt(), 0)
        self.assertEqual(info["number_of_sub_model_part_constraint_ids"].GetInt(), 0)

    def testMdpaSubModelPartGeometryAndConstraintIds(self):
        """The ids a sub model part lists under SubModelPartGeometries/SubModelPartConstraints
        (meshio++ v16.29.0) are kept in the info, nested parts included."""
        deck = """Begin Nodes
1 0.0 0.0 0.0
2 1.0 0.0 0.0
3 0.0 1.0 0.0
4 0.0 0.0 1.0
End Nodes

Begin Elements Element3D4N
1 0 1 2 3 4
End Elements

Begin Geometries Triangle3D3
17 1 2 3
End Geometries

Begin Constraints LinearMasterSlaveConstraint
91 1 DISPLACEMENT_X 2 DISPLACEMENT_X 1.0 0.0
End Constraints

Begin SubModelPart Extra
    Begin SubModelPart Inner
        Begin SubModelPartGeometries
17
        End SubModelPartGeometries
        Begin SubModelPartConstraints
91
        End SubModelPartConstraints
    End SubModelPart
End SubModelPart
"""
        with tempfile.TemporaryDirectory() as temp_dir:
            path = Path(temp_dir) / "membership.mdpa"
            path.write_text(deck)
            model_part = self.model.CreateModelPart("membership")
            settings = KratosMultiphysics.Parameters("""{"mdpa_keep_extra_blocks" : true}""")
            io = KratosMeshioPlusPlus.MeshioPlusPlusIO(str(path), settings)
            io.ReadModelPart(model_part)

        self.assertEqual(model_part.NumberOfElements(), 1)
        info = io.GetMdpaInfo()
        self.assertTrue(info["recognised"].GetBool())
        self.assertEqual(info["number_of_geometry_blocks"].GetInt(), 1)
        self.assertEqual(info["number_of_sub_model_part_geometry_ids"].GetInt(), 1)
        self.assertEqual(info["number_of_sub_model_part_constraint_ids"].GetInt(), 1)

    def testTimeStepOutOfRangeThrows(self):
        """Tecplot's reader always resolves "time_step", even for a non-transient file, unlike
        gmsh/EnSight which skip the resolution entirely when the file carries no timeline. The
        C++ tecplot writer supports a single cell type, so this uses tetrahedra only."""
        write_model_part = self.model.CreateModelPart("write_time_step")
        properties = write_model_part.CreateNewProperties(1)
        write_model_part.CreateNewNode(1, 0.0, 0.0, 0.0)
        write_model_part.CreateNewNode(2, 1.0, 0.0, 0.0)
        write_model_part.CreateNewNode(3, 0.0, 1.0, 0.0)
        write_model_part.CreateNewNode(4, 0.0, 0.0, 1.0)
        write_model_part.CreateNewNode(5, 1.0, 1.0, 1.0)
        write_model_part.CreateNewElement("Element3D4N", 1, [1, 2, 3, 4], properties)
        write_model_part.CreateNewElement("Element3D4N", 2, [2, 3, 4, 5], properties)

        with tempfile.TemporaryDirectory() as temp_dir:
            file_name = str(Path(temp_dir) / "no_time_series.dat")
            write_settings = KratosMultiphysics.Parameters("""{"time_series" : "single_file"}""")
            KratosMeshioPlusPlus.MeshioPlusPlusIO(file_name, write_settings).WriteModelPart(write_model_part)

            read_default = self.model.CreateModelPart("read_default")
            KratosMeshioPlusPlus.MeshioPlusPlusIO(file_name).ReadModelPart(read_default)
            self.assertEqual(read_default.NumberOfNodes(), write_model_part.NumberOfNodes())

            read_out_of_range = self.model.CreateModelPart("read_out_of_range")
            settings = KratosMultiphysics.Parameters("""{"time_step" : 3}""")
            with self.assertRaisesRegex(RuntimeError, "time step"):
                KratosMeshioPlusPlus.MeshioPlusPlusIO(file_name, settings).ReadModelPart(read_out_of_range)

    def testSniffFormat(self):
        """Identifies the format from content, not extension."""
        source = self.model.CreateModelPart("to_sniff")
        source.CreateNewNode(1, 0.0, 0.0, 0.0)
        source.CreateNewNode(2, 1.0, 0.0, 0.0)
        source.CreateNewNode(3, 0.0, 1.0, 0.0)
        properties = source.CreateNewProperties(0)
        source.CreateNewElement("Element2D3N", 1, [1, 2, 3], properties)

        with tempfile.TemporaryDirectory() as temp_dir:
            path = Path(temp_dir) / "mesh.misleading_suffix"
            settings = KratosMultiphysics.Parameters(
                """{"format" : "off", "time_series" : "single_file"}""")
            KratosMeshioPlusPlus.MeshioPlusPlusIO(str(path), settings).WriteModelPart(source)
            self.assertEqual(KratosMeshioPlusPlus.MeshioPlusPlusIO.SniffFormat(str(path)), "off")

            # Deliberately conservative: "" rather than a guess. mdpa carries no signature
            # the sniffer recognizes.
            opaque = Path(temp_dir) / "opaque.dat"
            opaque.write_text("Begin Nodes\n    1   0.0   0.0   0.0\nEnd Nodes\n")
            self.assertEqual(KratosMeshioPlusPlus.MeshioPlusPlusIO.SniffFormat(str(opaque)), "")

    def testGidRoundTrip(self):
        Format = KratosMeshioPlusPlus.MeshioPlusPlusIO.Format
        if not KratosMeshioPlusPlus.MeshioPlusPlusIO.IsFormatAvailable(Format.GID):
            self.skipTest("This build has no gidpost (GiD writing needs zlib)")

        write_model_part = self.model.CreateModelPart("Write")
        _PopulateModelPart(write_model_part)

        with tempfile.TemporaryDirectory() as tmp_dir:
            # The ascii flavour writes a .post.msh/.post.res sibling pair.
            file_path = Path(tmp_dir) / "results.post.msh"
            settings = KratosMultiphysics.Parameters(
                '{"time_series" : "single_file", "gid_mode" : "ascii"}')
            io_write = KratosMeshioPlusPlus.MeshioPlusPlusIO(str(file_path), settings)
            io_write.WriteModelPart(write_model_part)
            self.assertTrue(file_path.is_file())

            read_model_part = self.model.CreateModelPart("Read")
            KratosMeshioPlusPlus.MeshioPlusPlusIO(str(file_path)).ReadModelPart(read_model_part)
            self.assertEqual(read_model_part.NumberOfNodes(), write_model_part.NumberOfNodes())
            self.assertGreater(read_model_part.NumberOfElements(), 0)

    def testGidTimeSeries(self):
        Format = KratosMeshioPlusPlus.MeshioPlusPlusIO.Format
        if not KratosMeshioPlusPlus.MeshioPlusPlusIO.IsFormatAvailable(Format.GID):
            self.skipTest("This build has no gidpost (GiD writing needs zlib)")

        model_part = self.model.CreateModelPart("Transient")
        model_part.AddNodalSolutionStepVariable(KratosMultiphysics.TEMPERATURE)
        _PopulateModelPart(model_part)

        with tempfile.TemporaryDirectory() as tmp_dir:
            file_path = Path(tmp_dir) / "transient.post.msh"
            settings = KratosMultiphysics.Parameters("""{
                "gid_mode" : "ascii",
                "output_control_type" : "time",
                "nodal_solution_step_data_variables" : ["TEMPERATURE"]
            }""")
            io_write = KratosMeshioPlusPlus.MeshioPlusPlusIO(str(file_path), settings)
            for step in range(3):
                model_part.ProcessInfo[KratosMultiphysics.TIME] = 0.5 * (step + 1)
                for node in model_part.Nodes:
                    node.SetSolutionStepValue(KratosMultiphysics.TEMPERATURE, step * 10.0 + node.X)
                io_write.WriteModelPart(model_part)
            # Nothing reaches disk until the series is closed: meshio++ pulls every step at once.
            self.assertFalse(file_path.exists())
            io_write.CloseOutput()
            self.assertTrue(file_path.is_file())

            io_read = KratosMeshioPlusPlus.MeshioPlusPlusIO(str(file_path))
            self.assertEqual(io_read.GetNumberOfTimeSteps(), 3)
            self.assertVectorAlmostEqual(io_read.GetTimeValues(), [0.5, 1.0, 1.5])

    def testGidFileSeriesKeepsCompoundExtension(self):
        Format = KratosMeshioPlusPlus.MeshioPlusPlusIO.Format
        if not KratosMeshioPlusPlus.MeshioPlusPlusIO.IsFormatAvailable(Format.GID):
            self.skipTest("This build has no gidpost (GiD writing needs zlib)")

        model_part = self.model.CreateModelPart("Series")
        _PopulateModelPart(model_part)
        model_part.ProcessInfo[KratosMultiphysics.STEP] = 3

        with tempfile.TemporaryDirectory() as tmp_dir:
            file_path = Path(tmp_dir) / "results.post.msh"
            settings = KratosMultiphysics.Parameters(
                '{"time_series" : "file_series", "gid_mode" : "ascii"}')
            KratosMeshioPlusPlus.MeshioPlusPlusIO(str(file_path), settings).WriteModelPart(model_part)

            # The step label goes before the compound extension: a "results.post_3.msh" would no
            # longer resolve to gid at all.
            expected = Path(tmp_dir) / "results_3.post.msh"
            self.assertTrue(expected.is_file())
            self.assertEqual(KratosMeshioPlusPlus.MeshioPlusPlusIO.ResolveFormat(str(expected)),
                             Format.GID)

    def testGidUnknownModeRaises(self):
        with self.assertRaisesRegex(RuntimeError, 'Unknown "gid_mode" setting'):
            KratosMeshioPlusPlus.MeshioPlusPlusIO(
                "unused.post.msh", KratosMultiphysics.Parameters('{"gid_mode" : "not_a_mode"}'))

    def testProvenanceRoundTrip(self):
        model_part = self.model.CreateModelPart("MyStructure")
        _PopulateModelPart(model_part)

        with tempfile.TemporaryDirectory() as tmp_dir:
            file_path = Path(tmp_dir) / "provenance.vtu"
            settings = KratosMultiphysics.Parameters(
                '{"time_series" : "single_file", "provenance" : "best_effort"}')
            KratosMeshioPlusPlus.MeshioPlusPlusIO(str(file_path), settings).WriteModelPart(model_part)

            provenance = KratosMeshioPlusPlus.MeshioPlusPlusIO(str(file_path)).GetProvenance()
            self.assertTrue(provenance["recognised"].GetBool())
            self.assertGreater(provenance["lines"].size(), 0)

    def testAbi16Formats(self):
        Format = KratosMeshioPlusPlus.MeshioPlusPlusIO.Format
        read_formats = KratosMeshioPlusPlus.MeshioPlusPlusIO.GetSupportedReadFormats()
        write_formats = KratosMeshioPlusPlus.MeshioPlusPlusIO.GetSupportedWriteFormats()
        for name in ("pvtu", "pvtp", "pvd", "pcd", "xyz", "lsdyna", "code_aster", "mphbin"):
            self.assertIn(name, read_formats)
            self.assertIn(name, write_formats)
        self.assertIn("frd", read_formats)          # written since meshio++ v16.39.0
        self.assertIn("frd", write_formats)
        self.assertIn("gltf", write_formats)
        self.assertIn("gltf", read_formats)         # readable since meshio++ v17.1.0
        for path, format_value in (("mesh.k", Format.LSDYNA), ("mesh.mail", Format.CODE_ASTER),
                                   ("mesh.glb", Format.GLTF), ("mesh.pvd", Format.PVD),
                                   ("mesh.pvtu", Format.PVTU), ("mesh.pcd", Format.PCD),
                                   ("mesh.frd", Format.FRD), ("mesh.vtkhdf", Format.VTKHDF),
                                   ("mesh.h5", Format.NASTRAN_H5)):
            self.assertEqual(KratosMeshioPlusPlus.MeshioPlusPlusIO.ResolveFormat(path), format_value)

    def testWriteReadRoundTripLsDyna(self):
        self._RunWriteReadRoundTrip(".k")

    def testWriteReadRoundTripCodeAster(self):
        self._RunWriteReadRoundTrip(".mail")

    def testPvdTimeSeries(self):
        model_part = self.model.CreateModelPart("pvd")
        model_part.AddNodalSolutionStepVariable(KratosMultiphysics.TEMPERATURE)
        _PopulateModelPart(model_part)

        with tempfile.TemporaryDirectory() as temp_dir:
            file_name = str(Path(temp_dir) / "series.pvd")
            settings = KratosMultiphysics.Parameters("""{
                "output_control_type"                : "time",
                "nodal_solution_step_data_variables" : ["TEMPERATURE"]
            }""")
            io = KratosMeshioPlusPlus.MeshioPlusPlusIO(file_name, settings)
            for step in range(1, 4):
                model_part.ProcessInfo[KratosMultiphysics.TIME] = 0.5 * step
                io.WriteModelPart(model_part)
            io.CloseOutput()

            time_values = KratosMeshioPlusPlus.MeshioPlusPlusIO(file_name).GetTimeValues()
            self.assertVectorAlmostEqual(time_values, [0.5, 1.0, 1.5])
            self.assertTrue((Path(temp_dir) / "series").is_dir())

    def testGltfWrite(self):
        model_part = self.model.CreateModelPart("gltf")
        _PopulateModelPart(model_part)

        with tempfile.TemporaryDirectory() as temp_dir:
            file_path = Path(temp_dir) / "surface.glb"
            settings = KratosMultiphysics.Parameters("""{
                "time_series"   : "single_file",
                "gltf_settings" : {"up_axis" : "z", "split_angle" : 45.0}
            }""")
            KratosMeshioPlusPlus.MeshioPlusPlusIO(str(file_path), settings).WriteModelPart(model_part)
            self.assertEqual(file_path.read_bytes()[:4], b"glTF")

        with self.assertRaisesRegex(RuntimeError, 'Invalid "gltf_settings"'):
            KratosMeshioPlusPlus.MeshioPlusPlusIO(
                "unused.glb", KratosMultiphysics.Parameters('{"gltf_settings" : {"up_axis" : "w"}}'))

    def testUnknownGhostsSettingRaises(self):
        with self.assertRaisesRegex(RuntimeError, 'Unknown "ghosts" setting'):
            KratosMeshioPlusPlus.MeshioPlusPlusIO(
                "unused.pvtu", KratosMultiphysics.Parameters('{"ghosts" : "hide"}'))

    def testV16_13Formats(self):
        Format = KratosMeshioPlusPlus.MeshioPlusPlusIO.Format
        read_formats = KratosMeshioPlusPlus.MeshioPlusPlusIO.GetSupportedReadFormats()
        write_formats = KratosMeshioPlusPlus.MeshioPlusPlusIO.GetSupportedWriteFormats()
        for name in ("elmer", "febio", "femap", "libmesh", "mfem", "patran", "z88", "marc", "radioss"):
            self.assertIn(name, read_formats)
            self.assertIn(name, write_formats)
        # the solver results files are all written since meshio++ v17.3.0
        for name in ("abaqus_fil", "ansys_rst", "lsdyna_d3plot", "lsdyna_binout", "marc_t19",
                     "nastran_op2", "xplt"):
            self.assertIn(name, read_formats)
            self.assertIn(name, write_formats)
        self.assertIn("ansys_rst_cyclic", read_formats)    # the one results format still read only
        self.assertNotIn("ansys_rst_cyclic", write_formats)
        # the Radioss time-history file is written since meshio++ v16.39.0
        self.assertIn("radioss_th", read_formats)
        self.assertIn("radioss_th", write_formats)
        for path, format_value in (("model.feb", Format.FEBIO), ("model.neu", Format.FEMAP),
                                   ("model.xdr", Format.LIBMESH), ("model.op2", Format.NASTRAN_OP2),
                                   ("model.cdb", Format.ANSYSINP), ("d3plot", Format.LSDYNA_D3PLOT),
                                   ("z88i1.txt", Format.Z88), ("model.bp", Format.VTX)):
            self.assertEqual(KratosMeshioPlusPlus.MeshioPlusPlusIO.ResolveFormat(path), format_value)

    def testV17_3Formats(self):
        Format = KratosMeshioPlusPlus.MeshioPlusPlusIO.Format
        read_formats = KratosMeshioPlusPlus.MeshioPlusPlusIO.GetSupportedReadFormats()
        write_formats = KratosMeshioPlusPlus.MeshioPlusPlusIO.GetSupportedWriteFormats()
        for name in ("cad_json", "neuroglancer"):
            self.assertIn(name, read_formats)
            self.assertIn(name, write_formats)
        # IGES is read through OpenCASCADE and never written; STEP is read there too
        if "iges" in read_formats:
            self.assertNotIn("iges", write_formats)
        self.assertEqual(KratosMeshioPlusPlus.MeshioPlusPlusIO.FormatFromString("cad_json"), Format.CAD_JSON)
        self.assertEqual(KratosMeshioPlusPlus.MeshioPlusPlusIO.FormatFromString("iges"), Format.IGES)
        self.assertEqual(KratosMeshioPlusPlus.MeshioPlusPlusIO.FormatFromString("neuroglancer"), Format.NEUROGLANCER)
        self.assertEqual(KratosMeshioPlusPlus.MeshioPlusPlusIO.FormatName(Format.CAD_JSON), "cad_json")
        self.assertEqual(KratosMeshioPlusPlus.MeshioPlusPlusIO.FormatName(Format.NEUROGLANCER), "neuroglancer")
        # A compound extension: ".json" alone is not claimed
        self.assertEqual(KratosMeshioPlusPlus.MeshioPlusPlusIO.ResolveFormat("part.cad.json"), Format.CAD_JSON)
        self.assertEqual(KratosMeshioPlusPlus.MeshioPlusPlusIO.ResolveFormat("part.igs"), Format.IGES)
        self.assertEqual(KratosMeshioPlusPlus.MeshioPlusPlusIO.ResolveFormat("part.step"), Format.STEP)

    def _WriteQuadModelPart(self, name):
        """A unit square made of a single bilinear quadrilateral."""
        model_part = self.model.CreateModelPart(name)
        props = model_part.CreateNewProperties(1)
        model_part.CreateNewNode(1, 0.0, 0.0, 0.0)
        model_part.CreateNewNode(2, 1.0, 0.0, 0.0)
        model_part.CreateNewNode(3, 1.0, 1.0, 0.0)
        model_part.CreateNewNode(4, 0.0, 1.0, 0.0)
        model_part.CreateNewElement("Element2D4N", 1, [1, 2, 3, 4], props)
        return model_part

    def testWriteReadRoundTripCadJson(self):
        write_model_part = self._WriteQuadModelPart("write_cad_json")
        read_model_part = self.model.CreateModelPart("read_cad_json")
        with tempfile.TemporaryDirectory() as temp_dir:
            file_name = str(Path(temp_dir) / "square.cad.json")
            KratosMeshioPlusPlus.MeshioPlusPlusIO(file_name, KratosMultiphysics.Parameters('{"time_series" : "single_file"}')).WriteModelPart(write_model_part)
            self.assertTrue(Path(file_name).exists())
            KratosMeshioPlusPlus.MeshioPlusPlusIO(file_name).ReadModelPart(read_model_part)
        self.assertGreaterEqual(read_model_part.NumberOfNodes(), 4)
        self.assertGreaterEqual(read_model_part.NumberOfElements() + read_model_part.NumberOfConditions(), 1)
        for node in read_model_part.Nodes:
            self.assertAlmostEqual(node.Z, 0.0, 12)
            self.assertTrue(-1e-12 <= node.X <= 1.0 + 1e-12 and -1e-12 <= node.Y <= 1.0 + 1e-12)

    def testKeepBrepReportsTheNurbsModel(self):
        write_model_part = self._WriteQuadModelPart("write_brep")
        with tempfile.TemporaryDirectory() as temp_dir:
            file_name = str(Path(temp_dir) / "square.cad.json")
            KratosMeshioPlusPlus.MeshioPlusPlusIO(file_name, KratosMultiphysics.Parameters('{"time_series" : "single_file"}')).WriteModelPart(write_model_part)

            plain = KratosMeshioPlusPlus.MeshioPlusPlusIO(file_name)
            plain.ReadModelPart(self.model.CreateModelPart("read_plain"))
            self.assertFalse(plain.GetBrepInfo()["recognised"].GetBool())

            settings = KratosMultiphysics.Parameters('{"keep_brep" : true}')
            keeper = KratosMeshioPlusPlus.MeshioPlusPlusIO(file_name, settings)
            keeper.ReadModelPart(self.model.CreateModelPart("read_keep"))
            info = keeper.GetBrepInfo()
        self.assertTrue(info["recognised"].GetBool())
        self.assertEqual(info["number_of_faces"].GetInt(), 1)
        self.assertEqual(info["number_of_patches"].GetInt(), 1)
        self.assertEqual(info["number_of_trimmed_faces"].GetInt(), 0)

    def testMdpaCadJsonSidecar(self):
        write_model_part = self._WriteQuadModelPart("write_sidecar_mdpa")
        with tempfile.TemporaryDirectory() as temp_dir:
            mdpa_name = str(Path(temp_dir) / "deck.mdpa")
            KratosMeshioPlusPlus.MeshioPlusPlusIO(mdpa_name, KratosMultiphysics.Parameters('{"time_series" : "single_file"}')).WriteModelPart(write_model_part)
            KratosMeshioPlusPlus.MeshioPlusPlusIO(str(Path(temp_dir) / "deck.cad.json"), KratosMultiphysics.Parameters('{"time_series" : "single_file"}')).WriteModelPart(write_model_part)

            settings = KratosMultiphysics.Parameters('{"mdpa_cad_json" : "auto"}')
            io = KratosMeshioPlusPlus.MeshioPlusPlusIO(mdpa_name, settings)
            io.ReadModelPart(self.model.CreateModelPart("read_sidecar_mdpa"))
            self.assertTrue(io.GetBrepInfo()["recognised"].GetBool())
            self.assertEqual(io.GetBrepInfo()["number_of_faces"].GetInt(), 1)

            missing = KratosMultiphysics.Parameters('{"mdpa_cad_json" : "does_not_exist.cad.json"}')
            with self.assertRaises(RuntimeError):
                KratosMeshioPlusPlus.MeshioPlusPlusIO(mdpa_name, missing).ReadModelPart(
                    self.model.CreateModelPart("read_sidecar_missing"))

    def testWriteReadRoundTripNeuroglancer(self):
        # No extension to resolve it by, and triangles only: name the format
        write_model_part = self.model.CreateModelPart("write_neuroglancer")
        read_model_part = self.model.CreateModelPart("read_neuroglancer")
        props = write_model_part.CreateNewProperties(1)
        for node_id, (x, y, z) in enumerate([(0.0, 0.0, 0.0), (1.0, 0.0, 0.0), (0.0, 1.0, 0.0), (0.0, 0.0, 1.0)], start=1):
            write_model_part.CreateNewNode(node_id, x, y, z)
        for element_id, nodes in enumerate([[1, 3, 2], [1, 2, 4], [2, 3, 4], [3, 1, 4]], start=1):
            write_model_part.CreateNewElement("Element3D3N", element_id, nodes, props)
        settings = KratosMultiphysics.Parameters('{"format" : "neuroglancer", "time_series" : "single_file"}')
        with tempfile.TemporaryDirectory() as temp_dir:
            file_name = str(Path(temp_dir) / "segment")
            KratosMeshioPlusPlus.MeshioPlusPlusIO(file_name, settings).WriteModelPart(write_model_part)
            self.assertTrue(Path(file_name).exists())
            KratosMeshioPlusPlus.MeshioPlusPlusIO(file_name, settings).ReadModelPart(read_model_part)
        self.assertEqual(read_model_part.NumberOfNodes(), 4)
        self.assertEqual(read_model_part.NumberOfElements() + read_model_part.NumberOfConditions(), 4)

    def testStepAndIgesReadNeedOpenCascade(self):
        read_formats = KratosMeshioPlusPlus.MeshioPlusPlusIO.GetSupportedReadFormats()
        with tempfile.TemporaryDirectory() as temp_dir:
            step_name = str(Path(temp_dir) / "part.step")
            write_model_part = self.model.CreateModelPart("write_step")
            _PopulateClosedTetrahedronSkin(write_model_part)
            KratosMeshioPlusPlus.MeshioPlusPlusIO(step_name, KratosMultiphysics.Parameters('{"time_series" : "single_file"}')).WriteModelPart(write_model_part)
            self.assertIn("ISO-10303-21", Path(step_name).read_text()[:200])
            read_model_part = self.model.CreateModelPart("read_step")
            if not KratosMeshioPlusPlus.MeshioPlusPlusMeshOperations.GetCapabilities()["occt"].GetBool():
                with self.assertRaisesRegex(RuntimeError, "OpenCASCADE|OCCT"):
                    KratosMeshioPlusPlus.MeshioPlusPlusIO(step_name).ReadModelPart(read_model_part)
                return
            settings = KratosMultiphysics.Parameters('{"keep_brep" : true}')
            io = KratosMeshioPlusPlus.MeshioPlusPlusIO(step_name, settings)
            io.ReadModelPart(read_model_part)
            self.assertGreater(read_model_part.NumberOfNodes(), 0)
            self.assertTrue(io.GetBrepInfo()["recognised"].GetBool())
            self.assertGreaterEqual(io.GetBrepInfo()["number_of_faces"].GetInt(), 4)

    def _WriteTransient(self, path, format_name, steps=(1, 2, 3)):
        model_part = self.model.CreateModelPart("transient_" + format_name)
        model_part.AddNodalSolutionStepVariable(KratosMultiphysics.TEMPERATURE)
        _PopulateModelPart(model_part)
        settings = KratosMultiphysics.Parameters(
            '{"format" : "%s", "nodal_solution_step_data_variables" : ["TEMPERATURE"]}' % format_name)
        io = KratosMeshioPlusPlus.MeshioPlusPlusIO(path, settings)
        for step in steps:
            model_part.ProcessInfo[KratosMultiphysics.STEP] = step
            model_part.ProcessInfo[KratosMultiphysics.TIME] = 0.5 * step
            for node in model_part.Nodes:
                node.SetSolutionStepValue(KratosMultiphysics.TEMPERATURE, step * node.Id)
            io.WriteModelPart(model_part)
        io.CloseOutput()

    def testTransientSolverResultsGoToOneFile(self):
        """Since meshio++ v17.3.0 the solver results formats stream through their own series
        writer: one file (or directory) holding the mesh once and a state per step, where the
        "automatic" mode used to leave a file per step."""
        for format_name, file_name in (("xplt", "m.xplt"), ("lsdyna_d3plot", "d3plot"), ("ansys_rst", "m.rst"),
                                       ("marc_t19", "m.t19"), ("nastran_op2", "m.op2"), ("abaqus_fil", "m.fil"),
                                       ("lsdyna_binout", "binout"), ("radioss_th", "runT01")):
            with self.subTest(format=format_name):
                with tempfile.TemporaryDirectory() as temp_dir:
                    path = str(Path(temp_dir) / file_name)
                    self._WriteTransient(path, format_name)
                    self.assertEqual([entry.name for entry in Path(temp_dir).iterdir()], [file_name])
                    reader = KratosMeshioPlusPlus.MeshioPlusPlusIO(path, KratosMultiphysics.Parameters('{"format" : "%s"}' % format_name))
                    self.assertEqual(reader.GetNumberOfTimeSteps(), 3)
                    # the default "output_control_type" labels a step by the STEP counter
                    self.assertAlmostEqual(reader.GetTimeValues()[2], 3.0, 12)

    def testTransientRadiossAnimWritesOneStatePerFile(self):
        with tempfile.TemporaryDirectory() as temp_dir:
            self._WriteTransient(str(Path(temp_dir) / "runA001"), "radioss_anim")
            self.assertEqual(sorted(entry.name for entry in Path(temp_dir).iterdir()), ["runA001", "runA002", "runA003"])

    def testTransientFrdAndOpenFoam(self):
        with tempfile.TemporaryDirectory() as temp_dir:
            self._WriteTransient(str(Path(temp_dir) / "m.frd"), "frd")
            self.assertEqual([entry.name for entry in Path(temp_dir).iterdir()], ["m.frd"])
        with tempfile.TemporaryDirectory() as temp_dir:
            self._WriteTransient(str(Path(temp_dir) / "case.foam"), "openfoam")
            # the polyMesh once, a time directory of fields per step
            self.assertEqual(sorted(entry.name for entry in Path(temp_dir).iterdir()), ["1", "2", "3", "case.foam", "constant"])

    def testExplicitFileSeriesStillWritesAFilePerStep(self):
        model_part = self.model.CreateModelPart("file_series_xplt")
        _PopulateModelPart(model_part)
        with tempfile.TemporaryDirectory() as temp_dir:
            settings = KratosMultiphysics.Parameters('{"time_series" : "file_series"}')
            io = KratosMeshioPlusPlus.MeshioPlusPlusIO(str(Path(temp_dir) / "m.xplt"), settings)
            for step in (1, 2):
                model_part.ProcessInfo[KratosMultiphysics.STEP] = step
                io.WriteModelPart(model_part)
            io.CloseOutput()
            self.assertEqual(len(list(Path(temp_dir).iterdir())), 2)

    def testOpenFoamRegionWrite(self):
        model_part = self.model.CreateModelPart("openfoam_region")
        _PopulateModelPart(model_part)
        with tempfile.TemporaryDirectory() as temp_dir:
            settings = KratosMultiphysics.Parameters('{"time_series" : "single_file", "openfoam_region" : "fluid"}')
            KratosMeshioPlusPlus.MeshioPlusPlusIO(str(Path(temp_dir) / "case.foam"), settings).WriteModelPart(model_part)
            self.assertTrue((Path(temp_dir) / "constant" / "fluid" / "polyMesh" / "points").exists())

    def testWriteBrepRoundTripsTheExactGeometry(self):
        quad = self._WriteQuadModelPart("brep_source")
        with tempfile.TemporaryDirectory() as temp_dir:
            source = str(Path(temp_dir) / "square.cad.json")
            copy = str(Path(temp_dir) / "copy.cad.json")
            single = KratosMultiphysics.Parameters('{"time_series" : "single_file"}')
            KratosMeshioPlusPlus.MeshioPlusPlusIO(source, single).WriteModelPart(quad)

            io = KratosMeshioPlusPlus.MeshioPlusPlusIO(source, KratosMultiphysics.Parameters('{"keep_brep" : true}'))
            with self.assertRaisesRegex(RuntimeError, "no B-rep to write"):
                io.WriteBrep(copy)
            io.ReadModelPart(self.model.CreateModelPart("brep_read"))
            io.WriteBrep(copy)

            info = KratosMeshioPlusPlus.MeshioPlusPlusIgaUtilities.Describe(copy)
            self.assertEqual(info["number_of_faces"].GetInt(), 1)
            self.assertEqual(info["patches"][0]["degrees"].GetVector()[0], 1)

    def testWriteReadRoundTripFebio(self):
        # FEBio writes the triangle condition as a <Surface> of element faces, which reads back
        # as a side set (kept as a region, no Kratos condition); the volume mesh round-trips.
        write_model_part = self.model.CreateModelPart("write_feb")
        read_model_part = self.model.CreateModelPart("read_feb")
        _PopulateModelPart(write_model_part)
        with tempfile.TemporaryDirectory() as temp_dir:
            file_name = str(Path(temp_dir) / "round_trip.feb")
            settings = KratosMultiphysics.Parameters('{"time_series" : "single_file"}')
            KratosMeshioPlusPlus.MeshioPlusPlusIO(file_name, settings).WriteModelPart(write_model_part)
            KratosMeshioPlusPlus.MeshioPlusPlusIO(file_name).ReadModelPart(read_model_part)
        self.assertEqual(read_model_part.NumberOfNodes(), write_model_part.NumberOfNodes())
        self.assertEqual(read_model_part.NumberOfElements(), write_model_part.NumberOfElements())
        self.assertEqual(read_model_part.NumberOfConditions(), 0)

    def testWriteReadRoundTripLibmesh(self):
        self._RunWriteReadRoundTrip(".xda")
        self._RunWriteReadRoundTrip(".xdr")

    def testElmerDirectoryIsFoundByContent(self):
        write_model_part = self.model.CreateModelPart("write_elmer")
        read_model_part = self.model.CreateModelPart("read_elmer")
        _PopulateModelPart(write_model_part)

        with tempfile.TemporaryDirectory() as temp_dir:
            mesh_directory = str(Path(temp_dir) / "elmer_mesh")
            settings = KratosMultiphysics.Parameters('{"time_series" : "single_file", "format" : "elmer"}')
            KratosMeshioPlusPlus.MeshioPlusPlusIO(mesh_directory, settings).WriteModelPart(write_model_part)
            self.assertEqual(KratosMeshioPlusPlus.MeshioPlusPlusIO.SniffFormat(mesh_directory), "elmer")
            KratosMeshioPlusPlus.MeshioPlusPlusIO(mesh_directory).ReadModelPart(read_model_part)

        self.assertEqual(read_model_part.NumberOfNodes(), write_model_part.NumberOfNodes())
        self.assertEqual(read_model_part.NumberOfElements(), write_model_part.NumberOfElements())

    def testMfemGridFunctions(self):
        write_model_part = self.model.CreateModelPart("write_mfem")
        read_model_part = self.model.CreateModelPart("read_mfem")
        _PopulateModelPart(write_model_part)
        for node in write_model_part.Nodes:
            node.SetValue(KratosMultiphysics.TEMPERATURE, 2.0 * node.Id)

        with tempfile.TemporaryDirectory() as temp_dir:
            mesh_path = Path(temp_dir) / "fields.mesh"
            write_settings = KratosMultiphysics.Parameters("""{
                "time_series"                : "single_file",
                "format"                     : "mfem",
                "entity_type"                : "element",
                "nodal_data_value_variables" : ["TEMPERATURE"],
                "mfem_grid_functions_write"  : true
            }""")
            KratosMeshioPlusPlus.MeshioPlusPlusIO(str(mesh_path), write_settings).WriteModelPart(write_model_part)

            grid_function_path = Path(temp_dir) / "fields.TEMPERATURE.gf"
            self.assertTrue(grid_function_path.exists())
            read_settings = KratosMultiphysics.Parameters('{"read_field_data" : true, "mfem_grid_functions" : []}')
            grid_function = KratosMultiphysics.Parameters('{"name" : "TEMPERATURE"}')
            grid_function.AddString("path", str(grid_function_path))
            read_settings["mfem_grid_functions"].Append(grid_function)
            KratosMeshioPlusPlus.MeshioPlusPlusIO(str(mesh_path), read_settings).ReadModelPart(read_model_part)

        for node in read_model_part.Nodes:
            self.assertAlmostEqual(node.GetValue(KratosMultiphysics.TEMPERATURE), 2.0 * node.Id, 12)

    def testWriteReadRoundTripRadioss(self):
        self._RunWriteReadRoundTrip(".rad")

    def testRawAppendedVtu(self):
        write_model_part = self.model.CreateModelPart("write_raw")
        read_model_part = self.model.CreateModelPart("read_raw")
        _PopulateModelPart(write_model_part)
        with tempfile.TemporaryDirectory() as temp_dir:
            file_path = Path(temp_dir) / "raw.vtu"
            settings = KratosMultiphysics.Parameters('{"time_series" : "single_file", "file_format" : "raw_appended"}')
            KratosMeshioPlusPlus.MeshioPlusPlusIO(str(file_path), settings).WriteModelPart(write_model_part)
            self.assertIn(b'<AppendedData encoding="raw"', file_path.read_bytes())
            KratosMeshioPlusPlus.MeshioPlusPlusIO(str(file_path)).ReadModelPart(read_model_part)
        self.assertEqual(read_model_part.NumberOfNodes(), write_model_part.NumberOfNodes())
        self.assertEqual(read_model_part.NumberOfElements(), write_model_part.NumberOfElements())

    def testFemapTimeSeries(self):
        model_part = self.model.CreateModelPart("femap")
        model_part.AddNodalSolutionStepVariable(KratosMultiphysics.TEMPERATURE)
        _PopulateModelPart(model_part)
        with tempfile.TemporaryDirectory() as temp_dir:
            file_name = str(Path(temp_dir) / "series.neu")
            settings = KratosMultiphysics.Parameters("""{
                "output_control_type"                : "time",
                "nodal_solution_step_data_variables" : ["TEMPERATURE"]
            }""")
            io = KratosMeshioPlusPlus.MeshioPlusPlusIO(file_name, settings)
            for step in range(1, 4):
                model_part.ProcessInfo[KratosMultiphysics.TIME] = 0.25 * step
                io.WriteModelPart(model_part)
            io.CloseOutput()
            time_values = KratosMeshioPlusPlus.MeshioPlusPlusIO(file_name).GetTimeValues()
            self.assertVectorAlmostEqual(time_values, [0.25, 0.5, 0.75])

    def testUnknownProvenanceModeRaises(self):
        with self.assertRaisesRegex(RuntimeError, 'Unknown "provenance" setting'):
            KratosMeshioPlusPlus.MeshioPlusPlusIO(
                "unused.vtu", KratosMultiphysics.Parameters('{"provenance" : "sometimes"}'))

if __name__ == '__main__':
    KratosMultiphysics.Logger.GetDefaultOutput().SetSeverity(KratosMultiphysics.Logger.Severity.WARNING)
    KratosUnittest.main()