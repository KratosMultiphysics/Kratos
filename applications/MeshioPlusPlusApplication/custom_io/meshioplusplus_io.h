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

#pragma once

// System includes
#include <filesystem>
#include <map>
#include <memory>
#include <utility>
#include <vector>

// External includes
#include "meshioplusplus/mesh.hpp"
#include "meshioplusplus/read_options.hpp"
#include "meshioplusplus/brep.hpp"
#include "meshioplusplus/formats/femap.hpp"
#include "meshioplusplus/formats/mdpa.hpp"
#include "meshioplusplus/formats/pvd.hpp"
#include "meshioplusplus/formats/vtkhdf_time_series.hpp"
#include "meshioplusplus/formats/xdmf_time_series.hpp"

// Project includes
#include "custom_utilities/meshioplusplus_conversion_utilities.h"
#include "includes/io.h"

namespace Kratos
{
namespace Internals
{
/// A meshio++ series writer behind one interface: the solver results formats each have their
/// own class (`XpltSeriesWriter`, `LsdynaD3plotSeriesWriter`, ...) with the same
/// `Write(time, mesh)` / `Finalize()` shape, which @ref MeshioPlusPlusIO drives without naming
/// them. Implemented in meshioplusplus_io.cpp.
class SeriesWriterBase
{
public:
    virtual ~SeriesWriterBase() = default;
    virtual void Write(const double Time, const meshioplusplus::Mesh& rMesh) = 0;
    virtual void Finalize() = 0;
};
} // namespace Internals

class IntegrationValuesExtrapolationToNodesProcess; // forward declaration (gauss point extrapolation)

///@name Kratos Classes
///@{

/**
 * @brief Multi-format mesh input/output based on the meshio++ library.
 * @details Reads and writes 78 readable / 68 writable mesh file formats (vtu,
 * vtk, gmsh, med, xdmf, abaqus, ...; see @ref Format) converting to/from Kratos
 * model parts through the meshio++ Kratos bridge. Availability of the
 * HDF5-backed formats (med, cgns, h5m, hmf, vtkhdf, nastran_h5, the HDF data
 * path of xdmf), the netCDF-backed ones (exodus), vtx (ADIOS2) and szplt (TecIO)
 * depends on the build; query
 * @ref GetSupportedFormats / @ref IsFormatAvailable.
 *
 * When writing a volume mesh to a surface-only format (stl, ply) the boundary
 * skin is extracted and written by default; set the "skin" setting to false
 * for the legacy behavior (volume cells dropped, only existing surface cells
 * written).
 *
 * Reading: elements are created from the highest-dimension cell blocks and
 * conditions from the lower-dimension ones; integer tag arrays (gmsh physical
 * groups etc.) become sub model parts, except in .mdpa, where the same tag
 * stores a properties id rather than a group. Material data is transferred too.
 *
 * Writing supports transient output: repeated calls to @ref WriteModelPart on
 * the same instance extend the current output instead of overwriting it. For
 * XDMF and VTKHDF the steps are appended to a single file (checking whether the
 * file "buffer" already exists); PVD extends its index (one .vtu per step in a
 * sibling directory); Femap writes the mesh once and one output set per step into a single
 * neutral file; GiD buffers the steps until @ref CloseOutput; for the
 * other formats a file series <stem>_<label>.<ext> is produced. See the
 * "time_series" setting.
 *
 * Reading a partitioned file (pvtu, pvtp, pvd, vtkhdf, vtm) merges every piece
 * into one model part, one sub model part per piece, unless "select_piece"
 * picks one ("piece", negative counting from the end); "ghosts" : "drop"
 * removes the halo cells of a pvtu/pvtp/pvd written with ghost layers.
 * Since meshio++ v18.1.0 a compressed file (`.gz`, `.bz2`, `.xz`, `.zst`, a single-member `.zip`) is
 * read as the file inside it, the format taken from the name with the suffix stripped; a codec the
 * build lacks is named in the error. @ref GetLengthUnit reports the unit a read file stated and
 * "length_unit" states one on a write.
 *
 * "poly_to_tet" decomposes the polyhedra and polygons of a file (an OpenFOAM case, say) into
 * tetrahedra and triangles on the read, since no Kratos geometry is a general polyhedron.
 *
 * Write options of their own (meshio++ v17.4.0-v17.9.0): "step_faces" (auto, planar, fitted,
 * facet: how the STEP writer turns facets into faces; auto merges coplanar facets, or writes the
 * fitted primitives of a fit_primitives result) and "step_tolerance"; "xplt_compress";
 * "abaqus_fil_big_endian" and "abaqus_fil_marker_size" (the binary .fil layout, with
 * "file_format" : "binary"); "binout_split_size", "binout_word_size" and "binout_big_endian";
 * "vtx_mesh_policy" (update, reuse); "openfoam_region_family", which with "openfoam_region"
 * also lists the region under that solver family in constant/regionProperties.
 *
 * @ref GetNumberOfTimeSteps / @ref GetTimeValues / @ref GetTimeStepIndex query a
 * transient input file's step count and time values without a full read, for
 * every format that carries a time series.
 */
class KRATOS_API(KRATOS_MESHIOPLUSPLUS_APPLICATION) MeshioPlusPlusIO
    : public IO
{
public:
    ///@name Type Definitions
    ///@{

    /// The index type definition
    using IndexType = std::size_t;

    /// Pointer definition of MeshioPlusPlusIO
    KRATOS_CLASS_POINTER_DEFINITION(MeshioPlusPlusIO);

    ///@}
    ///@name  Enum's
    ///@{

    /**
     * @brief The file formats this IO is compatible with.
     * @details AUTOMATIC resolves the format from the file extension. Formats
     * backed by an optional dependency (HDF5: CGNS, H5M, HMF, MED, VTKHDF,
     * NASTRAN_H5 and the HDF data path of XDMF; netCDF: EXODUS; ADIOS2: VTX;
     * TecIO: SZPLT; OpenCASCADE: IGES and the reading of STEP) are only available
     * when the build enables them - check with @ref IsFormatAvailable. OPENFOAM is
     * readable and writable (the polyMesh writer since meshio++ v9.20.0); GMSH22 is
     * write only and IGES read only (SVG and TIKZ are read back since meshio++
     * v16.39.0, GLTF since v17.1.0, STEP since v16.42.0). The solver results files - NASTRAN_H5,
     * ABAQUS_FIL, ANSYS_RST, LSDYNA_BINOUT/D3PLOT, MARC_T19, NASTRAN_OP2,
     * RADIOSS_ANIM, SZPLT, VTX, XPLT, FRD and RADIOSS_TH - are all written since
     * meshio++ v17.3.0 (ANSYS_RST_CYCLIC stays read only), each step selectable
     * with "time_step". CAD_JSON is the Kratos CAD JSON of isogeometric analysis:
     * a read samples the trimmed NURBS faces into a mesh (the exact B-rep is kept
     * with "keep_brep", see @ref GetBrepInfo).
     * The MARC and RADIOSS input decks are read and written (since meshio++ v16.17.0).
     *
     * Resolution for a read is by extension, except where meshio++ looks further: an
     * existing .mesh starting with "MFEM " is MFEM (else MEDIT), an existing .dat
     * holding a Marc deck is MARC (else TECPLOT), and fixed names (z88i1.txt, d3plot,
     * binout, <run>A001, <run>T01) win over any extension. A path no extension
     * resolves (an ELMER mesh directory, say) is identified by its content instead.
     * A write never looks at what the path already holds: .dat is TECPLOT and .mesh
     * MEDIT even over a Marc deck or an MFEM mesh - name "marc"/"mfem" to write those.
     *
     * GID is readable in strictly more build configurations than it is writable:
     * writing goes through gidpost, which is hard-gated on zlib, while reading is
     * meshio++'s own code needing nothing at all for the ascii flavour, zlib for
     * binary and HDF5 for hdf5. @ref IsFormatAvailable answers for the *write*
     * side, as it does for every other format.
     *
     * VTI/VTS/VTR are all regular-lattice VTK XML formats: VTI (uniform
     * Origin/Spacing), VTS (explicit points, implicit connectivity) and VTR
     * (three independent per-axis coordinate arrays) all read a lattice back
     * as hexahedra, but only VTR's reader accepts a genuinely graded grid -
     * writing any of the three still requires a uniform lattice mesh (the
     * output of @ref MeshioPlusPlusMeshOperations::Grid, "voxelize" or
     * "compute_sdf"). VTM (MultiBlock) is the exception: it writes one .vtu
     * piece per cell block with no lattice requirement, and reads every piece
     * back as a named Cell region.
     */
    enum class Format
    {
        AUTOMATIC,        /// Resolve from the file extension
        ABAQUS,           /// Abaqus .inp
        ABAQUS_FIL,       /// Abaqus results .fil (increments and modes are time steps)
        ANSYS,            /// ANSYS .msh
        ANSYSINP,         /// ANSYS Mechanical APDL .inp (cdb)
        ANSYS_RST,        /// Ansys results .rst/.rth (result sets are time steps)
        ANSYS_RST_CYCLIC, /// Ansys modal cyclic results expanded to the full rotor (read only; explicit "format" only)
        AVSUCD,           /// AVS-UCD .avs
        CAD_JSON,         /// Kratos CAD JSON .cad.json (the trimmed NURBS B-rep of IGA, sampled into a mesh on read)
        CGNS,             /// CGNS .cgns (requires HDF5)
        CODE_ASTER,       /// Code_Aster native mesh .mail
        DEX,              /// Dexelas .dex
        DOLFIN,           /// DOLFIN XML .xml
        DXF,              /// AutoCAD DXF .dxf (2D/3D CAD entities and sketches)
        ELMER,            /// Elmer mesh directory (mesh.header, mesh.nodes, ...; no extension - write with an explicit "format")
        ENSIGHT,          /// EnSight Gold .case/.geo
        EXODUS,           /// Exodus II .e/.exo (requires netCDF)
        FEBIO,            /// FEBio input deck .feb
        FEMAP,            /// Femap neutral .neu (output sets are time steps; transient output writes one file, one output set per step)
        FLAC3D,           /// FLAC3D .f3grid
        FLUX,             /// Flux .pf3
        FRD,              /// CalculiX results .frd (every increment is a time step)
        FREEFEM,          /// FreeFEM .msh
        GID,              /// GiD postprocess .post.msh+.post.res/.post.bin/.post.h5 (writing needs a zlib-enabled build)
        GLTF,             /// glTF 2.0 .glb/.gltf (the surface of the mesh is written, see "gltf_settings"; read back since meshio++ v17.1.0)
        GMSH,             /// Gmsh .msh (4.1 writer)
        GMSH22,           /// Gmsh 2.2 .msh (write only; the only Gmsh writer round-tripping region membership)
        H5M,              /// MOAB .h5m (requires HDF5)
        HMF,              /// HMF .hmf (requires HDF5)
        IGES,             /// IGES .igs/.iges (read only, requires OpenCASCADE; triangulated, see "cad_deflection")
        IP,               /// Ipreo .ip
        LIBMESH,          /// libMesh .xda/.xdr (optionally .gz, or .bz2 with a bzip2-enabled build)
        LSDYNA,           /// LS-DYNA keyword deck .k/.key/.dyn (parts and sets as regions)
        LSDYNA_BINOUT,    /// LS-DYNA binout (results as field data on a point cloud)
        LSDYNA_D3PLOT,    /// LS-DYNA d3plot family (states are time steps)
        MARC,             /// Marc input deck .dat (read by content for an existing Marc .dat; write with "format" : "marc")
        MARC_T19,         /// Marc results .t19 (increments are time steps)
        MDPA,             /// Kratos native .mdpa
        MED,              /// salome MED .med (requires HDF5)
        MEDIT,            /// Medit .mesh/.meshb
        MEDIT_SOL,        /// Medit solution .sol/.solb (point and cell data beside a Medit mesh)
        MFEM,             /// MFEM .mesh (chosen for a .mesh starting with "MFEM "; see "mfem_grid_functions")
        MFF,              /// MFF .mff
        MFM,              /// MFM .mfm
        MPHBIN,           /// COMSOL binary .mphbin
        MPHTXT,           /// COMSOL .mphtxt
        NASTRAN,          /// Nastran/OptiStruct bulk data .bdf/.nas/.fem
        NASTRAN_H5,       /// MSC Nastran HDF5 results .h5 (requires HDF5; every result domain is a time step)
        NASTRAN_OP2,      /// Nastran OP2 results .op2 (subcases/modes/times are time steps)
        NETGEN,           /// Netgen .vol
        NEUROGLANCER,     /// Neuroglancer precomputed mesh (triangles only; no extension, name the format explicitly)
        OBJ,              /// Wavefront .obj
        OFF,              /// Object File Format .off
        OPENFOAM,         /// OpenFOAM polyMesh (ascii or binary, see "openfoam_label_bits"/"openfoam_scalar_bits")
        OPENSCAD,         /// OpenSCAD .scad/.csg (read only, requires OpenCASCADE)
        PATRAN,           /// Patran neutral .pat/.out (see "patran_result_files")
        PCD,              /// PCL point cloud .pcd (see "pcd_compressed"/"pcd_float64_points")
        PERMAS,           /// PERMAS .post/.dato
        PLY,              /// Polygon File Format .ply
        PVD,              /// ParaView collection .pvd (a time-indexed index; transient output extends it)
        PVTP,             /// ParaView partitioned PolyData .pvtp
        PVTU,             /// ParaView partitioned UnstructuredGrid .pvtu (one piece per "partition:part")
        RADIOSS,          /// Radioss/OpenRadioss starter deck .rad (see "radioss_stubs")
        RADIOSS_ANIM,     /// Radioss animation file <run>A001 (one state per file)
        RADIOSS_TH,       /// Radioss time history <run>T01 (results as field data)
        STEP,             /// STEP AP214 .step/.stp (a closed surface, or a volume's skin, is written as a faceted solid; reading requires OpenCASCADE)
        STL,              /// Stereolithography .stl
        SU2,              /// SU2 .su2
        SVG,              /// Scalable Vector Graphics .svg (read back as a planar drawing since meshio++ v16.39.0)
        SZPLT,            /// Tecplot SZL .szplt (requires TecIO)
        TECPLOT,          /// Tecplot .dat
        TETGEN,           /// TetGen .node/.ele
        TIKZ,             /// LaTeX TikZ/PGF .tikz (read back as a planar drawing since meshio++ v16.39.0)
        TRIANGLE,         /// Shewchuk Triangle .node/.ele/.poly (.node/.ele resolve to TETGEN by extension - select via the "format" setting)
        UGRID,            /// AFLR3 .ugrid
        UNV,              /// I-deas universal .unv/.uff
        VTI,              /// VTK XML ImageData .vti (a regular lattice; writing needs a uniform lattice mesh)
        VTK,              /// VTK legacy .vtk
        VTKHDF,           /// VTK HDF5 .vtkhdf/.hdf (requires HDF5; transient output appends to one file)
        VTM,              /// VTK XML MultiBlock .vtm (an index plus one .vtu piece per cell block, read back as named Cell regions)
        VTP,              /// VTK PolyData XML .vtp
        VTPD,             /// VTK XML PartitionedDataSet .vtpd (an index plus one piece per partition)
        VTR,              /// VTK XML RectilinearGrid .vtr (reads any graded lattice; writing needs a uniform lattice mesh)
        VTS,              /// VTK XML StructuredGrid .vts (a lattice with explicit points; writing needs a lattice mesh)
        VTU,              /// VTK unstructured XML .vtu
        VTX,              /// DOLFINx VTX ADIOS2 .bp directory (requires ADIOS2)
        WKT,              /// Well-known text .wkt
        XDMF,             /// XDMF v3 .xdmf/.xmf (HDF data path requires HDF5)
        XPLT,             /// FEBio results .xplt (states are time steps)
        XYZ,              /// Headerless point cloud .xyz/.xyzn/.xyzrgb/.asc/.pts/.txt
        Z88               /// Z88 deck z88i1.txt/z88structure.txt (see "z88_results"/"z88_stubs")
    };

    ///@}
    ///@name Life Cycle
    ///@{

    /**
     * @brief Constructs a MeshioPlusPlusIO object for a file.
     * @param rFileName The path of the file to read or write.
     * @param ThisParameters Optional configuration, validated against
     *                       @ref GetDefaultParameters.
     */
    MeshioPlusPlusIO(
        const std::filesystem::path& rFileName,
        Parameters ThisParameters = Parameters()
        );

    /// Destructor.
    ~MeshioPlusPlusIO() override;

    ///@}
    ///@name Operations
    ///@{

    /**
     * @brief Retrieves the default parameters.
     * @return The default parameters.
     */
    static Parameters GetDefaultParameters();

    /**
     * @brief The names of every format this build can read or write.
     * @details Reflects the compiled-in optional dependencies (HDF5/netCDF).
     */
    static std::vector<std::string> GetSupportedFormats();

    /**
     * @brief The names of every format this build can read.
     */
    static std::vector<std::string> GetSupportedReadFormats();

    /**
     * @brief The names of every format this build can write.
     * @details Read-only formats ("ansys_rst_cyclic" and "iges") are not listed; the write-only
     * one ("gmsh22") is conversely absent from @ref GetSupportedReadFormats.
     */
    static std::vector<std::string> GetSupportedWriteFormats();

    /**
     * @brief Identifies a file's format from its *content* rather than its extension.
     * @details Answers "what is this file?" before committing to a read - useful when the
     * extension is missing, wrong, or shared by several formats (`.msh` is Gmsh, ANSYS and
     * FreeFem++; `.inp` is Abaqus and ANSYS/APDL).
     * @param rFileName The path to inspect.
     * @return The format name, or an empty string when nothing matched.
     */
    static std::string SniffFormat(const std::string& rFileName);

    /**
     * @brief Converts a format name to the @ref Format enum ("gmsh" -> GMSH).
     * @details "auto"/"automatic"/"" map to AUTOMATIC. Throws on unknown names.
     */
    static Format FormatFromString(const std::string& rFormatName);

    /**
     * @brief The canonical name of a @ref Format value (GMSH -> "gmsh").
     */
    static std::string FormatName(const Format Value);

    /**
     * @brief Resolves the format from a file path extension (".vtu" -> VTU).
     * @details The *read* resolution: content-aware for .mesh (MFEM) and .dat (Marc), and
     * falling back to the file's content (@ref SniffFormat) when no extension or name rule
     * matches - which is how an Elmer mesh directory resolves; throws only when that finds
     * nothing either. Writes resolve among writers only, by name (see @ref Format).
     */
    static Format ResolveFormat(const std::filesystem::path& rPath);

    /**
     * @brief Whether the format is usable in this build.
     * @details False when the format was compiled out for lack of an optional
     * dependency (HDF5/netCDF); true otherwise. AUTOMATIC is always true.
     */
    static bool IsFormatAvailable(const Format Value);

    /**
     * @brief Reads a model part from the file.
     * @details The target model part must be empty. Elements are created from
     * the highest-dimension cell blocks, conditions from lower-dimension ones,
     * and integer tag arrays (e.g. gmsh physical groups) become sub model parts.
     * The one exception is .mdpa's "gmsh:physical", which stores a properties id
     * rather than a group and so is not turned into one. Material data carried by
     * the format is assigned to the corresponding @ref Properties blocks.
     *
     * The "time_step" setting (default 0, negative counts from the end) selects
     * one step of a multi-step file for the formats meshio++ reads selectively
     * (mdpa/med/exodus/gmsh/tecplot/ensight/cgns/openfoam/frd/unv/nastran_h5/vtkhdf/pvd
     * - see @ref GetTimeValues); any other format ignores it and is always read whole.
     * "lenient" (default false) downgrades a construct mdpa/med/vtkhdf cannot represent
     * from an error to a warning and a skip, instead of throwing. "openfoam_region"
     * (default "", OPENFOAM only) selects one region of a case with no single
     * constant/polyMesh, but constant/<region>/polyMesh per region.
     *
     * A partitioned file (vtkhdf/pvtu/pvtp/pvd/vtm) is read whole, every piece merged with
     * one sub model part per piece, unless "select_piece" (default false) is set: then only
     * piece "piece" (default 0, negative counts from the end) is read. "ghosts" ("keep", the
     * default, or "drop") removes the halo cells a pvtu/pvtp/pvd carries as vtkGhostType;
     * every other format has no halo and ignores it.
     *
     * Fields stored in companion files are read through "mfem_grid_functions" (MFEM .gf
     * files) and "patran_result_files" (Patran .nod/.dis/.els), each a list of
     * {"name", "path"} objects; "z88_results" : false reads a Z88 structure without the
     * z88o* results next to it. The results formats (abaqus_fil, nastran_op2, ...) read one
     * step per "time_step", and @ref GetTimeValues lists them. "read_field_data" (default
     * false) carries the file's point/cell data onto the created entities as non-historical
     * values of the registered Variable of the same name (see
     * @ref Internals::MeshToModelPart); arrays with any other name are skipped.
     * @param rThisModelPart Reference to the model part to read into.
     */
    void ReadModelPart(ModelPart& rThisModelPart) override;

    /**
     * @brief Writes the model part to the file.
     * @details Repeated calls extend the current output: for XDMF and VTKHDF (with
     * "time_series" set to "automatic") the steps are appended to the file - if the
     * file already exists with a valid time series it is extended, otherwise it is
     * created; PVD writes one piece per call into its sibling directory and rewrites
     * the index; Femap adds one output set per call to a single neutral file; for other formats one file per call is written as
     * <stem>_<label>.<ext>. With "time_series" set to "single_file" every call
     * overwrites the file.
     * @param rThisModelPart Const reference to the model part to write from.
     */
    void WriteModelPart(const ModelPart& rThisModelPart) override;

    /**
     * @brief Finishes any transient output this IO still holds open.
     * @details Finalizes and releases the XDMF, VTKHDF, PVD and Femap time-series writers (and
     * writes a buffered GiD series), so the `.xdmf` light data or the `.pvd` index is complete and the file is no longer owned by this object. Idempotent, and
     * called by the destructor - an explicit call exists so the series ends at a point the
     * caller chooses rather than whenever the IO happens to be collected, and so a write
     * failure surfaces as an exception instead of only a log message.
     *
     * @warning Call this before deleting the output of a transient run. A live writer
     * finalizes on destruction, which **recreates** a file deleted underneath it; with the
     * append mode this IO uses, the next run then continues a series believed deleted and
     * the mistake surfaces one run later as a wrong step count.
     *
     * A subsequent @ref WriteModelPart simply opens the series again, appending to what is
     * on disk.
     */
    void CloseOutput();

    /**
     * @brief The number of transient steps this file's format reports.
     * @details Format-agnostic: backed by meshio++'s
     * `meshioplusplus::registry_read_metadata`, which every format goes through -
     * natively for the formats with their own time-series concept (currently
     * Exodus and XDMF temporal collections), falling back to a full read and
     * reporting no time values for the rest. Equivalent to
     * `GetTimeValues().size()`.
     *
     * Also detects a **file series** - the output of every format but XDMF, one
     * `<prefix><stem><postfix>_<label><ext>` file per step (see @ref ComposeOutputPath)
     * - which has no single file for `registry_read_metadata` to summarize: `mFileName`
     * itself is never written in that case. The series is preferred when both are
     * present; see @ref DetectFileSeriesTimeValues.
     * @return Number of transient steps available, 0 if none.
     */
    int GetNumberOfTimeSteps() const;

    /**
     * @brief The simulation time of each transient step this file's format reports.
     * @details The size of the returned vector matches @ref GetNumberOfTimeSteps.
     * Index `i` of the result is the time value of step `i`, the same indexing
     * meshio++'s `meshioplusplus::ReadOptions::mTimeStep` expects. Empty for a
     * format with no time-series concept, or a single-step file with no
     * recorded time. See @ref GetNumberOfTimeSteps for the file-series case.
     * @return Vector of simulation times, one per transient step, in file order.
     */
    std::vector<double> GetTimeValues() const;

    /**
     * @brief The 0-based index of the transient step whose time value matches @p TimeValue.
     * @details Linear scan over @ref GetTimeValues, matching the first entry
     * within an absolute tolerance of `1e-9`. The result is directly usable as
     * `meshioplusplus::ReadOptions::mTimeStep` for a single transient file; for a file
     * series it is the file's position among the sorted labels (see
     * @ref GetNumberOfTimeSteps), and resolving it back to a path is
     * `ComposeOutputPath("", <label as written by GetOutputLabel>)`.
     *
     * A file series only carries as much precision as its "label_precision" setting kept -
     * a `TimeValue` truer than that will not match within the `1e-9` tolerance.
     * @param TimeValue The simulation time to look up.
     * @return The 0-based step index, or -1 if no matching time value is found.
     */
    int GetTimeStepIndex(double TimeValue) const;

    /**
     * @brief The provenance block a file carries, if any.
     * @details meshio++ records how a file was produced (source, target format, encoding, the
     * operation chain) and every writer emits it, on by default since v10.17.0. This reads it
     * back through the same header-only metadata path @ref GetTimeValues uses.
     *
     * "recognised" distinguishes "meshio++ wrote this block" from "something left a comment at
     * the top of the file": the lines are reported either way, but only a block whose first
     * line is meshio++'s own tag format is claimed as its own. A file written by anything else
     * reports no lines and `false`.
     * @return `{"recognised" : bool, "lines" : [...]}`.
     */
    Parameters GetProvenance() const;

    /**
     * @brief What the last ".mdpa" read found that a model part cannot hold.
     * @details meshio++ v16.27.0 reads a whole production deck through its MdpaInfo side channel
     * instead of refusing it: top-level tables, `Begin Geometries`, `Begin Mesh <id>` blocks,
     * `SubModelPartData`/`Tables`, non-numeric `ModelPartData` and any other top-level block
     * (`Constraints`, ...) kept verbatim. None of it reaches the model part - it is reported here
     * so that its loss is visible rather than silent. Only filled when the read used
     * `"mdpa_keep_extra_blocks" : true` (by default such a deck is refused by name); "recognised"
     * is false until then. Since v16.29.0 the `SubModelPartGeometries`/`SubModelPartConstraints`
     * membership lists are kept too, counted here as ids over every sub model part.
     * @return `{"recognised", "number_of_tables", "number_of_geometry_blocks",
     * "number_of_mesh_blocks", "number_of_sub_model_parts_with_data",
     * "number_of_sub_model_part_geometry_ids", "number_of_sub_model_part_constraint_ids",
     * "model_part_data" : [keys],
     * "raw_blocks" : [headers], "skipped_constructs" : [...]}`.
     */
    Parameters GetMdpaInfo() const;

    /**
     * @brief The NURBS boundary representation behind the last read, as a summary.
     * @details Kratos CAD JSON, STEP and IGES files (and an ".mdpa" deck with a CAD JSON beside
     * it) describe trimmed NURBS faces, which a model part cannot hold: a read samples them into
     * surface cells (faces) and line cells (edges). With `"keep_brep" : true` (or
     * `"mdpa_cad_json"` for a deck) meshio++ also returns the exact geometry it sampled away,
     * and this reports what it holds - the geometry itself stays in meshio++ and is reached with
     * @ref MeshioPlusPlusIgaUtilities. "recognised" is false until such a read.
     * @return `{"recognised", "number_of_breps", "number_of_faces", "number_of_trimmed_faces",
     * "number_of_edges", "number_of_vertices", "number_of_patches"}`.
     */
    Parameters GetBrepInfo() const;

    /**
     * @brief The length unit the last read file stated, in metres per unit.
     * @details meshio++ v18.1.0 records it as `field_data["meshio:length_unit"]` for the formats
     * that carry one - UNV (dataset 164), Radioss (`/BEGIN`), USD (`metersPerUnit`), CGNS
     * (`DimensionalUnits`), MED and, always in millimetres, STEP and IGES - a colon-namespaced
     * name that never reaches a model part, hence this accessor. "length_unit" does the opposite
     * on a write: it states the unit the model part's coordinates are in, for the writers that
     * record one.
     * @return metres per unit, or 0 when the last read stated none (or nothing was read).
     */
    double GetLengthUnit() const;

    /**
     * @brief Writes the B-rep the last read kept as Kratos CAD JSON.
     * @details The exact trimmed NURBS geometry (faces, loops, edges, vertices, knot vectors,
     * weights) a `"keep_brep"` / `"mdpa_cad_json"` read held back, not the sampled cells - so a
     * CAD JSON, STEP or IGES file, or the sidecar of a deck, can be converted without going
     * through a lossy mesh. The file name is used as given (a series label is never added).
     * @param rFileName Where to write; ".cad.json" by convention.
     * @throws If the last read kept no B-rep.
     */
    void WriteBrep(const std::filesystem::path& rFileName) const;

    ///@}
    ///@name Input and output
    ///@{

    /// Turn back information as a string.
    std::string Info() const override;

    /// Print information about this object.
    void PrintInfo(std::ostream& rOStream) const override;

    /// Print object's data.
    void PrintData(std::ostream& rOStream) const override;

    ///@}

private:
    ///@name Member Variables
    ///@{

    std::filesystem::path mFileName; /// The file to read from / write to
    Parameters mParameters;          /// The configuration parameters

    meshioplusplus::MdpaInfo mMdpaInfo; /// The side-channel content of the last ".mdpa" read
    bool mMdpaInfoRead = false;         /// Whether mMdpaInfo was filled by a read

    meshioplusplus::BrepInfo mBrepInfo; /// The B-rep of the last CAD JSON/STEP/IGES (or ".mdpa" sidecar) read
    bool mBrepInfoRead = false;         /// Whether mBrepInfo was filled by a read
    double mLengthUnit = 0.0;           /// The length unit (metres per unit) the last read stated, 0 if none

    // Transient write state ("does the output buffer already exist?")
    IndexType mOutputStep = 0; /// Number of WriteModelPart calls performed

    /// Time-series writers for XDMF transient output, one per output target
    /// ("" = the root model part; sub model part suffixes when
    /// "output_sub_model_parts" is enabled)
    std::map<std::string, std::unique_ptr<meshioplusplus::XdmfTimeSeriesWriter>> mXdmfWriters;

#ifdef MESHIOPLUSPLUS_HAS_HDF5
    /// Time-series writers for VTKHDF transient output (same keys as @ref mXdmfWriters).
    /// Only a build of meshio++ with HDF5 declares the writer; the macro is a public compile
    /// definition of its target, so every translation unit sees the same class layout.
    std::map<std::string, std::unique_ptr<meshioplusplus::VtkhdfTimeSeriesWriter>> mVtkhdfWriters;
#endif

    /// Index writers for PVD transient output (same keys as @ref mXdmfWriters). Each step is
    /// a whole .vtu in the index's sibling directory, and the index is rewritten after every
    /// step, so a killed run still leaves a readable collection.
    std::map<std::string, std::unique_ptr<meshioplusplus::PvdSeriesWriter>> mPvdWriters;

    /// Series writers for Femap transient output (same keys as @ref mXdmfWriters): one
    /// neutral file holding the mesh once and one output set per step.
    std::map<std::string, std::unique_ptr<meshioplusplus::FemapSeriesWriter>> mFemapWriters;

    /// Series writers for the solver results formats (`xplt`, `lsdyna_d3plot`, `ansys_rst`,
    /// `marc_t19`, `nastran_h5`, `nastran_op2`, `radioss_anim`, `radioss_th`, `abaqus_fil`,
    /// `lsdyna_binout`, `frd`, `vtx`, `szplt`, `openfoam`; same keys as @ref mXdmfWriters): the
    /// mesh once and one state per step, in the format's own layout.
    std::map<std::string, std::unique_ptr<Internals::SeriesWriterBase>> mSeriesWriters;

    /// Buffered steps for GiD transient output, one entry per output target (the same keys
    /// @ref mXdmfWriters uses). meshio++'s write_gid_series *pulls* steps through a callback
    /// while this IO is *pushed* one per @ref WriteModelPart, so the steps are held here and
    /// the whole series is written in @ref CloseOutput. That costs one staged mesh per step in
    /// memory, unlike the XDMF writer which streams - "time_series" : "file_series" is the
    /// streaming alternative for a long run.
    std::map<std::string, std::vector<std::pair<double, meshioplusplus::Mesh>>> mGidSeries;

    /// Extrapolates the "gauss_point_variables_extrapolated_to_nodes" to nodal
    /// data before every write (created lazily at the first WriteModelPart)
    std::unique_ptr<IntegrationValuesExtrapolationToNodesProcess> mpGaussToNodesProcess;

    ///@}
    ///@name Private Operations
    ///@{

    /**
     * @brief The effective format name: the "format" setting, or the extension
     * default when it is "auto". Throws a descriptive error for formats
     * compiled out of this build.
     * @param CheckWritable If true additionally require a writer for the format.
     */
    std::string ResolveEffectiveFormat(const bool CheckWritable) const;

    /**
     * @brief The step/time label used for file-series names and XDMF time values.
     */
    std::string GetOutputLabel(const ModelPart& rModelPart) const;

    /**
     * @brief The <Time Value> written for a transient XDMF step.
     */
    double GetOutputTimeValue(const ModelPart& rModelPart) const;

    /**
     * @brief Whether elements are written (from the "entity_type" setting).
     */
    bool WritesElements() const;

    /**
     * @brief Whether conditions are written (from the "entity_type" setting).
     */
    bool WritesConditions() const;

    /**
     * @brief Composes the output path from the configured directory/stem,
     * "custom_name_prefix"/"custom_name_postfix", an optional target suffix
     * (sub model part output) and an optional step/time label:
     * <dir>/<prefix><stem><TargetSuffix><postfix>[_<Label>]<ext>.
     */
    std::filesystem::path ComposeOutputPath(
        const std::string& rTargetSuffix,
        const std::string& rLabel
        ) const;

    /**
     * @brief The sorted step labels of the root file series @ref ComposeOutputPath would
     * address, read back from disk.
     * @details The read-side counterpart of @ref ComposeOutputPath: scans `mFileName`'s
     * directory for every entry matching `<prefix><stem><postfix>_<label><ext>` - the
     * same naming @ref WriteTarget uses for the "file_series" case, with an empty target
     * suffix (the root model part; sub model part series are not detected) - parses each
     * `<label>` as a number and returns them sorted ascending. A non-numeric label (an
     * unrelated file sharing the extension, say) is silently skipped rather than failing
     * the whole scan. Empty when the directory does not exist or no entry matches.
     * @return The step labels, ascending. As written by "output_control_type" these are
     * either integer step numbers or, for "time", the physical time truncated to
     * "label_precision" digits.
     */
    std::vector<double> DetectFileSeriesTimeValues() const;

    /**
     * @brief Writes one output target (the root model part or one sub model
     * part) applying the "time_series" logic.
     */
    void WriteTarget(
        const ModelPart& rModelPart,
        const std::string& rTargetSuffix
        );

    /**
     * @brief Writes the model part to a concrete path in the given format
     * (single-shot, no transient logic).
     */
    void WriteStatic(
        const std::filesystem::path& rPath,
        const std::string& rFormatName,
        const ModelPart& rThisModelPart
        ) const;

    /**
     * @brief Transient XDMF write: creates or extends the temporal collection
     * of the target's file.
     */
    void WriteXdmfStep(
        const ModelPart& rThisModelPart,
        const std::string& rTargetSuffix
        );

    /**
     * @brief Transient VTKHDF write: creates or extends the target file's Steps.
     * @details The VTKHDF counterpart of @ref WriteXdmfStep: the static mesh is written
     * once and every step only adds its arrays. Requires an HDF5-enabled meshio++.
     */
    void WriteVtkhdfStep(
        const ModelPart& rThisModelPart,
        const std::string& rTargetSuffix
        );

    /**
     * @brief Transient PVD write: adds one step (a whole mesh) to the target's collection.
     * @details Unlike XDMF/VTKHDF a PVD series is not resumed: the first step of a new
     * instance starts the collection afresh.
     */
    void WritePvdStep(
        const ModelPart& rThisModelPart,
        const std::string& rTargetSuffix
        );

    /**
     * @brief Transient Femap write: adds one step (an output set) to the target's neutral file.
     * @details Like PVD, not resumed across instances.
     */
    void WriteFemapStep(
        const ModelPart& rThisModelPart,
        const std::string& rTargetSuffix
        );

    /**
     * @brief Transient write of a solver results format: adds one state to the target's series.
     * @details The writer is the format's own meshio++ `SeriesWriter`, created by the first call.
     * Like PVD and Femap, a series is not resumed across instances. Every step must have the first
     * one's points and cells.
     */
    void WriteSeriesStep(
        const ModelPart& rThisModelPart,
        const std::string& rTargetSuffix,
        const std::string& rFormatName
        );

    /**
     * @brief The meshio++ read options this instance's settings describe ("time_step",
     * "lenient", "select_piece"/"piece", "ghosts").
     */
    meshioplusplus::ReadOptions BuildReadOptions() const;

    /**
     * @brief Transient GiD write: buffers one step of the target's series.
     * @details Nothing reaches disk here - @ref CloseOutput drains the buffer through
     * meshio++'s write_gid_series, which needs every step up front (see @ref mGidSeries).
     */
    void WriteGidSeriesStep(
        const ModelPart& rThisModelPart,
        const std::string& rTargetSuffix
        );

    /**
     * @brief Writes every buffered GiD series to disk and clears the buffer.
     */
    void FlushGidSeries();

    /**
     * @brief The @ref Internals::FieldDataSelection this instance's settings describe.
     * @details The single place mapping the "nodal_solution_step_data_variables" family of
     * settings onto the vocabulary @ref Internals::CollectPointData / CollectCellData /
     * ModelPartToMeshWithData share with @ref MeshioPlusPlusMeshOperations.
     */
    Internals::FieldDataSelection GetFieldDataSelection() const;

    /**
     * @brief Builds a meshio++ mesh of the model part carrying the configured nodal and
     * cell data, used by the static writers.
     * @details A thin wrapper over @ref Internals::ModelPartToMeshWithData with this
     * instance's own settings.
     * @param rThisModelPart The model part to convert.
     * @return The staged mesh, data included.
     */
    meshioplusplus::Mesh BuildMeshWithData(const ModelPart& rThisModelPart) const;

    /**
     * @brief Collects the configured nodal variables, flags, node ids and extrapolated
     * gauss point results as flat point-data arrays (node container order).
     * @details A thin wrapper over @ref Internals::CollectPointData; kept as a separate
     * entry point for @ref WriteXdmfStep, which needs the arrays without a full mesh.
     */
    std::vector<meshioplusplus::XdmfTimeSeriesWriter::NamedArray> CollectPointData(const ModelPart& rThisModelPart) const;

    /**
     * @brief Collects the configured elemental/conditional variables, flags,
     * ids and gauss point results as flat cell-data arrays (element rows
     * first, then condition rows, zero-filled for the entity kind a variable
     * does not apply to).
     * @details A thin wrapper over @ref Internals::CollectCellData.
     */
    std::vector<meshioplusplus::XdmfTimeSeriesWriter::NamedArray> CollectCellData(const ModelPart& rThisModelPart) const;

    ///@}
    ///@name Un accessible methods
    ///@{

    /// Assignment operator.
    MeshioPlusPlusIO& operator=(MeshioPlusPlusIO const& rOther) = delete;

    /// Copy constructor.
    MeshioPlusPlusIO(MeshioPlusPlusIO const& rOther) = delete;

    ///@}

}; // Class MeshioPlusPlusIO

///@}

/// output stream function
inline std::ostream& operator << (std::ostream& rOStream,
                const MeshioPlusPlusIO& rThis)
{
    rThis.PrintInfo(rOStream);
    rOStream << std::endl;
    rThis.PrintData(rOStream);

    return rOStream;
}

///@}

}  // namespace Kratos.
