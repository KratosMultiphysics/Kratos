set(CMAKE_INCLUDE_CURRENT_DIR ON)

message("**** configuring KratosMeshioPlusPlusApplication ****")

################### PYBIND11
include(pybind11Tools)

# meshio++ (https://github.com/loumalouomega/meshioplusplus) is consumed as a normal,
# independently built external dependency - nothing is vendored into Kratos.
#
# Build and install it with the C++ API and the KRATOS mesh backend, e.g.:
#
#   cmake -S <meshioplusplus> -B build -DMESHIOPLUSPLUS_INSTALL_CPP=ON \
#         -DMESHIOPLUSPLUS_INSTALL_CPP_BACKENDS="KRATOS" \
#         -DMESHIOPLUSPLUS_MESH_BACKEND=KRATOS -DMESHIOPLUSPLUS_BUILD_PYTHON=OFF \
#         -DBUILD_SHARED_LIBS=ON -DCMAKE_BUILD_TYPE=Release
#   cmake --build build && cmake --install build --prefix <prefix>
#
# Upgrading from a meshio++ older than v23.0.0 requires rebuilding this application once: the
# C++ variants' SOVERSION is the ABI version, so the library this application needs is
# libmeshioplusplus_core_kratos.so.51 rather than an earlier .so.N.
#
# then point this configure at it with -Dmeshioplusplus_DIR=<prefix>/lib/cmake/meshioplusplus
#
# The pin is on the ABI version, not the release version. meshio++ carries
# MESHIOPLUSPLUS_ABI_VERSION, a binary-compatibility counter that moves only when the installed
# headers stop being compatible with an already-compiled consumer - so a release that provably
# cannot affect this application (v9.3.0 added one inline constexpr string) needs no rebuild,
# where a "X.Y.Z EXACT" pin would have forced one: v12.0.0 is a pure version-number bump over
# v11.6.0 and holds the ABI at 13, as v10.20.0 did over v10.19.0 at ABI 11.
#
# ABI 6 -> 11 is, unlike 3 -> 6, a run this application genuinely feels. Where ABI 5 and 6 came
# from format side-channel structs (MedInfo, OpenFoamInfo) it never names, 7 through 11 are all
# option/metadata structs it now passes by value: RefineOptions gained mRecordHierarchy (7),
# RemeshOptions grew twice (8, 9), SmoothMethod gained an explicit : std::uint8_t underlying
# type (10) and MeshMetadata gained the provenance fields (11, sizeof 256 -> 288).
#
# ABI 11 -> 13 touches this application far less: 12 (v10.35.0) is a Tier B ODR bump with no
# struct this application names changing size - NDArray::Size()'s inline body used to report 0
# for a rank-0 (scalar) array, so a 0-d field_data value was silently destroyed by every
# operation that clones a mesh; a plain relink against the new .so fixes it, no source change
# needed. 13 (v11.4.0) grows OpenFoamInfo (96 -> 128 bytes) with a new mRegion field for
# multi-region case selection, a struct this application does not name at ABI 11's level of
# integration (it reads OpenFOAM through the registry map, not the direct read_openfoam(...,
# OpenFoamInfo&) overload), so the layout change is inert until that overload is adopted.
#
# ABI 13 -> 16 is a rebuild, not a relink. 14 (v14.0.0) grows ReadOptions 56 -> 72 bytes with
# mPiece/mPieceSet, the piece selector of partitioned files; 15 (v15.0.0) puts mGhosts (a
# GhostPolicy) into its tail padding, so the size holds but a consumer built against v14 headers
# leaves that byte indeterminate. This application builds ReadOptions by value for every read,
# so both reach it. 16 (v16.0.0) appends CellType::Triangle7 before CellType::Custom, moving
# Custom 76 -> 77 and growing the inline cell-type tables; nothing here names either value, but
# the inlined tables are compiled into this application. Kratos has no seven-node triangle, so
# a triangle7 block (a Code_Aster TRIA7, say) still cannot become a ModelPart entity.
#
# v16.1.0 -> v16.13.0 holds ABI 16: every installed-header change is an addition (the release
# rows of meshio++'s doc/abi_reviews.md), so nothing already compiled here is affected.
#
# ABI 16 -> 18 changes no declaration this application names, but it is still a rebuild. 17
# (v16.14.0) is a Tier B change to inline bodies compiled into this application: NDArray now
# sizes through an overflow-checked AllocBytes and skips memset/memcpy for empty arrays.
# 18 (v16.16.0) changes layouts: the MESHIO backend's CellBlock keeps ragged blocks as CSR
# (mFlat/mRowOffsets/mFaceOffsets instead of nested vectors), and the detail:: facet, edge and
# distance tables became sorted vectors. The KRATOS backend's own members, ReadOptions,
# WriteOptions, MeshMetadata, CellType and every operation option and result struct used here
# are unchanged.
#
# ABI 18 -> 20 is a rebuild that this application feels in two places. 19 (v16.25.0) grows
# AgglomerateOptions (mMergeCoplanarFaces, mCoplanarAngleDeg, mMinSphericity) and
# AgglomerateResult (mNumFacesMerged, mNumRejected), both of which the "agglomerate" operation
# passes by value. 20 (v16.27.0) grows MdpaInfo (72 -> 216 bytes) with the blocks a Mesh cannot
# hold - top-level tables, geometries, Mesh blocks, sub model part data, text ModelPartData and
# raw blocks such as Constraints - and makes named Side regions survive the operations that split,
# merge or retype cells. v16.28.0 is reader hardening only and holds ABI 20.
#
# ABI 20 -> 25 is again a rebuild, and only one step of it reaches this application. 21 (v16.29.0)
# grows MdpaSubModelPart (80 -> 128 bytes) with mGeometryIds and mConstraintIds, the
# SubModelPartGeometries/SubModelPartConstraints membership lists; MdpaInfo stays 216 bytes, but
# its vector elements changed layout, and GetMdpaInfo() reads them. 22 (v16.29.0) grows GmshInfo
# (24 -> 48 bytes) with mPeriodic, a side channel this application does not name (periodic nodes
# go through match_periodic_nodes). 23 (v16.32.0) changes DistanceQuery, a detail:: type. 24
# (v16.34.0) and 25 (v16.36.0, which v16.37.0 and v16.38.0 grow again before any release carried
# it) grow RenderOptions for the terminal rasterizer, which has no meaning for a ModelPart. The
# rest of v16.29.0-v16.39.0 is additive: the frd, radioss_th and step writers, the svg and tikz
# readers, and the segment and fit_primitives operations (v16.39.0) this application exposes.
#
# ABI 25 -> 30 is a rebuild, and two steps of it reach this application. 26 (v16.40.0) appends the
# VTK Bezier cell types after CellType::Triangle7, so CellType::Custom moves 77 -> 84 and the
# inline cell-type tables compiled into this application grow; Kratos has no Bezier geometry, so a
# Bezier block still cannot become a ModelPart entity. 27 (v16.42.0) adds the B-rep and NURBS side
# channels (brep.hpp, nurbs.hpp) together with the cad_json and iges formats, and the BrepInfo
# overloads of read_mdpa/write_mdpa and the NurbsInfo ones of read_mfem/write_mfem this application
# now calls. 28, 29 and 30 (v16.42.0, v16.44.0, v17.2.0) only grow FitCadOptions and FitCadResult,
# which the "fit_cad" operation passes by value. v17.0.0 and v17.1.0 hold ABI 29. What the
# application adds on top of this: tessellate (in the C++ core since v16.42.0), fit_cad (v16.41.0),
# iga_evaluate/iga_refine/iga_sample (v16.43.0), the cad_json, iges and neuroglancer formats, and the
# solver results writers that came in v17.3.0 (they need no code: the registry serves them).
#
# ABI 30 -> 37 is a rebuild, and most of its steps reach this application. 31 (v17.9.0) grows
# SegmentOptions (96 -> 112 bytes) with mMethod/mTolerance, the primitive segmentation that
# "segment", "fit_primitives" and "fit_cad" pass by value; 32 (v17.11.0) and 33 (v17.12.0) grow
# FitCadOptions (56 -> 224 -> 288 bytes) and FitCadResult with the backend choice, the segmentation
# refinement and the freeform modes. 34 (v17.15.0), 35 (v17.22.0) and 36 (v17.23.0) grow the
# mesh_cad structs (MeshCadSurfaceOptions, MeshCadSizeSources, MeshCadSurfaceExtras) that
# MeshioPlusPlusIgaUtilities.MeshCad now fills, and 36 also VoxelOptions (mPlane, the 2-D variant),
# OctreeMeshOptions and FitCadOptions again. 37 (the v18.0.0 tag, held by v18.1.0) grows OptimizeVolumeOptions
# (40 -> 48 bytes) with mObjective/mMaxRingSize and changes optimize_volume's default output: the
# "worst" objective raises the least dihedral angle, "energy" is the former behaviour byte for byte.
# v18.1.0 holds ABI 37 (the v18.0.0 tag is already ABI 37, and v18.1.0 adds only headers): the
# release floor moves for parameterize, geodesic_distance, laplacian_eigenmodes, morph, untangle,
# prepare_metric, convert_coordinates, convex_hull, delaunay_2d, estimate_normals,
# reconstruct_surface, register_rigid and adjacency, and for the length units (field data
# "meshio:length_unit") and compressed input the registry now serves.
# The rest of the window is additive: octree (v17.8.0), primitives (v17.10.0), refine_patches and
# octree_mesh (v17.11.0-v17.12.0), mesh_cad (v17.13.0), the mmg, tetrahedralize, extrude, mirror,
# check_conformity, boundary_layer, project_to_cad and error_size operations and the medit_sol
# format (v17.23.0), find_intersections and thickness (v18.0.0), select and tet_to_poly/poly_to_tet
# (the v18.0.0 tag), and the per-format write options of step, xplt, abaqus_fil, lsdyna_binout and
# vtx (v17.4.0-v17.9.0). v18.0.0 also moved OpenCASCADE, Netgen and MMG behind a runtime provider
# registry; the built-in providers register themselves the first time an accessor is asked, so a
# C++ consumer calls nothing, and the capability queries (fit_cad_has_occt, mmg_available,
# tetrahedralize_has_netgen) answer at run time.
#
# ABI 37 -> 49 (v18.1.0 -> v21.1.0) is a rebuild, not a relink. 38 (v18.3.0) grows CadReadOptions
# (16 -> 32 bytes) and TetrahedralizeOptions (80 -> 112 bytes), both of which this application
# fills. 40 (v19.0.0) turns MeshCadSurfaceExtras::mModelTolerances and mVirtualFaces on by default,
# which "mesh_cad" follows, and grows OctreeMeshResult. 41 changes inline bodies of NDArray and the
# logger. 42 (v20.0.0) is a source break: the face counts of FitCadResult moved into its mCounts
# member. 43 grows FitPrimitivesOptions and FitPrimitivesResult; 44 to 46 (v20.0.0-v20.1.0) grow
# OpenFoamWriteOptions, RepairOptions, OctreeMeshOptions, OctreeMeshResult, FitCadOptions,
# FitCadResult and CadKernelProvider; 47 and 48 (v21.0.0) grow ExodusInfo and NurbsInfo; and 49
# (v21.1.0) appends CadKernelProvider::mReadCsg for the OpenSCAD reader. v21.2.0 and v21.3.0 hold ABI 49 (the GUI package and speed/memory work only).
#
# ABI 49 -> 51 (v21.2.0 -> v23.0.0) is a rebuild, not a relink. 50 (v22.0.0) grows CleanOptions,
# CleanResult, RepairOptions, EigenmodeOptions, GeodesicOptions, MeshOperatorOptions,
# SpectralDescriptorsOptions and UntangleResult (intrinsic Delaunay Laplacian option, weld rtol /
# point_data_merge, repair orient / max_hole_size / refine_holes, quadratic untangle counts), and
# adds the vtpd format, the diagnose / repair ladder suite (stitch, fill_holes,
# remove_degenerate_faces, split_non_manifold, resolve_self_intersections, fix_cell_orientation,
# wrap, repair_ladder) and recognize_holes. 51 (v23.0.0) grows TetrahedralizeOptions /
# TetrahedralizeResult (Native CDT backend and strict boundary), OptimizeVolumeOptions /
# OptimizeVolumeResult and AdaptVolumeOptions / AdaptVolumeResult (vertex insertion and cavity
# reconnection), OctreeMeshOptions / OctreeMeshResult (hex retries and balance), and
# RemeshVolumeResult (stuffing dihedral / warp-refused counts), and adds adapt_surface,
# delaunay_3d, Delaunay2dOptions, RemeshVolumeMethod::Stuffing and IsosurfaceMethod::Dual.
# v23.1.0 and v23.1.1 hold ABI 51: no installed header changes, and the vtu, pvtu and vtkhdf readers
# take the polyhedron layouts of the newer VTK versions (the release floor moves for them).
#
# A single ABI rather than a window, deliberately. Supporting several meant a
# MESHIOPLUSPLUS_VERSION_AT_LEAST guard per feature, and the operations this application now
# exposes (remesh v10.10.0, optimize_volume v10.14.0, estimate_error v10.2.0, the gid format
# v10.18-10.20, compute_curvature v10.37.0, repair/shrinkwrap/sobolev_deform v10.38.0,
# vtkhdf v14.0.0, pvtu/pvtp/pvd v15.0.0, pcd/xyz v15.1.0, lsdyna v15.2.0, frd v15.3.0,
# compute_normals/gltf v15.4.0, tensor_invariants/binary OpenFOAM v15.5.0, nastran_h5 v15.7.0,
# code_aster v16.0.0, mphbin v16.1.0) would have needed one each. ABI 16 is v16.0.0 onwards, so
# everything compiles unconditionally.
#
# There is one release floor on top of the ABI pin, because the format table and a few direct
# entry points this application calls only exist from later releases of that ABI: the Marc and
# Radioss writers, resolve_write_format, write_ensight(..., fortran) and FemapSeriesWriter came in
# v16.17.0, and WriteEncoding::RawAppended in v16.21.0 (the elmer/mfem/patran/z88 entry points
# and results formats go back to v16.2.0-v16.13.0). An older install is binary compatible
# but does not *have* those symbols, so it is refused here by release rather than failing at
# link time.
#
# Getting it wrong is not silent: the C++ variants' SOVERSION is the ABI version, and every
# consumer translation unit carries a link-time sentinel naming it, so a header/library skew is
# a link error rather than memory corruption. See meshio++'s doc/abi.md for the criterion.
# A meshio++ linked against a static OpenCASCADE (its build/build-occt.sh default) carries
# Threads::Threads in core_kratos's link interface, while its package config only finds Threads
# for TecIO builds; finding it here first keeps such an install usable.
find_package(Threads)
find_package(meshioplusplus CONFIG REQUIRED COMPONENTS CXX)

if(NOT MESHIOPLUSPLUS_ABI_VERSION EQUAL 51)
    message(FATAL_ERROR
        "MeshioPlusPlusApplication needs meshio++ ABI 51, but the install at "
        "'${meshioplusplus_DIR}' reports ABI ${MESHIOPLUSPLUS_ABI_VERSION} "
        "(release ${meshioplusplus_VERSION}). ABI 51 is meshio++ v23.0.0 onwards, and v23.1.1 holds it.")
endif()

if(meshioplusplus_VERSION VERSION_LESS 23.1.1)
    message(FATAL_ERROR
        "MeshioPlusPlusApplication needs meshio++ v23.1.1 or newer, but the install at "
        "'${meshioplusplus_DIR}' is "
        "release ${meshioplusplus_VERSION}.")
endif()

if(NOT TARGET meshioplusplus::core_kratos)
    message(FATAL_ERROR
        "MeshioPlusPlusApplication requires the meshio++ KRATOS mesh backend, but the install at "
        "'${meshioplusplus_DIR}' does not carry it (it shipped: ${MESHIOPLUSPLUS_MESH_BACKENDS}). "
        "Reconfigure meshio++ with -DMESHIOPLUSPLUS_INSTALL_CPP_BACKENDS=\"KRATOS\" (or a list "
        "including it).")
endif()

message(STATUS "meshio++ ${meshioplusplus_VERSION} (ABI ${MESHIOPLUSPLUS_ABI_VERSION}): "
               "backends '${MESHIOPLUSPLUS_MESH_BACKENDS}', "
               "parallel '${MESHIOPLUSPLUS_PARALLEL_BACKEND}', HDF5 '${MESHIOPLUSPLUS_WITH_HDF5}', "
               "netCDF '${MESHIOPLUSPLUS_WITH_NETCDF}', ADIOS2 '${MESHIOPLUSPLUS_WITH_ADIOS2}', "
               "TecIO '${MESHIOPLUSPLUS_WITH_TECIO}', bzip2 '${MESHIOPLUSPLUS_WITH_BZIP2}', "
               "OpenCASCADE '${MESHIOPLUSPLUS_WITH_OCCT}', Netgen '${MESHIOPLUSPLUS_WITH_NETGEN}', "
               "MMG '${MESHIOPLUSPLUS_WITH_MMG}'")

include_directories( ${KRATOS_SOURCE_DIR}/kratos )

## MeshioPlusPlus Core sources
file(GLOB_RECURSE KRATOS_MESHIOPLUSPLUS_APPLICATION_CORE
    ${CMAKE_CURRENT_SOURCE_DIR}/meshioplusplus_application.cpp
    ${CMAKE_CURRENT_SOURCE_DIR}/custom_io/*.cpp
    ${CMAKE_CURRENT_SOURCE_DIR}/custom_utilities/*.cpp
    ${CMAKE_CURRENT_SOURCE_DIR}/custom_modelers/*.cpp
)

## MeshioPlusPlus testing sources
if(${KRATOS_BUILD_TESTING} MATCHES ON)
    file(GLOB_RECURSE KRATOS_MESHIOPLUSPLUS_APPLICATION_TESTING_SOURCES ${CMAKE_CURRENT_SOURCE_DIR}/tests/*.cpp)
    kratos_add_gtests(TARGET KratosMeshioPlusPlusCore SOURCES "${KRATOS_MESHIOPLUSPLUS_APPLICATION_TESTING_SOURCES}" USE_CUSTOM_MAIN)
endif(${KRATOS_BUILD_TESTING} MATCHES ON)

## MeshioPlusPlus python interface sources
file(GLOB_RECURSE KRATOS_MESHIOPLUSPLUS_APPLICATION_PYTHON_INTERFACE ${CMAKE_CURRENT_SOURCE_DIR}/custom_python/*.cpp)

add_library(KratosMeshioPlusPlusCore SHARED ${KRATOS_MESHIOPLUSPLUS_APPLICATION_CORE})
target_link_libraries(KratosMeshioPlusPlusCore PUBLIC KratosCore meshioplusplus::core_kratos)
set_target_properties(KratosMeshioPlusPlusCore PROPERTIES COMPILE_DEFINITIONS "KRATOS_MESHIOPLUSPLUS_APPLICATION=EXPORT,API")

# meshio++ requires C++20; KratosCore may be built with an older standard, so require it here.
target_compile_features(KratosMeshioPlusPlusCore PUBLIC cxx_std_20)

# The library version is not available through the C++ API (mio_version() is C-API only),
# so it is passed through from the CMake package for the start-up log message.
target_compile_definitions(KratosMeshioPlusPlusCore PRIVATE KRATOS_MESHIOPLUSPLUS_VERSION="${meshioplusplus_VERSION}")

###############################################################
## define library Kratos which defines the basic python interface
pybind11_add_module(KratosMeshioPlusPlusApplication MODULE THIN_LTO ${KRATOS_MESHIOPLUSPLUS_APPLICATION_PYTHON_INTERFACE})
target_link_libraries(KratosMeshioPlusPlusApplication PRIVATE KratosMeshioPlusPlusCore)
set_target_properties(KratosMeshioPlusPlusApplication PROPERTIES PREFIX "")

# changing the .dll suffix to .pyd (Windows)
if(${CMAKE_SYSTEM_NAME} MATCHES "Windows")
    set_target_properties(KratosMeshioPlusPlusApplication PROPERTIES SUFFIX .pyd)
endif(${CMAKE_SYSTEM_NAME} MATCHES "Windows")

# changing the .dylib suffix to .so (OS X)
if(${CMAKE_SYSTEM_NAME} MATCHES "Darwin")
    set_target_properties(KratosMeshioPlusPlusApplication PROPERTIES SUFFIX .so)
endif(${CMAKE_SYSTEM_NAME} MATCHES "Darwin")

# Add to the KratosMultiphisics Python module
kratos_python_install(${INSTALL_PYTHON_USING_LINKS} ${CMAKE_CURRENT_SOURCE_DIR}/MeshioPlusPlusApplication.py KratosMultiphysics/MeshioPlusPlusApplication/__init__.py )
kratos_python_install(${INSTALL_PYTHON_USING_LINKS} ${CMAKE_CURRENT_SOURCE_DIR}/python_registry_lists.py KratosMultiphysics/MeshioPlusPlusApplication/python_registry_lists.py )

# Install python files
get_filename_component (CURRENT_DIR_NAME ${CMAKE_CURRENT_SOURCE_DIR} NAME)
kratos_python_install_directory(${INSTALL_PYTHON_USING_LINKS} ${CMAKE_CURRENT_SOURCE_DIR}/python_scripts KratosMultiphysics/${CURRENT_DIR_NAME} )

# Kratos Testing. Install everything except sources to ensure that reference and configuration files are copied.
if(${INSTALL_TESTING_FILES} MATCHES ON )
    get_filename_component (CURRENT_DIR_NAME ${CMAKE_CURRENT_SOURCE_DIR} NAME)
    install(DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/tests DESTINATION applications/${CURRENT_DIR_NAME}
        PATTERN "*.git" EXCLUDE
        PATTERN "*.c" EXCLUDE
        PATTERN "*.h" EXCLUDE
        PATTERN "*.cpp" EXCLUDE
        PATTERN "*.hpp" EXCLUDE
  )
endif(${INSTALL_TESTING_FILES} MATCHES ON)

# Install targets
install(TARGETS KratosMeshioPlusPlusCore DESTINATION libs)
install(TARGETS KratosMeshioPlusPlusApplication DESTINATION libs)

# Where the meshio++ shared library actually lives, needed both for the RPATH below and for
# the optional TPL copy further down.
get_target_property(MESHIOPLUSPLUS_CORE_LOCATION meshioplusplus::core_kratos IMPORTED_LOCATION_RELEASE)
if(NOT MESHIOPLUSPLUS_CORE_LOCATION)
    get_target_property(MESHIOPLUSPLUS_CORE_LOCATION meshioplusplus::core_kratos IMPORTED_LOCATION)
endif()
if(MESHIOPLUSPLUS_CORE_LOCATION)
    get_filename_component(MESHIOPLUSPLUS_LIB_DIR "${MESHIOPLUSPLUS_CORE_LOCATION}" DIRECTORY)
endif()

# Kratos installs with an RPATH of just "$ORIGIN", which is enough for its own libraries but
# not for meshio++: it is an external dependency that normally lives in its own prefix
# (~/.local/meshioplusplus, /opt/..., a Conan cache), none of which the dynamic linker
# searches by default. Without its directory recorded here, importing the Python module
# fails with "libmeshioplusplus_core_kratos.so.0: cannot open shared object file" unless the
# user sets LD_LIBRARY_PATH by hand. $ORIGIN is kept first so an INSTALL_TPL_LIBRARIES copy
# in libs/ still wins.
#
# The same holds for the shared libraries meshio++ passes on to its consumers (its exported
# target links e.g. adios2::cxx publicly, so this application NEEDs it directly): one that
# lives outside the linker's implicit directories - a source-built ADIOS2 in ~/.local, say -
# gets its directory recorded too. The gtest executable, which links meshio++ just as
# directly, gets the same directories on top of its own.
set(MESHIOPLUSPLUS_RUNTIME_DIRS "")
if(MESHIOPLUSPLUS_LIB_DIR)
    list(APPEND MESHIOPLUSPLUS_RUNTIME_DIRS "${MESHIOPLUSPLUS_LIB_DIR}")
endif()
# Its private shared dependencies count too: the linker resolves them when linking an executable
# (the gtest one), and the loader when importing the module. MMG arrives as a link-dependent
# imported target, Netgen as the plain library paths its Find module reports.
get_target_property(MESHIOPLUSPLUS_LINKED meshioplusplus::core_kratos INTERFACE_LINK_LIBRARIES)
get_target_property(MESHIOPLUSPLUS_LINK_DEPENDENT meshioplusplus::core_kratos IMPORTED_LINK_DEPENDENT_LIBRARIES_RELEASE)
if(NOT MESHIOPLUSPLUS_LINK_DEPENDENT)
    get_target_property(MESHIOPLUSPLUS_LINK_DEPENDENT meshioplusplus::core_kratos IMPORTED_LINK_DEPENDENT_LIBRARIES)
endif()
set(MESHIOPLUSPLUS_DEPENDENCIES "")
foreach(MESHIOPLUSPLUS_LIST IN ITEMS MESHIOPLUSPLUS_LINKED MESHIOPLUSPLUS_LINK_DEPENDENT NETGEN_LIBRARIES)
    if(${MESHIOPLUSPLUS_LIST})
        list(APPEND MESHIOPLUSPLUS_DEPENDENCIES ${${MESHIOPLUSPLUS_LIST}})
    endif()
endforeach()
foreach(MESHIOPLUSPLUS_DEPENDENCY IN LISTS MESHIOPLUSPLUS_DEPENDENCIES)
    set(MESHIOPLUSPLUS_DEPENDENCY_LOCATION "")
    if(TARGET "${MESHIOPLUSPLUS_DEPENDENCY}")
        get_target_property(MESHIOPLUSPLUS_DEPENDENCY_TYPE "${MESHIOPLUSPLUS_DEPENDENCY}" TYPE)
        if(MESHIOPLUSPLUS_DEPENDENCY_TYPE STREQUAL "SHARED_LIBRARY")
            get_target_property(MESHIOPLUSPLUS_DEPENDENCY_LOCATION "${MESHIOPLUSPLUS_DEPENDENCY}" IMPORTED_LOCATION_RELEASE)
            if(NOT MESHIOPLUSPLUS_DEPENDENCY_LOCATION)
                get_target_property(MESHIOPLUSPLUS_DEPENDENCY_LOCATION "${MESHIOPLUSPLUS_DEPENDENCY}" IMPORTED_LOCATION)
            endif()
        endif()
    elseif(IS_ABSOLUTE "${MESHIOPLUSPLUS_DEPENDENCY}" AND MESHIOPLUSPLUS_DEPENDENCY MATCHES "\\.so")
        set(MESHIOPLUSPLUS_DEPENDENCY_LOCATION "${MESHIOPLUSPLUS_DEPENDENCY}")
    endif()
    if(MESHIOPLUSPLUS_DEPENDENCY_LOCATION)
        get_filename_component(MESHIOPLUSPLUS_DEPENDENCY_DIR "${MESHIOPLUSPLUS_DEPENDENCY_LOCATION}" DIRECTORY)
        if(NOT MESHIOPLUSPLUS_DEPENDENCY_DIR IN_LIST CMAKE_CXX_IMPLICIT_LINK_DIRECTORIES)
            list(APPEND MESHIOPLUSPLUS_RUNTIME_DIRS "${MESHIOPLUSPLUS_DEPENDENCY_DIR}")
        endif()
    endif()
endforeach()
list(REMOVE_DUPLICATES MESHIOPLUSPLUS_RUNTIME_DIRS)
if(MESHIOPLUSPLUS_RUNTIME_DIRS AND NOT WIN32)
    set_target_properties(KratosMeshioPlusPlusCore KratosMeshioPlusPlusApplication PROPERTIES
        INSTALL_RPATH "$ORIGIN;${MESHIOPLUSPLUS_RUNTIME_DIRS}")
    if(TARGET KratosMeshioPlusPlusCoreTest)
        set_property(TARGET KratosMeshioPlusPlusCoreTest APPEND PROPERTY
            INSTALL_RPATH "${MESHIOPLUSPLUS_RUNTIME_DIRS}")
        foreach(MESHIOPLUSPLUS_RUNTIME_DIR IN LISTS MESHIOPLUSPLUS_RUNTIME_DIRS)
            target_link_options(KratosMeshioPlusPlusCoreTest PRIVATE "LINKER:-rpath-link,${MESHIOPLUSPLUS_RUNTIME_DIR}")
        endforeach()
    endif()
endif()

# Install dependent libraries (the meshio++ shared library and, when it was built against
# them, its own HDF5/netCDF dependencies are resolved by the dynamic linker at load time).
if(${INSTALL_TPL_LIBRARIES} MATCHES ON)
    if(MESHIOPLUSPLUS_CORE_LOCATION)
        if(WIN32)
            install(DIRECTORY "${MESHIOPLUSPLUS_LIB_DIR}/" DESTINATION libs FILES_MATCHING PATTERN "*meshioplusplus*.dll")
        elseif(APPLE)
            install(DIRECTORY "${MESHIOPLUSPLUS_LIB_DIR}/" DESTINATION libs FILES_MATCHING PATTERN "*meshioplusplus*.dylib")
        else()
            file(GLOB MESHIOPLUSPLUS_LIB_FILES "${MESHIOPLUSPLUS_LIB_DIR}/*meshioplusplus*.so*")
            install(FILES ${MESHIOPLUSPLUS_LIB_FILES} DESTINATION libs)
        endif()
    endif()
endif()

# Define custom targets
set(KRATOS_KERNEL "${KRATOS_KERNEL};KratosMeshioPlusPlusCore" PARENT_SCOPE)
set(KRATOS_PYTHON_INTERFACE "${KRATOS_PYTHON_INTERFACE};KratosMeshioPlusPlusApplication" PARENT_SCOPE)
