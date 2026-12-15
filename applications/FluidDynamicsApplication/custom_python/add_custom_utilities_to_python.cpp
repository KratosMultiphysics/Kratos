//    |  /           |
//    ' /   __| _` | __|  _ \   __|
//    . \  |   (   | |   (   |\__ `
//   _|\_\_|  \__,_|\__|\___/ ____/
//                   Multi-Physics
//
//  License:		 BSD License
//					 Kratos default license: kratos/license.txt
//
//  Main authors:    Jordi Cotela
//
//


// System includes

// External includes

// Project includes
#include "custom_python/add_custom_utilities_to_python.h"
#include "processes/process.h"
#include "includes/model_part.h"

#include "spaces/default_spaces.h"
#include "linear_solvers/linear_solver.h"

#include "custom_utilities/fluid_auxiliary_utilities.h"
#include "custom_utilities/flow_forces_and_moments_utilities.h"
#include "custom_utilities/dynamic_smagorinsky_utilities.h"
#include "custom_utilities/estimate_dt_utilities.h"
#include "custom_utilities/fluid_characteristic_numbers_utilities.h"
#include "custom_utilities/fluid_mesh_utilities.h"
#include "custom_utilities/fractional_step_settings_periodic.h"
#include "custom_utilities/fractional_step_settings.h"
#include "custom_utilities/integration_point_to_node_transformation_utility.h"
#include "custom_utilities/periodic_condition_utilities.h"
#include "custom_utilities/compressible_element_rotation_utility.h"
#include "custom_utilities/acceleration_limitation_utilities.h"
#include "custom_utilities/fluid_test_utilities.h"
#include "custom_utilities/two_fluid_phase_velocity_sampler.h"
#include "custom_utilities/piecewise_linear_interface_search.h"
#include "custom_utilities/height_contour_extraction_utilities.h"
#include "custom_utilities/level_set_gradient_diagnostics.h"
#include "custom_utilities/qsvms_gap_element_utility.h"
#include "custom_utilities/qsvms_free_dof_residual_criteria.h"
#include "custom_utilities/general_contour_connectivity.h"
#include "custom_utilities/general_contour_overlay.h"
#include "custom_utilities/fixed_solid_phase_overlay.h"
#include "custom_utilities/fixed_solid_boundary_segments.h"
#include "custom_utilities/fixed_solid_gap_ownership.h"
#include "custom_utilities/fixed_solid_gap_assembly.h"
#include "custom_utilities/gap_velocity_history_projection.h"
#include "custom_utilities/p1_water_velocity_projection.h"
#include "custom_utilities/fixed_solid_boundary_assembly.h"
#include "custom_utilities/fixed_solid_interface_assembly.h"
#include "custom_utilities/fixed_solid_contour_clipping.h"
#include "custom_utilities/fixed_solid_level_set_area.h"
#include "custom_utilities/isolated_water_cleanup_utility.h"
#include "custom_utilities/qsvms_diagnostic_builder.h"
#include "custom_utilities/convection_predictor_gap_utility.h"
#include "custom_elements/data_containers/time_integrated_qs_vms/time_integrated_qs_vms_data.h"

#include "utilities/split_tetrahedra.h"


namespace Kratos
{

namespace Python
{

void  AddCustomUtilitiesToPython(pybind11::module& m)
{
    namespace py = pybind11;

    using QsvmsBuilderBase = BuilderAndSolver<DefaultSparseSpaceType, DefaultLocalSpaceType,
        LinearSolver<DefaultSparseSpaceType, DefaultLocalSpaceType>>;
    py::class_<QsvmsDiagnosticBuilder, QsvmsDiagnosticBuilder::Pointer, QsvmsBuilderBase>(m, "QsvmsDiagnosticBuilder")
        .def(py::init<QsvmsDiagnosticBuilder::LinearSolverType::Pointer>(), py::arg("linear_solver"))
        .def("GetRecords", &QsvmsDiagnosticBuilder::GetRecords, py::return_value_policy::copy)
        .def("GetFailureStage", &QsvmsDiagnosticBuilder::GetFailureStage, py::return_value_policy::copy)
        .def("GetTimings", &QsvmsDiagnosticBuilder::GetTimings, "Return assembly and linear solve wall times and counts.");

    using CriteriaBase = ConvergenceCriteria<DefaultSparseSpaceType, DefaultLocalSpaceType>;
    py::class_<QsvmsFreeDofResidualCriteria, QsvmsFreeDofResidualCriteria::Pointer, CriteriaBase>(
        m, "QsvmsFreeDofResidualCriteria")
        .def(py::init<double>(), py::arg("maximum_free_residual"))
        .def("GetLastResidual", &QsvmsFreeDofResidualCriteria::GetLastResidual,
             "Return the latest reassembled free-DOF infinity norm.")
        .def("GetPressureResiduals", &QsvmsFreeDofResidualCriteria::GetPressureResiduals,
             "Return the latest sums of all pressure residuals and fixed pressure residuals.")
        .def("GetHistory", &QsvmsFreeDofResidualCriteria::GetHistory, py::return_value_policy::copy,
             "Return iteration, residual, velocity and increment maxima.");

    using OverlayTopology = GeneralContourOverlay::MeshTopology;
    py::class_<OverlayTopology>(m, "GeneralContourMeshTopology")
        .def(py::init<const ModelPart&, const ModelPart&, double,
                     const FixedSolidPolygonClipping::Polygons&, bool, const FixedSolidPolygonClipping::Polygons&>(),
             py::arg("fluid_patch"), py::arg("level_set_part"), py::arg("tolerance"),
             py::arg("excluded_solids") = FixedSolidPolygonClipping::Polygons{},
             py::arg("fluid_body_fitted") = false, py::arg("solids") = FixedSolidPolygonClipping::Polygons{},
             py::keep_alive<1, 2>(), py::keep_alive<1, 3>())
        .def("Matches", &OverlayTopology::Matches,
             "Check that the fixed mesh topology belongs to these model parts and tolerance.");
    m.def("BuildGeneralContourWaterOwnership", &GeneralContourConnectivity::BuildWaterOwnership,
          py::arg("topology"), "Clip water and build the gap ownership on the fixed meshes.");

    m.def("BuildGeneralContourWaterOverlay", &GeneralContourOverlay::Build,
          py::arg("fluid_patch"), py::arg("level_set_part"), py::arg("tolerance"),
          py::arg("positive_phase") = false, py::arg("excluded_solids") = FixedSolidPolygonClipping::Polygons{},
          py::arg("fluid_body_fitted") = false,
          "Clip a P1 phase into Cartesian Q1 cells without modifying DISTANCE.");

    m.def("BuildFixedSolidPhaseOverlay", &FixedSolidPhaseOverlay::Build,
          py::arg("fluid_patch"), py::arg("level_set_part"), py::arg("solids"), py::arg("tolerance"),
          py::arg("body_fitted") = false, py::arg("fluid_body_fitted") = false,
          "Return physical water and air polygons with fixed solids removed; does not create solver entities.");

    m.def("ProjectGapVelocityHistory", &GapVelocityHistoryProjection::Apply,
          py::arg("water"), py::arg("computing"), py::arg("pieces"), py::arg("parents"),
          py::arg("bulk_cells"), py::arg("history"), py::arg("historical_gap_cells"),
          py::arg("weak_wall_nodes"), py::arg("slot"), py::arg("gap_basis"), py::arg("tolerance"),
          "Project one transferred velocity history on the physical support of switched Q1 parents.");

    m.def("ClipFixedSolidContours", &FixedSolidContourClipping::Clip,
          py::arg("contours"), py::arg("solids"), py::arg("tolerance"),
          "Clip oriented interface chains to the exterior of fixed solids.");
    m.def("FixedSolidContainsPoint", &FixedSolidPolygonClipping::ContainsPoint,
          py::arg("solids"), py::arg("point"), "Test whether a point is inside or on a fixed solid.");
    m.def("FixedSolidContainsInteriorPoint", &FixedSolidPolygonClipping::ContainsInteriorPoint,
          py::arg("solids"), py::arg("point"), "Test whether a point is strictly inside a fixed solid.");
    m.def("FixedSolidSegmentCrossesInterior", &FixedSolidPolygonClipping::SegmentCrossesInterior,
          py::arg("start"), py::arg("end"), py::arg("solid"),
          "Test whether an open segment crosses the interior of a fixed solid polygon.");
    m.def("FixedSolidLevelSetWaterArea", &FixedSolidLevelSetArea::WaterArea,
          py::arg("level_set_part"), py::arg("solids"), "Integrate the negative P1 phase outside fixed solids.");
    m.def("RemoveSmallIsolatedWater2D",
          [](ModelPart& rLevelSet, const ModelPart& rFluid,
             const IsolatedWaterCleanupUtility2D::Contours& rSolids,
             const IsolatedWaterCleanupUtility2D::Contours& rContours, double Tolerance,
             const py::function& rExtractor, bool RemoveWater, double AreaFactor) {
              return IsolatedWaterCleanupUtility2D::Execute(
                  rLevelSet, rFluid, rSolids, rContours, Tolerance,
                  [&rExtractor]() { return rExtractor().cast<IsolatedWaterCleanupUtility2D::Contours>(); }, RemoveWater, AreaFactor);
          }, py::arg("level_set_part"), py::arg("fluid_patch"), py::arg("solids"),
          py::arg("contours"), py::arg("tolerance"), py::arg("extract_contours"), py::arg("remove_water") = true,
          py::arg("area_factor") = std::numbers::pi_v<double>,
          "Remove eligible closed water droplets or enclosed air bubbles and report water-area change.");
    m.def("RemoveSmallWallAttachedWater2D",
          [](ModelPart& rLevelSet, const ModelPart& rFluid,
             const IsolatedWaterCleanupUtility2D::Contours& rSolids,
             const IsolatedWaterCleanupUtility2D::Contours& rContours, double Tolerance,
             const py::function& rExtractor, double MinimumParentWaterFraction,
             bool BodyFitted, bool FluidBodyFitted, double AreaFactor) {
              return IsolatedWaterCleanupUtility2D::ExecuteWallAttached(
                  rLevelSet, rFluid, rSolids, rContours, Tolerance,
                  [&rExtractor]() { return rExtractor().cast<IsolatedWaterCleanupUtility2D::Contours>(); },
                  MinimumParentWaterFraction, BodyFitted, FluidBodyFitted, nullptr, AreaFactor);
          }, py::arg("level_set_part"), py::arg("fluid_patch"), py::arg("solids"),
          py::arg("contours"), py::arg("tolerance"), py::arg("extract_contours"),
          py::arg("minimum_parent_water_fraction"), py::arg("body_fitted") = false,
          py::arg("fluid_body_fitted") = false,
          py::arg("area_factor") = std::numbers::pi_v<double>,
          "Remove small wall-attached water components without a qualifying parent.");
    m.def("RemoveSmallWallAttachedWaterWithOverlay2D",
          [](ModelPart& rLevelSet, const ModelPart& rFluid,
             const IsolatedWaterCleanupUtility2D::Contours& rSolids,
             const IsolatedWaterCleanupUtility2D::Contours& rContours, double Tolerance,
             const py::function& rExtractor, double MinimumParentWaterFraction,
             bool BodyFitted, bool FluidBodyFitted, const FixedSolidPhaseOverlay::Result& rOverlay, double AreaFactor) {
              return IsolatedWaterCleanupUtility2D::ExecuteWallAttached(
                  rLevelSet, rFluid, rSolids, rContours, Tolerance,
                  [&rExtractor]() { return rExtractor().cast<IsolatedWaterCleanupUtility2D::Contours>(); },
                  MinimumParentWaterFraction, BodyFitted, FluidBodyFitted, &rOverlay, AreaFactor);
          }, py::arg("level_set_part"), py::arg("fluid_patch"), py::arg("solids"),
          py::arg("contours"), py::arg("tolerance"), py::arg("extract_contours"),
          py::arg("minimum_parent_water_fraction"), py::arg("body_fitted"), py::arg("fluid_body_fitted"),
          py::arg("overlay"), py::arg("area_factor") = std::numbers::pi_v<double>,
          "Remove small wall-attached water using the current physical overlay.");
    m.def("FixedSolidLevelSetGradientDeviation", &FixedSolidLevelSetArea::GradientDeviation,
          py::arg("level_set_part"), py::arg("solids"), py::arg("layers"),
          "Measure P1 level-set gradient deviation on the physical fluid domain.");
    m.def("FixedSolidOnlyLevelSetElements", &FixedSolidLevelSetArea::SolidOnlyElements,
          py::arg("level_set_part"), py::arg("solids"),
          "Find level-set elements with no positive physical-fluid area.");

    m.def("BuildFixedSolidBoundarySegments", &FixedSolidBoundarySegments::Build,
          py::arg("fluid_patch"), py::arg("overlay"), py::arg("solids"), py::arg("tolerance"),
          py::arg("topology") = nullptr,
          "Classify exposed solid edges by phase and fluid cell; does not create boundary conditions.");

    m.def("BuildFixedSolidGapOwnership", [](const ModelPart& rPhase, const FixedSolidPhaseOverlay::Result& rOverlay,
          const FixedSolidPolygonClipping::Polygons& rSolids, int Phase, double Tolerance,
          bool RequireWall, bool AllowCut, double MinimumFraction, double AdaptiveMinimumFraction,
          const std::array<bool, 4>& rClosedWalls, const OverlayTopology* pTopology) {
              return FixedSolidGapOwnership::Build(rPhase, rOverlay, rSolids, Phase, Tolerance,
                                                    RequireWall, AllowCut, MinimumFraction, AdaptiveMinimumFraction,
                                                    rClosedWalls, pTopology);
          },
          py::arg("phase_patch"), py::arg("overlay"), py::arg("solids"), py::arg("phase"), py::arg("tolerance"),
          py::arg("require_wall_adjacent") = true,
          py::arg("allow_partially_filled_parents") = false, py::arg("minimum_parent_water_fraction") = 0.7,
          py::arg("adaptive_minimum_water_fraction") = 0.0,
          py::arg("closed_walls") = std::array<bool, 4>{{true, true, true, true}},
          py::arg("topology") = nullptr,
          "Assign connected solid-free parents and prepare gap triangle and connector records.");

    m.def("BuildFixedSolidWaterOwnership", [](const OverlayTopology& rTopology, bool RequireWall, bool AllowCut,
          double MinimumFraction, double AdaptiveMinimumFraction, const std::array<bool, 4>& rClosedWalls) {
              auto overlay = FixedSolidPhaseOverlay::BuildOnTopology(rTopology);
              auto ownership = FixedSolidGapOwnership::Build(
                  rTopology.mrFluid, overlay, rTopology.Solids, 0, rTopology.mTolerance,
                  RequireWall, AllowCut, MinimumFraction, AdaptiveMinimumFraction, rClosedWalls, &rTopology);
              const auto boundary = FixedSolidBoundarySegments::Build(
                  rTopology.mrFluid, overlay, rTopology.Solids, rTopology.mTolerance, &rTopology);
              auto wet_boundary = FixedSolidGapOwnership::AssignBoundaryParents(boundary, ownership, 0, rTopology.mTolerance);
              return std::make_tuple(std::move(overlay), std::move(ownership), std::move(wet_boundary));
          },
          py::arg("topology"), py::arg("require_wall_adjacent"), py::arg("allow_partially_filled_parents"),
          py::arg("minimum_parent_water_fraction"), py::arg("adaptive_minimum_water_fraction"),
          py::arg("closed_walls"), "Clip both phases and build fixed-solid water ownership on the fixed meshes.");

    m.def("AssignFixedSolidBoundaryParents", &FixedSolidGapOwnership::AssignBoundaryParents,
          py::arg("boundary"), py::arg("ownership"), py::arg("phase"), py::arg("tolerance"),
          "Partition fixed-solid boundary segments by their adjacent phase parent.");

    m.def("FindFixedSolidTankBoundaryParents", &FixedSolidGapOwnership::TankBoundaryParents,
          py::arg("phase_patch"), py::arg("ownership"), py::arg("phase"), py::arg("tolerance"),
          "Return tank-wall segments belonging to each physical phase parent.");

    m.def("AssembleFixedSolidGapPhase", &FixedSolidGapAssembly::BuildPhase,
          py::arg("phase_patch"), py::arg("bulk"), py::arg("gap"), py::arg("connectors"),
          py::arg("properties"), py::arg("ownership"),
          "Create bulk, QSVMS gap triangles and connectors from fixed-solid ownership records.");

    m.def("AssembleFixedSolidNoSlip", &FixedSolidBoundaryAssembly::BuildNoSlip,
          py::arg("phase_patch"), py::arg("destination"), py::arg("segments"), py::arg("tolerance"),
          "Create no-slip reconstructed-boundary conditions for parent-associated solid segments.");

    m.def("PrepareFixedSolidTwoPhaseInterfaces", &FixedSolidInterfaceAssembly::Prepare,
          py::arg("contours"), py::arg("solids"), py::arg("water_ownership"), py::arg("air_ownership"),
          py::arg("tolerance"), "Clip phase contours and partition interfaces by both parent fields.");
    m.def("AssembleFixedSolidTwoPhaseInterfaces", &FixedSolidInterfaceAssembly::Build,
          py::arg("water_patch"), py::arg("air_patch"), py::arg("destination"), py::arg("properties"),
          py::arg("contours"), py::arg("solids"), py::arg("water_ownership"), py::arg("air_ownership"),
          py::arg("tolerance"), "Create QSVMS water-air conditions on physical interface segments.");

    m.def("FindGeneralContourSharedEdges", &GeneralContourConnectivity::FindSharedEdges,
          py::arg("phase"), py::arg("pieces"), py::arg("tolerance"),
          "Find shared water-polygon edges using Cartesian cell adjacency.");
    m.def("AssignGeneralContourWaterParents", &GeneralContourConnectivity::AssignParents,
          py::arg("phase"), py::arg("pieces"), py::arg("air_areas"), py::arg("shared_edges"), py::arg("tolerance"),
          py::arg("allow_disconnected") = true, py::arg("require_wall_adjacent") = true,
          "Assign complete phase parents, optionally allowing a disconnected fallback.");
    m.def("FindGeneralContourPhysicalSegments", &GeneralContourConnectivity::FindPhysicalSegments,
          py::arg("contour"), py::arg("pieces"), py::arg("parents"), py::arg("tolerance"),
          "Partition an oriented physical interface by its water parent.");
    m.def("FindGeneralContourConnectors", &GeneralContourConnectivity::FindConnectors,
          py::arg("pieces"), py::arg("parents"), py::arg("shared_edges"), py::arg("bulk_cells"), py::arg("tolerance"),
          "Generate oriented parent connectors from shared water edges.");
    m.def("PrepareGeneralContourGapTriangles", &GeneralContourConnectivity::PrepareGapTriangles,
          py::arg("phase"), py::arg("pieces"), py::arg("parents"), py::arg("air_areas"), py::arg("tolerance"),
          "Validate parent bounds and triangulate water-gap polygons in one batch.");

    m.def("CreateQSVMSGapTriangle", &QSVMSGapElementUtility::CreateTriangle,
          py::arg("id"), py::arg("parent"), py::arg("vertices"),
          "Create a QSVMS gap element on a positive physical triangle using its parent field.");
    m.def("CreateQSVMSGapConnector", &QSVMSGapElementUtility::CreateConnector,
          py::arg("destination"), py::arg("id"), py::arg("first"), py::arg("second"),
          py::arg("properties"), py::arg("endpoints"),
          "Create an oriented gap connector between two Q1 parent fields.");
    m.def("CreateQSVMSGapTriangles", &QSVMSGapElementUtility::CreateTriangleBatch,
          py::arg("phase"), py::arg("destination"), py::arg("first_id"), py::arg("triangles"),
          "Create and add gap triangles from parent IDs and physical vertices in one batch.");
    m.def("CreateQSVMSGapConnectors", &QSVMSGapElementUtility::CreateConnectorBatch,
          py::arg("phase"), py::arg("destination"), py::arg("first_id"), py::arg("properties"), py::arg("connectors"),
          "Create oriented gap connectors from parent IDs and endpoints in one batch.");
    m.def("CreateQSVMSGeneralTwoPhaseInterfaces", &QSVMSGapElementUtility::CreateTwoPhaseInterfaceBatch,
          py::arg("water"), py::arg("air"), py::arg("destination"), py::arg("first_id"),
          py::arg("properties"), py::arg("segments"),
          "Create general-contour two-phase coupling conditions from oriented parent segments.");

    py::class_<LevelSetGradientDiagnostics>(m, "LevelSetGradientDiagnostics")
        .def_static("Calculate", &LevelSetGradientDiagnostics::Calculate,
                    py::arg("model_part"), py::arg("layers"), py::arg("boundary_node_ids"),
                    "Calculate interface-neighborhood gradient errors and boundary contact.")
        .def_static("WaterArea", &LevelSetGradientDiagnostics::WaterArea, py::arg("model_part"),
                    "Integrate the negative region of a linear triangular level-set field.");

    py::class_<HeightContourExtractionUtilities>(m, "HeightContourExtractionUtilities")
        .def_static("Collect", &HeightContourExtractionUtilities::Collect,
                    py::arg("model_part"), py::arg("tolerance"),
                    py::arg("excluded_elements") = std::vector<ModelPart::IndexType>{})
        .def_static("CollectOriented", &HeightContourExtractionUtilities::CollectOriented,
                    py::arg("model_part"), py::arg("tolerance"),
                    py::arg("excluded_elements") = std::vector<ModelPart::IndexType>{},
                    "Collect contour geometry and phase-orientation masks.");

    py::class_<PiecewiseLinearInterfaceSearch>(m, "PiecewiseLinearInterfaceSearch")
        .def(py::init<std::vector<PiecewiseLinearInterfaceSearch::SegmentType>>(), py::arg("segments"))
        .def("Closest", &PiecewiseLinearInterfaceSearch::Closest, py::arg("point"))
        .def("ClosestPoints", &PiecewiseLinearInterfaceSearch::ClosestPoints, py::arg("points"))
        .def("ClosestNodes", &PiecewiseLinearInterfaceSearch::ClosestNodes,
             py::arg("model_part"), py::arg("excluded_node_ids"))
        .def("SignedDistances", &PiecewiseLinearInterfaceSearch::SignedDistances,
             py::arg("points"), py::arg("phase_labels"));

    m.def("CreateConvectionPredictorGapGeometry", &ConvectionPredictorGapUtility::Create,
          py::arg("phase"), py::arg("computing"), py::arg("contour"), py::arg("tolerance"),
          "Build the water convection predictor gap volumes and upwind boundary conditions.");
    m.def("CreateConvectionGapTriangle", &ConvectionPredictorGapUtility::CreateTriangle,
          py::arg("id"), py::arg("parent"), py::arg("vertices"),
          "Create a fractional-convection element on a physical gap triangle.");
    m.def("CreateConvectionGapCondition", &ConvectionPredictorGapUtility::CreateCondition,
          py::arg("destination"), py::arg("id"), py::arg("first"), py::arg("second"), py::arg("endpoints"),
          "Create an oriented fractional-convection interface condition.");
    m.def("CreateConvectionGapTriangles", &ConvectionPredictorGapUtility::CreateTriangles,
          py::arg("phase"), py::arg("destination"), py::arg("first_id"), py::arg("triangles"),
          "Create fractional-convection gap elements in one batch.");
    m.def("CreateConvectionGapConditions", &ConvectionPredictorGapUtility::CreateConditions,
          py::arg("phase"), py::arg("destination"), py::arg("first_id"), py::arg("conditions"),
          "Create fractional-convection connector and boundary conditions in one batch.");

    typedef TDefaultSparseSpace<double> SparseSpaceType;
    typedef TDefaultDenseSpace<double> LocalSpaceType;
    typedef LinearSolver<SparseSpaceType, LocalSpaceType > LinearSolverType;

    py::class_<TwoFluidPhaseVelocitySampler>(m, "TwoFluidPhaseVelocitySampler")
        .def(py::init<TwoFluidPhaseVelocitySampler::CellsType, std::string, double>(),
             py::arg("cells"), py::arg("phase_name"), py::arg("tolerance"),
             "Create a physical-support sampler from captured Q1 phase cells.")
        .def_static("CaptureParents", &TwoFluidPhaseVelocitySampler::CaptureParents,
             py::arg("phase"), py::arg("parent_ids"), py::arg("variable"),
             "Capture Q1 parent connectivity, coordinates and nodal values from the phase.")
        .def_static("FromWaterOverlay", &TwoFluidPhaseVelocitySampler::FromWaterOverlay,
             py::arg("phase"), py::arg("pieces"), py::arg("piece_parents"), py::arg("bulk_cells"),
             py::arg("water_areas"), py::arg("variable"), py::arg("phase_name"), py::arg("tolerance"),
             "Create a sampler directly from the rebuilt water support and a nodal field.")
        .def("Sample", &TwoFluidPhaseVelocitySampler::Sample, py::arg("x"), py::arg("y"),
             "Sample the mean velocity of the distinct parent traces at a point.")
        .def("SetTransportRegularization", &TwoFluidPhaseVelocitySampler::SetTransportRegularization,
             py::arg("enabled"), py::arg("max_distance"), "Set the transport-only extrapolation limit in parent cell widths.")
        .def("SetGapBasisRegularization", &TwoFluidPhaseVelocitySampler::SetGapBasisRegularization,
             py::arg("enabled"), py::arg("onset"), py::arg("decay"),
             "Set the gap velocity basis used for phase sampling.")
        .def("ResetTransportStatistics", &TwoFluidPhaseVelocitySampler::ResetTransportStatistics,
             "Reset transport extrapolation statistics.")
        .def("GetTransportStatistics", &TwoFluidPhaseVelocitySampler::GetTransportStatistics,
             "Return transport extrapolation statistics.")
        .def("CompareTransportSample", &TwoFluidPhaseVelocitySampler::CompareTransportSample,
             py::arg("x"), py::arg("y"), "Compare original and regularized traces without changing statistics.")
        .def_static("SampleNodes", &TwoFluidPhaseVelocitySampler::SampleNodes,
             py::arg("model_part"), py::arg("water"), py::arg("air"), py::arg("tolerance"),
             "Sample level-set nodes without changing their historical values.")
        .def_static("SampleWaterNormalNodes", &TwoFluidPhaseVelocitySampler::SampleWaterNormalNodes,
             py::arg("model_part"), py::arg("water"), py::arg("interface_search"), py::arg("tolerance"),
             "Sample the one-phase water-normal extension without changing nodal values.")
        .def_static("SampleWaterNormalNodeIds", &TwoFluidPhaseVelocitySampler::SampleWaterNormalNodeIds,
             py::arg("model_part"), py::arg("node_ids"), py::arg("water"), py::arg("interface_search"), py::arg("tolerance"),
             "Sample the one-phase water-normal extension at selected nodes.")
        .def_static("FindInterfaceElements", &TwoFluidPhaseVelocitySampler::FindInterfaceElements,
             py::arg("model_part"), "Find level-set triangles touching or crossing zero.");

    py::class_<P1WaterVelocityProjection>(m, "P1WaterVelocityProjection")
        .def(py::init<const ModelPart&>(), py::arg("transport_part"),
             "Index the fixed P1 mesh for physical-water lumped velocity transfer.")
        .def("Build", &P1WaterVelocityProjection::Build, py::arg("source"),
             "Cache overlap quadrature and lumped weights for this physical Q1 snapshot geometry.")
        .def("Apply", &P1WaterVelocityProjection::Apply, py::arg("source"),
             "Project another Q1 velocity snapshot on the cached geometry without a linear solve.")
        .def("GetWaterArea", &P1WaterVelocityProjection::GetWaterArea,
             "Return the physical water area covered by the cached transfer.");

    m.def("MapGapQ1Point", [](const GapQ1BasisRegularization::PointType& rLower,
                              const GapQ1BasisRegularization::PointType& rUpper,
                              const GapQ1BasisRegularization::PointType& rPoint,
                              double Onset, double Decay) {
        return GapQ1BasisRegularization::Evaluate(rLower, rUpper, rPoint, true, Onset, Decay).mapped_point;
    }, py::arg("lower"), py::arg("upper"), py::arg("point"), py::arg("onset"), py::arg("decay"),
       "Map a Cartesian gap point to the exponentially regularized Q1 coordinates.");
    m.def("EvaluateGapQ1Basis", [](const GapQ1BasisRegularization::PointType& rLower,
                                    const GapQ1BasisRegularization::PointType& rUpper,
                                    const GapQ1BasisRegularization::PointType& rPoint,
                                    double Onset, double Decay) {
        const auto result = GapQ1BasisRegularization::Evaluate(rLower, rUpper, rPoint, true, Onset, Decay);
        return std::make_tuple(result.values, result.gradients);
    }, py::arg("lower"), py::arg("upper"), py::arg("point"), py::arg("onset"), py::arg("decay"),
       "Evaluate the regularized Cartesian Q1 basis and physical gradients.");
    m.def("EvaluateGapQ1BasisBatch", [](const std::vector<GapQ1BasisRegularization::PointType>& rLower,
                                         const std::vector<GapQ1BasisRegularization::PointType>& rUpper,
                                         const std::vector<GapQ1BasisRegularization::PointType>& rPoints,
                                         double Onset, double Decay) {
        KRATOS_ERROR_IF(rLower.size() != rPoints.size() || rUpper.size() != rPoints.size())
            << "Gap Q1 batch sizes differ." << std::endl;
        std::vector<std::array<double, 4>> values;
        std::vector<std::array<GapQ1BasisRegularization::PointType, 4>> gradients;
        values.reserve(rPoints.size());
        gradients.reserve(rPoints.size());
        for (std::size_t i = 0; i < rPoints.size(); ++i) {
            const auto result = GapQ1BasisRegularization::Evaluate(rLower[i], rUpper[i], rPoints[i], true, Onset, Decay);
            values.push_back(result.values);
            gradients.push_back(result.gradients);
        }
        return std::make_tuple(values, gradients);
    }, py::arg("lower"), py::arg("upper"), py::arg("points"), py::arg("onset"), py::arg("decay"),
       "Evaluate regularized Cartesian Q1 bases and gradients for a batch of points.");

    // Dynamic Smagorinsky utilitites
    py::class_<DynamicSmagorinskyUtils>(m,"DynamicSmagorinskyUtils")
        .def(py::init<ModelPart&,unsigned int>())
        .def("StoreCoarseMesh",&DynamicSmagorinskyUtils::StoreCoarseMesh)
        .def("CalculateC",&DynamicSmagorinskyUtils::CalculateC)
        .def("CorrectFlagValues",&DynamicSmagorinskyUtils::CorrectFlagValues)
        ;

    // Estimate time step utilities
    py::class_<EstimateDtUtility>(m,"EstimateDtUtility")
        .def(py::init< ModelPart&, const double, const double, const double >())
        .def(py::init< ModelPart&, Parameters& >())
        .def("SetCFL",&EstimateDtUtility::SetCFL)
        .def("SetDtMax",&EstimateDtUtility::SetDtMin)
        .def("SetDtMax",&EstimateDtUtility::SetDtMax)
        .def("EstimateDt",&EstimateDtUtility::EstimateDt)
        ;

    // Fluid characteristic numbers utilities
    py::class_<FluidCharacteristicNumbersUtilities>(m,"FluidCharacteristicNumbersUtilities")
        .def_static("CalculateLocalCFL",(void (*)(ModelPart&)) &FluidCharacteristicNumbersUtilities::CalculateLocalCFL)
        ;

    // Fluid mesh utilities
    py::class_<FluidMeshUtilities>(m,"FluidMeshUtilities")
        .def_static("AllElementsAreSimplex", [](const ModelPart& rModelPart){
            return FluidMeshUtilities::AllElementsAreSimplex(rModelPart);})
        .def_static("AssignNeighbourElementsToConditions", [](ModelPart& rModelPart, const bool CheckRepeatedConditions){
            return FluidMeshUtilities::AssignNeighbourElementsToConditions(rModelPart, CheckRepeatedConditions);})
        ;

    // Periodic boundary conditions utilities
    typedef void (PeriodicConditionUtilities::*AddDoubleVariableType)(Properties&,Variable<double>&);

    AddDoubleVariableType AddDoubleVariable = &PeriodicConditionUtilities::AddPeriodicVariable;

    py::class_<PeriodicConditionUtilities>(m,"PeriodicConditionUtilities")
        .def(py::init<ModelPart&,unsigned int>())
        .def("SetUpSearchStructure",&PeriodicConditionUtilities::SetUpSearchStructure)
        .def("DefinePeriodicBoundary",&PeriodicConditionUtilities::DefinePeriodicBoundary)
        .def("AddPeriodicVariable",AddDoubleVariable)
    ;

    // Base settings
    typedef SolverSettings<SparseSpaceType,LocalSpaceType,LinearSolverType> BaseSettingsType;

    py::class_ < BaseSettingsType >(m, "BaseSettingsType" );

    // Fractional step settings
    py::enum_<FractionalStepSettings<SparseSpaceType,LocalSpaceType,LinearSolverType>::StrategyLabel>(m,"StrategyLabel")
        .value("Velocity",FractionalStepSettings<SparseSpaceType,LocalSpaceType,LinearSolverType>::Velocity)
        .value("Pressure",FractionalStepSettings<SparseSpaceType,LocalSpaceType,LinearSolverType>::Pressure)
        //.value("EddyViscosity",FractionalStepSettings<SparseSpaceType,LocalSpaceType,LinearSolverType>::EddyViscosity)
    ;

    py::enum_<FractionalStepSettings<SparseSpaceType,LocalSpaceType,LinearSolverType>::TurbulenceModelLabel>(m,"TurbulenceModelLabel")
        .value("SpalartAllmaras",FractionalStepSettings<SparseSpaceType,LocalSpaceType,LinearSolverType>::SpalartAllmaras)
    ;

    typedef void (FractionalStepSettings<SparseSpaceType,LocalSpaceType,LinearSolverType>::*SetStrategyByParamsType)(FractionalStepSettings<SparseSpaceType,LocalSpaceType,LinearSolverType>::StrategyLabel const&,LinearSolverType::Pointer,const double,const unsigned int);
    typedef void (FractionalStepSettings<SparseSpaceType,LocalSpaceType,LinearSolverType>::*BuildTurbModelType)(FractionalStepSettings<SparseSpaceType,LocalSpaceType,LinearSolverType>::TurbulenceModelLabel const&, LinearSolverType::Pointer, const double, const unsigned int);
    typedef void (FractionalStepSettings<SparseSpaceType,LocalSpaceType,LinearSolverType>::*PassTurbModelType)(Process::Pointer);
    SetStrategyByParamsType ThisSetStrategyOverload = &FractionalStepSettings<SparseSpaceType,LocalSpaceType,LinearSolverType>::SetStrategy;
    BuildTurbModelType SetTurbModel_Build = &FractionalStepSettings<SparseSpaceType,LocalSpaceType,LinearSolverType>::SetTurbulenceModel;
    PassTurbModelType SetTurbModel_Pass = &FractionalStepSettings<SparseSpaceType,LocalSpaceType,LinearSolverType>::SetTurbulenceModel;

    py::class_< FractionalStepSettings<SparseSpaceType,LocalSpaceType,LinearSolverType>,BaseSettingsType>
        (m,"FractionalStepSettings")
        .def(py::init<ModelPart&,unsigned int,unsigned int,bool,bool,bool>())
        .def("SetStrategy",ThisSetStrategyOverload)
        .def("SetTurbulenceModel",SetTurbModel_Build)
        .def("SetTurbulenceModel",SetTurbModel_Pass)
        .def("GetStrategy",&FractionalStepSettings<SparseSpaceType,LocalSpaceType,LinearSolverType>::pGetStrategy)
        .def("SetEchoLevel",&FractionalStepSettings<SparseSpaceType,LocalSpaceType,LinearSolverType>::SetEchoLevel)
    ;

    py::class_< FractionalStepSettingsPeriodic<SparseSpaceType,LocalSpaceType,LinearSolverType>,BaseSettingsType>
        (m,"FractionalStepSettingsPeriodic")
        .def(py::init<ModelPart&,unsigned int,unsigned int,bool,bool,bool,const Kratos::Variable<int>&>())
        .def("SetStrategy",&FractionalStepSettingsPeriodic<SparseSpaceType,LocalSpaceType,LinearSolverType>::SetStrategy)
        .def("GetStrategy",&FractionalStepSettingsPeriodic<SparseSpaceType,LocalSpaceType,LinearSolverType>::pGetStrategy)
        .def("SetEchoLevel",&FractionalStepSettingsPeriodic<SparseSpaceType,LocalSpaceType,LinearSolverType>::SetEchoLevel)
    ;

    // Transform from integration point to nodes utilities
    typedef IntegrationPointToNodeTransformationUtility<2,3> IntegrationPointToNodeTransformationUtility2DType;
    typedef IntegrationPointToNodeTransformationUtility<3,4> IntegrationPointToNodeTransformationUtility3DType;
    py::class_<IntegrationPointToNodeTransformationUtility2DType>(m,"IntegrationPointToNodeTransformationUtility2D")
        .def(py::init<>())
        .def("TransformFromIntegrationPointsToNodes",&IntegrationPointToNodeTransformationUtility2DType::TransformFromIntegrationPointsToNodes<double>)
        ;
    py::class_<IntegrationPointToNodeTransformationUtility3DType>(m,"IntegrationPointToNodeTransformationUtility3D")
        .def(py::init<>())
        .def("TransformFromIntegrationPointsToNodes",&IntegrationPointToNodeTransformationUtility3DType::TransformFromIntegrationPointsToNodes<double>)
        ;

    // Calculate embedded drag utilities
    py::class_< FlowForcesAndMomentsUtilities> (m,"FlowForcesAndMomentsUtilities")
        .def(py::init<>())
        .def("CalculateBodyFittedFlowForcesAndMoments", &FlowForcesAndMomentsUtilities::CalculateBodyFittedFlowForcesAndMoments)
        .def("CalculateEmbeddedFlowForcesAndMoments", &FlowForcesAndMomentsUtilities::CalculateEmbeddedFlowForcesAndMoments)
        ;

    py::class_<
        CompressibleElementRotationUtility<LocalSpaceType::MatrixType,LocalSpaceType::VectorType>,
        CompressibleElementRotationUtility<LocalSpaceType::MatrixType,LocalSpaceType::VectorType>::Pointer,
        CoordinateTransformationUtils<LocalSpaceType::MatrixType,LocalSpaceType::VectorType,double> >
        (m,"CompressibleElementRotationUtility")
        .def(py::init<const unsigned int,const Kratos::Flags&>())
        ;

    // Limit the maximal accelearation inside a time step to a physically possible value
    py::class_<
        AccelerationLimitationUtilities>
        (m,"AccelerationLimitationUtilities")
        .def(py::init< ModelPart&, const double >())
        .def("SetLimitAsMultipleOfGravitionalAcceleration", &AccelerationLimitationUtilities::SetLimitAsMultipleOfGravitionalAcceleration)
        .def("Execute", &AccelerationLimitationUtilities::Execute)
        ;

    // Auxiliary utilities
    py::class_<FluidAuxiliaryUtilities>(m, "FluidAuxiliaryUtilities")
        .def_static("CalculateFlowRate", &FluidAuxiliaryUtilities::CalculateFlowRate)
        .def_static("CalculateFlowRatePositiveSkin", [](const ModelPart& rModelPart){return FluidAuxiliaryUtilities::CalculateFlowRatePositiveSkin(rModelPart);})
        .def_static("CalculateFlowRatePositiveSkin", [](const ModelPart& rModelPart, const Flags& rSkinFlag){return FluidAuxiliaryUtilities::CalculateFlowRatePositiveSkin(rModelPart, rSkinFlag);})
        .def_static("CalculateFlowRateNegativeSkin", [](const ModelPart& rModelPart){return FluidAuxiliaryUtilities::CalculateFlowRateNegativeSkin(rModelPart);})
        .def_static("CalculateFlowRateNegativeSkin", [](const ModelPart& rModelPart, const Flags& rSkinFlag){return FluidAuxiliaryUtilities::CalculateFlowRateNegativeSkin(rModelPart, rSkinFlag);})
        .def_static("CalculateFluidVolume", &FluidAuxiliaryUtilities::CalculateFluidVolume)
        .def_static("CalculateFluidPositiveVolume", &FluidAuxiliaryUtilities::CalculateFluidPositiveVolume)
        .def_static("CalculateFluidNegativeVolume", &FluidAuxiliaryUtilities::CalculateFluidNegativeVolume)
        .def_static("CalculateFluidCutElementsNegativeVolume", &FluidAuxiliaryUtilities::CalculateFluidCutElementsNegativeVolume)
        .def_static("CalculateFluidCutElementsPositiveVolume", &FluidAuxiliaryUtilities::CalculateFluidCutElementsPositiveVolume)
        .def_static("MapVelocityFromSkinToVolumeRBF", &FluidAuxiliaryUtilities::MapVelocityFromSkinToVolumeRBF)
        .def_static("FindMaximumEdgeLength", [](ModelPart& rModelPart){return FluidAuxiliaryUtilities::FindMaximumEdgeLength(rModelPart);})
        .def_static("FindMaximumEdgeLength", [](ModelPart& rModelPart, const bool CalculateNodalNeighbours){return FluidAuxiliaryUtilities::FindMaximumEdgeLength(rModelPart, CalculateNodalNeighbours);})
        .def_static("PostprocessP2P1ContinuousPressure", [](ModelPart& rModelPart){return FluidAuxiliaryUtilities::PostprocessP2P1ContinuousPressure(rModelPart);})
        ;

    py::class_<FluidTestUtilities>(m, "FluidTestUtilities")
        .def_static("RandomFillHistoricalVariable", py::overload_cast<ModelPart&, const Variable<double>&, const double, const double, const int>(&FluidTestUtilities::RandomFillHistoricalVariable<double>))
        .def_static("RandomFillHistoricalVariable", py::overload_cast<ModelPart&, const Variable<array_1d<double, 3>>&, const double, const double, const int>(&FluidTestUtilities::RandomFillHistoricalVariable<array_1d<double, 3>>))
        .def_static("RandomFillHistoricalVariable", py::overload_cast<ModelPart&, const Variable<double>&, const std::string&, const double, const double, const int>(&FluidTestUtilities::RandomFillHistoricalVariable<double>))
        .def_static("RandomFillHistoricalVariable", py::overload_cast<ModelPart&, const Variable<array_1d<double, 3>>&, const std::string&, const double, const double, const int>(&FluidTestUtilities::RandomFillHistoricalVariable<array_1d<double, 3>>))
        .def_static("RandomFillNonHistoricalVariable", py::overload_cast<ModelPart::NodesContainerType&, const Variable<double>&, const IndexType, const double, const double>(&FluidTestUtilities::RandomFillNonHistoricalVariable<ModelPart::NodesContainerType, double>))
        .def_static("RandomFillNonHistoricalVariable", py::overload_cast<ModelPart::NodesContainerType&, const Variable<double>&, const std::string&, const IndexType, const double, const double>(&FluidTestUtilities::RandomFillNonHistoricalVariable<ModelPart::NodesContainerType, double>))
        .def_static("RandomFillNonHistoricalVariable", py::overload_cast<ModelPart::NodesContainerType&, const Variable<array_1d<double, 3>>&, const IndexType, const double, const double>(&FluidTestUtilities::RandomFillNonHistoricalVariable<ModelPart::NodesContainerType, array_1d<double, 3>>))
        .def_static("RandomFillNonHistoricalVariable", py::overload_cast<ModelPart::NodesContainerType&, const Variable<array_1d<double, 3>>&, const std::string&, const IndexType, const double, const double>(&FluidTestUtilities::RandomFillNonHistoricalVariable<ModelPart::NodesContainerType, array_1d<double, 3>>))
        .def_static("RandomFillNonHistoricalVariable", py::overload_cast<ModelPart::ConditionsContainerType&, const Variable<double>&, const IndexType, const double, const double>(&FluidTestUtilities::RandomFillNonHistoricalVariable<ModelPart::ConditionsContainerType, double>))
        .def_static("RandomFillNonHistoricalVariable", py::overload_cast<ModelPart::ConditionsContainerType&, const Variable<double>&, const std::string&, const IndexType, const double, const double>(&FluidTestUtilities::RandomFillNonHistoricalVariable<ModelPart::ConditionsContainerType, double>))
        .def_static("RandomFillNonHistoricalVariable", py::overload_cast<ModelPart::ConditionsContainerType&, const Variable<array_1d<double, 3>>&, const IndexType, const double, const double>(&FluidTestUtilities::RandomFillNonHistoricalVariable<ModelPart::ConditionsContainerType, array_1d<double, 3>>))
        .def_static("RandomFillNonHistoricalVariable", py::overload_cast<ModelPart::ConditionsContainerType&, const Variable<array_1d<double, 3>>&, const std::string&, const IndexType, const double, const double>(&FluidTestUtilities::RandomFillNonHistoricalVariable<ModelPart::ConditionsContainerType, array_1d<double, 3>>))
        .def_static("RandomFillNonHistoricalVariable", py::overload_cast<ModelPart::ElementsContainerType&, const Variable<double>&, const IndexType, const double, const double>(&FluidTestUtilities::RandomFillNonHistoricalVariable<ModelPart::ElementsContainerType, double>))
        .def_static("RandomFillNonHistoricalVariable", py::overload_cast<ModelPart::ElementsContainerType&, const Variable<double>&, const std::string&, const IndexType, const double, const double>(&FluidTestUtilities::RandomFillNonHistoricalVariable<ModelPart::ElementsContainerType, double>))
        .def_static("RandomFillNonHistoricalVariable", py::overload_cast<ModelPart::ElementsContainerType&, const Variable<array_1d<double, 3>>&, const IndexType, const double, const double>(&FluidTestUtilities::RandomFillNonHistoricalVariable<ModelPart::ElementsContainerType, array_1d<double, 3>>))
        .def_static("RandomFillNonHistoricalVariable", py::overload_cast<ModelPart::ElementsContainerType&, const Variable<array_1d<double, 3>>&, const std::string&, const IndexType, const double, const double>(&FluidTestUtilities::RandomFillNonHistoricalVariable<ModelPart::ElementsContainerType, array_1d<double, 3>>))
        ;
}

}  // namespace Python.

} // Namespace Kratos
