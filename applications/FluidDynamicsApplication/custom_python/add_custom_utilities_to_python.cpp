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
#include "custom_utilities/general_contour_connectivity.h"
#include "custom_utilities/general_contour_overlay.h"
#include "custom_utilities/general_contour_validation.h"
#include "custom_elements/d_vms.h"
#include "custom_elements/data_containers/time_integrated_qs_vms/time_integrated_qs_vms_data.h"

#include "utilities/split_tetrahedra.h"


namespace Kratos
{

namespace Python
{

void  AddCustomUtilitiesToPython(pybind11::module& m)
{
    namespace py = pybind11;

    m.def("BuildGeneralContourWaterOverlay", &GeneralContourOverlay::Build,
          py::arg("fluid_patch"), py::arg("level_set_part"), py::arg("tolerance"),
          py::arg("positive_phase") = false,
          "Clip a P1 phase into Cartesian Q1 cells without modifying DISTANCE.");

    m.def("ValidateGeneralContour", &GeneralContourValidation::Validate,
          py::arg("model_part"), py::arg("contour"), py::arg("bounds"),
          py::arg("tolerance"), py::arg("indexed"),
          "Validate contour topology and nodal phase signs in one batch.");

    m.def("FindGeneralContourSharedEdges", &GeneralContourConnectivity::FindSharedEdges,
          py::arg("phase"), py::arg("pieces"), py::arg("tolerance"),
          "Find shared water-polygon edges using Cartesian cell adjacency.");
    m.def("AssignGeneralContourWaterParents", &GeneralContourConnectivity::AssignParents,
          py::arg("phase"), py::arg("pieces"), py::arg("air_areas"), py::arg("shared_edges"), py::arg("tolerance"),
          "Assign nearby complete water parents through connected overlay pieces.");
    m.def("FindGeneralContourPhysicalSegments", &GeneralContourConnectivity::FindPhysicalSegments,
          py::arg("contour"), py::arg("pieces"), py::arg("parents"), py::arg("tolerance"),
          "Partition an oriented physical interface by its water parent.");
    m.def("FindGeneralContourConnectors", &GeneralContourConnectivity::FindConnectors,
          py::arg("pieces"), py::arg("parents"), py::arg("shared_edges"), py::arg("bulk_cells"), py::arg("tolerance"),
          "Generate oriented parent connectors from shared water edges.");
    m.def("PrepareGeneralContourGapTriangles", &GeneralContourConnectivity::PrepareGapTriangles,
          py::arg("phase"), py::arg("pieces"), py::arg("parents"), py::arg("air_areas"), py::arg("tolerance"),
          "Validate parent bounds and triangulate water-gap polygons in one batch.");

    py::class_<HeightContourExtractionUtilities>(m, "HeightContourExtractionUtilities")
        .def_static("Collect", &HeightContourExtractionUtilities::Collect,
                    py::arg("model_part"), py::arg("tolerance"))
        .def_static("FindSignMismatches", &HeightContourExtractionUtilities::FindSignMismatches,
                    py::arg("model_part"), py::arg("contour"), py::arg("tolerance"));

    py::class_<PiecewiseLinearInterfaceSearch>(m, "PiecewiseLinearInterfaceSearch")
        .def(py::init<std::vector<PiecewiseLinearInterfaceSearch::SegmentType>>(), py::arg("segments"))
        .def("Closest", &PiecewiseLinearInterfaceSearch::Closest, py::arg("point"))
        .def("ClosestPoints", &PiecewiseLinearInterfaceSearch::ClosestPoints, py::arg("points"))
        .def("ClosestNodes", &PiecewiseLinearInterfaceSearch::ClosestNodes,
             py::arg("model_part"), py::arg("excluded_node_ids"))
        .def("SignedDistances", &PiecewiseLinearInterfaceSearch::SignedDistances,
             py::arg("points"), py::arg("phase_labels"));

    using TimeIntegratedDVMSQ1 = DVMS<TimeIntegratedQSVMSData<2, 4>>;
    m.def("IsTimeIntegratedDVMS2D4N", [](Element& rElement) {
        return dynamic_cast<TimeIntegratedDVMSQ1*>(&rElement) != nullptr;
    }, py::arg("element"), "Check whether an element is a time-integrated Q1 DVMS element.");
    m.def("CalculateDVMSContinuitySourceRHS", [](Element& rElement, const ProcessInfo& rInfo) {
        auto* p_element = dynamic_cast<TimeIntegratedDVMSQ1*>(&rElement);
        KRATOS_ERROR_IF_NOT(p_element) << "Expected TimeIntegratedDVMS2D4N." << std::endl;
        return p_element->CalculateContinuitySourceRHS(rInfo);
    }, py::arg("element"), py::arg("process_info"), "Calculate current and historical continuity-source contributions without modifying element state.");
    m.def("GetDVMSAcceptedSubscaleState", [](Element& rElement) {
        auto* p_element = dynamic_cast<TimeIntegratedDVMSQ1*>(&rElement);
        KRATOS_ERROR_IF_NOT(p_element) << "Expected TimeIntegratedDVMS2D4N." << std::endl;
        return p_element->GetAcceptedSubscaleState();
    }, py::arg("element"), "Get accepted DVMS quadrature coordinates, weights, velocities and source.");
    m.def("SetDVMSAcceptedSubscaleState", [](Element& rElement, const Matrix& rState, int Step) {
        auto* p_element = dynamic_cast<TimeIntegratedDVMSQ1*>(&rElement);
        KRATOS_ERROR_IF_NOT(p_element) << "Expected TimeIntegratedDVMS2D4N." << std::endl;
        p_element->SetAcceptedSubscaleState(rState, Step);
    }, py::arg("element"), py::arg("state"), py::arg("step"), "Restore accepted DVMS subscales and commit step.");
    m.def("GetDVMSLastCommittedSubscaleStep", [](Element& rElement) {
        auto* p_element = dynamic_cast<TimeIntegratedDVMSQ1*>(&rElement);
        KRATOS_ERROR_IF_NOT(p_element) << "Expected TimeIntegratedDVMS2D4N." << std::endl;
        return p_element->GetLastCommittedSubscaleStep();
    }, py::arg("element"), "Get the last accepted DVMS subscale step.");


    typedef TDefaultSparseSpace<double> SparseSpaceType;
    typedef TDefaultDenseSpace<double> LocalSpaceType;
    typedef LinearSolver<SparseSpaceType, LocalSpaceType > LinearSolverType;

    py::class_<TwoFluidPhaseVelocitySampler>(m, "TwoFluidPhaseVelocitySampler")
        .def(py::init<TwoFluidPhaseVelocitySampler::CellsType, std::string, double>(),
             py::arg("cells"), py::arg("phase_name"), py::arg("tolerance"),
             "Create a physical-support sampler from captured Q1 phase cells.")
        .def("Sample", &TwoFluidPhaseVelocitySampler::Sample, py::arg("x"), py::arg("y"),
             "Sample the mean velocity of the distinct parent traces at a point.")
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
