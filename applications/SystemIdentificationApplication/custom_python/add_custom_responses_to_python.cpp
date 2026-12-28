//    |  /           |
//    ' /   __| _` | __|  _ \   __|
//    . \  |   (   | |   (   |\__ `
//   _|\_\_|  \__,_|\__|\___/ ____/
//                   Multi-Physics
//
//  License:         DigitalTwinApplication/license.txt
//
//  Main authors:    Suneth Warnakulasuriya
//

// System includes

// External includes
#include <pybind11/stl.h>

// Project includes
#include "includes/define.h"

// Application includes
#include "custom_responses/measurement_residual_response_function.h"
#include "custom_responses/sensor_coverage_response_utils.h"
#include "custom_responses/sensor_localization_response_utils.h"
#include "custom_responses/crowd_discounted_sensor_localization_response_utils.h"
#include "custom_responses/real_mask_crowd_discounted_sensor_localization_response_utils.h"
#include "custom_responses/inverse_distance_discounted_sensor_localization_response_utils.h"
#include "custom_responses/sensor_isolation_response_utils.h"
#include "custom_responses/sensor_inverse_distance_summation_response_utils.h"
#include "custom_responses/sensor_resolution_matrix_response_utils.h"

// Include base h
#include "custom_python/add_custom_responses_to_python.h"

namespace Kratos::Python {

void AddCustomResponsesToPython(pybind11::module& m)
{
    namespace py = pybind11;

    auto responses_module = m.def_submodule("Responses");

    py::class_<MeasurementResidualResponseFunction, MeasurementResidualResponseFunction::Pointer, AdjointResponseFunction>(responses_module, "MeasurementResidualResponseFunction")
        .def(py::init<const double>(), py::arg("p_coefficient"))
        .def("AddSensor", &MeasurementResidualResponseFunction::AddSensor, py::arg("sensor"))
        .def("Clear", &MeasurementResidualResponseFunction::Clear)
        .def("GetSensorsList", &MeasurementResidualResponseFunction::GetSensorsList)
        .def("__str__", PrintObject<MeasurementResidualResponseFunction>)
        ;

    responses_module.def_submodule("SensorCoverageResponseUtils")
        .def("CalculateValue", &SensorCoverageResponseUtils::CalculateValue, py::arg("sensor_mask_status"))
        .def("CalculateGradient", &SensorCoverageResponseUtils::CalculateGradient, py::arg("sensor_mask_status"))
        ;

    py::class_<SensorLocalizationResponseUtils, SensorLocalizationResponseUtils::Pointer>(responses_module, "SensorLocalizationResponseUtils")
        .def(py::init<SensorMaskStatusKDTree::Pointer, const double, const double, const double>(),
            py::arg("sensor_mask_kd_tree"),
            py::arg("boltzmann_beta"),
            py::arg("required_number_of_sensors"),
            py::arg("epsilon") = 0.02)
        .def("CalculateValue", &SensorLocalizationResponseUtils::CalculateValue, py::arg("alpha"))
        .def("CalculateGradient", &SensorLocalizationResponseUtils::CalculateGradient, py::arg("alpha"))
        .def("GetClusterSizes", &SensorLocalizationResponseUtils::GetClusterSizes)
        ;

    py::class_<CrowdDiscountedSensorLocalizationResponseUtils, CrowdDiscountedSensorLocalizationResponseUtils::Pointer>(responses_module, "CrowdDiscountedSensorLocalizationResponseUtils")
        .def(py::init<SensorMaskStatus::Pointer, const DistanceMatrix&, const double, const double, const double, const double, const std::string&, const double, const IndexType>(),
            py::arg("sensor_mask_status"),
            py::arg("distance_matrix"),
            py::arg("boltzmann_beta"),
            py::arg("required_number_of_sensors"),
            py::arg("crowding_radius"),
            py::arg("crowding_factor") = 1.0,
            py::arg("kernel_function_type") = "linear",
            py::arg("epsilon") = 0.02,
            py::arg("echo_level") = 0,
            "Initializes binary-mask localization utility with crowd-discounted sensor weights.")
        .def("CalculateValue", &CrowdDiscountedSensorLocalizationResponseUtils::CalculateValue, py::arg("alpha"),
            "Evaluates crowd-discounted localization response value and updates sensitivities.")
        .def("CalculateGradient", &CrowdDiscountedSensorLocalizationResponseUtils::CalculateGradient, py::arg("alpha"),
            "Returns sensor status gradient tensor adaptor from the latest evaluation.")
        .def("GetClusterSizes", &CrowdDiscountedSensorLocalizationResponseUtils::GetClusterSizes,
            "Returns element/condition cluster size ratios from the latest evaluation.")
        .def("GetEffectiveSensorWeights", &CrowdDiscountedSensorLocalizationResponseUtils::GetEffectiveSensorWeights,
            "Returns crowd-discounted effective sensor weights from the latest evaluation.")
        ;

    py::class_<RealMaskCrowdDiscountedSensorLocalizationResponseUtils, RealMaskCrowdDiscountedSensorLocalizationResponseUtils::Pointer>(responses_module, "RealMaskCrowdDiscountedSensorLocalizationResponseUtils")
        .def(py::init<SensorMaskStatus::Pointer, SpatialCrowdingKernel::Pointer, const double, const double, const double, const double, const IndexType>(),
            py::arg("sensor_mask_status"),
            py::arg("spatial_crowding_kernel"),
            py::arg("boltzmann_beta"),
            py::arg("required_number_of_sensors"),
            py::arg("crowding_factor") = 1.0,
            py::arg("epsilon") = 0.02,
            py::arg("echo_level") = 0,
            "Initializes real-valued-mask localization utility with a shared spatial crowding kernel.")
        .def(py::init<SensorMaskStatus::Pointer, const DistanceMatrix&, const double, const double, const double, const double, const std::string&, const double, const IndexType>(),
            py::arg("sensor_mask_status"),
            py::arg("distance_matrix"),
            py::arg("boltzmann_beta"),
            py::arg("required_number_of_sensors"),
            py::arg("crowding_radius"),
            py::arg("crowding_factor") = 1.0,
            py::arg("kernel_function_type") = "linear",
            py::arg("epsilon") = 0.02,
            py::arg("echo_level") = 0,
            "Initializes real-valued-mask localization utility with crowd-discounted sensor weights.")
        .def("CalculateValue", &RealMaskCrowdDiscountedSensorLocalizationResponseUtils::CalculateValue, py::arg("alpha"),
            "Evaluates real-valued-mask crowd-discounted localization response value and updates sensitivities.")
        .def("CalculateGradient", &RealMaskCrowdDiscountedSensorLocalizationResponseUtils::CalculateGradient, py::arg("alpha"),
            "Returns sensor status gradient tensor adaptor from the latest evaluation.")
        .def("GetClusterSizes", &RealMaskCrowdDiscountedSensorLocalizationResponseUtils::GetClusterSizes,
            "Returns element/condition cluster size ratios from the latest evaluation.")
        .def("GetEffectiveSensorWeights", &RealMaskCrowdDiscountedSensorLocalizationResponseUtils::GetEffectiveSensorWeights,
            "Returns crowd-discounted effective sensor weights from the latest evaluation.")
        ;

    py::class_<InverseDistanceDiscountedSensorLocalizationResponseUtils, InverseDistanceDiscountedSensorLocalizationResponseUtils::Pointer>(responses_module, "InverseDistanceDiscountedSensorLocalizationResponseUtils")
        .def(py::init<SensorMaskStatus::Pointer, const DistanceMatrix&, const double, const double, const double, const double, const double, const IndexType>(),
            py::arg("sensor_mask_status"),
            py::arg("distance_matrix"),
            py::arg("boltzmann_beta"),
            py::arg("required_number_of_sensors"),
            py::arg("crowding_factor") = 1.0,
            py::arg("decay_exponent") = 2.0,
            py::arg("epsilon") = 0.02,
            py::arg("echo_level") = 0,
            "Initializes binary-mask localization utility with normalized inverse-distance discounting.")
        .def("CalculateValue", &InverseDistanceDiscountedSensorLocalizationResponseUtils::CalculateValue, py::arg("alpha"),
            "Evaluates inverse-distance discounted localization response value and updates sensitivities.")
        .def("CalculateGradient", &InverseDistanceDiscountedSensorLocalizationResponseUtils::CalculateGradient, py::arg("alpha"),
            "Returns sensor status gradient tensor adaptor from the latest evaluation.")
        .def("GetClusterSizes", &InverseDistanceDiscountedSensorLocalizationResponseUtils::GetClusterSizes,
            "Returns element/condition cluster size ratios from the latest evaluation.")
        .def("GetEffectiveSensorWeights", &InverseDistanceDiscountedSensorLocalizationResponseUtils::GetEffectiveSensorWeights,
            "Returns discounted effective sensor weights from the latest evaluation.")
        .def("GetMaxDistance", &InverseDistanceDiscountedSensorLocalizationResponseUtils::GetMaxDistance,
            "Returns maximum pairwise sensor distance used for normalization.")
        ;

    responses_module.def_submodule("SensorIsolationResponseUtils")
        .def("CalculateValue", &SensorIsolationResponseUtils::CalculateValue, py::arg("model_part"), py::arg("radius"), py::arg("distance_matrix"), py::arg("penalty_factor") = 1.0)
        .def("CalculateGradient", &SensorIsolationResponseUtils::CalculateGradient, py::arg("model_part"), py::arg("radius"), py::arg("distance_matrix"), py::arg("penalty_factor") = 1.0)
        ;

    responses_module.def_submodule("SensorInverseDistanceSummationResponseUtils")
        .def("CalculateValue", &SensorInverseDistanceSummationResponseUtils::CalculateValue, py::arg("model_part"), py::arg("p"), py::arg("distance_matrix"))
        .def("CalculateGradient", &SensorInverseDistanceSummationResponseUtils::CalculateGradient, py::arg("model_part"), py::arg("p"), py::arg("distance_matrix"))
        ;

    py::class_<SensorResolutionMatrixResponseUtils, SensorResolutionMatrixResponseUtils::Pointer>(responses_module, "SensorResolutionMatrixResponseUtils")
        .def(py::init<SensorMaskStatus::Pointer, const double, const double, ModelPart&, const std::string&, const IndexType, const IndexType, const bool, const bool>(),
            py::arg("sensor_mask_status"),
            py::arg("step_size"),
            py::arg("filter_radius"),
            py::arg("model_part"),
            py::arg("kernel_function_type"),
            py::arg("max_items_in_bucket") = 10,
            py::arg("echo_level") = 0,
            py::arg("node_cloud_mesh") = false,
            py::arg("store_filter_matrix") = true)
        .def("CalculateValue", &SensorResolutionMatrixResponseUtils::CalculateValue)
        .def("CalculateGradient", &SensorResolutionMatrixResponseUtils::CalculateGradient)
        .def("GetFilter", &SensorResolutionMatrixResponseUtils::GetFilter)
        .def("GetResolutionMatrix", &SensorResolutionMatrixResponseUtils::GetResolutionMatrix)
        ;
}

} // namespace Kratos::Python
