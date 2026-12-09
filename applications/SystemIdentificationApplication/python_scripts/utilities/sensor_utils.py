import typing
from pathlib import Path
import math, numpy

import KratosMultiphysics as Kratos
import KratosMultiphysics.OptimizationApplication as KratosOA
import KratosMultiphysics.SystemIdentificationApplication as KratosSI
from KratosMultiphysics.SystemIdentificationApplication.utilities.data_utils import SupportedValueUnionType
from KratosMultiphysics.SystemIdentificationApplication.utilities.data_utils import SupportedVariableUnionType
from KratosMultiphysics.SystemIdentificationApplication.utilities.data_utils import GetParameterToKratosValuesConverter
from KratosMultiphysics.SystemIdentificationApplication.utilities.data_utils import GetKratosValueToCSVStringConverter
from KratosMultiphysics.SystemIdentificationApplication.utilities.data_utils import GetNameToCSVString
from KratosMultiphysics.OptimizationApplication.utilities.component_data_view import ComponentDataView

def CreateSensors(sensor_model_part: Kratos.ModelPart, domain_model_part: Kratos.ModelPart, list_of_parameters: 'list[Kratos.Parameters]') -> 'list[KratosSI.Sensors.Sensor]':
    """Create list of sensors from given parameters.

    This creates a list of sensors from given list of parameters. Each parameter
    corresponds to one settings set for one sensor.

    Args:
        sensor_model_part (Kratos.ModelPart): Model part to which the sensors will be stored.
        domain_model_part (Kratos.ModelPart): Model part on which the sensors will be located.
        list_of_parameters (list[Kratos.Parameters]): List of parameters.

    Returns:
        list[KratosSI.Sensors.Sensor]: List of sensors generated.
    """
    if sensor_model_part.NumberOfNodes() != 0:
        raise RuntimeError(f"The sensor model part \"{sensor_model_part.FullName()}\" is not empty.")

    dict_of_sensor_types: 'dict[str, typing.Type[KratosSI.Sensors.Sensor]]' = {}
    for sensor_type_name in dir(KratosSI.Sensors):
        sensor_type = getattr(KratosSI.Sensors, sensor_type_name)
        try:
            if issubclass(sensor_type, KratosSI.Sensors.Sensor) and hasattr(sensor_type, "Create"):
                dict_of_sensor_types[Kratos.StringUtilities.ConvertCamelCaseToSnakeCase(sensor_type_name)] = sensor_type
        except:
            pass

    # One spatial search over the domain elements, shared by all sensors, so each sensor's Create
    # locates its element(s) without a linear search. Built lazily since empty bins are not searchable.
    domain_bins: 'typing.Optional[Kratos.GeometricalObjectsBins]' = None

    list_of_sensors: 'list[KratosSI.Sensors.Sensor]' = []
    for parameters in list_of_parameters:
        if not parameters.Has("type"):
            raise RuntimeError(f"The sensor parameters does not contain \"type\".")
        sensor_type_name = parameters["type"].GetString()

        if not sensor_type_name in dict_of_sensor_types.keys():
            raise RuntimeError(f"Unsupported sensor type = \"{sensor_type_name}\" requested. Followings are supported:\n\t" + "\n\t".join(dict_of_sensor_types.keys()))

        if domain_bins is None:
            if domain_model_part.NumberOfElements() == 0:
                raise RuntimeError(f"The domain model part \"{domain_model_part.FullName()}\" has no elements to locate the sensors in.")
            # same local coordinate tolerance as the former brute force point locator
            domain_bins = Kratos.GeometricalObjectsBins(domain_model_part.Elements, 1e-6)

        sensor: KratosSI.Sensors.Sensor = dict_of_sensor_types[sensor_type_name].Create(domain_model_part, sensor_model_part, len(list_of_sensors) + 1, parameters, domain_bins)
        list_of_sensors.append(sensor)

    return list_of_sensors

def PrintSensorListToCSV(output_file_name: Path, list_of_sensors: 'list[KratosSI.Sensors.Sensor]', list_of_sensor_properties: 'list[str]') -> None:
    """Writes data in the list_of_sensors to CSV file.

    This method writes data from all the list_of_sensors to the CSV file. The columns of the
    CSV is determined by list_of_sensor_properties.

    Args:
        output_file_name (Path): CSV file name (including the .csv extension).
        list_of_sensors (list[Sensor]): List of sensors.
        list_of_sensor_properties (list[str]): List of columns to write.
    """
    number_of_sensor_views = len(list_of_sensors)

    # do nothing if number of clusters is zero
    if number_of_sensor_views == 0:
        return

    # create output path
    output_file_name.parent.mkdir(exist_ok=True, parents=True)

    with open(str(output_file_name), "w") as file_output:
        # print the headers
        first_sensor = list_of_sensors[0]

        # write the csv id
        file_output.write("index")

        # store converters to CSV in dicts
        params_value_dict: 'dict[str, typing.Callable[[Kratos.Parameters], str]]' = {}
        params_str_dict: 'dict[str, typing.Callable[[SupportedValueUnionType], str]]' = {}
        data_value_dict: 'dict[SupportedVariableUnionType, typing.Callable[[SupportedValueUnionType], str]]' = {}

        dummy_params = first_sensor.GetSensorParameters()
        list_of_params_keys: 'list[str]' = []
        list_of_data_keys: 'list[SupportedVariableUnionType]' = []
        param_property_headers = ""
        value_property_headers = ""
        for sensor_property in list_of_sensor_properties:
            if dummy_params.Has(sensor_property):
                list_of_params_keys.append(sensor_property)
                value_func = GetParameterToKratosValuesConverter(dummy_params[sensor_property])
                value = value_func(dummy_params[sensor_property])
                params_value_dict[sensor_property] = value_func
                params_str_dict[sensor_property] = GetKratosValueToCSVStringConverter(value)
                param_property_headers += f",{GetNameToCSVString(sensor_property, value)}"
            else:
                var = Kratos.KratosGlobals.GetVariable(sensor_property)
                if first_sensor.Has(var):
                    list_of_data_keys.append(var)
                    value = first_sensor.GetValue(var)
                    data_value_dict[var] = GetKratosValueToCSVStringConverter(value)
                    value_property_headers += f",{GetNameToCSVString(sensor_property, value)}"
                else:
                    raise RuntimeError(f"Sensor property = \"{sensor_property}\" not found in either sensor parameters nor in data value container. [ Sensor = {first_sensor} ].")

        file_output.write(f"{param_property_headers}{value_property_headers}\n")

        for i, sensor in enumerate(list_of_sensors):
            # write the id
            file_output.write(f"{i+1}")

            # first write the values from sensor params
            sensor_params = sensor.GetSensorParameters()
            for sensor_property in list_of_params_keys:
                file_output.write(f",{params_str_dict[sensor_property](params_value_dict[sensor_property](sensor_params[sensor_property]))}")

            # now write the data values from sensor
            for var in list_of_data_keys:
                file_output.write(f",{data_value_dict[var](sensor.GetValue(var))}")

            file_output.write("\n")

def AddSensorVariableData(sensor: KratosSI.Sensors.Sensor, variable_data: Kratos.Parameters) -> None:
    """Adds sensor variable data.

    Args:
        sensor (KratosSI.Sensors.Sensor): Sensor to add data.
        variable_data (Kratos.Parameters): Parameters containing variable data.
    """
    for var_name, var_value in variable_data.items():
        var = Kratos.KratosGlobals.GetVariable(var_name)
        value_func =  GetParameterToKratosValuesConverter(var_value)
        sensor.GetNode().SetValue(var, value_func(var_value))

def SetSensors(sensor_group_data: ComponentDataView, list_of_sensors: 'list[KratosSI.Sensors.Sensor]') -> None:
    for sensor in list_of_sensors:
        sensor_group_data.GetUnBufferedData().SetValue(f"list_of_sensors/{sensor.GetName()}/sensor", sensor)

def GetSensors(sensor_group_data: ComponentDataView) -> 'list[KratosSI.Sensors.Sensor]':
    list_of_sensors: 'list[KratosSI.Sensors.Sensor]' = []
    for _, sensor_data in sensor_group_data.GetUnBufferedData().GetValue("list_of_sensors").GetSubItems().items():
        list_of_sensors.append(sensor_data.GetValue("sensor"))
    return list_of_sensors

def GetMaskStatusControllers(sensor_group_data: ComponentDataView, sensor_mask_name: str) -> 'list[KratosSI.SensorMaskStatus]':
    if sensor_group_data.GetUnBufferedData().HasValue(f"mask_status_controllers/{sensor_mask_name}"):
        return sensor_group_data.GetUnBufferedData().GetValue(f"mask_status_controllers/{sensor_mask_name}")
    else:
        return []

def AddMaskStatusController(sensor_group_data: ComponentDataView, sensor_mask_name: str, mask_status_controller: typing.Any) -> None:
    if not hasattr(mask_status_controller, "Update"):
        raise RuntimeError(f"The mask status controller {mask_status_controller} does not have an Update method.")

    if not sensor_group_data.GetUnBufferedData().HasValue(f"mask_status_controllers/{sensor_mask_name}"):
        sensor_group_data.GetUnBufferedData()[f"mask_status_controllers/{sensor_mask_name}"] = []

    sensor_group_data.GetUnBufferedData()[f"mask_status_controllers/{sensor_mask_name}"].append(mask_status_controller)

def GetRegisteredMaskNames(sensor_group_data: ComponentDataView) -> 'list[str]':
    unbuffered = sensor_group_data.GetUnBufferedData()
    if unbuffered.HasValue("mask_status_controllers"):
        controllers_map = unbuffered.GetValue("mask_status_controllers").GetMap()
        return [k for k, v in controllers_map.items() if isinstance(v, list)]
    return []

def GetAllMaskStatusControllers(sensor_group_data: ComponentDataView) -> 'list[typing.Any]':
    controllers: 'list[typing.Any]' = []
    for mask_name in GetRegisteredMaskNames(sensor_group_data):
        controllers.extend(GetMaskStatusControllers(sensor_group_data, mask_name))
    return controllers

def ResolveMaskNames(
    sensor_group_data: ComponentDataView,
    sensor_mask_names: 'list[str]'
) -> 'list[str]':
    resolved_names = list(sensor_mask_names)
    if len(resolved_names) == 0:
        resolved_names = GetRegisteredMaskNames(sensor_group_data)
    if len(resolved_names) == 0:
        raise RuntimeError("No sensor mask names provided or registered.")
    return resolved_names

def SetSensorNormalizationFactor(list_of_sensors: 'list[KratosSI.Sensors.Sensor]', sensor_normalization_settings: Kratos.Parameters) -> None:
    sensor_normalization_type = sensor_normalization_settings["type"].GetString()

    measured_values = numpy.array([sensor.GetNode().GetValue(KratosSI.SENSOR_MEASURED_VALUE) for sensor in list_of_sensors], dtype=numpy.float64)

    def local_maximum_measured_value(x: numpy.ndarray, parameters: Kratos.Parameters) -> numpy.ndarray:
        if not parameters.Has("epsilon"):
            raise RuntimeError(f"""The sensor normalization settings for type \"local_maximum_measured_value\"
                                must have an \"epsilon\" value.""")
        if parameters["epsilon"].GetDouble() < 0.0:
            raise RuntimeError(f"""The sensor normalization settings for type \"local_maximum_measured_value\"
                                must have a non-negative \"epsilon\" value.""")
        epsilon = parameters["epsilon"].GetDouble()
        max_measured_value = numpy.max(numpy.abs(x))
        return numpy.maximum(numpy.abs(x), epsilon * max_measured_value)

    normalization_dict = {
        ""                            : lambda x, _: numpy.ones(x.shape, dtype=numpy.float64),
        "none"                        : lambda x, _: numpy.ones(x.shape, dtype=numpy.float64),
        "maximum_measured_value"      : lambda x, _: numpy.max(numpy.abs(x)) * numpy.ones(x.shape, dtype=numpy.float64),
        "average_measured_value"      : lambda x, _: numpy.average(numpy.abs(x)) * numpy.ones(x.shape, dtype=numpy.float64),
        "local_measured_value"        : lambda x, _: numpy.abs(x),
        "local_maximum_measured_value": local_maximum_measured_value
    }

    if sensor_normalization_type not in normalization_dict:
        raise RuntimeError(f"Unsupported sensor normalization type \"{sensor_normalization_type}\". Supported types are:\n\t" + "\n\t".join(normalization_dict.keys()))

    normalization_factors = normalization_dict[sensor_normalization_type](measured_values, sensor_normalization_settings)
    for i, sensor in enumerate(list_of_sensors):
        if math.isclose(normalization_factors[i], 0.0, abs_tol=1e-16):
            raise RuntimeError(f"The normalization factor for sensor \"{sensor.GetName()}\" is approximately zero ({normalization_factors[i]}). Cannot normalize.")
        sensor.GetNode().SetValue(KratosSI.SENSOR_NORMALIZATION_FACTOR, normalization_factors[i])
