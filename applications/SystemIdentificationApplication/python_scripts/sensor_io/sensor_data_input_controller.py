import re
import h5py # TODO: Remove once HDF5Application is properly setup to function with Expressions
import numpy
import KratosMultiphysics as Kratos
import KratosMultiphysics.SystemIdentificationApplication as KratosSI
from KratosMultiphysics.OptimizationApplication.model_part_controllers.model_part_controller import ModelPartController
from KratosMultiphysics.OptimizationApplication.utilities.optimization_problem import OptimizationProblem
from KratosMultiphysics.SystemIdentificationApplication.utilities.sensor_utils import GetSensors
from KratosMultiphysics.SystemIdentificationApplication.utilities.sensor_utils import AddMaskStatusController
from KratosMultiphysics.OptimizationApplication.utilities.component_data_view import ComponentDataView

def Factory(model: Kratos.Model, parameters: Kratos.Parameters, optimization_problem: OptimizationProblem) -> ModelPartController:
    if not parameters.Has("settings"):
        raise RuntimeError(f"SensorDataInputController instantiation requires a \"settings\" in parameters [ parameters = {parameters}].")
    return SensorDataInputController(model, parameters["settings"], optimization_problem)

class SensorDataInputController(ModelPartController):
    def __init__(self, model: Kratos.Model, parameters: Kratos.Parameters, optimization_problem: OptimizationProblem):
        default_settings = Kratos.Parameters("""{
            "sensor_group_name"        : "",
            "sensor_mask_name"         : "<DATA_FIELD_NAME>_mask",
            "domain_model_part_name"   : "",
            "mask_scaling_norm"        : "l2_norm",
            "mask_scaling_method"      : "all",
            "domain_size_normalization": true,
            "h5_file_name"             : "",
            "data_field_name"          : "",
            "echo_level"               : 0,
            "kd_tree_settings"         : {
                "use_kd_tree"  : true,
                "leaf_max_size": 100
            }
        }""")

        self.model = model
        self.optimization_problem = optimization_problem
        parameters.ValidateAndAssignDefaults(default_settings)

        self.sensor_group_name = parameters["sensor_group_name"].GetString()
        self.sensor_mask_name = parameters["sensor_mask_name"].GetString()
        self.domain_model_part_name = parameters["domain_model_part_name"].GetString()
        self.h5_file_name = parameters["h5_file_name"].GetString()
        self.data_field_name = parameters["data_field_name"].GetString()
        self.echo_level = parameters["echo_level"].GetInt()
        self.mask_scaling_method = parameters["mask_scaling_method"].GetString()
        self.domain_size_normalization = parameters["domain_size_normalization"].GetBool()

        if self.mask_scaling_method not in ["all", "sensor_wise"]:
            raise RuntimeError(
                f"Unsupported mask scaling method = \"{self.mask_scaling_method}\" provided. "
                f"Followings are supported:\n\tall\n\tsensor_wise"
            )

        mask_scaling_norm = parameters["mask_scaling_norm"].GetString()
        if mask_scaling_norm == "none":
            self.norm_mask = lambda x: 1.0
        elif mask_scaling_norm == "inf_norm":
            self.norm_mask = lambda x: float(numpy.linalg.norm(x.data, ord=numpy.inf))
        elif mask_scaling_norm == "l2_norm":
            self.norm_mask = lambda x: float(numpy.linalg.norm(x.data))
        else:
            raise RuntimeError(
                f"Unsupported mask scaling method [ mask_scaling = {mask_scaling_norm} ]. "
                f"Supported methods are:\n\t" + "\n\t".join(["none", "inf_norm", "l2_norm"])
            )

        parameters["kd_tree_settings"].ValidateAndAssignDefaults(default_settings["kd_tree_settings"])

        self.use_kd_tree = parameters["kd_tree_settings"]["use_kd_tree"].GetBool()
        self.leaf_max_size = parameters["kd_tree_settings"]["leaf_max_size"].GetInt()
        self.sensor_mask_statuses: 'list[KratosSI.SensorMaskStatus]' = []
        self.sensor_mask_status_kd_trees: 'list[KratosSI.SensorMaskStatusKDTree]' = []

    def _FindMatchingDatasets(self, h5_file: h5py.File, sensor: KratosSI.Sensors.Sensor) -> 'dict[str, str]':
        sensor_name = sensor.GetName()
        sensor_id_str = str(sensor.GetNode().Id)
        pattern_str = (
            self.data_field_name
            .replace("<SENSOR_NAME>", re.escape(sensor_name))
            .replace("<SENSOR_ID>", re.escape(sensor_id_str))
            .lstrip("/")
        )
        compiled_pattern = re.compile(pattern_str)

        # Descend through leading literal segments before scanning HDF5 datasets.
        current_obj: 'h5py.Group | h5py.Dataset' = h5_file
        prefix_parts: 'list[str]' = []
        for segment in pattern_str.split("/"):
            if re.escape(segment) != segment:
                break
            if not isinstance(current_obj, h5py.Group) or segment not in current_obj:
                return {}
            current_obj = current_obj[segment]
            prefix_parts.append(segment)

        prefix = "/".join(prefix_parts)
        matched_items: 'list[tuple[str, re.Match[str]]]' = []
        if isinstance(current_obj, h5py.Dataset):
            match = compiled_pattern.fullmatch(prefix)
            if match is not None:
                matched_items.append((prefix, match))
        elif isinstance(current_obj, h5py.Group):
            def _CollectMatch(name: str, obj: 'h5py.Group | h5py.Dataset') -> None:
                if isinstance(obj, h5py.Dataset):
                    full_path = f"{prefix}/{name}" if prefix else name
                    match = compiled_pattern.fullmatch(full_path)
                    if match is not None:
                        matched_items.append((full_path, match))
            current_obj.visititems(_CollectMatch)

        if not matched_items:
            return {}

        if compiled_pattern.groups > 0:
            keys = [
                "_".join(g for g in match.groups() if g is not None).replace("/", "_")
                for _, match in matched_items
            ]
        else:
            keys = [full_path.rsplit("/", 1)[-1] for full_path, _ in matched_items]
            if len(set(keys)) < len(matched_items):
                keys = [
                    "_".join(p for p in full_path.split("/") if p not in (sensor_name, sensor_id_str))
                    or full_path.replace("/", "_")
                    for full_path, _ in matched_items
                ]

        return {key: full_path for key, (full_path, _) in zip(keys, matched_items)}

    def ImportModelPart(self) -> None:
        sensor_group_data = ComponentDataView(self.sensor_group_name, self.optimization_problem)
        list_of_sensors = GetSensors(sensor_group_data)

        with h5py.File(self.h5_file_name, "r") as h5_file:
            sensor_matches: 'list[dict[str, str]]' = []
            for sensor in list_of_sensors:
                matches = self._FindMatchingDatasets(h5_file, sensor)
                if not matches:
                    raise RuntimeError(
                        f"No datasets matched \"{self.data_field_name}\" in \"{self.h5_file_name}\" "
                        f"[ sensor name = \"{sensor.GetName()}\", sensor id = \"{sensor.GetNode().Id}\" ]."
                    )
                sensor_matches.append(matches)

            reference_keys = set(sensor_matches[0].keys())
            for sensor, matches in zip(list_of_sensors[1:], sensor_matches[1:]):
                if set(matches.keys()) != reference_keys:
                    missing = sorted(reference_keys - set(matches.keys()))
                    extra = sorted(set(matches.keys()) - reference_keys)
                    raise RuntimeError(
                        f"Matched mask keys for sensor \"{sensor.GetName()}\" (id = {sensor.GetNode().Id}) "
                        f"differ from \"{list_of_sensors[0].GetName()}\". Missing: {missing}, Extra: {extra}."
                    )

            sorted_keys = sorted(reference_keys)
            if len(sorted_keys) > 1 and "<DATA_FIELD_NAME>" not in self.sensor_mask_name:
                raise RuntimeError(
                    f"\"sensor_mask_name\" = \"{self.sensor_mask_name}\" must contain \"<DATA_FIELD_NAME>\" "
                    f"when multiple masks ({len(sorted_keys)}) match \"{self.data_field_name}\"."
                )

            for data_field_key in sorted_keys:
                mask_name = self.sensor_mask_name.replace("<DATA_FIELD_NAME>", data_field_key)
                dataset_paths = [matches[data_field_key] for matches in sensor_matches]
                self._LoadMaskSet(h5_file, sensor_group_data, list_of_sensors, mask_name, dataset_paths)

    def _LoadMaskSet(
        self,
        h5_file: h5py.File,
        sensor_group_data: ComponentDataView,
        list_of_sensors: 'list[KratosSI.Sensors.Sensor]',
        mask_name: str,
        dataset_paths: 'list[str]'
    ) -> None:
        list_of_masks: 'list[Kratos.TensorAdaptors.DoubleTensorAdaptor]' = []
        max_norm = 0.0

        for sensor, current_sensor_data_field_name in zip(list_of_sensors, dataset_paths):
            sensor_id = sensor.GetNode().Id
            sensor_name = sensor.GetName()

            dataset = h5_file.get(current_sensor_data_field_name)
            if not isinstance(dataset, h5py.Dataset):
                raise RuntimeError(
                    f"The sensor data not found or not a dataset at \"{current_sensor_data_field_name}\" "
                    f"[ sensor name = \"{sensor_name}\", sensor id = \"{sensor_id}\" ]. Found data = \n{dataset}"
                )

            container_type = dataset.attrs["__container_type"]
            if "__model_part_name" in dataset.attrs.keys():
                domain_model_part = self.model[dataset.attrs["__model_part_name"]]
            else:
                domain_model_part = self.model[self.domain_model_part_name]

            if container_type in ["NodalExpression", "NodesArray"]:
                ta = Kratos.TensorAdaptors.DoubleTensorAdaptor(domain_model_part.Nodes, Kratos.DoubleNDData(dataset[:]), copy=False)
                domain_size_ta = Kratos.TensorAdaptors.GeometryMetricsTensorAdaptor(domain_model_part.Nodes, Kratos.TensorAdaptors.GeometryMetricsTensorAdaptor.Metric.DomainSize)
            elif container_type in ["ConditionExpression", "ConditionsArray"]:
                ta = Kratos.TensorAdaptors.DoubleTensorAdaptor(domain_model_part.Conditions, Kratos.DoubleNDData(dataset[:]), copy=False)
                domain_size_ta = Kratos.TensorAdaptors.GeometryMetricsTensorAdaptor(domain_model_part.Conditions, Kratos.TensorAdaptors.GeometryMetricsTensorAdaptor.Metric.DomainSize)
            elif container_type in ["ElementExpression", "ElementsArray"]:
                ta = Kratos.TensorAdaptors.DoubleTensorAdaptor(domain_model_part.Elements, Kratos.DoubleNDData(dataset[:]), copy=False)
                domain_size_ta = Kratos.TensorAdaptors.GeometryMetricsTensorAdaptor(domain_model_part.Elements, Kratos.TensorAdaptors.GeometryMetricsTensorAdaptor.Metric.DomainSize)
            else:
                raise RuntimeError(f"Unsupported container type = \"{container_type}\" requested for dataset at \"{current_sensor_data_field_name}\".")

            if self.domain_size_normalization:
                domain_size_ta.CollectData()
                ta.data[:] /= domain_size_ta.data[:]

            norm = self.norm_mask(ta)
            if self.mask_scaling_method == "sensor_wise":
                if norm > 0.0:
                    ta.data[:] /= norm
            else:
                max_norm = max(max_norm, norm)

            list_of_masks.append(ta)

        for mask, sensor in zip(list_of_masks, list_of_sensors):
            if self.mask_scaling_method == "all" and max_norm > 0.0:
                mask.data[:] /= max_norm
            sensor.AddTensorAdaptor(mask_name, mask)

        # now create the mask
        sensor_mask_status = KratosSI.SensorMaskStatus(self.model[self.sensor_group_name], list_of_masks, self.echo_level)
        AddMaskStatusController(sensor_group_data, mask_name, sensor_mask_status)

        sensor_mask_status_kd_tree = KratosSI.SensorMaskStatusKDTree(sensor_mask_status, self.leaf_max_size, self.echo_level, self.use_kd_tree)
        AddMaskStatusController(sensor_group_data, mask_name, sensor_mask_status_kd_tree)

        self.sensor_mask_statuses.append(sensor_mask_status)
        self.sensor_mask_status_kd_trees.append(sensor_mask_status_kd_tree)
        self.sensor_mask_status = sensor_mask_status
        self.sensor_mask_status_kd_tree = sensor_mask_status_kd_tree

    def GetModelPart(self) -> Kratos.ModelPart:
        return self.model[self.sensor_group_name]
