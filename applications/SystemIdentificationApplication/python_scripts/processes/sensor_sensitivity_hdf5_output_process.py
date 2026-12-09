import h5py
import KratosMultiphysics as Kratos
from pathlib import Path
import numpy as np
import KratosMultiphysics.SystemIdentificationApplication as KratosSI
from KratosMultiphysics.OptimizationApplication.utilities.optimization_problem import OptimizationProblem
from KratosMultiphysics.OptimizationApplication.utilities.component_data_view import ComponentDataView
from KratosMultiphysics.SystemIdentificationApplication.utilities.sensor_utils import GetSensors

def Factory(model: Kratos.Model, parameters: Kratos.Parameters, optimization_problem: OptimizationProblem) -> Kratos.OutputProcess:
    if not parameters.Has("settings"):
        raise RuntimeError(f"SensorSensitivityHDF5OutputProcess instantiation requires a \"settings\" in parameters [ parameters = {parameters}].")
    return SensorSensitivityHDF5OutputProcess(model, parameters["settings"], optimization_problem)


class SensorSensitivityHDF5OutputProcess(Kratos.OutputProcess):
    def __init__(self, model: Kratos.Model, parameters: Kratos.Parameters, optimization_problem: OptimizationProblem):
        Kratos.OutputProcess.__init__(self)

        default_parameters = Kratos.Parameters("""{
            "sensor_group_name"  : "",
            "hdf5_file_name"     : "",
            "hdf5_dataset_prefix": "/data",
            "list_of_variables"  : []
        }""")

        parameters.ValidateAndAssignDefaults(default_parameters)
        self.optimization_problem = optimization_problem
        self.model = model

        self.sensor_group_name = parameters["sensor_group_name"].GetString()
        self.hdf5_file_name = parameters["hdf5_file_name"].GetString()
        self.hdf5_dataset_prefix = parameters["hdf5_dataset_prefix"].GetString()
        self.list_of_variables = [Kratos.KratosGlobals.GetVariable(var_name) for var_name in parameters["list_of_variables"].GetStringArray()]

    def IsOutputStep(self) -> bool:
        return True

    def ExecuteBeforeSolutionLoop(self):
        if "<TEST_ANALYSIS_NAME>" not in self.hdf5_file_name and "<step>" not in self.hdf5_file_name:
            path = Path(self.hdf5_file_name)
            if path.exists():
                path.unlink()

    def PrintOutput(self) -> None:
        file_mode = "w" if "<step>" in self.hdf5_file_name else "a"
        sensor_group_data = ComponentDataView(self.sensor_group_name, self.optimization_problem)
        unbuffered = sensor_group_data.GetUnBufferedData()
        list_of_sensors = GetSensors(sensor_group_data)

        sensor_mp = self.model[self.sensor_group_name]
        test_analysis_name = (
            str(sensor_mp.ProcessInfo[KratosSI.TEST_ANALYSIS_NAME])
            if sensor_mp.ProcessInfo.Has(KratosSI.TEST_ANALYSIS_NAME)
            else ""
        )

        resolved_file_name = (
            self.hdf5_file_name
            .replace("<step>", str(self.optimization_problem.GetStep()))
            .replace("<TEST_ANALYSIS_NAME>", test_analysis_name)
        )
        resolved_prefix = self.hdf5_dataset_prefix.replace("<TEST_ANALYSIS_NAME>", test_analysis_name)

        path = Path(resolved_file_name)
        path.parent.mkdir(exist_ok=True, parents=True)

        with h5py.File(path, file_mode) as h5_file:
            if test_analysis_name != "":
                meta_grp = h5_file.require_group("metadata")
                analysis_names: 'list[str]' = []
                if "test_analysis_names" in meta_grp:
                    analysis_names = [
                        v.decode("utf-8") if isinstance(v, (bytes, np.bytes_)) else str(v)
                        for v in meta_grp["test_analysis_names"][:]
                    ]
                if test_analysis_name not in analysis_names:
                    analysis_names.append(test_analysis_name)
                    if "test_analysis_names" in meta_grp:
                        del meta_grp["test_analysis_names"]
                    str_dtype = h5py.string_dtype(encoding="utf-8")
                    meta_grp.create_dataset("test_analysis_names", data=np.array(analysis_names, dtype=object), dtype=str_dtype)
                    meta_grp.attrs["number_of_analyses"] = len(analysis_names)

                    if "scenario_weights" in meta_grp:
                        del meta_grp["scenario_weights"]
                    if unbuffered.HasValue("test_analysis_weights"):
                        weights_dict = unbuffered.GetValue("test_analysis_weights")
                        if all(weights_dict.HasValue(name) for name in analysis_names):
                            raw_weights = np.array([weights_dict.GetValue(name) for name in analysis_names], dtype=np.float64)
                            weights = raw_weights / float(np.sum(raw_weights))
                        else:
                            weights = np.full(len(analysis_names), 1.0 / len(analysis_names), dtype=np.float64)
                    else:
                        weights = np.full(len(analysis_names), 1.0 / len(analysis_names), dtype=np.float64)
                    meta_grp.create_dataset("scenario_weights", data=weights)

            for variable in self.list_of_variables:
                var_ds_name = f"{resolved_prefix}/{variable.Name()}"
                ta = Kratos.TensorAdaptors.VariableTensorAdaptor(sensor_mp.Nodes, variable)
                ta.CollectData()
                if var_ds_name in h5_file and h5_file[var_ds_name].shape == ta.data.shape:
                    h5_file[var_ds_name][...] = ta.data
                else:
                    if var_ds_name in h5_file:
                        del h5_file[var_ds_name]
                    h5_file.create_dataset(var_ds_name, data=ta.data)

            sensors_to_write = list_of_sensors
            if sensor_mp.ProcessInfo.Has(KratosSI.SENSOR_NAME):
                active_sensor_name = str(sensor_mp.ProcessInfo[KratosSI.SENSOR_NAME])
                matched = [s for s in list_of_sensors if s.GetName() == active_sensor_name]
                if matched:
                    sensors_to_write = matched

            for sensor in sensors_to_write:
                for ta_name, ta in sensor.GetTensorAdaptorsMap().items():
                    current_dataset_name = f"{resolved_prefix}/{sensor.GetName()}/{ta_name}"
                    if current_dataset_name in h5_file and h5_file[current_dataset_name].shape == ta.data.shape:
                        h5_file[current_dataset_name][...] = ta.data
                    else:
                        if current_dataset_name in h5_file:
                            del h5_file[current_dataset_name]
                        dataset = h5_file.create_dataset(current_dataset_name, data=ta.data)
                        model_part = Kratos.ModelPartUtils.GetModelPart(self.model, ta.GetContainer())
                        dataset.attrs["__container_type"] = ta.GetContainer().__class__.__name__
                        if model_part is not None:
                            dataset.attrs["__model_part_name"] = model_part.FullName()
