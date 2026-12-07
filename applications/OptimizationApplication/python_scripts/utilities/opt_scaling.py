import abc
import numpy
import typing

import KratosMultiphysics as Kratos
from KratosMultiphysics.OptimizationApplication.utilities.optimization_problem import OptimizationProblem
from KratosMultiphysics.OptimizationApplication.utilities.helper_utilities import GetMappingVector

try:
    import KratosMultiphysics.HDF5Application as KratosHDF5
    from KratosMultiphysics.HDF5Application.core.file_io import OpenHDF5File
except:
    pass

class Scaling(abc.ABC):
    @abc.abstractmethod
    def Scale(self, input_tensor_adaptor: Kratos.TensorAdaptors.DoubleTensorAdaptor) -> Kratos.TensorAdaptors.DoubleTensorAdaptor:
        pass

class ConstantScaling(Scaling):
    def __init__(self, _: Kratos.ModelPart, parameters: Kratos.Parameters, __: OptimizationProblem):
        defaults = Kratos.Parameters("""{
            "type" : "constant",
            "value": 1.0
        }""")
        parameters.ValidateAndAssignDefaults(defaults)

        self.constant_scaling = parameters["value"].GetDouble()

    def Scale(self, input_tensor_adaptor: Kratos.TensorAdaptors.DoubleTensorAdaptor) -> Kratos.TensorAdaptors.DoubleTensorAdaptor:
        result = input_tensor_adaptor.Clone()
        result.data *= self.constant_scaling
        return result


class HDF5Scaling(Scaling):
    def __init__(self, model_part: Kratos.ModelPart, parameters: Kratos.Parameters, optimization_problem: OptimizationProblem):
        defaults = Kratos.Parameters("""{
            "type"             : "hdf5_based",
            "default_value"    : 1.0,
            "file_name"        : "_<step>",
            "id_mapping_path"  : "/data_<step>/id_mapping:1",
            "scaling_data_path": "/data/scaling:1"
        }""")
        parameters.ValidateAndAssignDefaults(defaults)

        self.initialized = False
        self.model_part = model_part
        self.optimization_problem = optimization_problem

        self.default_value = parameters["default_value"].GetDouble()
        self.id_mapping_path = parameters["id_mapping_path"].GetString()
        self.scaling_data_path = parameters["scaling_data_path"].GetString()
        self.file_name = parameters["file_name"].GetString()
        self.mapping_vector: 'typing.Optional[numpy.ndarray]' = None

    def Scale(self, input_tensor_adaptor: Kratos.TensorAdaptors.DoubleTensorAdaptor) -> Kratos.TensorAdaptors.DoubleTensorAdaptor:
        if not self.initialized:
            hdf5_parameters = Kratos.Parameters("""{
                "file_name": "",
                "file_access_mode": "read_only"
            }""")

            hdf5_parameters["file_name"].SetString(self.__GetStepTimeReplacedString(self.file_name))
            with OpenHDF5File(hdf5_parameters, self.model_part) as h5_file:
                t = self.__GetDataSet(self.scaling_data_path, h5_file)
                element_ids = self.__GetDataSet(self.id_mapping_path, h5_file)
                container_ids = numpy.array([entity.Id for entity in input_tensor_adaptor.GetContainer()])
                self.mapping_vector = GetMappingVector(element_ids, t, container_ids, self.default_value)

        result = input_tensor_adaptor.Clone()
        result.data *= self.mapping_vector
        return result

    def __GetStepTimeReplacedString(self, input: str) -> str:
        result = input.replace("<step>", str(self.optimization_problem.GetStep()))
        result = result.replace("<time>", str(self.model_part.ProcessInfo[Kratos.TIME]))
        return result

    def __GetDataSet(self, input_path: str, hdf5_file: KratosHDF5.HDF5File) -> numpy.ndarray:
        input_data = self.__GetStepTimeReplacedString(input_path).split("/")
        prefix = "/" + "/".join(input_data[:-1])
        data_set_name = input_data[-1]

        pos = data_set_name.find(":")
        if pos != -1:
            index = int(data_set_name[pos+1:])
            data_set_name = data_set_name[:pos]
            ta_settings = Kratos.Parameters("""{"prefix": ""}""")
            ta_settings["prefix"].SetString(prefix)
            nd_data, _ = KratosHDF5.NDDataIO(ta_settings, hdf5_file).Read(data_set_name)
            nd_data = nd_data.to_numpy()[:,index]
        else:
            ta_settings = Kratos.Parameters("""{"prefix": ""}""")
            ta_settings["prefix"].SetString(prefix)
            nd_data, _ = KratosHDF5.NDDataIO(ta_settings, hdf5_file).Read(data_set_name)
            nd_data = nd_data.to_numpy()

        return nd_data

def CreateScaling(model_part: Kratos.ModelPart, parameters: Kratos.Parameters, optimization_problem: OptimizationProblem) -> Scaling:
    if not parameters.Has("type"):
        raise RuntimeError(f"The type for the scaling is not found in the parameters. Parameters:\n{parameters}" )

    if not parameters["type"].IsString():
        raise RuntimeError(f"The type of the scaling should be a string. Parameters:\n{parameters}")

    scaling_type = parameters["type"].GetString()

    dict_of_scaling = {
        "constant": ConstantScaling,
        "hdf5_based": HDF5Scaling
    }

    if scaling_type not in list(dict_of_scaling.keys()):
        raise RuntimeError(f"Unsupported scaling type = \"{scaling_type}\". Followings are supported:\n\t" + "\n\t".join(list(dict_of_scaling.keys())))

    return dict_of_scaling[scaling_type](model_part, parameters, optimization_problem)
