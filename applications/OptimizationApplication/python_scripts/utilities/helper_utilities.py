from pathlib import Path
from typing import Any
import numpy as np

import KratosMultiphysics as Kratos
from KratosMultiphysics.kratos_utilities import GetListOfAvailableApplications
from KratosMultiphysics.kratos_utilities import GetKratosMultiphysicsPath

def GetMappingVector(mapping_vector_a: np.array, vector_a: np.array, mapping_vector_b: np.array, default_value: float):
    # 1. Sort mapping_vector_a and reorder vector_a to match
    sort_idx = np.argsort(mapping_vector_a)
    sorted_map_a = mapping_vector_a[sort_idx]
    sorted_vec_a = vector_a[sort_idx]

    # 2. Find insertion indices for mapping_vector_b inside sorted_map_a
    idx = np.searchsorted(sorted_map_a, mapping_vector_b)

    # 3. Verify which IDs actually exist (handle out-of-bounds and non-exact matches)
    valid_mask = (idx < len(sorted_map_a)) & (
        sorted_map_a[np.minimum(idx, len(sorted_map_a) - 1)] == mapping_vector_b
    )

    # 4. Build an aligned version of vector_a of size m, filled with default_value
    aligned_a = np.full(len(mapping_vector_b), default_value, dtype=vector_a.dtype)
    aligned_a[valid_mask] = sorted_vec_a[idx[valid_mask]]

    return aligned_a

def GetClassModuleFromKratos(full_class_name: str) -> str:
    sub_module_paths = full_class_name.split(".")

    if not sub_module_paths:
        raise RuntimeError("Empty class names are not allowed.")

    relative_sub_module = Kratos.StringUtilities.ConvertCamelCaseToSnakeCase(sub_module_paths[-1])
    if len(sub_module_paths) > 1:
        relative_sub_module = ".".join(sub_module_paths[:-1]) + f".{relative_sub_module}"

    relative_sub_module_path = relative_sub_module.replace(".", "/")
    kratos_path = GetKratosMultiphysicsPath()

    # check whether it is in Kratos core
    if Path(f"{kratos_path}/{relative_sub_module_path}.py").is_file():
        return f"KratosMultiphysics.{relative_sub_module}", sub_module_paths[-1]

    # now check if it is found in any of the compiled applications
    list_of_available_appliacations = GetListOfAvailableApplications()

    module_application = ""
    for application in list_of_available_appliacations:
        if Path(f"{kratos_path}/{application}/{relative_sub_module_path}.py").is_file():
            module_application = f"KratosMultiphysics.{application}.{relative_sub_module}"

    if module_application != "":
        return module_application, sub_module_paths[-1]
    else:
        raise RuntimeError(f"{full_class_name} is not found in KratosMultiphysics core or any of the available application directories in Kratos. Available applications:\n\t" + "\n\t".join(list_of_available_appliacations))

def CallOnAll(list_of_objects: 'list[Any]', method: Any, *args, **kwargs):
    for obj in list_of_objects:
        getattr(obj, method.__name__)(*args, **kwargs)
