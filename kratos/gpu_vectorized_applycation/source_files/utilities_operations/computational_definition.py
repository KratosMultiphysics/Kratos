'''
Computational definitions (like macros in a .h): fixed at import, never changed.

The user only chooses, in the "problem_data" block of the project parameters (JSON):
    "parallel_type" : "open_mp" | "gpu"
    "precision"     : "float32" | "float64"
'''
import enum
from types import MappingProxyType

import numpy as np


@enum.unique
class Device(enum.Enum):
    CPU = enum.auto()    # NumPy / SciPy
    GPU = enum.auto()    # CuPy

@enum.unique
class Precision(enum.Enum):
    FLOAT32 = enum.auto()
    FLOAT64 = enum.auto()


INDEX_DTYPE             = np.int32      # node and element indices (the same dtype object in NumPy and CuPy)
DEFAULT_PARALLEL_TYPE   = "open_mp"     # used when "parallel_type" is not given in problem_data
DEFAULT_PRECISION       = "float64"     # used when "precision" is not given in problem_data

PRECISION_DTYPE = MappingProxyType({        # read-only (the same dtype objects in NumPy and CuPy)
    Precision.FLOAT32 : np.float32,
    Precision.FLOAT64 : np.float64,
})

DEVICE_FROM_JSON = MappingProxyType({       # read-only: "parallel_type" in problem_data
    "open_mp" : Device.CPU,
    "OpenMP"  : Device.CPU,
    "gpu"     : Device.GPU,
    "GPU"     : Device.GPU,
})

PRECISION_FROM_JSON = MappingProxyType({    # read-only: "precision" in problem_data
    "float32" : Precision.FLOAT32,
    "float64" : Precision.FLOAT64,
})
