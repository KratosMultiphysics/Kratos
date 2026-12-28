'''
Computational utilities: everything that differs between CPU (NumPy/SciPy) and GPU (CuPy).

- Built once from the project parameters (JSON), "problem_data" block: "parallel_type" and "precision".
- The object holds all the information (no global state): pass it to every class that allocates or moves arrays
  (MeshManager, DataContainer, ...), which then allocate with its float_dtype and index_dtype.
- Kratos always stores float64 on the host: the conversion to float_dtype happens only in ToDevice / ToHost.
'''
import numpy as np

# Note: import path to be fixed once the location of the package is decided
from utilities_operations.computational_definition import (Device, DEVICE_FROM_JSON, PRECISION_FROM_JSON, PRECISION_DTYPE, INDEX_DTYPE,
                                      DEFAULT_PARALLEL_TYPE, DEFAULT_PRECISION)


class ComputationalUtilities():

    def __init__(self, project_parameters):
        #This emulates the design of c++(a priori we know which attributes the class has)
        self._DeclareAttributes()

        # Read the user choice from the JSON labels (the defaults are the ones of the existing solvers)
        problem_data    = project_parameters["problem_data"]
        parallel_type   = problem_data["parallel_type"].GetString() if problem_data.Has("parallel_type") else DEFAULT_PARALLEL_TYPE
        precision       = problem_data["precision"].GetString()     if problem_data.Has("precision")     else DEFAULT_PRECISION
        
        if parallel_type not in DEVICE_FROM_JSON:
            raise ValueError(f"Provided parallel type is '{parallel_type}'. Available: {list(DEVICE_FROM_JSON.keys())}.")
        if precision not in PRECISION_FROM_JSON:
            raise ValueError(f"Provided precision is '{precision}'. Available: {list(PRECISION_FROM_JSON.keys())}.")

        self.device                                 = DEVICE_FROM_JSON[parallel_type]
        self.float_dtype                            = PRECISION_DTYPE[PRECISION_FROM_JSON[precision]]
        
        #Index use only int32 to reduce memory
        self.index_dtype                            = INDEX_DTYPE
        self.xp, self.sparse, self.sparse_linalg    = self._ImportArrayModules(self.device)

    #------------------------ CPU <-> GPU ------------------------#
    #Move data to GPU memory space
    def ToDevice(self, array, dtype=None):
        # Host array (e.g. Kratos adaptor data) -> array of this device, float_dtype unless another dtype is given
        return self.xp.asarray(array, dtype=self.float_dtype if dtype is None else dtype)

    
    #Move data to the RAM(kratos allocation space)
    def ToHost(self, array):
        return self.xp.asnumpy(array) if self.device == Device.GPU else np.asarray(array)

    def ToHostScalars(self, *scalars):
        # Several 0-d device (or host) scalars -> Python floats, with one single device -> host transfer
        # Note that each value is converted to float64 first (float32 -> float64 is exact)
        stacked = self.xp.stack([self.xp.asarray(scalar, dtype=np.float64).reshape(()) for scalar in scalars])
        return [float(value) for value in self.ToHost(stacked)]

    #------------------------ Sizes ------------------------#
    def AllocateFloatArray(self, shape):
        return self.xp.zeros(shape, dtype=self.float_dtype)

    def AllocateIndexArray(self, shape):
        return self.xp.zeros(shape, dtype=self.index_dtype)

    def CheckIndexRange(self, n):
        # The indices 0 .. n-1 must fit in index_dtype
        if n - 1 > np.iinfo(self.index_dtype).max:
            raise ValueError(f"{n} entries do not fit in {np.dtype(self.index_dtype).name} indices (max {np.iinfo(self.index_dtype).max}).")

    #------------------------ Backend modules ------------------------#
    def _ImportArrayModules(self, device):
        # The modules are kept in the object (no globals): xp, sparse, sparse_linalg
        if device == Device.GPU:
            import cupy as cp
            import cupyx.scipy.sparse as csp
            import cupyx.scipy.sparse.linalg as csp_linalg
            return cp, csp, csp_linalg

        import scipy.sparse as sp
        import scipy.sparse.linalg as sp_linalg
        return np, sp, sp_linalg

    # Attributes (all of them, no exceptions)
    def _DeclareAttributes(self):
        self.device         = None    # Device: CPU or GPU ("parallel_type" in the JSON)
        self.float_dtype    = None    # np.float32 or np.float64 ("precision" in the JSON)
        self.index_dtype    = None    # INDEX_DTYPE (int32)
        self.xp             = None    # module: numpy or cupy
        self.sparse         = None    # module: scipy.sparse or cupyx.scipy.sparse
        self.sparse_linalg  = None    # module: scipy.sparse.linalg or cupyx.scipy.sparse.linalg
