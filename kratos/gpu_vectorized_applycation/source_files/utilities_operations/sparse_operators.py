r'''
SparseOperators: nodal matrices of one physics mesh (CSR)

- The matrices are assembled once on the host (SciPy, float64) and moved to the device in the float size of the JSON.
- The products are accumulated in place into the RHS: no temporary arrays on the GPU.
'''
import numpy as np
import scipy.sparse

# Note: import path to be fixed once the location of the package is decided
from utilities_operations.computational_definition import Device


class SparseOperators():

    def __init__(self, connectivity, n_nodes, utilities):
        #This emulates the design of c++(a priori we know which attributes the class has)
        self._DeclareAttributes()

        n_in_el             = connectivity.shape[1]
        self.utilities      = utilities
        self.shape          = (n_nodes, n_nodes)
        self.rows           = np.repeat(connectivity, n_in_el, axis=1).ravel()      # A_el[e,i,j] -> row connectivity[e,i]
        self.columns        = np.tile(connectivity, (1, n_in_el)).ravel()           # A_el[e,i,j] -> column connectivity[e,j]
        self.spmv           = self._ImportSpmv()

    def AssembleMatrix(self, elemental_matrices):
        # (n_el, n_in_el, n_in_el) -> host CSR: the entries of the shared nodes are summed
        return scipy.sparse.coo_matrix((elemental_matrices.ravel(), (self.rows, self.columns)), shape=self.shape).tocsr()

    def MoveMatrixToDevice(self, matrix):
        matrix = matrix.tocsr()
        matrix.sum_duplicates()    # canonical CSR (sorted indices, no duplicates): required by cuSPARSE spmv
        return self.utilities.sparse.csr_matrix(matrix.astype(self.utilities.float_dtype))

    def SubtractMatrixVectorProduct(self, matrix, phi, rhs):
        # rhs -= A phi
        self.AccumulateMatrixVectorProduct(matrix, phi, rhs, -1.0)

    def AccumulateMatrixVectorProduct(self, matrix, phi, rhs, alpha):
        # rhs += alpha A phi
        # Note that an empty matrix (e.g. K_stab without velocity) must be skipped: CuPy's spmv sets y = 0 and ignores beta
        if matrix.nnz == 0:
            return
        if self.spmv is not None:
            self.spmv(matrix, phi, y=rhs, alpha=alpha, beta=1.0)
        elif alpha == -1.0:
            rhs -= matrix @ phi
        else:
            rhs += alpha * (matrix @ phi)

    def ComputeAssemblyPositions(self, matrix):
        # Device indices: position of every elemental entry (rows, columns) within matrix.data (canonical CSR)
        indptr      = self.utilities.ToHost(matrix.indptr).astype(np.int64)
        indices     = self.utilities.ToHost(matrix.indices).astype(np.int64)
        n_columns   = matrix.shape[1]
        csr_keys    = np.repeat(np.arange(matrix.shape[0], dtype=np.int64), np.diff(indptr)) * n_columns + indices
        entry_keys  = self.rows.astype(np.int64) * n_columns + self.columns
        positions   = np.searchsorted(csr_keys, entry_keys)
        if not np.array_equal(csr_keys[positions], entry_keys):
            raise ValueError("The matrix pattern does not contain all the elemental entries.")
        return self.utilities.ToDevice(positions, dtype=self.utilities.index_dtype)

    def AssembleMatrixValues(self, elemental_matrices, matrix, positions):
        # In place, on the device: matrix.data = sum of the elemental entries (fixed pattern, values change)
        matrix.data.fill(0.0)
        self.utilities.xp.add.at(matrix.data, positions, elemental_matrices.ravel())

    def _ImportSpmv(self):
        if self.utilities.device == Device.GPU:
            import cupyx.cusparse
            return cupyx.cusparse.spmv
        return None

    # Attributes (all of them, no exceptions)
    def _DeclareAttributes(self):
        self.utilities      = None    # ComputationalUtilities
        self.shape          = None    # tuple: (n_nodes, n_nodes)
        self.rows           = None    # host array: row of every elemental entry
        self.columns        = None    # host array: column of every elemental entry
        self.spmv           = None    # cuSPARSE in-place product (None on the CPU)
