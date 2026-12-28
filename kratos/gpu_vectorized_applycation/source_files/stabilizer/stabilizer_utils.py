r'''
StabilizerUtils: the common operations of the stabilizers (OSS)

L2 projection onto V_h of a field f:    (v_h, Pi) = (v_h, f)  for all v_h in V_h

With the lumped mass:                   Pi = M_L^{-1} b,   b_i = \int N_i f

b is built in one of two ways:
    f depends on the state (e.g. u . grad u)         AssembleProjectionRHS (elemental values, assembled) u is tiem dependent
    f = A phi, A constant (e.g. G p)                 MultiplyProjectionRHS (sparse product or matrix procut)

The stabilization then uses the orthogonal part f - Pi. where Pi is the information ontianed within the V_h

Note that the assembly and the sparse product duplicate CFDUtils and SparseOperators (to be moved to a common utility).
'''
# Note: import path to be fixed once the location of the package is decided
from utilities_operations.computational_definition import Device


class StabilizerUtils():

    def __init__(self, mesh, utilities):
        # mesh: PhysicsMesh (device)
        #This emulates the design of c++(a priori we know which attributes the class has)
        self._DeclareAttributes()

        self.mesh       = mesh
        self.xp         = utilities.xp
        self.spmv       = self._ImportSpmv(utilities.device)

    #here b is constructed b_i = N_i f
    def AssembleProjectionRHS(self, elemental_values, out):
        # b_i = sum_e (\int N_i f)_e; elemental_values (n_el, n_in_el[, dim]) already integrated
        out.fill(0.0)
        self.xp.add.at(out, self.mesh.connectivity, elemental_values)

    #b = G f
    def MultiplyProjectionRHS(self, matrix, field, out):
        # b = A phi
        # Note that an empty matrix must be skipped: CuPy's spmv ignores it (as in SparseOperators)
        out.fill(0.0)
        if matrix.nnz == 0:
            return
        if self.spmv is not None:
            self.spmv(matrix, field.ravel(), y=out.ravel(), alpha=1.0, beta=0.0)
        else:
            out.ravel()[:] = matrix @ field.ravel()

    #Usign the lumped mass we find the proejciton term
    def ComputeProjection(self, projection_rhs, out, out_el=None):
        # Pi = M_L^{-1} b 
        inverse_mass = self.mesh.inverse_lumped_mass
        self.xp.multiply(projection_rhs, inverse_mass if projection_rhs.ndim == 1 else inverse_mass[:, None], out=out)
        if out_el is not None:
            self.xp.take(out, self.mesh.connectivity, axis=0, out=out_el)

    def _ImportSpmv(self, device):
        if device == Device.GPU:
            import cupyx.cusparse
            return cupyx.cusparse.spmv
        return None

    # Attributes (all of them, no exceptions)
    def _DeclareAttributes(self):
        self.mesh       = None    # PhysicsMesh (device)
        self.xp         = None    # array module (CuPy or NumPy)
        self.spmv       = None    # cuSPARSE spmv on the GPU, None on the CPU
