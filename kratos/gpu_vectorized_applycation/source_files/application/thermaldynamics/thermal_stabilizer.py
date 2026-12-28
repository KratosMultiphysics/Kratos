r'''
ThermalStabilizer: stabilization of the advective term of the thermal problem (StabilizerBase)

    RHS(T) -= K_stab T,         tau_e = tau_factor / (c_1 alpha / h_e^2 + c_2 |a_e| / h_e)

tau and K_stab are built once, because the velocity and the diffusivity are constant in time.
It acts only on the convective term (no projection step).

JSON ("solver_settings" / "physics" / "THERMAL" / "stabilization_settings"): the common keys of StabilizerBase
'''
import numpy as np
import scipy.sparse

# Note: import path to be fixed once the location of the package is decided
from stabilizer.stabilizer_base import StabilizerBase
from stabilizer.stabilizer_definition import StabilizationType


class ThermalStabilizer(StabilizerBase):

    def __init__(self, settings, mesh, utilities, host_mesh, velocity_el, thermal_diffusivity, advection_matrix, operators):
        # host_mesh: PhysicsMesh with host arrays. velocity_el: elemental advection velocity (host). advection_matrix: host C
        super().__init__(settings, mesh, utilities)

        self.host_mesh              = host_mesh
        self.velocity_el            = velocity_el
        self.thermal_diffusivity    = thermal_diffusivity
        self.advection_matrix       = advection_matrix
        self.operators              = operators
        self.Initialize()

    def InitializeOperators(self):
        # Constant tau: computed once, with K_stab
        tau_el                      = self.tau_factor * self._ComputeElementalTau()
        self.tau[...]               = self.utilities.ToDevice(tau_el)

        assemble_matrix             = {StabilizationType.VMS: self._AssembleVMSMatrix}[self.type]
        self.matrix                 = self.operators.MoveMatrixToDevice(assemble_matrix(tau_el))

    def StabilizeConvectiveTerm(self, rhs, temperature):
        # rhs -= K_stab T (without M^{-1})
        self.operators.SubtractMatrixVectorProduct(self.matrix, temperature, rhs)

    def _ComputeElementalTau(self):
        # 1 / (c_1 alpha / h^2 + c_2 |a_e| / h)
        h = self.host_mesh.h
        return 1.0 / (self.c_1 * self.thermal_diffusivity / h**2 + self.c_2 * np.linalg.norm(self.velocity_el, axis=1) / h)

    def _AssembleVMSMatrix(self, tau_el):
        # K_oss = K1 - K2 M^{-1} C - C^T M^{-1} K2^T + C^T M^{-1} K3 M^{-1} C    (symmetric positive semi-definite)
        #     K1_ij = \int tau (a . \nabla N_i) (a . \nabla N_j)
        #     K2_ij = \int tau (a . \nabla N_i) N_j
        #     K3_ij = \int tau N_i N_j, lumped
        mesh        = self.host_mesh
        C           = self.advection_matrix
        n_in_el     = mesh.connectivity.shape[1]
        a_dN        = np.einsum("ed,ejd->ej", self.velocity_el, mesh.DN)    # a_e . \nabla N_j
        tau_vol     = tau_el * mesh.elemental_volumes

        K1          = self.operators.AssembleMatrix(np.einsum("e,ei,ej->eij", tau_vol, a_dN, a_dN))
        K2          = self.operators.AssembleMatrix(np.einsum("e,ei,j->eij", tau_vol, a_dN, mesh.N))
        K3          = scipy.sparse.diags(np.bincount(mesh.connectivity.ravel(), weights=np.repeat(tau_vol / n_in_el, n_in_el), minlength=mesh.n_nodes))
        Minv        = scipy.sparse.diags(mesh.inverse_lumped_mass)
        return K1 - K2 @ Minv @ C - C.T @ Minv @ K2.T + C.T @ Minv @ K3 @ Minv @ C

    # Attributes (all of them, no exceptions)
    def _DeclareAttributes(self):
        super()._DeclareAttributes()
        self.host_mesh              = None    # PhysicsMesh with host arrays (float64): assembly
        self.velocity_el            = None    # host (n_el, dim): advection velocity, one Gauss point
        self.thermal_diffusivity    = None    # float: alpha
        self.advection_matrix       = None    # host CSR: C
        self.operators              = None    # SparseOperators
        self.matrix                 = None    # device CSR: K_stab
