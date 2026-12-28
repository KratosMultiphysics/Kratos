"""
Fluid stabilizer acts two fold one per
    convective term (RK stages)     -rho^2 tau_1 (u.grad w, u.grad u - Pi_conv),  Pi_conv(u^n) frozen during the step
    projection step                 tau_1 added to the Poisson matrix, -tau_1 (grad q, Pi_p),  Pi_p(p^n)
    tau_1 = tau_factor / max(1e-3 rho/dt, c_2 rho rho_conv + c_1 mu/h^2)
"""
# Note: import path to be fixed once the location of the package is decided
from stabilizer.stabilizer_base import StabilizerBase


class FluidStabilizer(StabilizerBase):

    def __init__(self, settings, mesh, utilities, kernels, density, viscosity, gradient_matrix):
        # mesh: PhysicsMesh (device). kernels: CFDUtils. gradient_matrix: (w, grad p), gives Pi_p
        super().__init__(settings, mesh, utilities)

        self.kernels                    = kernels
        self.density                    = density
        self.viscosity                  = viscosity
        self.gradient_matrix            = gradient_matrix
        self.Initialize()

    def Allocate(self):
        super().Allocate()
        n_el, n_in_el, dim              = self.mesh.DN.shape
        n_nodes                         = self.mesh.n_nodes
        allocate                        = self.utilities.AllocateFloatArray
        self.momentum_coefficient       = allocate(n_el)
        self.pressure_coefficient       = allocate(n_el)
        self.convective_projection      = allocate((n_nodes, dim))
        self.convective_projection_el   = allocate((n_el, n_in_el, dim))
        self.pressure_projection        = allocate((n_nodes, dim))
        self.pressure_projection_el     = allocate((n_el, n_in_el, dim))
        self.gradient_el                = allocate((n_el, dim, dim))
        self.operator_el                = allocate((n_el, n_in_el, dim))
        self.vector_el                  = allocate((n_el, n_in_el, dim))
        self.scalar_el                  = allocate((n_el, n_in_el))

    def InitializeOperators(self):
        # Constant part of tau_1
        self.inverse_diffusive_time     = self.c_1 * self.viscosity / self.mesh.h**2

    def ComputeTau(self, dt, convective_spectral_radius):
        # tau_1 = tau_factor / max(1e-3 rho/dt, c_2 rho rho_conv + c_1 mu/h^2)
        xp = self.utilities.xp
        xp.multiply(self.c_2 * self.density, convective_spectral_radius, out=self.tau)
        self.tau += self.inverse_diffusive_time
        xp.maximum(self.tau, 1.0e-3 * self.density / dt, out=self.tau)
        xp.reciprocal(self.tau, out=self.tau)
        self.tau *= self.tau_factor

        xp.multiply(self.tau, -self.density * self.density * self.mesh.elemental_volumes, out=self.momentum_coefficient)
        xp.multiply(self.tau, -self.mesh.elemental_volumes, out=self.pressure_coefficient)

    def ComputeStepProjections(self, velocity_el):
        # Pi_conv = M_L^{-1} (w, u.grad u), from u^n
        self.kernels.ComputeElementalGradient(self.mesh.DN, velocity_el, out=self.gradient_el)
        self.kernels.ComputeElementalConvectiveOperator(velocity_el, self.gradient_el, out=self.operator_el)
        self.kernels.ComputeConvectiveContribution(self.operator_el, out=self.vector_el)
        self.vector_el *= self.mesh.elemental_volumes[:, None, None]

        self.stabilizer_utils.AssembleProjectionRHS(self.vector_el, out=self.convective_projection)
        self.stabilizer_utils.ComputeProjection(self.convective_projection, out=self.convective_projection, out_el=self.convective_projection_el)

    #Stabiliyer using during the RK integration
    def StabilizeConvectiveTerm(self, rhs, velocity_el, convective_operator_el):
        # rhs -= rho^2 tau_1 (u.grad w, u.grad u - Pi_conv)
        self.kernels.ComputeMomentumStabilization(self.mesh.DN, velocity_el, convective_operator_el, self.convective_projection_el, out=self.vector_el)
        self.vector_el *= self.momentum_coefficient[:, None, None]
        self.kernels.AssembleVector(self.mesh.connectivity, self.vector_el, rhs)

    #Stabilizer used during the projection
    def StabilizeProjectionStep(self, matrix_coefficients, rhs, pressure):
        # matrix_coefficients (Laplacian, without |Omega_e|) += tau_1;  rhs -= tau_1 (grad q, Pi_p),  Pi_p = M_L^{-1} (w, grad p^n)
        matrix_coefficients += self.tau

        self.stabilizer_utils.MultiplyProjectionRHS(self.gradient_matrix, pressure, out=self.pressure_projection)
        self.stabilizer_utils.ComputeProjection(self.pressure_projection, out=self.pressure_projection, out_el=self.pressure_projection_el)

        self.kernels.ComputePressureStabilizationProjectionTerm(self.mesh.N, self.mesh.DN, self.pressure_projection_el, out=self.scalar_el)
        self.scalar_el *= self.pressure_coefficient[:, None]
        self.kernels.AssembleVector(self.mesh.connectivity, self.scalar_el, rhs)

    # Attributes (all of them, no exceptions)
    def _DeclareAttributes(self):
        super()._DeclareAttributes()
        self.kernels                    = None    # CFDUtils
        self.density                    = None    # float: rho
        self.viscosity                  = None    # float: mu
        self.gradient_matrix            = None    # device CSR (n dim x n): (w, grad p)
        self.inverse_diffusive_time     = None    # device (n_el,): c_1 mu / h^2 (constant)
        self.momentum_coefficient       = None    # device (n_el,): -rho^2 tau_1 |Omega_e|
        self.pressure_coefficient       = None    # device (n_el,): -tau_1 |Omega_e|
        self.convective_projection      = None    # device (n_nodes, dim): Pi_conv, every step
        self.convective_projection_el   = None    # device (n_el, n_in_el, dim)
        self.pressure_projection        = None    # device (n_nodes, dim): Pi_p, every projection
        self.pressure_projection_el     = None    # device (n_el, n_in_el, dim)
        self.gradient_el                = None    # device (n_el, dim, dim): scratch
        self.operator_el                = None    # device (n_el, n_in_el, dim): scratch
        self.vector_el                  = None    # device (n_el, n_in_el, dim): scratch
        self.scalar_el                  = None    # device (n_el, n_in_el): scratch
