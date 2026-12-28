import numpy as np
import scipy.sparse

import KratosMultiphysics as KM

from application.hydrodynamics.cfd_utils import CFDUtils
from application.hydrodynamics.fluid_boundary_condition import FixedVelocityCondition, VolumetricForceCondition
import application.hydrodynamics.fluid_boundary_condition_definition as fluid_boundary_condition_definition
from application.hydrodynamics.fluid_stabilizer import FluidStabilizer
from physics_solver.physics_solver import PhysicsSolver
from problem_variables import Buffer
from utilities_operations.sparse_operators import SparseOperators

# for fluid case we solve \partial_t u = RHS(u)
# u* = u^n + \delta_t RHS(u) ; her eRHs include the stabilizer term(for RK at every substep)
# later we apply here the projeciton since u* is not fully

# -\delta_t \nabla \delta_p + Stabilizer term = nabla u*
# Here is found the p^{n+1}
# divergence free then we apply the correction suhc as
# u^{n+1} = u* + \Delta_t \Delta p
#

class FluidSolver(PhysicsSolver):
    BOUNDARY_CONDITION_DEFINITION = fluid_boundary_condition_definition    # its allowed boundary conditions

    def InitializeOperators(self):
        settings                    = self._ReadStabilizationSettings()
        self.viscosity              = self._ReadViscosity()
        self.density                = self._ReadDensity()
        self._ReadLinearSolverSettings()
        # The matrices are assembled on the host
        mesh                        = self._CopyMeshToHost()

        self.operators              = SparseOperators(mesh.connectivity, mesh.n_nodes, self.utilities)
        self.kernels                = CFDUtils(self.utilities, *mesh.DN.shape)

        #Here we allocate constat matrices(then we can simply do a matrix multiplication with
        # the current nodes values)
        self.inverse_mass           = self.mesh.inverse_lumped_mass / self.density    # RHS: 1/(rho M_L)
        self.diffusive_time         = float(np.min(self.density * mesh.h**2 / self.viscosity))
        self._AssembleConstantMatrices(mesh)
        self._AllocateWorkArrays()

        # Fixed pressure nodes: found at the first step (_FindFixedPressureNodes)
        # The boundary conditions need the time integrator (Dirichlet values in the stages) and rho (body force)
        for condition in self.boundary_conditions:
            if isinstance(condition, FixedVelocityCondition):
                condition.SetTimeIntegrator(self.time_integrator)
            elif isinstance(condition, VolumetricForceCondition):
                condition.SetDensity(self.density)

        #This is the unique class that stabilizes the numerical solution.
        #This methods acts two fold: During the RK integration and the projection
        self.stabilizer             = FluidStabilizer(settings, self.mesh, self.utilities, self.kernels, self.density, self.viscosity, self.gradient_matrix)   # owns tau_1(n_el)

    #Here we have to compute using the stabilitz method
    def ComputeCharacteristicTime(self):
        # min(1/max_e rho_conv, min_e rho h^2/mu): the TimeKeeper multiplies it by the CFL
        self._ComputeConvectiveSpectralRadius(self.data.GetVariableData(self.physics, KM.VELOCITY))
        max_spectral_radius = self.utilities.ToHostScalars(self.utilities.xp.max(self.convective_spectral_radius))[0]
        return min(1.0 / (max_spectral_radius + np.finfo(self.utilities.float_dtype).eps), self.diffusive_time)

    def InitializeTimeStep(self):
        # Frozen during the stages: tau_1, Pi_conv(u^n) and (div w, p^n)
        velocity = self.data.GetVariableData(self.physics, KM.VELOCITY)
        pressure = self.data.GetVariableData(self.physics, KM.PRESSURE)
        
        if self.fixed_pressure_nodes is None:
            self._FindFixedPressureNodes()
        
        #Computer the tau(scaling factor)    
        self.stabilizer.ComputeTau(self.time_keeper.dt, self.convective_spectral_radius)
        self.utilities.xp.take(velocity, self.mesh.connectivity, axis=0, out=self.velocity_el)
        #Compute Pi, advective term in the V_h space(smears only the orthogonal part)
        self.stabilizer.ComputeStepProjections(self.velocity_el)

        self.pressure_term.fill(0.0)
        self.operators.AccumulateMatrixVectorProduct(self.pressure_gradient_matrix, pressure, self.pressure_term.ravel(), 1.0)


    #using getStageState we have to
    # Here a full Garlekin approach then shape and test function the same
    # (w, u^n . \nabla u^n) with
    #convective evalaued at nodes then u \nabla u = u_j N_j \cdot u_j \nabla N_j
    # then projected in the space V_h (N_j) then the total opration is
    # u_j N_i N_j \cdot u_j \nabla N_j the first term is the Mass mass matrix
    #need to be rewritten every time step all
    def ComputeAdvectiveTerm(self, stage):
        # rhs -= rho (w, u.grad u); u.grad u is kept for the stabilization of the same stage
        self.utilities.xp.take(self.GetStageState(KM.VELOCITY, stage), self.mesh.connectivity, axis=0, out=self.velocity_el)
        self.kernels.ComputeElementalGradient(self.mesh.DN, self.velocity_el, out=self.velocity_gradient_el)
        self.kernels.ComputeElementalConvectiveOperator(self.velocity_el, self.velocity_gradient_el, out=self.convective_operator_el)
        self.kernels.ComputeConvectiveContribution(self.convective_operator_el, out=self.advective_el)
        self.advective_el *= self.advective_coefficient[:, None, None]
        self.kernels.AssembleVector(self.mesh.connectivity, self.advective_el, self.GetRHS(KM.VELOCITY))

    #     L · u = (DN^T · DN) · u
    #        = DN^T · (DN · u)
    def ComputeDiffusiveTerm(self, stage):
        # rhs -= mu (grad w, grad u)
        self.operators.SubtractMatrixVectorProduct(self.viscous_matrix, self.GetStageState(KM.VELOCITY, stage).ravel(), self.GetRHS(KM.VELOCITY).ravel())


    # (rho . a . \nabla v, tau_1 . rho .(Pi_conv - a . \nabla u))
    def ComputeMomemtStabilizer(self, stage):
        self.stabilizer.StabilizeConvectiveTerm(self.GetRHS(KM.VELOCITY), self.velocity_el, self.convective_operator_el)

    def ComputeStabilizationTerm(self, stage):
        self.ComputeMomemtStabilizer(stage)

    #DN N p_node
    def ComputePressureTerm(self, stage):
        rhs  = self.GetRHS(KM.VELOCITY)
        rhs += self.pressure_term

    def ComputeProjectionStep(self):
        # (p_factor dt/rho + tau_1) L p^{n+1} = -(q, div u*) + p_factor dt/rho L p^n - tau_1 (grad q, Pi_p)
        xp                      = self.utilities.xp
        galerkin_coefficient    = self.time_integrator.pressure_factor * self.time_keeper.dt / self.density
        velocity                = self.data.GetVariableData(self.physics, KM.VELOCITY, Buffer.NEW)
        pressure                = self.data.GetVariableData(self.physics, KM.PRESSURE)

        self.poisson_coefficients.fill(galerkin_coefficient)
        self.pressure_rhs.fill(0.0)
        self.operators.SubtractMatrixVectorProduct(self.divergence_matrix, velocity.ravel(), self.pressure_rhs)
        self.operators.AccumulateMatrixVectorProduct(self.laplacian_matrix, pressure, self.pressure_rhs, galerkin_coefficient)
        self.stabilizer.StabilizeProjectionStep(self.poisson_coefficients, self.pressure_rhs, pressure)

        self.poisson_coefficients *= self.mesh.elemental_volumes
        xp.multiply(self.laplacian_el, self.poisson_coefficients[:, None, None], out=self.pressure_matrix_el)
        self.operators.AssembleMatrixValues(self.pressure_matrix_el, self.pressure_matrix, self.pressure_assembly_positions)

        diagonal = self.pressure_matrix.diagonal()[self.fixed_pressure_nodes]
        self.kernels.ApplyHomogeneousDirichlet(self.fixed_pressure_nodes, *self.pressure_dirichlet_indices, self.pressure_matrix, self.pressure_rhs, diagonal)

        self.data.GetVariableData(self.physics, KM.PRESSURE, Buffer.NEW)[...] = self._SolvePressure(pressure)

    def UpdateNodalStates(self):
        # u^{n+1} = u* + p_factor dt/rho M_L^{-1} (div w, p^{n+1} - p^n), then p^n <- p^{n+1}. The STATE conditions follow (VectorizedSimulation)
        xp          = self.utilities.xp
        coefficient = self.time_integrator.pressure_factor * self.time_keeper.dt / self.density
        velocity    = self.data.GetVariableData(self.physics, KM.VELOCITY, Buffer.NEW)
        xp.subtract(self.data.GetVariableData(self.physics, KM.PRESSURE, Buffer.NEW), self.data.GetVariableData(self.physics, KM.PRESSURE), out=self.pressure_increment)

        self.velocity_correction.fill(0.0)
        self.operators.AccumulateMatrixVectorProduct(self.pressure_gradient_matrix, self.pressure_increment, self.velocity_correction.ravel(), 1.0)
        xp.multiply(coefficient, self.mesh.inverse_lumped_mass, out=self.correction_scale)
        self.velocity_correction *= self.correction_scale[:, None]
        velocity += self.velocity_correction
        self.data.SwapBuffers(self.physics, KM.PRESSURE, Buffer.BASE, Buffer.NEW)

    #------------------------ Fixed pressure (outside the boundary conditions: projection) ------------------------#
    def _FindFixedPressureNodes(self):
        # Once, at the first step (the Kratos processes may fix at ExecuteInitializeSolutionStep). Fixity constant in time
        self.fixed_pressure_nodes       = self._FindFixedNodes(KM.PRESSURE)
        self.pressure_dirichlet_indices = self.kernels.ComputeDirichletMatrixIndices(self.fixed_pressure_nodes, self.pressure_matrix)

    #------------------------ Time step ------------------------#
    def _ComputeConvectiveSpectralRadius(self, velocity):
        # rho_conv,e = max_i |u_e . grad N_i|, with u_e the mean velocity of the element
        xp = self.utilities.xp
        xp.take(velocity, self.mesh.connectivity, axis=0, out=self.velocity_el)
        self.kernels.ComputeElementalMean(self.velocity_el, out=self.velocity_mean_el)
        xp.matmul(self.mesh.DN, self.velocity_mean_el[:, :, None], out=self.advective_projection_el[:, :, None])
        xp.abs(self.advective_projection_el, out=self.advective_projection_el)
        xp.max(self.advective_projection_el, axis=1, out=self.convective_spectral_radius)

    #------------------------ Pressure ------------------------#
    def _SolvePressure(self, pressure):
        # CG with AMG on the GPU (built once, values updated every step), without preconditioner on the CPU
        preconditioner = None
        if self.kernels.use_gpu:
            if self.preconditioner is None:
                self.preconditioner = self.kernels.ConstructPreconditioner(self.pressure_matrix)
            self.preconditioner.update_matrix_values(self.pressure_matrix)
            preconditioner = self.preconditioner.aspreconditioner()

        solution, info = self.kernels.SolveRobustConjugateGradient(self.pressure_matrix, self.pressure_rhs, x0=pressure, rtol=self.pressure_tolerance,
                                                                   atol=self.pressure_absolute_tolerance, maxiter=self.pressure_max_iteration, M=preconditioner)
        if not info["converged"]:
            raise RuntimeError(f"The pressure CG did not converge at time {self.time_keeper.time}: {info['iterations']} iterations, "
                               f"residual {info['residual_norm']:.3e} (tolerance {info.get('tolerance', 0.0):.3e}), {info['reason']}.")
        return solution

    #------------------------ Initialization ------------------------#
    def _AssembleConstantMatrices(self, mesh):
        # Host assembly (float64), then device in the float size of the JSON. Vector rows/columns: node * dim + component
        dim, N, DN, volumes = mesh.DN.shape[2], mesh.N, mesh.DN, mesh.elemental_volumes
        move                = self.operators.MoveMatrixToDevice
        assemble            = self.operators.AssembleMatrix
        column              = lambda k: scipy.sparse.csr_matrix(([1.0], ([k], [0])), shape=(dim, 1))

        laplacian           = assemble(np.einsum("e,eim,ejm->eij", volumes, DN, DN))
        divergence_blocks   = [assemble(np.einsum("e,i,ej->eij", volumes, N, DN[:, :, k])) for k in range(dim)]
        pressure_blocks     = [assemble(np.einsum("e,ei,j->eij", volumes, DN[:, :, k], N)) for k in range(dim)]

        self.laplacian_matrix           = move(laplacian)                                                                       # (grad q, grad p)
        self.viscous_matrix             = move(scipy.sparse.kron(self.viscosity * laplacian, scipy.sparse.identity(dim)))      # mu (grad w, grad u)
        self.pressure_gradient_matrix   = move(sum(scipy.sparse.kron(pressure_blocks[k], column(k)) for k in range(dim)))      # (div w, p)
        self.gradient_matrix            = move(sum(scipy.sparse.kron(divergence_blocks[k], column(k)) for k in range(dim)))    # (w, grad p)
        self.divergence_matrix          = move(sum(scipy.sparse.kron(divergence_blocks[k], column(k).T) for k in range(dim)))  # (q, div u)

        self.laplacian_el               = self.utilities.ToDevice(np.einsum("eim,ejm->eij", DN, DN))                           # without the volume
        self.pressure_matrix            = move(assemble(np.ones((DN.shape[0], DN.shape[1], DN.shape[1]))))                     # pattern, values every step
        self.pressure_assembly_positions = self.operators.ComputeAssemblyPositions(self.pressure_matrix)
        self.advective_coefficient      = self.utilities.ToDevice(-self.density * volumes)

    def _AllocateWorkArrays(self):
        n_el, n_in_el, dim              = self.mesh.DN.shape
        n_nodes                         = self.mesh.n_nodes
        allocate                        = self.utilities.AllocateFloatArray
        self.velocity_el                = allocate((n_el, n_in_el, dim))
        self.velocity_gradient_el       = allocate((n_el, dim, dim))
        self.convective_operator_el     = allocate((n_el, n_in_el, dim))
        self.advective_el               = allocate((n_el, n_in_el, dim))
        self.velocity_mean_el           = allocate((n_el, dim))
        self.advective_projection_el    = allocate((n_el, n_in_el))
        self.convective_spectral_radius = allocate(n_el)
        self.pressure_term              = allocate((n_nodes, dim))
        self.pressure_rhs               = allocate(n_nodes)
        self.pressure_matrix_el         = allocate((n_el, n_in_el, n_in_el))
        self.poisson_coefficients       = allocate(n_el)
        self.pressure_increment         = allocate(n_nodes)
        self.velocity_correction        = allocate((n_nodes, dim))
        self.correction_scale           = allocate(n_nodes)

    def _ReadStabilizationSettings(self):
        # The stabilizer validates them (defaults in stabilizer_definition)
        return self.settings["stabilization_settings"] if self.settings.Has("stabilization_settings") else KM.Parameters("{}")

    def _ReadLinearSolverSettings(self):
        settings = self.settings["linear_solver_settings"] if self.settings.Has("linear_solver_settings") else KM.Parameters("{}")
        settings.ValidateAndAssignDefaults(KM.Parameters("""{
            "max_iteration"      : 200,
            "tolerance"          : 1e-6,
            "absolute_tolerance" : 0.0
        }"""))
        self.pressure_max_iteration     = settings["max_iteration"].GetInt()
        self.pressure_tolerance         = settings["tolerance"].GetDouble()
        self.pressure_absolute_tolerance = settings["absolute_tolerance"].GetDouble()

    def _ReadViscosity(self):
        return self._ReadMaterialProperty(KM.DYNAMIC_VISCOSITY)

    def _ReadDensity(self):
        return self._ReadMaterialProperty(KM.DENSITY)

    def _ReadMaterialProperty(self, variable):
        properties = self.root_model_part.GetProperties(1)
        if not properties.Has(variable):
            raise ValueError(f"{variable.Name()} is not found in the property 1 of the fluid materials.")
        return properties.GetValue(variable)

    # Attributes (all of them, no exceptions)
    def _DeclareAttributes(self):
        super()._DeclareAttributes()
        self.viscosity                  = None    # float: dynamic viscosity mu
        self.density                    = None    # float: rho
        self.pressure_max_iteration     = None    # int: CG iterations
        self.pressure_tolerance         = None    # float: CG relative tolerance
        self.pressure_absolute_tolerance = None   # float: CG absolute tolerance
        self.operators                  = None    # SparseOperators
        self.kernels                    = None    # CFDUtils: elemental kernels
        self.diffusive_time             = None    # float: min_e rho h^2 / mu
        self.laplacian_matrix           = None    # device CSR (n x n): (grad q, grad p)
        self.viscous_matrix             = None    # device CSR (n dim x n dim): mu (grad w, grad u)
        self.pressure_gradient_matrix   = None    # device CSR (n dim x n): (div w, p)
        self.gradient_matrix            = None    # device CSR (n dim x n): (w, grad p)
        self.divergence_matrix          = None    # device CSR (n x n dim): (q, div u)
        self.laplacian_el               = None    # device (n_el, n_in_el, n_in_el): DN DN^T
        self.pressure_matrix            = None    # device CSR (n x n): Poisson matrix, values every step
        self.pressure_assembly_positions = None   # device: position of every elemental entry in pressure_matrix.data
        self.advective_coefficient      = None    # device (n_el,): -rho |Omega_e|
        self.fixed_pressure_nodes       = None    # device: nodes with a fixed pressure (homogeneous)
        self.pressure_dirichlet_indices = None    # tuple of device arrays: positions in pressure_matrix.data
        self.stabilizer                 = None    # FluidStabilizer
        self.preconditioner             = None    # GraphBasedSA_AMG (GPU), built at the first projection
        self.velocity_el                = None    # device (n_el, n_in_el, dim): gathered velocity
        self.velocity_gradient_el       = None    # device (n_el, dim, dim)
        self.convective_operator_el     = None    # device (n_el, n_in_el, dim): u_j . grad u_e of the stage
        self.advective_el               = None    # device (n_el, n_in_el, dim): scratch
        self.velocity_mean_el           = None    # device (n_el, dim)
        self.advective_projection_el    = None    # device (n_el, n_in_el): u_e . grad N_i
        self.convective_spectral_radius = None    # device (n_el,): rho_conv, every step
        self.pressure_term              = None    # device (n, dim): (div w, p^n), every step
        self.pressure_rhs               = None    # device (n,)
        self.pressure_matrix_el         = None    # device (n_el, n_in_el, n_in_el): scratch
        self.poisson_coefficients       = None    # device (n_el,)
        self.pressure_increment         = None    # device (n,)
        self.velocity_correction        = None    # device (n, dim)
        self.correction_scale           = None    # device (n,)
