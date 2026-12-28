r'''
ThermalSolver: advection-diffusion of the temperature

    \partial_t T + a . \nabla T - \alpha \nabla^2 T = 0        \alpha = \lambda / (\rho c_p)

It only defines what is particular to the thermal problem (the rest is in PhysicsSolver):
    time scale      tau_e^{-1} = c_1 \alpha / h_e^2 + c_2 |a_e| / h_e        (diffusion: Fourier, advection: CFL)
    advection       RHS -= C T,         C_ij = \int N_i (a . \nabla N_j)
    diffusion       RHS -= K T,         K_ij = \int \alpha \nabla N_i . \nabla N_j
    stabilization   RHS -= K_stab T     (ThermalStabilizer)

The velocity and the diffusivity are constant in time: the matrices and the time scale are computed once.
The fixed temperature and the heat fluxes (FACE_HEAT_FLUX, HEAT_FLUX) are boundary conditions (thermal_boundary_condition.py).

JSON ("solver_settings" / "physics" / "THERMAL"), besides the model part and the materials:
    "stabilization_settings" : { "type" : "VMS", "tau_factor" : 1.0, "c_1" : 4.0, "c_2" : 2.0 }
'''
import numpy as np

import KratosMultiphysics as KM

# Note: import path to be fixed once the location of the package is decided
from application.thermaldynamics.thermal_boundary_condition import HeatFluxCondition
import application.thermaldynamics.thermal_boundary_condition_definition as thermal_boundary_condition_definition
from application.thermaldynamics.thermal_stabilizer import ThermalStabilizer
from physics_solver.physics_solver import PhysicsSolver
from utilities_operations.sparse_operators import SparseOperators


class ThermalSolver(PhysicsSolver):
    BOUNDARY_CONDITION_DEFINITION = thermal_boundary_condition_definition    # its allowed boundary conditions

    def InitializeOperators(self):
        settings                    = self._ReadStabilizationSettings()
        self.alpha                  = self._ReadThermalDiffusivity()

        # The matrices are assembled on the host
        mesh                        = self._CopyMeshToHost()
        velocity                    = self.utilities.ToHost(self.data.GetVariableData(self.physics, KM.VELOCITY))
        velocity_el                 = velocity[mesh.connectivity].mean(axis=1).astype(np.float64)    # (n_el, dim), one Gauss point

        self.operators              = SparseOperators(mesh.connectivity, mesh.n_nodes, self.utilities)
        advection_matrix            = self._AssembleAdvectionMatrix(mesh, velocity_el)
        self.advection_matrix       = self.operators.MoveMatrixToDevice(advection_matrix)
        self.diffusion_matrix       = self.operators.MoveMatrixToDevice(self._AssembleDiffusionMatrix(mesh))
        self.stabilizer             = ThermalStabilizer(settings, self.mesh, self.utilities, mesh, velocity_el, self.alpha, advection_matrix, self.operators)

        # Time scale of every element: it gives the time step (with the constants of the stabilization)
        tau_el                      = self._ComputeElementalCharacteristicTime(mesh.h, velocity_el, self.stabilizer.c_1, self.stabilizer.c_2)
        self.characteristic_time    = float(tau_el.min())

        # The heat fluxes are divided by rho c_p, as the equation
        for condition in self.boundary_conditions:
            if isinstance(condition, HeatFluxCondition):
                condition.SetHeatCapacity(self._ReadHeatCapacity())

    def ComputeCharacteristicTime(self):
        return self.characteristic_time    # constant

    #------------------------ Terms of the RHS (without M^{-1}) ------------------------#
    def ComputeAdvectiveTerm(self, stage):
        self.operators.SubtractMatrixVectorProduct(self.advection_matrix, self.GetStageState(KM.TEMPERATURE, stage), self.GetRHS(KM.TEMPERATURE))

    def ComputeDiffusiveTerm(self, stage):
        self.operators.SubtractMatrixVectorProduct(self.diffusion_matrix, self.GetStageState(KM.TEMPERATURE, stage), self.GetRHS(KM.TEMPERATURE))

    def ComputeStabilizationTerm(self, stage):
        self.stabilizer.StabilizeConvectiveTerm(self.GetRHS(KM.TEMPERATURE), self.GetStageState(KM.TEMPERATURE, stage))

    #------------------------ Initialization ------------------------#
    def _ComputeElementalCharacteristicTime(self, h, velocity_el, c_1, c_2):
        # tau_e^{-1} = tau_diffusion^{-1} + tau_advection^{-1}
        if c_1 <= 0.0 or c_2 <= 0.0:
            raise ValueError(f"Provided constants are c_1 = {c_1} and c_2 = {c_2}. Both must be positive.")
        return 1.0 / (c_1 * self.alpha / h**2 + c_2 * np.linalg.norm(velocity_el, axis=1) / h)

    def _AssembleAdvectionMatrix(self, mesh, velocity_el):
        return self.operators.AssembleMatrix(np.einsum("e,i,ed,ejd->eij", mesh.elemental_volumes, mesh.N, velocity_el, mesh.DN))

    def _AssembleDiffusionMatrix(self, mesh):
        return self.operators.AssembleMatrix(self.alpha * np.einsum("e,eid,ejd->eij", mesh.elemental_volumes, mesh.DN, mesh.DN))

    def _ReadThermalDiffusivity(self):
        # alpha = lambda / (rho c_p), from the property 1 of the materials .json
        properties = self.root_model_part.GetProperties(1)
        for variable in (KM.DENSITY, KM.SPECIFIC_HEAT, KM.CONDUCTIVITY):
            if not properties.Has(variable):
                raise ValueError(f"{variable.Name()} is not found in the property 1 of the thermal materials.")
        return properties.GetValue(KM.CONDUCTIVITY) / (properties.GetValue(KM.DENSITY) * properties.GetValue(KM.SPECIFIC_HEAT))

    def _ReadHeatCapacity(self):
        # rho c_p, from the property 1 of the materials .json (checked in _ReadThermalDiffusivity)
        properties = self.root_model_part.GetProperties(1)
        return properties.GetValue(KM.DENSITY) * properties.GetValue(KM.SPECIFIC_HEAT)

    def _ReadStabilizationSettings(self):
        # The stabilizer validates them (defaults in stabilizer_definition)
        return self.settings["stabilization_settings"] if self.settings.Has("stabilization_settings") else KM.Parameters("{}")

    # Attributes (all of them, no exceptions)
    def _DeclareAttributes(self):
        super()._DeclareAttributes()
        self.alpha                  = None    # float: thermal diffusivity
        self.characteristic_time    = None    # float: min_e tau_e
        self.operators              = None    # SparseOperators: assembly and products
        self.advection_matrix       = None    # device CSR: C
        self.diffusion_matrix       = None    # device CSR: K
        self.stabilizer             = None    # ThermalStabilizer
