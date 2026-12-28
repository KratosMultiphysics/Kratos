r'''
Boundary conditions of the thermal problem (the allowed ones are in thermal_boundary_condition_definition.py)

    FIXED_TEMPERATURE       T_i = T_D                                   on the state, after every stage
    SURFACE_HEAT_FLUX       RHS_i += \int_\Gamma N_i q / (\rho c_p)     lumped: w_i q_i, q > 0 enters the domain (as Kratos)
    VOLUMETRIC_HEAT_FLUX    RHS_i += \int_\Omega N_i Q / (\rho c_p)     lumped: w_i Q_i
    PERIODIC                BoundaryConditionBase: the MeshManager merges the nodes, nothing to apply
'''
import KratosMultiphysics as KM

from boundary_codition_base import BoundaryConditionBase
from problem_variables import Physics


class FixedTemperatureCondition(BoundaryConditionBase):

    def InitializeTimeStep(self, data):
        # T_D: temperature of its nodes, once (the Kratos value loaded at Initialize, constant)
        if self.values is None:
            self.values = data.GetVariableData(Physics.THERMAL, KM.TEMPERATURE)[self.node_indices]

    def ApplyToState(self, state, stage):
        state[self.node_indices] = self.values

    def _DeclareAttributes(self):
        super()._DeclareAttributes()
        self.values = None    # device (n_cond_nodes,): T_D


class HeatFluxCondition(BoundaryConditionBase):
    # Common to the surface and volumetric heat flux: RHS_i += w_i g_i / (rho c_p)

    def SetHeatCapacity(self, heat_capacity):
        # rho c_p: the thermal equation is divided by it
        self.inverse_heat_capacity = 1.0 / heat_capacity

    def InitializeTimeStep(self, data):
        # Once: the flux is data (constant). A zero flux (adiabatic wall, outflow) adds nothing
        if self.is_zero is None:
            flux            = data.GetVariableData(Physics.THERMAL, self.variable)[self.node_indices]
            self.nodal_flux = self.inverse_heat_capacity * self._GetWeights() * flux
            self.is_zero    = not bool(self.utilities.xp.any(self.nodal_flux != 0.0))

    def ApplyToRHS(self, rhs):
        if not self.is_zero:
            rhs[self.node_indices] += self.nodal_flux

    def _GetWeights(self):
        raise NotImplementedError(f"'{self.condition.name}' must give its integration weights.")

    def _DeclareAttributes(self):
        super()._DeclareAttributes()
        self.inverse_heat_capacity = None    # float: 1 / (rho c_p)
        self.nodal_flux            = None    # device (n_cond_nodes,): w_i g_i / (rho c_p)
        self.is_zero               = None    # bool: zero flux, nothing to add


class SurfaceHeatFluxCondition(HeatFluxCondition):

    def _GetWeights(self):
        # \int_\Gamma N_i over its faces of the boundary (area_f / n_in_face to every face node), ordered as node_indices
        xp           = self.utilities.xp
        connectivity = self.boundary.connectivity[self.face_indices]
        n_in_face    = connectivity.shape[1]
        positions    = xp.searchsorted(self.node_indices, connectivity.ravel())
        weights      = xp.bincount(positions, weights=xp.repeat(self.boundary.areas[self.face_indices] / n_in_face, n_in_face), minlength=self.node_indices.size)
        return weights.astype(self.utilities.float_dtype, copy=False)


class VolumetricHeatFluxCondition(HeatFluxCondition):

    def _GetWeights(self):
        return self.element_weights          # \int_\Omega N_i, ordered as node_indices
