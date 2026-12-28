r'''
Boundary conditions of the fluid problem (the allowed ones are in fluid_boundary_condition_definition.py)

    FIXED_VELOCITY      u_i = u_D on the fixed components           interpolated in the stage; u_D(t^{n+1}) after the projection
    SLIP                u_i -= (u_i . n_i) n_i                       n_i: Kratos NORMAL (apply_slip_process), as the CFD
    OUTLET              u_i -= (u_i . n_i) n_i if u_i . n_i < 0      n_i: face normals assembled to the nodes, as the CFD
    VOLUMETRIC_FORCE    RHS_i += rho w_i b_i                         lumped: w_i = \int_\Omega N_i
    PERIODIC            BoundaryConditionBase: the MeshManager merges the nodes, nothing to apply

Their Kratos data is read from their sub model part: its nodes are sorted by Id, as node_indices.
SLIP and OUTLET nodes without normal are no-slip (u_i = 0). The STATE conditions go SLIP and OUTLET first, FIXED_VELOCITY last.
'''
import numpy as np

import KratosMultiphysics as KM

from boundary_codition_base import BoundaryConditionBase
from problem_variables import Physics


class FixedVelocityCondition(BoundaryConditionBase):

    def SetTimeIntegrator(self, time_integrator):
        # The Dirichlet values are interpolated at the time of every stage
        self.time_integrator = time_integrator

    def InitializeTimeStep(self, data):
        # u_D at t^n (the state) and at t^{n+1} (set by the Kratos processes)
        if self.fixed_components is None:
            self._FindFixedComponents(data.dim)
        self.values_n  = data.GetVariableData(Physics.FLUID, KM.VELOCITY).ravel()[self.fixed_components]
        self.values_n1 = self._CollectDirichletValues()

    def ApplyToState(self, state, stage):
        # stage None: after the projection, u_D(t^{n+1})
        values = self.values_n1 if stage is None else self.time_integrator.InterpolateInStage(stage, self.values_n, self.values_n1)
        state.ravel()[self.fixed_components] = values

    def _FindFixedComponents(self, dim):
        # Once, at the first step: e.g. ApplyNoSlipProcess fixes only at ExecuteInitializeSolutionStep. Fixity constant in time
        components            = [KM.KratosGlobals.GetVariable(f"VELOCITY_{axis}") for axis in "XYZ"[:dim]]
        fixity_adaptor        = KM.TensorAdaptors.FixityTensorAdaptor(self.model_part.Nodes, components)
        fixity_adaptor.CollectData()
        self.dim              = dim
        self.is_fixed         = np.asarray(fixity_adaptor.data).reshape(-1, dim).ravel().astype(bool)
        flat_indices          = (self.utilities.ToHost(self.node_indices)[:, None] * dim + np.arange(dim)).ravel()
        self.fixed_components = self.utilities.ToDevice(flat_indices[self.is_fixed], dtype=self.utilities.index_dtype)
        self.velocity_adaptor = KM.TensorAdaptors.HistoricalVariableTensorAdaptor(self.model_part.Nodes, KM.VELOCITY, 0)

    def _CollectDirichletValues(self):
        self.velocity_adaptor.CollectData()
        return self.utilities.ToDevice(np.asarray(self.velocity_adaptor.data)[:, :self.dim].ravel()[self.is_fixed])

    def _DeclareAttributes(self):
        super()._DeclareAttributes()
        self.time_integrator  = None    # ExplicitRungeKutta: stage times
        self.dim              = None    # int
        self.is_fixed         = None    # host bool (n_cond_nodes * dim,): fixed components, in the order of model_part.Nodes
        self.fixed_components = None    # device: flat indices (node * dim + component) of the fixed components
        self.velocity_adaptor = None    # Kratos tensor adaptor: VELOCITY of its nodes
        self.values_n         = None    # device: u_D at t^n
        self.values_n1        = None    # device: u_D at t^{n+1}


class NormalCondition(BoundaryConditionBase):
    # Common to SLIP and OUTLET: unit normals at their nodes, computed once (fixed mesh)

    def InitializeTimeStep(self, data):
        if self.unit_normals is None:
            normals                = self._CollectNormals(data.dim)
            norms                  = np.linalg.norm(normals, axis=1)
            unit_normals           = normals / np.maximum(norms, 1.0e-15)[:, None]    # zero normals stay zero
            self.unit_normals      = self.utilities.ToDevice(unit_normals)
            self.zero_normal_nodes = self.node_indices[self.utilities.xp.linalg.norm(self.unit_normals, axis=1) < 0.5]

    def _CollectNormals(self, dim):
        raise NotImplementedError(f"'{self.condition.name}' must give its normals.")

    def _DeclareAttributes(self):
        super()._DeclareAttributes()
        self.unit_normals      = None    # device (n_cond_nodes, dim): zero where no normal is defined
        self.zero_normal_nodes = None    # device: nodes without normal (no-slip)


class SlipCondition(NormalCondition):

    def ApplyToState(self, state, stage):
        # Remove the normal component
        v_dot_n                         = self.utilities.xp.sum(state[self.node_indices] * self.unit_normals, axis=1)
        state[self.node_indices]       -= v_dot_n[:, None] * self.unit_normals
        state[self.zero_normal_nodes, :] = 0.0

    def _CollectNormals(self, dim):
        # Nodal NORMAL computed by apply_slip_process
        if not self.model_part.HasNodalSolutionStepVariable(KM.NORMAL):
            raise Exception(f"'{self.model_part_name}' takes its normals from NORMAL, but NORMAL is not a nodal variable.")
        normal_adaptor = KM.TensorAdaptors.HistoricalVariableTensorAdaptor(self.model_part.Nodes, KM.NORMAL, 0)
        normal_adaptor.CollectData()
        return np.asarray(normal_adaptor.data, dtype=np.float64)[:, :dim]


class OutletCondition(NormalCondition):

    def ApplyToState(self, state, stage):
        # Remove the inflow normal component
        v_outlet                        = state[self.node_indices]
        v_dot_n                         = self.utilities.xp.sum(v_outlet * self.unit_normals, axis=1)
        backflow                        = v_dot_n < 0.0
        v_outlet[backflow]             -= v_dot_n[backflow, None] * self.unit_normals[backflow]
        state[self.node_indices]        = v_outlet
        state[self.zero_normal_nodes, :] = 0.0

    def _CollectNormals(self, dim):
        # Face normals (one Gauss point: constant in linear faces) assembled to the face nodes
        geometries      = self.model_part.Geometries
        normal_adaptor  = KM.TensorAdaptors.GeometriesTensorAdaptor(geometries, KM.TensorAdaptors.GeometriesTensorAdaptor.DatumType.Normals,
                                                                    KM.GeometryData.IntegrationMethod.GI_GAUSS_1)
        ids_adaptor     = KM.TensorAdaptors.ConnectivityIdsTensorAdaptor(geometries)
        normal_adaptor.CollectData()
        ids_adaptor.CollectData()
        face_ids        = np.asarray(ids_adaptor.data, dtype=np.int64)
        if face_ids.shape[1] != dim:
            raise Exception(f"'{self.model_part_name}' must only contain faces ({dim} nodes per geometry), found {face_ids.shape[1]}.")
        face_normals    = np.asarray(normal_adaptor.data, dtype=np.float64).reshape(len(geometries), 3)[:, :dim]
        node_ids        = np.array([node.Id for node in self.model_part.Nodes], dtype=np.int64)    # sorted by Id
        normals         = np.zeros((node_ids.size, dim))
        np.add.at(normals, np.searchsorted(node_ids, face_ids).ravel(), np.repeat(face_normals, dim, axis=0))
        return normals


class VolumetricForceCondition(BoundaryConditionBase):

    def SetDensity(self, density):
        # The momentum RHS is not divided by rho (M^{-1} = 1/(rho M_L))
        self.density = density

    def InitializeTimeStep(self, data):
        # Once: the body force is data (constant). A zero force adds nothing
        if self.is_zero is None:
            body_force       = data.GetVariableData(Physics.FLUID, KM.BODY_FORCE)[self.node_indices]
            self.nodal_force = self.density * self.element_weights[:, None] * body_force
            self.is_zero     = not bool(self.utilities.xp.any(self.nodal_force != 0.0))

    def ApplyToRHS(self, rhs):
        if not self.is_zero:
            rhs[self.node_indices] += self.nodal_force

    def _DeclareAttributes(self):
        super()._DeclareAttributes()
        self.density     = None    # float: rho
        self.nodal_force = None    # device (n_cond_nodes, dim): rho w_i b_i
        self.is_zero     = None    # bool: zero force, nothing to add
