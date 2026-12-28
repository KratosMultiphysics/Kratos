r'''
PhysicsSolver: the base of the solver of ONE physics, \partial_t \phi = M^{-1} RHS(\phi)

It computes the RHS of its physics and owns its matrices and its boundary conditions (BOUNDARY_CONDITION_DEFINITION: the allowed ones).
VectorizedSimulation (the owner) allocates everything else (mesh, data, time integrator, ...) and calls the solver of every physics.
Here there are only references to them.

Each physics derives from it (folder application) and overrides the terms of its model. By default they do nothing.
'''
import dataclasses

import numpy as np

import KratosMultiphysics as KM

# Note: import path to be fixed once the location of the package is decided
from boundary_condition_definition import CONDITION_PROCESS_LISTS, ConditionType
from problem_variables import Buffer


class PhysicsSolver():
    BOUNDARY_CONDITION_DEFINITION = None    # module <physics>_boundary_condition_definition: given by every physics

    def __init__(self, physics, simulation):
        #This emulates the design of c++(a priori we know which attributes the class has)
        self._DeclareAttributes()

        self.physics            = physics
        self.settings           = simulation.project_parameters["solver_settings"]["physics"][physics.name]
        self.utilities          = simulation.utilities
        self.root_model_part    = simulation.root_model_parts[physics]
        self.nodal_rows         = simulation.nodal_rows[physics]
        self.mesh               = simulation.mesh_manager.GetMesh(physics)
        self.data               = simulation.data
        self.time_integrator    = simulation.time_integrator
        self.time_keeper        = simulation.time_keeper
        self.inverse_mass       = self.mesh.inverse_lumped_mass    # the physics may scale it (e.g. fluid: M_L^{-1}/rho)
        self.boundary_conditions = self._CreateBoundaryConditions(simulation)
        self.state_variable     = self._FindStateVariable()

        self.InitializeOperators()

    #------------------------ The physics overrides them ------------------------#
    def InitializeOperators(self):
        # Its own matrices, built once (fixed mesh): e.g. thermal K, C, K_stab; CFD pressure matrix L
        pass

    def ComputeCharacteristicTime(self):
        # min_e tau_e. It may be constant (thermal: alpha and a constant) or computed every step (CFD: the velocity changes)
        raise NotImplementedError(f"The solver of '{self.physics.name}' must compute its characteristic time.")

    def InitializeTimeStep(self):
        # Once per time step, before the first stage (dt is already known)
        pass

    # Terms of the RHS: each one accumulates into GetRHS(variable), without M^{-1}. phi^s is GetStageState(variable, stage)
    def ComputeAdvectiveTerm(self, stage):
        pass

    def ComputeDiffusiveTerm(self, stage):
        pass

    def ComputePressureTerm(self, stage):
        pass

    def ComputeSourceTerm(self, stage):
        pass

    def ComputeStabilizationTerm(self, stage):
        pass

    def ComputeProjectionStep(self):
        # Once per time step, after the last stage and on the NEW buffer (e.g. the pressure of the CFD)
        pass

    def UpdateNodalStates(self):
        #After projection, the new states are used to update
        #some nodal values. Here is done so.
        pass

    #------------------------ Common to every physics ------------------------#
    def ComputeRHS(self, stage):
        # The RHS buffer starts at zero (the time integrator sets it to zero after every stage)
        self.ComputeAdvectiveTerm(stage)
        self.ComputeDiffusiveTerm(stage)
        self.ComputePressureTerm(stage)
        self.ComputeSourceTerm(stage)
        self.ComputeStabilizationTerm(stage)
        self.ApplyBoundaryConditionsToRHS()

        self._ApplyInverseMass()

    #------------------------ Boundary conditions (its own, from the Kratos processes) ------------------------#
    def InitializeBoundaryConditions(self):
        # Once per time step, before InitializeTimeStep: the values of every condition at this step
        for condition in self.boundary_conditions:
            condition.InitializeTimeStep(self.data)

    def ApplyBoundaryConditionsToRHS(self):
        # SURFACE_RHS and VOLUME_RHS, before M^{-1}
        rhs = self.GetRHS(self.state_variable)
        for condition in self.boundary_conditions:
            if condition.condition_type in (ConditionType.SURFACE_RHS, ConditionType.VOLUME_RHS):
                condition.ApplyToRHS(rhs)

    def ApplyStateConditions(self, stage):
        # STATE, on the NEW buffer: after every stage (phi^{s+1}) and after the projection (stage None, phi^{n+1}). In STATE_ORDER
        state = self.data.GetVariableData(self.physics, self.state_variable, Buffer.NEW)
        for condition in self.boundary_conditions:
            if condition.condition_type == ConditionType.STATE:
                condition.ApplyToState(state, stage)

    def _CreateBoundaryConditions(self, simulation):
        # One condition per Kratos process of this physics (CONDITION_PROCESS_LISTS); the STATE ones sorted by STATE_ORDER
        definition = self.BOUNDARY_CONDITION_DEFINITION
        if definition is None:
            raise NotImplementedError(f"The solver of '{self.physics.name}' must give its BOUNDARY_CONDITION_DEFINITION.")
        processes  = simulation.project_parameters["processes"]
        conditions = []
        for list_name in CONDITION_PROCESS_LISTS:
            if not processes.Has(list_name):
                continue
            process_list = processes[list_name]
            for i in range(process_list.size()):
                model_part_name = process_list[i]["Parameters"]["model_part_name"].GetString()
                if model_part_name.split(".")[0] != self.root_model_part.Name:
                    continue    # a process of another physics
                condition       = self._FindCondition(definition, process_list[i], model_part_name)
                if condition is None:
                    continue    # handled by the solver (e.g. the fixed pressure of the fluid)
                condition_type  = definition.CONDITION_TYPE[condition]
                if condition_type == ConditionType.TOPOLOGY:
                    raise NotImplementedError(f"'{condition.name}' on '{model_part_name}': the merge of the periodic nodes is not implemented yet.")
                boundary_condition = definition.CONDITION_CLASS[condition](condition, condition_type, definition.CONDITION_VARIABLE[condition], model_part_name, self.utilities)
                boundary_condition.SetModelPart(simulation.model.GetModelPart(model_part_name))
                simulation.mesh_manager.SetConditionSupport(self.physics, boundary_condition)
                conditions.append(boundary_condition)

        simulation.mesh_manager.CheckBoundaryCoverage(self.physics, conditions, simulation.model.GetModelPart(simulation.physics_model_part_names[self.physics]))
        order = definition.STATE_ORDER
        conditions.sort(key=lambda c: order.index(c.condition) if c.condition in order else len(order))    # stable: the JSON order otherwise
        return conditions

    def _FindCondition(self, definition, process, model_part_name):
        # (python_module, variable_name), then (python_module, None): any variable_name
        module   = process["python_module"].GetString()
        variable = process["Parameters"]["variable_name"].GetString() if process["Parameters"].Has("variable_name") else None
        for key in ((module, variable), (module, None)):
            if key in definition.PROCESS_CONDITION:
                return definition.PROCESS_CONDITION[key]
        allowed = sorted(f"{m} ({v})" if v else m for m, v in definition.PROCESS_CONDITION)
        raise Exception(f"Process '{module}' ({variable}) on '{model_part_name}' is not an allowed boundary condition of {self.physics.name}. Allowed: {allowed}.")

    def GetStageState(self, variable, stage):
        return self.time_integrator.GetStageState(self.physics, variable, stage)

    def GetRHS(self, variable):
        return self.data.GetVariableData(self.physics, variable, Buffer.RHS)

    def _ApplyInverseMass(self):
        # RHS <- M_L^{-1} RHS, for every explicit variable
        inverse_mass = self.inverse_mass
        for variable in self.time_integrator.explicit_variables[self.physics]:
            rhs  = self.GetRHS(variable)
            rhs *= inverse_mass if rhs.ndim == 1 else inverse_mass[:, None]

    def _FindFixedNodes(self, variable):
        # Local indices of the nodes where this scalar variable (or component) is fixed
        fixity_adaptor = KM.TensorAdaptors.FixityTensorAdaptor(self.root_model_part.Nodes, [variable])
        fixity_adaptor.CollectData()
        is_fixed       = np.asarray(fixity_adaptor.data).ravel()[self.nodal_rows]
        return self.utilities.ToDevice(np.flatnonzero(is_fixed), dtype=self.utilities.index_dtype)

    def _FindStateVariable(self):
        # The explicit variable of this physics: the one its boundary conditions act on
        variables = self.time_integrator.explicit_variables[self.physics]
        if len(variables) != 1:
            raise Exception(f"The boundary conditions of '{self.physics.name}' need one explicit variable, found {len(variables)}.")
        return variables[0]

    def _CopyMeshToHost(self):
        # Floats in float64: the matrices are assembled in double precision and then moved in the float size of the JSON
        float_names = ("DN", "N", "elemental_volumes", "h", "lumped_mass", "inverse_lumped_mass")
        host_arrays = {name: self.utilities.ToHost(getattr(self.mesh, name)).astype(np.float64) for name in float_names}
        return dataclasses.replace(self.mesh, connectivity=self.utilities.ToHost(self.mesh.connectivity), **host_arrays)

    # Attributes (all of them, no exceptions)
    def _DeclareAttributes(self):
        self.physics            = None    # Physics
        self.settings           = None    # Kratos Parameters: the block of this physics in the JSON
        self.utilities          = None    # ComputationalUtilities
        self.root_model_part    = None    # Kratos ModelPart: materials and fixity
        self.nodal_rows         = None    # host array: rows of the mesh nodes within the nodes of the root model part
        self.mesh               = None    # PhysicsMesh
        self.data               = None    # DataContainer
        self.time_integrator    = None    # ExplicitRungeKutta
        self.time_keeper        = None    # TimeKeeper (dt)
        self.inverse_mass       = None    # device array: M_L^{-1} applied to the RHS (scaled by the physics if needed)
        self.boundary_conditions = None   # list of its boundary conditions (STATE ones in STATE_ORDER)
        self.state_variable     = None    # Kratos variable: its explicit variable (where the conditions act)
