'''
Base of the boundary conditions: identity and support of a condition.
Only the support of its type is filled, the others stay None. The application overrides what the condition does.
'''


class BoundaryConditionBase():
    def __init__(self, condition, condition_type, variable, model_part_name, utilities):
        self._DeclareAttributes()
        self.condition       = condition
        self.condition_type  = condition_type
        self.variable        = variable
        self.model_part_name = model_part_name
        self.utilities       = utilities

    #------------------------ Support (filled once, at Initialize) ------------------------#
    def SetModelPart(self, model_part):
        self.model_part      = model_part

    def SetNodes(self, node_indices):
        self.node_indices    = node_indices

    def SetBoundary(self, boundary, face_indices):
        self.boundary        = boundary        # reference to mesh.boundary_faces (shared, read-only): not a copy
        self.face_indices    = face_indices

    def SetElementWeights(self, element_weights):
        self.element_weights = element_weights

    def SetMasterSlaveIds(self, master_ids, slave_ids):
        self.master_ids      = master_ids
        self.slave_ids       = slave_ids

    #------------------------ Overridden by the application ------------------------#
    def InitializeTimeStep(self, data):
        pass    # values of this step (e.g. Dirichlet values)

    def ApplyToState(self, state, stage):
        pass    # STATE

    def ApplyToRHS(self, rhs):
        pass    # SURFACE_RHS, VOLUME_RHS

    def _DeclareAttributes(self):
        self.condition       = None    # enum member of the application (FluidCondition, ThermalCondition)
        self.condition_type  = None    # ConditionType as a state(fixed values at node) or in the RHS arraay
        
        self.variable        = None    # Kratos variable it acts on (None: all, PERIODIC)
        self.model_part_name = None    # sub model part of the Kratos process
        self.model_part      = None    # Kratos sub model part: its nodes are sorted by Id, as node_indices

        self.utilities       = None
        
        self.node_indices    = None    # device (n_cond_nodes,), ascending (= Kratos Id order): every condition except TOPOLOGY
        self.boundary        = None    # BoundaryFaces: reference to mesh.boundary_faces, edge conditions (STATE, SURFACE_RHS)
        self.face_indices    = None    # device: its faces within the boundary (all their nodes in node_indices)
        self.element_weights = None    # device (n_cond_nodes,) \int_Omega N_i over its elements: VOLUME_RHS
        self.master_ids      = None    # host Kratos Ids: TOPOLOGY (used before the local numbering exists)
        self.slave_ids       = None
