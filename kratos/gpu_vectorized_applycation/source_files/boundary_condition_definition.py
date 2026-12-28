'''
Definiton of the allowed boundary conditions to each physical problem.
If not defiend here, then they cannot be used and wont be recognized
during the read params.

Common part only: the conditions of every physics are in its application (<physics>_boundary_condition_definition.py).
'''

import enum


@enum.unique
class ConditionType(enum.Enum):
    STATE       = enum.auto()    # strong: on the state, after every stage and after the projection
    SURFACE_RHS = enum.auto()    # weak: \int_Gamma N_i g on the RHS (boundary faces)
    VOLUME_RHS  = enum.auto()    # \int_Omega N_i f on the RHS (elements)
    TOPOLOGY    = enum.auto()    # once: the slave nodes are merged into their masters when the mesh is built


CONDITION_PROCESS_LISTS = ("boundary_conditions_process_list", "gravity")    # Kratos process lists read as conditions
EDGE_CONDITION_TYPES    = (ConditionType.STATE, ConditionType.SURFACE_RHS)    # they cover the boundary edges: every edge needs one
