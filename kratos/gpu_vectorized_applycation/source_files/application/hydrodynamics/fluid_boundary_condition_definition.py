'''
Allowed boundary conditions of the fluid problem.
'''

import enum
from types import MappingProxyType

import KratosMultiphysics as KM

from application.hydrodynamics.fluid_boundary_condition import FixedVelocityCondition, OutletCondition, SlipCondition, VolumetricForceCondition
from boundary_codition_base import BoundaryConditionBase
from boundary_condition_definition import ConditionType


@enum.unique
class FluidCondition(enum.Enum):
    FIXED_VELOCITY   = enum.auto()    # walls, inlet, lid: the fixed components keep the Kratos value
    SLIP             = enum.auto()    # u.n = 0
    OUTLET           = enum.auto()    # removes the inflow
    VOLUMETRIC_FORCE = enum.auto()    # body force f
    PERIODIC         = enum.auto()    # u_slave = u_master, p_slave = p_master (conforming meshes)


CONDITION_TYPE = MappingProxyType({        # read-only: how each condition acts
    FluidCondition.FIXED_VELOCITY   : ConditionType.STATE,
    FluidCondition.SLIP             : ConditionType.STATE,
    FluidCondition.OUTLET           : ConditionType.STATE,
    FluidCondition.VOLUMETRIC_FORCE : ConditionType.VOLUME_RHS,
    FluidCondition.PERIODIC         : ConditionType.TOPOLOGY,
})

CONDITION_VARIABLE = MappingProxyType({    # read-only: nodal variable each condition acts on
    FluidCondition.FIXED_VELOCITY   : KM.VELOCITY,
    FluidCondition.SLIP             : KM.VELOCITY,
    FluidCondition.OUTLET           : KM.VELOCITY,
    FluidCondition.VOLUMETRIC_FORCE : KM.BODY_FORCE,
    FluidCondition.PERIODIC         : None,    # all nodal variables: the nodes are merged
})

STATE_ORDER = (                            # read-only: order of the STATE conditions (the last one wins at shared nodes)
    FluidCondition.SLIP,
    FluidCondition.OUTLET,
    FluidCondition.FIXED_VELOCITY,
)

CONDITION_CLASS = MappingProxyType({       # read-only: class that applies each condition
    FluidCondition.FIXED_VELOCITY   : FixedVelocityCondition,
    FluidCondition.SLIP             : SlipCondition,
    FluidCondition.OUTLET           : OutletCondition,
    FluidCondition.VOLUMETRIC_FORCE : VolumetricForceCondition,
    FluidCondition.PERIODIC         : BoundaryConditionBase,    # nothing to apply: the MeshManager merges the nodes
})

PROCESS_CONDITION = MappingProxyType({     # read-only: (python_module, variable_name) -> condition; None: any variable_name
    ("apply_noslip_process"              , None)         : FluidCondition.FIXED_VELOCITY,
    ("apply_inlet_process"               , None)         : FluidCondition.FIXED_VELOCITY,
    ("assign_vector_variable_process"    , "VELOCITY")   : FluidCondition.FIXED_VELOCITY,
    ("apply_slip_process"                , None)         : FluidCondition.SLIP,
    ("apply_outlet_process"              , None)         : FluidCondition.OUTLET,
    ("assign_vector_by_direction_process", "BODY_FORCE") : FluidCondition.VOLUMETRIC_FORCE,
    ("assign_vector_variable_process"    , "BODY_FORCE") : FluidCondition.VOLUMETRIC_FORCE,
    ("apply_periodic_condition_process"  , None)         : FluidCondition.PERIODIC,
    ("assign_scalar_variable_process"    , "PRESSURE")   : None,    # projection: the solver reads the PRESSURE fixity
})
