'''
Allowed boundary conditions of the thermal problem.
'''

import enum
from types import MappingProxyType

import KratosMultiphysics as KM

from application.thermaldynamics.thermal_boundary_condition import FixedTemperatureCondition, SurfaceHeatFluxCondition, VolumetricHeatFluxCondition
from boundary_codition_base import BoundaryConditionBase
from boundary_condition_definition import ConditionType


@enum.unique
class ThermalCondition(enum.Enum):
    FIXED_TEMPERATURE    = enum.auto()    # the fixed nodes keep the Kratos value
    SURFACE_HEAT_FLUX    = enum.auto()    # q on the faces: q = 0 is an adiabatic wall or an outflow
    VOLUMETRIC_HEAT_FLUX = enum.auto()    # volumetric source Q
    PERIODIC             = enum.auto()    # T_slave = T_master (conforming meshes)


CONDITION_TYPE = MappingProxyType({        # read-only: how each condition acts
    ThermalCondition.FIXED_TEMPERATURE    : ConditionType.STATE,
    ThermalCondition.SURFACE_HEAT_FLUX    : ConditionType.SURFACE_RHS,
    ThermalCondition.VOLUMETRIC_HEAT_FLUX : ConditionType.VOLUME_RHS,
    ThermalCondition.PERIODIC             : ConditionType.TOPOLOGY,
})

CONDITION_VARIABLE = MappingProxyType({    # read-only: nodal variable each condition acts on
    ThermalCondition.FIXED_TEMPERATURE    : KM.TEMPERATURE,
    ThermalCondition.SURFACE_HEAT_FLUX    : KM.FACE_HEAT_FLUX,
    ThermalCondition.VOLUMETRIC_HEAT_FLUX : KM.HEAT_FLUX,
    ThermalCondition.PERIODIC             : None,    # all nodal variables: the nodes are merged
})

STATE_ORDER = (                            # read-only: order of the STATE conditions (the last one wins at shared nodes)
    ThermalCondition.FIXED_TEMPERATURE,
)

CONDITION_CLASS = MappingProxyType({       # read-only: class that applies each condition
    ThermalCondition.FIXED_TEMPERATURE    : FixedTemperatureCondition,
    ThermalCondition.SURFACE_HEAT_FLUX    : SurfaceHeatFluxCondition,
    ThermalCondition.VOLUMETRIC_HEAT_FLUX : VolumetricHeatFluxCondition,
    ThermalCondition.PERIODIC             : BoundaryConditionBase,    # nothing to apply: the MeshManager merges the nodes
})

PROCESS_CONDITION = MappingProxyType({     # read-only: (python_module, variable_name) -> condition; None: any variable_name
    ("assign_scalar_variable_process"  , "TEMPERATURE")    : ThermalCondition.FIXED_TEMPERATURE,
    ("assign_scalar_variable_process"  , "FACE_HEAT_FLUX") : ThermalCondition.SURFACE_HEAT_FLUX,
    ("assign_scalar_variable_process"  , "HEAT_FLUX")      : ThermalCondition.VOLUMETRIC_HEAT_FLUX,
    ("apply_periodic_condition_process", None)             : ThermalCondition.PERIODIC,
})
