'''
Mesh definitions (like a .h): interfaces between physics. The boundary is computed from the connectivity (no flags).

Declarations only: no arrays, no logic. Unchanged after import.
'''
import enum
from types import MappingProxyType

# Note: import path to be fixed once the location of the package is decided
from problem_variables import Physics


@enum.unique
class Interface(enum.Enum):
    THERMAL_FLUID = enum.auto()


INTERFACE_PHYSICS = MappingProxyType({        # read-only: the two physics on each side of an interface
    Interface.THERMAL_FLUID : (Physics.THERMAL, Physics.FLUID),
})
