'''
Time integrator definitions (like a .h): schemes and their coefficients.

Declarations only: no arrays, no logic. Unchanged after import.
'''
import enum
from types import MappingProxyType


@enum.unique
class TimeScheme(enum.Enum):
    FE     = enum.auto()    # forward Euler
    RK2    = enum.auto()    # TVD RK2 (Heun)
    SSPRK3 = enum.auto()    # TVD RK3


DEFAULT_TIME_SCHEME = "SSPRK3"    # used when "time_scheme" is not given in solver_settings

# Shu-Osher form, one (a, w) per stage: phi^{s+1} = a phi^n + w (phi^s + dt RHS(phi^s))
SHU_OSHER = MappingProxyType({    # read-only dict
    TimeScheme.FE     : ((0.0, 1.0),),
    TimeScheme.RK2    : ((0.0, 1.0), (0.5, 0.5)),
    TimeScheme.SSPRK3 : ((0.0, 1.0), (0.75, 0.25), (1.0/3.0, 2.0/3.0)),
})

# Pressure factor of the projection, sum_i b_i c_i (FE: 1, the pressure is taken at t^{n+1})
PRESSURE_FACTOR = MappingProxyType({    # read-only dict
    TimeScheme.FE     : 1.0,
    TimeScheme.RK2    : 0.5,
    TimeScheme.SSPRK3 : 0.5,
})
