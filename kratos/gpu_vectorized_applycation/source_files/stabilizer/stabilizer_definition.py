'''
Stabilizer definitions (like a .h): types and default settings.

Declarations only: no arrays, no logic. Unchanged after import.
'''
import enum


@enum.unique
class StabilizationType(enum.Enum):
    VMS = enum.auto()    # variational multiscale with orthogonal subscales (OSS)


# Common keys of "stabilization_settings": each stabilizer adds its own
DEFAULT_STABILIZATION_SETTINGS = """{
    "type"       : "VMS",
    "tau_factor" : 1.0,
    "c_1"        : 4.0,
    "c_2"        : 2.0
}"""
