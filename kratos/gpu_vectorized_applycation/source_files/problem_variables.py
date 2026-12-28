'''
Nodal Varaible allocated for different probles: { thermaldynamics, fluiddynamics}

Take the ariable allocated at the nodes from the gpu implementation in applciation
'''

# Declarations only (like a .h): no arrays, no logic. Unchanged after import.
from dataclasses import dataclass
import KratosMultiphysics as KM
import enum
from types import MappingProxyType


# this definition is for the different buffers we require for the SSP-RK3(at most order integrtor we have)
# BASE : t^n = t^(s=0)  ; where n is the RK3 step ans s is the RK substeps s = 1,2,3(for RK3)
# OLD  : t^s
# NEW  : t^{s+1}
# RHS  :    accumualte the RHS terms from a equation of the 
#           form \partial_t phi = M^{-1} RHS(\phi); M is the mass matrix
# RHS is evaluated using the current values(fully explicit) 


@enum.unique
class Buffer(enum.Enum):
    BASE     = enum.auto()    # value at t^(n) (implicit, e.g. pressure)
    OLD      = enum.auto()    # explicit: stage state phi^(s)
    NEW      = enum.auto()    # explicit: next stage phi^(s+1)
    RHS      = enum.auto()    # explicit: RHS(phi^(s))

@enum.unique
class VariableType(enum.Enum):
    EXPLICIT = enum.auto()    # integrated by the RK time integrator
    IMPLICIT = enum.auto()    # solved with a linear system (pressure)
    DATA     = enum.auto()    # input: forcing, coefficients, normals (constants during the runtime)


@enum.unique
class Physics(enum.Enum):
    THERMAL = enum.auto()
    FLUID   = enum.auto()



VariableType_Buffer = MappingProxyType({   # read-only dict
                                            VariableType.EXPLICIT : (Buffer.BASE, Buffer.OLD, Buffer.NEW, Buffer.RHS),
                                            VariableType.IMPLICIT : (Buffer.BASE, Buffer.NEW),
                                            VariableType.DATA     : (Buffer.BASE,),
                                        })



@dataclass(frozen=True)
class NodalVariable:
    #
    kratos_variable : object    # Kratos variable: AddNodalSolutionStepVariable, tensor adaptors
    rank            : str       # "scalar" -> (nnodes,)   "vector" -> (nnodes, dim)
    role            : VariableType       # "explicit": RK slots | "implicit": current + previous | "data": input
    is_dof          : bool      # can be fixed (Dirichlet): AddDofs + fixity indices

THERMAL_VARIABLES = (
    NodalVariable(KM.TEMPERATURE,    "scalar", VariableType.EXPLICIT, True ),
    NodalVariable(KM.HEAT_FLUX,      "scalar", VariableType.DATA,     False),   # volumetric source Q
    NodalVariable(KM.FACE_HEAT_FLUX, "scalar", VariableType.DATA,     False),   # boundary flux q
    NodalVariable(KM.VELOCITY,       "vector", VariableType.DATA,     False),   # advection velocity a
)

FLUID_VARIABLES = (
    NodalVariable(KM.VELOCITY,       "vector", VariableType.EXPLICIT, True ),
    NodalVariable(KM.PRESSURE,       "scalar", VariableType.IMPLICIT, True ),   # Poisson solve, not RK
    NodalVariable(KM.BODY_FORCE,     "vector", VariableType.DATA,     False),
    NodalVariable(KM.NORMAL,         "vector", VariableType.DATA,     False),   # slip normals
)

PHYSICS_VARIABLES = MappingProxyType({        # read-only dict
    Physics.THERMAL : THERMAL_VARIABLES,
    Physics.FLUID   : FLUID_VARIABLES,
})


