'''
Physics solver definitions (like a .h): the solver of each physics.

Declarations only: no arrays, no logic. Unchanged after import.
'''
from types import MappingProxyType

# Note: import path to be fixed once the location of the package is decided
from application.thermaldynamics.thermal_solver import ThermalSolver
from application.hydrodynamics.fluid_solver import FluidSolver
from problem_variables import Physics


PHYSICS_SOLVERS = MappingProxyType({    # read-only dict
    Physics.THERMAL : ThermalSolver,
    Physics.FLUID   : FluidSolver
})
