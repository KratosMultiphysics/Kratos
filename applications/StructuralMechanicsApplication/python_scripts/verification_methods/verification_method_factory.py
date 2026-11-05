from KratosMultiphysics.StructuralMechanicsApplication.verification_methods.plate_buckling import PlateBuckling
from KratosMultiphysics.StructuralMechanicsApplication.verification_methods.puck import PuckAnalysis

_METHOD_TYPES = {
    "plate_buckling": PlateBuckling,
    "puck": PuckAnalysis
}

def CreateVerificationMethod(name: str, settings):
    """settings: Kratos.Parameters of the method from 'analysis_methods' (may be empty)."""
    if name not in _METHOD_TYPES:
        raise ValueError(f"Unsupported verification method: {name!r}")
    return _METHOD_TYPES[name](settings)