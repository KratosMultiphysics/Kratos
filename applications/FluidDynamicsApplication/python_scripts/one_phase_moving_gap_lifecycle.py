# BSD License, Kratos default license: kratos/license.txt
"""One-phase general-contour Gap-SBM lifecycle."""

from KratosMultiphysics.FluidDynamicsApplication.two_fluid_moving_gap_lifecycle import _MovingGapLifecycleBase


class OnePhaseMovingGapLifecycle(_MovingGapLifecycleBase):
    """Run a one-phase interface without an air fluid patch."""

    def __init__(self, model, water, transport, dt, coupling_properties_id, **settings):
        if "fluid_model" in settings:
            raise ValueError("OnePhaseMovingGapLifecycle fixes fluid_model to one_phase")
        super().__init__(model, water, None, transport, dt, coupling_properties_id,
                         fluid_model="one_phase", **settings)
