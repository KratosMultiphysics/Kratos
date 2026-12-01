"""Static dead-load continuation; checkpoints must accompany the serialized Model.

The controller owns load factor, retries, initialization, finalization and commit.
Time and unrelated process state remain caller-owned. Arc steps use fixed supports.
"""
import hashlib
import json
import math

import KratosMultiphysics as KM
import KratosMultiphysics.IgaApplication as IGA
from KratosMultiphysics.IgaApplication.timoshenko_beam_step_controller import TimoshenkoBeamStepController


class TimoshenkoBeamArcLengthController(TimoshenkoBeamStepController):
    def __init__(self, strategy, minimum_radius=1e-7, maximum_radius=0.02,
                 desired_iterations=8, maximum_cutbacks=12):
        if not isinstance(strategy, IGA.TimoshenkoBeamArcLengthStrategy):
            raise TypeError("Use TimoshenkoBeamArcLengthStrategy")
        super().__init__(strategy)
        if not (math.isfinite(minimum_radius) and math.isfinite(maximum_radius)
                and 0 < minimum_radius <= maximum_radius and desired_iterations > 0
                and maximum_cutbacks >= 0):
            raise ValueError("Invalid continuation adaptation settings")
        self.minimum_radius = minimum_radius
        self.maximum_radius = maximum_radius
        self.desired_iterations = desired_iterations
        self.maximum_cutbacks = maximum_cutbacks
        self.next_radius = min(strategy.GetRadius(), maximum_radius)
        self.attempts = []

    @staticmethod
    def _matrix_rows(matrix):
        return [[matrix[i, j] for j in range(matrix.Size2())] for i in range(matrix.Size1())]

    def _record(self, accepted, mode):
        trace = self._matrix_rows(self.strategy.GetIterationHistory())
        iterations = max((int(row[0]) for row in trace), default=0)
        self.attempts.append({"accepted": accepted, "mode": mode,
                              "load_factor": self.strategy.GetLoadFactor(),
                              "radius": self.strategy.GetRadius(), "iterations": iterations,
                              "reason": self.strategy.GetFailureReason(), "trace": trace,
                              "arc_trace": self._matrix_rows(self.strategy.GetArcHistory())})
        return iterations

    def solve_step(self, apply_step=None):
        if apply_step is not None:
            raise ValueError("Arc length owns its registered loads; callbacks are not supported")
        radius = self.next_radius
        for _ in range(self.maximum_cutbacks + 1):
            if radius < self.minimum_radius:
                break
            self.strategy.SetRadius(radius)
            accepted = super().solve_step()
            iterations = self._record(accepted, "arc")
            if accepted:
                factor = min(1.5, max(0.5, math.sqrt(self.desired_iterations / max(1, iterations))))
                self.next_radius = min(self.maximum_radius, max(self.minimum_radius, radius * factor))
                return True
            radius *= 0.5
        return False

    def solve_at_load_factor(self, target):
        """Solve for the prescribed endpoint load factor on the current branch."""
        self.strategy.SetTargetLoadFactor(target)
        accepted = super().solve_step()
        self._record(accepted, "endpoint")
        return accepted

    def _model_fingerprint(self):
        history = []
        for element in self.model_part.Elements:
            for q in range(element.GetGeometry().IntegrationPointsNumber()):
                matrix = IGA.TimoshenkoBeamRotationStateUtility.GetCommittedState(element, q)
                history.append([element.Id, q, [[matrix[i, j] for j in range(3)] for i in range(6)]])
        return hashlib.sha256(json.dumps(history, separators=(",", ":")).encode()).hexdigest()

    def get_state(self):
        state = json.loads(self.strategy.GetContinuationState().WriteJsonString())
        return {"strategy": state, "model_fingerprint": self._model_fingerprint(),
                "next_radius": self.next_radius, "minimum_radius": self.minimum_radius,
                "maximum_radius": self.maximum_radius, "desired_iterations": self.desired_iterations,
                "maximum_cutbacks": self.maximum_cutbacks}

    def set_state(self, state):
        if self.strategy.IsStepActive():
            raise RuntimeError("Checkpoints require an accepted step boundary")
        if self._model_fingerprint() != state["model_fingerprint"]:
            raise ValueError("Continuation checkpoint is not paired with this rotation history")
        for key in ("minimum_radius", "maximum_radius", "desired_iterations", "maximum_cutbacks"):
            if getattr(self, key) != state[key]:
                raise ValueError("Checkpoint adaptation settings differ")
        radius = state["next_radius"]
        if not math.isfinite(radius) or not self.minimum_radius <= radius <= self.maximum_radius:
            raise ValueError("Invalid checkpoint next radius")
        self.strategy.SetContinuationState(KM.Parameters(json.dumps(state["strategy"])))
        self.next_radius = radius
