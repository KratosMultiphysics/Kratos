"""Static load steps for the Timoshenko beam Newton strategy.

A prescribed ROTATION in apply_step is a finite spatial increment for the load
step. It is applied before prediction and initialization of the reference residual.
Accepted Newton corrections are re-centered. DISPLACEMENT is the total displacement.
"""
import KratosMultiphysics as KM
import KratosMultiphysics.IgaApplication as IGA


class TimoshenkoBeamStepController:
    """Own the complete static solve transaction, including failure and finalization.

    Caller-managed loads, time and external process state are not rolled back.
    Do not change topology, properties, quadrature or DOF containers in a step.
    """

    def __init__(self, strategy):
        if not isinstance(strategy, IGA.TimoshenkoBeamNewtonRaphsonStrategy):
            raise TypeError("Use TimoshenkoBeamNewtonRaphsonStrategy for iteration-level rotation history")
        self.strategy = strategy
        self.model_part = strategy.GetModelPart()

    def solve_step(self, apply_step=None):
        """Return False on nonconvergence; restore accepted state on any failure."""
        self.strategy.BeginStep()
        try:
            if apply_step is not None:
                apply_step(self.model_part)
            self.strategy.Initialize()
            self.strategy.InitializeSolutionStep()
            self.strategy.Predict()
            converged = self._solve_solution_step()
            if not isinstance(converged, bool):
                raise TypeError("SolveSolutionStep must return a convergence bool")
            if not converged:
                self.strategy.RollbackStep()
                self.strategy.Clear()
                return False
            self._finalize_solution_step()
            self.strategy.CommitSolutionStep()
            return True
        except BaseException:
            self.strategy.RollbackStep()
            self.strategy.Clear()
            raise

    def _solve_solution_step(self):
        return self.strategy.SolveSolutionStep()

    def _finalize_solution_step(self):
        self.strategy.FinalizeSolutionStep()

    def spatial_reaction_moment(self, node):
        """Return the spatial reaction moment assembled at the accepted zero rotation increment."""
        if self.strategy.IsStepActive() or not self.strategy.HasAcceptedStep():
            raise RuntimeError("Solve and commit a successful step before requesting its reaction")
        if not self.strategy.HasAcceptedReactions():
            raise RuntimeError("Set compute_reactions=true before requesting a physical reaction")
        return list(node.GetSolutionStepValue(KM.REACTION_MOMENT))
