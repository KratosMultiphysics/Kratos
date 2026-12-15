#     |  /           |
#     ' /   __| _` | __|  _ \   __|
#     . \  |   (   | |   (   |\__ `
#    _|\_\_|  \__,_|\__|\___/ ____/
#                    Multi-Physics
#
#   Fluid Dynamics Application
#
#   License:         BSD License
#                    Kratos default license: kratos/license.txt
#
#   Main author:     Nicolò Antonelli
#

"""Experimental nonconservative Q1 Navier–Stokes moving Gap-SBM solver."""
import math
import KratosMultiphysics as KM
import KratosMultiphysics.FluidDynamicsApplication as CFD
from KratosMultiphysics import python_linear_solver_factory
from KratosMultiphysics.FluidDynamicsApplication.moving_gap_stokes_solver import MovingGapStokesSolver


def create_qsvms_picard_strategy(model_part, linear_solver, settings, *, convergence_data=None):
    """Build the combined local system each iteration for QSVMS Picard.

    QSVMS does not implement its BDF RHS-only path; rebuilding the matrix is
    required both on the first iteration and on subsequent iterations.
    """
    scheme = KM.ResidualBasedIncrementalUpdateStaticScheme()
    displacement = KM.DisplacementCriteria(settings['relative_tolerance'].GetDouble(),
                                            settings['absolute_tolerance'].GetDouble())
    residual_criterion = None
    criterion = displacement
    # Existing standalone callers without a residual setting retain their
    # original increment-only criterion. Moving-gap solvers supply the limit.
    if settings.Has('maximum_free_dof_residual'):
        residual_criterion = CFD.QsvmsFreeDofResidualCriteria(settings['maximum_free_dof_residual'].GetDouble())
        criterion = KM.AndCriteria(displacement, residual_criterion)
    if convergence_data is not None:
        convergence_data['residual_criterion'] = residual_criterion
    criterion.SetEchoLevel(settings['echo_level'].GetInt())
    builder = CFD.QsvmsDiagnosticBuilder(linear_solver)
    if convergence_data is not None:
        convergence_data['diagnostic_builder'] = builder
    strategy = KM.ResidualBasedNewtonRaphsonStrategy(
        model_part, scheme, criterion, builder, settings['maximum_iterations'].GetInt(),
        False, False, False)
    strategy.SetRebuildLevel(2)
    strategy.SetEchoLevel(settings['echo_level'].GetInt())
    return strategy


def qsvms_picard_convergence_diagnostics(model_part, settings, convergence_data):
    """Return the latest increment criterion, reassembled residual and iteration."""
    info = model_part.ProcessInfo
    has_free_dofs = any(node.HasDofFor(variable) and not node.IsFixed(variable) for node in model_part.Nodes
                        for variable in (KM.VELOCITY_X, KM.VELOCITY_Y, KM.PRESSURE))
    iteration = int(info[KM.NL_ITERATION_NUMBER]) if info.Has(KM.NL_ITERATION_NUMBER) else 0
    ratio = float(info[KM.CONVERGENCE_RATIO]) if iteration and has_free_dofs and info.Has(KM.CONVERGENCE_RATIO) else None
    absolute = float(info[KM.RESIDUAL_NORM]) if iteration and has_free_dofs and info.Has(KM.RESIDUAL_NORM) else None
    if not has_free_dofs:
        displacement_converged = True
    elif ratio is None or absolute is None:
        displacement_converged = None
    else:
        displacement_converged = (
            math.isfinite(ratio) and ratio <= settings['relative_tolerance'].GetDouble() or
            math.isfinite(absolute) and absolute < settings['absolute_tolerance'].GetDouble())
    criterion = convergence_data.get('residual_criterion')
    residual = criterion.GetLastResidual() if criterion is not None else None
    builder = convergence_data.get('diagnostic_builder')
    assembly_time, assembly_count, solve_time, solve_count = (
        builder.GetTimings() if builder is not None else (0.0, 0, 0.0, 0))
    records = [] if builder is None else [dict(iteration=int(i), max_assembled_residual=r,
                                                max_increment=dx, max_nodal_velocity=v)
                                          for i, r, dx, v in builder.GetRecords()]
    updated = [] if criterion is None else [dict(iteration=int(i), max_residual=r,
                                                 max_nodal_velocity=v, max_increment=dx)
                                            for i, r, v, dx in criterion.GetHistory()]
    return {'nonlinear_iterations': iteration, 'iteration_history': records,
            'assembly_seconds': assembly_time, 'assembly_calls': int(assembly_count),
            'linear_solve_seconds': solve_time, 'linear_solve_calls': int(solve_count),
            'updated_iteration_history': updated,
            'failure_stage': builder.GetFailureStage() if builder is not None else '',
            'displacement_ratio': ratio if ratio is None or math.isfinite(ratio) else None,
            'displacement_absolute_norm': absolute if absolute is None or math.isfinite(absolute) else None,
            'displacement_converged': displacement_converged,
            'picard_free_residual': residual if residual is None or math.isfinite(residual) else None,
            'free_residual_converged': (None if residual is None else
                                        math.isfinite(residual) and residual <= settings['maximum_free_dof_residual'].GetDouble())}


def CreateSolver(model, custom_settings):
    return MovingGapNavierStokesSolver(model, custom_settings)


class MovingGapNavierStokesSolver(MovingGapStokesSolver):
    """Nonlinear QSVMS strategy using the moving patch lifecycle."""

    @classmethod
    def GetDefaultParameters(cls):
        settings = MovingGapStokesSolver.GetDefaultParameters()
        settings['coupling_settings'].AddString('formulation', 'qsvms')
        settings.AddInt('maximum_iterations', 50)
        settings.AddDouble('relative_tolerance', 1e-8)
        settings.AddDouble('absolute_tolerance', 1e-10)
        settings.AddDouble('maximum_free_dof_residual', 1e-8)
        return settings

    def SetExactHistoryCallback(self, callback):
        if callback is not None:
            raise ValueError('Navier–Stokes moving patches require numerical history transfer.')
        super().SetExactHistoryCallback(None)

    def Initialize(self):
        coupling = self.settings['coupling_settings']
        if not coupling.Has('formulation') or coupling['formulation'].GetString() != 'qsvms':
            raise ValueError('Moving Navier–Stokes requires coupling formulation "qsvms".')
        patches = self.settings['patches']
        for i in range(patches.size()):
            patch_coupling = patches[i]['coupling_settings']
            if not patch_coupling.Has('formulation') or patch_coupling['formulation'].GetString() != 'qsvms':
                raise ValueError('Every moving Navier–Stokes patch requires formulation "qsvms".')
        self._converged = False
        super().Initialize()

    def InitializeSolutionStep(self):
        if self._strategy is not None:
            raise RuntimeError('The previous strategy was not cleared.')
        self._solved = False
        self._converged = False
        output = KM.Logger.GetDefaultOutput()
        severity = output.GetSeverity()
        try:
            if self.echo_level <= 1:
                output.SetSeverity(KM.Logger.Severity.WARNING)
            linear_solver = python_linear_solver_factory.ConstructSolver(
                self.settings['linear_solver_settings'].Clone())
        finally:
            output.SetSeverity(severity)
        self._convergence_data = {}
        self._strategy = create_qsvms_picard_strategy(
            self.GetComputingModelPart(), linear_solver, self.settings, convergence_data=self._convergence_data)
        self._strategy.Initialize()
        self._strategy.Check()

    def SolveSolutionStep(self):
        if self._strategy is None:
            raise RuntimeError('InitializeSolutionStep must precede the solve.')
        self._strategy.InitializeSolutionStep()
        self._strategy.Predict()
        converged = self._strategy.SolveSolutionStep()
        self.convergence_diagnostics = qsvms_picard_convergence_diagnostics(
            self.GetComputingModelPart(), self.settings, self._convergence_data)
        self._strategy.FinalizeSolutionStep()
        if converged:
            # QSVMS has no RHS-only time-integrated assembly. Recompute the
            # combined local systems to detect a stalled Picard iteration.
            part = self.GetComputingModelPart()
            residual = {node.Id: [0.0, 0.0, 0.0] for node in part.Nodes}
            for entity in (*part.Elements, *part.Conditions):
                lhs, rhs = KM.Matrix(), KM.Vector()
                entity.CalculateLocalSystem(lhs, rhs, part.ProcessInfo)
                for i, node in enumerate(entity.GetGeometry()):
                    for d in range(3):
                        residual[node.Id][d] += rhs[3*i+d]
            self.free_dof_residual = max((abs(residual[node.Id][d]) for node in part.Nodes
                for d, variable in enumerate((KM.VELOCITY_X, KM.VELOCITY_Y, KM.PRESSURE))
                if not node.IsFixed(variable)), default=0.0)
            converged = self.free_dof_residual <= self.settings['maximum_free_dof_residual'].GetDouble()
        self._converged = converged
        self._solved = converged
        return converged

    def FinalizeSolutionStep(self):
        if not self._converged:
            raise RuntimeError('Cannot commit moving-patch histories before a converged solve.')
        super().FinalizeSolutionStep()
        self._converged = False
