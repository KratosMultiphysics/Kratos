import KratosMultiphysics


def GetUpliftCouplingCompatibility(mechanical_settings, solver_type=None):
    """Return whether iterative uplift coupling is supported and the reason.

    Only Mechanical and Thermo-Mechanical analyses using a Quasi-Static
    Newton-Raphson mechanical solve are supported. Dynamic, Arc-Length and
    UP analyses are rejected when coupling is explicitly enabled and fall back
    to one-way uplift pressure in automatic mode.
    """
    if solver_type is not None and solver_type not in (
            "dam_mechanical_solver", "dam_thermo_mechanic_solver"):
        return False, (
            "solver_type '{}' (supported: Mechanical and Thermo-Mechanical "
            "solvers)".format(solver_type))

    if mechanical_settings is None:
        return False, "missing mechanical_solver_settings"

    solution_type = mechanical_settings["solution_type"].GetString()
    if solution_type != "Quasi-Static":
        return False, "solution_type '{}' (supported: Quasi-Static)".format(
            solution_type)

    strategy_type = mechanical_settings["strategy_type"].GetString()
    if strategy_type != "Newton-Raphson":
        return False, "strategy_type '{}' (supported: Newton-Raphson)".format(
            strategy_type)

    return True, ""


def ValidateMechanicalSettings(mechanical_settings, solver_type=None):
    """Reject mechanical configurations incompatible with the coupling.

    Only a quasi-static Newton-Raphson mechanical solve of a Mechanical or
    Thermo-Mechanical analysis is supported. The check is shared by the
    solvers and by the analysis stage so that an unsupported configuration is
    reported before the strategy is constructed.
    """
    supported, reason = GetUpliftCouplingCompatibility(
        mechanical_settings, solver_type)
    if not supported:
        raise RuntimeError(
            "DamApplication: hydro-mechanical uplift coupling is not "
            "supported for {}.".format(reason))


def _GetTimeContext(mechanical_strategy, physical_time=None):
    """Return a readable physical time-step description for error messages."""
    delta_time = None
    try:
        process_info = mechanical_strategy.GetModelPart().ProcessInfo
        if physical_time is None:
            physical_time = process_info[KratosMultiphysics.TIME]
        delta_time = process_info[KratosMultiphysics.DELTA_TIME]
    except Exception:
        pass

    if physical_time is None:
        return "physical time unknown"
    if delta_time is None:
        return "physical time {:g}".format(physical_time)
    return "physical time {:g} (delta_time {:g})".format(
        physical_time, delta_time)


def SolveMechanicalStepWithUpliftCoupling(
        mechanical_strategy, update_uplift, coupling_settings,
        physical_time=None):
    """Solve one time step with the uplift pressure coupled to the joint state.

    The mechanical problem is solved to convergence, the uplift pressure is
    recomputed from the resulting joint aperture and the two are iterated until
    the pressure, the aperture and the crack front stop changing. The
    constitutive state of the step is committed only once, after both the
    inner mechanical solve and the outer hydro-mechanical coupling have
    converged.

    ``update_uplift(iteration)`` must update the pressure loads and return
    ``(is_converged, metrics)``.
    """
    max_iterations = coupling_settings["max_iterations"].GetInt()
    echo_level = coupling_settings["echo_level"].GetInt()

    if max_iterations < 1:
        raise RuntimeError(
            "DamApplication: 'hydro_mechanical_coupling.max_iterations' must be "
            "at least 1.")

    time_context = _GetTimeContext(mechanical_strategy, physical_time)

    mechanical_strategy.InitializeSolutionStep()
    mechanical_strategy.Predict()

    metrics = None
    for iteration in range(1, max_iterations + 1):
        mechanical_converged = mechanical_strategy.SolveSolutionStep()
        if not mechanical_converged:
            raise RuntimeError(
                "DamApplication: mechanical convergence failure: the "
                "mechanical Newton-Raphson solve did not converge at {} during "
                "hydro-mechanical coupling iteration {}. FinalizeSolutionStep() "
                "was NOT called; constitutive history was not committed. The "
                "time step is NOT advanced with an unconverged mechanical "
                "state.".format(time_context, iteration))

        is_converged, metrics = update_uplift(iteration)

        if echo_level > 0:
            KratosMultiphysics.Logger.PrintInfo(
                "DamUpliftCoupling",
                "iteration {:d}: {}".format(iteration, metrics))

        if is_converged:
            mechanical_strategy.FinalizeSolutionStep()
            if echo_level > 0:
                KratosMultiphysics.Logger.PrintInfo(
                    "DamUpliftCoupling",
                    "converged after {} iteration(s): {}".format(
                        iteration, metrics))
            return iteration, metrics

    raise RuntimeError(
        "DamApplication: hydraulic convergence failure: the hydro-mechanical "
        "uplift coupling did not converge at {} after {} coupling iterations. "
        "Last coupling state: {}. FinalizeSolutionStep() was NOT called; the "
        "time step is NOT advanced with an inconsistent pressure field.".format(
            time_context, max_iterations, metrics))
