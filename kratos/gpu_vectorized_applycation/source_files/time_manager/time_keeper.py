'''
TimeKeeper: controls the time of the simulation, with a unique time step for all physics

Every physics gives its characteristic time (the application): min_e tau_e, e.g. tau_e^{-1} = tau_diffusion^{-1} + tau_advection^{-1}
The most restrictive physics rules, tau = min over the physics (here, never overridden):
    FIXED_CFL : dt  = CFL tau    (dt is printed). The last step is cut to finish exactly at the end time
    FIXED_DT  : CFL = dt / tau   (the CFL is printed). No step is cut: t^n = t^0 + n dt. It stops if the CFL exceeds "max_cfl_number"

Fully explicit: every step advances dt once, no substeps and no repeated steps.

JSON ("solver_settings"):
    "time_stepping" : { "mode" : "FIXED_CFL", "max_cfl_number" : 0.5 }
    "time_stepping" : { "mode" : "FIXED_DT",  "max_cfl_number" : 0.5, "time_step" : 1.0e-3 }
'''
import enum

import KratosMultiphysics as KM


@enum.unique
class TimeStepMode(enum.Enum):
    FIXED_CFL = enum.auto()    # the CFL is given, dt is computed (and printed)
    FIXED_DT  = enum.auto()    # dt is given, the CFL is computed (and printed): uniform samples in time, e.g. for spectral post-processing


DEFAULT_TIME_STEP_MODE  = "FIXED_CFL"    # used when "mode" is not given in time_stepping
TIME_TOLERANCE          = 1.0e-6         # fraction of dt: a remaining time below it is round-off, not another step


class TimeKeeper():

    def __init__(self, settings, start_time, end_time, root_model_parts):
        #This emulates the design of c++(a priori we know which attributes the class has)
        self._DeclareAttributes()

        self.mode               = self._ReadMode(settings)
        self.max_cfl            = self._ReadPositiveNumber(settings, "max_cfl_number")
        self.cfl                = self.max_cfl if self.mode == TimeStepMode.FIXED_CFL else 0.0
        self.dt                 = self._ReadPositiveNumber(settings, "time_step") if self.mode == TimeStepMode.FIXED_DT else 0.0
        self.n_steps            = 0
        self.start_time         = start_time
        self.time               = start_time
        self.end_time           = end_time
        self.root_model_parts   = root_model_parts

        # The base AnalysisStage only sets the initial TIME in one model part
        for root_model_part in self.root_model_parts.values():
            root_model_part.ProcessInfo[KM.TIME] = self.time

    def KeepAdvancing(self):
        return self.end_time - self.time > TIME_TOLERANCE * self.dt

    def ComputeDeltaTime(self, characteristic_times):
        # characteristic_times: Physics -> min_e tau_e
        for physics, characteristic_time in characteristic_times.items():
            if not characteristic_time > 0.0:    # also true for NaN (min() would silently ignore it)
                raise ValueError(f"The characteristic time of '{physics.name}' is {characteristic_time} at time {self.time}. It must be positive.")
        characteristic_time = min(characteristic_times.values())

        if self.mode == TimeStepMode.FIXED_CFL:
            self.dt     = min(self.cfl * characteristic_time, self.end_time - self.time)
        else:
            self.cfl    = self.dt / characteristic_time
            if self.cfl > self.max_cfl:
                raise ValueError(f"The CFL is {self.cfl:.3e} at time {self.time}, above the maximum {self.max_cfl}. Use a time step below {self.max_cfl * characteristic_time:.3e}.")

    def AdvanceTime(self):
        # Returns the new time
        self.n_steps += 1
        if self.mode == TimeStepMode.FIXED_DT:
            self.time   = self.start_time + self.n_steps * self.dt    # no accumulated round-off: uniform samples
        else:
            is_last_step    = self.dt >= self.end_time - self.time
            self.time       = self.end_time if is_last_step else self.time + self.dt

        # TIME and STEP of every physics: they always coincide
        for root_model_part in self.root_model_parts.values():
            root_model_part.CloneTimeStep(self.time)
            root_model_part.ProcessInfo[KM.STEP] += 1

        self._PrintTimeStep()
        return self.time

    def _PrintTimeStep(self):
        # Only the computed one: the other is fixed by the user
        message = f"DELTA_TIME: {self.dt:.6e}" if self.mode == TimeStepMode.FIXED_CFL else f"CFL: {self.cfl:.6e}"
        KM.Logger.PrintInfo(self.__class__.__name__, message)

    def _ReadMode(self, settings):
        has_mode = settings.Has("time_stepping") and settings["time_stepping"].Has("mode")
        mode     = settings["time_stepping"]["mode"].GetString() if has_mode else DEFAULT_TIME_STEP_MODE
        if mode not in TimeStepMode.__members__:
            raise ValueError(f"Provided time step mode is '{mode}'. Available: {list(TimeStepMode.__members__)}.")
        return TimeStepMode[mode]

    def _ReadPositiveNumber(self, settings, name):
        if not settings.Has("time_stepping") or not settings["time_stepping"].Has(name):
            raise ValueError(f'Please provide "{name}" within the "time_stepping" block of "solver_settings"!')
        value = settings["time_stepping"][name].GetDouble()
        if not value > 0.0:
            raise ValueError(f'Provided "{name}" is {value}. It must be positive.')
        return value

    # Attributes (all of them, no exceptions)
    def _DeclareAttributes(self):
        self.mode               = None    # TimeStepMode: "mode" in the JSON
        self.max_cfl            = None    # float: "max_cfl_number" in the JSON
        self.cfl                = None    # float: current CFL, unique for all physics (constant in FIXED_CFL)
        self.dt                 = None    # float: current time step, unique for all physics (constant in FIXED_DT)
        self.n_steps            = None    # int: steps done
        self.start_time         = None    # float
        self.time               = None    # float: current time
        self.end_time           = None    # float
        self.root_model_parts   = None    # dict: Physics -> Kratos root ModelPart (TIME and STEP)
