r'''
ExplicitRungeKutta: the unique time integrator of the simulation, \partial_t \phi = RHS(\phi)

It advances every explicit variable of every physics: loop over the physics, then over its explicit variables.
The explicit variables are the EXPLICIT ones of problem_variables.py. The IMPLICIT ones (e.g. PRESSURE) are never
touched here: the application solves them (projection).

Buffers of each variable (owned by the DataContainer):
    BASE := phi^n
    OLD  := phi^s
    NEW  := phi^{s+1}
    RHS  := RHS(phi^s), already multiplied by M^{-1}. It is set to zero after every stage

Use:
    for stage in range(time_integrator.GetNumberOfStages()):
        phi = time_integrator.GetStageState(physics, variable, stage)
        ...accumulate RHS(phi) into the RHS buffer, for every physics and explicit variable...
        time_integrator.IntegrateSubStep(stage, dt)
    ...projection of the application (if any), on the NEW buffer...
    time_integrator.FinalizeStep()
'''
# Note: import path to be fixed once the location of the package is decided
from utilities_operations.computational_definition import Device
from problem_variables import Buffer, VariableType, PHYSICS_VARIABLES
from time_manager.time_integrator_definition import PRESSURE_FACTOR, SHU_OSHER


class ExplicitRungeKutta():

    def __init__(self, scheme, physics_list, data, utilities):
        #This emulates the design of c++(a priori we know which attributes the class has)
        self._DeclareAttributes()

        self.coefficients       = SHU_OSHER[scheme]
        self.pressure_factor    = PRESSURE_FACTOR[scheme]
        self.stage_times        = self._ComputeStageTimes()
        self.explicit_variables = self._CollectExplicitVariables(physics_list)
        self.data               = data
        self.kernel             = self._CreateIntegrationKernel(utilities)

    def GetNumberOfStages(self):
        return len(self.coefficients)

    def InterpolateInStage(self, stage, value_n, value_n1):
        # Value at the time of phi^{s+1} (the result of IntegrateSubStep(stage)), linear between t^n and t^{n+1}
        c = self.stage_times[stage]
        return (1.0 - c) * value_n + c * value_n1

    def GetStageState(self, physics, variable, stage):
        # phi^s, where the RHS is evaluated: phi^n first, then the result of the previous stage
        return self.data.GetVariableData(physics, variable, Buffer.BASE if stage == 0 else Buffer.NEW)

    def IntegrateSubStep(self, stage, dt):
        # Call it once per stage, when the RHS of every physics is computed: all the variables advance together
        for physics, variables in self.explicit_variables.items():
            for variable in variables:
                self._IntegrateVariable(physics, variable, stage, dt)

    def FinalizeStep(self):
        # phi^{n+1} becomes the base state of the next step (no copy)
        for physics, variables in self.explicit_variables.items():
            for variable in variables:
                self.data.SwapBuffers(physics, variable, Buffer.BASE, Buffer.NEW)

    def _IntegrateVariable(self, physics, variable, stage, dt):
        a, w = self.coefficients[stage]
        if stage > 0:
            self.data.SwapBuffers(physics, variable, Buffer.OLD, Buffer.NEW)    # phi^s <- phi^{s+1} (no copy)

        phi_base    = self.data.GetVariableData(physics, variable, Buffer.BASE)
        phi_state   = phi_base if stage == 0 else self.data.GetVariableData(physics, variable, Buffer.OLD)
        phi_new     = self.data.GetVariableData(physics, variable, Buffer.NEW)
        rhs         = self.data.GetVariableData(physics, variable, Buffer.RHS)
        real        = phi_base.dtype.type    # the coefficients in the float size of the JSON
        self.kernel(phi_base, phi_state, real(a), real(w), real(w * dt), phi_new, rhs)

    def _ComputeStageTimes(self):
        # (t - t^n)/dt of phi^{s+1}: c_{s+1} = w_s (c_s + 1), c_0 = 0 (SSPRK3: 1, 1/2, 1)
        stage_times, c = [], 0.0
        for _, w in self.coefficients:
            c = w * (c + 1.0)
            stage_times.append(c)
        return tuple(stage_times)

    def _CollectExplicitVariables(self, physics_list):
        explicit_variables = {}
        for physics in physics_list:
            explicit_variables[physics] = [declaration.kratos_variable for declaration in PHYSICS_VARIABLES[physics]
                                           if declaration.role == VariableType.EXPLICIT]
        return explicit_variables

    def _CreateIntegrationKernel(self, utilities):
        # One pass over the arrays: phi_new = a phi_base + w phi_state + delta_t rhs; rhs = 0
        if utilities.device == Device.GPU:
            return utilities.xp.ElementwiseKernel(
                "T phi_base, T phi_state, T a, T w, T delta_t",
                "T phi_new, T rhs",
                "phi_new = a * phi_base + w * phi_state + delta_t * rhs; rhs = 0",
                "rk_integration_kernel")
        return self._IntegrateOnHost

    def _IntegrateOnHost(self, phi_base, phi_state, a, w, delta_t, phi_new, rhs):
        phi_new[...] = a * phi_base + w * phi_state + delta_t * rhs
        rhs.fill(0)

    # Attributes (all of them, no exceptions)
    def _DeclareAttributes(self):
        self.coefficients       = None    # tuple: (a, w) of every stage
        self.pressure_factor    = None    # float: sum_i b_i c_i, used by the projection
        self.stage_times        = None    # tuple: (t - t^n)/dt of phi^{s+1}, one per stage
        self.explicit_variables = None    # dict: Physics -> list of its explicit Kratos variables
        self.data               = None    # DataContainer: owner of the buffers
        self.kernel             = None    # callable: GPU kernel or NumPy function
