r'''
StabilizerBase: the common structure of the stabilizer of every physics

A stabilizer acts on the convective term (RK stages) and, if the physics has one, on the projection step.
Each stabilizer computes its own tau, with the information its solver gives, and applies tau_factor.

Life cycle (the solver of the physics calls them):
    once         ReadParameters (base constructor) -> its information -> Initialize: Allocate -> InitializeOperators
    every step   ComputeTau -> ComputeStepProjections
    every stage  StabilizeConvectiveTerm
    projection   StabilizeProjectionStep
The common operations (L2 projections onto V_h) are in StabilizerUtils.

JSON ("solver_settings" / "physics" / <PHYSICS> / "stabilization_settings"):
    "type" : "VMS", "tau_factor" : 1.0 (0 switches it off), "c_1" : 4.0, "c_2" : 2.0
'''
import KratosMultiphysics as KM

# Note: import path to be fixed once the location of the package is decided
from stabilizer.stabilizer_definition import DEFAULT_STABILIZATION_SETTINGS, StabilizationType
from stabilizer.stabilizer_utils import StabilizerUtils


class StabilizerBase():

    def __init__(self, settings, mesh, utilities):
        # mesh: PhysicsMesh (device)
        #This emulates the design of c++(a priori we know which attributes the class has)
        self._DeclareAttributes()

        self.mesh               = mesh
        self.utilities          = utilities
        self.stabilizer_utils   = StabilizerUtils(mesh, utilities)

        self.ReadParameters(settings)

    def Initialize(self):
        # The stabilizer calls it at the end of its constructor, once its particular information is set
        #override
        self.Allocate()#Allocate soace for arrays later used.

        #override
        #Create statuc matirces to avoid recomputations
        self.InitializeOperators()

    #------------------------ The stabilizer overrides them ------------------------#
    def GetDefaultParameters(self):
        # The stabilizer adds its own keys to these
        return KM.Parameters(DEFAULT_STABILIZATION_SETTINGS)

    def ReadParameters(self, settings):
        # Common keys; the stabilizer reads its own after super().ReadParameters(settings)
        settings.ValidateAndAssignDefaults(self.GetDefaultParameters())
        self.type           = self._ReadType(settings)
        self.tau_factor     = self._ReadTauFactor(settings)
        self.c_1, self.c_2  = self._ReadConstants(settings)

    def Allocate(self):
        # Slots of its variables; the stabilizer adds its own after super().Allocate()
        self.tau            = self.utilities.AllocateFloatArray(self.mesh.connectivity.shape[0])

    def InitializeOperators(self):
        # Once: its static matrices (e.g. thermal K_oss)
        pass
    
    #Every stabilizer solver requires a Tau factor which stabilizes a defined phenomen
    def ComputeTau(self, dt, *information):
        # Every step: tau_factor tau_e, with the information of its solver. Constant tau: once, in InitializeOperators
        pass

    def ComputeStepProjections(self, *state):
        # Every step, after ComputeTau: projections frozen during the step (e.g. fluid Pi_conv(u^n))
        pass

    def StabilizeConvectiveTerm(self, rhs, *state):
        # Every RK stage: accumulates into rhs (without M^{-1})
        pass

    def StabilizeProjectionStep(self, matrix_coefficients, rhs, *state):
        # After the stages: adds to the elemental coefficients of the projection matrix and accumulates into its rhs
        pass

    #------------------------ Common ------------------------#
    def _ReadType(self, settings):
        stabilization_type = settings["type"].GetString()
        if stabilization_type not in StabilizationType.__members__:
            raise ValueError(f"Provided stabilization type is '{stabilization_type}'. Available: {list(StabilizationType.__members__)}.")
        return StabilizationType[stabilization_type]

    def _ReadTauFactor(self, settings):
        tau_factor = settings["tau_factor"].GetDouble()
        if tau_factor < 0.0:
            raise ValueError(f"Provided 'tau_factor' is {tau_factor}. It must be non-negative.")
        return tau_factor

    def _ReadConstants(self, settings):
        c_1, c_2 = settings["c_1"].GetDouble(), settings["c_2"].GetDouble()
        if c_1 <= 0.0 or c_2 <= 0.0:
            raise ValueError(f"Provided stabilization constants are c_1 = {c_1} and c_2 = {c_2}. Both must be positive.")
        return c_1, c_2

    # Attributes (all of them, no exceptions)
    def _DeclareAttributes(self):
        self.mesh               = None    # PhysicsMesh (device)
        self.utilities          = None    # ComputationalUtilities
        self.stabilizer_utils   = None    # StabilizerUtils: L2 projections onto V_h
        self.type               = None    # StabilizationType
        self.tau_factor         = None    # float: tau = tau_factor tau_e (0 switches it off)
        self.c_1                = None    # float: diffusive constant of tau
        self.c_2                = None    # float: convective constant of tau
        self.tau                = None    # device (n_el,): tau of the step
