# Application dependent names and paths
import KratosGeoMechanicsApplication as KratosGeo
import KratosMultiphysics
import KratosMultiphysics.StructuralMechanicsApplication
from KratosMultiphysics import _ImportApplication, python_registry_utilities

KratosGeoMechanicsApplication = KratosGeo.KratosGeoMechanicsApplication

# Solvers and processes import this package as KratosMultiphysics.GeoMechanicsApplication.
# Importing the C++ extension as KratosGeo only binds the module name, so re-export
# the bindings that callers access as GeoMechanicsApplication.<name>.
ProcessUtilities = KratosGeo.ProcessUtilities
CustomWorkflowFactory = KratosGeo.CustomWorkflowFactory
NodeUtilities = KratosGeo.NodeUtilities
DeactivateConditionsOnInactiveElements = (
    KratosGeo.DeactivateConditionsOnInactiveElements
)
ResidualBasedBlockBuilderAndSolverWithMassAndDamping = (
    KratosGeo.ResidualBasedBlockBuilderAndSolverWithMassAndDamping
)
FindNeighbourElementsOfConditionsProcess = (
    KratosGeo.FindNeighbourElementsOfConditionsProcess
)
CreateGeoMechanicsResidualCriterion = KratosGeo.CreateGeoMechanicsResidualCriterion
GeoMechanicsResidualCriteria = KratosGeo.GeoMechanicsResidualCriteria

# Schemes
BackwardEulerQuasistaticPwScheme = KratosGeo.BackwardEulerQuasistaticPwScheme
BackwardEulerQuasistaticUPwScheme = KratosGeo.BackwardEulerQuasistaticUPwScheme
BackwardEulerTScheme = KratosGeo.BackwardEulerTScheme
GeneralizedNewmarkTScheme = KratosGeo.GeneralizedNewmarkTScheme
GeoLoadSteppingScheme = KratosGeo.GeoLoadSteppingScheme
GeoStaticScheme = KratosGeo.GeoStaticScheme
NewmarkDynamicUPwScheme = KratosGeo.NewmarkDynamicUPwScheme
NewmarkQuasistaticDampedUPwScheme = KratosGeo.NewmarkQuasistaticDampedUPwScheme
NewmarkQuasistaticPwScheme = KratosGeo.NewmarkQuasistaticPwScheme
NewmarkQuasistaticUPwScheme = KratosGeo.NewmarkQuasistaticUPwScheme

# Strategies
GeoMechanicsNewtonRaphsonStrategy = KratosGeo.GeoMechanicsNewtonRaphsonStrategy
GeoMechanicsNewtonRaphsonErosionProcessStrategy = (
    KratosGeo.GeoMechanicsNewtonRaphsonErosionProcessStrategy
)
GeoMechanicsQuasiNewtonStrategy = KratosGeo.GeoMechanicsQuasiNewtonStrategy
GeoMechanicsNewtonRaphsonStrategyWithSeepage = KratosGeo.GeoMechanicsNewtonRaphsonStrategyWithSeepage

# Processes
ApplyCPhiReductionProcess = KratosGeo.ApplyCPhiReductionProcess
ApplyExcavationProcess = KratosGeo.ApplyExcavationProcess
ApplyFinalStressesOfPreviousStageToInitialState = (
    KratosGeo.ApplyFinalStressesOfPreviousStageToInitialState
)
ApplyInitialUniformStressField = KratosGeo.ApplyInitialUniformStressField
ApplyK0ProcedureProcess = KratosGeo.ApplyK0ProcedureProcess
ApplyNormalLoadTableProcess = KratosGeo.ApplyNormalLoadTableProcess
ApplyScalarConstraintTableProcess = KratosGeo.ApplyScalarConstraintTableProcess
ApplySeepageBoundaryProcess = KratosGeo.ApplySeepageBoundaryProcess
ApplyVectorConstraintTableProcess = KratosGeo.ApplyVectorConstraintTableProcess
ApplyWriteScalarProcess = KratosGeo.ApplyWriteScalarProcess
CalculateIncrementalMotionProcess = KratosGeo.CalculateIncrementalMotionProcess
CalculateTotalMotionProcess = KratosGeo.CalculateTotalMotionProcess
FindNeighboursOfInterfacesProcess = KratosGeo.FindNeighboursOfInterfacesProcess
GeoExtrapolateIntegrationPointValuesToNodesProcess = (
    KratosGeo.GeoExtrapolateIntegrationPointValuesToNodesProcess
)
SetAbsorbingBoundaryParametersProcess = KratosGeo.SetAbsorbingBoundaryParametersProcess
SetMultipleMovingLoadsProcess = KratosGeo.SetMultipleMovingLoadsProcess
SetParameterFieldProcess = KratosGeo.SetParameterFieldProcess

# Retention laws
VanGenuchtenLaw = KratosGeo.VanGenuchtenLaw
SaturatedBelowPhreaticLevelLaw = KratosGeo.SaturatedBelowPhreaticLevelLaw
SaturatedLaw = KratosGeo.SaturatedLaw
RetentionLawParameters = KratosGeo.RetentionLawParameters
RetentionLaw = KratosGeo.RetentionLaw

# Callback functions
KratosExecuteCallBackFunctions = KratosGeo.KratosExecuteCallBackFunctions
KratosExecuteCriticalHeadInfo = KratosGeo.KratosExecuteCriticalHeadInfo

# Constants - Variables
VELOCITY_COEFFICIENT = KratosGeo.VELOCITY_COEFFICIENT
TOTAL_DISPLACEMENT = KratosGeo.TOTAL_DISPLACEMENT
TOTAL_ROTATION = KratosGeo.TOTAL_ROTATION
INCREMENTAL_DISPLACEMENT = KratosGeo.INCREMENTAL_DISPLACEMENT
INCREMENTAL_ROTATION = KratosGeo.INCREMENTAL_ROTATION
GEO_RELATIVE_DISPLACEMENT_VECTOR = KratosGeo.GEO_RELATIVE_DISPLACEMENT_VECTOR
GEO_EFFECTIVE_TRACTION_VECTOR = KratosGeo.GEO_EFFECTIVE_TRACTION_VECTOR
TIME_UNIT_CONVERTER = KratosGeo.TIME_UNIT_CONVERTER
AIR_HUMIDITY = KratosGeo.AIR_HUMIDITY
AIR_TEMPERATURE = KratosGeo.AIR_TEMPERATURE
DT_PRESSURE_COEFFICIENT = KratosGeo.DT_PRESSURE_COEFFICIENT
DT_TEMPERATURE = KratosGeo.DT_TEMPERATURE
DT_TEMPERATURE_COEFFICIENT = KratosGeo.DT_TEMPERATURE_COEFFICIENT
DT_WATER_PRESSURE = KratosGeo.DT_WATER_PRESSURE
EFFECTIVE_SATURATION = KratosGeo.EFFECTIVE_SATURATION
FLUID_FLUX_VECTOR = KratosGeo.FLUID_FLUX_VECTOR
GEO_PLASTICITY_STATUS = KratosGeo.GEO_PLASTICITY_STATUS
GEO_COHESION = KratosGeo.GEO_COHESION
GEO_FRICTION_ANGLE = KratosGeo.GEO_FRICTION_ANGLE
GEO_DILATANCY_ANGLE = KratosGeo.GEO_DILATANCY_ANGLE
GEO_TENSILE_STRENGTH = KratosGeo.GEO_TENSILE_STRENGTH
GEO_PRESSURE_REFERENCE = KratosGeo.GEO_PRESSURE_REFERENCE
GEO_STRESS_DEPENDENCY_EXPONENT = KratosGeo.GEO_STRESS_DEPENDENCY_EXPONENT
GEO_MAXIMUM_MINOR_PRINCIPAL_STRESS = (
    KratosGeo.GEO_MAXIMUM_MINOR_PRINCIPAL_STRESS
)
GEO_PRECONSOLIDATION_STRESS = KratosGeo.GEO_PRECONSOLIDATION_STRESS
K0_NC = KratosGeo.K0_NC
POISSON_UNLOADING_RELOADING = KratosGeo.POISSON_UNLOADING_RELOADING
STATE_VARIABLES = KratosGeo.STATE_VARIABLES
GEO_HS_E50_REF = KratosGeo.GEO_HS_E50_REF
GEO_HS_EOED_REF = KratosGeo.GEO_HS_EOED_REF
GEO_HS_EUR_REF = KratosGeo.GEO_HS_EUR_REF
GEO_HS_G0_REF = KratosGeo.GEO_HS_G0_REF
GEO_HS_GAMMA_0_7 = KratosGeo.GEO_HS_GAMMA_0_7
GEO_HS_FAILURE_RATIO = KratosGeo.GEO_HS_FAILURE_RATIO
GEO_HS_INITIAL_VOID_RATIO = KratosGeo.GEO_HS_INITIAL_VOID_RATIO
GEO_HS_CRITICAL_VOID_RATIO = KratosGeo.GEO_HS_CRITICAL_VOID_RATIO
HYDRAULIC_DISCHARGE = KratosGeo.HYDRAULIC_DISCHARGE
HYDRAULIC_HEAD = KratosGeo.HYDRAULIC_HEAD
LOCAL_STRESS_VECTOR = KratosGeo.LOCAL_STRESS_VECTOR
NODAL_WATER_FLOW_RATE = KratosGeo.NODAL_WATER_FLOW_RATE
NORMAL_FLUID_FLUX = KratosGeo.NORMAL_FLUID_FLUX
NORMAL_HEAT_FLUX = KratosGeo.NORMAL_HEAT_FLUX
PERMEABILITY_MATRIX = KratosGeo.PERMEABILITY_MATRIX
PRECIPITATION = KratosGeo.PRECIPITATION
PIPE_ELEMENT_LENGTH = KratosGeo.PIPE_ELEMENT_LENGTH
PIPE_ACTIVE = KratosGeo.PIPE_ACTIVE
IS_CONVERGED = KratosGeo.IS_CONVERGED
SOLAR_RADIATION = KratosGeo.SOLAR_RADIATION
TOTAL_STRESS_TENSOR = KratosGeo.TOTAL_STRESS_TENSOR
TOTAL_DISPLACEMENT_Y = KratosGeo.TOTAL_DISPLACEMENT_Y
UMAT_PARAMETERS = KratosGeo.UMAT_PARAMETERS
WIND_SPEED = KratosGeo.WIND_SPEED
RETENTION_LAW = KratosGeo.RETENTION_LAW
OCR = KratosGeo.OCR
POP = KratosGeo.POP
K0_NC = KratosGeo.K0_NC
K0_MAIN_DIRECTION = KratosGeo.K0_MAIN_DIRECTION
GEO_MAX_NUMBER_OF_SUB_STEPS = KratosGeo.GEO_MAX_NUMBER_OF_SUB_STEPS
GEO_COHESION = KratosGeo.GEO_COHESION
GEO_FRICTION_ANGLE = KratosGeo.GEO_FRICTION_ANGLE
GEO_DILATANCY_ANGLE = KratosGeo.GEO_DILATANCY_ANGLE
GEO_COMPRESSION_CAP_SIZE = KratosGeo.GEO_COMPRESSION_CAP_SIZE
GEO_PRECONSOLIDATION_STRESS = KratosGeo.GEO_PRECONSOLIDATION_STRESS
GEO_MODIFIED_COMPRESSION_INDEX = KratosGeo.GEO_MODIFIED_COMPRESSION_INDEX
GEO_MODIFIED_SWELLING_INDEX = KratosGeo.GEO_MODIFIED_SWELLING_INDEX
GEO_MODIFIED_CREEP_INDEX = KratosGeo.GEO_MODIFIED_CREEP_INDEX
GEO_CREEP_REFERENCE_TIME = KratosGeo.GEO_CREEP_REFERENCE_TIME
GEO_EQUIVALENT_PRECONSOLIDATION_PRESSURE = KratosGeo.GEO_EQUIVALENT_PRECONSOLIDATION_PRESSURE
GEO_VOLUMETRIC_CAP_STRAIN = KratosGeo.GEO_VOLUMETRIC_CAP_STRAIN
GEO_VOLUMETRIC_CREEP_STRAIN = KratosGeo.GEO_VOLUMETRIC_CREEP_STRAIN
GEO_CREEP_TIME = KratosGeo.GEO_CREEP_TIME
GEO_PRECONSOLIDATION_STRESS = KratosGeo.GEO_PRECONSOLIDATION_STRESS
STATE_VARIABLES = KratosGeo.STATE_VARIABLES
GEO_MAX_NUMBER_OF_SUB_STEPS = KratosGeo.GEO_MAX_NUMBER_OF_SUB_STEPS

# Try to import component variables from the base C++ module
_component_vars = [
    "TOTAL_DISPLACEMENT_X",
    "TOTAL_DISPLACEMENT_Z",
    "TOTAL_ROTATION_X",
    "TOTAL_ROTATION_Y",
    "TOTAL_ROTATION_Z",
    "INCREMENTAL_DISPLACEMENT_X",
    "INCREMENTAL_DISPLACEMENT_Y",
    "INCREMENTAL_DISPLACEMENT_Z",
    "INCREMENTAL_ROTATION_X",
    "INCREMENTAL_ROTATION_Y",
    "INCREMENTAL_ROTATION_Z",
]

for _var in _component_vars:
    if hasattr(KratosGeo, _var):
        globals()[_var] = getattr(KratosGeo, _var)

application = KratosGeoMechanicsApplication()
application_name = "KratosGeoMechanicsApplication"

_ImportApplication(application, application_name)

if not KratosMultiphysics.Registry.HasItem(
    "Stages.KratosMultiphysics.GeoMechanicsApplication.GeoMechanicsAnalysis"
):
    from . import python_registry_lists

    python_registry_utilities.RegisterAll(
        "KratosMultiphysics.GeoMechanicsApplication", python_registry_lists
    )
