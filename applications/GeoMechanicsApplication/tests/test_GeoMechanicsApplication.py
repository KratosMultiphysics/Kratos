import KratosMultiphysics
import KratosMultiphysics.GeoMechanicsApplication

# Import Kratos "wrapper" for unittests
import KratosMultiphysics.KratosUnittest as KratosUnittest

# Import the tests of test_classes to create the suits
from excavation_tests.test_excavation import KratosGeoMechanicsExcavationTests
from test_interface import KratosGeoMechanicsInterfaceTests
from test_reset_totals import KratosGeoMechanicsResetTotalsTests
from test_soft_soil import TestSoftSoil
from nodal_concentrated_element_multi_stage.test_multi_stage_nodal_concentrated_element import KratosGeoMechanicsMultiStageNodalConcentratedElementTests
from test_benchmark_set_1 import KratosGeoMechanicsBenchmarkSet1
from test_benchmark_set_2 import KratosGeoMechanicsBenchmarkSet2
from soil_structure_interactions_tests.test_soil_structure_interactions import KratosGeoMechanicsSoilStructureInteractionTests
from test_water_pressure import KratosGeoMechanicsWaterPressureTests
from test_dynamics import KratosGeoMechanicsDynamicsTests
from test_dynamics_long import KratosGeoMechanicsDynamicsLongTests
from test_elements import KratosGeoMechanicsElementTypeTests
from test_steady_state_groundwater_flow import KratosGeoMechanicsSteadyStateGroundWaterFlowTests
from test_transient_groundwater_flow import KratosGeoMechanicsTransientGroundWaterFlowTests
from test_soil_weight import KratosGeoMechanicsSoilWeightTests
from settlement.test_settlement import KratosGeoMechanicsSettlementTests
from curved_beam_elements_tests.test_curved_beam_elements import KratosGeoMechanicsCurvedBeamElementTests
from absorbing_boundary import KratosGeoMechanicsAbsorbingBoundaryColumnTests
from absorbing_boundary_3D import KratosGeoMechanicsAbsorbingBoundaryColumn3DTests
from elementary_groundwater_flow_tests.test_elementary_groundwater_flow import TestElementaryGroundWaterFlow
from test_sellmeijers_rule import TestSellmeijersRule
from test_sellmeijers_rule_validation import TestSellmeijersRuleValidation
from consecutive_pipe_lines.test_consecutive_pipe_lines import TestConsecutivePipeLines
from test_line_loads import KratosGeoMechanicsLineLoadTests
from test_element_lab import KratosGeoMechanicsLabElementTests
from test_soil_law_theory import KratosGeoMechanicsSoilLawTheoryTests
from test_hardening_soil import KratosGeoMechanicsHardeningSoilStageTests
from test_hardening_soil_small_strain import (
    KratosGeoMechanicsHardeningSoilSmallStrainTests, KratosGeoMechanicsHardeningSoilSmallStrainValidationTests)
from test_hardening_soil_validation import KratosGeoMechanicsHardeningSoilValidationTests
from test_hardening_soil_footing import KratosGeoMechanicsHardeningSoilFootingTests
from cam_clay_tests.test_cam_clay import KratosGeoMechanicsCamClayTests
from parameter_field.test_parameter_field import KratosGeoMechanicsParameterFieldTests
from normal_load_on_1d_element.test_normal_load_on_1d_element import KratosGeoMechanicsNormalLoad1DTests
from k0_procedure_process.test_k0_procedure_process import KratosGeoMechanicsK0ProcedureProcessTests
from test_geomechanics_solver import KratosGeoMechanicsSolverTests
from test_python_bindings import KratosGeoMechanicsPythonBindingsTests
from column_changing_waterlevel_tests.test_column_changing_waterlevel import KratosGeoMechanicsChangingWaterLevelTests
from test_set_multiple_moving_load_process import KratosGeoMechanicsSetMultipleMovingLoadProcessTests
from strain_measures.test_strain_measures import KratosGeoMechanicsStrainMeasureTests
from test_transient_thermal import KratosGeoMechanicsTransientThermalTests
from test_transient_thermal_validation import KratosGeoMechanicsTransientThermalValidationTests
from rotation_with_moving_load.test_rotation_with_moving_load import KratosGeoMechanicsRotationWithMovingLoadTests
from avoid_small_end_step_tests.test_avoid_small_end_step import KratosGeoMechanicsAvoidSmallEndStepPythonRoute, KratosGeoMechanicsAvoidSmallEndStepCppRoute
from reset_positions_on_non_convergence_tests.test_reset_positions_on_non_convergence import KratosGeoMechanicsResetPositionsOnNonConvergencePyRoute, KratosGeoMechanicsResetPositionsOnNonConvergenceCppRoute
from c_phi_reduction_process import KratosGeoMechanicsCPhiReductionProcess
from test_partial_saturation import KratosGeoMechanicsPartialSaturation

from test_conditions import KratosGeoMechanicsConditionTests
from prescribed_derivative.test_prescribed_derivatives import KratosGeoMechanicsPrescribedDerivatives
from dirichlet_u_tests.test_dirichlet_u import KratosGeoMechanicsDirichletUTests
from normal_load_on_hexa_element_tests.test_normal_load_on_hexa_element import KratosGeoMechanicsNormalLoadHexaTests
from pressure_line_element.test_pressure_line_element import KratosGeoMechanicsTransientPressureLineElementTests
from pressure_point_flux_tests.test_pressure_point_flux import KratosGeoMechanicsTransientPressurePointFluxTests
from settlement_workflow import KratosGeoMechanicsSettlementWorkflowCppRoute, KratosGeoMechanicsSettlementWorkflowPyRoute
from compressibility_tests.test_compressibility import KratosGeoMechanicsCompressibilityTests
from fixed_spatial_variation import KratosGeoMechanicsFixedSpatialVariationTests
from integration_node_extrapolation.test_integration_node_extrapolation import KratosGeoMechanicsExtrapolationTests
from truss_backbone_material.test_truss_backbone_mat import KratosGeoMechanicsTrussBackboneMaterialTests
from test_line_interface_elements import KratosGeoMechanicsInterfaceElementTests
from three_dimensional_piping_validation.test_three_dimensional_piping_validation import KratosGeoMechanicsThreeDimensionalPipingValidation
from master_slave_constraints_tests.test_master_slave_constraints import KratosGeoMechanicsMasterSlaveConstraints
from deactivation_with_structural_element_tests.test_deactivation_with_structural_element import KratosGeoMechanicsDeactivationWithStructuralTest
from mohr_coulomb_with_tension_cutoff.test_mohr_coulomb_with_tension_cutoff import KratosGeoMechanicsMohrCoulombWithTensionTests
from single_element_with_mohr_coulomb_tests.test_single_element_with_Mohr_Coulomb import KratosGeoMechanicsSingleElementWithMohrCoulomb
from one_dimensional_consolidation import KratosGeoMechanics1DConsolidation, KratosGeoMechanics1DConsolidationCppRoute
from apply_initial_uniform_stress_field_tests.test_apply_initial_uniform_stress_field import KratosGeoMechanicsApplyInitialUniformStressFieldTests
from dirichlet_release_tests.test_dirichlet_release import KratosGeoMechanicsDirichletReleaseTests
from nodal_hydraulic_head_tests.test_nodal_hydraulic_head import KratosGeoMechanicsHydraulicHeads
from test_set_moving_load_process import KratosGeoMechanicsSetMovingLoadProcessTests
from moving_column_with_fixed_pressure_above_phreatic_line import KratosGeoMechanicsMovingColumnWithFixedPressureAbovePhreaticLine
from test_surface_interface_elements import KratosGeoMechanicsSurfaceInterfaceElementTests
from test_dsettlement_validation import  KratosGeoMechanicsDSettlementValidationTests
from dirichlet_u_constant_tests.test_dirichlet_u_constant import KratosGeoMechanicsDirichletUConstantTests
from interface_prestress import KratosGeoMechanicsInterfacePreStressTests
from upw_interface_tests.test_upw_interface import KratosGeoMechanicsUPwInterfaceTests
from building_pit.test_building_pit import KratosGeoMechanicsBuildingPit
from test_CROW_case import KratosGeoMechanicsCrowValidation
from piecewise_linear_moment_capacity.test_piecewise_linear_moment_capacity import KratosGeoMechanicsPiecewiseLinearMomentCapacityTests
from udsm_serialization_tests.test_udsm_serialization import KratosGeoMechanicsUDSMSerializationTest
from muskat_tests.test_Muskat import KratosGeoMechanicsMuskatTests
from seepage_tests.test_seepage import KratosGeoMechanicsSeepageTests
from grouted_anchor_tests.test_grouted_anchor import KratosGeoMechanicsGroutedAnchorTests
from levee_seepage.test_levee_seepage import KratosGeoMechanicsLeveeSeepageTests
from prestress_tests.test_prestress import KratosGeoMechanicsPrestressTests

def AssembleTestSuites():
    ''' Populates the test suites to run.

    Populates the test suites to run. At least, it should populate the suites:
    "small", "nightly" and "all"

    Return
    ------

    suites: A dictionary of suites
        The set of suites with its test_cases added.
    '''

    # Create an array with the selected tests (Small tests):
    small_test_cases = [
                        KratosGeoMechanicsExcavationTests,
                        KratosGeoMechanicsResetTotalsTests,
                        TestSoftSoil,
                        KratosGeoMechanicsMultiStageNodalConcentratedElementTests,
                        KratosGeoMechanicsSoilStructureInteractionTests,
                        KratosGeoMechanicsWaterPressureTests,
                        KratosGeoMechanicsElementTypeTests,
                        KratosGeoMechanicsSteadyStateGroundWaterFlowTests,
                        KratosGeoMechanicsSoilWeightTests,
                        KratosGeoMechanicsSettlementTests,
                        KratosGeoMechanicsLineLoadTests,
                        KratosGeoMechanicsCurvedBeamElementTests,
                        KratosGeoMechanicsLabElementTests,
                        KratosGeoMechanicsHardeningSoilStageTests,
                        KratosGeoMechanicsHardeningSoilSmallStrainTests,
                        KratosGeoMechanicsCamClayTests,
                        KratosGeoMechanicsSoilLawTheoryTests,
                        KratosGeoMechanicsParameterFieldTests,
                        KratosGeoMechanicsNormalLoad1DTests,
                        KratosGeoMechanicsK0ProcedureProcessTests,
                        KratosGeoMechanicsSolverTests,
                        KratosGeoMechanicsPythonBindingsTests,
                        KratosGeoMechanicsChangingWaterLevelTests,
                        KratosGeoMechanicsStrainMeasureTests,
                        KratosGeoMechanicsSetMultipleMovingLoadProcessTests,
                        KratosGeoMechanicsRotationWithMovingLoadTests,
                        KratosGeoMechanicsConditionTests,
                        KratosGeoMechanicsPrescribedDerivatives,
                        KratosGeoMechanicsDirichletUTests,
                        KratosGeoMechanicsNormalLoadHexaTests,
                        KratosGeoMechanicsCompressibilityTests,
                        KratosGeoMechanicsFixedSpatialVariationTests,
                        KratosGeoMechanicsExtrapolationTests,
                        KratosGeoMechanicsTrussBackboneMaterialTests,
                        KratosGeoMechanicsInterfaceElementTests,
                        KratosGeoMechanicsMasterSlaveConstraints,
                        KratosGeoMechanicsSingleElementWithMohrCoulomb,
                        KratosGeoMechanicsMohrCoulombWithTensionTests,
                        KratosGeoMechanicsApplyInitialUniformStressFieldTests,
                        KratosGeoMechanicsDirichletReleaseTests,
                        KratosGeoMechanicsDeactivationWithStructuralTest,
                        KratosGeoMechanicsHydraulicHeads,
                        KratosGeoMechanicsSetMovingLoadProcessTests,
                        KratosGeoMechanicsSurfaceInterfaceElementTests,
                        KratosGeoMechanicsAvoidSmallEndStepPythonRoute,
                        KratosGeoMechanicsAvoidSmallEndStepCppRoute,
                        KratosGeoMechanicsResetPositionsOnNonConvergencePyRoute,
                        KratosGeoMechanicsResetPositionsOnNonConvergenceCppRoute,
                        KratosGeoMechanicsDirichletUConstantTests,
                        KratosGeoMechanicsInterfacePreStressTests,
                        KratosGeoMechanicsUPwInterfaceTests,
                        KratosGeoMechanicsPiecewiseLinearMomentCapacityTests,
                        KratosGeoMechanicsUDSMSerializationTest,
                        KratosGeoMechanicsMuskatTests,
                        KratosGeoMechanicsSeepageTests,
                        KratosGeoMechanicsGroutedAnchorTests,
                        KratosGeoMechanicsPrestressTests,
                        ]

    night_test_cases = [
                        KratosGeoMechanicsSettlementWorkflowCppRoute,
                        KratosGeoMechanicsSettlementWorkflowPyRoute,
                        KratosGeoMechanicsCPhiReductionProcess,
                        KratosGeoMechanicsInterfaceTests,
                        KratosGeoMechanicsDynamicsTests,
                        KratosGeoMechanicsAbsorbingBoundaryColumnTests,
                        TestSellmeijersRule,
                        TestElementaryGroundWaterFlow,
                        KratosGeoMechanicsTransientThermalTests,
                        KratosGeoMechanicsTransientPressureLineElementTests,
                        KratosGeoMechanicsTransientPressurePointFluxTests,
                        KratosGeoMechanics1DConsolidation,
                        KratosGeoMechanics1DConsolidationCppRoute,
                        KratosGeoMechanicsMovingColumnWithFixedPressureAbovePhreaticLine,
                        ]
    night_test_cases.extend(small_test_cases)

    # Create an array with all long tests only for validations
    valid_test_cases = [
                        KratosGeoMechanicsHardeningSoilValidationTests,
                        KratosGeoMechanicsHardeningSoilSmallStrainValidationTests,
                        KratosGeoMechanicsHardeningSoilFootingTests,
                        KratosGeoMechanicsAbsorbingBoundaryColumn3DTests,
                        TestConsecutivePipeLines,
                        KratosGeoMechanicsBenchmarkSet1,
                        KratosGeoMechanicsBenchmarkSet2,
                        KratosGeoMechanicsTransientGroundWaterFlowTests,
                        TestSellmeijersRuleValidation,
                        KratosGeoMechanicsDynamicsLongTests,
                        KratosGeoMechanicsThreeDimensionalPipingValidation,
                        KratosGeoMechanicsTransientThermalValidationTests,
                        KratosGeoMechanicsDSettlementValidationTests,
                        KratosGeoMechanicsBuildingPit,
                        KratosGeoMechanicsCrowValidation,
                        KratosGeoMechanicsPartialSaturation,
                        KratosGeoMechanicsLeveeSeepageTests,
                        ]

    # Create an array that contains all the tests from every testCase
    # in the list:

    all_test_cases = []
    all_test_cases.extend(night_test_cases)
    all_test_cases.extend(small_test_cases)
    all_test_cases.extend(valid_test_cases)
    suites = KratosUnittest.KratosSuites

    # add the tests to the corresponding suite,
    small_suite = suites['small']
    night_suite = suites['nightly']
    valid_suite = suites['validation']
    all_suite = suites['all']

    small_suite.addTests(KratosUnittest.TestLoader().loadTestsFromTestCases(small_test_cases))
    night_suite.addTests(KratosUnittest.TestLoader().loadTestsFromTestCases(night_test_cases))
    valid_suite.addTests(KratosUnittest.TestLoader().loadTestsFromTestCases(valid_test_cases))
    all_suite.addTests(KratosUnittest.TestLoader().loadTestsFromTestCases(all_test_cases))

    return suites


if __name__ == '__main__':
    KratosMultiphysics.Logger.PrintInfo("Unittests", "\nRunning python tests ...")
    KratosUnittest.runTests(AssembleTestSuites())
    KratosMultiphysics.Logger.PrintInfo("Unittests", "Finished python tests!")
