import subprocess
import os.path


try:
    import sympy
    sympy_available = True
except:
    sympy_available = False
    print("Skipping tests that require sympy")

# import Kratos
import KratosMultiphysics
import KratosMultiphysics.FluidDynamicsApplication
import KratosMultiphysics.kratos_utilities as kratos_utilities

# Import Kratos "wrapper" for unittests
import KratosMultiphysics.KratosUnittest as KratosUnittest

# Import the tests o test_classes to create the suites
from artificial_compressibility_test import ArtificialCompressibilityTest
from buoyancy_test import BuoyancyTest
from couette_flow_test import CouetteFlowTest
from darcy_channel_test import DarcyChannelTest
from embedded_piston_test import EmbeddedPistonTest
from embedded_reservoir_test import EmbeddedReservoirTest
from embedded_reservoir_discontinuous_test import EmbeddedReservoirDiscontinuousTest
from embedded_couette_flow_test import EmbeddedCouetteFlowTest
from embedded_couette_imposed_flow_test import EmbeddedCouetteImposedFlowTest
from embedded_velocity_inlet_emulation_test import EmbeddedVelocityInletEmulationTest
from fluid_element_test import FluidElementTest
from manufactured_solution_test import ManufacturedSolutionTest
from navier_stokes_wall_condition_test import NavierStokesWallConditionTest
from sod_shock_tube_test import SodShockTubeTest
from fluid_analysis_test import FluidAnalysisTest
from adjoint_fluid_test import AdjointFluidTest
from adjoint_vms_element_2d import AdjointVMSElement2D
from adjoint_vms_sensitivity_2d import AdjointVMSSensitivity2D
from adjoint_qsvms_sensitivity_2d import AdjointQSVMSSensitivity2D
from hdf5_io_test import HDF5IOTest
from test_statistics_process import IntegrationPointStatisticsTest
from test_flows_measuring_utility import FlowsMeasuringUtilityTest
from levelset_consistent_nodal_gradient_test import ConsistentLevelsetNodalGradientTest
from adjoint_conditions import TestAdjointMonolithicWallCondition
from test_fluid_auxiliary_utilities import FluidAuxiliaryUtilitiesTest
from test_navier_stokes_compressible_explicit_solver import NavierStokesCompressibleExplicitSolverTest
from two_fluid_mass_conservation_source_test import TwoFluidMassConservationTest
from apply_compressible_navier_stokes_boundary_conditions_process_test import ApplyMachDependentBoundaryConditionsTest
if sympy_available:
    from compressible_navier_stokes_symbolic_generator_formulation_test import CompressibleNavierStokesSymbolicGeneratorFormulationTest
from compressible_slip_wall_process_test import TestCompressibleSlipWallProcess
from compute_pressure_coefficient_process_test import ComputePressureCoefficientProcessTest
from applications.FluidDynamicsApplication.tests.compute_flow_forces_and_moments_process_test import ComputeFlowForcesAndMomentsProcessTest
from test_compute_y_plus_process import ComputeYPlusProcessTest
from test_fluid_computation_processes import FluidComputationProcessesTest
from slip_spurious_tangential_correction_test import SlipSpuriousTangentialCorrectionTest
from apply_wall_law_process_test import ApplyWallLawProcessTest
from test_navier_stokes_fractional_vectorial_convection import NavierStokesFractionalVectorialConvectionTest
from test_sbm_fluid_dirichlet_condition import SbmFluidDirichletConditionTest
from test_cylinder_sbm_geometry import CylinderSbmGeometryTest
from moving_gap_navier_stokes.test_cylinder_forces import CylinderForceValidation
from test_fluid_patch_coupling_condition import FluidPatchCouplingConditionTest
from test_fluid_patch_gap_coupling import FluidPatchGapCouplingTest
from test_moving_fluid_patch_gap import MovingFluidPatchGapTest
from test_time_integrated_qsvms_q1 import TimeIntegratedQSVMSQ1Test
from test_moving_gap_navier_stokes_solver import MovingGapNavierStokesSolverTest
from test_moving_gap_navier_stokes import MovingGapNavierStokesTest
from test_patch_history_transfer import BoundedHistoryTransferTest
from test_two_fluid_interface_time_coupling import TestPhaseSampling, TestTwoFluidInterfaceTimeCoupling
from test_two_fluid_interface_velocity import TestTwoFluidInterfaceVelocity
from test_volume_feedback import TestVolumeFeedback
from test_water_harmonic_extension import TestWaterHarmonicExtension
from test_one_phase_moving_gap import TestOnePhaseMovingGap
from test_one_phase_surface_tension import TestOnePhaseSurfaceTension
from test_convection_predictor import TestConvectionPredictor
from test_accepted_p1_harmonic_history import TestAcceptedP1HarmonicHistory
from test_convection_predictor_sloshing import TestConvectionPredictorSloshing
from test_general_contour_components import TestGeneralContourComponents
from test_general_level_set_overlay import TestGeneralLevelSetOverlay
from test_general_contour_lifecycle import TestGeneralContourLifecycle
from test_general_contour_history import TestGeneralContourHistory
from test_fixed_solid_roundoff_overlay import TestFixedSolidRoundoffOverlay
from test_conditional_redistancing import TestConditionalRedistancing
from test_piecewise_linear_interface_search import TestPiecewiseLinearInterfaceSearch

def AssembleTestSuites():
    ''' Populates the test suites to run.

    Populates the test suites to run. At least, it should populate the suites:
    "small", "nightly" and "all"

    Return
    ------

    suites: A dictionary of suites
        The set of suites with its test_cases added.
    '''
    suites = KratosUnittest.KratosSuites

    # Create a test suite with the selected tests (Small tests):
    smallSuite = suites['small']
    smallSuite.addTests(KratosUnittest.TestLoader().loadTestsFromTestCases([TestConditionalRedistancing]))
    smallSuite.addTests(KratosUnittest.TestLoader().loadTestsFromTestCases([TestGeneralContourComponents]))
    smallSuite.addTests(KratosUnittest.TestLoader().loadTestsFromTestCases([TestGeneralLevelSetOverlay]))
    smallSuite.addTests(KratosUnittest.TestLoader().loadTestsFromTestCases([TestGeneralContourLifecycle]))
    smallSuite.addTests(KratosUnittest.TestLoader().loadTestsFromTestCases([TestGeneralContourHistory]))
    smallSuite.addTests(KratosUnittest.TestLoader().loadTestsFromTestCases([TestPiecewiseLinearInterfaceSearch]))
    smallSuite.addTests(KratosUnittest.TestLoader().loadTestsFromTestCases([TestWaterHarmonicExtension]))
    smallSuite.addTests(KratosUnittest.TestLoader().loadTestsFromTestCases([TestOnePhaseMovingGap]))
    smallSuite.addTests(KratosUnittest.TestLoader().loadTestsFromTestCases([TestOnePhaseSurfaceTension]))
    smallSuite.addTests(KratosUnittest.TestLoader().loadTestsFromTestCases([TestConvectionPredictor]))
    smallSuite.addTests(KratosUnittest.TestLoader().loadTestsFromTestCases([TestAcceptedP1HarmonicHistory]))
    smallSuite.addTests(KratosUnittest.TestLoader().loadTestsFromTestCases([TestTwoFluidInterfaceVelocity, TestVolumeFeedback]))
    smallSuite.addTests(KratosUnittest.TestLoader().loadTestsFromTestCases(
        [TestPhaseSampling, TestTwoFluidInterfaceTimeCoupling]))
    smallSuite.addTest(CouetteFlowTest('testCouetteFlow2DSymbolicStokes'))
    smallSuite.addTest(CouetteFlowTest('testCouetteFlow2DWeaklyCompressibleNavierStokes'))
    smallSuite.addTest(EmbeddedCouetteFlowTest('testEmbeddedCouetteFlowEmbeddedWeaklyCompressibleNavierStokes2D'))
    smallSuite.addTest(EmbeddedCouetteFlowTest('testEmbeddedCouetteFlowEmbeddedWeaklyCompressibleNavierStokes2DSlip'))
    smallSuite.addTest(EmbeddedCouetteFlowTest('testEmbeddedCouetteFlowEmbeddedWeaklyCompressibleNavierStokesDiscontinuous2D'))
    smallSuite.addTest(EmbeddedCouetteImposedFlowTest('testEmbeddedCouetteImposedFlowEmbeddedWeaklyCompressibleNavierStokes2D'))
    smallSuite.addTest(EmbeddedPistonTest('testEmbeddedPiston2D'))
    smallSuite.addTest(EmbeddedReservoirTest('testEmbeddedReservoir2D'))
    smallSuite.addTest(EmbeddedReservoirTest('testEmbeddedSlipReservoir2D'))
    smallSuite.addTest(NavierStokesWallConditionTest('testNavierStokesWallCondition'))
    smallSuite.addTest(FluidAnalysisTest('testSteadyAnalysisSmall'))
    smallSuite.addTests(KratosUnittest.TestLoader().loadTestsFromTestCases([EmbeddedVelocityInletEmulationTest]))
    smallSuite.addTests(KratosUnittest.TestLoader().loadTestsFromTestCases([TestAdjointMonolithicWallCondition]))
    smallSuite.addTests(KratosUnittest.TestLoader().loadTestsFromTestCases([TestAdjointMonolithicWallCondition]))
    smallSuite.addTests(KratosUnittest.TestLoader().loadTestsFromTestCases([ApplyMachDependentBoundaryConditionsTest]))
    #smallSuite.addTest(BuoyancyTest('testBFECC')) # I'm skipping this one, it varies too much between runs JC.
    smallSuite.addTests(KratosUnittest.TestLoader().loadTestsFromTestCases([TestCompressibleSlipWallProcess]))
    smallSuite.addTests(KratosUnittest.TestLoader().loadTestsFromTestCases([ComputePressureCoefficientProcessTest]))
    smallSuite.addTests(KratosUnittest.TestLoader().loadTestsFromTestCases([ComputeFlowForcesAndMomentsProcessTest]))
    smallSuite.addTests(KratosUnittest.TestLoader().loadTestsFromTestCases([ComputeYPlusProcessTest]))
    smallSuite.addTests(KratosUnittest.TestLoader().loadTestsFromTestCases([SlipSpuriousTangentialCorrectionTest]))
    smallSuite.addTests(KratosUnittest.TestLoader().loadTestsFromTestCases([ApplyWallLawProcessTest]))
    smallSuite.addTests(KratosUnittest.TestLoader().loadTestsFromTestCases([SbmFluidDirichletConditionTest]))
    smallSuite.addTests(KratosUnittest.TestLoader().loadTestsFromTestCases([CylinderSbmGeometryTest]))
    smallSuite.addTests(KratosUnittest.TestLoader().loadTestsFromTestCases([FluidPatchCouplingConditionTest]))

    # Create a test suite with the selected tests plus all small tests
    nightSuite = suites['nightly']
    nightSuite.addTests(KratosUnittest.TestLoader().loadTestsFromTestCases([TestFixedSolidRoundoffOverlay]))
    nightSuite.addTests(smallSuite)
    nightSuite.addTests(KratosUnittest.TestLoader().loadTestsFromTestCases([TestConvectionPredictorSloshing]))
    nightSuite.addTests(KratosUnittest.TestLoader().loadTestsFromTestCases([FluidPatchGapCouplingTest]))
    nightSuite.addTests(KratosUnittest.TestLoader().loadTestsFromTestCases([MovingFluidPatchGapTest, BoundedHistoryTransferTest]))
    nightSuite.addTests(KratosUnittest.TestLoader().loadTestsFromTestCases([TimeIntegratedQSVMSQ1Test]))
    nightSuite.addTests(KratosUnittest.TestLoader().loadTestsFromTestCases([MovingGapNavierStokesSolverTest]))
    nightSuite.addTests(KratosUnittest.TestLoader().loadTestsFromTestCases([CylinderForceValidation]))
    nightSuite.addTests(KratosUnittest.TestLoader().loadTestsFromTestCases([MovingGapNavierStokesTest]))
    nightSuite.addTest(ArtificialCompressibilityTest('testArtificialCompressibility'))
    nightSuite.addTest(BuoyancyTest('testEulerian'))
    nightSuite.addTest(BuoyancyTest('testThermalExpansionCoefficient'))
    nightSuite.addTest(DarcyChannelTest('testDarcyDensity'))
    nightSuite.addTest(DarcyChannelTest('testDarcyLinear'))
    nightSuite.addTest(DarcyChannelTest('testDarcyNonLinear'))
    nightSuite.addTest(EmbeddedReservoirTest('testEmbeddedReservoir3D'))
    nightSuite.addTest(EmbeddedReservoirTest('testEmbeddedSlipReservoir3D'))
    nightSuite.addTest(EmbeddedReservoirDiscontinuousTest('testEmbeddedReservoirDiscontinuous3D'))
    nightSuite.addTest(EmbeddedCouetteFlowTest('testEmbeddedCouetteFlowEmbeddedWeaklyCompressibleNavierStokes3D'))
    nightSuite.addTest(EmbeddedCouetteFlowTest('testEmbeddedCouetteFlowEmbeddedWeaklyCompressibleNavierStokes3DSlip'))
    nightSuite.addTest(EmbeddedCouetteFlowTest('testEmbeddedCouetteFlowEmbeddedWeaklyCompressibleNavierStokesDiscontinuous3D'))
    nightSuite.addTest(EmbeddedCouetteImposedFlowTest('testEmbeddedCouetteImposedFlowEmbeddedWeaklyCompressibleNavierStokes3D'))
    nightSuite.addTest(FluidAnalysisTest('testFluidDynamicsAnalysis'))
    nightSuite.addTest(AdjointVMSElement2D('testCalculateSecondDerivativesLHS'))
    nightSuite.addTest(AdjointVMSElement2D('testCalculateFirstDerivativesLHS1'))
    nightSuite.addTest(AdjointVMSElement2D('testCalculateFirstDerivativesLHS2'))
    nightSuite.addTest(AdjointVMSElement2D('testCalculateSensitivityMatrix'))
    nightSuite.addTest(AdjointVMSSensitivity2D('testOneElement'))
    nightSuite.addTest(AdjointQSVMSSensitivity2D('testOneElement'))
    nightSuite.addTest(AdjointVMSSensitivity2D('testTwoElementsSlipSteady'))
    nightSuite.addTest(AdjointVMSSensitivity2D('testTwoElementsSlipBossak'))
    nightSuite.addTest(HDF5IOTest('testInputOutput'))
    nightSuite.addTest(FluidAnalysisTest('testSteadyCavity'))
    nightSuite.addTest(FluidAnalysisTest('testSteadyCylinder'))
    nightSuite.addTest(ConsistentLevelsetNodalGradientTest('testConsistentGradientSquare2D'))
    nightSuite.addTests(KratosUnittest.TestLoader().loadTestsFromTestCases([FluidElementTest]))
    nightSuite.addTests(KratosUnittest.TestLoader().loadTestsFromTestCases([IntegrationPointStatisticsTest]))
    nightSuite.addTests(KratosUnittest.TestLoader().loadTestsFromTestCases([FlowsMeasuringUtilityTest]))
    nightSuite.addTests(KratosUnittest.TestLoader().loadTestsFromTestCases([FluidAuxiliaryUtilitiesTest]))
    nightSuite.addTests(KratosUnittest.TestLoader().loadTestsFromTestCases([TwoFluidMassConservationTest]))
    nightSuite.addTests(KratosUnittest.TestLoader().loadTestsFromTestCases([NavierStokesCompressibleExplicitSolverTest]))
    nightSuite.addTests(KratosUnittest.TestLoader().loadTestsFromTestCases([FluidComputationProcessesTest]))
    nightSuite.addTests(KratosUnittest.TestLoader().loadTestsFromTestCases([NavierStokesFractionalVectorialConvectionTest]))
    nightSuite.addTest(AdjointFluidTest('testCylinder'))

    # For very long tests that should not be in nightly and you can use to validate
    validationSuite = suites['validation']
    validationSuite.addTests(nightSuite)
    validationSuite.addTest(BuoyancyTest('validationEulerian'))
    validationSuite.addTest(AdjointVMSSensitivity2D('testCylinder'))
    validationSuite.addTest(AdjointVMSSensitivity2D('testSteadyCylinder'))
    validationSuite.addTest(AdjointVMSSensitivity2D('testSlipNormCylinder'))
    validationSuite.addTest(AdjointVMSSensitivity2D('testSlipSteadyNormCylinder'))
    validationSuite.addTest(AdjointQSVMSSensitivity2D('testCylinder'))
    validationSuite.addTest(AdjointQSVMSSensitivity2D('testSteadyCylinder'))
    validationSuite.addTest(ManufacturedSolutionTest('testManufacturedSolution'))
    #FIXME: MOVE BACK THE SOD TO NIGHT ONCE WE FIX THE NIGHTLY BUILD ISSUE
    validationSuite.addTest(AdjointFluidTest('testSlipCylinder'))
    validationSuite.addTest(SodShockTubeTest('testSodShockTubeExplicitASGS'))
    validationSuite.addTest(SodShockTubeTest('testSodShockTubeExplicitASGSShockCapturing'))
    validationSuite.addTest(SodShockTubeTest('testSodShockTubeExplicitOSS'))
    validationSuite.addTest(SodShockTubeTest('testSodShockTubeExplicitOSSShockCapturing'))
    if sympy_available:
        validationSuite.addTest(CompressibleNavierStokesSymbolicGeneratorFormulationTest('testSymbolicTriangle'))
        validationSuite.addTest(CompressibleNavierStokesSymbolicGeneratorFormulationTest('testSymbolicTetrahedron'))
        validationSuite.addTest(CompressibleNavierStokesSymbolicGeneratorFormulationTest('testSymbolicQuadrilateral'))

    # Create a test suite that contains all the tests:
    allSuite = suites['all']
    allSuite.addTests(validationSuite)

    return suites

if __name__ == '__main__':
    KratosMultiphysics.Logger.GetDefaultOutput().SetSeverity(
        KratosMultiphysics.Logger.Severity.WARNING)
    KratosUnittest.runTests(AssembleTestSuites())
