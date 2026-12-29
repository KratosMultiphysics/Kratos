import math
import json
import os
import tempfile

import KratosMultiphysics as KM
import KratosMultiphysics.PoromechanicsApplication as KratosPoro
import KratosMultiphysics.KratosUnittest as KratosUnittest

from KratosMultiphysics.DamApplication.dam_analysis import DamAnalysis

_FIXTURE_DIR = "uplift_coupling"
_BASE_NODE_IDS = (1, 2, 3, 4, 5)
_FIXED_NODE_IDS = (101, 102, 103, 104, 105)
_JOINT_ELEMENT_IDS = (201, 202, 203, 204)

# Reference loads of the fixture.
_TOP_LOAD = 1000.0      # per unit length, downward
_WATER_LOAD = 1000.0    # per unit length, downstream
_WATER_LEVEL = 0.2      # specific weight 10000 -> p0 = 2000 Pa
_SPECIFIC_WEIGHT = 10000.0
_LENGTH = 4.0


def _WriteTwoRegionModel(file_name):
    """Write two disconnected 4x2 dam blocks with independent joints.

    Region A is at y in [0, 2]; region B is at y in [5, 7] so both keep the
    same local upstream x=0 used by the fixture. Each block has its own joint
    element group (JointA/JointB) and its own uplift line group.
    """
    lines = []

    def add(text=""):
        lines.append(text)

    add("Begin ModelPartData")
    add("End ModelPartData")
    add("Begin Properties 0")
    add("End Properties")
    add("Begin Properties 1")
    add("DENSITY 0.0")
    add("YOUNG_MODULUS 1.0e7")
    add("POISSON_RATIO 0.0")
    add("CONSTITUTIVE_LAW_NAME LinearElasticPlaneStrain2DLaw")
    add("End Properties")
    add("Begin Properties 2")
    add("NORMAL_STIFFNESS 3.0e5")
    add("SHEAR_STIFFNESS 3.0e5")
    add("PENALTY_STIFFNESS 1.0e6")
    add("INITIAL_JOINT_WIDTH 0.0")
    add("THICKNESS 1.0")
    add("CONSTITUTIVE_LAW_NAME ElasticCohesive2DLaw")
    add("End Properties")

    add("Begin Nodes")
    for y_offset, base, fixed_base in [(0.0, 1, 101), (5.0, 21, 201)]:
        for row in range(3):
            for column in range(5):
                node_id = base + row * 5 + column
                add("{} {:.10f} {:.10f} 0.0".format(
                    node_id, float(column), y_offset + row))
        for column in range(5):
            add("{} {:.10f} {:.10f} 0.0".format(
                fixed_base + column, float(column), y_offset))
    add("End Nodes")

    add("Begin Elements SmallDisplacementThermoMechanicElement2D4N // Dam")
    for base, element_base in [(1, 1), (21, 11)]:
        for row in range(2):
            for column in range(4):
                n1 = base + row * 5 + column
                add("{} 1 {} {} {} {}".format(
                    element_base + row * 4 + column, n1, n1 + 1, n1 + 6, n1 + 5))
    add("End Elements")

    add("Begin Elements SmallDisplacementInterfaceElement2D4N // Joint")
    for base, fixed_base, element_base in [(1, 101, 21), (21, 201, 31)]:
        for column in range(4):
            add("{} 2 {} {} {} {}".format(
                element_base + column, fixed_base + column,
                fixed_base + column + 1, base + column + 1, base + column))
    add("End Elements")

    add("Begin Conditions LineLoadCondition2D2N // Uplift")
    for base, condition_base in [(1, 501), (21, 511)]:
        for column in range(4):
            add("{} 0 {} {}".format(
                condition_base + column, base + column + 1, base + column))
    add("End Conditions")

    add("Begin Conditions LineLoadCondition2D2N // Top load")
    for top_base, condition_base in [(11, 301), (31, 311)]:
        for column in range(4):
            add("{} 0 {} {}".format(
                condition_base + column, top_base + column, top_base + column + 1))
    add("End Conditions")

    add("Begin Conditions LineLoadCondition2D2N // Upstream water load")
    for base, condition_base in [(1, 401), (21, 411)]:
        add("{} 0 {} {}".format(condition_base, base, base + 5))
        add("{} 0 {} {}".format(condition_base + 1, base + 5, base + 10))
    add("End Conditions")

    add("Begin SubModelPart Parts_Dam")
    add("Begin SubModelPartNodes")
    lines.extend(str(node) for node in list(range(1, 16)) + list(range(21, 36)))
    add("End SubModelPartNodes")
    add("Begin SubModelPartElements")
    lines.extend(str(element) for element in list(range(1, 9)) + list(range(11, 19)))
    add("End SubModelPartElements")
    add("End SubModelPart")

    for name, nodes, elements in [
            ("Parts_JointA", list(range(1, 6)) + list(range(101, 106)),
             list(range(21, 25))),
            ("Parts_JointB", list(range(21, 26)) + list(range(201, 206)),
             list(range(31, 35)))]:
        add("Begin SubModelPart " + name)
        add("Begin SubModelPartNodes")
        lines.extend(str(node) for node in nodes)
        add("End SubModelPartNodes")
        add("Begin SubModelPartElements")
        lines.extend(str(element) for element in elements)
        add("End SubModelPartElements")
        add("End SubModelPart")

    sub_model_parts = [
        ("DISPLACEMENT_Fixed", list(range(101, 106)) + list(range(201, 206)), []),
        ("StraightUpliftLinePressure2D_A", list(range(1, 6)),
         list(range(501, 505))),
        ("StraightUpliftLinePressure2D_B", list(range(21, 26)),
         list(range(511, 515))),
        ("LineLoad2D_TopLoad", list(range(11, 16)) + list(range(31, 36)),
         list(range(301, 305)) + list(range(311, 315))),
        ("LineLoad2D_WaterLoad", [1, 6, 11, 21, 26, 31],
         [401, 402, 411, 412]),
    ]
    for name, nodes, conditions in sub_model_parts:
        add("Begin SubModelPart " + name)
        add("Begin SubModelPartNodes")
        lines.extend(str(node) for node in nodes)
        add("End SubModelPartNodes")
        if conditions:
            add("Begin SubModelPartConditions")
            lines.extend(str(condition) for condition in conditions)
            add("End SubModelPartConditions")
        add("End SubModelPart")

    with open(file_name, "w") as mdpa_file:
        mdpa_file.write("\n".join(lines) + "\n")


class _RecordingDamAnalysis(DamAnalysis):
    """DamAnalysis that keeps the converged coupled state of every step."""

    def __init__(self, model, project_parameters):
        self.coupled_history = []
        super().__init__(model, project_parameters)

    def _SolveWithUpliftCoupling(self):
        super()._SolveWithUpliftCoupling()
        self.coupled_history.append(self._CoupledState())

    def _CoupledState(self):
        model_part = self.main_model_part
        base_nodes = sorted(
            [node for node in model_part.Nodes if node.Id in _BASE_NODE_IDS],
            key=lambda node: node.Id)
        fixed_nodes = sorted(
            [node for node in model_part.Nodes if node.Id in _FIXED_NODE_IDS],
            key=lambda node: node.Id)
        openings = []
        for element_id in _JOINT_ELEMENT_IDS:
            openings.extend(model_part.GetElement(element_id).CalculateOnIntegrationPoints(
                KratosPoro.JOINT_WIDTH, model_part.ProcessInfo))

        process = (self.uplift_coupling_data[0]["process"]
                   if self.uplift_coupling_data else None)
        return {
            "time": model_part.ProcessInfo[KM.TIME],
            "pressures": [node.GetSolutionStepValue(KM.POSITIVE_FACE_PRESSURE)
                          for node in base_nodes],
            "openings": openings,
            "x": [node.X for node in base_nodes],
            "front": process.GetJointPosition() if process is not None else None,
            "iterations": self.GetLastUpliftCouplingIterations(),
            "reaction_y": sum(
                node.GetSolutionStepValue(KM.REACTION)[1] for node in fixed_nodes),
        }


class _ThermalSolverProxy:
    """Counts thermal solves while delegating everything to the real strategy."""

    def __init__(self, strategy, owner):
        self._strategy = strategy
        self._owner = owner

    def Solve(self):
        self._owner.thermal_solve_count += 1
        return self._strategy.Solve()

    def __getattr__(self, name):
        return getattr(self._strategy, name)


class _ThermalCountingAnalysis(_RecordingDamAnalysis):
    """Thermo-mechanical analysis that counts thermal solves."""

    def Initialize(self):
        super().Initialize()
        self.thermal_solve_count = 0
        self.solver.Thermal_Solver = _ThermalSolverProxy(
            self.solver.Thermal_Solver, self)


class _ControlledProcessInfo:
    def __init__(self, time, delta_time):
        self._values = {
            KM.TIME: time,
            KM.DELTA_TIME: delta_time,
        }

    def __getitem__(self, key):
        return self._values[key]


class _ControlledModelPart:
    def __init__(self, time, delta_time):
        self.ProcessInfo = _ControlledProcessInfo(time, delta_time)


class _ControlledMechanicalStrategy:
    """Minimal Python strategy double for coupling controller tests."""

    def __init__(self, outcomes, time=2.0, delta_time=0.5):
        self._outcomes = list(outcomes)
        self._model_part = _ControlledModelPart(time, delta_time)
        self.events = []
        self.solve_calls = 0
        self.finalize_calls = 0

    def GetModelPart(self):
        return self._model_part

    def InitializeSolutionStep(self):
        self.events.append("InitializeSolutionStep")

    def Predict(self):
        self.events.append("Predict")

    def SolveSolutionStep(self):
        self.events.append("SolveSolutionStep")
        self.solve_calls += 1
        if not self._outcomes:
            raise RuntimeError("No controlled mechanical outcome left")
        return self._outcomes.pop(0)

    def FinalizeSolutionStep(self):
        self.events.append("FinalizeSolutionStep")
        self.finalize_calls += 1


class TestDamUpliftCoupling(KratosUnittest.TestCase):
    """Hydro-mechanical coupling between joint opening and uplift pressure.

    The fixture is a 2D dam block resting on a horizontal elastic joint. The
    top load compresses the joint, the upstream line load bends the dam and the
    uplift pressure acts on the joint. The pressure depends on the open length,
    which in turn depends on the pressure: the coupled fixed point must be
    solved iteratively. A one-way (single) update gives a different solution.
    """

    # ------------------------------------------------------------------
    # Fixture helpers
    # ------------------------------------------------------------------

    @staticmethod
    def _LoadParameters(file_name="ProjectParameters.json"):
        fixture = os.path.join(
            os.path.dirname(os.path.abspath(__file__)), _FIXTURE_DIR,
            file_name)
        with open(fixture) as parameter_file:
            return KM.Parameters(parameter_file.read())

    @staticmethod
    def _ConditionLoadEntry(parameters, part_name):
        for i in range(parameters["loads_process_list"].size()):
            process = parameters["loads_process_list"][i]
            if part_name in process["Parameters"]["model_part_name"].GetString():
                return process["Parameters"]
        raise RuntimeError("No load process found for '{}'".format(part_name))

    def _SetConditionLoad(self, parameters, part_name, modulus):
        self._ConditionLoadEntry(parameters, part_name)["modulus"].SetDouble(modulus)

    def _SetConditionLoadExpression(self, parameters, part_name, expression):
        values = self._ConditionLoadEntry(parameters, part_name)
        values.RemoveValue("modulus")
        values.AddEmptyValue("modulus").SetString(expression)

    def _SetWaterLevel(self, parameters, level):
        for i in range(parameters["loads_process_list"].size()):
            process = parameters["loads_process_list"][i]
            if "Uplift" in process["process_name"].GetString():
                process["Parameters"]["Water_level"].SetDouble(level)
                return
        raise RuntimeError("No uplift process found")

    def _SetCouplingSetting(self, parameters, name, value):
        for i in range(parameters["loads_process_list"].size()):
            process = parameters["loads_process_list"][i]
            if "Uplift" not in process["process_name"].GetString():
                continue
            coupling = process["Parameters"]["hydro_mechanical_coupling"]
            if not coupling.Has(name):
                coupling.AddEmptyValue(name)
            if isinstance(value, bool):
                coupling[name].SetBool(value)
            elif isinstance(value, int):
                coupling[name].SetInt(value)
            elif isinstance(value, str):
                coupling[name].SetString(value)
            else:
                coupling[name].SetDouble(value)
            return
        raise RuntimeError("No uplift process found")

    def _RemoveCouplingBlock(self, parameters):
        for i in range(parameters["loads_process_list"].size()):
            process = parameters["loads_process_list"][i]
            if "Uplift" not in process["process_name"].GetString():
                continue
            if process["Parameters"].Has("hydro_mechanical_coupling"):
                process["Parameters"].RemoveValue(
                    "hydro_mechanical_coupling")
            return
        raise RuntimeError("No uplift process found")

    def _Run(self, parameters, analysis_class=DamAnalysis):
        model = KM.Model()
        analysis = analysis_class(model, parameters)
        analysis.Run()
        return analysis

    def _BaselineParameters(self):
        parameters = self._LoadParameters()
        self._SetConditionLoad(parameters, "TopLoad", _TOP_LOAD)
        self._SetConditionLoad(parameters, "WaterLoad", _WATER_LOAD)
        self._SetWaterLevel(parameters, _WATER_LEVEL)
        return parameters

    # ------------------------------------------------------------------
    # Result helpers
    # ------------------------------------------------------------------

    @staticmethod
    def _Resultant(state):
        return sum(
            0.5 * (state["x"][i + 1] - state["x"][i]) *
            (state["pressures"][i + 1] + state["pressures"][i])
            for i in range(len(state["x"]) - 1))

    def _AssertAnalysisConsistent(self, analysis, expected_front,
                                  pressure_delta=1.0e-10):
        """The stored pressure must be the one produced by the final opening."""
        process = analysis.uplift_coupling_data[0]["process"]
        model_part = analysis.main_model_part
        before = {node.Id: node.GetSolutionStepValue(KM.POSITIVE_FACE_PRESSURE)
                  for node in model_part.Nodes if node.Id in _BASE_NODE_IDS}

        # Re-evaluate the process from the current (converged) opening.
        process.ExecuteInitializeSolutionStep()

        after = {node.Id: node.GetSolutionStepValue(KM.POSITIVE_FACE_PRESSURE)
                 for node in model_part.Nodes if node.Id in _BASE_NODE_IDS}
        for node_id in before:
            self.assertAlmostEqual(
                before[node_id], after[node_id], delta=pressure_delta)
        self.assertAlmostEqual(process.GetMaxJointWidthChange(), 0.0, delta=1.0e-14)
        self.assertAlmostEqual(process.GetJointPosition(), expected_front, delta=1.0e-12)

    # ------------------------------------------------------------------
    # Benchmark A: closed joint
    # ------------------------------------------------------------------

    def test_closed_joint_does_not_propagate(self):
        parameters = self._LoadParameters()
        self._SetConditionLoad(parameters, "TopLoad", 4000.0)
        self._SetConditionLoad(parameters, "WaterLoad", 0.0)
        self._SetWaterLevel(parameters, 0.05)

        with KratosUnittest.WorkFolderScope(_FIXTURE_DIR, __file__):
            analysis = self._Run(parameters, _RecordingDamAnalysis)

        state = analysis.coupled_history[-1]
        self.assertEqual(len(analysis.coupled_history), 1)
        self.assertAlmostEqual(state["front"], 0.0, delta=1.0e-12)
        self.assertEqual(state["iterations"], 1)

        # p0 = specific weight * water level = 500 Pa; uncracked linear decay.
        expected = [500.0, 375.0, 250.0, 125.0, 0.0]
        for actual, reference in zip(state["pressures"], expected):
            self.assertAlmostEqual(actual, reference, delta=1.0e-9)
        for width in state["openings"]:
            self.assertAlmostEqual(width, 0.0, delta=1.0e-15)

        uplift = self._Resultant(state)
        self.assertAlmostEqual(uplift, 0.5 * 500.0 * _LENGTH, delta=1.0e-9)
        # Vertical equilibrium: top load - uplift + reaction = 0.
        self.assertAlmostEqual(state["reaction_y"], 4000.0 * _LENGTH - uplift,
                               delta=1.0e-9)

        self._AssertAnalysisConsistent(analysis, 0.0)

    # ------------------------------------------------------------------
    # Benchmark B: coupled crack propagation (the key regression)
    # ------------------------------------------------------------------

    def test_coupled_crack_propagation_differs_from_one_way(self):
        with KratosUnittest.WorkFolderScope(_FIXTURE_DIR, __file__):
            coupled = self._Run(self._BaselineParameters(), _RecordingDamAnalysis)

            one_way_parameters = self._BaselineParameters()
            self._SetCouplingSetting(one_way_parameters, "enabled", False)
            one_way = self._Run(one_way_parameters, _RecordingDamAnalysis)

        coupled_state = coupled.coupled_history[-1]
        one_way_state = one_way._CoupledState()

        # The converged crack front is at x = 3.
        self.assertAlmostEqual(coupled_state["front"], 3.0, delta=1.0e-12)
        self.assertGreaterEqual(coupled_state["iterations"], 2)

        # Full hydrostatic pressure over the open length and zero at the toe.
        expected = [2000.0, 2000.0, 2000.0, 2000.0, 0.0]
        for actual, reference in zip(coupled_state["pressures"], expected):
            self.assertAlmostEqual(actual, reference, delta=1.0e-9)

        uplift = self._Resultant(coupled_state)
        self.assertAlmostEqual(uplift, 2000.0 * 3.0 + 0.5 * 2000.0 * 1.0,
                               delta=1.0e-9)
        self.assertAlmostEqual(
            coupled_state["reaction_y"], _TOP_LOAD * _LENGTH - uplift,
            delta=1.0e-9)

        # A single (one-way) update is not enough: the pressure used by the
        # mechanical solve must be the converged one.
        self.assertIsNone(one_way_state["front"])
        one_way_pressures = [2000.0, 1500.0, 1000.0, 500.0, 0.0]
        for actual, reference in zip(one_way_state["pressures"], one_way_pressures):
            self.assertAlmostEqual(actual, reference, delta=1.0e-9)
        one_way_uplift = self._Resultant(one_way_state)
        self.assertAlmostEqual(one_way_uplift, 4000.0, delta=1.0e-9)
        # Global vertical equilibrium of the one-way solution: the reaction
        # balances the top load minus the uplift actually applied.
        self.assertAlmostEqual(
            one_way_state["reaction_y"],
            _TOP_LOAD * _LENGTH - one_way_uplift, delta=1.0e-9)

        # The feedback must change the result substantially.
        pressure_differences = [
            abs(converged - one_way_value)
            for converged, one_way_value in zip(
                coupled_state["pressures"], one_way_state["pressures"])]
        # The upstream toe already carries the full pressure in both cases; the
        # feedback must change the rest of the base substantially.
        self.assertGreater(max(pressure_differences), 1000.0)
        self.assertGreater(
            max(abs(a - b) for a, b in zip(
                coupled_state["openings"], one_way_state["openings"])),
            0.4 * max(coupled_state["openings"]))
        self.assertGreater(
            max(coupled_state["openings"]),
            1.5 * max(one_way_state["openings"]))

        self._AssertAnalysisConsistent(coupled, 3.0)

    # ------------------------------------------------------------------
    # Benchmark C: convergence and tolerance stability
    # ------------------------------------------------------------------

    def test_coupling_convergence_and_tolerance_stability(self):
        with KratosUnittest.WorkFolderScope(_FIXTURE_DIR, __file__):
            default_parameters = self._BaselineParameters()
            default_run = self._Run(default_parameters, _RecordingDamAnalysis)

            tight_parameters = self._BaselineParameters()
            self._SetCouplingSetting(tight_parameters, "pressure_relative_tolerance", 1.0e-12)
            self._SetCouplingSetting(tight_parameters, "pressure_absolute_tolerance", 1.0e-10)
            self._SetCouplingSetting(tight_parameters, "joint_width_absolute_tolerance", 1.0e-12)
            self._SetCouplingSetting(tight_parameters, "front_relative_tolerance", 1.0e-12)
            tight_run = self._Run(tight_parameters, _RecordingDamAnalysis)

        default_state = default_run.coupled_history[-1]
        tight_state = tight_run.coupled_history[-1]

        self.assertGreaterEqual(default_state["iterations"], 2)
        self.assertGreaterEqual(tight_state["iterations"], 2)

        self.assertAlmostEqual(default_state["front"], tight_state["front"], delta=1.0e-12)
        for a, b in zip(default_state["pressures"], tight_state["pressures"]):
            self.assertAlmostEqual(a, b, delta=1.0e-6)
        for a, b in zip(default_state["openings"], tight_state["openings"]):
            self.assertAlmostEqual(a, b, delta=1.0e-9)

        self._AssertAnalysisConsistent(default_run, 3.0)
        self._AssertAnalysisConsistent(tight_run, 3.0)

    # ------------------------------------------------------------------
    # Benchmark D: opening, closure and reopening
    # ------------------------------------------------------------------

    def test_closure_and_reopening_sequence(self):
        parameters = self._BaselineParameters()
        parameters["problem_data"]["end_time"].SetDouble(3.0)
        parameters["problem_data"]["time_step"].SetDouble(1.0)
        # Low at t=1 (open), high at t=2 (closed), low at t=3 (open again).
        self._SetConditionLoadExpression(
            parameters, "TopLoad", "2500.0 + 1500.0*cos(3.141592653589793*t)")

        with KratosUnittest.WorkFolderScope(_FIXTURE_DIR, __file__):
            analysis = self._Run(parameters, _RecordingDamAnalysis)

        history = analysis.coupled_history
        self.assertEqual(len(history), 3)

        opened, closed, reopened = history

        # 1) Opened joint.
        self.assertAlmostEqual(opened["front"], 3.0, delta=1.0e-12)
        for width in opened["openings"]:
            self.assertGreater(width, -1.0e-15)
        self.assertGreater(max(opened["openings"]), 0.0)

        # 2) Mechanically closed joint: the pressure returns to the uncracked
        #    linear distribution and the aperture is zero everywhere.
        self.assertAlmostEqual(closed["front"], 0.0, delta=1.0e-12)
        expected_closed = [2000.0, 1500.0, 1000.0, 500.0, 0.0]
        for actual, reference in zip(closed["pressures"], expected_closed):
            self.assertAlmostEqual(actual, reference, delta=1.0e-9)
        for width in closed["openings"]:
            self.assertAlmostEqual(width, 0.0, delta=1.0e-15)

        # 3) Reopening is reversible for the elastic cohesive law: the same
        #    aperture and pressure as in the first step are recovered.
        self.assertAlmostEqual(reopened["front"], 3.0, delta=1.0e-12)
        for a, b in zip(reopened["pressures"], opened["pressures"]):
            self.assertAlmostEqual(a, b, delta=1.0e-9)
        for a, b in zip(reopened["openings"], opened["openings"]):
            self.assertAlmostEqual(a, b, delta=1.0e-9)

    # ------------------------------------------------------------------
    # Benchmark E: non-convergence must be reported
    # ------------------------------------------------------------------

    def test_non_convergence_is_reported(self):
        parameters = self._BaselineParameters()
        self._SetCouplingSetting(parameters, "max_iterations", 1)

        with KratosUnittest.WorkFolderScope(_FIXTURE_DIR, __file__):
            with self.assertRaises(RuntimeError) as context:
                self._Run(parameters)

        message = str(context.exception)
        self.assertIn("did not converge", message)
        self.assertIn("NOT advanced", message)
        self.assertIn("NOT called", message)

    def test_mechanical_non_convergence_is_reported_without_finalizing(self):
        from KratosMultiphysics.DamApplication.dam_uplift_coupling_utility import (
            SolveMechanicalStepWithUpliftCoupling,
        )

        settings = KM.Parameters(
            '{"max_iterations": 5, "echo_level": 0}')
        strategy = _ControlledMechanicalStrategy(
            [False], time=2.0, delta_time=0.5)
        update_calls = []

        def update_uplift(iteration):
            update_calls.append(iteration)
            return True, "hydraulic converged"

        with self.assertRaises(RuntimeError) as context:
            SolveMechanicalStepWithUpliftCoupling(
                strategy, update_uplift, settings)

        message = str(context.exception)
        self.assertIn("mechanical convergence failure", message)
        self.assertIn("mechanical", message)
        self.assertIn("did not converge", message)
        self.assertIn("physical time 2", message)
        self.assertIn("delta_time 0.5", message)
        self.assertIn("coupling iteration 1", message)
        self.assertIn("FinalizeSolutionStep() was NOT called", message)
        self.assertIn("constitutive history was not committed", message)
        self.assertEqual(update_calls, [])
        self.assertEqual(strategy.solve_calls, 1)
        self.assertEqual(strategy.finalize_calls, 0)
        self.assertNotIn("FinalizeSolutionStep", strategy.events)

    def test_mechanical_failure_after_hydraulic_iteration_does_not_finalize(self):
        from KratosMultiphysics.DamApplication.dam_uplift_coupling_utility import (
            SolveMechanicalStepWithUpliftCoupling,
        )

        settings = KM.Parameters(
            '{"max_iterations": 5, "echo_level": 0}')
        strategy = _ControlledMechanicalStrategy(
            [True, False], time=3.0, delta_time=1.0)
        update_calls = []

        def update_uplift(iteration):
            update_calls.append(iteration)
            return False, "hydraulic not converged"

        with self.assertRaises(RuntimeError) as context:
            SolveMechanicalStepWithUpliftCoupling(
                strategy, update_uplift, settings)

        message = str(context.exception)
        self.assertIn("mechanical", message)
        self.assertIn("coupling iteration 2", message)
        self.assertIn("physical time 3", message)
        self.assertEqual(update_calls, [1])
        self.assertEqual(strategy.solve_calls, 2)
        self.assertEqual(strategy.finalize_calls, 0)

    def test_hydraulic_non_convergence_message_and_no_finalize(self):
        from KratosMultiphysics.DamApplication.dam_uplift_coupling_utility import (
            SolveMechanicalStepWithUpliftCoupling,
        )

        settings = KM.Parameters(
            '{"max_iterations": 2, "echo_level": 0}')
        strategy = _ControlledMechanicalStrategy(
            [True, True], time=4.0, delta_time=2.0)
        update_calls = []

        def update_uplift(iteration):
            update_calls.append(iteration)
            return False, "hydraulic not converged"

        with self.assertRaises(RuntimeError) as context:
            SolveMechanicalStepWithUpliftCoupling(
                strategy, update_uplift, settings)

        message = str(context.exception)
        self.assertIn("hydraulic convergence failure", message)
        self.assertIn("hydro-mechanical uplift coupling did not converge", message)
        self.assertIn("physical time 4", message)
        self.assertIn("delta_time 2", message)
        self.assertIn("after 2 coupling iterations", message)
        self.assertIn("NOT advanced", message)
        self.assertEqual(update_calls, [1, 2])
        self.assertEqual(strategy.finalize_calls, 0)

    def test_converged_mechanical_and_hydraulic_loop_finalizes_once(self):
        from KratosMultiphysics.DamApplication.dam_uplift_coupling_utility import (
            SolveMechanicalStepWithUpliftCoupling,
        )

        settings = KM.Parameters(
            '{"max_iterations": 5, "echo_level": 0}')
        strategy = _ControlledMechanicalStrategy(
            [True, True], time=5.0, delta_time=1.0)
        update_results = [
            (False, "dp=1.0 (tol 1e-6)"),
            (True, "dp=0.0 (tol 1e-6)"),
        ]

        def update_uplift(iteration):
            return update_results[iteration - 1]

        iterations, metrics = SolveMechanicalStepWithUpliftCoupling(
            strategy, update_uplift, settings)
        self.assertEqual(iterations, 2)
        self.assertEqual(metrics, "dp=0.0 (tol 1e-6)")
        self.assertEqual(strategy.solve_calls, 2)
        self.assertEqual(strategy.finalize_calls, 1)
        self.assertEqual(
            strategy.events,
            ["InitializeSolutionStep", "Predict", "SolveSolutionStep",
             "SolveSolutionStep", "FinalizeSolutionStep"])

    def test_mechanical_non_convergence_is_reported_for_mechanical_and_thermo(self):
        for parameter_file in (
                "ProjectParameters.json",
                "ProjectParameters_thermo.json"):
            parameters = self._LoadParameters(parameter_file)
            parameters["solver_settings"]["mechanical_solver_settings"][
                "max_iteration"].SetInt(1)
            with KratosUnittest.WorkFolderScope(_FIXTURE_DIR, __file__):
                analysis = _RecordingDamAnalysis(KM.Model(), parameters)
                with self.assertRaises(RuntimeError) as context:
                    analysis.Run()
            message = str(context.exception)
            self.assertIn("mechanical", message)
            self.assertIn("did not converge", message)
            self.assertIn("physical time 1", message)
            self.assertIn("coupling iteration 1", message)
            self.assertIn("FinalizeSolutionStep() was NOT called", message)
            self.assertEqual(analysis.coupled_history, [])
            self.assertEqual(analysis.GetLastUpliftCouplingIterations(), 0)

    # ------------------------------------------------------------------
    # Benchmark F: pressure relaxation
    # ------------------------------------------------------------------

    def test_pressure_relaxation_factor(self):
        parameters = self._BaselineParameters()
        self._SetCouplingSetting(parameters, "relaxation_factor", 0.5)
        self._SetCouplingSetting(parameters, "echo_level", 2)

        with KratosUnittest.WorkFolderScope(_FIXTURE_DIR, __file__):
            analysis = self._Run(parameters, _RecordingDamAnalysis)

        history = analysis.GetUpliftCouplingPressureHistory()
        self.assertGreater(len(history), 1)

        # The first mechanical solve uses the uncracked (one-way) pressure.
        # The pressure recomputed from the resulting opening is the full
        # hydrostatic distribution, so the applied pressure is the relaxed
        # value between both.
        used, raw, applied = history[0][0]
        expected_used = {1: 2000.0, 2: 1500.0, 3: 1000.0, 4: 500.0, 5: 0.0}
        expected_raw = {1: 2000.0, 2: 2000.0, 3: 2000.0, 4: 2000.0, 5: 0.0}
        for node_id in expected_used:
            self.assertAlmostEqual(used[node_id], expected_used[node_id],
                                   delta=1.0e-9)
            self.assertAlmostEqual(raw[node_id], expected_raw[node_id],
                                   delta=1.0e-9)
            self.assertAlmostEqual(
                applied[node_id],
                0.5 * used[node_id] + 0.5 * raw[node_id], delta=1.0e-12)
        self.assertAlmostEqual(applied[2], 1750.0, delta=1.0e-12)

        # Every iteration relaxes between the pressure used by the mechanical
        # solve and the one recomputed from the resulting joint state. The
        # pressure used must be the one applied in the previous iteration.
        previous_applied = applied
        for record in history[1:]:
            used, raw, applied = record[0]
            for node_id in used:
                self.assertAlmostEqual(
                    used[node_id], previous_applied[node_id], delta=1.0e-12)
                self.assertAlmostEqual(
                    applied[node_id],
                    0.5 * used[node_id] + 0.5 * raw[node_id], delta=1.0e-12)
            previous_applied = applied

        # The last raw pressure (recomputed from the final opening) and the
        # pressure used by the last mechanical solve agree within the
        # convergence criterion.
        used, raw, applied = history[-1][0]
        settings = analysis.uplift_coupling_data[0]["settings"]
        pressure_tolerance = (
            settings["pressure_absolute_tolerance"].GetDouble() +
            settings["pressure_relative_tolerance"].GetDouble() *
            max(abs(value) for value in raw.values()))
        for node_id in used:
            self.assertLessEqual(
                abs(raw[node_id] - used[node_id]), pressure_tolerance)

        # The stored (relaxed) pressure is consistent with the final opening
        # within the convergence tolerance.
        self._AssertAnalysisConsistent(
            analysis, 3.0, pressure_delta=pressure_tolerance)

        # Relaxation changes the path, not the fixed point: the converged
        # solution is the same full hydrostatic distribution.
        state = analysis.coupled_history[-1]
        self.assertAlmostEqual(state["front"], 3.0, delta=1.0e-9)
        for actual, reference in zip(
                state["pressures"], [2000.0, 2000.0, 2000.0, 2000.0, 0.0]):
            self.assertAlmostEqual(actual, reference, delta=pressure_tolerance)

        # The final mechanical equilibrium corresponds to the applied
        # pressure. The relaxation residue is bounded by the tolerance.
        uplift = self._Resultant(state)
        self.assertAlmostEqual(
            state["reaction_y"], _TOP_LOAD * _LENGTH - uplift,
            delta=_LENGTH * pressure_tolerance)

    def test_relaxed_coupling_reports_non_convergence(self):
        parameters = self._BaselineParameters()
        self._SetCouplingSetting(parameters, "relaxation_factor", 0.5)
        self._SetCouplingSetting(parameters, "max_iterations", 2)

        with KratosUnittest.WorkFolderScope(_FIXTURE_DIR, __file__):
            with self.assertRaises(RuntimeError) as context:
                self._Run(parameters)

        message = str(context.exception)
        self.assertIn("did not converge", message)
        self.assertIn("NOT advanced", message)

    def test_invalid_relaxation_factor_is_rejected(self):
        for invalid_factor in (0.0, -0.5, 1.1):
            parameters = self._BaselineParameters()
            self._SetCouplingSetting(
                parameters, "relaxation_factor", invalid_factor)
            with KratosUnittest.WorkFolderScope(_FIXTURE_DIR, __file__):
                with self.assertRaises(RuntimeError) as context:
                    self._Run(parameters)
            message = str(context.exception)
            self.assertIn("relaxation_factor", message)
            self.assertIn("in (0, 1]", message)

        # Non-finite values are rejected before the factor is used.
        for invalid_factor in (float("nan"), float("inf")):
            analysis, state = self._CreateCouplingUpdateAnalysis("valid")
            analysis._uplift_coupling_settings["relaxation_factor"].SetDouble(
                invalid_factor)
            with self.assertRaises(RuntimeError) as context:
                analysis._UpdateUpliftCoupling(state, iteration=1)
            message = str(context.exception)
            self.assertIn("relaxation_factor", message)
            self.assertIn("in (0, 1]", message)

    def test_legacy_constant_relaxation_method_is_accepted(self):
        parameters = self._BaselineParameters()
        self._SetCouplingSetting(parameters, "relaxation_method", "Constant")
        self._SetCouplingSetting(parameters, "relaxation_factor", 0.5)
        self._SetCouplingSetting(parameters, "echo_level", 2)

        with KratosUnittest.WorkFolderScope(_FIXTURE_DIR, __file__):
            analysis = self._Run(parameters, _RecordingDamAnalysis)

        self.assertFalse(
            analysis._uplift_coupling_settings.Has("relaxation_method"))
        self.assertAlmostEqual(
            analysis._uplift_coupling_settings["relaxation_factor"].GetDouble(),
            0.5)
        history = analysis.GetUpliftCouplingPressureHistory()
        used, raw, applied = history[0][0]
        self.assertAlmostEqual(applied[2], 0.5 * used[2] + 0.5 * raw[2],
                               delta=1.0e-12)
        state = analysis.coupled_history[-1]
        self.assertAlmostEqual(state["front"], 3.0, delta=1.0e-9)
        settings = analysis.uplift_coupling_data[0]["settings"]
        pressure_tolerance = (
            settings["pressure_absolute_tolerance"].GetDouble() +
            settings["pressure_relative_tolerance"].GetDouble() * 2000.0)
        self._AssertAnalysisConsistent(
            analysis, 3.0, pressure_delta=pressure_tolerance)

    def test_legacy_automatic_relaxation_method_is_rejected(self):
        parameters = self._BaselineParameters()
        self._SetCouplingSetting(parameters, "relaxation_method", "Automatic")

        with KratosUnittest.WorkFolderScope(_FIXTURE_DIR, __file__):
            with self.assertRaises(RuntimeError) as context:
                self._Run(parameters)

        message = str(context.exception)
        self.assertIn("relaxation_method", message)
        self.assertIn("Automatic", message)
        self.assertIn("not supported", message)
        self.assertIn("relaxation_factor", message)

    def _CreateCouplingUpdateAnalysis(self, scenario):
        analysis = DamAnalysis.__new__(DamAnalysis)

        class _Node:
            def __init__(self, node_id, initial_value):
                self.Id = node_id
                self.value = initial_value

            def GetSolutionStepValue(self, variable):
                return self.value

            def SetSolutionStepValue(self, variable, value):
                self.value = value

        class _ModelPart:
            def __init__(self):
                initial = -1.0e308 if scenario == "residual" else 100.0
                if scenario == "applied_pressure":
                    initial = float("nan")
                self.Nodes = [_Node(1, initial), _Node(2, initial)]

        class _Process:
            def __init__(self, model_part):
                self.model_part = model_part
                self.new_value = 200.0
                if scenario == "residual":
                    self.new_value = 1.0e308

            def ExecuteInitializeSolutionStep(self):
                for node in self.model_part.Nodes:
                    if scenario == "pressure":
                        value = float("nan")
                    else:
                        value = self.new_value
                    node.SetSolutionStepValue(KM.POSITIVE_FACE_PRESSURE, value)

            def GetMaxJointWidthChange(self):
                if scenario == "opening":
                    return float("nan")
                return 0.0

            def GetJointPosition(self):
                if scenario == "front":
                    return float("nan")
                return 0.0

        model_part = _ModelPart()
        analysis.main_model_part = _ControlledModelPart(86400.0, 3600.0)
        analysis.uplift_coupling_data = [{
            "process": _Process(model_part),
            "variable": KM.POSITIVE_FACE_PRESSURE,
            "model_part": model_part,
        }]
        analysis._uplift_coupling_settings = KM.Parameters(
            '{"max_iterations": 5,'
            ' "pressure_relative_tolerance": 1.0e-8,'
            ' "pressure_absolute_tolerance": 1.0e-4,'
            ' "joint_width_absolute_tolerance": 1.0e-7,'
            ' "front_relative_tolerance": 1.0e-6,'
            ' "relaxation_factor": 1.0,'
            ' "echo_level": 0}')
        analysis._uplift_coupling_pressure_history = []
        state = [{
            "pressure": {
                node.Id: node.GetSolutionStepValue(
                    KM.POSITIVE_FACE_PRESSURE)
                for node in model_part.Nodes
            },
            "front": 0.0,
        }]
        return analysis, state

    def test_non_finite_coupling_quantities_are_rejected(self):
        expected = {
            "pressure": "calculated uplift pressure at node 1",
            "applied_pressure": "applied uplift pressure at node 1",
            "residual": "uplift pressure residual at node 1",
            "opening": "joint aperture change",
            "front": "crack-front position",
        }
        for scenario, expected_quantity in expected.items():
            with self.subTest(scenario=scenario):
                analysis, state = self._CreateCouplingUpdateAnalysis(scenario)
                with self.assertRaises(RuntimeError) as context:
                    analysis._UpdateUpliftCoupling(state, iteration=3)
                message = str(context.exception)
                self.assertIn("non-finite", message)
                self.assertIn(expected_quantity, message)
                self.assertIn("physical time 86400", message)
                self.assertIn("coupling iteration 3", message)
                self.assertIn("FinalizeSolutionStep() was NOT called", message)
                self.assertIn("NOT advanced", message)

    def test_non_finite_coupling_aborts_without_finalizing(self):
        from KratosMultiphysics.DamApplication.dam_uplift_coupling_utility import (
            SolveMechanicalStepWithUpliftCoupling,
        )

        analysis, state = self._CreateCouplingUpdateAnalysis("pressure")
        strategy = _ControlledMechanicalStrategy(
            [True], time=86400.0, delta_time=3600.0)
        settings = KM.Parameters(
            '{"max_iterations": 3, "echo_level": 0}')

        def update_uplift(iteration):
            return analysis._UpdateUpliftCoupling(state, iteration)

        with self.assertRaises(RuntimeError) as context:
            SolveMechanicalStepWithUpliftCoupling(
                strategy, update_uplift, settings)

        message = str(context.exception)
        self.assertIn("non-finite calculated uplift pressure", message)
        self.assertIn("coupling iteration 1", message)
        self.assertEqual(strategy.finalize_calls, 0)
        self.assertEqual(
            strategy.events,
            ["InitializeSolutionStep", "Predict", "SolveSolutionStep"])

    # ------------------------------------------------------------------
    # Benchmark G: thermo-mechanical path
    # ------------------------------------------------------------------

    def test_thermo_mechanical_coupling_solves_thermal_once_per_step(self):
        parameters = self._LoadParameters("ProjectParameters_thermo.json")
        parameters["problem_data"]["end_time"].SetDouble(3.0)
        parameters["problem_data"]["time_step"].SetDouble(1.0)

        with KratosUnittest.WorkFolderScope(_FIXTURE_DIR, __file__):
            analysis = self._Run(parameters, _ThermalCountingAnalysis)

        # The thermal problem does not depend on the uplift pressure: exactly
        # one thermal solve per physical time step, never one per coupling
        # iteration.
        self.assertEqual(analysis.thermal_solve_count, 3)
        self.assertEqual(len(analysis.coupled_history), 3)

        # The mechanical problem is iterated with the uplift pressure.
        self.assertGreaterEqual(analysis.coupled_history[0]["iterations"], 2)
        self.assertGreaterEqual(analysis.GetLastUpliftCouplingIterations(), 1)

        # The final coupled state matches the mechanical benchmark.
        state = analysis.coupled_history[-1]
        self.assertAlmostEqual(state["front"], 3.0, delta=1.0e-12)
        expected = [2000.0, 2000.0, 2000.0, 2000.0, 0.0]
        for actual, reference in zip(state["pressures"], expected):
            self.assertAlmostEqual(actual, reference, delta=1.0e-9)
        uplift = self._Resultant(state)
        self.assertAlmostEqual(
            state["reaction_y"], _TOP_LOAD * _LENGTH - uplift, delta=1.0e-9)
        self._AssertAnalysisConsistent(analysis, 3.0)

        # The fixture is isothermal at T = 0.
        temperatures = sorted(set(
            round(node.GetSolutionStepValue(KM.TEMPERATURE), 12)
            for node in analysis.main_model_part.Nodes))
        self.assertEqual(temperatures, [0.0])

    def test_thermo_mechanical_without_coupling_keeps_original_path(self):
        parameters = self._LoadParameters("ProjectParameters_thermo.json")
        self._SetCouplingSetting(parameters, "enabled", False)

        with KratosUnittest.WorkFolderScope(_FIXTURE_DIR, __file__):
            analysis = self._Run(parameters, _ThermalCountingAnalysis)

        self.assertFalse(analysis._use_uplift_coupling)
        self.assertEqual(analysis.thermal_solve_count, 1)
        self.assertEqual(len(analysis.coupled_history), 0)
        self.assertEqual(analysis.GetLastUpliftCouplingIterations(), 0)

        # Single update: the uncracked pressure distribution and no coupling.
        state = analysis._CoupledState()
        self.assertIsNone(state["front"])
        expected = [2000.0, 1500.0, 1000.0, 500.0, 0.0]
        for actual, reference in zip(state["pressures"], expected):
            self.assertAlmostEqual(actual, reference, delta=1.0e-9)

    # ------------------------------------------------------------------
    # Benchmark H: unsupported configurations and compatibility
    # ------------------------------------------------------------------

    def test_dynamic_analysis_with_coupling_is_rejected(self):
        parameters = self._BaselineParameters()
        parameters["solver_settings"]["mechanical_solver_settings"][
            "solution_type"].SetString("Dynamic")
        self._SetCouplingSetting(parameters, "enabled", True)

        with KratosUnittest.WorkFolderScope(_FIXTURE_DIR, __file__):
            with self.assertRaises(RuntimeError) as context:
                self._Run(parameters)

        message = str(context.exception)
        self.assertIn("explicitly enabled", message)
        self.assertIn("Quasi-Static", message)
        self.assertIn("Dynamic", message)

    def test_arc_length_analysis_with_coupling_is_rejected(self):
        parameters = self._BaselineParameters()
        mechanical = parameters["solver_settings"]["mechanical_solver_settings"]
        mechanical["strategy_type"].SetString("Arc-Length")
        # Provide a complete arc-length configuration. The coupling guard is
        # expected to reject the analysis before the strategy is constructed.
        mechanical.AddEmptyValue("desired_iterations").SetInt(4)
        mechanical.AddEmptyValue("max_radius_factor").SetDouble(20.0)
        mechanical.AddEmptyValue("min_radius_factor").SetDouble(0.5)
        self._SetCouplingSetting(parameters, "enabled", True)

        with KratosUnittest.WorkFolderScope(_FIXTURE_DIR, __file__):
            with self.assertRaises(RuntimeError) as context:
                self._Run(parameters)

        message = str(context.exception)
        self.assertIn("explicitly enabled", message)
        self.assertIn("Newton-Raphson", message)
        self.assertIn("Arc-Length", message)

    # ------------------------------------------------------------------
    # Compatibility policy: missing block / omitted enabled = Automatic
    # ------------------------------------------------------------------

    def test_quasi_static_without_coupling_block_uses_automatic_coupled_path(self):
        parameters = self._BaselineParameters()
        self._RemoveCouplingBlock(parameters)

        with KratosUnittest.WorkFolderScope(_FIXTURE_DIR, __file__):
            analysis = self._Run(parameters, _RecordingDamAnalysis)

        self.assertTrue(analysis._use_uplift_coupling)
        self.assertEqual(len(analysis.uplift_coupling_data), 1)
        self.assertTrue(
            analysis.uplift_coupling_data[0]["settings"]["enabled"].GetBool())

        state = analysis.coupled_history[-1]
        self.assertAlmostEqual(state["front"], 3.0, delta=1.0e-12)
        for actual, reference in zip(
                state["pressures"], [2000.0, 2000.0, 2000.0, 2000.0, 0.0]):
            self.assertAlmostEqual(actual, reference, delta=1.0e-9)
        self.assertGreaterEqual(state["iterations"], 2)
        self._AssertAnalysisConsistent(analysis, 3.0)

    def test_thermo_mechanical_without_coupling_block_uses_automatic_coupled_path(self):
        parameters = self._LoadParameters("ProjectParameters_thermo.json")
        parameters["problem_data"]["end_time"].SetDouble(3.0)
        parameters["problem_data"]["time_step"].SetDouble(1.0)
        self._RemoveCouplingBlock(parameters)

        with KratosUnittest.WorkFolderScope(_FIXTURE_DIR, __file__):
            analysis = self._Run(parameters, _ThermalCountingAnalysis)

        self.assertTrue(analysis._use_uplift_coupling)
        self.assertEqual(len(analysis.uplift_coupling_data), 1)
        self.assertEqual(analysis.thermal_solve_count, 3)
        state = analysis.coupled_history[-1]
        self.assertAlmostEqual(state["front"], 3.0, delta=1.0e-12)
        for actual, reference in zip(
                state["pressures"], [2000.0, 2000.0, 2000.0, 2000.0, 0.0]):
            self.assertAlmostEqual(actual, reference, delta=1.0e-9)
        self._AssertAnalysisConsistent(analysis, 3.0)

    def _RunDynamicAutomaticCase(self, parameters):
        mechanical = parameters["solver_settings"]["mechanical_solver_settings"]
        mechanical["solution_type"].SetString("Dynamic")
        mechanical["scheme_type"].SetString("Bossak")
        with KratosUnittest.WorkFolderScope(_FIXTURE_DIR, __file__):
            analysis = self._Run(parameters, _RecordingDamAnalysis)
        self.assertFalse(analysis._use_uplift_coupling)
        self.assertEqual(analysis.uplift_coupling_data, [])
        self.assertEqual(analysis.GetLastUpliftCouplingIterations(), 0)
        return analysis

    def test_dynamic_without_coupling_block_uses_automatic_one_way(self):
        parameters = self._BaselineParameters()
        self._RemoveCouplingBlock(parameters)
        analysis = self._RunDynamicAutomaticCase(parameters)
        state = analysis._CoupledState()
        self.assertIsNone(state["front"])
        for actual, reference in zip(
                state["pressures"], [2000.0, 1500.0, 1000.0, 500.0, 0.0]):
            self.assertAlmostEqual(actual, reference, delta=1.0e-9)

    def test_dynamic_with_block_without_enabled_uses_automatic_one_way(self):
        parameters = self._BaselineParameters()
        # The fixture block omits 'enabled': it must follow the automatic
        # policy just like a completely missing coupling block.
        self.assertFalse(
            parameters["loads_process_list"][2]["Parameters"][
                "hydro_mechanical_coupling"].Has("enabled"))
        analysis = self._RunDynamicAutomaticCase(parameters)
        state = analysis._CoupledState()
        self.assertIsNone(state["front"])
        for actual, reference in zip(
                state["pressures"], [2000.0, 1500.0, 1000.0, 500.0, 0.0]):
            self.assertAlmostEqual(actual, reference, delta=1.0e-9)

    def test_explicitly_disabled_coupling_uses_one_way_formulation(self):
        parameters = self._BaselineParameters()
        self._SetCouplingSetting(parameters, "enabled", False)

        with KratosUnittest.WorkFolderScope(_FIXTURE_DIR, __file__):
            analysis = self._Run(parameters, _RecordingDamAnalysis)

        self.assertFalse(analysis._use_uplift_coupling)
        self.assertEqual(analysis.uplift_coupling_data, [])
        self.assertEqual(analysis.GetLastUpliftCouplingIterations(), 0)
        state = analysis._CoupledState()
        self.assertIsNone(state["front"])
        for actual, reference in zip(
                state["pressures"], [2000.0, 1500.0, 1000.0, 500.0, 0.0]):
            self.assertAlmostEqual(actual, reference, delta=1.0e-9)

    def test_multiple_straight_uplift_processes_with_consistent_effective_settings(self):
        parameters = self._BaselineParameters()
        duplicate = None
        for i in range(parameters["loads_process_list"].size()):
            process = parameters["loads_process_list"][i]
            if "Uplift" in process["process_name"].GetString():
                duplicate = KM.Parameters(process.WriteJsonString())
                break
        self.assertIsNotNone(duplicate)
        # One process keeps the fixture block without 'enabled' (Automatic),
        # the duplicate has no block at all (also Automatic). Both must
        # resolve to the same effective coupled settings in a QS analysis.
        duplicate["Parameters"].RemoveValue("hydro_mechanical_coupling")
        parameters["loads_process_list"].Append(duplicate)

        with KratosUnittest.WorkFolderScope(_FIXTURE_DIR, __file__):
            analysis = self._Run(parameters, _RecordingDamAnalysis)

        self.assertTrue(analysis._use_uplift_coupling)
        self.assertEqual(len(analysis.uplift_coupling_data), 2)
        reference = analysis.uplift_coupling_data[0]["settings"].WriteJsonString()
        for entry in analysis.uplift_coupling_data:
            self.assertTrue(entry["settings"]["enabled"].GetBool())
            self.assertEqual(
                entry["settings"].WriteJsonString(), reference)
        state = analysis.coupled_history[-1]
        self.assertAlmostEqual(state["front"], 3.0, delta=1.0e-12)
        for actual, reference_pressure in zip(
                state["pressures"], [2000.0, 2000.0, 2000.0, 2000.0, 0.0]):
            self.assertAlmostEqual(actual, reference_pressure, delta=1.0e-9)
        self._AssertAnalysisConsistent(analysis, 3.0)

    def test_two_independent_uplift_regions_use_their_joint_groups(self):
        fixture = os.path.join(
            os.path.dirname(os.path.abspath(__file__)), _FIXTURE_DIR,
            "ProjectParameters.json")
        with open(fixture) as fixture_file:
            settings = json.load(fixture_file)

        settings["problem_data"]["problem_name"] = "two_regions"
        settings["solver_settings"]["model_import_settings"][
            "input_filename"] = "two_regions"
        settings["solver_settings"]["processes_sub_model_part_list"] = [
            "DISPLACEMENT_Fixed",
            "StraightUpliftLinePressure2D_A",
            "StraightUpliftLinePressure2D_B",
            "LineLoad2D_TopLoad",
            "LineLoad2D_WaterLoad",
        ]
        mechanical = settings["solver_settings"]["mechanical_solver_settings"]
        mechanical["problem_domain_sub_model_part_list"] = [
            "Parts_Dam", "Parts_JointA", "Parts_JointB"]
        mechanical["body_domain_sub_model_part_list"] = [
            "Parts_Dam", "Parts_JointA", "Parts_JointB"]
        mechanical["mechanical_loads_sub_model_part_list"] = [
            "StraightUpliftLinePressure2D_A",
            "StraightUpliftLinePressure2D_B",
            "LineLoad2D_TopLoad",
            "LineLoad2D_WaterLoad",
        ]

        top_load, water_load, uplift_a = settings["loads_process_list"][:3]
        top_load["Parameters"]["model_part_name"] = (
            "MainModelPart.LineLoad2D_TopLoad")
        water_load["Parameters"]["model_part_name"] = (
            "MainModelPart.LineLoad2D_WaterLoad")
        uplift_a["Parameters"]["model_part_name"] = (
            "MainModelPart.StraightUpliftLinePressure2D_A")
        uplift_a["Parameters"]["joint_group_name"] = "JointA"

        uplift_b = json.loads(json.dumps(uplift_a))
        uplift_b["Parameters"]["model_part_name"] = (
            "MainModelPart.StraightUpliftLinePressure2D_B")
        uplift_b["Parameters"]["joint_group_name"] = "JointB"
        uplift_b["Parameters"]["Water_level"] = 0.08
        uplift_b["Parameters"][
            "Reservoir_Bottom_Coordinate_in_Gravity_Direction"] = 5.0
        settings["loads_process_list"].append(uplift_b)

        with tempfile.TemporaryDirectory() as working_directory:
            _WriteTwoRegionModel(
                os.path.join(working_directory, "two_regions.mdpa"))
            with KratosUnittest.WorkFolderScope(working_directory, __file__):
                analysis = self._Run(KM.Parameters(json.dumps(settings)))

        self.assertTrue(analysis._use_uplift_coupling)
        self.assertEqual(len(analysis.uplift_coupling_data), 2)
        entries = {}
        for entry in analysis.uplift_coupling_data:
            name = entry["model_part"].Name
            if name.endswith("_A"):
                entries["A"] = entry
            elif name.endswith("_B"):
                entries["B"] = entry
        self.assertEqual(sorted(entries), ["A", "B"])

        reference = entries["A"]["settings"].WriteJsonString()
        for label in ("A", "B"):
            self.assertTrue(entries[label]["settings"]["enabled"].GetBool())
            self.assertEqual(
                entries[label]["settings"].WriteJsonString(), reference)

        model_part = analysis.main_model_part
        node_ids = {"A": list(range(1, 6)), "B": list(range(21, 26))}
        element_ids = {"A": range(21, 25), "B": range(31, 35)}
        fixed_ids = {"A": range(101, 106), "B": range(201, 206)}

        pressures = {
            label: [
                model_part.GetNode(node_id).GetSolutionStepValue(
                    KM.POSITIVE_FACE_PRESSURE)
                for node_id in node_ids[label]
            ]
            for label in ("A", "B")
        }
        expected_pressures = {
            "A": [2000.0, 2000.0, 2000.0, 2000.0, 0.0],
            # Water level 0.08 with reservoir datum 5.0 -> p0 = 800 Pa;
            # its crack front is at x=2 instead of x=3.
            "B": [800.0, 800.0, 800.0, 400.0, 0.0],
        }
        for label in ("A", "B"):
            for actual, expected in zip(
                    pressures[label], expected_pressures[label]):
                self.assertAlmostEqual(actual, expected, delta=1.0e-9)

        fronts = {
            label: entries[label]["process"].GetJointPosition()
            for label in ("A", "B")
        }
        self.assertAlmostEqual(fronts["A"], 3.0, delta=1.0e-12)
        self.assertAlmostEqual(fronts["B"], 2.0, delta=1.0e-12)

        opening_max = {}
        for label in ("A", "B"):
            widths = []
            for element_id in element_ids[label]:
                widths.extend(model_part.GetElement(
                    element_id).CalculateOnIntegrationPoints(
                        KratosPoro.JOINT_WIDTH, model_part.ProcessInfo))
            opening_max[label] = max(widths)
        self.assertGreater(opening_max["A"], 0.0)
        self.assertGreater(opening_max["B"], 0.0)
        self.assertNotAlmostEqual(
            opening_max["A"], opening_max["B"], delta=1.0e-5)

        x_coordinates = [0.0, 1.0, 2.0, 3.0, 4.0]
        top_load_per_block = _TOP_LOAD * _LENGTH
        for label in ("A", "B"):
            reaction_y = sum(
                model_part.GetNode(node_id).GetSolutionStepValue(KM.REACTION_Y)
                for node_id in fixed_ids[label])
            uplift = self._Resultant({
                "pressures": pressures[label], "x": x_coordinates})
            self.assertAlmostEqual(
                reaction_y + uplift - top_load_per_block, 0.0, delta=1.0e-7)

        # Re-evaluating one uplift process must not modify the other region's
        # pressure field; both stored fields must remain fixed-point values.
        entries["A"]["process"].ExecuteInitializeSolutionStep()
        after_a = [
            model_part.GetNode(node_id).GetSolutionStepValue(
                KM.POSITIVE_FACE_PRESSURE)
            for node_id in node_ids["A"]
        ]
        after_b = [
            model_part.GetNode(node_id).GetSolutionStepValue(
                KM.POSITIVE_FACE_PRESSURE)
            for node_id in node_ids["B"]
        ]
        for actual, expected in zip(after_a, pressures["A"]):
            self.assertAlmostEqual(actual, expected, delta=1.0e-9)
        for actual, expected in zip(after_b, pressures["B"]):
            self.assertAlmostEqual(actual, expected, delta=1.0e-9)

        entries["B"]["process"].ExecuteInitializeSolutionStep()
        for label in ("A", "B"):
            current = [
                model_part.GetNode(node_id).GetSolutionStepValue(
                    KM.POSITIVE_FACE_PRESSURE)
                for node_id in node_ids[label]
            ]
            for actual, expected in zip(current, pressures[label]):
                self.assertAlmostEqual(actual, expected, delta=1.0e-9)
        self.assertAlmostEqual(
            entries["A"]["process"].GetJointPosition(), 3.0, delta=1.0e-12)
        self.assertAlmostEqual(
            entries["B"]["process"].GetJointPosition(), 2.0, delta=1.0e-12)

    def test_circular_uplift_process_does_not_register_hydro_mechanical_coupling(self):
        from KratosMultiphysics.DamApplication.impose_water_loads_condition_process import (
            ImposeWaterLoadsConditionProcess,
        )

        model = KM.Model()
        main_model_part = model.CreateModelPart("MainModelPart")
        main_model_part.CreateSubModelPart("Parts_Joint")
        main_model_part.CreateSubModelPart(
            "Parts_CircularUpliftSurfacePressure3D")
        settings = KM.Parameters("""
        {
            "model_part_name": "MainModelPart.Parts_CircularUpliftSurfacePressure3D",
            "variable_name": "POSITIVE_FACE_PRESSURE",
            "interval": [0.0, 1.0],
            "Modify": true,
            "joint_group_name": "Joint",
            "Gravity_Direction": "Y",
            "Reservoir_Bottom_Coordinate_in_Gravity_Direction": 0.0,
            "Upstream_Coordinate_first_bracket": [0.0, 0.0, 0.0],
            "Downstream_Coordinate_first_bracket": [1.0, 0.0, 0.0],
            "Focus": [0.0, 0.0, 0.0],
            "Spe_weight": 10000.0,
            "Water_level": 1.0,
            "Drains": false,
            "Height_drain": 0.0,
            "Distance": 0.0,
            "Effectiveness": 0.0,
            "table": 0
        }
        """)
        process = ImposeWaterLoadsConditionProcess(model, settings)
        self.assertEqual(len(process.components_process_list), 1)
        self.assertEqual(process.GetUpliftCouplingData(), [])

    def test_conflicting_uplift_coupling_settings_are_rejected(self):
        parameters = self._BaselineParameters()
        duplicate = None
        for i in range(parameters["loads_process_list"].size()):
            process = parameters["loads_process_list"][i]
            if "Uplift" in process["process_name"].GetString():
                duplicate = KM.Parameters(process.WriteJsonString())
                break
        self.assertIsNotNone(duplicate)
        duplicate["Parameters"]["hydro_mechanical_coupling"][
            "max_iterations"].SetInt(7)
        parameters["loads_process_list"].Append(duplicate)

        with KratosUnittest.WorkFolderScope(_FIXTURE_DIR, __file__):
            with self.assertRaises(RuntimeError) as context:
                self._Run(parameters)

        message = str(context.exception)
        self.assertIn("different", message)
        self.assertIn("hydro_mechanical_coupling", message)

    def test_analysis_without_uplift_process_uses_original_solver(self):
        parameters = self._BaselineParameters()
        kept = KM.Parameters("[]")
        for i in range(parameters["loads_process_list"].size()):
            process = parameters["loads_process_list"][i]
            if "Uplift" not in process["process_name"].GetString():
                kept.Append(process)
        parameters.RemoveValue("loads_process_list")
        parameters.AddValue("loads_process_list", kept)

        coupling_calls = []
        original = _RecordingDamAnalysis._SolveWithUpliftCoupling

        class _Probe(_RecordingDamAnalysis):
            def _SolveWithUpliftCoupling(self):
                coupling_calls.append(True)
                return original(self)

        with KratosUnittest.WorkFolderScope(_FIXTURE_DIR, __file__):
            analysis = self._Run(parameters, _Probe)

        self.assertFalse(analysis._use_uplift_coupling)
        self.assertEqual(coupling_calls, [])
        state = analysis._CoupledState()
        self.assertIsNone(state["front"])
        for pressure in state["pressures"]:
            self.assertAlmostEqual(pressure, 0.0, delta=1.0e-15)


if __name__ == "__main__":
    KratosUnittest.main()
