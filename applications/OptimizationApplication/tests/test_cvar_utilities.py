import numpy as np

import KratosMultiphysics as Kratos
import KratosMultiphysics.KratosUnittest as kratos_unittest
import KratosMultiphysics.OptimizationApplication as KratosOA
from KratosMultiphysics.OptimizationApplication.controls.cvar_control import CVaRControl
from KratosMultiphysics.OptimizationApplication.responses.response_function import ResponseFunction
from KratosMultiphysics.OptimizationApplication.utilities.optimization_problem import OptimizationProblem
from KratosMultiphysics.OptimizationApplication.utilities.cvar_utilities import (
    NormalizeScenarioWeights,
    ComputeExactSampleVaRAndCVaR,
    EvaluateCVaRAndWeights,
    AccumulateCVaRGradients,
)


class _QuadraticScenarioResponse(ResponseFunction):
    """Synthetic quadratic scenario response: f_s(x) = a_s * (x_0 - c_s)^2 + b_s."""

    def __init__(self, name: str, model_part: Kratos.ModelPart, coeff_a: float, center: float, offset_b: float) -> None:
        super().__init__(name)
        self.model_part = model_part
        self.coeff_a = coeff_a
        self.center = center
        self.offset_b = offset_b

    def Initialize(self) -> None:
        pass

    def Check(self) -> None:
        pass

    def Finalize(self) -> None:
        pass

    def GetImplementedPhysicalKratosVariables(self):
        return [KratosOA.CUSTOM_DESIGN_VARIABLE]

    def GetInfluencingModelPart(self) -> Kratos.ModelPart:
        return self.model_part

    def CalculateValue(self) -> float:
        ta = Kratos.TensorAdaptors.VariableTensorAdaptor(self.model_part.Nodes, KratosOA.CUSTOM_DESIGN_VARIABLE)
        ta.CollectData()
        x_val = float(ta.data[0])
        return self.coeff_a * (x_val - self.center) ** 2 + self.offset_b

    def CalculateGradient(self, physical_variable_gradient_map) -> None:
        ta = Kratos.TensorAdaptors.VariableTensorAdaptor(self.model_part.Nodes, KratosOA.CUSTOM_DESIGN_VARIABLE)
        ta.CollectData()
        x_val = float(ta.data[0])
        grad_x = 2.0 * self.coeff_a * (x_val - self.center)
        combined_ta = physical_variable_gradient_map[KratosOA.CUSTOM_DESIGN_VARIABLE]
        for sub_ta in combined_ta.GetTensorAdaptors():
            sub_ta.data[:] = grad_x
        Kratos.TensorAdaptors.DoubleCombinedTensorAdaptor(combined_ta, perform_collect_data_recursively=False, copy=False).CollectData()


class TestCVaRControlAndUtilities(kratos_unittest.TestCase):
    def test_CVaRControlUpdateAndGradient(self):
        model = Kratos.Model()
        opt_problem = OptimizationProblem()
        params = Kratos.Parameters("""{
            "initial_value": 0.35
        }""")
        ctrl = CVaRControl("alpha_ctrl", model, params, opt_problem)
        opt_problem.AddComponent(ctrl)
        ctrl.Initialize()

        self.assertEqual(len(model.GetModelPartNames()), 0)
        self.assertIsInstance(ctrl.GetEmptyField().GetContainer(), Kratos.NodesArray)
        self.assertEqual(len(ctrl.GetEmptyField().GetContainer()), 1)
        self.assertAlmostEqual(float(ctrl.GetControlField().data[0]), 0.35, places=6)

        ctrl_field = ctrl.GetControlField()
        unit_phys = ctrl.GetEmptyField()
        unit_phys.data[0] = 1.0
        mapped = ctrl.MapGradient({KratosOA.CVAR_THRESHOLD: unit_phys})
        self.assertAlmostEqual(float(mapped.data[0]), 1.0, places=12)

        updated_field = ctrl_field.Clone()
        updated_field.data[0] = 0.50
        self.assertTrue(ctrl.Update(updated_field))
        self.assertAlmostEqual(float(ctrl.GetControlField().data[0]), 0.50, places=12)
        self.assertFalse(ctrl.Update(updated_field))

    def test_EvaluateCVaRAndWeightsFD(self):
        weights = NormalizeScenarioWeights([1.0, 2.0, 3.0, 4.0], 4)
        self.assertAlmostEqual(float(np.sum(weights)), 1.0, places=12)
        uniform = NormalizeScenarioWeights([], 4)
        self.assertVectorAlmostEqual(uniform, [0.25, 0.25, 0.25, 0.25])

        scenario_values = np.array([0.10, 0.25, 0.40, 0.80], dtype=np.float64)
        alpha = 0.30
        delta = 1e-6

        for tail_mode, smoothing_lambda in [("upper", 0.05), ("lower", 0.05), ("upper", 0.0)]:
            _, gamma, dF_dalpha, _ = EvaluateCVaRAndWeights(
                scenario_values, weights, alpha, 0.70, smoothing_lambda, tail_mode
            )

            # Central FD w.r.t. each scenario value.
            for i_scenario in range(scenario_values.size):
                v_plus = scenario_values.copy()
                v_plus[i_scenario] += delta
                val_plus, _, _, _ = EvaluateCVaRAndWeights(v_plus, weights, alpha, 0.70, smoothing_lambda, tail_mode)
                v_minus = scenario_values.copy()
                v_minus[i_scenario] -= delta
                val_minus, _, _, _ = EvaluateCVaRAndWeights(v_minus, weights, alpha, 0.70, smoothing_lambda, tail_mode)
                self.assertAlmostEqual((val_plus - val_minus) / (2.0 * delta), float(gamma[i_scenario]), places=5)

            # Central FD w.r.t. alpha threshold.
            val_plus, _, _, _ = EvaluateCVaRAndWeights(scenario_values, weights, alpha + delta, 0.70, smoothing_lambda, tail_mode)
            val_minus, _, _, _ = EvaluateCVaRAndWeights(scenario_values, weights, alpha - delta, 0.70, smoothing_lambda, tail_mode)
            self.assertAlmostEqual((val_plus - val_minus) / (2.0 * delta), dF_dalpha, places=5)

    def test_SoftPlusConvergenceToExactCVaR(self):
        scenario_values = np.array([0.10, 0.20, 0.30, 0.50, 0.70], dtype=np.float64)
        weights = NormalizeScenarioWeights([], scenario_values.size)
        exact_var, exact_cvar = ComputeExactSampleVaRAndCVaR(scenario_values, weights, 0.80, "upper")
        self.assertAlmostEqual(exact_var, 0.50, places=12)
        self.assertAlmostEqual(exact_cvar, 0.70, places=12)

        prev_err = 1e9
        for lam in [0.1, 0.01, 0.001]:
            val, _, _, _ = EvaluateCVaRAndWeights(scenario_values, weights, exact_var, 0.80, lam, "upper")
            err = abs(val - exact_cvar)
            self.assertLess(err, prev_err)
            prev_err = err
        self.assertLess(prev_err, 5e-3)

    def test_AccumulateCVaRGradientsMultipleControls(self):
        model = Kratos.Model()
        opt_problem = OptimizationProblem()
        design_mp = model.CreateModelPart("design_mp")
        design_mp.CreateNewNode(1, 0.0, 0.0, 0.0).SetValue(KratosOA.CUSTOM_DESIGN_VARIABLE, 0.5)

        cvar_a = CVaRControl("cvar_a", model, Kratos.Parameters("""{}"""), opt_problem)
        cvar_b = CVaRControl("cvar_b", model, Kratos.Parameters("""{}"""), opt_problem)
        opt_problem.AddComponent(cvar_a)
        opt_problem.AddComponent(cvar_b)
        cvar_a.Initialize()
        cvar_b.Initialize()

        sub_responses = [
            _QuadraticScenarioResponse("s_0", design_mp, 1.0, 0.0, 0.1),
            _QuadraticScenarioResponse("s_1", design_mp, 2.0, 0.0, 0.4),
        ]
        gamma = np.array([0.25, 0.75], dtype=np.float64)
        dF_dalpha = -0.35

        design_ta = Kratos.TensorAdaptors.VariableTensorAdaptor(design_mp.Nodes, KratosOA.CUSTOM_DESIGN_VARIABLE)
        cvar_ta_a = cvar_a.GetEmptyField()
        cvar_ta_b = cvar_b.GetEmptyField()
        grad_map = {
            KratosOA.CUSTOM_DESIGN_VARIABLE: Kratos.TensorAdaptors.DoubleCombinedTensorAdaptor(
                [design_ta], perform_collect_data_recursively=False, perform_store_data_recursively=False, copy=False
            ),
            KratosOA.CVAR_THRESHOLD: Kratos.TensorAdaptors.DoubleCombinedTensorAdaptor(
                [cvar_ta_a, cvar_ta_b], perform_collect_data_recursively=False, perform_store_data_recursively=False, copy=False
            ),
        }

        AccumulateCVaRGradients(
            sub_responses,
            gamma,
            dF_dalpha,
            KratosOA.CVAR_THRESHOLD,
            cvar_a.GetEmptyField().GetContainer(),
            grad_map,
            opt_problem,
        )

        # Expected d/dx = 0.25 * (2*1*0.5) + 0.75 * (2*2*0.5) = 0.25 + 1.50 = 1.75.
        self.assertAlmostEqual(float(design_ta.data[0]), 1.75, places=12)
        self.assertAlmostEqual(float(cvar_ta_a.data[0]), dF_dalpha, places=12)
        self.assertAlmostEqual(float(cvar_ta_b.data[0]), 0.0, places=12)


if __name__ == "__main__":
    kratos_unittest.main()
