import KratosMultiphysics as Kratos
import KratosMultiphysics.KratosUnittest as KratosUnittest

from KratosMultiphysics.kratos_utilities import DeleteFileIfExisting
from KratosMultiphysics.OptimizationApplication.optimization_analysis import OptimizationAnalysis
from KratosMultiphysics.compare_two_files_check_process import CompareTwoFilesCheckProcess
import os

# Temporaly failing
# @KratosUnittest.skipIf(True, "Temporaly Failing")
class TestRelaxedGradientProjectionAnalysis(KratosUnittest.TestCase):
    def test_gradient_projection_analysis(self):
        with KratosUnittest.WorkFolderScope(".", __file__):
            with open("optimization_parameters.json", "r") as file_input:
                parameters = Kratos.Parameters(file_input.read())

            model = Kratos.Model()
            analysis = OptimizationAnalysis(model, parameters)
            analysis.Run()

            CompareTwoFilesCheckProcess(Kratos.Parameters("""
            {
                "reference_file_name"   : "summary_orig.csv",
                "output_file_name"      : "summary.csv",
                "remove_output_file"    : true,
                "comparison_type"       : "csv_file",
                "tolerance"             : 1e-6,
                "relative_tolerance"    : 1e-6
            }""")).Execute()

    def test_gradient_projection_components(self):
        with KratosUnittest.WorkFolderScope(".", __file__):
            with open("optimization_parameters.json", "r") as file_input:
                parameters = Kratos.Parameters(file_input.read())

            model = Kratos.Model()
            analysis = OptimizationAnalysis(model, parameters)

            analysis.Initialize()
            analysis.Check()
            algorithm = analysis.GetAlgorithm()
            algorithm.Initialize()
            active_constraints = algorithm.GetConstraintsList()
            constraint = active_constraints[0]
            control_field = algorithm.GetCurrentControlField()
            value = constraint.CalculateStandardizedValue(control_field)
            w = constraint.ComputeW()
            self.assertAlmostEqual(w, 1.0)
            cta = Kratos.TensorAdaptors.DoubleCombinedTensorAdaptor(control_field, perform_store_data_recursively=False)
            cta.data[:] *= 2.0
            cta.StoreData()
            value = constraint.CalculateStandardizedValue(cta)
            constraint.UpdateBufferSize()
            w = constraint.ComputeW()
            self.assertAlmostEqual(w, 0.0)
            self.assertAlmostEqual(constraint.BSF, 2.0)
            self.assertAlmostEqual(constraint.BSF_init, 2.0)
            self.assertAlmostEqual(constraint.CBV, 0.0)
            self.assertAlmostEqual(constraint.BS, 1e-6, 3)
            self.assertAlmostEqual(constraint.max_w_c, 10)
            self.assertAlmostEqual(constraint.CF, 1)

    def test_equality_constraint_w_and_inner_loop_accumulation(self):
        with KratosUnittest.WorkFolderScope(".", __file__):
            import numpy as np
            with open("optimization_parameters.json", "r") as file_input:
                parameters = Kratos.Parameters(file_input.read())
            parameters["algorithm_settings"]["constraints"][0]["type"].SetString("=")

            model = Kratos.Model()
            analysis = OptimizationAnalysis(model, parameters)
            analysis.Initialize()
            analysis.Check()
            algorithm = analysis.GetAlgorithm()
            algorithm.Initialize()

            constraint = algorithm.GetConstraintsList()[0]
            control_field = algorithm.GetCurrentControlField()
            ref_val = constraint.CalculateStandardizedValue(control_field)
            self.assertAlmostEqual(ref_val, 0.0)

            # Symmetric positive and negative violations must produce identical w > 1 and w_c > 0.
            constraint.BS = 100.0
            constraint._StandardizedRGPConstraint__buffered_data.SetValue("value", constraint.GetReferenceValue() + 200.0, 0, overwrite=True)
            w_pos = constraint.ComputeW()
            constraint._StandardizedRGPConstraint__buffered_data.SetValue("value", constraint.GetReferenceValue() - 200.0, 0, overwrite=True)
            w_neg = constraint.ComputeW()
            self.assertAlmostEqual(w_pos, 3.0)
            self.assertAlmostEqual(w_neg, 3.0)
            self.assertGreater(constraint.Compute_W_correction(w_neg), 0.0)
            self.assertTrue(constraint.IsSatisfied(0.0))

            # Check inner-loop w accumulation, signed equality prediction, and overshoot damping.
            w_r, w_c = algorithm.ComputeBufferCoefficients()
            obj_grad = control_field.Clone()
            obj_grad.data[:] = 1.0
            constr_grad = control_field.Clone()
            constr_grad.data[:] = 0.0
            constr_grad.data[0] = 1.0

            # Negative standardized value (-200): restoration step (+50 * grad) increases g toward 0.0.
            update = control_field.Clone()
            update.data[:] = 0.0
            update.data[0] = -50.0
            prev_wc = w_c[0]
            self.assertFalse(algorithm.CheckLinearizedConstraints([constr_grad], update, w_r, w_c))
            self.assertGreater(w_c[0], prev_wc)
            prev_wc = w_c[0]
            self.assertFalse(algorithm.CheckLinearizedConstraints([constr_grad], update, w_r, w_c))
            self.assertGreater(w_c[0], prev_wc)

            # Exact restoration step (-200 * (-grad) with grad_sign = -1 -> predicted 0.0) is satisfied.
            update.data[0] = -200.0
            self.assertTrue(algorithm.CheckLinearizedConstraints([constr_grad], update, w_r, w_c))

            # Overshooting past 0.0 (-300 -> predicted +100) reduces w (floored at 1.0).
            update.data[0] = -300.0
            prev_wc = w_c[0]
            self.assertFalse(algorithm.CheckLinearizedConstraints([constr_grad], update, w_r, w_c))
            self.assertLess(w_c[0], prev_wc)

            # ComputeSearchDirection must keep projected_direction orthogonal to equality gradient even if lambda > 0.
            algorithm.ComputeSearchDirection(obj_grad, [constr_grad], w_r, w_c)
            pdir = algorithm.algorithm_data.GetBufferedData()["projected_direction"]
            self.assertAlmostEqual(float(np.dot(pdir.data.ravel(), constr_grad.data.ravel())), 0.0, places=10)

            algorithm._optimization_problem.AdvanceStep()
            cta = Kratos.TensorAdaptors.DoubleCombinedTensorAdaptor(control_field, perform_store_data_recursively=False)
            cta.data[:] *= 0.001
            cta.StoreData()
            value = constraint.CalculateStandardizedValue(cta)
            constraint.UpdateBufferSize()
            w = constraint.ComputeW()
            self.assertAlmostEqual(w, 0.6714966387273962)
            self.assertAlmostEqual(constraint.BSF, 2.0)
            self.assertAlmostEqual(constraint.BSF_init, 2.0)
            self.assertAlmostEqual(constraint.CBV, 0.0)
            self.assertAlmostEqual(int(constraint.BS), 4885031)
            self.assertAlmostEqual(constraint.max_w_c, 10)
            self.assertAlmostEqual(constraint.CF, 1)

    def test_equality_constraint_w_and_inner_loop_accumulation(self):
        with KratosUnittest.WorkFolderScope(".", __file__):
            import numpy as np
            with open("optimization_parameters.json", "r") as file_input:
                parameters = Kratos.Parameters(file_input.read())
            parameters["algorithm_settings"]["constraints"][0]["type"].SetString("=")

            model = Kratos.Model()
            analysis = OptimizationAnalysis(model, parameters)
            analysis.Initialize()
            analysis.Check()
            algorithm = analysis.GetAlgorithm()
            algorithm.Initialize()

            constraint = algorithm.GetConstraintsList()[0]
            control_field = algorithm.GetCurrentControlField()
            ref_val = constraint.CalculateStandardizedValue(control_field)
            self.assertAlmostEqual(ref_val, 0.0)

            # Symmetric positive and negative violations must produce identical w > 1 and w_c > 0.
            constraint.BS = 100.0
            constraint._StandardizedRGPConstraint__buffered_data.SetValue("value", constraint.GetReferenceValue() + 200.0, 0, overwrite=True)
            w_pos = constraint.ComputeW()
            constraint._StandardizedRGPConstraint__buffered_data.SetValue("value", constraint.GetReferenceValue() - 200.0, 0, overwrite=True)
            w_neg = constraint.ComputeW()
            self.assertAlmostEqual(w_pos, 3.0)
            self.assertAlmostEqual(w_neg, 3.0)
            self.assertGreater(constraint.Compute_W_correction(w_neg), 0.0)
            self.assertTrue(constraint.IsSatisfied(0.0))

            # Check inner-loop w accumulation, signed equality prediction, and overshoot damping.
            w_r, w_c = algorithm.ComputeBufferCoefficients()
            obj_grad = control_field.Clone()
            obj_grad.data[:] = 1.0
            constr_grad = control_field.Clone()
            constr_grad.data[:] = 0.0
            constr_grad.data[0] = 1.0

            # Negative standardized value (-200): restoration step (+50 * grad) increases g toward 0.0.
            update = control_field.Clone()
            update.data[:] = 0.0
            update.data[0] = -50.0
            prev_wc = w_c[0]
            self.assertFalse(algorithm.CheckLinearizedConstraints([constr_grad], update, w_r, w_c))
            self.assertGreater(w_c[0], prev_wc)
            prev_wc = w_c[0]
            self.assertFalse(algorithm.CheckLinearizedConstraints([constr_grad], update, w_r, w_c))
            self.assertGreater(w_c[0], prev_wc)

            # Exact restoration step (-200 * (-grad) with grad_sign = -1 -> predicted 0.0) is satisfied.
            update.data[0] = -200.0
            self.assertTrue(algorithm.CheckLinearizedConstraints([constr_grad], update, w_r, w_c))

            # Overshooting past 0.0 (-300 -> predicted +100) reduces w (floored at 1.0).
            update.data[0] = -300.0
            prev_wc = w_c[0]
            self.assertFalse(algorithm.CheckLinearizedConstraints([constr_grad], update, w_r, w_c))
            self.assertLess(w_c[0], prev_wc)

            # ComputeSearchDirection must keep projected_direction orthogonal to equality gradient even if lambda > 0.
            algorithm.ComputeSearchDirection(obj_grad, [constr_grad], w_r, w_c)
            pdir = algorithm.algorithm_data.GetBufferedData()["projected_direction"]
            self.assertAlmostEqual(float(np.dot(pdir.data.ravel(), constr_grad.data.ravel())), 0.0, places=10)


    @classmethod
    def tearDownClass(cls) -> None:
        with KratosUnittest.WorkFolderScope(".", __file__):
            DeleteFileIfExisting("Structure.time")

if __name__ == "__main__":
    KratosUnittest.main()

