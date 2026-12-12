import os
import tempfile

import KratosMultiphysics as KM
import KratosMultiphysics.KratosUnittest as KratosUnittest
from KratosMultiphysics.MeshingApplication.mmg_process import MmgProcess


class TestMmgProcess(KratosUnittest.TestCase):
    def setUp(self):
        self.model = KM.Model()
        self.part = self.model.CreateModelPart("Thermal")
        self.part.ProcessInfo[KM.DOMAIN_SIZE] = 2
        self.part.AddNodalSolutionStepVariable(KM.TEMPERATURE)
        self.settings = KM.Parameters("""{
            "model_part_name": "Thermal",
            "strategy": "hessian",
            "hessian_strategy_parameters": {"metric_variable": ["TEMPERATURE"]},
            "initial_step": 2,
            "step_frequency": 2,
            "automatic_remesh": false,
            "enforce_current": false,
            "minimal_size": 0.1,
            "maximal_size": 0.2,
            "echo_level": 0
        }""")

    def _create_mesh(self):
        prop = self.part.CreateNewProperties(1)
        for i, (x, y) in enumerate([(0, 0), (1, 0), (1, 1), (0, 1), (0.5, 0.5)], 1):
            self.part.CreateNewNode(i, x, y, 0.0)
        for i, edge in enumerate(([1, 2], [2, 3], [3, 4], [4, 1]), 1):
            self.part.CreateNewElement("Element2D3N", i, edge + [5], prop)
            self.part.CreateNewCondition("LineCondition2D2N", i, edge, prop)
        for name, condition_id in [("Hot", 4), ("Cold", 2)]:
            boundary = self.part.CreateSubModelPart(name)
            boundary.AddConditions([condition_id])
            boundary.AddNodes([node.Id for node in self.part.GetCondition(condition_id).GetGeometry()])

    def test_remeshing_steps(self):
        self.assertEqual(self._remeshing_steps(), [2, 4, 6, 8, 10])

    def test_repeated_initialization(self):
        self.assertEqual(self._remeshing_steps(reinitialize=True), [2, 4, 6, 8, 10])

    def _remeshing_steps(self, reinitialize=False):
        self._create_mesh()
        process = MmgProcess(self.model, self.settings)
        process.ExecuteInitialize()
        remeshed_steps = []
        for step in range(1, 11):
            self.part.ProcessInfo[KM.STEP] = step
            self.part.CloneTimeStep(float(step))
            process.ExecuteInitializeSolutionStep()
            if reinitialize and step == 3:
                # A solver can reinitialize the processes after the previous remesh.
                process.ExecuteInitializeSolutionStep()
            if self.part.Is(KM.MODIFIED):
                remeshed_steps.append(step)
            process.ExecuteFinalizeSolutionStep()
        process.ExecuteFinalize()
        return remeshed_steps

    @KratosUnittest.skipIfApplicationsNotAvailable("ConvectionDiffusionApplication")
    def test_remeshed_temperature(self):
        from KratosMultiphysics.ConvectionDiffusionApplication.convection_diffusion_analysis import ConvectionDiffusionAnalysis

        parameters = KM.Parameters("""{
            "problem_data": {"parallel_type": "OpenMP", "echo_level": 0, "start_time": 0.0, "end_time": 2.0},
            "solver_settings": {
                "model_part_name": "Thermal", "solver_type": "stationary", "domain_size": 2,
                "element_replace_settings": {"element_name": "LaplacianElement", "condition_name": "ThermalFace"},
                "reform_dofs_at_each_step": true
            },
            "processes": {
                "constraints_process_list": [{
                    "python_module": "assign_scalar_variable_process", "kratos_module": "KratosMultiphysics",
                    "Parameters": {"model_part_name": "Thermal.Hot", "variable_name": "TEMPERATURE", "value": 1000.0}
                }, {
                    "python_module": "assign_scalar_variable_process", "kratos_module": "KratosMultiphysics",
                    "Parameters": {"model_part_name": "Thermal.Cold", "variable_name": "TEMPERATURE", "value": 0.0}
                }],
                "meshing_adaptation_process": [{
                    "python_module": "mmg_process", "kratos_module": "KratosMultiphysics.MeshingApplication"
                }]
            }
        }""")
        parameters["processes"]["meshing_adaptation_process"][0].AddValue("Parameters", self.settings)
        analysis = ConvectionDiffusionAnalysis(self.model, parameters)
        self._create_mesh()
        KM.VariableUtils().SetVariable(KM.CONDUCTIVITY, 1.0, self.part.Nodes)
        analysis.Initialize()
        for step in (1, 2):
            analysis.time = analysis._AdvanceTime()
            analysis.InitializeSolutionStep()
            if step == 2:
                self._check_boundaries(self.part)
                self._check_temperature(self.part)
                with tempfile.TemporaryDirectory() as directory:
                    path = os.path.join(directory, "remeshed")
                    KM.ModelPartIO(path, KM.IO.WRITE).WriteModelPart(self.part)
                    restored = self.model.CreateModelPart("Restored")
                    for name in self.part.GetHistoricalVariablesNames():
                        restored.AddNodalSolutionStepVariable(KM.KratosGlobals.GetVariable(name))
                    KM.ModelPartIO(path).ReadModelPart(restored)
                    self._check_boundaries(restored)
            analysis.SolveSolutionStep()
            self._check_temperature(self.part)
            analysis.FinalizeSolutionStep()
        analysis.Finalize()

    def _check_temperature(self, part):
        for node in part.Nodes:
            self.assertAlmostEqual(node.GetSolutionStepValue(KM.TEMPERATURE), 1000.0 * (1.0 - node.X))

    def _check_boundaries(self, part):
        for name, x, value in [("Hot", 0.0, 1000.0), ("Cold", 1.0, 0.0)]:
            boundary = part.GetSubModelPart(name)
            self.assertGreater(boundary.NumberOfNodes(), 2)
            self.assertEqual({node.Id for node in boundary.Nodes}, {node.Id for node in part.Nodes if node.X == x})
            for node in boundary.Nodes:
                self.assertTrue(node.IsFixed(KM.TEMPERATURE))
                self.assertEqual(node.GetSolutionStepValue(KM.TEMPERATURE), value)


if __name__ == "__main__":
    KratosUnittest.main()
