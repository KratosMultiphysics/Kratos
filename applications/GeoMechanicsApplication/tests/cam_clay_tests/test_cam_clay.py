import math
import tempfile
from pathlib import Path

import KratosMultiphysics as Kratos
import KratosMultiphysics.GeoMechanicsApplication as Geo
import KratosMultiphysics.KratosUnittest as KratosUnittest
from KratosMultiphysics.GeoMechanicsApplication.geomechanics_analysis import GeoMechanicsAnalysis


class KratosGeoMechanicsCamClayTests(KratosUnittest.TestCase):
    @staticmethod
    def _settings(law):
        settings = Kratos.Parameters(Path("ProjectParameters.json").read_text(encoding="utf-8"))
        materials = settings["solver_settings"]["material_import_settings"]
        materials["materials_filename"].SetString(f"MaterialParameters_{law}.json")
        return settings

    @staticmethod
    def _values(model, variable):
        part = model["PorousDomain"]
        return part.GetElement(1).CalculateOnIntegrationPoints(variable, part.ProcessInfo)

    def _check_specimen(self, law, case):
        with KratosUnittest.WorkFolderScope(case, __file__):
            model = Kratos.Model()
            GeoMechanicsAnalysis(model, self._settings(law)).Run()
            part = model["PorousDomain"]
            water = -part.GetNode(1).GetSolutionStepValue(Kratos.WATER_PRESSURE)
            area = math.pi if case == "axisymmetric" else 1.0
            reaction = sum(node.GetSolutionStepValue(Kratos.REACTION_Y)
                           for node in part.GetSubModelPart("Top").Nodes)
            stresses = self._values(model, Kratos.CAUCHY_STRESS_VECTOR)
            caps = self._values(model, Geo.GEO_PRECONSOLIDATION_STRESS)
            states = self._values(model, Geo.STATE_VARIABLES)
            self.assertEqual(len(stresses), 8 if case == "three_dimensional" else 4)
            self.assertEqual(len(caps), len(stresses))
            self.assertEqual(len(states), len(stresses))
            for stress, pc, state in zip(stresses, caps, states):
                p = -sum(stress[i] for i in range(3)) / 3
                q = stress[0] - stress[1]
                self.assertEqual(len(stress), 6 if case == "three_dimensional" else 4)
                self.assertEqual(len(state), 4 + len(stress))
                self.assertGreater(q, 0.0)
                self.assertAlmostEqual(stress[0], stress[2], places=8)
                self.assertAlmostEqual(reaction / area, stress[1] - water, places=7)
                self.assertAlmostEqual(pc, state[3], places=10)
                self.assertGreater(pc, 100.0)
                for i, value in enumerate(stress):
                    self.assertAlmostEqual(value, state[i + 4], places=8)
                ratio = q / (1.2 * p)
                self.assertAlmostEqual(pc / p, math.exp(ratio) if law == "CC" else 1 + ratio**2, places=9)

                volume = 0.01 * math.log(p / 100) + 0.03 * math.log(pc / 100)
                if case == "plane_strain":
                    self.assertAlmostEqual(volume, 0.02, places=10)
                else:
                    self.assertAlmostEqual(stress[0] - water, -100.0, places=7)
                if case == "axisymmetric":
                    self.assertGreater(water, 0.0)
                    self.assertAlmostEqual(volume, (0.6 / 1.e8 + 0.4 / 2.2e6) * water, places=10)
                else:
                    self.assertAlmostEqual(water, 0.0, places=10)

    def _check_restart(self, law):
        with KratosUnittest.WorkFolderScope("axisymmetric", __file__), tempfile.TemporaryDirectory() as tmp:
            control = Kratos.Model()
            GeoMechanicsAnalysis(control, self._settings(law)).Run()
            first = self._settings(law)
            first["problem_data"]["end_time"].SetDouble(0.5)
            model = Kratos.Model()
            GeoMechanicsAnalysis(model, first).Run()

            filename = str(Path(tmp) / "checkpoint")
            Kratos.FileSerializer(filename).Save("Model", model)
            restored = Kratos.Model()
            Kratos.FileSerializer(filename).Load("Model", restored)
            for actual, expected in zip(self._values(restored, Geo.STATE_VARIABLES),
                                        self._values(model, Geo.STATE_VARIABLES)):
                self.assertVectorAlmostEqual(actual, expected, 11)

            second = self._settings(law)
            second["problem_data"]["start_time"].SetDouble(0.5)
            second["solver_settings"]["reset_totals"].SetBool(True)
            # The second table prescribes only the displacement since the stage change.
            second["processes"]["constraints_process_list"][2]["Parameters"]["table"][1].SetInt(2)
            for continuation in (model, restored):
                GeoMechanicsAnalysis(continuation, second.Clone()).Run()
                for variable in (Geo.STATE_VARIABLES, Kratos.CAUCHY_STRESS_VECTOR):
                    for actual, expected in zip(self._values(continuation, variable), self._values(control, variable)):
                        self.assertVectorAlmostEqual(actual, expected, 8)
                for node in continuation["PorousDomain"].Nodes:
                    reference = control["PorousDomain"].GetNode(node.Id)
                    for variable in (Kratos.WATER_PRESSURE, Kratos.REACTION_Y):
                        self.assertAlmostEqual(node.GetSolutionStepValue(variable),
                                               reference.GetSolutionStepValue(variable), places=7)

    def _check_k0_stage(self, law):
        """The next stage adopts the K0 stress and keeps the preconsolidation pressure."""
        k0, cap = 0.5, 1000.0
        with KratosUnittest.WorkFolderScope("plane_strain", __file__), tempfile.TemporaryDirectory() as tmp:
            materials = Kratos.Parameters(Path(f"MaterialParameters_{law}.json").read_text(encoding="utf-8"))
            variables = materials["properties"][0]["Material"]["Variables"]
            variables["PRE_CONSOLIDATION_STRESS"].SetDouble(cap)
            variables.AddEmptyValue("K0_NC").SetDouble(k0)
            variables.AddEmptyValue("K0_MAIN_DIRECTION").SetInt(1)
            filename = Path(tmp) / "materials.json"
            filename.write_text(materials.PrettyPrintJsonString(), encoding="utf-8")

            first = self._settings(law)
            first["solver_settings"]["material_import_settings"]["materials_filename"].SetString(str(filename))
            second = first.Clone()
            first["problem_data"]["end_time"].SetDouble(0.5)
            first["processes"]["loads_process_list"].Append(Kratos.Parameters("""{
                "python_module": "apply_k0_procedure_process",
                "kratos_module": "KratosMultiphysics.GeoMechanicsApplication",
                "process_name": "ApplyK0ProcedureProcess",
                "Parameters": {"model_part_name": "PorousDomain.Soil"}
            }"""))
            model = Kratos.Model()
            GeoMechanicsAnalysis(model, first).Run()
            expected = [list(stress) for stress in self._values(model, Kratos.CAUCHY_STRESS_VECTOR)]
            for stress, state in zip(expected, self._values(model, Geo.STATE_VARIABLES)):
                self.assertAlmostEqual(stress[0], k0 * stress[1], places=9)
                # The stress in the law differs from the K0 stress until the next stage.
                self.assertGreater(abs(state[4] - stress[0]), 10.0)

            second["problem_data"]["start_time"].SetDouble(0.5)
            second["problem_data"]["end_time"].SetDouble(0.6)
            second["solver_settings"]["reset_totals"].SetBool(True)
            # Hold the top in place, so that the stresses stay constant.
            second["processes"]["constraints_process_list"][2]["Parameters"]["table"][1].SetInt(0)
            GeoMechanicsAnalysis(model, second).Run()
            for stress, state, reference in zip(self._values(model, Kratos.CAUCHY_STRESS_VECTOR),
                                                self._values(model, Geo.STATE_VARIABLES), expected):
                self.assertAlmostEqual(state[3], cap, places=9)
                for i, value in enumerate(reference):
                    self.assertAlmostEqual(stress[i], value, places=7)
                    self.assertAlmostEqual(state[i + 4], value, places=7)

    def test_cc_k0_stage(self):
        self._check_k0_stage("CC")

    def test_mcc_k0_stage(self):
        self._check_k0_stage("MCC")

    def test_cc_oedometer(self):
        self._check_specimen("CC", "plane_strain")

    def test_mcc_oedometer(self):
        self._check_specimen("MCC", "plane_strain")

    def test_cc_sealed_triaxial(self):
        self._check_specimen("CC", "axisymmetric")

    def test_mcc_sealed_triaxial(self):
        self._check_specimen("MCC", "axisymmetric")

    def test_cc_drained_triaxial(self):
        self._check_specimen("CC", "three_dimensional")

    def test_mcc_drained_triaxial(self):
        self._check_specimen("MCC", "three_dimensional")

    def test_cc_stage_and_disk_restart(self):
        self._check_restart("CC")

    def test_mcc_stage_and_disk_restart(self):
        self._check_restart("MCC")


if __name__ == "__main__":
    KratosUnittest.main()
