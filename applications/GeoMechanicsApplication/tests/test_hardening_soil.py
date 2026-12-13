import math
from pathlib import Path

import KratosMultiphysics as Kratos
import KratosMultiphysics.GeoMechanicsApplication as Geo
import KratosMultiphysics.KratosUnittest as KratosUnittest
from KratosMultiphysics.GeoMechanicsApplication import geomechanics_analysis

import test_helper


MESHES = {
    "plane_strain": "test_element_lab/test_dss/common/mesh",
    "axisymmetric": "test_element_lab/test_crs/common/mesh",
    "3d": "compressibility_tests/upw_small_strain_diff_order/single_element",
}
INPUTS = Path(__file__).parent / "test_element_lab" / "hardening_soil"


def point_values(model):
    part = model["PorousDomain.Soil"]
    values = []
    for element in part.Elements:
        stresses = element.CalculateOnIntegrationPoints(
            Kratos.CAUCHY_STRESS_VECTOR, part.ProcessInfo)
        history = element.CalculateOnIntegrationPoints(
            Geo.STATE_VARIABLES, part.ProcessInfo)
        if len(stresses) != len(history):
            raise ValueError("Missing integration point history")
        values.extend(zip(stresses, history))
    return values


class OedometerStage(geomechanics_analysis.GeoMechanicsAnalysis):
    """Impose zero lateral strain and prescribe top settlement per stage."""

    def __init__(self, model, mesh, strains, material, k0=False):
        self.strains = strains
        self.results = []
        project = INPUTS / "ProjectParameters.json"
        parameters = Kratos.Parameters(project.read_text(encoding="utf-8"))
        solver = parameters["solver_settings"]
        solver["domain_size"].SetInt(3 if mesh == "3d" else 2)
        mesh_file = solver["model_import_settings"]["input_filename"]
        mesh_file.SetString(test_helper.get_file_path(MESHES[mesh]))
        settings = solver["material_import_settings"]
        settings["materials_filename"].SetString(str(material))
        if not k0:
            parameters["processes"].RemoveValue("auxiliary_process_list")
        start = 0.0
        if model.HasModelPart("PorousDomain"):
            start = model["PorousDomain"].ProcessInfo[Kratos.TIME]
        parameters["problem_data"]["start_time"].SetDouble(start)
        parameters["problem_data"]["end_time"].SetDouble(start + len(strains))
        super().__init__(model, parameters)

    def ModifyInitialGeometry(self):
        part = self.GetComputingModelPart()
        self.height = max(node.Y0 for node in part.Nodes)
        for node in part.Nodes:
            node.Fix(Kratos.WATER_PRESSURE)
            # Impose the oedometer constraint also at midside nodes. The
            # tied minor stresses admit a zero-stiffness lateral mode in H20.
            node.Fix(Kratos.DISPLACEMENT_X)
            node.Fix(Kratos.DISPLACEMENT_Z)
            if node.Y0 in (0.0, self.height):
                node.Fix(Kratos.DISPLACEMENT_Y)

    def ApplyBoundaryConditions(self):
        super().ApplyBoundaryConditions()
        displacement = -self.height * self.strains[len(self.results)]
        for node in self.GetComputingModelPart().Nodes:
            if node.Y0 == self.height:
                node.SetSolutionStepValue(Kratos.DISPLACEMENT_Y, displacement)

    def FinalizeSolutionStep(self):
        super().FinalizeSolutionStep()
        self.results.append(point_values(self.model))


def run_stage(model, mesh, strains, k0=False):
    suffix = "3d" if mesh == "3d" else "2d"
    name = "Elastic" if k0 else "HardeningSoil"
    material = INPUTS / f"MaterialParameters{name}_{suffix}.json"
    stage = OedometerStage(model, mesh, strains, material, k0)
    stage.Run()
    return stage.results


def restart(model):
    serializer = Kratos.StreamSerializer()
    serializer.Save("Model", model)
    restored = Kratos.Model()
    serializer.Load("Model", restored)
    return restored


class KratosGeoMechanicsHardeningSoilStageTests(KratosUnittest.TestCase):
    def assert_same_points(self, actual, expected):
        # 1e-8 of reference stress (kPa), p_ref/E50 and unit void ratio.
        scales = (0.005, 100.0, 1.0)
        self.assertEqual(len(actual), len(expected))
        for (stress, state), (ref_stress, ref_state) in zip(actual, expected):
            self.assertVectorAlmostEqual(stress, ref_stress, delta=1e-6)
            self.assertEqual(len(state), 3)
            for value, ref, scale in zip(state, ref_state, scales):
                self.assertAlmostEqual(value, ref, delta=1e-8 * scale)

    def assert_primary_compression(self, points, mesh, strain):
        # Integrate Eq. 37 from 100 kPa. On the K0 ray the hardening
        # functions B and p_c scale with stress to powers 1-m and 1.
        ratio = (1.0 + 0.35 * 16000.0 * strain / 100.0) ** (1.0 / 0.35)
        vertical = -100.0 * ratio
        lateral = vertical * (1.0 - math.sin(math.radians(34)))
        shear = [0.0] * (3 if mesh == "3d" else 1)
        stress = [lateral, vertical, lateral, *shear]
        # B and the enclosing cap at the reference stress (M = 1.23307020147).
        history = [0.00634905101694 * ratio ** 0.35, 77.3979821414 * ratio,
                   1.89 * math.exp(-strain) - 1.0]
        count = 8 if mesh == "3d" else 6
        self.assert_same_points(points, [(stress, history)] * count)

    def test_material_parameters(self):
        for dimension, size in ((2, 4), (3, 6)):
            with self.subTest(dimension=dimension):
                model = Kratos.Model()
                part = model.CreateModelPart("PorousDomain")
                part.CreateSubModelPart("Soil")
                filename = INPUTS / f"MaterialParametersHardeningSoil_{dimension}d.json"
                settings = Kratos.Parameters(
                    '{"Parameters": {"materials_filename": ""}}')
                settings["Parameters"]["materials_filename"].SetString(str(filename))
                Kratos.ReadMaterialsUtility(settings, model)
                properties = part.Properties[1]
                law = properties[Kratos.CONSTITUTIVE_LAW]
                self.assertTrue(law.IsIncremental())
                self.assertEqual(law.WorkingSpaceDimension(), dimension)
                self.assertEqual(law.GetStrainSize(), size)
                self.assertEqual(properties[Geo.GEO_HS_E50_REF], 20000.0)
                self.assertEqual(properties[Geo.GEO_HS_EOED_REF], 16000.0)
                self.assertEqual(properties[Geo.GEO_HS_EUR_REF], 60000.0)
                self.assertEqual(properties[Geo.GEO_HS_FAILURE_RATIO], 0.9)
                self.assertEqual(properties[Geo.GEO_HS_INITIAL_VOID_RATIO], 0.89)
                self.assertEqual(properties[Geo.GEO_HS_CRITICAL_VOID_RATIO], 1.0)

    def test_initial_stress_after_elastic_k0(self):
        for mesh in MESHES:
            with self.subTest(mesh=mesh):
                model = Kratos.Model()
                # E=90 MPa and nu=0.2 give a constrained modulus of 100 MPa.
                elastic = run_stage(model, mesh, [0.001], k0=True)[0]
                for _, history in elastic:
                    self.assertEqual(len(history), 0)
                points = run_stage(model, mesh, [0.0])[0]
                self.assert_primary_compression(points, mesh, 0.0)
                for node in model["PorousDomain"].Nodes:
                    displacement = node.GetSolutionStepValue(
                        Kratos.DISPLACEMENT_Y)
                    self.assertAlmostEqual(displacement, 0.0, delta=1e-12)

    def test_unloading_and_renewed_loading_across_stages(self):
        for mesh in MESHES:
            with self.subTest(mesh=mesh):
                # After unloading, stress alone cannot recover the maxima.
                first = [0.0, 0.0004, 0.0008, 0.0012, 0.001]
                second = [0.001, 0.0008, 0.0009, 0.0012, 0.0014, 0.0018]
                uninterrupted = Kratos.Model()
                run_stage(uninterrupted, mesh, [0.001], k0=True)
                reference = run_stage(uninterrupted, mesh, first + second)
                self.assert_primary_compression(reference[3], mesh, first[3])
                self.assert_primary_compression(
                    reference[-1], mesh, second[-1])
                reloaded = reference[len(first) + second.index(first[3])]
                self.assert_same_points(reloaded, reference[3])
                peak, unloaded = reference[3][0][1], reference[4][0][1]
                for i in (0, 1):
                    self.assertAlmostEqual(unloaded[i], peak[i], delta=1e-10)

                split = Kratos.Model()
                run_stage(split, mesh, [0.001], k0=True)
                checkpoint = run_stage(split, mesh, first)[-1]
                restored = restart(split)
                self.assert_same_points(point_values(restored), checkpoint)
                for model in (split, restored):
                    strains = [e - first[-1] for e in second]
                    continuation = run_stage(model, mesh, strains)
                    self.assertEqual(len(continuation), len(second))
                    for i, actual in enumerate(continuation, len(first)):
                        self.assert_same_points(actual, reference[i])

    def test_displacement_convergence_without_reactions(self):
        # The default displacement criterion can accept the updated
        # displacement without another assembly of the internal forces.
        for mesh in MESHES:
            with self.subTest(mesh=mesh):
                model = Kratos.Model()
                run_stage(model, mesh, [0.001], k0=True)
                suffix = "3d" if mesh == "3d" else "2d"
                material = INPUTS / f"MaterialParametersHardeningSoil_{suffix}.json"
                stage = OedometerStage(model, mesh, [0.001], material)
                settings = stage._GetSolver().settings
                settings["compute_reactions"].SetBool(False)
                settings["convergence_criterion"].SetString("displacement_criterion")
                stage.Run()

                # Starting a new stage with no further displacement must
                # recover stress and history at the same accepted strain.
                continued = run_stage(restart(model), mesh, [0.0])[0]
                self.assert_same_points(continued, stage.results[0])
                self.assert_primary_compression(continued, mesh, 0.001)

    def test_independent_integration_points(self):
        model = Kratos.Model()
        run_stage(model, "plane_strain", [0.001], k0=True)
        initial = run_stage(model, "plane_strain", [0.0008])[0]
        restored = restart(model)
        part = model["PorousDomain.Soil"]
        element = part.Elements[1]
        states = element.CalculateOnIntegrationPoints(
            Geo.STATE_VARIABLES, part.ProcessInfo)
        states[0][1] *= 1.1
        element.SetValuesOnIntegrationPoints(
            Geo.STATE_VARIABLES, states, 3, part.ProcessInfo)
        expected = [(initial[0][0], states[0]), *initial[1:]]
        self.assert_same_points(point_values(model), expected)
        self.assert_same_points(point_values(restored), initial)


if __name__ == "__main__":
    KratosUnittest.main()
