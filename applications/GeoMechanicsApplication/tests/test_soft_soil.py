import math
from pathlib import Path
from tempfile import TemporaryDirectory

import KratosMultiphysics as Kratos
import KratosMultiphysics.GeoMechanicsApplication as Geo
import KratosMultiphysics.KratosUnittest as KratosUnittest

from soft_soil.run import DIMENSIONS, run_stage


def settlement(part):
    return -part.GetNode(3).GetSolutionStepValue(Kratos.DISPLACEMENT_Y)


def values(part, variable):
    return part.GetElement(1).CalculateOnIntegrationPoints(variable, part.ProcessInfo)


class TestSoftSoil(KratosUnittest.TestCase):
    def test_named_material_inputs_and_trial_clock(self):
        compression, swelling, creep = 0.105, 0.016, 0.004
        props = Kratos.Properties(1)
        props.SetValue(Geo.GEO_MODIFIED_COMPRESSION_INDEX, compression)
        props.SetValue(Geo.GEO_MODIFIED_SWELLING_INDEX, swelling)
        props.SetValue(Geo.GEO_MODIFIED_CREEP_INDEX, creep)
        props.SetValue(Geo.GEO_CREEP_REFERENCE_TIME, 24.0)
        props.SetValue(Kratos.POISSON_RATIO, 0.25)
        props.SetValue(Geo.GEO_FRICTION_ANGLE, 30.0)
        props.SetValue(Geo.GEO_DILATANCY_ANGLE, 0.0)
        props.SetValue(Geo.GEO_COHESION, 0.0)
        props.SetValue(Geo.GEO_COMPRESSION_CAP_SIZE, 1.65)
        props.SetValue(Geo.GEO_PRECONSOLIDATION_STRESS, 100.0)
        props.SetValue(Geo.GEO_MAX_NUMBER_OF_SUB_STEPS, 256)

        law = Kratos.KratosGlobals.Kernel.GetConstitutiveLaw("GeoSoftSoilCreepLawPlaneStrain").Clone()
        info = Kratos.ProcessInfo()
        info[Kratos.DELTA_TIME] = 24.0
        stress = Kratos.Vector([-100.0, -100.0, -100.0, 0.0])
        strain = Kratos.Vector([0.0] * 4)
        flags = Kratos.Flags()
        flags.Set(Kratos.ConstitutiveLaw.COMPUTE_STRESS, True)
        params = Kratos.ConstitutiveLawParameters()
        params.SetMaterialProperties(props)
        params.SetProcessInfo(info)
        params.SetStressVector(stress)
        params.SetStrainVector(strain)
        params.SetOptions(flags)
        law.InitializeMaterialResponseCauchy(params)

        # One day of relaxation at fixed strain, with the material clock in hours.
        volume = creep * swelling / compression * math.log1p(compression / swelling)
        expected_stress = -100.0 * math.exp(-volume / swelling)
        expected_cap = 100.0 * math.exp(volume / (compression - swelling))
        for _ in range(3):
            law.CalculateMaterialResponseCauchy(params)
            self.assertAlmostEqual(stress[0], expected_stress, places=8)
            self.assertEqual(law.GetValue(Geo.GEO_CREEP_TIME), 0.0)
        law.FinalizeMaterialResponseCauchy(params)
        self.assertEqual(law.GetValue(Geo.GEO_CREEP_TIME), 24.0)
        self.assertAlmostEqual(law.GetValue(Geo.GEO_EQUIVALENT_PRECONSOLIDATION_PRESSURE),
                               expected_cap, places=8)

    def test_paired_holds(self):
        for law in ("SS", "SSC"):
            for dimension in DIMENSIONS:
                for pressure in (0.0, -2.0, None):
                    with self.subTest(law=law, dimension=dimension, pressure=pressure):
                        model = Kratos.Model()
                        part = run_stage(model, law, dimension, water_pressure=pressure)
                        water = part.GetNode(3).GetSolutionStepValue(Kratos.WATER_PRESSURE)
                        for stress in values(part, Kratos.CAUCHY_STRESS_VECTOR):
                            self.assertAlmostEqual(stress[1] + water, -105.0, places=7)
                        reaction = sum(node.GetSolutionStepValue(Kratos.REACTION_Y)
                                       for node in part.GetSubModelPart("Base").Nodes)
                        area = math.pi if dimension == "Axisymmetric" else 1.0
                        self.assertAlmostEqual(reaction / area, 105.0, places=7)
                        if pressure is None:
                            # Sealed, saturated, unit Biot coefficient. Fluid storage balances compression.
                            storage = 0.4 / 2.2e6 + 0.6 / 1.0e9
                            self.assertAlmostEqual(settlement(part), -water * storage, places=10)
                        elif pressure == 0.0:
                            expected = 0.000904216184 if law == "SS" else 0.001903231934
                            self.assertAlmostEqual(settlement(part), expected, places=10)
                        else:
                            self.assertAlmostEqual(water, pressure)

    def test_staged_hold_and_disk_restart(self):
        for law in ("SS", "SSC"):
            for dimension in DIMENSIONS:
                with self.subTest(law=law, dimension=dimension), TemporaryDirectory() as directory:
                    full_model = Kratos.Model()
                    full = run_stage(full_model, law, dimension)
                    staged = Kratos.Model()
                    first = run_stage(staged, law, dimension, end=0.5)
                    initial_settlement = settlement(first)
                    checkpoint = str(Path(directory) / "hold")
                    Kratos.FileSerializer(checkpoint).Save("Model", staged)
                    restored = Kratos.Model()
                    Kratos.FileSerializer(checkpoint).Load("Model", restored)
                    for model in (staged, restored):
                        part = run_stage(model, law, dimension, start=0.5, reset_totals=True)
                        self.assertAlmostEqual(initial_settlement + settlement(part), settlement(full), places=10)
                        self.assertAlmostEqual(part.ProcessInfo[Kratos.TIME], 1.0)
                        for variable in (Kratos.CAUCHY_STRESS_VECTOR, Kratos.KratosGlobals.GetVariable("STATE_VARIABLES")):
                            self.assertEqual(len(values(part, variable)), len(values(full, variable)))
                            for actual, expected in zip(values(part, variable), values(full, variable)):
                                self.assertVectorAlmostEqual(actual, expected, places=7)
                        if law == "SSC":
                            for time in values(part, Geo.GEO_CREEP_TIME):
                                self.assertAlmostEqual(time, 1.0)
                            self.assertGreater(settlement(part), 0.0)
                        else:
                            self.assertAlmostEqual(settlement(part), 0.0, places=10)


if __name__ == "__main__":
    KratosUnittest.main()
