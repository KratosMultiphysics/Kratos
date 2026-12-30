"""Compare the Cam Clay, Soft Soil and Hardening Soil laws with closed-form
results from the publications. The expected values use only the equations
quoted in each test, never the reference data of the implementation.
"""

import math

import KratosMultiphysics as Kratos
import KratosMultiphysics.GeoMechanicsApplication  # Registers the laws and variables
import KratosMultiphysics.KratosUnittest as KratosUnittest

PHI = math.radians(35.0)
SAND = {
    "GEO_COHESION": 0.0,
    "GEO_FRICTION_ANGLE": 35.0,
    "GEO_DILATANCY_ANGLE": 0.0,
    "GEO_HS_E50_REF": 30000.0,
    "GEO_HS_EOED_REF": 30000.0,
    "GEO_HS_EUR_REF": 90000.0,
    "GEO_HS_FAILURE_RATIO": 0.9,
    "GEO_PRESSURE_REFERENCE": 100.0,
    "GEO_MAXIMUM_MINOR_PRINCIPAL_STRESS": -0.01,
    "GEO_STRESS_DEPENDENCY_EXPONENT": 0.5,
    "POISSON_UNLOADING_RELOADING": 0.2,
    "K0_NC": 1.0 - math.sin(PHI),
}
SMALL_STRAIN = {"GEO_HS_G0_REF": 120000.0, "GEO_HS_GAMMA_0_7": 1.0e-4}
CAM_CLAY = {
    "CRITICAL_STATE_LINE": 1.2,
    "NORMAL_COMPRESSION_SLOPE": 0.04,
    "SWELLING_SLOPE": 0.01,
    "SHEAR_MODULUS": 5000.0,
}
SOFT_SOIL = {
    "GEO_MODIFIED_COMPRESSION_INDEX": 0.105,
    "GEO_MODIFIED_SWELLING_INDEX": 0.016,
    "POISSON_RATIO": 0.25,
    "GEO_FRICTION_ANGLE": 30.0,
    "GEO_DILATANCY_ANGLE": 0.0,
    "GEO_COHESION": 0.0,
    "K0_NC": 0.5,
}


class MaterialPoint:
    """One 3D integration point. Compression is positive in this interface."""

    def __init__(self, law, variables, stress, state=None):
        self.properties = Kratos.Properties(1)
        for name, value in variables.items():
            self.properties.SetValue(Kratos.KratosGlobals.GetVariable(name), value)
        self.strain = [0.0] * 6
        self.info = Kratos.ProcessInfo()
        self.flags = Kratos.Flags()
        self.flags.Set(Kratos.ConstitutiveLaw.COMPUTE_STRESS, True)
        self.stress = [float(s) for s in stress]
        self.law = Kratos.KratosGlobals.Kernel.GetConstitutiveLaw(law).Clone()
        self.vector = Kratos.Vector([-s for s in self.stress] + [0.0] * 3)
        parameters = self._parameters(self.strain, 0.0)
        if state is not None:
            self.law.SetValue(Kratos.KratosGlobals.GetVariable("STATE_VARIABLES"),
                              Kratos.Vector(state), self.info)
        self.law.InitializeMaterialResponseCauchy(parameters)

    def _parameters(self, strain, duration):
        self.info[Kratos.DELTA_TIME] = duration
        self.strain_vector = Kratos.Vector(strain)
        parameters = Kratos.ConstitutiveLawParameters()
        parameters.SetMaterialProperties(self.properties)
        parameters.SetProcessInfo(self.info)
        parameters.SetOptions(self.flags)
        parameters.SetStressVector(self.vector)
        parameters.SetStrainVector(self.strain_vector)
        return parameters

    def step(self, increment, duration=0.0, commit=True):
        """Apply principal strain increments and return the principal stresses."""
        strain = [a - b for a, b in zip(self.strain, list(increment) + [0.0] * 3)]
        parameters = self._parameters(strain, duration)
        self.law.CalculateMaterialResponseCauchy(parameters)
        stress = [-self.vector[i] for i in range(3)]
        if commit:
            self.law.FinalizeMaterialResponseCauchy(parameters)
            self.strain, self.stress = strain, stress
        return stress

    def solve(self, increment, residual, x0, x1, duration=0.0):
        """Commit increment(x) for the root of residual(stress). Secant method."""
        def value(x):
            return residual(self.step(increment(x), duration, commit=False))

        f0, f1 = value(x0), value(x1)
        for _ in range(60):
            if abs(f1) < 1.0e-8 or f1 == f0:
                break
            x0, x1, f0 = x1, x1 - f1 * (x1 - x0) / (f1 - f0), f1
            f1 = value(x1)
        if abs(f1) > 1.0e-6:
            raise RuntimeError(f"Stress control failed with error {f1} kPa")
        self.step(increment(x1), duration)
        return x1

    def triaxial(self, axial, radial_stress, guess=None):
        """Drained triaxial step. Return the radial strain increment."""
        x0 = -0.3 * axial if guess is None else guess
        return self.solve(lambda x: (x, x, axial), lambda s: s[0] - radial_stress,
                          x0, x0 + 1.0e-3 * axial)

    @property
    def deviator(self):
        return self.stress[2] - self.stress[0]


class KratosGeoMechanicsSoilLawTheoryTests(KratosUnittest.TestCase):
    def _check(self, value, expected, tolerance):
        self.assertLess(abs(value / expected - 1.0), tolerance, f"{value} != {expected}")

    def test_cam_clay_undrained_strength(self):
        # Constant volume gives p_f = p_0 (OCR/r)^(1-kappa/lambda), q_f = M p_f.
        # The spacing r is e in Original Cam Clay (Schofield and Wroth 1968)
        # and 2 in Modified Cam Clay (Roscoe and Burland 1968).
        for law, spacing in (("GeoOriginalCamClay3DLaw", math.e), ("GeoModifiedCamClay3DLaw", 2.0)):
            for ocr in (1.0, 4.0):
                point = MaterialPoint(law, {**CAM_CLAY, "PRE_CONSOLIDATION_STRESS": 100.0 * ocr}, [100.0] * 3)
                for _ in range(2000):
                    point.step((-1.0e-4, -1.0e-4, 2.0e-4))
                self._check(point.deviator, 120.0 * (ocr / spacing)**0.75, 1.0e-3)

    def test_cam_clay_compression_lines(self):
        for law in ("GeoOriginalCamClay3DLaw", "GeoModifiedCamClay3DLaw"):
            point = MaterialPoint(law, {**CAM_CLAY, "PRE_CONSOLIDATION_STRESS": 100.0}, [100.0] * 3)
            for _ in range(20):
                point.step([0.04 * math.log(2.0) / 60.0] * 3)
            self._check(sum(point.stress) / 3.0, 200.0, 1.0e-6)
            point.step([-0.01 * math.log(2.0) / 3.0] * 3)
            self._check(sum(point.stress) / 3.0, 100.0, 1.0e-6)

    def test_soft_soil_oedometer(self):
        # Virgin compression keeps K0_NC and has slope lambda* in ln(p).
        for k0 in (0.5, 0.6):
            point = MaterialPoint("GeoSoftSoilLaw3D", {**SOFT_SOIL, "K0_NC": k0}, [100.0 * k0, 100.0 * k0, 100.0])
            strain = 0.105 * math.log(4.0)
            for _ in range(200):
                point.step((0.0, 0.0, strain / 200.0))
            self._check(point.stress[2], 400.0, 2.0e-3)
            self._check(point.stress[0] / point.stress[2], k0, 2.0e-3)

    def test_soft_soil_creep_time_law(self):
        # Vermeer and Neher (1999): e_c = mu* ln(1 + t/tau) under constant
        # isotropic stress, starting from a normally consolidated state.
        variables = {**SOFT_SOIL, "GEO_MODIFIED_CREEP_INDEX": 0.004, "GEO_CREEP_REFERENCE_TIME": 1.0,
                     "GEO_MAX_NUMBER_OF_SUB_STEPS": 20000}
        point = MaterialPoint("GeoSoftSoilCreepLaw3D", variables, [100.0] * 3)
        time = volume = 0.0
        for i in range(121):
            end = 10.0**(i / 40.0)
            x = point.solve(lambda e: [e] * 3, lambda s: s[0] - 100.0, 0.0, 1.0e-5, end - time)
            volume += 3.0 * x
            time = end
        self._check(volume, 0.004 * math.log1p(time), 5.0e-3)

    def test_hardening_soil_triaxial(self):
        # Schanz et al. (1999): E50 = E50_ref (s3/p_ref)^m at half the
        # Mohr-Coulomb deviator, then flow with 2 sin(psi)/(1-sin(psi)).
        # A large preconsolidation pressure leaves only shear hardening.
        sine = math.sin(math.radians(5.0))
        variables = {**SAND, "GEO_DILATANCY_ANGLE": 5.0, "GEO_PRECONSOLIDATION_STRESS": 5000.0}
        for radial in (50.0, 300.0):
            failure = 2.0 * math.sin(PHI) / (1.0 - math.sin(PHI)) * radial
            point = MaterialPoint("GeoHardeningSoilLaw3D", variables, [radial] * 3)
            strain, lateral, secant = 0.0, None, None
            size = 1.0e-4
            while strain < 0.12:
                old = strain, point.deviator
                if secant is not None:
                    size = 1.0e-3
                lateral = point.triaxial(size, radial, None if lateral is None else -0.3 * size)
                strain += size
                if secant is None and point.deviator >= failure / 2.0:
                    ratio = (failure / 2.0 - old[1]) / (point.deviator - old[1])
                    secant = failure / 2.0 / (old[0] + ratio * size)
            self._check(secant, 30000.0 * math.sqrt(radial / 100.0), 5.0e-3)
            self._check(point.deviator, failure, 1.0e-3)
            self._check(-(size + 2.0 * lateral) / size, 2.0 * sine / (1.0 - sine), 1.0e-2)

    def test_hardening_soil_oedometer(self):
        # The calibrated cap must return Eoed_ref and K0_NC at p_ref in
        # virgin compression. The remaining HS-Small error is due to the
        # stiffness overlay, which the calibration at large strain excludes.
        for law, extra, tolerance in (("GeoHardeningSoilLaw3D", {}, 3.0e-3),
                                      ("GeoHardeningSoilSmallStrainLaw3D", SMALL_STRAIN, 8.0e-3)):
            k0 = SAND["K0_NC"]
            point = MaterialPoint(law, {**SAND, **extra}, [5.0 * k0, 5.0 * k0, 5.0])
            size = 1.0e-5
            while point.stress[2] < 100.0:
                old = point.stress[2]
                point.step((0.0, 0.0, size))
            middle = 0.5 * (point.stress[2] + old)
            modulus = (point.stress[2] - old) / size
            self._check(modulus, 30000.0 * math.sqrt(middle / 100.0), tolerance)
            self._check(point.stress[0] / point.stress[2], k0, tolerance)

    def test_small_strain_stiffness(self):
        # Benz (2007): elastic shear with G = G0/(1+0.385 g/g07)^2 down to Gur.
        # The threshold doubles inside the yield surface and after a reversal.
        # Integrate dq = 2 G dg with the pressure dependence of s3 included.
        variables = {**SAND, **SMALL_STRAIN, "GEO_PRECONSOLIDATION_STRESS": 5000.0}
        initial = MaterialPoint("GeoHardeningSoilSmallStrainLaw3D", variables, [100.0] * 3)
        state = initial.law.GetValue(Kratos.KratosGlobals.GetVariable("STATE_VARIABLES"))
        state[0] = 0.3  # Shear history beyond these small loops
        gur = 90000.0 / 2.4
        for shear in (2.0e-5, 1.0e-4, 6.0e-4):
            point = MaterialPoint("GeoHardeningSoilSmallStrainLaw3D", variables, [100.0] * 3, state)
            for _ in range(40):
                point.step((-shear / 120.0, -shear / 120.0, shear / 60.0))
            q, radial, count = 0.0, 100.0, 4000
            for i in range(count):
                strain = (i + 0.5) * shear / count
                modulus = max(gur, 120000.0 / (1.0 + 0.385 * strain / 2.0e-4)**2)
                step = 2.0 * modulus * math.sqrt(radial / 100.0) * shear / count
                q += step
                radial -= step / 3.0
            self._check(point.deviator, q, 2.0e-3)
        old, radial = point.deviator, point.stress[0]
        point.step((1.0e-8, 1.0e-8, -2.0e-8))
        self._check((old - point.deviator) / 6.0e-8, 120000.0 * math.sqrt(radial / 100.0), 5.0e-3)


if __name__ == "__main__":
    KratosUnittest.main()
