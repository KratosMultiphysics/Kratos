"""Independent compression-positive HS-Small(MC) controls in kPa.

Run with standard Python. No constitutive solver or Kratos imports.
The stress-controlled triaxial path starts at the reference pressure,
on the cap. Integrate the strain rates in deviatoric stress space.
"""

from dataclasses import dataclass
from math import exp, hypot, isclose, radians, sin, sqrt, tan


def project(increment, history):
    """Eq. 6.7 in an arbitrary basis, including off-diagonal terms."""
    product = [sum(row[k] * col[k] for k in range(3))
               for row in increment for col in zip(*history)]
    return sqrt(3) * hypot(*product) / hypot(*(x for row in increment for x in row))


def primitive(gamma, ratio, threshold):
    """Integral of the clipped reloading tangent divided by Gur."""
    slope = 0.385 / (2 * threshold)
    end = min(gamma, (sqrt(ratio) - 1) / slope)
    return ratio * end / (1 + slope * end) + gamma - end


def integral(function, start, end, n=1024):
    step = (end - start) / n
    middle = sum((2 if i % 2 == 0 else 4) * function(start + i * step)
                 for i in range(1, n))
    return (function(start) + middle + function(end)) * step / 3


@dataclass(frozen=True)
class Soil:
    # Benz (2007), Table D.1, loose Hostun sand
    e50: float = 12000
    eoed: float = 16000
    eur: float = 60000
    m: float = 0.75
    nu: float = 0.25
    phi: float = 34
    psi: float = 0
    k0: float = 0.44
    e0: float = 168000
    threshold: float = 0.0001
    rf: float = 0.9
    pressure: float = 100

    @property
    def strength(self):
        return 2 * self.pressure * sin(radians(self.phi)) / (1 - sin(radians(self.phi)))

    @property
    def critical(self):
        friction, dilation = sin(radians(self.phi)), sin(radians(self.psi))
        return (friction - dilation) / (1 - friction * dilation)

    def flow(self, q, minor):
        mobilized = q / (q + 2 * minor)
        if mobilized >= self.critical:
            return (mobilized - self.critical) / (1 - mobilized * self.critical)
        eta = q / (minor + q / 3)
        critical_ratio = 6 * self.critical / (3 - self.critical)
        pressure_ratio = 2 * minor * self.critical / (
            (minor + q / 3) * critical_ratio * (1 - self.critical))
        tangent = (eta - critical_ratio * pressure_ratio ** (1 / 15)) / 10
        return tangent / hypot(1, tangent)

    def cap(self, ei):
        """Remove elastic and shear increments along the shifted K0 path."""
        k = self.k0
        q = self.pressure * (1 - k)
        d = self.flow(q, k * self.pressure)
        shear = 2 * q * (1 / (ei * (1 - self.rf * q / (self.strength * k)))
                         - 1 / self.eur) / k**self.m
        db = max(0, shear) * (1 - self.m) / self.pressure
        axial = (1 / self.eoed - (1 - 2 * self.nu * k) / (self.eur * k**self.m)
                 - 0.5 * (1 - d) * db)
        volume = (1 / self.eoed - (1 - 2 * self.nu) * (1 + 2 * k) /
                  (self.eur * k**self.m) + d * db)
        mean = (1 + 2 * k) / 3
        if volume <= 0 or axial <= volume / 3:
            raise ValueError("Infeasible cap")
        shape = sqrt((1 - k) * volume / (mean * (axial - volume / 3)))
        modulus = hypot(mean, (1 - k) / shape) / (volume * k**self.m)
        return shape, modulus

    def rates(self, q, constants, gamma=None, shear_active=None):
        ei, shape, modulus = constants
        p = self.pressure + q / 3
        d = self.flow(q, self.pressure)
        denominator = 1 - self.rf * q / self.strength
        db = 2 * (1 / (ei * denominator**2) - 1 / self.eur)
        if shear_active is None:
            shear_active = ei * denominator <= self.eur
        if not shear_active:
            db = 0
        dev = q / (p * shape**2)
        dc = (p / 3 + q / shape**2) / (modulus * hypot(p, q / shape))
        elastic, hardening = 1.0, 1.0
        if gamma is not None:
            a = 0.385 * gamma / self.threshold
            elastic = max(1, self.e0 / self.eur / (1 + a / 2)**2)
            primary = max(1, self.e0 / self.eur / (1 + a)**2)
            hardening = primary ** (1 + self.eur / ei)
        axial = 0.5 * (1 - d) * db + (1 / 3 + dev) * dc
        lateral = -0.25 * (1 + d) * db + (1 / 3 - dev / 2) * dc
        return (1 / (elastic * self.eur) + axial / hardening,
                -self.nu / (elastic * self.eur) + lateral / hardening)

    def calibrate(self):
        half = self.strength / 2
        strain = 0.0
        low, high = self.e50, self.eur / (1 - self.rf / 2)
        for _ in range(52):
            ei = (low + high) / 2
            try:
                data = (ei, *self.cap(ei))
            except ValueError:
                low = ei
                continue
            # For clays with Ei > Eur, B = 0 at a second positive root.
            # Integrate its two one-sided rates separately.
            onset = max(0.0, self.strength * (1 - self.eur / ei) / self.rf)
            switch = min(half, 2 * self.pressure * self.critical / (1 - self.critical))

            def compliance(q):
                return self.rates(q, data, shear_active=True)[0]

            def inactive(q):
                return self.rates(q, data, shear_active=False)[0]

            strain = (integral(inactive, 0, onset) + integral(compliance, onset, max(onset, switch))
                      + integral(compliance, max(onset, switch), half))
            if strain > half / self.e50:
                low = ei
            else:
                high = ei
        if not isclose(strain, half / self.e50, rel_tol=1.e-10):
            raise ValueError("Infeasible simultaneous calibration")
        return data

    def triaxial(self, constants, target, steps):
        axial, lateral = 0.0, 0.0
        onset = max(0.0, self.strength * (1 - self.eur / constants[0]) / self.rf)
        stations = [target * i / steps for i in range(steps + 1)]
        if 0 < onset < target:
            stations = sorted(set(stations + [onset]))
        for q, end in zip(stations, stations[1:]):
            step = end - q
            gamma = axial - lateral
            active = q >= onset

            def stage(fraction, previous):
                trial = gamma + fraction * step * (previous[0] - previous[1])
                return self.rates(q + fraction * step, constants, trial, active)

            first = self.rates(q, constants, gamma, active)
            second = stage(0.5, first)
            third = stage(0.5, second)
            fourth = stage(1, third)
            da, dr = (step * (a + 2 * b + 2 * c + d) / 6
                      for a, b, c, d in zip(first, second, third, fourth))
            axial += da
            lateral += dr
        return axial, lateral


def undrained_silt(cell, steps):
    """Isochoric Table 4 silt in shifted pressures, with m = 1."""
    shift = 1 / tan(radians(34))
    soil = Soil(1310, 3912, 25900, 1.0, 0.18, 34, 14, 0.82, 12000 * 2.36,
                0.0001, 0.82, 60 + shift)
    ei, shape, modulus = soil.calibrate()
    peak = soil.strength / soil.pressure
    onset = peak * (1 - soil.eur / ei) / soil.rf
    assert 0 < onset < peak
    nu = soil.nu

    # r = q / (b + shift), z = log((b + shift) / (cell + shift)).
    # For m = 1 all powers of (b + shift) cancel from the strain rates.
    def rates(r, axial, active):
        mean = 1 + r / 3
        radius = hypot(mean, r / shape)
        normal = 1 / 3 + r / (mean * shape**2)
        slope = normal * mean / radius
        d = soil.flow(r, 1.0)
        x = 0.385 * 1.5 * axial / soil.threshold
        ratio = soil.e0 / soil.eur
        elastic = soil.pressure / (soil.eur * max(1.0, ratio / (1 + x / 2)**2))
        h = max(1.0, ratio / (1 + x)**2)**(1 + soil.eur / ei)
        cap = soil.pressure / (h * modulus)
        shear = 0.0
        if active:
            shear = 2 * soil.pressure * (1 / (ei * (1 - soil.rf * r / peak)**2) - 1 / soil.eur) / h
        bulk = (1 - 2 * nu) * elastic
        # Zero total volume fixes dz/dr. Check that the cap keeps growing.
        dz = (d * shear - bulk - cap * slope) / ((3 + r) * bulk + cap * radius)
        volume = cap * (slope + radius * dz)
        assert volume >= -1.e-14
        da = elastic * (1 + (1 + r - 2 * nu) * dz) + 0.5 * (1 - d) * shear + normal * volume
        return da, dz

    a, z = 0.0, 0.0
    q, excess = 0.0, 0.0
    targets = iter((0.0025, 0.02, 0.05))
    target = next(targets)
    for lo, hi, active in [(0.0, onset, False), (onset, peak, True)]:
        step = (hi - lo) / steps
        for j in range(steps):
            r = lo + j * step
            k1 = rates(r, a, active)
            k2 = rates(r + step / 2, a + step * k1[0] / 2, active)
            k3 = rates(r + step / 2, a + step * k2[0] / 2, active)
            k4 = rates(r + step, a + step * k3[0], active)
            da, dz = (step * (w + 2 * x + 2 * y + u) / 6 for w, x, y, u in zip(k1, k2, k3, k4))
            z += dz
            new_q = (cell + shift) * (r + step) * exp(z)
            new_excess = (cell + shift) * (1 - exp(z))
            while target <= a + da:
                fraction = (target - a) / da
                yield target, q + fraction * (new_q - q), excess + fraction * (new_excess - excess)
                target = next(targets, float("inf"))
            a += da
            q, excess = new_q, new_excess
    yield a, q, excess
    # At failure r stays fixed. Axial strain is linear in log(b+shift).
    d = sin(radians(soil.psi))
    p = 1 + peak / 3
    cap = soil.pressure * hypot(p, peak / shape) / modulus
    elastic = soil.pressure / soil.eur
    slip = ((3 + peak) * (1 - 2 * nu) * elastic + cap) / d
    factor = ((1 + peak - 2 * nu) * elastic + (1 / 3 + peak / (p * shape**2)) * cap
              + (1 - d) * slip / 2)
    for target in (0.10, 0.18):
        assert target > a
        shifted_minor = (cell + shift) * exp(z + (target - a) / factor)
        yield target, peak * shifted_minor, cell + shift - shifted_minor


if __name__ == "__main__":
    direction = ((1, 0, 0), (0, -1, 0), (0, 0, 0))
    old = ((3.e-5, 4.e-5, 0), (4.e-5, -3.e-5, 0), (0, 0, 0))
    assert isclose(project(direction, old), sqrt(3) * 5.e-5)
    axial_direction = ((2, 0, 0), (0, -1, 0), (0, 0, -1))
    # Squared row weights are 4, 1, 1. The history has only two nonzero rows.
    assert isclose(project(axial_direction, old), sqrt(2.5) * 5.e-5)
    assert isclose(primitive(2.e-4, 3, 1.e-4), 3 * 2.e-4 / 1.385)
    assert isclose(primitive(1.e-3, 1, 1.e-4), 1.e-3)
    assert isclose(primitive(1.e-3, 4, 1.e-4), 1.e-3 + 2.e-4 / 0.385)
    # D.2 limestone. Use the shifted reference pressure for this
    # triaxial calculation. The three constants are independent of it.
    for pressure in (100, 100 + 200 / tan(radians(35))):
        rock = Soil(190000, 190000, 575000, 0.3, 0.2, 35, 0, 0.43, 2400000, 5.e-5, pressure=pressure)
        print("E50, Ei, shape, H", rock.e50, *rock.calibrate())
    # Berlin sand I at constant effective confinement b = 100 kPa.
    # The cap and strength use b + c cot(phi). At fixed peak stress
    # the only further strain is slip with volume/axial = -2d/(1-d).
    berlin = Soil(45000, 45000, 180000, 0.55, 0.2, 35, 5, 0.43, 405000, 0.0002,
                  pressure=100 + 1 / tan(radians(35)))
    constants = berlin.calibrate()
    for q in (100, 200, berlin.strength):
        axial, radial = berlin.triaxial(constants, q, 8192)
        volume = axial + 2 * radial
        print("Berlin, axial, q, volume (%)", axial, q, 100 * volume)
    dilation = sin(radians(berlin.psi))
    volume -= 2 * dilation / (1 - dilation) * (0.05 - axial)
    print("Berlin, axial, q, volume (%)", 0.05, berlin.strength, 100 * volume)
    for point in undrained_silt(400.0, 16384):
        print("Silt, axial, q, excess pressure", *point)
    for soil in (Soil(), Soil(30000, 30000, 90000, 0.55, 0.25, 42, 16, 0.4, 270000, 2.e-4),
                 Soil(2150, 1050, 11500, 0.8, 0.2, 20, 0, 0.66, 80000, 2.e-4),
                 Soil(16000, 22000, 90000, 0.5, 0.2, 37, 1.5, 0.41, 260000, 2.e-4)):
        parameters = soil.calibrate()
        print("E50, Ei, shape, H", soil.e50, *parameters)
        for q_end in (1, 10, 100):
            for count in (128, 512, 2048):
                print(q_end, count, *soil.triaxial(parameters, q_end, count))
