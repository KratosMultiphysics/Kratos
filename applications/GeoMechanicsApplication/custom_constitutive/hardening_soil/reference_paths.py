"""Stress-controlled reference for normally consolidated cohesionless sands.

Run with Python 3. Compression is positive, stresses are in kPa. Integration
ends at first Mohr-Coulomb failure. See README.md for variants and sources.
"""

from dataclasses import dataclass, replace
from math import hypot, radians, sin, sqrt


@dataclass(frozen=True)
class Sand:
    e50: float
    eoed: float
    eur: float
    m: float
    nu: float
    phi: float
    psi: float
    rf: float
    k0: float
    pref: float = 100.0  # kPa
    signed_rowe: bool = False
    original_slope: bool = False

    @property
    def failure_ratio(self):
        """Return q_f / radial effective stress, distinct from R_f."""
        s = sin(radians(self.phi))
        return 2 * s / (1 - s)

    def dilatancy(self, x):
        """Return sin(psi_m) for x = q / radial effective stress."""
        s, d = sin(radians(self.phi)), sin(radians(self.psi))
        critical = (s - d) / (1 - s * d)
        mobilized = x / (2 + x)
        d = (mobilized - critical) / (1 - mobilized * critical)
        if self.signed_rowe:
            return d
        if mobilized < 0.75 * s:
            return 0.0
        return max(0.0, d) if self.psi > 0 else sin(radians(self.psi))

    def gamma(self, radial, x):
        q = radial * x
        factor = (radial / self.pref) ** self.m
        coefficient = 1.0 if self.original_slope else 2 - self.rf
        return q / factor * (coefficient / (self.e50 * (1 - self.rf * x / self.failure_ratio))
                             - 2 / self.eur)

    def cap_parameters(self):
        """Subtract elastic and shear rates from a proportional K0 path."""
        k = self.k0
        x = (1 - k) / k
        d = self.dilatancy(x)
        shear = (1 - self.m) * self.gamma(k * self.pref, x) / self.pref
        elastic = 1 / (self.eur * k**self.m)
        axial = 1 / self.eoed - (1 - 2 * self.nu * k) * elastic - (1 - d) * shear / 2
        volume = 1 / self.eoed - (1 - 2 * self.nu) * (1 + 2 * k) * elastic + d * shear
        p = (1 + 2 * k) / 3
        shape = sqrt((1 - k) / (p * (axial / volume - 1 / 3)))
        return shape, hypot(p, (1 - k) / shape)**(1 - self.m) / volume


HOSTUN = Sand(20000, 16000, 60000, 0.65, 0.2, 34, 0, 0.9, 1 - sin(radians(34)))
KARLSRUHE = Sand(20972.496, 21656.676, 107278.656, 0.677, 0.094, 37.423, 7.594, 0.952, 0.408)
STRAINS = (0.005, 0.01, 0.02, 0.05, 0.1)


def triaxial(sand, cell, undrained, steps, cap_ratio=1.0):
    """March in stress ratio. For constant volume solve only for radial stress."""
    shape, hardness = sand.cap_parameters()
    radial = cell
    cap = cell * cap_ratio
    q = gamma = axial = volume = 0.0
    yield axial, q, volume, 0.0
    for i in range(1, steps + 1):
        x = sand.failure_ratio * i / steps
        mid_x = sand.failure_ratio * (i - 0.5) / steps
        d = sand.dilatancy(mid_x)
        axial_fraction = 1 / 3 + mid_x / (shape**2 * (1 + mid_x / 3))

        def increments(r):
            dq = r * x - q
            dr = r - radial
            eur = sand.eur * ((r + radial) / (2 * sand.pref))**sand.m
            dg = sand.gamma(r, x) - gamma
            pc = max(cap, r * hypot(1 + x / 3, x / shape))
            h = hardness * ((pc + cap) / (2 * sand.pref))**sand.m
            dv_cap = (pc - cap) / h
            da = ((dq + (1 - 2 * sand.nu) * dr) / eur
                  + (1 - d) * dg / 2 + axial_fraction * dv_cap)
            dv = (1 - 2 * sand.nu) * (dq + 3 * dr) / eur - d * dg + dv_cap
            return da, dv, pc

        r = cell
        if undrained:
            lo, hi = 0.5 * radial, 1.5 * radial
            if not increments(lo)[1] <= 0 <= increments(hi)[1]:
                raise ValueError("Cannot bracket constant volume")
            for _ in range(48):
                r = (lo + hi) / 2
                if increments(r)[1] > 0:
                    hi = r
                else:
                    lo = r
        da, dv, cap = increments(r)
        if da <= 0 or sand.gamma(r, x) < gamma:
            raise ValueError("Stress path left the monotonic shear branch")
        axial += da
        volume += dv
        radial, q, gamma = r, r * x, sand.gamma(r, x)
        yield axial, q, volume, 1 - r / cell


def sample(sand, cell, undrained, steps, targets, cap_ratio=1.0):
    """Interpolate at prescribed axial strains without extrapolating past failure."""
    path = triaxial(sand, cell, undrained, steps, cap_ratio)
    left = right = next(path)
    for target in targets:
        while right[0] < target:
            left = right
            right = next(path, None)
            if right is None:
                raise ValueError(f"Target {target} exceeds the pre-failure path")
        if right[0] == target:
            yield right
            continue
        weight = (target - left[0]) / (right[0] - left[0])
        yield tuple(a + weight * (b - a) for a, b in zip(left, right))


def compare(sand, cell, sealed, cap_ratio=1.0):
    """Check refinement at common strains and report the first strength limit."""
    # Use only common pre-failure targets. In the limited-flow, original-slope
    # variant Hostun reaches the strength plateau before 10% drained strain.
    targets = STRAINS if sand == KARLSRUHE else STRAINS[:3]
    coarse = list(sample(sand, cell, sealed, 2048, targets, cap_ratio))
    fine = list(sample(sand, cell, sealed, 4096, targets, cap_ratio))
    shape, hardness = sand.cap_parameters()
    print(f"{cell} kPa, {sealed=}, {cap_ratio=}, M={shape:.8f}, H_ref={hardness:.4f} kPa")
    print("axial[%]    q[kPa]   vol[%]   du/cell   p[kPa]    s1/s3")
    for axial, q, volume, pore in fine:
        radial = cell * (1 - pore)
        print(f"{100 * axial:8.2f} {q:9.4f} {100 * volume:8.5f} {pore:9.6f}"
              f" {radial + q / 3:8.3f} {1 + q / radial:8.5f}")
    changes = [max(abs(a[i] - b[i]) for a, b in zip(coarse, fine)) for i in (1, 2, 3)]
    print("Maximum changes in q [kPa], volume fraction and pressure ratio", *changes)
    path = list(triaxial(sand, cell, sealed, 4096, cap_ratio))
    print("Peak q [kPa]", max(row[1] for row in path), "strain at failure", path[-1][0])


if __name__ == "__main__":
    for signed in (True, False):
        for original in (True, False):
            print(f"Hostun, signed Rowe={signed}, original initial slope={original}")
            material = replace(HOSTUN, signed_rowe=signed, original_slope=original)
            compare(material, 300, False)
            compare(material, 300, True)
            compare(material, 600, True)
            compare(material, 300, True, cap_ratio=1.5)
    print("Karlsruhe, limited Rowe, exact ideal secant")
    for pressure in (100, 200, 300):
        compare(KARLSRUHE, pressure, False)
