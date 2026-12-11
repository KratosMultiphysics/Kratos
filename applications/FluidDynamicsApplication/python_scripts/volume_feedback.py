# BSD License, Kratos default license: kratos/license.txt
"""Volume feedback for reconstructed fluid gaps."""

import math

_TIME_STEP_SUFFIX = "xtime-step"


def parse_mass_source_relaxation_time(value):
    """Validate seconds or a positive multiple of the current time step."""
    error = "Mass-source relaxation time must be positive finite seconds or a multiple such as 10xtime-step"
    if isinstance(value, bool) or not isinstance(value, (str, int, float)):
        raise ValueError(error)
    if isinstance(value, str):
        value = value.strip()
    step_based = isinstance(value, str) and value.endswith(_TIME_STEP_SUFFIX)
    try:
        amount = float(value.removesuffix(_TIME_STEP_SUFFIX) if step_based else value)
    except (ValueError, OverflowError) as exc:
        raise ValueError(error) from exc
    if not math.isfinite(amount) or amount <= 0.0:
        raise ValueError(error)
    if step_based:
        return repr(amount).removesuffix(".0") + _TIME_STEP_SUFFIX
    return amount


def _correction_timescale(dt, correction_time):
    timescale = dt if correction_time is None else correction_time
    if isinstance(timescale, str) and timescale.endswith(_TIME_STEP_SUFFIX):
        timescale = float(timescale.removesuffix(_TIME_STEP_SUFFIX)) * dt
    if not isinstance(timescale, (int, float)) or not math.isfinite(timescale) or timescale <= 0.0:
        raise ValueError("Volume feedback correction time must be finite and positive")
    return timescale


def accumulate_source_work(previous, power, dt):
    """Trapezoidal work from accepted discrete source powers."""
    return (previous.get("mass_source_cumulative_work", 0.0) +
            0.5 * dt * (previous.get("mass_source_discrete_power", 0.0) + power))


def advance_water_target(reference, cumulative_outflow, signed_water_flux, dt, tank_area):
    """Update the target from an outward-positive, accepted-state water flux.

    The caller must retain the returned values as pending until the fluid step
    is accepted. Negative flux represents water entering the domain.
    """
    values = (reference, cumulative_outflow, signed_water_flux, dt, tank_area)
    if not all(math.isfinite(value) for value in values) or dt <= 0.0 or tank_area <= 0.0:
        raise ValueError("Water target requires finite values, positive dt and positive tank area")
    target = reference - dt * signed_water_flux
    if target < 0.0 or target > tank_area:
        raise ValueError("Boundary flux gives a water target outside the tank area")
    return target, cumulative_outflow + dt * signed_water_flux


def calculate_feedback(reference, water_area, gap_water, gap_air, dt, tank_area, *, correction_time=None):
    """Return opposite phase source rates and their integrated balance."""
    values = (reference, water_area, gap_water, gap_air, dt, tank_area)
    if (not all(math.isfinite(value) for value in values) or dt <= 0.0 or tank_area <= 0.0 or
            min(reference, water_area, gap_water, gap_air) < 0.0):
        raise ValueError("Volume feedback requires finite non-negative areas and positive time step and tank area")
    timescale = _correction_timescale(dt, correction_time)
    error = water_area - reference
    threshold = 1e-12 * tank_area
    small_gaps = [name for name, gap in (("water", gap_water), ("air", gap_air)) if gap < threshold]
    if small_gaps:
        if abs(error) >= threshold:
            raise ValueError(f"Cannot apply volume feedback: {small_gaps[0]} gap area is too small for nonzero water error")
        # Disable both sources together to retain global compatibility.
        sources = (0.0, 0.0)
    else:
        sources = (-error / (gap_water * timescale), error / (gap_air * timescale))
    return {
        "mass_source_reference_water_area": reference,
        "mass_source_water_area": water_area,
        "mass_source_water_error": error,
        "mass_source_correction_time": timescale,
        "mass_source_water_gap_area": gap_water,
        "mass_source_air_gap_area": gap_air,
        "mass_source_water_rate": sources[0],
        "mass_source_air_rate": sources[1],
        "mass_source_water_integral": sources[0] * gap_water,
        "mass_source_air_integral": sources[1] * gap_air,
        "mass_source_integral": sources[0] * gap_water + sources[1] * gap_air,
        "mass_source_pressure_gauge_residual": None,
    }


def calculate_one_phase_feedback(reference, water_area, gap_water, dt, *, correction_time=None,
                                 distribution="gap_only"):
    """Return the water-gap source for an outward-positive volume error."""
    if (not all(math.isfinite(value) for value in (reference, water_area, gap_water, dt)) or
            dt <= 0.0 or min(reference, water_area, gap_water) < 0.0):
        raise ValueError("One-phase volume feedback requires finite non-negative areas and a positive time step")
    timescale = _correction_timescale(dt, correction_time)
    error = water_area - reference
    if distribution not in ("gap_only", "full_domain"):
        raise ValueError("Invalid one-phase mass source distribution")
    support_area = gap_water if distribution == "gap_only" else water_area
    if support_area == 0.0:
        if error != 0.0:
            raise ValueError("Cannot apply one-phase volume feedback: water gap area is zero and volume error is nonzero")
        rate = 0.0
    else:
        rate = -error / (support_area * timescale)
    return {
        "mass_source_reference_water_area": reference,
        "mass_source_water_area": water_area,
        "mass_source_water_error": error,
        "mass_source_correction_time": timescale,
        "mass_source_water_gap_area": gap_water,
        "mass_source_distribution": distribution,
        "mass_source_support_area": support_area,
        "mass_source_water_rate": rate,
        "mass_source_water_integral": rate * support_area,
        "mass_source_integral": rate * support_area,
        "mass_source_pressure_gauge_residual": None,
    }
