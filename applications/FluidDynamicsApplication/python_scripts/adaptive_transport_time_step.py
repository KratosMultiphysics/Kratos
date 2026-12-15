# BSD License, Kratos default license: kratos/license.txt
"""CFL and BDF helpers for adaptive P1 transport time stepping."""

import math
import KratosMultiphysics as KM


def bdf_coefficients(dt, previous_dt=None):
    """Return BDF1 for the first step and Kratos variable-step BDF2 thereafter."""
    if not math.isfinite(dt) or dt <= 0.0:
        raise ValueError("Time step must be positive and finite")
    if previous_dt is None:
        return [1.0/dt, -1.0/dt, 0.0]
    if not math.isfinite(previous_dt) or previous_dt <= 0.0:
        raise ValueError("Previous time step must be positive and finite")
    if previous_dt == dt:
        return [1.5/dt, -2.0/dt, 0.5/dt]
    return list(KM.TimeDiscretization.BDF2().ComputeBDFCoefficients(dt, previous_dt))


def maximum_cfl_rate(part, velocities):
    """Return max(speed / minimum triangle altitude) from physical P1 nodal velocities."""
    return P1TransportCFL(part).rate(velocities)


class P1TransportCFL:
    """Cache the geometry of the fixed P1 transport mesh."""
    def __init__(self, part):
        self.triangles = []
        for element in part.Elements:
            nodes = list(element.GetGeometry())
            if len(nodes) != 3:
                raise ValueError("CFL estimation requires P1 triangles")
            edges = [math.hypot(nodes[i].X-nodes[(i+1)%3].X, nodes[i].Y-nodes[(i+1)%3].Y)
                     for i in range(3)]
            twice_area = abs((nodes[1].X-nodes[0].X)*(nodes[2].Y-nodes[0].Y) -
                             (nodes[1].Y-nodes[0].Y)*(nodes[2].X-nodes[0].X))
            if twice_area <= 0.0 or max(edges) <= 0.0:
                raise ValueError("CFL estimation requires nondegenerate triangles")
            self.triangles.append((tuple(node.Id for node in nodes), max(edges)/twice_area))

    def rate(self, velocities):
        speeds = {node_id: math.hypot(*velocity[:2]) for node_id, velocity in velocities.items()}
        if not all(math.isfinite(speed) for speed in speeds.values()):
            raise ValueError("CFL estimation requires finite transport velocities")
        return max((max(speeds[node_id] for node_id in nodes)*inverse_h
                    for nodes, inverse_h in self.triangles), default=0.0)


def select_time_step(rate, previous_dt, remaining, target_cfl=0.5,
                     minimum_dt=0.0000625, maximum_dt=0.002, maximum_growth=1.2):
    """Choose a CFL-limited step, splitting a short final interval when needed."""
    if not all(math.isfinite(value) for value in (rate, previous_dt, remaining, target_cfl,
                                                   minimum_dt, maximum_dt, maximum_growth)):
        raise ValueError("Adaptive time-step inputs must be finite")
    if (rate < 0.0 or previous_dt <= 0.0 or remaining <= 0.0 or target_cfl <= 0.0 or
            minimum_dt <= 0.0 or maximum_dt < minimum_dt or maximum_growth < 1.0):
        raise ValueError("Invalid adaptive time-step settings")
    cfl_dt = target_cfl/rate if rate else math.inf
    limit = min(cfl_dt, maximum_dt, previous_dt*maximum_growth)
    if limit < minimum_dt or remaining < minimum_dt:
        raise RuntimeError("Required time step is below the permitted minimum")
    dt = min(limit, remaining)
    if 0.0 < remaining-dt < minimum_dt:
        if remaining/2.0 >= minimum_dt and remaining/2.0 <= limit:
            dt = remaining/2.0
        else:
            dt = remaining-minimum_dt
            if dt < minimum_dt or dt > limit:
                raise RuntimeError("Cannot reach final time without violating the minimum time step")
    return dt
