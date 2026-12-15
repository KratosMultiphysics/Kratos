# BSD License, Kratos default license: kratos/license.txt
"""Capillary traction on the physical one-phase Gap-SBM interface."""
import math

import KratosMultiphysics as KM
import KratosMultiphysics.FluidDynamicsApplication as CFD

from KratosMultiphysics.FluidDynamicsApplication.standard_p1_harmonic_extension import P1HistoryInterpolator


def capillary_time_step(water, level_set, coefficient):
    """Conservative explicit limit based on the fixed background meshes."""
    density = min(element.Properties[KM.DENSITY] for element in water.Elements)
    if not math.isfinite(density) or density <= 0.0:
        raise ValueError("Surface tension requires positive finite water density")
    cell_size = min(min(g[2].X - g[0].X, g[2].Y - g[0].Y)
                    for g in (element.GetGeometry() for element in water.Elements))
    for element in level_set.Elements:
        a, b, c = element.GetGeometry()
        ab = b.X - a.X, b.Y - a.Y
        ac = c.X - a.X, c.Y - a.Y
        twice_area = abs(ab[0] * ac[1] - ab[1] * ac[0])
        longest_edge = max(math.hypot(*ab), math.hypot(*ac), math.hypot(c.X - b.X, c.Y - b.Y))
        cell_size = min(cell_size, twice_area / longest_edge)
    if cell_size <= 0.0:
        raise ValueError("Surface tension requires a nondegenerate background mesh")
    return 0.5 * math.sqrt(density * cell_size**3 / (4.0 * math.pi * coefficient))


class OnePhaseSurfaceTension:
    """Recover P1 curvature and assemble a prescribed traction on each water parent."""

    def __init__(self, part):
        self.part = part
        self.interpolator = P1HistoryInterpolator(part)
        self.gradient = KM.ComputeNonHistoricalNodalGradientProcess(
            part, KM.DISTANCE, KM.DISTANCE_GRADIENT, KM.NODAL_AREA)
        self.divergence = None

    def recover_curvature(self):
        self.gradient.Execute()
        for node in self.part.Nodes:
            normal = node.GetValue(KM.DISTANCE_GRADIENT)
            norm = math.hypot(normal[0], normal[1])
            if not math.isfinite(norm):
                raise ValueError(f"Nonfinite level-set gradient at node {node.Id}")
            if norm > 1e-12:
                normal[0] /= norm
                normal[1] /= norm
            else:
                normal[0] = normal[1] = 0.0
            normal[2] = 0.0
            node.SetValue(KM.DISTANCE_GRADIENT, normal)
        if self.divergence is None:
            # Normals have already been normalized with a zero-gradient guard.
            self.divergence = KM.ComputeNonHistoricalNodalNormalDivergenceProcess(
                self.part, KM.DISTANCE_GRADIENT, CFD.CURVATURE, KM.NODAL_AREA, False, True)
        self.divergence.Execute()

    def assemble(self, water, destination, segments, coefficient, basis):
        if not segments:
            return []
        self.recover_curvature()
        root = water.GetRootModelPart()
        next_id = max((condition.Id for condition in root.Conditions), default=0) + 1
        ids = []
        regularized = basis["enabled"] and basis["regularize_velocity"]
        for parent_id, start, end in segments:
            dx, dy = end[0] - start[0], end[1] - start[1]
            length = math.hypot(dx, dy)
            if length <= math.ulp(1.0):
                continue
            normal = dy / length, -dx / length
            parent = water.GetElement(parent_id)
            geometry = parent.GetGeometry()
            lower = geometry[0].X, geometry[0].Y
            upper = geometry[2].X, geometry[2].Y
            face, rule, stress = KM.Matrix(2, 3), KM.Matrix(2, 7), KM.Matrix(2, 4)
            for g, abscissa in enumerate((-1.0 / math.sqrt(3.0), 1.0 / math.sqrt(3.0))):
                t = 0.5 * (1.0 + abscissa)
                point = start[0] + t * dx, start[1] + t * dy
                curvature = self.interpolator.sample_scalar(CFD.CURVATURE, *point)
                if not math.isfinite(curvature):
                    raise ValueError(f"Nonfinite interface curvature at {point}")
                # Only the basis evaluation point is mapped. Traction and
                # quadrature weight refer to the physical interface.
                evaluation = (CFD.MapGapQ1Point(lower, upper, point, basis["onset_distance_factor"],
                                                basis["decay_length_factor"]) if regularized else point)
                endpoint = (start, end)[g]
                for j, value in enumerate((*endpoint, 0.0)):
                    face[g, j] = value
                for j, value in enumerate((*evaluation, 0.0, *normal, 0.0, 0.5 * length)):
                    rule[g, j] = value
                capillary_stress = -coefficient * curvature
                for j, value in enumerate((capillary_stress, 0.0, 0.0, capillary_stress)):
                    stress[g, j] = value
            nodes = [node.Id for node in geometry]
            destination.AddNodes(nodes)
            condition = destination.CreateNewCondition(
                "SbmFluidNeumannCondition2D4N", next_id, nodes, parent.Properties)
            condition.SetValue(KM.SURROGATE_BOUNDARY_FACE_COORDINATES, face)
            condition.SetValue(KM.SURROGATE_BOUNDARY_PROJECTION, rule)
            condition.SetValue(KM.CAUCHY_STRESS_TENSOR, stress)
            ids.append(next_id)
            next_id += 1
        return ids
