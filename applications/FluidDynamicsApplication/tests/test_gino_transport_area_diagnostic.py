"""Checks for the optional Gino water-area diagnostic."""

from pathlib import Path
from tempfile import TemporaryDirectory
from types import SimpleNamespace

import KratosMultiphysics as KM
import KratosMultiphysics.KratosUnittest as KratosUnittest
from KratosMultiphysics import python_linear_solver_factory
from KratosMultiphysics.FluidDynamicsApplication.gino_advection_step_diagnostic import (
    capture_advection, replay_advection)
from KratosMultiphysics.FluidDynamicsApplication import gino_transport_area_diagnostic as diagnostic
from KratosMultiphysics.FluidDynamicsApplication import gino_incompressibility_diagnostic as incompressibility
from KratosMultiphysics.FluidDynamicsApplication.two_fluid_level_set_transport import TwoFluidLevelSetTransport


class TestGinoTransportAreaDiagnostic(KratosUnittest.TestCase):
    def test_exact_frozen_advection_reproduces_recorded_distance(self):
        linear_settings = {"solver_type": "skyline_lu_factorization"}
        solver = python_linear_solver_factory.ConstructSolver(KM.Parameters('{"solver_type":"skyline_lu_factorization"}'))
        model = KM.Model()
        transport = TwoFluidLevelSetTransport(model, "LevelSet", (0., 0.), (1., 1.), (4, 4), solver)
        transport.initialize(lambda x, y: y - 0.44)
        with TemporaryDirectory() as directory:
            snapshot = Path(directory) / "step.npz"
            transport._advection_observer = capture_advection(snapshot, transport, 1, linear_settings)
            try:
                transport.advance(0.01, lambda x, y, phase: (0.0, y * (1.0 - y), 0.0), redistance=False)
                result = replay_advection(snapshot)
            finally:
                transport.close()
        self.assertEqual(result["snapshot_step"], 1)
        self.assertTrue(result["recorded_bfecc"])
        self.assertAlmostEqual(result["dt"], 0.01)
        self.assertLess(result["maximum_recorded_distance_difference"], 1e-12)
        for key in ("water_area", "vertical_first_moment"):
            self.assertAlmostEqual(result["recorded_change"][key], result["replayed_change"][key], places=12)
            self.assertGreater(result["recorded_change"][key], 0.0)
            self.assertGreater(result["material_contour_change"][key], 0.0)

    def test_wall_band_clips_crossing_polygons(self):
        square = [(0., 0.), (2., 0.), (2., 1.), (0., 1.)]
        self.assertAlmostEqual(diagnostic._polygon_area(diagnostic._clip_right(square, 1.5)), .5)
        self.assertAlmostEqual(diagnostic._polygon_area(diagnostic._clip_right(list(reversed(square)), 1.5)), .5)
        self.assertEqual(diagnostic._polygon_area(diagnostic._clip_right(square, 3.)), 0.)
        self.assertAlmostEqual(diagnostic._polygon_area(diagnostic._clip_right(square, 0.)), 2.)

    def test_accepted_budget_separates_cleanup_stages(self):
        band = {"convection_water_area_change": -.03, "redistancing_water_area_change": .01,
                "redistance_applied": True, "maximum_transport_cfl": .4,
                "removed_disconnected_components": [
                    {"stage": "advection", "water_area_change": -.005},
                    {"stage": "redistancing", "water_area_change": .002}]}
        lifecycle = SimpleNamespace(dt=.001, mass_source=False,
                                    transport=SimpleNamespace(bfecc=True, band_diagnostics=band),
                                    _general_overlay={"water_area": .977})
        record = diagnostic._accepted_record(lifecycle, 1., 1., None)
        self.assertAlmostEqual(record["advection_change"], -.03)
        self.assertAlmostEqual(record["redistancing_change"], .01)
        self.assertAlmostEqual(record["cleanup_after_advection"], -.005)
        self.assertAlmostEqual(record["cleanup_after_redistancing"], .002)
        self.assertAlmostEqual(record["unaccounted_change"], 0.)

    def test_p1_divergence_uses_the_pre_advection_water(self):
        class Node:
            def __init__(self, node_id, x, y):
                self.Id, self.X, self.Y = node_id, x, y

            def GetSolutionStepValue(self, variable):
                return (self.X, self.Y, 0.)

        nodes = [Node(1, 0., 0.), Node(2, 1., 0.), Node(3, 0., 1.)]
        element = SimpleNamespace(GetGeometry=lambda: nodes)
        part = SimpleNamespace(Nodes=nodes, Elements=[element])
        transport = SimpleNamespace(level_set_mesh_type="body_fitted", tolerance=1e-10)
        result = diagnostic._transport_divergence(transport, part, {1: -1., 2: -1., 3: -1.}, .5)
        self.assertAlmostEqual(result["water_area"], .5)
        self.assertAlmostEqual(result["integral_water_divergence"], 1.)
        self.assertAlmostEqual(result["near_right_wall_integral"], .25)
        self.assertAlmostEqual(result["maximum_right_wall_normal_speed"], 1.)

    def test_q1_volume_and_boundary_flux_balance(self):
        class Node:
            def __init__(self, x, y):
                self.X, self.Y = x, y

            def GetSolutionStepValue(self, variable):
                return (self.X, -2*self.Y, 0.)

        nodes = [Node(0., 0.), Node(1., 0.), Node(1., 1.), Node(0., 1.)]
        parent = SimpleNamespace(GetGeometry=lambda: nodes)
        phase = SimpleNamespace(GetElement=lambda element_id: parent)
        boundaries = [(0, 0, 1, 0, (0., 0.), (0., 1.), (-1., 0.), 1.),
                      (0, 1, 1, 0, (1., 0.), (1., 1.), (1., 0.), 1.),
                      (0, 2, 1, 0, (0., 0.), (1., 0.), (0., -1.), 1.),
                      (0, 3, 1, 0, (0., 1.), (1., 1.), (0., 1.), 1.)]
        lifecycle = SimpleNamespace(_general_ownership={"bulk_cells": {1}, "gap_triangles": [],
                                                       "tank_boundary": boundaries, "pieces": [],
                                                       "parents": {}, "shared_edges": []},
                                    gap_basis_regularization_settings={"enabled": False})
        result = incompressibility.q1_field(lifecycle, phase, None)
        self.assertAlmostEqual(result["integral_water_divergence"], -1.)
        self.assertAlmostEqual(result["divergence_l2"], 1.)
        self.assertAlmostEqual(result["negative_divergence_integral"], -1.)
        self.assertAlmostEqual(result["boundary_flux"]["right"], 1.)
        self.assertAlmostEqual(result["boundary_flux"]["top"], -2.)
        self.assertAlmostEqual(result["divergence_minus_boundary_and_jump"], 0.)

    def test_p1_clipped_water_and_extension_support(self):
        class Node:
            def __init__(self, node_id, x, y):
                self.Id, self.X, self.Y = node_id, x, y

            def GetSolutionStepValue(self, variable):
                return (self.X, self.Y, 0.)

        nodes = [Node(1, 0., 0.), Node(2, 1., 0.), Node(3, 1., 1.), Node(4, 0., 1.)]
        part = SimpleNamespace(Nodes=nodes, Elements=[
            SimpleNamespace(Id=8, GetGeometry=lambda: nodes[:3]),
            SimpleNamespace(Id=9, GetGeometry=lambda: [nodes[0], nodes[2], nodes[3]])])
        transport = SimpleNamespace(tolerance=1e-10, fixed_solids=[])
        result = incompressibility.p1_field(transport, part, {1: -1., 2: 1., 3: 1., 4: -1.})
        self.assertAlmostEqual(result["water_area"], .5)
        self.assertAlmostEqual(result["integral_water_divergence"], 1.)
        self.assertAlmostEqual(result["divergence_l2"], 2*(.5**.5))
        self.assertAlmostEqual(result["nodal_support"]["includes_nonwater_node"]["water_area"], .5)
        self.assertAlmostEqual(result["physical_boundary_flux"], 1.)

    def test_q1_reports_jump_between_parent_traces(self):
        class Node:
            def __init__(self, x, y, velocity):
                self.X, self.Y, self.velocity = x, y, velocity

            def GetSolutionStepValue(self, variable):
                return self.velocity

        def parent(x, velocity):
            nodes = [Node(x, 0., velocity), Node(x+1., 0., velocity),
                     Node(x+1., 1., velocity), Node(x, 1., velocity)]
            return SimpleNamespace(GetGeometry=lambda: nodes)

        parents = {1: parent(0., (1., 0., 0.)), 2: parent(1., (0., 0., 0.))}
        left = [(0., 0.), (1., 0.), (1., 1.)]
        right = [(1., 0.), (2., 0.), (1., 1.)]
        lifecycle = SimpleNamespace(_general_ownership={
            "bulk_cells": set(), "gap_triangles": [(1, left), (2, right)],
            "pieces": [(1, left), (2, right)], "parents": {0: 1, 1: 2},
            "shared_edges": [(0, 1, ((1., 0.), (1., 1.)))]},
            gap_basis_regularization_settings={"enabled": False})
        result = incompressibility.q1_field(lifecycle, SimpleNamespace(GetElement=parents.get), None)
        self.assertAlmostEqual(result["integral_water_divergence"], 0.)
        self.assertAlmostEqual(result["internal_gap_interface_flux_jump"], 1.)


if __name__ == "__main__":
    KratosUnittest.main()
