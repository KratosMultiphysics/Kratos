import os
from dataclasses import dataclass
from typing import Dict, List

import KratosMultiphysics as Kratos
import KratosMultiphysics.GeoMechanicsApplication as KratosGeo
import KratosMultiphysics.KratosUnittest as KratosUnittest
from KratosMultiphysics.GeoMechanicsApplication.geomechanics_analysis import (
    GeoMechanicsAnalysis,
)

HEIGHT = 4.0  # m
CREST_WIDTH = 3.0  # m
SLOPE = 0.5  # horizontal distance per vertical distance of the downstream face
UPSTREAM_HEAD = 3.6  # m
DOWNSTREAM_HEAD = 0.4  # m
NUMBER_OF_LAYERS = 5


@dataclass
class SeepageDamResult:
    number_of_iterations: int
    seepage_node_ids: List[int]
    is_fixed: Dict[int, bool]
    water_pressures: Dict[int, float]
    water_flow_rates: Dict[int, float]


def _add_mesh(model_part, element_name, divisions):
    """
    Fills the model part with a structured mesh of the dam, which consists of horizontal layers.
    The upstream face is vertical, the downstream face is inclined.
    """
    properties = model_part.CreateNewProperties(0)

    def node_id(i, j):
        return j * (divisions + 1) + i + 1

    for j in range(divisions + 1):
        y = HEIGHT * j / divisions
        width = CREST_WIDTH + SLOPE * (HEIGHT - y)
        for i in range(divisions + 1):
            model_part.CreateNewNode(node_id(i, j), width * i / divisions, y, 0.0)

    layers = [
        model_part.CreateSubModelPart(f"layer_{index + 1}")
        for index in range(NUMBER_OF_LAYERS)
    ]
    number_of_elements = 0
    for j in range(divisions):
        layer = layers[j * NUMBER_OF_LAYERS // divisions]
        for i in range(divisions):
            a, b, c, d = (
                node_id(i, j),
                node_id(i + 1, j),
                node_id(i + 1, j + 1),
                node_id(i, j + 1),
            )
            if element_name.endswith("2D4N"):
                connectivities = [[a, b, c, d]]
            elif (i + j) % 2 == 1:
                connectivities = [[a, b, c], [a, c, d]]
            else:
                connectivities = [[a, b, d], [b, c, d]]
            for connectivity in connectivities:
                number_of_elements += 1
                layer.AddNodes(connectivity)
                layer.CreateNewElement(
                    element_name, number_of_elements, connectivity, properties
                )

    tolerance = 1.0e-9
    upstream_ids = [node_id(0, j) for j in range(divisions + 1)]
    downstream_ids = [node_id(divisions, j) for j in range(divisions + 1)]

    def is_below(id, head):
        return model_part.GetNode(id).Y <= head + tolerance

    model_part.CreateSubModelPart("upstream_water").AddNodes(
        [id for id in upstream_ids if is_below(id, UPSTREAM_HEAD)]
    )
    model_part.CreateSubModelPart("downstream_water").AddNodes(
        [id for id in downstream_ids if is_below(id, DOWNSTREAM_HEAD)]
    )

    seepage_face = model_part.CreateSubModelPart("seepage_face")
    seepage_ids = [
        id
        for id in downstream_ids
        if model_part.GetNode(id).Y >= DOWNSTREAM_HEAD - tolerance
    ]
    seepage_face.AddNodes(seepage_ids)
    for index, connectivity in enumerate(zip(seepage_ids, seepage_ids[1:]), start=1):
        seepage_face.CreateNewCondition(
            "GeoSeepageCondition2D2N", index, list(connectivity), properties
        )
    return seepage_ids


def run_seepage_dam(
    materials_filename,
    element_name,
    divisions,
    initial_head,
    max_switches_per_seepage_node=None,
    max_iterations=100,
):
    """
    Calculates the steady-state groundwater flow through a dam with a seepage face. Raises a
    RuntimeError if the solution does not converge.
    """
    directory = os.path.dirname(__file__)
    with open(os.path.join(directory, "ProjectParameters.json"), "r") as f:
        parameters = Kratos.Parameters(f.read())

    solver_settings = parameters["solver_settings"]
    solver_settings["material_import_settings"]["materials_filename"].SetString(
        os.path.join(directory, materials_filename)
    )
    solver_settings["max_iterations"].SetInt(max_iterations)
    if max_switches_per_seepage_node is not None:
        solver_settings.AddInt(
            "max_switches_per_seepage_node", max_switches_per_seepage_node
        )
    initial_field = parameters["processes"]["constraints_process_list"][0]["Parameters"]
    initial_field["reference_coordinate"].SetDouble(initial_head)

    model = Kratos.Model()
    model_part = model.CreateModelPart("PorousDomain")
    # The analysis adds the solution step variables, which must be done before adding the nodes
    analysis = GeoMechanicsAnalysis(model, parameters)
    seepage_ids = _add_mesh(model_part, element_name, divisions)
    analysis.Run()

    def nodal_values(variable):
        return {
            node.Id: node.GetSolutionStepValue(variable) for node in model_part.Nodes
        }

    return SeepageDamResult(
        number_of_iterations=model_part.ProcessInfo[Kratos.NL_ITERATION_NUMBER],
        seepage_node_ids=seepage_ids,
        is_fixed={
            id: model_part.GetNode(id).IsFixed(Kratos.WATER_PRESSURE)
            for id in seepage_ids
        },
        water_pressures=nodal_values(Kratos.WATER_PRESSURE),
        water_flow_rates=nodal_values(KratosGeo.NODAL_WATER_FLOW_RATE),
    )


class KratosGeoMechanicsSeepageDamTests(KratosUnittest.TestCase):
    """
    Steady-state groundwater flow through dams for which switching the seepage nodes is close to
    unstable. The tests compare the ways in which the strategy can switch seepage nodes. For more
    information, see the README.md file in this folder.
    """

    ONE_NODE_PER_ITERATION = 0
    ALL_NODES_WITHOUT_FALLBACK = 1000000

    def _assert_does_not_converge(self, *args, **kwargs):
        with self.assertRaisesRegex(
            RuntimeError, "The maximum number of cycles is reached without convergence!"
        ):
            run_seepage_dam(*args, **kwargs)

    def _assert_seepage_conditions_hold(self, result):
        """
        A seepage node either has zero water pressure and no inflow, or no water flow and suction
        """
        for id in result.seepage_node_ids:
            if result.is_fixed[id]:
                self.assertEqual(result.water_pressures[id], 0.0)
                self.assertGreaterEqual(result.water_flow_rates[id], -1.0e-11)
            else:
                self.assertGreaterEqual(result.water_pressures[id], 0.0)

        # The solution must have both types of nodes, otherwise the above has little meaning
        self.assertEqual(set(result.is_fixed.values()), {True, False})

    def _assert_same_solution(self, first, second, water_pressure_tolerance):
        self.assertEqual(first.is_fixed, second.is_fixed)
        for id, water_pressure in first.water_pressures.items():
            self.assertAlmostEqual(
                water_pressure, second.water_pressures[id], delta=water_pressure_tolerance
            )

    def test_switching_all_nodes_yields_same_solution_in_fewer_iterations(self):
        dam = ("MaterialParameters_homogeneous.json", "SteadyStatePwElement2D4N", 24, 0.4)

        all_nodes = run_seepage_dam(*dam)
        one_node = run_seepage_dam(
            *dam, max_switches_per_seepage_node=self.ONE_NODE_PER_ITERATION
        )

        self._assert_seepage_conditions_hold(all_nodes)
        self._assert_same_solution(all_nodes, one_node, water_pressure_tolerance=1.0)
        self.assertLess(all_nodes.number_of_iterations, one_node.number_of_iterations)

    def test_layered_dam_requires_fallback_to_one_node_per_iteration(self):
        dam = ("MaterialParameters_layered.json", "SteadyStatePwElement2D3N", 24, 4.5)

        self._assert_does_not_converge(
            *dam, max_switches_per_seepage_node=self.ALL_NODES_WITHOUT_FALLBACK
        )

        with_fallback = run_seepage_dam(*dam)
        one_node = run_seepage_dam(
            *dam, max_switches_per_seepage_node=self.ONE_NODE_PER_ITERATION
        )
        self._assert_seepage_conditions_hold(with_fallback)
        self._assert_same_solution(
            with_fallback, one_node, water_pressure_tolerance=50.0
        )

    def test_homogeneous_dam_does_not_converge_with_one_node_per_iteration(self):
        dam = ("MaterialParameters_homogeneous.json", "SteadyStatePwElement2D3N", 24, 0.4)

        self._assert_does_not_converge(
            *dam, max_switches_per_seepage_node=self.ONE_NODE_PER_ITERATION
        )

        self._assert_seepage_conditions_hold(run_seepage_dam(*dam))


if __name__ == "__main__":
    KratosUnittest.main()
