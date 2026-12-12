"""Read GeoMechanics results from an analysis or from output files.

Simulation queries use the model part of the first output process. Nodal and
element results follow the iteration order of that model part.
"""

import csv
import math

import KratosMultiphysics as Kratos
import KratosMultiphysics.GeoMechanicsApplication as KratosGeo
import KratosMultiphysics.StructuralMechanicsApplication as KratosStructural
from KratosMultiphysics.GeoMechanicsApplication.gid_output_file_reader import GiDOutputFileReader


def _output_model_part(simulation):
    return simulation._GetListOfOutputProcesses()[0].model_part


def get_nodal_variable(simulation, variable, node_ids=None):
    """Return current solution step values, optionally filtered by node ID."""
    nodes = _output_model_part(simulation).Nodes
    return [node.GetSolutionStepValue(variable) for node in nodes
            if not node_ids or node.Id in node_ids]


def get_displacement(simulation):
    return get_nodal_variable(simulation, Kratos.DISPLACEMENT)


def get_velocity(simulation):
    return get_nodal_variable(simulation, Kratos.VELOCITY)


def get_temperature(simulation):
    return get_nodal_variable(simulation, Kratos.TEMPERATURE)


def get_water_pressure(simulation):
    return get_nodal_variable(simulation, Kratos.WATER_PRESSURE)


def get_hydraulic_discharge(simulation):
    return get_nodal_variable(simulation, KratosGeo.HYDRAULIC_DISCHARGE)


def get_nodal_coordinates(simulation):
    """Return the original coordinates of each node."""
    return [[node.X0, node.Y0, node.Z0] for node in _output_model_part(simulation).Nodes]


def get_gauss_coordinates(simulation):
    """Return integration point coordinates grouped by element."""
    return [element.GetIntegrationPoints() for element in _output_model_part(simulation).Elements]


def get_on_integration_points(simulation, kratos_variable):
    """Return integration point values grouped by element."""
    model_part = _output_model_part(simulation)
    return [element.CalculateOnIntegrationPoints(kratos_variable, model_part.ProcessInfo)
            for element in model_part.Elements]


def get_green_lagrange_strain_tensor(simulation):
    return get_on_integration_points(simulation, Kratos.GREEN_LAGRANGE_STRAIN_TENSOR)


def get_cauchy_stress_tensor(simulation):
    return get_on_integration_points(simulation, Kratos.CAUCHY_STRESS_TENSOR)


def get_total_stress_tensor(simulation):
    return get_on_integration_points(simulation, KratosGeo.TOTAL_STRESS_TENSOR)


def get_local_stress_vector(simulation):
    return get_on_integration_points(simulation, KratosGeo.LOCAL_STRESS_VECTOR)


def get_bending_moments(simulation):
    return get_on_integration_points(simulation, KratosStructural.BENDING_MOMENT)


def get_hydraulic_head_with_integration_points(simulation):
    """Return parallel lists of x, y and hydraulic head at integration points."""
    model_part = _output_model_part(simulation)
    x, y, head = [], [], []
    for element in model_part.Elements:
        values = element.CalculateOnIntegrationPoints(KratosGeo.HYDRAULIC_HEAD, model_part.ProcessInfo)
        points = element.GetIntegrationPoints()
        for index, value in enumerate(values):
            x.append(points[index][0])
            y.append(points[index][1])
            head.append(value)
    return x, y, head


def get_pipe_active_in_elements(simulation):
    """Return the activation flags of pipe elements only."""
    return [element.GetValue(KratosGeo.PIPE_ACTIVE)
            for element in _output_model_part(simulation).Elements
            if element.Has(KratosGeo.PIPE_ELEMENT_LENGTH)]


def get_pipe_length(simulation):
    """Return the combined length of active pipe elements."""
    return sum(element.GetValue(KratosGeo.PIPE_ELEMENT_LENGTH)
               for element in _output_model_part(simulation).Elements
               if element.GetValue(KratosGeo.PIPE_ACTIVE))


def _make_key(row, key_field_names):
    if len(key_field_names) == 1:
        return int(row[key_field_names[0]])
    return tuple(int(row[field_name]) for field_name in key_field_names)


def get_values_from_csv(csv_filepath, key_field_names, value_field_names):
    """Map integer or composite keys to dictionaries of floating-point values."""
    with open(csv_filepath, newline="") as csv_file:
        return {
            _make_key(row, key_field_names):
                {field: float(row[field]) for field in value_field_names}
            for row in csv.DictReader(csv_file)
        }


def get_values_from_csv_as_vectors(csv_filepath, key_field_names, value_field_names):
    """Read each row as a vector in the requested column order."""
    rows = get_values_from_csv(csv_filepath, key_field_names, value_field_names)
    return {key: [row[field] for field in value_field_names] for key, row in rows.items()}


def get_values_from_csv_grouped(csv_filepath, grouping_key_field_name, entry_key_field_names,
                                value_field_names):
    """Group vectors by the first key column, using tuples for the remaining keys."""
    grouped_results = {}
    rows = get_values_from_csv_as_vectors(
        csv_filepath, grouping_key_field_name + entry_key_field_names, value_field_names
    )
    for key, vector in rows.items():
        if not isinstance(key, tuple):
            key = (key,)
        grouped_results.setdefault(key[0], {})[key[1:]] = vector
    return grouped_results


def get_nodal_variable_from_ascii(filename: str, variable: str):
    """Read one GiD ASCII nodal result as time -> node ID -> scalar or vector."""
    output = GiDOutputFileReader().read_output_from(filename)
    return {
        result["time"]: {item["node"]: item["value"] for item in result["values"]}
        for result in output.get("results", {}).get(variable, [])
        if result["location"] == "OnNodes"
    }


def read_coordinates_from_post_msh_file(file_path, node_ids=None):
    """Read GiD mesh coordinates in file order or in the requested node order."""
    node_map = {}
    with open(file_path) as mesh_file:
        reading_coordinates = False
        for line in mesh_file:
            line = line.strip()
            if line == "Coordinates":
                reading_coordinates = True
            elif line == "End Coordinates":
                reading_coordinates = False
            elif reading_coordinates and line:
                node_id, *coordinates = line.split()
                node_map[int(node_id)] = tuple(float(value) for value in coordinates)

    if node_ids is None:
        return list(node_map.values())
    return [node_map[node_id] for node_id in node_ids]


def get_nodal_values_from_json_output(json_output, result_item_label, node_ids, index=0):
    """Select one time index from parsed JSON results in the requested node order."""
    return [json_output[f"NODE_{node_id}"][result_item_label][index] for node_id in node_ids]


def get_bending_moments_from_json_output(json_output, node_ids):
    return get_nodal_values_from_json_output(json_output, "BENDING_MOMENT", node_ids)


def get_shear_forces_from_json_output(json_output, node_ids):
    return get_nodal_values_from_json_output(json_output, "SHEAR_FORCE", node_ids)


def get_normal_forces_from_json_output(json_output, node_ids):
    return get_nodal_values_from_json_output(json_output, "AXIAL_FORCE", node_ids)


def get_total_displacement_x_from_json_output(json_output, node_ids):
    return get_nodal_values_from_json_output(json_output, "TOTAL_DISPLACEMENT_X", node_ids)


def get_data_points_from_file(file_path, data_point_extractor):
    """Apply the extractor to stripped lines, skipping comments and empty lines."""
    result = []
    with open(file_path) as data_file:
        for line in data_file:
            line = line.strip()
            if line and not line.startswith("#"):
                result.append(data_point_extractor(line))
    return result


def compute_distance(point1, point2):
    """Compute the distance between two points in the xy-plane."""
    return math.hypot(point1[0] - point2[0], point1[1] - point2[1])


def compute_mean_list(values):
    return sum(values) / len(values)


def find_closest_index_greater_than_value(input_list, value):
    """Find the first index in an ascending sequence with a value strictly above the threshold."""
    for index, list_value in enumerate(input_list):
        if value < list_value:
            return index
    return None
