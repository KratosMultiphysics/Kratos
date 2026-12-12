from typing import Dict, Any
import sys,os
import math

sys.path.append(os.path.join('..','..','..'))

import KratosMultiphysics as Kratos

sys.path.append(os.path.join('..', 'python_scripts'))
import KratosMultiphysics.GeoMechanicsApplication.geomechanics_analysis as analysis


# The following default tolerance values for assertions are identical to the values defined in `test_utilities.h`
default_absolute_tolerance_for_assertions = 1.0e-12
default_relative_tolerance_for_assertions = 1.0e-06


def calculate_delta(expected_value, absolute_tolerance=default_absolute_tolerance_for_assertions, relative_tolerance=default_relative_tolerance_for_assertions):
    return max(absolute_tolerance, relative_tolerance * abs(expected_value))


def get_file_path(filename):
    import os
    return os.path.join(os.path.dirname(__file__), filename)


def make_geomechanics_analysis(model, project_parameters_file_path):
    with open(project_parameters_file_path, 'r') as f:
        project_parameters = Kratos.Parameters(f.read())

    return analysis.GeoMechanicsAnalysis(model, project_parameters)


def run_kratos(file_path, model=None):
    """
    Runs 1 stage in kratos
    :param file_path:
    :return:
    """
    cwd = os.getcwd()

    parameter_file_name = os.path.join(file_path, 'ProjectParameters.json')
    os.chdir(file_path)

    with open(parameter_file_name, 'r') as parameter_file:
        parameters = Kratos.Parameters(parameter_file.read())

    if model is None:
        model = Kratos.Model()
    simulation = analysis.GeoMechanicsAnalysis(model, parameters)
    simulation.Run()

    os.chdir(cwd)
    return simulation


def are_values_almost_equal(expected: Any, actual: Any, abs_tolerance: float = 1e-7) -> bool:
    """
    Checks whether two values are almost equal.

    Args:
        - expected (Any): Expected value.
        - actual (Any): Actual value.

    Returns:
        - True if the values are almost equal, False otherwise.
    """
    # check if the value is a dictionary and check the dictionary
    if isinstance(expected, dict):
        return are_dictionaries_almost_equal(expected, actual)
    elif isinstance(expected, str):
        return expected == actual
    elif isinstance(expected, (list, tuple, set)):
        return are_iterables_almost_equal(expected, actual)
    elif expected is None:
        return actual is None
    elif isinstance(expected, (float, int, complex)):
        return math.isclose(expected, actual, abs_tol=abs_tolerance)
    else:
        raise TypeError(f"Unsupported type {type(expected)}")


def are_iterables_almost_equal(expected, actual,
                               abs_tolerance: float = 1e-7) -> bool:
    """
    Checks whether two iterables are almost equal.

    Args:
        - expected (list, tuple, set): Expected iterable.
        - actual (list, tuple, set): Actual iterable.

    Returns:
        - True if the iterables are almost equal, False otherwise.
    """
    # check if the value is a list, tuple or set and compare the values
    if len(expected) != len(actual):
        return False

    for v_i, actual_i in zip(expected, actual):
        if not are_values_almost_equal(v_i, actual_i, abs_tolerance):
            return False

    return True


def are_dictionaries_almost_equal(expected: Dict[Any, Any],
                                  actual: Dict[Any, Any],
                                  abs_tolerance: float = 1e-7) -> bool:
    """
    Checks whether two dictionaries are equal.

    Args:
        - expected: Expected dictionary.
        - actual: Actual dictionary.

    Returns:
        - True if the dictionaries are equal, False otherwise.
    """
    if len(expected) != len(actual):
        return False

    for k, v in expected.items():

        # check if key is present in both dictionaries
        if k not in actual:
            return False

        # check if values are almost equal
        if not are_values_almost_equal(v, actual[k], abs_tolerance):
            return False

    # all checks passed
    return True


def want_test_plots() -> bool:
    return os.environ.get("KRATOS_GEO_MAKE_TEST_PLOTS", "off").lower() == "on"
