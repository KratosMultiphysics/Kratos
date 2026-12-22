import csv
import math
import os
from pathlib import Path

import KratosMultiphysics as Kratos
import KratosMultiphysics.KratosUnittest as KratosUnittest
import test_helper
import helper_utilities
import numpy as np
from KratosMultiphysics.GeoMechanicsApplication.unit_conversions import per_second_to_per_day
from KratosMultiphysics.project import Project

if test_helper.want_test_plots():
    import KratosMultiphysics.GeoMechanicsApplication.geo_plot_utilities as plot_utils

from KratosMultiphysics.GeoMechanicsApplication.gid_output_file_reader import (
    GiDOutputFileReader,
)


class KratosGeoMechanicsLeveeSeepageTests(KratosUnittest.TestCase):
    """Compare steady-state levee seepage with commercial FE reference profiles."""

    PHREATIC_LINE_TOLERANCE = 0.15  # m
    FLUX_RELATIVE_TOLERANCE = 0.085 # fraction
    FLUX_ABSOLUTE_TOLERANCE = 0.01  # m/day
    SATURATION_TOLERANCE = 0.075

    def _read_reference(self, filename, columns):
        with open(filename, newline="") as csv_file:
            reader = csv.DictReader(csv_file, skipinitialspace=True)
            points = [tuple(float(row[column]) for column in columns) for row in reader]
        self.assertTrue(points, f"{filename} must contain reference values")
        return sorted(points)

    def _section_profile(self, model_part, nodal_values, x):
        # The case uses linear triangles: edge intersections define a piecewise
        # linear vertical profile without introducing a different triangulation.
        points = {}
        for element in model_part.Elements:
            nodes = list(element.GetGeometry())
            self.assertEqual(len(nodes), 3, "Section interpolation requires 2D3N elements")
            for first, second in zip(nodes, nodes[1:] + nodes[:1]):
                if first.X == second.X:
                    if math.isclose(first.X, x, abs_tol=1e-10, rel_tol=0.0):
                        for node in (first, second):
                            points[round(node.Y, 10)] = nodal_values[node.Id]
                    continue
                if min(first.X, second.X) <= x <= max(first.X, second.X):
                    edge = sorted((first, second), key=lambda node: node.X)
                    xp = [node.X for node in edge]
                    yp = [node.Y for node in edge]
                    y = np.interp(x, xp, yp)
                    points[round(y, 10)] = tuple(
                        np.interp(x, xp, [a, b])
                        for a, b in zip(nodal_values[edge[0].Id], nodal_values[edge[1].Id])
                    )
        self.assertGreaterEqual(len(points), 2, f"No vertical mesh section at x = {x}")
        return sorted(points.items())

    def _interpolate_at_y(self, profile, y):
        self.assertGreaterEqual(y, profile[0][0], f"Reference y = {y} is below the mesh")
        self.assertLessEqual(y, profile[-1][0], f"Reference y = {y} is above the mesh")
        for (lower_y, lower), (upper_y, upper) in zip(profile, profile[1:]):
            if lower_y <= y <= upper_y:
                if np.isscalar(lower):
                    return np.interp(y, [lower_y, upper_y], [lower, upper])

                return tuple(
                    np.interp(y, [lower_y, upper_y], [a, b])
                    for a, b in zip(lower, upper)
                )
        self.fail(f"Cannot interpolate the reference elevation y = {y}")

    def _phreatic_elevation(self, profile, x):
        elevations = {y for y, values in profile if values[0] == 0.0}
        for (lower_y, lower), (upper_y, upper) in zip(profile, profile[1:]):
            lower_pressure, upper_pressure = lower[0], upper[0]
            self.assertFalse(
                lower_pressure == upper_pressure == 0.0,
                f"The p = 0 elevation is ambiguous at x = {x}: a whole interval is zero",
            )
            if lower_pressure * upper_pressure < 0.0:
                if lower_pressure > upper_pressure:
                    lower_pressure, upper_pressure = upper_pressure, lower_pressure
                    lower_y, upper_y = upper_y, lower_y
                elevations.add(
                    np.interp(0.0, [lower_pressure, upper_pressure], [lower_y, upper_y])
                )
        self.assertEqual(
            len(elevations), 1,
            f"Expected one p = 0 crossing at x = {x}, found {sorted(elevations)}",
        )
        return elevations.pop()

    def _create_profile_plot(self, file_path, filename, actual, expected, xlabel, ylabel):
        plot_utils._make_plot(
            [
                plot_utils.DataSeries(actual, label="Kratos", line_style="-", marker=""),
                plot_utils.DataSeries(
                    expected, label="Commercial FE package", line_style="", marker="x"
                ),
            ],
            os.path.join(file_path, filename),
            xlabel=xlabel,
            ylabel=ylabel,
            yaxis_inverted=False,
        )

    def _create_profile_sub_plots(self, plot_file_path, data_series_per_subplot, subplot_titles, xlabel, ylabel):
        plot_utils.make_sub_plots(
            data_series_per_subplot,
            plot_file_path,
            titles=subplot_titles,
            xlabel=xlabel,
            ylabel=ylabel,
            )

    def _make_kratos_data_series(self, data_points):
        return plot_utils.DataSeries(
            data_points,
            label="Kratos",
            line_style="-",
            marker="",
        )

    def _make_reference_data_series(self, data_points):
        return plot_utils.DataSeries(
            data_points,
            label="Commercial FE package",
            line_style="",
            marker="x",
        )

    def _flux_magnitude_per_day(self, values):
        return per_second_to_per_day(math.hypot(*values))

    def test_levee_seepage(self):
        file_path = test_helper.get_file_path('test_levee_seepage')
        with KratosUnittest.WorkFolderScope(file_path, __file__):
            reference_phreatic = self._read_reference(
                "reference_phreatic_line.csv", ("X", "Y")
            )
            reference_flux = self._read_reference(
                "reference_flux_at_x_20.csv", ("Y", "Flux")
            )
            reference_saturation = self._read_reference(
                "reference_saturation_at_x_4.csv", ("Y", "Effective Saturation")
            )
            with open("ProjectParameters.json", "r") as f:
                project_parameters = Kratos.Parameters(f.read())
            project = helper_utilities.run_orchestrator(project_parameters)
            output_data = GiDOutputFileReader().read_output_from(
                "levee_seepage_find_phreatic_surface_and_outflow_region.post.res"
            )

        self.assertTrue(all(flux >= 0.0 for _, flux in reference_flux))
        self.assertTrue(all(0.0 <= value <= 1.0 for _, value in reference_saturation))

        model_part = project.GetModel().GetModelPart(
            "PorousDomain.porous_computational_model_part"
        )
        node_ids = [node.Id for node in model_part.Nodes]
        pressures, fluxes, saturations = (
            GiDOutputFileReader.nodal_values_at_time(variable, 1.0, output_data, node_ids)
            for variable in ("WATER_PRESSURE", "FLUID_FLUX_VECTOR", "EFFECTIVE_SATURATION")
        )
        nodal_values = {
            node_id: (pressure, *flux, saturation)
            for node_id, pressure, flux, saturation in zip(
                node_ids, pressures, fluxes, saturations
            )
        }
        phreatic = [
            (x, self._phreatic_elevation(
                self._section_profile(model_part, nodal_values, x), x
            ))
            for x, _ in reference_phreatic
        ]
        flux_profile = [
            (y, values[1:4])
            for y, values in self._section_profile(model_part, nodal_values, 20.0)
        ]
        saturation_profile = [
            (y, values[4])
            for y, values in self._section_profile(model_part, nodal_values, 4.0)
        ]
        actual_flux = [
            (y, self._flux_magnitude_per_day(self._interpolate_at_y(flux_profile, y)))
            for y, _ in reference_flux
        ]
        actual_saturation = [
            (y, self._interpolate_at_y(saturation_profile, y))
            for y, _ in reference_saturation
        ]

        if test_helper.want_test_plots():
            self._create_profile_plot(
                file_path, "phreatic_line.svg", phreatic, reference_phreatic, "X [m]", "Y [m]"
            )
            self._create_profile_plot(
                file_path, "fluxes_for_x_20.svg",
                [
                    (self._flux_magnitude_per_day(values), y)
                    for y, values in flux_profile
                ],
                [(flux, y) for y, flux in reference_flux], "|Flux| [m/d]", "Y [m]",
            )
            self._create_profile_plot(
                file_path, "saturation_for_x_4.svg",
                [(values, y) for y, values in saturation_profile],
                [(saturation, y) for y, saturation in reference_saturation],
                "Effective saturation [-]", "Y [m]",
            )

        for (x, actual), (_, expected) in zip(phreatic, reference_phreatic):
            with self.subTest(profile="phreatic line", x=x):
                self.assertAlmostEqual(actual, expected, delta=self.PHREATIC_LINE_TOLERANCE)
        for (y, actual), (_, expected) in zip(actual_flux, reference_flux):
            tolerance = max(
                self.FLUX_ABSOLUTE_TOLERANCE,
                self.FLUX_RELATIVE_TOLERANCE * abs(expected)
            )
            with self.subTest(profile="flux magnitude", x=20.0, y=y):
                self.assertAlmostEqual(actual, expected, delta=tolerance)
        for (y, actual), (_, expected) in zip(actual_saturation, reference_saturation):
            with self.subTest(profile="effective saturation", x=4.0, y=y):
                self.assertAlmostEqual(actual, expected, delta=self.SATURATION_TOLERANCE)


    def run_simulation_with_time_dependent_river_head(self, variant_dir_name):
        file_path = test_helper.get_file_path(Path('test_levee_seepage') / 'time-dependent_river_head' / variant_dir_name)
        with KratosUnittest.WorkFolderScope(file_path, __file__):
            with open(Path("..") / "common" / "ProjectParameters.json", "r") as f:
                project_parameters = Kratos.Parameters(f.read())

            project = Project(project_parameters)
            try:
                helper_utilities.run_orchestrator2(project)
            except BaseException as e:
                print(f"{e}\n\nTrying to generate plots...")

            steady_state_analysis_output = GiDOutputFileReader().read_output_from(
                "levee_seepage_find_phreatic_surface_and_outflow_region_steady_state.post.res"
            )
            transient_analysis_output = GiDOutputFileReader().read_output_from(
                "levee_seepage_find_phreatic_surface_and_outflow_region_transient.post.res"
            )

            output_times_in_days = range(1, 11)
            model_part = project.GetModel().GetModelPart(
                "PorousDomain.porous_computational_model_part"
            )
            node_ids = [node.Id for node in model_part.Nodes]

            if test_helper.want_test_plots():
                subplot_titles = ["Day 0 (steady-state)"] + [f"Day {day} (transient)" for day in output_times_in_days]
                phreatic_line_data_series_per_day = []
                flux_data_series_per_day = []
                effective_saturation_data_series_per_day = []

                # Add results of the initial steady-state analysis
                time = 0.0
                pressures, fluxes, saturations = (
                    GiDOutputFileReader.nodal_values_at_time(variable, time, steady_state_analysis_output, node_ids)
                    for variable in ("WATER_PRESSURE", "FLUID_FLUX_VECTOR", "EFFECTIVE_SATURATION")
                )
                nodal_values = {
                    node_id: (pressure, *flux, saturation)
                    for node_id, pressure, flux, saturation in zip(
                        node_ids, pressures, fluxes, saturations
                    )
                }
                phreatic = [
                    (x, self._phreatic_elevation(
                        self._section_profile(model_part, nodal_values, x), x
                    ))
                    for x in range(-3, 20)
                ]
                flux_profile = [
                    (y, values[1:4])
                    for y, values in self._section_profile(model_part, nodal_values, 20.0)
                ]
                saturation_profile = [
                    (y, values[4])
                    for y, values in self._section_profile(model_part, nodal_values, 4.0)
                ]

                # Add the phreatic lines of the initial steady-state analysis
                data_series_collection = []
                data_series_collection.append(self._make_kratos_data_series(phreatic))
                reference_phreatic = self._read_reference(
                    "expected_phreatic_line_InitialPhase.csv", ("X", "Y")
                )
                data_series_collection.append(self._make_reference_data_series(reference_phreatic))
                phreatic_line_data_series_per_day.append(data_series_collection)

                # Add the fluxes of the initial steady-state analysis
                data_series_collection = []
                data_series_collection.append(self._make_kratos_data_series(
                    [
                        (self._flux_magnitude_per_day(values), y)
                        for y, values in flux_profile
                    ]
                ))
                reference_flux = self._read_reference(
                    "expected_flux_at_x_20_InitialPhase.csv", ("Y", "Flux")
                )
                data_series_collection.append(self._make_reference_data_series(
                    [(flux, y) for y, flux in reference_flux]
                ))
                flux_data_series_per_day.append(data_series_collection)

                # Add the effective saturations of the initial steady-state analysis
                data_series_collection = []
                data_series_collection.append(self._make_kratos_data_series(
                    [(values, y) for y, values in saturation_profile]
                ))
                reference_saturation = self._read_reference(
                    "expected_saturation_at_x_4_InitialPhase.csv", ("Y", "Effective Saturation")
                )
                data_series_collection.append(self._make_reference_data_series(
                    [(saturation, y) for y, saturation in reference_saturation]
                ))
                effective_saturation_data_series_per_day.append(data_series_collection)

                # Add results of the transient analysis to the plots for each day
                for time_in_days in output_times_in_days:
                    try:
                        pressures, fluxes, saturations = (
                            GiDOutputFileReader.nodal_values_at_time(variable, time_in_days * 86400.0, transient_analysis_output, node_ids)
                            for variable in ("WATER_PRESSURE", "FLUID_FLUX_VECTOR", "EFFECTIVE_SATURATION")
                        )
                        nodal_values = {
                            node_id: (pressure, *flux, saturation)
                            for node_id, pressure, flux, saturation in zip(
                                node_ids, pressures, fluxes, saturations
                            )
                        }
                        phreatic = [
                            (x, self._phreatic_elevation(
                                self._section_profile(model_part, nodal_values, x), x
                            ))
                            for x in range(-3, 20)
                        ]
                        flux_profile = [
                            (y, values[1:4])
                            for y, values in self._section_profile(model_part, nodal_values, 20.0)
                        ]
                        saturation_profile = [
                            (y, values[4])
                            for y, values in self._section_profile(model_part, nodal_values, 4.0)
                        ]

                        data_series_collection = []
                        data_series_collection.append(self._make_kratos_data_series(phreatic))
                        reference_phreatic = self._read_reference(
                            f"expected_phreatic_line_Phase_1_day_{time_in_days}.csv", ("X", "Y")
                        )
                        data_series_collection.append(self._make_reference_data_series(reference_phreatic))
                        phreatic_line_data_series_per_day.append(data_series_collection)

                        data_series_collection = []
                        data_series_collection.append(self._make_kratos_data_series(
                            [
                                (self._flux_magnitude_per_day(values), y)
                                for y, values in flux_profile
                            ]
                        ))
                        reference_flux = self._read_reference(
                            f"expected_flux_at_x_20_Phase_1_day_{time_in_days}.csv", ("Y", "Flux")
                        )
                        data_series_collection.append(self._make_reference_data_series(
                            [(flux, y) for y, flux in reference_flux]
                        ))
                        flux_data_series_per_day.append(data_series_collection)

                        data_series_collection = []
                        data_series_collection.append(self._make_kratos_data_series(
                            [(values, y) for y, values in saturation_profile]
                        ))
                        reference_saturation = self._read_reference(
                            f"expected_saturation_at_x_4_Phase_1_day_{time_in_days}.csv", ("Y", "Effective Saturation")
                        )
                        data_series_collection.append(self._make_reference_data_series(
                            [(saturation, y) for y, saturation in reference_saturation]
                        ))
                        effective_saturation_data_series_per_day.append(data_series_collection)
                    except BaseException as e:
                        print(f"Failed to fetch output for day {time_in_days}: {e}")

                # For each result, create subplots that show how it evolves over time
                self._create_profile_sub_plots(
                    Path(file_path) / "phreatic_lines.svg",
                    phreatic_line_data_series_per_day,
                    subplot_titles,
                    xlabel="X [m]",
                    ylabel="Y [m]",
                    )

                self._create_profile_sub_plots(
                    Path(file_path) / "fluxes_for_x_20.svg",
                    flux_data_series_per_day,
                    subplot_titles,
                    xlabel="|Flux| [m/d]",
                    ylabel="Y [m]",
                    )

                self._create_profile_sub_plots(
                    Path(file_path) / "effective_saturation_for_x_4.svg",
                    effective_saturation_data_series_per_day,
                    subplot_titles,
                    xlabel="Effective saturation [-]",
                    ylabel="Y [m]",
                )

    def no_test_time_dependent_river_head_with_kx_eq_1_ky_eq_1(self):
        self.run_simulation_with_time_dependent_river_head('kx_eq_1_ky_eq_1')

    def no_test_time_dependent_river_head_with_kx_eq_10_ky_eq_10(self):
        self.run_simulation_with_time_dependent_river_head('kx_eq_10_ky_eq_10')

    def test_time_dependent_river_head_with_kx_eq_0_1_ky_eq_0_1(self):
        self.run_simulation_with_time_dependent_river_head('kx_eq_0_1_ky_eq_0_1')


if __name__ == '__main__':
    KratosUnittest.main()