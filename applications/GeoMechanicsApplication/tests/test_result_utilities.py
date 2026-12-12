from pathlib import Path
from tempfile import TemporaryDirectory

import KratosMultiphysics.KratosUnittest as KratosUnittest
from KratosMultiphysics.GeoMechanicsApplication import result_utilities


class TestResultUtilities(KratosUnittest.TestCase):
    def test_csv_keys_and_vector_order(self):
        with TemporaryDirectory() as directory:
            path = Path(directory) / "stress.csv"
            path.write_text("phase,element,ip,xx,yy\n1,5,2,10,20\n2,5,2,30,40\n")
            self.assertEqual(
                result_utilities.get_values_from_csv(path, ["phase"], ["xx"]),
                {1: {"xx": 10.0}, 2: {"xx": 30.0}},
            )
            self.assertEqual(
                result_utilities.get_values_from_csv_grouped(
                    path, ["phase"], ["element", "ip"], ["yy", "xx"]
                ),
                {1: {(5, 2): [20.0, 10.0]}, 2: {(5, 2): [40.0, 30.0]}},
            )

    def test_gid_nodal_time_series(self):
        with TemporaryDirectory() as directory:
            path = Path(directory) / "analysis.post.res"
            path.write_text(
                'GaussPoints "tri_gp" ElemType Triangle\n'
                'Number Of Gauss Points: 1\nNatural Coordinates: Internal\nEnd GaussPoints\n'
                'Result "WATER_PRESSURE" "Kratos" 0 Scalar OnNodes\n'
                'Values\n5 1.5\nEnd Values\n'
                'Result "DISPLACEMENT" "Kratos" 1 Vector OnNodes\n'
                'Values\n5 1 2 3\nEnd Values\n'
                'Result "WATER_PRESSURE" "Kratos" 1 Scalar OnNodes\n'
                'Values\n5 2.5\nEnd Values\n'
                'Result "WATER_PRESSURE" "Kratos" 1 Scalar OnGaussPoints "tri_gp"\n'
                'Values\n5 9.0\nEnd Values\n'
            )
            self.assertEqual(
                result_utilities.get_nodal_variable_from_ascii(path, "WATER_PRESSURE"),
                {0.0: {5: 1.5}, 1.0: {5: 2.5}},
            )
            self.assertEqual(
                result_utilities.get_nodal_variable_from_ascii(path, "DISPLACEMENT"),
                {1.0: {5: [1.0, 2.0, 3.0]}},
            )
            self.assertEqual(result_utilities.get_nodal_variable_from_ascii(path, "VELOCITY"), {})

    def test_mesh_node_order(self):
        with TemporaryDirectory() as directory:
            path = Path(directory) / "mesh.post.msh"
            path.write_text("Coordinates\n7 1 2 3\n3 4 5 6\nEnd Coordinates\n")
            self.assertEqual(
                result_utilities.read_coordinates_from_post_msh_file(path),
                [(1.0, 2.0, 3.0), (4.0, 5.0, 6.0)],
            )
            self.assertEqual(
                result_utilities.read_coordinates_from_post_msh_file(path, [3, 7]),
                [(4.0, 5.0, 6.0), (1.0, 2.0, 3.0)],
            )

    def test_json_node_order_and_time_index(self):
        output = {"NODE_3": {"AXIAL_FORCE": [1.0, 2.0]}, "NODE_7": {"AXIAL_FORCE": [3.0, 4.0]}}
        self.assertEqual(result_utilities.get_normal_forces_from_json_output(output, [7, 3]), [3.0, 1.0])
        self.assertEqual(
            result_utilities.get_nodal_values_from_json_output(output, "AXIAL_FORCE", [7, 3], index=1),
            [4.0, 2.0],
        )


if __name__ == "__main__":
    KratosUnittest.main()
