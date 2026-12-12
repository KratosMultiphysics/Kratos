import atexit
import json
import os
import shutil
import tempfile
from pathlib import Path

import parameterized

from KratosMultiphysics import ParallelUtilities
import KratosMultiphysics.GeoMechanicsApplication as Geo
import KratosMultiphysics.KratosUnittest as KratosUnittest
from KratosMultiphysics.GeoMechanicsApplication import run_geo_flow
from KratosMultiphysics.GeoMechanicsApplication.gid_output_file_reader import GiDOutputFileReader
import test_helper


class KratosGeoMechanicsHydraulicHeads(KratosUnittest.TestCase):
    def setUp(self):
        super().setUp()

        self.test_path = test_helper.get_file_path("test_nodal_hydraulic_head")

    def _run_flow(self, threads, *, cancel=False, expect_invalid=False):
        observed_threads = []
        log = []

        def should_cancel():
            observed_threads.append(ParallelUtilities.GetNumThreads())
            return cancel

        callbacks = Geo.KratosExecuteCallBackFunctions(
            log.append, lambda _: None, lambda _: None, should_cancel
        )
        inputs = Path(self.test_path)
        with tempfile.TemporaryDirectory() as directory:
            for name in ("test_nodal_hydraulic_head.mdpa", "MaterialParameters.json"):
                shutil.copy(inputs / name, directory)
            filename = "ProjectParameters_2.json"
            parameters = json.loads((inputs / filename).read_text())
            if threads is None:
                del parameters["problem_data"]["number_of_threads"]
            else:
                parameters["problem_data"]["number_of_threads"] = threads
            output = parameters["output_processes"]["gid_output"][0]["Parameters"]
            config = output["postprocess_parameters"]["result_file_configuration"]
            config["nodal_results"] = ["HYDRAULIC_DISCHARGE"]
            (Path(directory) / filename).write_text(json.dumps(parameters))

            caller_threads = ParallelUtilities.GetNumThreads()
            flow = Geo.CustomWorkflowFactory.CreateKratosGeoFlow()
            # As in run_geo_flow, keep the workflow's kernel alive until shutdown.
            atexit.register(run_geo_flow._clean_up_api_object, flow)
            status = flow.ExecuteFlowAnalysis(
                directory,
                filename,
                Geo.KratosExecuteCriticalHeadInfo(0.0, 0.0, 0.0),
                "",
                callbacks,
            )
            self.assertEqual(ParallelUtilities.GetNumThreads(), caller_threads)
            if expect_invalid:
                self.assertEqual(status, 1)
                self.assertIn("problem_data.number_of_threads", "".join(log))
                return

            self.assertEqual(status, 0, "".join(log))
            self.assertEqual(observed_threads, [1 if threads is None else threads])
            if not cancel:
                return GiDOutputFileReader().read_output_from(
                    Path(directory) / (output["output_name"] + ".post.res")
                )

    def test_dgeoflow_thread_count(self):
        self.addCleanup(ParallelUtilities.SetNumThreads, ParallelUtilities.GetNumThreads())
        ParallelUtilities.SetNumThreads(2)
        if ParallelUtilities.GetNumThreads() == 1:
            self.skipTest("Shared memory parallelism is disabled")

        self._run_flow(None, cancel=True)
        serial = self._run_flow(1)
        ParallelUtilities.SetNumThreads(1)
        parallel = self._run_flow(2)
        for variable, places in (("HYDRAULIC_HEAD", 8), ("HYDRAULIC_DISCHARGE", 10)):
            expected = GiDOutputFileReader.nodal_values_at_time(variable, 1.0, serial)
            actual = GiDOutputFileReader.nodal_values_at_time(variable, 1.0, parallel)
            self.assertEqual(len(expected), 251)
            self.assertVectorAlmostEqual(actual, expected, places=places)

    def test_dgeoflow_rejects_invalid_thread_counts(self):
        for threads in (0, -1, 1.5, 128, 2**32 + 1):
            with self.subTest(threads=threads):
                self._run_flow(threads, expect_invalid=True)

    @staticmethod
    def calculate_head(head_bottom, head_top, y):
        # Assuming a layer thickness of 1.0
        return head_bottom + (head_top - head_bottom) * y

    @parameterized.parameterized.expand(
        [
            (1, 1.0, 1.0),
            (2, 0.0, 1.0),
            (3, -1.0, 1.0),
            (4, 1.0, 0.0),
        ]
    )
    def test_nodal_hydraulic_heads(self, test_no, head_bottom, head_top):
        status = run_geo_flow.run_flow_analysis(
            self.test_path, f"ProjectParameters_{test_no}.json", ""
        )

        self.assertEqual(status, 0)

        reader = GiDOutputFileReader()
        output_data = reader.read_output_from(
            os.path.join(
                self.test_path, f"test_nodal_hydraulic_head_{test_no}.post.res"
            )
        )
        time = 1.0
        numerical_hydraulic_heads = reader.nodal_values_at_time(
            "HYDRAULIC_HEAD", time, output_data
        )

        post_msh_file_path = os.path.join(
            self.test_path, f"test_nodal_hydraulic_head_{test_no}.post.msh"
        )
        nodal_coordinates = test_helper.read_coordinates_from_post_msh_file(
            post_msh_file_path
        )
        # Make sure that we check all nodes
        self.assertEqual(len(nodal_coordinates), 251)

        analytical_hydraulic_heads = [
            self.calculate_head(head_bottom, head_top, coord[1])
            for coord in nodal_coordinates
        ]

        self.assertVectorAlmostEqual(
            numerical_hydraulic_heads, analytical_hydraulic_heads, places=5
        )


if __name__ == "__main__":
    KratosUnittest.main()
