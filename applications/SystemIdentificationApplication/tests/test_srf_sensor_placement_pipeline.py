import json
from pathlib import Path
import tempfile
import shutil
import h5py
import numpy as np

import KratosMultiphysics as Kratos
import KratosMultiphysics.StructuralMechanicsApplication as KratosStruct
import KratosMultiphysics.OptimizationApplication as KratosOA
import KratosMultiphysics.SystemIdentificationApplication as KratosSI
import KratosMultiphysics.KratosUnittest as UnitTest

from KratosMultiphysics.OptimizationApplication.optimization_analysis import OptimizationAnalysis
from KratosMultiphysics.OptimizationApplication.utilities.optimization_problem import OptimizationProblem
from KratosMultiphysics.OptimizationApplication.utilities.component_data_view import ComponentDataView
from KratosMultiphysics.SystemIdentificationApplication.sensor_io.sensor_data_input_controller import SensorDataInputController
from KratosMultiphysics.SystemIdentificationApplication.utilities.sensor_utils import (
    CreateSensors,
    GetRegisteredMaskNames,
    SetSensors
)
from KratosMultiphysics.SystemIdentificationApplication.spatial_random_field_generator_analysis import (
    SpatialRandomFieldGeneratorAnalysis
)
from KratosMultiphysics.SystemIdentificationApplication.sensor_group_sensitivity_analysis import (
    SensorGroupSensitivityAnalysis
)
from KratosMultiphysics.SystemIdentificationApplication.utilities.spatial_random_field_utilities import (
    ExtractEntityCentroidsAndWeights,
    ComputeElementCovarianceMatrix,
    ComputeTruncatedKLExpansion,
    SampleStandardNormalRealizations,
    EvaluateLognormalPropertySamples,
    EvaluateSAAConvergence
)


def _CreatePlateModelPart(model: Kratos.Model, name: str, nx: int = 4, ny: int = 3) -> Kratos.ModelPart:
    mp = model.CreateModelPart(name)
    mp.ProcessInfo[Kratos.DOMAIN_SIZE] = 3
    mp.AddNodalSolutionStepVariable(Kratos.DISPLACEMENT)
    mp.AddNodalSolutionStepVariable(Kratos.ROTATION)
    mp.AddNodalSolutionStepVariable(KratosStruct.ADJOINT_DISPLACEMENT)
    mp.AddNodalSolutionStepVariable(KratosStruct.ADJOINT_ROTATION)

    node_id = 1
    grid = {}
    for iy in range(ny + 1):
        for ix in range(nx + 1):
            mp.CreateNewNode(node_id, float(ix), float(iy), 0.0)
            grid[(ix, iy)] = node_id
            node_id += 1

    prop = mp.CreateNewProperties(1)
    prop[Kratos.YOUNG_MODULUS] = 2.0e11
    prop[Kratos.POISSON_RATIO] = 0.3
    prop[Kratos.THICKNESS] = 0.05
    prop[Kratos.DENSITY] = 7850.0
    prop[Kratos.CONSTITUTIVE_LAW] = KratosStruct.LinearElasticPlaneStress2DLaw()

    fixed_smp = mp.CreateSubModelPart("FixedEdge")
    load_smp = mp.CreateSubModelPart("LoadedEdge")
    all_smp = mp.CreateSubModelPart("AllEntities")

    fixed_nodes = [grid[(0, iy)] for iy in range(ny + 1)]
    fixed_smp.AddNodes(fixed_nodes)
    all_smp.AddNodes(list(range(1, node_id)))

    elem_id = 1
    for iy in range(ny):
        for ix in range(nx):
            n1 = grid[(ix, iy)]
            n2 = grid[(ix + 1, iy)]
            n3 = grid[(ix + 1, iy + 1)]
            n4 = grid[(ix, iy + 1)]
            mp.CreateNewElement("ShellThinElement3D3N", elem_id, [n1, n2, n3], prop)
            elem_id += 1
            mp.CreateNewElement("ShellThinElement3D3N", elem_id, [n1, n3, n4], prop)
            elem_id += 1
    all_smp.AddElements(list(range(1, elem_id)))

    cond_id = 1
    load_nodes = []
    for iy in range(ny):
        n_a = grid[(nx, iy)]
        n_b = grid[(nx, iy + 1)]
        mp.CreateNewCondition("LineLoadCondition3D2N", cond_id, [n_a, n_b], prop)
        load_smp.AddConditions([cond_id])
        load_nodes.extend([n_a, n_b])
        cond_id += 1
    load_smp.AddNodes(sorted(set(load_nodes)))

    return mp


class TestSpatialRandomFieldGeneratorAnalysis(UnitTest.TestCase):
    def setUp(self) -> None:
        self.temp_dir = Path(tempfile.mkdtemp(prefix="kratos_srf_test_"))

    def tearDown(self) -> None:
        shutil.rmtree(self.temp_dir, ignore_errors=True)

    def test_KLExpansionOrthonormalityAndVarianceTruncation(self):
        model = Kratos.Model()
        mp = _CreatePlateModelPart(model, "Plate", nx=5, ny=4)
        centroids, weights = ExtractEntityCentroidsAndWeights(mp.Elements)
        self.assertEqual(centroids.shape, (40, 3))
        self.assertAlmostEqual(float(np.sum(weights)), 20.0, 12)

        for kernel in ["gaussian", "matern32"]:
            c_ee = ComputeElementCovarianceMatrix(
                centroids, sigma_gamma=0.3, correlation_lengths=[1.5, 1.0, 1.0], kernel=kernel, nugget=1e-6
            )
            self.assertTrue(np.allclose(c_ee, c_ee.T, atol=1e-14))
            eigvals_c = np.linalg.eigvalsh(c_ee)
            self.assertGreater(float(np.min(eigvals_c)), 0.0)

            kl_res = ComputeTruncatedKLExpansion(
                c_ee, weights, truncation_method="variance_ratio", target_variance_ratio=0.90, max_modes=30
            )
            kl_modes = kl_res["kl_modes"]
            gram = kl_modes.T @ (weights[:, None] * kl_modes)
            self.assertTrue(np.allclose(gram, np.eye(kl_modes.shape[1]), atol=1e-10))
            self.assertGreaterEqual(kl_res["captured_variance_ratio"], 0.90)

    def test_SamplingAndStandaloneStep1HDF5Output(self):
        model = Kratos.Model()
        _CreatePlateModelPart(model, "Plate", nx=3, ny=2)
        h5_path = self.temp_dir / "material_samples.h5"
        vtu_dir = self.temp_dir / "srf_vtu"

        params = Kratos.Parameters(json.dumps({
            "problem_data": {"echo_level": 0},
            "model_parts": [],
            "algorithm_settings": {
                "model_part_name": "Plate",
                "property_variable_name": "YOUNG_MODULUS",
                "property_bounds": [5.0e10, 4.0e11],
                "random_field_settings": {
                    "kernel": "matern32",
                    "sigma_gamma": 0.25,
                    "correlation_lengths": [1.5, 1.5, 1.0],
                    "truncation_method": "number_of_modes",
                    "number_of_modes": 4,
                    "sampling_method": "sobol",
                    "number_of_samples": 4,
                    "include_nominal_baseline": True,
                    "seed": 123
                }
            },
            "processes": {
                "kratos_processes": {},
                "optimization_data_processes": {
                    "output_processes": [
                        {
                            "type": "optimization_problem_hdf5_output_process",
                            "module": "KratosMultiphysics.OptimizationApplication.processes",
                            "settings": {
                                "list_of_output_components": ["algorithm"],
                                "hdf5_output_path_prefix": "/samples/sample_<step>/",
                                "output_interval": 1,
                                "output_file_settings": {
                                    "file_name": str(h5_path),
                                    "file_access_mode": "read_write"
                                }
                            }
                        },
                        {
                            "type": "optimization_problem_vtu_output_process",
                            "module": "KratosMultiphysics.OptimizationApplication.processes",
                            "settings": {
                                "list_of_output_components": ["algorithm"],
                                "file_name": "srf_sample",
                                "output_path": str(vtu_dir),
                                "output_interval": 1
                            }
                        }
                    ]
                }
            }
        }))

        analysis = SpatialRandomFieldGeneratorAnalysis(model, params)
        analysis.Run()
        self.assertTrue(h5_path.exists())
        self.assertTrue(vtu_dir.exists())
        self.assertGreater(len(list(vtu_dir.rglob("*.vtu"))), 0)

        with h5py.File(h5_path, "r") as h5_file:
            sample_0 = h5_file["/samples/sample_0/Elements/YOUNG_MODULUS"][:]
            self.assertTrue(np.allclose(sample_0, 2.0e11, rtol=1e-13))
            for s_idx in range(5):
                s_vals = h5_file[f"/samples/sample_{s_idx}/Elements/YOUNG_MODULUS"][:]
                self.assertEqual(s_vals.size, 12)
                self.assertTrue(np.all(s_vals >= 5.0e10))
                self.assertTrue(np.all(s_vals <= 4.0e11))

        # Verify SAA convergence helper.
        saa_diag = EvaluateSAAConvergence(
            np.array([0.4, 0.5, 0.45, 0.48]),
            scenario_gradients=np.array([[1.0, -2.0], [1.1, -1.9], [0.95, -2.05], [1.05, -2.0]])
        )
        self.assertAlmostEqual(saa_diag["saa_mean"], 0.4575, 12)
        self.assertGreater(saa_diag["grad_split_half_cosine"], 0.99)


class TestThreeStepSRFSensorPlacementPipeline(UnitTest.TestCase):
    def setUp(self) -> None:
        self.temp_dir = Path(tempfile.mkdtemp(prefix="kratos_srf_pipeline_"))

    def tearDown(self) -> None:
        shutil.rmtree(self.temp_dir, ignore_errors=True)

    def test_ThreeStandaloneStepsViaRecordedHDF5(self):
        samples_h5 = self.temp_dir / "step1_material_samples.h5"
        masks_h5 = self.temp_dir / "step2_sensitivities_and_masks.h5"
        mdpa_prefix = self.temp_dir / "plate_mesh"
        primal_mat_json = self.temp_dir / "primal_materials.json"
        adjoint_mat_json = self.temp_dir / "adjoint_materials.json"
        summary_csv = self.temp_dir / "step3_optimization_summary.csv"

        # Prepare shared mesh and material files on disk so each step runs in an isolated Kratos.Model().
        prep_model = Kratos.Model()
        prep_mp = _CreatePlateModelPart(prep_model, "AdjointStructure", nx=3, ny=2)
        Kratos.ModelPartIO(str(mdpa_prefix), Kratos.ModelPartIO.WRITE | Kratos.ModelPartIO.MESH_ONLY).WriteModelPart(prep_mp)

        primal_mat_json.write_text(json.dumps({
            "properties": [{
                "model_part_name": "Structure",
                "properties_id": 1,
                "Material": {
                    "constitutive_law": {"name": "KratosMultiphysics.StructuralMechanicsApplication.LinearElasticPlaneStress2DLaw"},
                    "Variables": {
                        "YOUNG_MODULUS": 2.0e11,
                        "POISSON_RATIO": 0.3,
                        "THICKNESS": 0.05,
                        "DENSITY": 7850.0
                    },
                    "Tables": {}
                }
            }]
        }, indent=2))
        adjoint_mat_json.write_text(json.dumps({"properties": []}))

        sensors_list = [
            {
                "type": "displacement_sensor",
                "name": f"disp_x_{idx}",
                "value": 0.0,
                "location": [x_pos, y_pos, 0.0],
                "direction": [1.0, 0.0, 0.0],
                "weight": 1.0,
                "variable_data": {"SENSOR_STATUS": 0.5}
            }
            for idx, (x_pos, y_pos) in enumerate([
                (0.8, 0.4), (1.8, 0.5), (2.7, 0.4),
                (0.8, 1.6), (1.8, 1.5), (2.7, 1.6)
            ], start=1)
        ]

        # ======================================================================
        # STEP 1 (Standalone): Generate E distribution samples -> material_samples.h5
        # ======================================================================
        model_step1 = Kratos.Model()
        step1_params = Kratos.Parameters(json.dumps({
            "problem_data": {"echo_level": 0},
            "model_parts": [
                {
                    "type": "mdpa_model_part_controller",
                    "settings": {
                        "model_part_name": "AdjointStructure",
                        "domain_size": 3,
                        "input_filename": str(mdpa_prefix)
                    }
                }
            ],
            "algorithm_settings": {
                "model_part_name": "AdjointStructure",
                "property_variable_name": "YOUNG_MODULUS",
                "nominal_value": 2.0e11,
                "property_bounds": [2.0e10, 5.0e11],
                "random_field_settings": {
                    "kernel": "gaussian",
                    "sigma_gamma": 0.6,
                    "correlation_lengths": [1.0, 1.0, 1.0],
                    "truncation_method": "variance_ratio",
                    "target_variance_ratio": 0.90,
                    "sampling_method": "sobol",
                    "number_of_samples": 2,
                    "include_nominal_baseline": True,
                    "seed": 7
                }
            },
            "processes": {
                "kratos_processes": {},
                "optimization_data_processes": {
                    "output_processes": [
                        {
                            "type": "optimization_problem_hdf5_output_process",
                            "module": "KratosMultiphysics.OptimizationApplication.processes",
                            "settings": {
                                "list_of_output_components": ["algorithm"],
                                "hdf5_output_path_prefix": "/samples/sample_<step>/",
                                "output_interval": 1,
                                "output_file_settings": {
                                    "file_name": str(samples_h5),
                                    "file_access_mode": "read_write"
                                }
                            }
                        }
                    ]
                }
            }
        }))
        SpatialRandomFieldGeneratorAnalysis(model_step1, step1_params).Run()
        self.assertTrue(samples_h5.exists())

        # ======================================================================
        # STEP 2 (Standalone): Sensitivities + Filtering + Masks -> masks_h5
        # ======================================================================
        model_step2 = Kratos.Model()
        step2_params = Kratos.Parameters(json.dumps({
            "problem_data": {"parallel_type": "OpenMP", "echo_level": 0},
            "model_parts": [
                {
                    "type": "mdpa_model_part_controller",
                    "settings": {
                        "model_part_name": "AdjointStructure",
                        "domain_size": 3,
                        "input_filename": str(mdpa_prefix)
                    }
                },
                {
                    "type": "connectivity_preserving_model_part_controller",
                    "settings": {
                        "transformation_settings": [{
                            "source_model_part_name": "AdjointStructure",
                            "destination_model_part_name": "Structure",
                            "destination_element_name": "ShellThinElement3D3N",
                            "destination_condition_name": "LineLoadCondition3D2N"
                        }]
                    }
                },
                {
                    "type": "sensor_model_part_controller",
                    "module": "KratosMultiphysics.SystemIdentificationApplication.sensor_io",
                    "settings": {
                        "sensor_group_name": "sensors",
                        "domain_model_part_name": "AdjointStructure",
                        "list_of_sensors": sensors_list
                    }
                }
            ],
            "analyses": [{
                "name": "Structure_static",
                "type": "material_samples_execution_policy",
                "module": "KratosMultiphysics.SystemIdentificationApplication.execution_policies",
                "settings": {
                    "model_part_names": ["Structure"],
                    "adjoint_model_part_name": "AdjointStructure",
                    "sensor_group_name": "sensors",
                    "property_variable_name": "YOUNG_MODULUS",
                    "h5_file_name": str(samples_h5),
                    "dataset_template": "/samples/sample_<SAMPLE_INDEX>/Elements/YOUNG_MODULUS",
                    "restart_file_directory": str(self.temp_dir / "restart_data"),
                    "analysis_module": "KratosMultiphysics.StructuralMechanicsApplication",
                    "analysis_type": "StructuralMechanicsAnalysis",
                    "analysis_settings": {
                        "problem_data": {"problem_name": "primal", "parallel_type": "OpenMP", "echo_level": 0, "start_time": 0.0, "end_time": 1.0},
                        "solver_settings": {
                            "solver_type": "Static",
                            "model_part_name": "Structure",
                            "domain_size": 3,
                            "echo_level": 0,
                            "analysis_type": "linear",
                            "model_import_settings": {"input_type": "use_input_model_part"},
                            "material_import_settings": {"materials_filename": str(primal_mat_json)},
                            "time_stepping": {"time_step": 1.0},
                            "rotation_dofs": True,
                            "linear_solver_settings": {"solver_type": "skyline_lu_factorization"}
                        },
                        "processes": {
                            "constraints_process_list": [{
                                "python_module": "assign_vector_variable_process",
                                "kratos_module": "KratosMultiphysics",
                                "process_name": "AssignVectorVariableProcess",
                                "Parameters": {
                                    "model_part_name": "Structure.FixedEdge",
                                    "variable_name": "DISPLACEMENT",
                                    "value": [0.0, 0.0, 0.0],
                                    "constrained": [True, True, True],
                                    "interval": [0.0, "End"]
                                }
                            }],
                            "loads_process_list": [{
                                "python_module": "assign_vector_by_direction_to_condition_process",
                                "kratos_module": "KratosMultiphysics",
                                "process_name": "AssignModulusAndDirectionToConditionsProcess",
                                "Parameters": {
                                    "model_part_name": "Structure.LoadedEdge",
                                    "variable_name": "LINE_LOAD",
                                    "modulus": 1.0e5,
                                    "direction": [1.0, 0.2, 0.0],
                                    "interval": [0.0, "End"]
                                }
                            }]
                        },
                        "output_processes": {}
                    }
                }
            }],
            "algorithm_settings": {
                "type": "system_identification_static_analysis",
                "module": "KratosMultiphysics.SystemIdentificationApplication.sensor_sensitivity_solvers",
                "sensor_group_name": "sensors",
                "control_variable": "YOUNG_MODULUS",
                "control_model_part": "AdjointStructure",
                "control_container": "elements",
                "settings": {
                    "problem_data": {"problem_name": "adjoint", "parallel_type": "OpenMP", "start_time": 0, "end_time": 1, "echo_level": 0},
                    "solver_settings": {
                        "solver_type": "adjoint_static",
                        "analysis_type": "linear",
                        "model_part_name": "AdjointStructure",
                        "domain_size": 3,
                        "compute_reactions": False,
                        "move_mesh_flag": False,
                        "time_stepping": {"time_step": 1.0},
                        "rotation_dofs": True,
                        "echo_level": 0,
                        "response_function_settings": {"perturbation_size": 1e-8, "adapt_perturbation_size": True},
                        "sensitivity_settings": {
                            "sensitivity_model_part_name": "AllEntities",
                            "element_data_value_sensitivity_variables": ["YOUNG_MODULUS"],
                            "build_mode": "static"
                        },
                        "model_import_settings": {"input_type": "use_input_model_part"},
                        "material_import_settings": {"materials_filename": str(adjoint_mat_json)},
                        "linear_solver_settings": {"solver_type": "skyline_lu_factorization"}
                    },
                    "processes": {
                        "constraints_process_list": [{
                            "python_module": "assign_vector_variable_process",
                            "kratos_module": "KratosMultiphysics",
                            "process_name": "AssignVectorVariableProcess",
                            "Parameters": {
                                "model_part_name": "AdjointStructure.FixedEdge",
                                "variable_name": "ADJOINT_DISPLACEMENT",
                                "value": [0.0, 0.0, 0.0],
                                "constrained": [True, True, True],
                                "interval": [0.0, "End"]
                            }
                        }]
                    },
                    "output_processes": {}
                }
            },
            "processes": {
                "kratos_processes": {},
                "optimization_data_processes": {
                    "auxiliary_processes": [
                        {
                            "type": "absolute_sensitivity_computation_process",
                            "module": "KratosMultiphysics.SystemIdentificationApplication.processes",
                            "settings": {
                                "sensor_group_name": "sensors",
                                "expression_names": [{"input": "YOUNG_MODULUS_SENSITIVITY", "output": "ABS_SENSITIVITY"}]
                            }
                        },
                        {
                            "type": "sensor_sensitivity_filtering_process",
                            "module": "KratosMultiphysics.SystemIdentificationApplication.processes",
                            "settings": {
                                "sensor_group_name": "sensors",
                                "filtering_model_part_name": "AdjointStructure",
                                "filtering_variable_name": "YOUNG_MODULUS",
                                "data_location": "element",
                                "filter_settings": {
                                    "filter_type": "explicit_filter",
                                    "filter_radius_settings": {"filter_radius_type": "constant", "filter_radius": 0.9}
                                },
                                "expression_names": [{"input": "ABS_SENSITIVITY", "output": "FILTERED_SENSITIVITY"}]
                            }
                        },
                        {
                            "type": "sensor_mask_computation_process",
                            "module": "KratosMultiphysics.SystemIdentificationApplication.processes",
                            "settings": {
                                "sensor_group_name": "sensors",
                                "automatic_threshold": True,
                                "expression_names": [{"input": "FILTERED_SENSITIVITY", "output": "SENSOR_MASK"}]
                            }
                        },
                        {
                            "type": "sensor_sensitivity_aggregation_process",
                            "module": "KratosMultiphysics.SystemIdentificationApplication.processes",
                            "settings": {
                                "sensor_group_name": "sensors",
                                "tensor_adaptor_names": ["FILTERED_SENSITIVITY", "SENSOR_MASK"],
                                "output_tensor_adaptor_name": "<TEST_ANALYSIS_NAME>_<TENSOR_ADAPTOR_NAME>"
                            }
                        }
                    ],
                    "output_processes": [
                        {
                            "type": "sensor_sensitivity_hdf5_output_process",
                            "module": "KratosMultiphysics.SystemIdentificationApplication.processes",
                            "settings": {
                                "sensor_group_name": "sensors",
                                "hdf5_file_name": str(masks_h5),
                                "hdf5_dataset_prefix": "/data"
                            }
                        }
                    ]
                }
            }
        }))

        SensorGroupSensitivityAnalysis(model_step2, step2_params).Run()
        self.assertTrue(masks_h5.exists())

        # Verify nominal YOUNG_MODULUS is restored on Structure elements after Run().
        for elem in model_step2["Structure"].Elements:
            self.assertAlmostEqual(elem.Properties[Kratos.YOUNG_MODULUS], 2.0e11, delta=1.0)

        with h5py.File(masks_h5, "r") as h5_file:
            analysis_names = [
                v.decode("utf-8") if isinstance(v, (bytes, np.bytes_)) else str(v)
                for v in h5_file["metadata"]["test_analysis_names"][:]
            ]
            self.assertEqual(
                analysis_names,
                ["Structure_static_sample_0", "Structure_static_sample_1", "Structure_static_sample_2"]
            )
            self.assertEqual(int(h5_file["metadata"].attrs["number_of_analyses"]), 3)
            sens_s0 = h5_file["/data/disp_x_1/Structure_static_sample_0_FILTERED_SENSITIVITY"][:]
            sens_s1 = h5_file["/data/disp_x_1/Structure_static_sample_1_FILTERED_SENSITIVITY"][:]
            self.assertGreater(float(np.linalg.norm(sens_s0)), 0.0)
            self.assertGreater(float(np.linalg.norm(sens_s1)), 0.0)
            self.assertFalse(np.allclose(sens_s0, sens_s1, rtol=1e-3, atol=0.0))
            for analysis_name in analysis_names:
                mask_ds = h5_file[f"/data/disp_x_1/{analysis_name}_SENSOR_MASK"][:]
                self.assertEqual(mask_ds.size, 12)
                self.assertTrue(np.all(np.isin(mask_ds, [0.0, 1.0])))

        # ======================================================================
        # STEP 3 (Standalone): Optimal Sensor Placement from recorded masks_h5
        # ======================================================================
        model_step3 = Kratos.Model()
        step3_params = Kratos.Parameters(json.dumps({
            "problem_data": {"parallel_type": "OpenMP", "echo_level": 0},
            "model_parts": [
                {
                    "type": "mdpa_model_part_controller",
                    "settings": {
                        "model_part_name": "AdjointStructure",
                        "domain_size": 3,
                        "input_filename": str(mdpa_prefix)
                    }
                },
                {
                    "type": "sensor_model_part_controller",
                    "module": "KratosMultiphysics.SystemIdentificationApplication.sensor_io",
                    "settings": {
                        "sensor_group_name": "sensors",
                        "domain_model_part_name": "AdjointStructure",
                        "list_of_sensors": sensors_list
                    }
                },
                {
                    "type": "sensor_data_input_controller",
                    "module": "KratosMultiphysics.SystemIdentificationApplication.sensor_io",
                    "settings": {
                        "sensor_group_name": "sensors",
                        "domain_model_part_name": "AdjointStructure",
                        "mask_scaling_norm": "none",
                        "domain_size_normalization": False,
                        "h5_file_name": str(masks_h5),
                        "data_field_name": "/data/<SENSOR_NAME>/.*_SENSOR_MASK"
                    }
                }
            ],
            "analyses": [],
            "responses": [
                {
                    "name": "saa_localization",
                    "type": "mask_aggregation_response",
                    "module": "KratosMultiphysics.SystemIdentificationApplication.responses",
                    "settings": {
                        "sensor_group_name": "sensors",
                        "aggregation_method": "weighted_sum",
                        "response_template": {
                            "type": "sensor_localization_response",
                            "module": "KratosMultiphysics.SystemIdentificationApplication.responses",
                            "settings": {
                                "boltzmann_beta": 4.0,
                                "required_number_of_sensors": 2.0,
                                "alpha_settings": {
                                    "type": "constant",
                                    "value": 5.0
                                }
                            }
                        }
                    }
                }
            ],
            "controls": [
                {
                    "name": "sensor_control",
                    "type": "sensor_status_control",
                    "module": "KratosMultiphysics.SystemIdentificationApplication.controls",
                    "settings": {
                        "sensor_group_name": "sensors",
                        "control_variable_bounds": [-5.0, 5.0],
                        "projection_settings": {
                            "type": "sigmoidal_projection",
                            "beta_value": 2.0,
                            "penalty_factor": 1
                        }
                    }
                }
            ],
            "algorithm_settings": {
                "type": "algorithm_steepest_descent",
                "settings": {
                    "echo_level": 0,
                    "line_search": {
                        "type": "const_step",
                        "init_step": 0.5,
                        "gradient_scaling": "inf_norm"
                    },
                    "conv_settings": {
                        "max_iter": 4
                    }
                },
                "controls": ["sensor_control"],
                "objective": {
                    "response_expression": "saa_localization",
                    "type": "minimization"
                }
            },
            "processes": {
                "kratos_processes": {},
                "optimization_data_processes": {
                    "output_processes": [
                        {
                            "type": "optimization_problem_ascii_output_process",
                            "module": "KratosMultiphysics.OptimizationApplication.processes",
                            "settings": {
                                "output_file_name": str(summary_csv),
                                "write_kratos_version": False,
                                "write_time_stamp": False,
                                "write_initial_values": False,
                                "list_of_output_components": ["response_function.saa_localization"]
                            }
                        }
                    ]
                }
            }
        }))

        opt_analysis = OptimizationAnalysis(model_step3, step3_params)
        opt_analysis.Initialize()
        opt_analysis.Check()

        # Verify end-to-end analytical control gradient against finite differences across all 3 loaded masks.
        control = opt_analysis.optimization_problem.GetControl("sensor_control")
        response = opt_analysis.optimization_problem.GetResponse("saa_localization")
        base_ctrl = control.GetControlField().Clone()
        for i in range(base_ctrl.data.size):
            base_ctrl.data[i] = -0.4 + 0.2 * i
        control.Update(base_ctrl)

        val_0 = response.CalculateValue()
        phys_ta = control.GetEmptyField()
        cta = Kratos.TensorAdaptors.DoubleCombinedTensorAdaptor(
            [phys_ta], perform_collect_data_recursively=False, perform_store_data_recursively=False, copy=False
        )
        response.CalculateGradient({KratosSI.SENSOR_STATUS: cta})
        mapped_grad = control.MapGradient({KratosSI.SENSOR_STATUS: phys_ta})

        delta = 1e-7
        for i in range(base_ctrl.data.size):
            pert = base_ctrl.Clone()
            pert.data[i] += delta
            control.Update(pert)
            fd_grad = (response.CalculateValue() - val_0) / delta
            self.assertAlmostEqual(fd_grad, mapped_grad.data[i], 4)
        control.Update(base_ctrl)

        # Run optimization loop and verify objective reduction and recorded summary CSV.
        opt_analysis.GetAlgorithm().Solve()
        final_val = response.CalculateValue()
        opt_analysis.Finalize()

        self.assertLess(final_val, val_0)
        self.assertTrue(summary_csv.exists())

    def _RunControllerTest(self, h5_path: Path, settings_dict: dict) -> 'list[str]':
        model = Kratos.Model()
        domain_mp = model.CreateModelPart("Domain")
        domain_mp.CreateNewNode(1, 0.0, 0.0, 0.0)
        domain_mp.CreateNewNode(2, 1.0, 0.0, 0.0)
        domain_mp.CreateNewNode(3, 1.0, 1.0, 0.0)
        domain_mp.CreateNewNode(4, 0.0, 1.0, 0.0)
        props = domain_mp.CreateNewProperties(1)
        domain_mp.CreateNewElement("Element2D4N", 1, [1, 2, 3, 4], props)

        sensor_mp = model.CreateModelPart("sensors")
        sensor_params = [
            Kratos.Parameters(json.dumps({
                "type": "displacement_sensor",
                "name": name,
                "value": 0.0,
                "location": [0.25 * idx, 0.5, 0.0],
                "direction": [1.0, 0.0, 0.0],
                "weight": 1.0
            }))
            for idx, name in enumerate(["s_a", "s_b"], start=1)
        ]
        sensors = CreateSensors(sensor_mp, domain_mp, sensor_params)

        opt_problem = OptimizationProblem()
        SetSensors(ComponentDataView("sensors", opt_problem), sensors)
        ctrl = SensorDataInputController(model, Kratos.Parameters(json.dumps(settings_dict)), opt_problem)
        ctrl.ImportModelPart()
        return sorted(GetRegisteredMaskNames(ComponentDataView("sensors", opt_problem)))

    def test_SensorDataInputControllerRegexDiscovery(self) -> None:
        h5_path = self.temp_dir / "regex_masks.h5"
        with h5py.File(h5_path, "w") as f:
            for s_name in ["s_a", "s_b"]:
                for tag in ["g0", "g1"]:
                    ds1 = f.create_dataset(f"/data/{s_name}/{tag}_SENSOR_MASK", data=np.ones(1))
                    ds1.attrs["__container_type"] = "ElementsArray"
                    ds2 = f.create_dataset(f"/groups/{tag}/{s_name}/mask", data=np.ones(1))
                    ds2.attrs["__container_type"] = "ElementsArray"
            # Extra dataset only on s_a for mismatch testing.
            ds_extra = f.create_dataset("/mismatch/s_a/only_a", data=np.ones(1))
            ds_extra.attrs["__container_type"] = "ElementsArray"
            ds_base_a = f.create_dataset("/mismatch/s_a/shared", data=np.ones(1))
            ds_base_a.attrs["__container_type"] = "ElementsArray"
            ds_base_b = f.create_dataset("/mismatch/s_b/shared", data=np.ones(1))
            ds_base_b.attrs["__container_type"] = "ElementsArray"

        # Capture group extraction with default "<DATA_FIELD_NAME>_mask".
        masks_capture = self._RunControllerTest(h5_path, {
            "sensor_group_name": "sensors",
            "domain_model_part_name": "Domain",
            "mask_scaling_norm": "none",
            "domain_size_normalization": False,
            "h5_file_name": str(h5_path),
            "data_field_name": "/data/<SENSOR_NAME>/(.*)_SENSOR_MASK"
        })
        self.assertEqual(masks_capture, ["g0_mask", "g1_mask"])

        # Parent-group regex collision fallback (leaf name "mask" is not unique).
        masks_parent = self._RunControllerTest(h5_path, {
            "sensor_group_name": "sensors",
            "domain_model_part_name": "Domain",
            "mask_scaling_norm": "none",
            "domain_size_normalization": False,
            "h5_file_name": str(h5_path),
            "data_field_name": "/groups/g.*/<SENSOR_NAME>/mask"
        })
        self.assertEqual(masks_parent, ["groups_g0_mask_mask", "groups_g1_mask_mask"])

        # Single exact path with custom explicit sensor_mask_name.
        masks_exact = self._RunControllerTest(h5_path, {
            "sensor_group_name": "sensors",
            "sensor_mask_name": "custom_mask",
            "domain_model_part_name": "Domain",
            "mask_scaling_norm": "none",
            "domain_size_normalization": False,
            "h5_file_name": str(h5_path),
            "data_field_name": "/data/<SENSOR_NAME>/g0_SENSOR_MASK"
        })
        self.assertEqual(masks_exact, ["custom_mask"])

        # Error: zero matches.
        with self.assertRaisesRegex(RuntimeError, "No datasets matched"):
            self._RunControllerTest(h5_path, {
                "sensor_group_name": "sensors",
                "domain_model_part_name": "Domain",
                "h5_file_name": str(h5_path),
                "data_field_name": "/nonexistent/<SENSOR_NAME>/.*"
            })

        # Error: mismatched masks across sensors.
        with self.assertRaisesRegex(RuntimeError, "differ from"):
            self._RunControllerTest(h5_path, {
                "sensor_group_name": "sensors",
                "domain_model_part_name": "Domain",
                "h5_file_name": str(h5_path),
                "data_field_name": "/mismatch/<SENSOR_NAME>/.*"
            })

        # Error: multiple matches without <DATA_FIELD_NAME> placeholder.
        with self.assertRaisesRegex(RuntimeError, "<DATA_FIELD_NAME>"):
            self._RunControllerTest(h5_path, {
                "sensor_group_name": "sensors",
                "sensor_mask_name": "fixed_name",
                "domain_model_part_name": "Domain",
                "h5_file_name": str(h5_path),
                "data_field_name": "/data/<SENSOR_NAME>/.*_SENSOR_MASK"
            })

    def test_MaterialSamplesSharedModelPartSaveAndReload(self) -> None:
        from unittest.mock import patch
        from KratosMultiphysics.SystemIdentificationApplication.execution_policies.material_samples_execution_policy import (
            Factory as MaterialSamplesPolicyFactory
        )

        samples_h5 = self.temp_dir / "shared_mp_samples.h5"
        mdpa_prefix = self.temp_dir / "shared_mp_mesh"
        mat_json = self.temp_dir / "shared_mp_materials.json"
        restart_dir = self.temp_dir / "restart_cache"

        prep_model = Kratos.Model()
        prep_mp = _CreatePlateModelPart(prep_model, "Structure", nx=2, ny=1)
        n_elems = prep_mp.NumberOfElements()
        Kratos.ModelPartIO(str(mdpa_prefix), Kratos.ModelPartIO.WRITE | Kratos.ModelPartIO.MESH_ONLY).WriteModelPart(prep_mp)
        model = Kratos.Model()

        mat_json.write_text(json.dumps({
            "properties": [{
                "model_part_name": "Structure",
                "properties_id": 1,
                "Material": {
                    "constitutive_law": {"name": "KratosMultiphysics.StructuralMechanicsApplication.LinearElasticPlaneStress2DLaw"},
                    "Variables": {
                        "YOUNG_MODULUS": 2.0e11,
                        "POISSON_RATIO": 0.3,
                        "THICKNESS": 0.05,
                        "DENSITY": 7850.0
                    },
                    "Tables": {}
                }
            }]
        }, indent=2))

        e0 = np.full(n_elems, 2.0e11, dtype=np.float64)
        e1 = np.full(n_elems, 4.0e11, dtype=np.float64)
        with h5py.File(samples_h5, "w") as h5f:
            h5f.create_dataset("/samples/sample_0/Elements/YOUNG_MODULUS", data=e0)
            h5f.create_dataset("/samples/sample_1/Elements/YOUNG_MODULUS", data=e1)

        policy_params = Kratos.Parameters(json.dumps({
            "name": "Structure_static",
            "type": "material_samples_execution_policy",
            "module": "KratosMultiphysics.SystemIdentificationApplication.execution_policies",
            "settings": {
                "model_part_names": ["Structure"],
                "property_variable_name": "YOUNG_MODULUS",
                "h5_file_name": str(samples_h5),
                "dataset_template": "/samples/sample_<SAMPLE_INDEX>/Elements/YOUNG_MODULUS",
                "restart_file_directory": str(restart_dir),
                "analysis_module": "KratosMultiphysics.StructuralMechanicsApplication",
                "analysis_type": "StructuralMechanicsAnalysis",
                "analysis_output_settings": {
                    "nodal_solution_step_data_variables": ["DISPLACEMENT"],
                    "element_properties_value_variables": ["YOUNG_MODULUS"]
                },
                "analysis_settings": {
                    "problem_data": {"problem_name": "primal", "parallel_type": "OpenMP", "echo_level": 0, "start_time": 0.0, "end_time": 1.0},
                    "solver_settings": {
                        "solver_type": "Static",
                        "model_part_name": "Structure",
                        "domain_size": 3,
                        "echo_level": 0,
                        "analysis_type": "linear",
                        "model_import_settings": {"input_type": "mdpa", "input_filename": str(mdpa_prefix)},
                        "material_import_settings": {"materials_filename": str(mat_json)},
                        "time_stepping": {"time_step": 1.1},
                        "rotation_dofs": True,
                        "line_search": False,
                        "convergence_criterion": "residual_criterion",
                        "displacement_relative_tolerance": 1e-6,
                        "displacement_absolute_tolerance": 1e-9,
                        "max_iteration": 5
                    },
                    "processes": {
                        "constraints_process_list": [{
                            "python_module": "assign_vector_variable_process",
                            "kratos_module": "KratosMultiphysics",
                            "process_name": "AssignVectorVariableProcess",
                            "Parameters": {"model_part_name": "Structure.FixedEdge", "variable_name": "DISPLACEMENT", "constrained": [True, True, True], "value": [0.0, 0.0, 0.0]}
                        }, {
                            "python_module": "assign_vector_variable_process",
                            "kratos_module": "KratosMultiphysics",
                            "process_name": "AssignVectorVariableProcess",
                            "Parameters": {"model_part_name": "Structure.AllEntities", "variable_name": "ROTATION", "constrained": [True, True, True], "value": [0.0, 0.0, 0.0]}
                        }],
                        "loads_process_list": [{
                            "python_module": "assign_vector_by_direction_to_condition_process",
                            "kratos_module": "KratosMultiphysics",
                            "process_name": "AssignVectorByDirectionToConditionProcess",
                            "Parameters": {"model_part_name": "Structure.LoadedEdge", "variable_name": "LINE_LOAD", "modulus": 1.0e5, "direction": [1.0, 0.0, 0.0]}
                        }]
                    }
                }
            }
        }))

        opt_problem = OptimizationProblem()
        last_policy = MaterialSamplesPolicyFactory(model, policy_params, opt_problem)
        opt_problem.AddComponent(last_policy)
        policy_0 = opt_problem.GetExecutionPolicy("Structure_static_sample_0")
        policy_1 = opt_problem.GetExecutionPolicy("Structure_static_sample_1")

        policy_0.Initialize()
        policy_1.Initialize()
        mp = model["Structure"]

        solve_count = 0
        orig_run = policy_0._shared.analysis.RunSolutionLoop
        def _CountingRunSolutionLoop():
            nonlocal solve_count
            solve_count += 1
            return orig_run()

        with patch.object(policy_0._shared.analysis, "RunSolutionLoop", side_effect=_CountingRunSolutionLoop):
            # 1) First execution of sample_0 runs solver.
            policy_0.Execute()
            self.assertEqual(solve_count, 1)
            disp_0 = np.array([n.GetSolutionStepValue(Kratos.DISPLACEMENT_X) for n in mp.Nodes])
            self.assertGreater(float(np.linalg.norm(disp_0)), 0.0)
            self.assertAlmostEqual(mp.GetElement(1).Properties[Kratos.YOUNG_MODULUS], 2.0e11, delta=1.0)

            # 2) Repeated execution of sample_0 at same step skips solver.
            policy_0.Execute()
            self.assertEqual(solve_count, 1)

            # 3) Switching to sample_1 at same step saves sample_0 state and runs solver.
            policy_1.Execute()
            self.assertEqual(solve_count, 2)
            disp_1 = np.array([n.GetSolutionStepValue(Kratos.DISPLACEMENT_X) for n in mp.Nodes])
            self.assertTrue(np.allclose(disp_1, 0.5 * disp_0, rtol=1e-6))
            self.assertAlmostEqual(mp.GetElement(1).Properties[Kratos.YOUNG_MODULUS], 4.0e11, delta=1.0)
            self.assertTrue((restart_dir / "execution_policy_Structure_static_sample_0_model_part_Structure_step_0.rest").is_file())

            # 4) Switching back to sample_0 at same step saves sample_1 and reloads sample_0 without solving.
            policy_0.Execute()
            self.assertEqual(solve_count, 2)
            disp_0_reloaded = np.array([n.GetSolutionStepValue(Kratos.DISPLACEMENT_X) for n in mp.Nodes])
            self.assertTrue(np.allclose(disp_0_reloaded, disp_0, rtol=1e-12))
            self.assertAlmostEqual(mp.GetElement(1).Properties[Kratos.YOUNG_MODULUS], 2.0e11, delta=1.0)
            self.assertTrue((restart_dir / "execution_policy_Structure_static_sample_1_model_part_Structure_step_0.rest").is_file())

            # 5) Advancing optimization step invalidates old step state and re-solves.
            opt_problem.AdvanceStep()
            policy_0.Execute()
            self.assertEqual(solve_count, 3)

        policy_0.Finalize()
        policy_1.Finalize()


if __name__ == "__main__":
    UnitTest.main()
