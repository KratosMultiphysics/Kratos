import math
import typing
import numpy
import KratosMultiphysics as Kratos
import KratosMultiphysics.StructuralMechanicsApplication
import KratosMultiphysics.OptimizationApplication as KratosOA
from KratosMultiphysics.kratos_utilities import DeleteDirectoryIfExisting, DeleteFileIfExisting
from KratosMultiphysics.testing.utilities import ReadModelPart
from KratosMultiphysics.compare_two_files_check_process import CompareTwoFilesCheckProcess
from KratosMultiphysics.OptimizationApplication.filtering.filter import Factory as FilterFactory
from KratosMultiphysics.OptimizationApplication.utilities.optimization_problem import OptimizationProblem
from KratosMultiphysics.OptimizationApplication.utilities.component_data_view import ComponentDataView

# Import KratosUnittest
import KratosMultiphysics.KratosUnittest as kratos_unittest

class TestExplicitFilterConsistency(kratos_unittest.TestCase):
    FilterUtilsType = typing.Union[KratosOA.NodeExplicitFilterUtils, KratosOA.ConditionExplicitFilterUtils, KratosOA.ElementExplicitFilterUtils]
    DampingType = typing.Union[KratosOA.NodeExplicitDamping, KratosOA.ConditionExplicitDamping, KratosOA.ElementExplicitDamping]
    EntityContainerType = typing.Union[Kratos.NodesArray, Kratos.ConditionsArray, Kratos.ElementsArray]

    @classmethod
    def setUpClass(cls) -> None:
        cls.model = Kratos.Model()
        cls.model_part = cls.model.CreateModelPart("test")
        cls.model_part.ProcessInfo[Kratos.DOMAIN_SIZE] = 3
        with kratos_unittest.WorkFolderScope(".", __file__):
            ReadModelPart("solid", cls.model_part)

    def test_NodalExplicitFilterConditionConsistency(self):
        model_part = self.model_part.GetSubModelPart("design")
        vm_filter = KratosOA.NodeExplicitFilterUtils(model_part, "linear", 1000, 0)
        self.__RunConsistencyTest(vm_filter, model_part.Nodes, model_part)

    def test_NodalExplicitMatrixBasedFilterConditionConsistency(self):
        model_part = self.model_part.GetSubModelPart("design")
        vm_filter = KratosOA.NodeExplicitFilterUtils(model_part, "linear", 1000, 0, store_filter_matrix=True)
        self.__RunConsistencyTest(vm_filter, model_part.Nodes, model_part)

    def test_NodalExplicitFilterElementConsistency(self):
        model_part = self.model_part.GetSubModelPart("structure")
        vm_filter = KratosOA.NodeExplicitFilterUtils(model_part, "linear", 1000, 0)
        self.__RunConsistencyTest(vm_filter, model_part.Nodes, model_part)

    def test_NodalExplicitMatrixBasedFilterElementConsistency(self):
        model_part = self.model_part.GetSubModelPart("structure")
        vm_filter = KratosOA.NodeExplicitFilterUtils(model_part, "linear", 1000, 0, store_filter_matrix=True)
        self.__RunConsistencyTest(vm_filter, model_part.Nodes, model_part)

    def test_ConditionExplicitFilterConsistency(self):
        vm_filter = KratosOA.ConditionExplicitFilterUtils(self.model_part, "linear", 1000, 0)
        self.__RunConsistencyTest(vm_filter, self.model_part.Conditions, self.model_part)

    def test_ConditionExplicitMatrixBasedFilterConsistency(self):
        vm_filter = KratosOA.ConditionExplicitFilterUtils(self.model_part, "linear", 1000, 0, store_filter_matrix=True)
        self.__RunConsistencyTest(vm_filter, self.model_part.Conditions, self.model_part)

    def test_ElementExplicitFilterConsistency(self):
        vm_filter = KratosOA.ElementExplicitFilterUtils(self.model_part, "linear", 1000, 0)
        self.__RunConsistencyTest(vm_filter, self.model_part.Elements, self.model_part)

    def test_ElementExplicitMatrixBasedFilterConsistency(self):
        vm_filter = KratosOA.ElementExplicitFilterUtils(self.model_part, "linear", 1000, 0, store_filter_matrix=True)
        self.__RunConsistencyTest(vm_filter, self.model_part.Elements, self.model_part)

    def test_NearestEntityDamping(self):
        damping = KratosOA.NearestNodeExplicitDamping(self.model, Kratos.Parameters("""{"damping_function_type": "cosine", "damped_model_part_settings": { "test.fixed": [true] }}"""), 1)
        self.__RunMatrixTest(damping)

    def test_IntegratedNearestEntityDamping(self):
        damping = KratosOA.IntegratedNearestNodeExplicitDamping(self.model, Kratos.Parameters("""{"damping_function_type": "cosine", "damped_model_part_settings": { "test.fixed": [true] }}"""), 1)
        self.__RunMatrixTest(damping)

    def __RunConsistencyTest(self, vm_filter: FilterUtilsType, entities: EntityContainerType, model_part: Kratos.ModelPart):
        radius_exp = Kratos.TensorAdaptors.DoubleTensorAdaptor(entities, Kratos.DoubleNDData([len(entities)]), copy=False)
        if isinstance(entities, Kratos.NodesArray):
            damping_type = KratosOA.NearestNodeExplicitDamping
        elif isinstance(entities, Kratos.ConditionsArray):
            damping_type = KratosOA.NearestConditionExplicitDamping
        elif isinstance(entities, Kratos.ElementsArray):
            damping_type = KratosOA.NearestElementExplicitDamping

        radius_exp.data[:] = 2.0
        vm_filter.SetRadius(radius_exp)
        damping = damping_type(self.model, Kratos.Parameters("""{"damping_function_type": "cosine"}"""), 3)
        damping.SetRadius(radius_exp)
        vm_filter.SetDamping(damping)

        damping.Update()
        vm_filter.Update()

        unfiltered_field = Kratos.TensorAdaptors.DoubleTensorAdaptor(entities, Kratos.DoubleNDData([len(entities), 3], 2.0), copy=False)
        filtered_data = vm_filter.ForwardFilterField(unfiltered_field)
        self.assertAlmostEqual(numpy.linalg.norm(filtered_data.data), math.sqrt(12 * len(entities)), 12)

        # check with damping
        damping = damping_type(self.model, Kratos.Parameters("""{"damping_function_type": "cosine", "damped_model_part_settings": { "test.fixed": [true, true, false] }}"""), 3)
        damping.SetRadius(radius_exp)
        vm_filter.SetDamping(damping)
        damping.Update()

        physical_sensitivity_numpy_array = []
        for entity in entities:
            physical_sensitivity_numpy_array.append([entity.Id, entity.Id + 1, entity.Id + 2])
        physical_sensitivity_numpy_array = numpy.array(physical_sensitivity_numpy_array, dtype=numpy.float64)

        physical_sensitivity_field = Kratos.TensorAdaptors.DoubleTensorAdaptor(entities, Kratos.DoubleNDData(physical_sensitivity_numpy_array), copy=False)
        control_update = Kratos.TensorAdaptors.DoubleTensorAdaptor(physical_sensitivity_field)
        control_update.data = physical_sensitivity_field.data * -1.0
        vm_filter.Update()

        control_sensitivity_field = vm_filter.BackwardFilterField(physical_sensitivity_field)
        physical_update = vm_filter.ForwardFilterField(control_update)

        self.assertAlmostEqual(
            numpy.dot(physical_sensitivity_field.data.ravel(), physical_update.data.ravel()),
            numpy.dot(control_sensitivity_field.data.ravel(), control_update.data.ravel()), 9)

        integration_weights = Kratos.TensorAdaptors.DoubleTensorAdaptor(entities, Kratos.DoubleNDData([len(entities), 3], 2.0), copy=False)
        vm_filter.GetIntegrationWeights(integration_weights)
        integrated_physical_sensitivity_field = Kratos.TensorAdaptors.DoubleTensorAdaptor(physical_sensitivity_field)
        integrated_physical_sensitivity_field.data = physical_sensitivity_field.data * integration_weights.data

        temp = vm_filter.BackwardFilterIntegratedField(integrated_physical_sensitivity_field)
        self.assertAlmostEqual(numpy.linalg.norm(temp.data - control_sensitivity_field.data), 0.0, 9)

    def __RunMatrixTest(self, damping: DampingType) -> None:
        model_part = self.model_part
        vm_filter = KratosOA.NodeExplicitFilterUtils(model_part, "linear", 1000, 0)

        radius_exp = Kratos.TensorAdaptors.DoubleTensorAdaptor(model_part.Nodes, Kratos.DoubleNDData([len(model_part.Nodes)], 0.7), copy=False)
        vm_filter.SetRadius(radius_exp)

        damping.SetRadius(radius_exp)
        vm_filter.SetDamping(damping)
        damping.Update()
        vm_filter.Update()

        physical_sensitivity_numpy_array = []
        for entity in model_part.Nodes:
            physical_sensitivity_numpy_array.append(entity.Id)
        physical_sensitivity_numpy_array = numpy.array(physical_sensitivity_numpy_array, dtype=numpy.float64)

        physical_sensitivity_field = Kratos.TensorAdaptors.DoubleTensorAdaptor(model_part.Nodes, Kratos.DoubleNDData(physical_sensitivity_numpy_array), copy=False)
        control_update = Kratos.TensorAdaptors.DoubleTensorAdaptor(physical_sensitivity_field)
        control_update.data = physical_sensitivity_field.data * -1.0

        # compute nodal area
        Kratos.CalculateNonHistoricalNodalAreaProcess(model_part).Execute()
        nodal_area_ta = Kratos.TensorAdaptors.VariableTensorAdaptor(model_part.Nodes, Kratos.NODAL_AREA)
        nodal_area_ta.CollectData()

        integrated_physical_sensitivity_field = Kratos.TensorAdaptors.DoubleTensorAdaptor(physical_sensitivity_field)
        integrated_physical_sensitivity_field.data[:] = physical_sensitivity_field.data[:] * nodal_area_ta.data

        A = Kratos.Matrix()
        damping.CalculateMatrix(A, 0)
        D = numpy.array(A)
        vm_filter.CalculateMatrix(A)
        A = numpy.array(A)

        p =  control_update.data
        df_dx = physical_sensitivity_field.data

        # test forward filtering
        x = D @ A @ p
        x_vm = vm_filter.ForwardFilterField(control_update).data
        self.assertVectorAlmostEqual(x, x_vm)

        # now test the backward filtering
        df_dp = A.T @ D @ df_dx
        df_dp_vm = vm_filter.BackwardFilterField(physical_sensitivity_field).data
        self.assertVectorAlmostEqual(df_dp, df_dp_vm)

        self.assertAlmostEqual(df_dx.dot(x), df_dp.dot(p))

        # now test the integrated backward filtering
        int_df_dx = integrated_physical_sensitivity_field.data
        df_dp_1 = A.T @ D @ (int_df_dx / nodal_area_ta.data)
        df_dp_1_vm = vm_filter.BackwardFilterIntegratedField(integrated_physical_sensitivity_field).data
        self.assertVectorAlmostEqual(df_dp_1, df_dp_vm)
        self.assertVectorAlmostEqual(df_dp_1, df_dp_1_vm)

class TestExplicitFilterPointCloud(kratos_unittest.TestCase):
    """Unit entity weights (C++ ExactGradient, python "exact_gradient": true) on condition and element containers.

    Closed form (linear kernel f(r) = max(0, 1 - r / R), gather over entity centers c):
        A_ij = f(|c_i - c_j|) w_j / sum_k f(|c_i - c_k|) w_k, with w = 1 (unit entity weights) or w = entity domain size,
        forward x = D A p, backward g = A^T D y, D = diagonal damping coefficients.
    """
    radius = 1.5

    @classmethod
    def setUpClass(cls) -> None:
        cls.model = Kratos.Model()

        # zero-measure point conditions at irregular positions
        cls.point_model_part = cls.model.CreateModelPart("points")
        positions = [[0.0, 0.0, 0.0], [0.7, 0.1, 0.0], [1.3, 0.4, 0.2], [0.2, 1.1, 0.0], [2.5, 0.3, 0.1], [1.0, 1.0, 1.0]]
        properties = cls.point_model_part.CreateNewProperties(1)
        for i, position in enumerate(positions):
            cls.point_model_part.CreateNewNode(i + 1, *position)
            cls.point_model_part.CreateNewCondition("PointCondition3D1N", i + 1, [i + 1], properties)
        cls.point_model_part.CreateSubModelPart("fixed").AddConditions([1])

        # triangle strip with different areas, as conditions and as elements
        cls.surface_model_part = cls.model.CreateModelPart("surface")
        properties = cls.surface_model_part.CreateNewProperties(1)
        for i, x in enumerate([0.0, 0.3, 1.0, 1.2, 2.0]):
            cls.surface_model_part.CreateNewNode(2 * i + 1, x, 0.0, 0.0)
            cls.surface_model_part.CreateNewNode(2 * i + 2, x, 1.0, 0.0)
        for i in range(4):
            for j, connectivity in enumerate([[2 * i + 1, 2 * i + 3, 2 * i + 4], [2 * i + 1, 2 * i + 4, 2 * i + 2]]):
                cls.surface_model_part.CreateNewCondition("SurfaceCondition3D3N", 2 * i + j + 1, connectivity, properties)
                cls.surface_model_part.CreateNewElement("Element2D3N", 2 * i + j + 1, connectivity, properties)

    @staticmethod
    def _Centers(entities: typing.Union[Kratos.ConditionsArray, Kratos.ElementsArray]) -> numpy.ndarray:
        return numpy.array([numpy.mean([[node.X, node.Y, node.Z] for node in entity.GetGeometry()], axis=0) for entity in entities])

    @staticmethod
    def _DomainSizes(entities: typing.Union[Kratos.ConditionsArray, Kratos.ElementsArray]) -> numpy.ndarray:
        domain_sizes = Kratos.TensorAdaptors.GeometryMetricsTensorAdaptor(entities, Kratos.TensorAdaptors.GeometryMetricsTensorAdaptor.DomainSize)
        domain_sizes.CollectData()
        return domain_sizes.data.copy()

    def _ReferenceMatrix(self, entities, entity_weights: numpy.ndarray) -> numpy.ndarray:
        centers = self._Centers(entities)
        distances = numpy.linalg.norm(centers[:, None, :] - centers[None, :, :], axis=2)
        weights = numpy.maximum(0.0, 1.0 - distances / self.radius) * entity_weights[None, :]
        return weights / numpy.sum(weights, axis=1)[:, None]

    def _CreateFilter(self, model_part: Kratos.ModelPart, entities, utils_type, damping_type, stride: int, exact_gradient: bool, store_filter_matrix: bool, damped_model_part_name = ""):
        vm_filter = utils_type(model_part, "linear", 10, 0, exact_gradient, store_filter_matrix)
        radius = Kratos.TensorAdaptors.DoubleTensorAdaptor(entities, Kratos.DoubleNDData([len(entities)], self.radius), copy=False)
        vm_filter.SetRadius(radius)
        damped_model_parts = f'"{damped_model_part_name}": [{", ".join(["true"] * stride)}]' if damped_model_part_name else ""
        damping_settings = Kratos.Parameters(f"""{{"damping_function_type": "cosine", "damped_model_part_settings": {{{damped_model_parts}}}}}""")
        damping = damping_type(self.model, damping_settings, stride)
        damping.SetRadius(radius)
        vm_filter.SetDamping(damping)
        damping.Update()
        vm_filter.Update()
        return vm_filter, damping

    def _Field(self, entities, shape: 'list[int]', offset: float) -> Kratos.TensorAdaptors.DoubleTensorAdaptor:
        data = numpy.sin(numpy.arange(len(entities) * int(numpy.prod(shape))) * 1.3 + offset).reshape([len(entities)] + shape)
        return Kratos.TensorAdaptors.DoubleTensorAdaptor(entities, Kratos.DoubleNDData(data), copy=False)

    def _CheckClosedForm(self, model_part, entities, utils_type, damping_type, A: numpy.ndarray, exact_gradient: bool, damped_model_part_name = "") -> None:
        for shape in [[], [3]]:
            stride = 3 if shape else 1
            p = self._Field(entities, shape, 0.0)
            y = self._Field(entities, shape, 2.0)
            results = []
            for store_filter_matrix in [False, True]:
                vm_filter, damping = self._CreateFilter(model_part, entities, utils_type, damping_type, stride, exact_gradient, store_filter_matrix, damped_model_part_name)
                forward = vm_filter.ForwardFilterField(p).data.reshape(len(entities), stride)
                backward = vm_filter.BackwardFilterField(y).data.reshape(len(entities), stride)
                for i_comp in range(stride):
                    D = Kratos.Matrix()
                    damping.CalculateMatrix(D, i_comp)
                    D = numpy.array(D)
                    self.assertVectorAlmostEqual(forward[:, i_comp], D @ A @ p.data.reshape(len(entities), stride)[:, i_comp], 12)
                    self.assertVectorAlmostEqual(backward[:, i_comp], A.T @ D @ y.data.reshape(len(entities), stride)[:, i_comp], 12)

                # transpose: <D A p, y> == <p, A^T D y>
                self.assertAlmostEqual(numpy.dot(forward.ravel(), y.data.ravel()), numpy.dot(p.data.ravel(), backward.ravel()), 12)

                integration_weights = Kratos.TensorAdaptors.DoubleTensorAdaptor(p)
                vm_filter.GetIntegrationWeights(integration_weights)
                if exact_gradient:
                    self.assertVectorAlmostEqual(integration_weights.data.ravel(), numpy.ones(p.data.size), 14)
                integrated_y = Kratos.TensorAdaptors.DoubleTensorAdaptor(y)
                integrated_y.data = y.data * integration_weights.data
                integrated_backward = vm_filter.BackwardFilterIntegratedField(integrated_y).data.reshape(len(entities), stride)
                self.assertVectorAlmostEqual(integrated_backward.ravel(), backward.ravel(), 12)

                if not store_filter_matrix:
                    # the KD tree is released when the filter matrix is stored
                    matrix = Kratos.Matrix()
                    vm_filter.CalculateMatrix(matrix)
                    self.assertVectorAlmostEqual(numpy.array(matrix).ravel(), A.ravel(), 12)

                results.append(numpy.concatenate([forward.ravel(), backward.ravel(), integrated_backward.ravel()]))
            self.assertVectorAlmostEqual(results[0], results[1], 14)

    def test_PointConditions(self):
        entities = self.point_model_part.Conditions
        A = self._ReferenceMatrix(entities, numpy.ones(len(entities)))
        self.assertGreater(numpy.count_nonzero(A - numpy.diag(numpy.diag(A))), 0)
        self._CheckClosedForm(self.point_model_part, entities, KratosOA.ConditionExplicitFilterUtils, KratosOA.NearestConditionExplicitDamping, A, True)

    def test_PointConditionsDamped(self):
        entities = self.point_model_part.Conditions
        A = self._ReferenceMatrix(entities, numpy.ones(len(entities)))
        # nearest_entity only: integrated_nearest_entity builds its KD tree only for empty damped parts, so it is inactive here
        self._CheckClosedForm(self.point_model_part, entities, KratosOA.ConditionExplicitFilterUtils, KratosOA.NearestConditionExplicitDamping, A, True, "points.fixed")

    def test_SurfaceConditionsCloudVsAreaWeighted(self):
        entities = self.surface_model_part.Conditions
        areas = self._DomainSizes(entities)
        self.assertGreater(numpy.ptp(areas), 0.1)
        A_cloud = self._ReferenceMatrix(entities, numpy.ones(len(entities)))
        A_area = self._ReferenceMatrix(entities, areas)
        self.assertGreater(numpy.max(numpy.abs(A_cloud - A_area)), 1e-2)
        self._CheckClosedForm(self.surface_model_part, entities, KratosOA.ConditionExplicitFilterUtils, KratosOA.NearestConditionExplicitDamping, A_cloud, True)
        # default (area-weighted) behaviour is unchanged
        self._CheckClosedForm(self.surface_model_part, entities, KratosOA.ConditionExplicitFilterUtils, KratosOA.NearestConditionExplicitDamping, A_area, False)

    def test_ElementsCloudVsAreaWeighted(self):
        entities = self.surface_model_part.Elements
        areas = self._DomainSizes(entities)
        self._CheckClosedForm(self.surface_model_part, entities, KratosOA.ElementExplicitFilterUtils, KratosOA.NearestElementExplicitDamping, self._ReferenceMatrix(entities, numpy.ones(len(entities))), True)
        self._CheckClosedForm(self.surface_model_part, entities, KratosOA.ElementExplicitFilterUtils, KratosOA.NearestElementExplicitDamping, self._ReferenceMatrix(entities, areas), False)

    def test_FilterFactoryPointConditions(self):
        # "exact_gradient" reaches the condition filter utils through the python ExplicitFilter
        settings = Kratos.Parameters("""{
            "filter_type"         : "explicit_filter",
            "exact_gradient"      : true,
            "filter_function_type": "linear",
            "filter_radius_settings": {
                "filter_radius_type": "constant",
                "filter_radius"     : 1.5
            }
        }""")
        entities = self.point_model_part.Conditions
        A = self._ReferenceMatrix(entities, numpy.ones(len(entities)))
        p = self._Field(entities, [3], 0.0)
        for exact_gradient in [True, False]:
            settings["exact_gradient"].SetBool(exact_gradient)
            vm_filter = FilterFactory(self.model, "points", Kratos.KratosGlobals.GetVariable("POINT_LOAD"), Kratos.Globals.DataLocation.Condition, settings.Clone())
            vm_filter.SetComponentDataView(ComponentDataView("test", OptimizationProblem(0)))
            vm_filter.Initialize()
            forward = vm_filter.ForwardFilterField(p).data
            if exact_gradient:
                self.assertVectorAlmostEqual(forward.ravel(), (A @ p.data).ravel(), 12)
            else:
                # zero point measures: 0 / 0 weights
                self.assertFalse(numpy.isfinite(forward).any())

    def test_FilterFactoryElements(self):
        # "exact_gradient" reaches the element filter utils through the python ExplicitFilter
        settings = Kratos.Parameters("""{
            "filter_type"         : "explicit_filter",
            "exact_gradient"      : true,
            "filter_function_type": "linear",
            "filter_radius_settings": {
                "filter_radius_type": "constant",
                "filter_radius"     : 1.5
            }
        }""")
        entities = self.surface_model_part.Elements
        p = self._Field(entities, [], 0.0)
        areas = self._DomainSizes(entities)
        for exact_gradient in [True, False]:
            settings["exact_gradient"].SetBool(exact_gradient)
            vm_filter = FilterFactory(self.model, "surface", Kratos.DENSITY, Kratos.Globals.DataLocation.Element, settings.Clone())
            vm_filter.SetComponentDataView(ComponentDataView("test", OptimizationProblem(0)))
            vm_filter.Initialize()
            A = self._ReferenceMatrix(entities, numpy.ones(len(entities)) if exact_gradient else areas)
            self.assertVectorAlmostEqual(vm_filter.ForwardFilterField(p).data.ravel(), (A @ p.data).ravel(), 12)

    def test_FilterFactoryExactGradient(self):
        # "exact_gradient": true: unit-weighted A, BackwardFilterIntegratedField(y) = A^T y (exact dJ/dphi);
        # false (default): area-weighted A, A^T (y / areas)
        settings = Kratos.Parameters("""{
            "filter_type"         : "explicit_filter",
            "filter_function_type": "linear",
            "filter_radius_settings": {
                "filter_radius_type": "constant",
                "filter_radius"     : 1.5
            }
        }""")
        entities = self.surface_model_part.Elements
        areas = self._DomainSizes(entities)
        p = self._Field(entities, [], 0.0)
        y = self._Field(entities, [], 2.0)
        results = {}
        for exact_gradient in [False, True]:
            current_settings = settings.Clone()
            if exact_gradient:
                current_settings.AddBool("exact_gradient", True)
            vm_filter = FilterFactory(self.model, "surface", Kratos.DENSITY, Kratos.Globals.DataLocation.Element, current_settings)
            vm_filter.SetComponentDataView(ComponentDataView("test", OptimizationProblem(0)))
            vm_filter.Initialize()
            A = self._ReferenceMatrix(entities, numpy.ones(len(entities)) if exact_gradient else areas)
            self.assertVectorAlmostEqual(vm_filter.ForwardFilterField(p).data.ravel(), A @ p.data.ravel(), 12)
            integrated = vm_filter.BackwardFilterIntegratedField(y).data.ravel()
            if exact_gradient:
                self.assertVectorAlmostEqual(integrated, A.T @ y.data.ravel(), 12)
                # exact gradient: <A p, y> == <p, dJ/dp> for J = <phi, y>
                self.assertAlmostEqual(numpy.dot(vm_filter.ForwardFilterField(p).data.ravel(), y.data.ravel()), numpy.dot(p.data.ravel(), integrated), 12)
            else:
                self.assertVectorAlmostEqual(integrated, A.T @ (y.data.ravel() / areas), 12)
            results[exact_gradient] = integrated
        self.assertGreater(numpy.max(numpy.abs(results[True] - results[False])), 1e-2)

    def test_FilterFactoryNodeCloudMeshRemoved(self):
        # the removed "node_cloud_mesh" setting raises for both values, with a hint to "exact_gradient"
        for node_cloud_mesh, hint in [(True, '"exact_gradient": true'), (False, "Remove it")]:
            with self.subTest(node_cloud_mesh=node_cloud_mesh):
                settings = Kratos.Parameters(f"""{{
                    "filter_type"    : "explicit_filter",
                    "node_cloud_mesh": {str(node_cloud_mesh).lower()}
                }}""")
                with self.assertRaisesRegex(RuntimeError, "\"node_cloud_mesh\" was removed and replaced by \"exact_gradient\"") as context:
                    FilterFactory(self.model, "surface", Kratos.DENSITY, Kratos.Globals.DataLocation.Element, settings)
                self.assertIn(hint, str(context.exception))
                self.assertIn('"filter_type": "explicit_filter"', str(context.exception))

class TestExplicitFilterReference(kratos_unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        cls.model = Kratos.Model()
        cls.model_part = cls.model.CreateModelPart("test")
        cls.model_part.ProcessInfo[Kratos.DOMAIN_SIZE] = 3
        cls.model_part.AddNodalSolutionStepVariable(Kratos.NORMAL)
        with kratos_unittest.WorkFolderScope(".", __file__):
            ReadModelPart("../mdpas/shell", cls.model_part)

        cls.optimization_problem = OptimizationProblem(0)

        cls.initial_nodal_pos = Kratos.TensorAdaptors.NodePositionTensorAdaptor(cls.model_part.Nodes, Kratos.Configuration.Initial)
        cls.initial_nodal_pos.CollectData()

        cls.filter_data = ComponentDataView("test", cls.optimization_problem)
        cls.filter_data.SetDataBuffer(1)


    def setUp(self) -> None:
        self.vtu_output = Kratos.VtuOutput(self.model_part, output_format=Kratos.VtuOutput.ASCII, precision=6)
        Kratos.TensorAdaptors.NodePositionTensorAdaptor(self.initial_nodal_pos, Kratos.Configuration.Initial, copy=False).StoreData()
        Kratos.TensorAdaptors.NodePositionTensorAdaptor(self.initial_nodal_pos, Kratos.Configuration.Current, copy=False).StoreData()

    def test_FilterCosine(self):
        self.__RunTestCase("cosine", "cosine", "explicit_filter_reference_cosine.vtu")

    def test_FilterConstant(self):
        self.__RunTestCase("constant", "cosine", "explicit_filter_reference_constant.vtu")

    def test_FilterLinear(self):
        self.__RunTestCase("linear", "cosine", "explicit_filter_reference_linear.vtu")

    def test_FilterGaussian(self):
        self.__RunTestCase("gaussian", "cosine", "explicit_filter_reference_gaussian.vtu")

    def test_FilterQuartic(self):
        self.__RunTestCase("quartic", "cosine", "explicit_filter_reference_quartic.vtu")

    def test_FilterSigmoidal(self):
        self.__RunTestCase("sigmoidal", "cosine", "explicit_filter_reference_sigmoidal.vtu")

    def test_FilterSigmoidalExactGradient(self):
        self.__RunTestCase("sigmoidal", "cosine", "explicit_filter_reference_sigmoidal_cloud_mesh.vtu", True)

    def test_FilterSigmoidalMatrixBased(self):
        self.__RunTestCase("sigmoidal", "cosine", "explicit_filter_reference_sigmoidal.vtu", store_filter_matrix=True)

    def __RunTestCase(self, filter_function_type: str, damping_function_type: str, ref_file: str, exact_gradient=False, store_filter_matrix = False) -> None:
        settings = Kratos.Parameters("""{
            "filter_type"               : "explicit_filter",
            "filter_function_type"      : "linear",
            "max_items_in_bucket"       : 10,
            "exact_gradient"            : false,
            "store_filter_matrix"       : false,
            "echo_level"                : 0,
            "filter_radius_settings":{
                "filter_radius_type": "constant",
                "filter_radius"     : 0.5
            },
            "filtering_boundary_conditions": {
                "damping_type"              : "nearest_entity",
                "damping_function_type"     : "cosine",
                "damped_model_part_settings": {
                    "test.DISPLACEMENT_left_edge"  : [ true, false, false],
                    "test.DISPLACEMENT_top_edge"   : [false,  true, false],
                    "test.DISPLACEMENT_right_edge" : [false, false,  true],
                    "test.DISPLACEMENT_bottom_edge": [false,  true,  true]
                }
            }
        }""")
        settings["filter_function_type"].SetString(filter_function_type)
        settings["filtering_boundary_conditions"]["damping_function_type"].SetString(damping_function_type)
        settings["exact_gradient"].SetBool(exact_gradient)
        settings["store_filter_matrix"].SetBool(store_filter_matrix)
        vm_filter = FilterFactory(self.model, "test", KratosOA.SHAPE, Kratos.Globals.DataLocation.NodeHistorical, settings)
        vm_filter.SetComponentDataView(ComponentDataView("test", self.optimization_problem))
        vm_filter.Initialize()

        step_size = 5e-2
        for i in range(10):
            Kratos.NormalCalculationUtils().CalculateNormalsInElements(self.model_part, Kratos.NORMAL)
            element_ta = Kratos.TensorAdaptors.VariableTensorAdaptor(self.model_part.Elements, Kratos.NORMAL)
            element_ta.CollectData()

            domain_size_ta = Kratos.TensorAdaptors.GeometryMetricsTensorAdaptor(self.model_part.Elements, Kratos.TensorAdaptors.GeometryMetricsTensorAdaptor.DomainSize)
            domain_size_ta.CollectData()

            physical_element_gradient = Kratos.TensorAdaptors.DoubleTensorAdaptor(element_ta)
            physical_element_gradient.data = element_ta.data * domain_size_ta.data[:, None] # row wise scaling
            physical_space_gradient = KratosOA.OptimizationUtils.MapContainerDataToNodalData(physical_element_gradient, self.model_part.Nodes)

            control_space_gradient = vm_filter.BackwardFilterField(physical_space_gradient)
            control_update = Kratos.TensorAdaptors.DoubleTensorAdaptor(control_space_gradient)
            control_update.data = control_space_gradient.data * (step_size / numpy.max(numpy.abs(control_space_gradient.data)))
            physical_update = vm_filter.ForwardFilterField(control_update)

            # Purposefully left out for debugging if required.
            # self.vtu_output.AddTensorAdaptor("physical_space_gradient", physical_space_gradient)
            # self.vtu_output.AddTensorAdaptor("control_space_gradient", control_space_gradient)
            # self.vtu_output.AddTensorAdaptor("control_update", control_update)
            # self.vtu_output.AddTensorAdaptor("physical_update", physical_update)
            # self.vtu_output.AddTensorAdaptor("damping_coeffs", vm_filter.GetComponentDataView().GetUnBufferedData()["damping_coefficients"])
            # self.vtu_output.PrintOutput(f"output_{i+1}")

            # update the mesh
            nodal_coords_initial = Kratos.TensorAdaptors.NodePositionTensorAdaptor(self.model_part.Nodes, Kratos.Configuration.Initial)
            nodal_coords_initial.CollectData()
            nodal_coords_initial.data += physical_update.data
            nodal_coords_initial.StoreData()

            nodal_coords_current = Kratos.TensorAdaptors.NodePositionTensorAdaptor(self.model_part.Nodes, Kratos.Configuration.Current)
            nodal_coords_current.CollectData()
            nodal_coords_current.data += physical_update.data
            nodal_coords_current.StoreData()

            vm_filter.Update()

        with kratos_unittest.WorkFolderScope(".", __file__):
            self.vtu_output.PrintOutput(f"output_{ref_file[:-4]}")
            params = Kratos.Parameters("""{
                "reference_file_name"   : "explicit_filter_reference_1.vtu.orig",
                "output_file_name"      : "explicit_filter_reference.vtu",
                "remove_output_file"    : true,
                "comparison_type"       : "vtu"
            }""")
            params["reference_file_name"].SetString(ref_file)
            params["output_file_name"].SetString(f"output_{ref_file[:-4]}/test_elements_0.vtu")
            CompareTwoFilesCheckProcess(params).Execute()
            DeleteDirectoryIfExisting(f"output_{ref_file[:-4]}")
            DeleteFileIfExisting(f"output_{ref_file[:-4]}.pvd")


if __name__ == "__main__":
    kratos_unittest.main()