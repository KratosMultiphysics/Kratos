import math
import numpy
import KratosMultiphysics as Kratos
from KratosMultiphysics.testing.utilities import ReadModelPart
from KratosMultiphysics.OptimizationApplication.filtering.filter import Factory as FilterFactory
from KratosMultiphysics.OptimizationApplication.filtering.filter_utils import AdaptiveFilterRadius
from KratosMultiphysics.OptimizationApplication.utilities.optimization_problem import OptimizationProblem
from KratosMultiphysics.OptimizationApplication.utilities.component_data_view import ComponentDataView

import KratosMultiphysics.KratosUnittest as kratos_unittest

_NODES = Kratos.Globals.DataLocation.NodeNonHistorical
_CONDITIONS = Kratos.Globals.DataLocation.Condition
_ELEMENTS = Kratos.Globals.DataLocation.Element

def _CreateStrip(model: Kratos.Model, name: str, xs: 'list[float]', height: float) -> Kratos.ModelPart:
    """Triangle strip (nodes 2i+1 = (x_i, 0, 0), 2i+2 = (x_i, height, 0)) as conditions and as elements."""
    model_part = model.CreateModelPart(name)
    properties = model_part.CreateNewProperties(1)
    for i, x in enumerate(xs):
        model_part.CreateNewNode(2 * i + 1, x, 0.0, 0.0)
        model_part.CreateNewNode(2 * i + 2, x, height, 0.0)
    for i in range(len(xs) - 1):
        for j, connectivity in enumerate([[2 * i + 1, 2 * i + 3, 2 * i + 4], [2 * i + 1, 2 * i + 4, 2 * i + 2]]):
            model_part.CreateNewCondition("SurfaceCondition3D3N", 2 * i + j + 1, connectivity, properties)
            model_part.CreateNewElement("Element2D3N", 2 * i + j + 1, connectivity, properties)
    fixed = model_part.CreateSubModelPart("fixed")
    fixed.AddConditions([1])
    fixed.AddElements([1])
    return model_part

def _Centers(entities) -> numpy.ndarray:
    return numpy.array([numpy.mean([[node.X, node.Y, node.Z] for node in entity.GetGeometry()], axis=0) for entity in entities])

def _Positions(entities) -> numpy.ndarray:
    if isinstance(entities, Kratos.NodesArray):
        return numpy.array([[node.X, node.Y, node.Z] for node in entities])
    return _Centers(entities)

def _Areas(entities) -> numpy.ndarray:
    return numpy.array([entity.GetGeometry().Area() for entity in entities])

def _NodalAreas(model_part: Kratos.ModelPart) -> numpy.ndarray:
    index = {node.Id: k for k, node in enumerate(model_part.Nodes)}
    weights = numpy.zeros(model_part.NumberOfNodes())
    for element in model_part.Elements:
        for node in element.GetGeometry():
            weights[index[node.Id]] += element.GetGeometry().Area() / 3.0
    return weights

def _RawTriangleRadius(model_part: Kratos.ModelPart, entities, C: float, measure: str) -> numpy.ndarray:
    """Independent eq. 7 for triangle meshes: nodal max incident edge, entity max (nodal or own edge)."""
    nodal_size = {}
    def length(a, b):
        return math.sqrt((a.X - b.X) ** 2 + (a.Y - b.Y) ** 2 + (a.Z - b.Z) ** 2)
    edge_entities = model_part.Elements if isinstance(entities, Kratos.NodesArray) else entities
    for entity in edge_entities:
        g = entity.GetGeometry()
        for a, b in ((0, 1), (1, 2), (2, 0)):
            d = length(g[a], g[b])
            nodal_size[g[a].Id] = max(nodal_size.get(g[a].Id, 0.0), d)
            nodal_size[g[b].Id] = max(nodal_size.get(g[b].Id, 0.0), d)
    if isinstance(entities, Kratos.NodesArray):
        return C * numpy.array([nodal_size[node.Id] for node in entities])
    if measure == "nodal_max_edge":
        return C * numpy.array([max(nodal_size[node.Id] for node in entity.GetGeometry()) for entity in entities])
    return C * numpy.array([max(length(entity.GetGeometry()[a], entity.GetGeometry()[b]) for a, b in ((0, 1), (1, 2), (2, 0))) for entity in entities])

def _SmoothDense(positions: numpy.ndarray, weights: numpy.ndarray, bounded_radius: numpy.ndarray, C: float, iterations: int) -> numpy.ndarray:
    """Dense reference of the implemented Algorithm 1: Jacobi, box kernel on r~_k / (C - 1), entity weights."""
    distances = numpy.linalg.norm(positions[:, None, :] - positions[None, :, :], axis=2)
    radius = bounded_radius.copy()
    for _ in range(iterations):
        radius_tilde = numpy.maximum(radius, bounded_radius)
        K = (distances < (radius_tilde / (C - 1.0))[:, None]).astype(float) * weights[None, :]
        radius = K @ radius_tilde / K.sum(axis=1)
    return radius

def _Settings(radius_settings: str, extra: str = "") -> Kratos.Parameters:
    return Kratos.Parameters(f"""{{
        "filter_type"           : "explicit_filter",
        "filter_function_type"  : "linear",
        "filter_radius_settings": {radius_settings}
        {extra}
    }}""")

def _Adaptive(C: float, iterations: int, measure: str = "nodal_max_edge", minimum_radius: float = 0.0, maximum_radius: float = 0.0) -> str:
    return f"""{{
        "filter_radius_type"  : "adaptive",
        "radius_multiplier"   : {C},
        "element_size_measure": "{measure}",
        "minimum_radius"      : {minimum_radius},
        "maximum_radius"      : {maximum_radius},
        "smoothing_iterations": {iterations}
    }}"""

def _CreateFilter(model: Kratos.Model, model_part_name: str, data_location, settings: Kratos.Parameters, variable = Kratos.DENSITY, initialize: bool = True):
    vm_filter = FilterFactory(model, model_part_name, variable, data_location, settings)
    vm_filter.SetComponentDataView(ComponentDataView("test", OptimizationProblem(0)))
    if initialize:
        vm_filter.Initialize()
    return vm_filter

def _Container(model_part: Kratos.ModelPart, data_location):
    return {_NODES: model_part.Nodes, _CONDITIONS: model_part.Conditions, _ELEMENTS: model_part.Elements}[data_location]

def _Field(container, values: numpy.ndarray) -> Kratos.TensorAdaptors.DoubleTensorAdaptor:
    return Kratos.TensorAdaptors.DoubleTensorAdaptor(container, Kratos.DoubleNDData(numpy.ascontiguousarray(values, dtype=float)), copy=False)

class TestExplicitFilterAdaptiveRadius(kratos_unittest.TestCase):
    """Adaptive Vertex Morphing radius ("filter_radius_type": "adaptive", filter_utils.AdaptiveFilterRadius).

    References are closed forms or independent dense numpy implementations of [AVM] eq. 7, eq. 8 and the implemented
    Algorithm 1 (box kernel on r~_k / (C - 1), entity weights, Jacobi), and of the row-radius filter
    A_ij = k(r_i, d_ij) w_j / sum_l k(r_i, d_il) w_l, forward D A p, backward A^T D y.
    """
    graded_xs = [0.0, 0.1, 0.2, 0.3, 0.5, 0.8, 1.2, 1.7, 2.3, 3.0]

    @classmethod
    def setUpClass(cls) -> None:
        cls.model = Kratos.Model()
        cls.strip = _CreateStrip(cls.model, "strip", [0.0, 0.3, 1.0, 1.2, 2.0], 1.0)
        cls.graded = _CreateStrip(cls.model, "graded", cls.graded_xs, 0.25)

        # 4 x 4 squares of size 0.25, split along the (i, j)-(i + 1, j + 1) diagonal
        cls.grid = cls.model.CreateModelPart("grid")
        properties = cls.grid.CreateNewProperties(1)
        for j in range(5):
            for i in range(5):
                cls.grid.CreateNewNode(j * 5 + i + 1, 0.25 * i, 0.25 * j, 0.0)
        condition_id = 1
        for j in range(4):
            for i in range(4):
                n00, n10, n01, n11 = j * 5 + i + 1, j * 5 + i + 2, (j + 1) * 5 + i + 1, (j + 1) * 5 + i + 2
                cls.grid.CreateNewCondition("SurfaceCondition3D3N", condition_id, [n00, n10, n11], properties)
                cls.grid.CreateNewCondition("SurfaceCondition3D3N", condition_id + 1, [n00, n11, n01], properties)
                condition_id += 2

        cls.points = cls.model.CreateModelPart("points")
        properties = cls.points.CreateNewProperties(1)
        for i, position in enumerate([[0.0, 0.0, 0.0], [0.7, 0.1, 0.0], [1.3, 0.4, 0.2]]):
            cls.points.CreateNewNode(i + 1, *position)
            cls.points.CreateNewCondition("PointCondition3D1N", i + 1, [i + 1], properties)

        cls.solid = cls.model.CreateModelPart("solid")
        cls.solid.ProcessInfo[Kratos.DOMAIN_SIZE] = 3
        with kratos_unittest.WorkFolderScope(".", __file__):
            ReadModelPart("solid", cls.solid)

    def test_RawRadiusClosedForm(self):
        s = lambda a: 3.0 * math.sqrt(1.0 + a ** 2)
        nodal = [s(0.7), s(0.3), s(0.7), s(0.7), s(0.8), s(0.7), s(0.8), s(0.8)]
        entity = [s(0.3), s(0.3), s(0.7), s(0.7), s(0.2), s(0.2), s(0.8), s(0.8)]
        nodes = [s(0.3), 3.0, s(0.7), s(0.3), s(0.2), s(0.7), s(0.8), s(0.2), 3.0, s(0.8)]
        for data_location in [_CONDITIONS, _ELEMENTS]:
            for measure, expected in [("nodal_max_edge", nodal), ("entity_max_edge", entity)]:
                radius = _CreateFilter(self.model, "strip", data_location, _Settings(_Adaptive(3.0, 0, measure))).GetFilterRadius()
                self.assertVectorAlmostEqual(radius.data, expected, 12)
        radius = _CreateFilter(self.model, "strip", _NODES, _Settings(_Adaptive(3.0, 0))).GetFilterRadius()
        self.assertEqual([node.Id for node in radius.GetContainer()], list(range(1, 11)))
        self.assertVectorAlmostEqual(radius.data, nodes, 12)

    def test_RadiusBoundsBeforeSmoothing(self):
        entities = self.graded.Conditions
        raw = _RawTriangleRadius(self.graded, entities, 3.0, "nodal_max_edge")
        positions, weights = _Centers(entities), _Areas(entities)
        for minimum_radius, maximum_radius in [(1.0, 0.0), (0.0, 1.5), (1.0, 1.5)]:
            upper = maximum_radius if maximum_radius > 0.0 else numpy.inf
            clipped = numpy.clip(raw, minimum_radius, upper)
            self.assertGreater(numpy.max(numpy.abs(clipped - raw)), 0.1)

            radius = _CreateFilter(self.model, "graded", _CONDITIONS, _Settings(_Adaptive(3.0, 0, "nodal_max_edge", minimum_radius, maximum_radius))).GetFilterRadius().data
            self.assertVectorAlmostEqual(radius, clipped, 14)

            radius = _CreateFilter(self.model, "graded", _CONDITIONS, _Settings(_Adaptive(3.0, 2, "nodal_max_edge", minimum_radius, maximum_radius))).GetFilterRadius().data
            expected = _SmoothDense(positions, weights, clipped, 3.0, 2)
            self.assertVectorAlmostEqual(radius, expected, 12)
            # bounds applied after the smoothing give a different field
            self.assertGreater(numpy.max(numpy.abs(expected - numpy.clip(_SmoothDense(positions, weights, raw, 3.0, 2), minimum_radius, upper))), 1e-3)

    def test_Smoothing(self):
        # C = 3 gives an exact tie |d_ij| = s_i between graded-strip nodes, hence C = 3.1 for the nodal container
        for data_location, C in [(_CONDITIONS, 3.0), (_ELEMENTS, 3.0), (_NODES, 3.1)]:
            entities = _Container(self.graded, data_location)
            positions = _Positions(entities)
            weights = _NodalAreas(self.graded) if data_location == _NODES else _Areas(entities)
            raw = _RawTriangleRadius(self.graded, entities, C, "nodal_max_edge")

            radius_0 = _CreateFilter(self.model, "graded", data_location, _Settings(_Adaptive(C, 0))).GetFilterRadius().data
            self.assertVectorAlmostEqual(radius_0, raw, 12)

            previous_minimum = numpy.min(raw)
            for iterations in [1, 2, 3]:
                radius = _CreateFilter(self.model, "graded", data_location, _Settings(_Adaptive(C, iterations))).GetFilterRadius().data
                expected = _SmoothDense(positions, weights, raw, C, iterations)
                self.assertVectorAlmostEqual(radius, expected, 12)
                self.assertTrue(numpy.all(radius >= numpy.min(raw) - 1e-14) and numpy.all(radius <= numpy.max(raw) + 1e-14))
                self.assertGreaterEqual(numpy.min(radius), previous_minimum - 1e-14)
                previous_minimum = numpy.min(radius)

                # no distance lies on a support boundary, so the strict "d < s" of the reference is unambiguous
                support = numpy.maximum(_SmoothDense(positions, weights, raw, C, iterations - 1), raw) / (C - 1.0)
                distances = numpy.linalg.norm(positions[:, None, :] - positions[None, :, :], axis=2)
                self.assertGreater(numpy.min(numpy.abs(distances - support[:, None])), 1e-6)

                if data_location != _NODES and iterations == 1:
                    self.assertVectorAlmostEqual(radius[:4], [0.926335, 0.865035, 0.926335, 0.926335], 6)
                if data_location != _NODES and iterations == 2:
                    self.assertVectorAlmostEqual(radius[:4], [1.018448, 1.018448, 1.070122, 1.018448], 6)
            # high radii diffuse into the fine region ([AVM] p. 5)
            self.assertGreater(previous_minimum, numpy.min(raw) + 1e-3)

    def _CheckFilterClosedForm(self, data_location, damped: bool, store_filter_matrix: bool, variable) -> None:
        entities = _Container(self.strip, data_location)
        stride = 3 if variable == Kratos.VELOCITY else 1
        damped_settings = f'{{"strip.fixed": [{", ".join(["true"] * stride)}]}}' if damped else "{}"
        settings = _Settings(_Adaptive(1.0, 0), f""",
            "store_filter_matrix"          : {str(store_filter_matrix).lower()},
            "filtering_boundary_conditions": {{"damping_type": "nearest_entity", "damping_function_type": "cosine", "damped_model_part_settings": {damped_settings}}}""")
        consistent_settings = settings.Clone()
        consistent_settings.AddBool("consistent_gradients", True)
        vm_filter = _CreateFilter(self.model, "strip", data_location, settings, variable)
        consistent_filter = _CreateFilter(self.model, "strip", data_location, consistent_settings, variable)

        r = vm_filter.GetFilterRadius().data
        self.assertGreater(numpy.ptp(r), 0.2)
        centers, areas = _Centers(entities), _Areas(entities)
        d = numpy.linalg.norm(centers[:, None, :] - centers[None, :, :], axis=2)
        W = numpy.maximum(0.0, (r[:, None] - d) / r[:, None]) * areas[None, :]
        A = W / W.sum(axis=1)[:, None]
        self.assertFalse(numpy.allclose(A, A.T))
        if damped:
            distance_to_damped = numpy.linalg.norm(centers - centers[0], axis=1)
            D = 1.0 - (1.0 - 0.5 * (1.0 - numpy.cos(math.pi / r * numpy.minimum(distance_to_damped, r))))
            self.assertLess(D[0], 1e-12)
        else:
            D = numpy.ones(len(entities))

        n = len(entities)
        shape = [n, 3] if stride == 3 else [n]
        p = numpy.sin(numpy.arange(n * stride) * 1.3).reshape(shape)
        y = numpy.cos(numpy.arange(n * stride) * 0.7 + 0.3).reshape(shape)
        P, Y = p.reshape(n, stride), y.reshape(n, stride)
        forward = vm_filter.ForwardFilterField(_Field(entities, p)).data.reshape(n, stride)
        backward = vm_filter.BackwardFilterField(_Field(entities, y)).data.reshape(n, stride)
        backward_integrated = vm_filter.BackwardFilterIntegratedField(_Field(entities, y)).data.reshape(n, stride)
        backward_consistent = consistent_filter.BackwardFilterIntegratedField(_Field(entities, y)).data.reshape(n, stride)
        self.assertVectorAlmostEqual(forward.ravel(), (D[:, None] * (A @ P)).ravel(), 12)
        self.assertVectorAlmostEqual(backward.ravel(), (A.T @ (D[:, None] * Y)).ravel(), 12)
        self.assertVectorAlmostEqual(backward_integrated.ravel(), (A.T @ (D[:, None] * Y / areas[:, None])).ravel(), 12)
        self.assertVectorAlmostEqual(backward_consistent.ravel(), (A.T @ (D[:, None] * Y)).ravel(), 12)
        if not store_filter_matrix:
            matrix = Kratos.Matrix()
            vm_filter.filter_utils.CalculateMatrix(matrix)
            self.assertVectorAlmostEqual(numpy.array(matrix).ravel(), A.ravel(), 12)

    def test_FilterConsistency(self):
        for data_location in [_CONDITIONS, _ELEMENTS]:
            for damped in [False, True]:
                for store_filter_matrix in [False, True]:
                    for variable in [Kratos.DENSITY, Kratos.VELOCITY]:
                        with self.subTest(data_location=data_location.name, damped=damped, store_filter_matrix=store_filter_matrix, variable=variable.Name()):
                            self._CheckFilterClosedForm(data_location, damped, store_filter_matrix, variable)

    def test_ConstantPreservationAndAdjointIdentity(self):
        rng = numpy.random.default_rng(0)
        for data_location in [_CONDITIONS, _ELEMENTS]:
            entities = _Container(self.strip, data_location)
            n = len(entities)
            for damped in [False, True]:
                damped_settings = '{"strip.fixed": [true]}' if damped else "{}"
                extra = f', "filtering_boundary_conditions": {{"damping_type": "nearest_entity", "damping_function_type": "cosine", "damped_model_part_settings": {damped_settings}}}'
                vm_filter = _CreateFilter(self.model, "strip", data_location, _Settings(_Adaptive(1.0, 0), extra))
                consistent_settings = _Settings(_Adaptive(1.0, 0), extra + ', "consistent_gradients": true')
                consistent_filter = _CreateFilter(self.model, "strip", data_location, consistent_settings)

                ones = vm_filter.ForwardFilterField(_Field(entities, numpy.ones(n))).data
                if damped:
                    self.assertLess(ones[0], 1e-12)
                    self.assertTrue(numpy.all(ones <= 1.0 + 1e-14))
                else:
                    self.assertVectorAlmostEqual(ones, numpy.ones(n), 14)

                psi, g = rng.standard_normal(n), rng.standard_normal(n)
                lhs = numpy.dot(vm_filter.ForwardFilterField(_Field(entities, psi)).data, g)
                for rhs in [numpy.dot(psi, vm_filter.BackwardFilterField(_Field(entities, g)).data),
                            numpy.dot(psi, consistent_filter.BackwardFilterIntegratedField(_Field(entities, g)).data)]:
                    self.assertTrue(kratos_unittest.isclose(lhs, rhs, rel_tol=1e-12, abs_tol=1e-14))

    def test_UniformGridReducesToConstant(self):
        r_star = 2.0 * 0.25 * math.sqrt(2.0)
        entities = self.grid.Conditions
        n = len(entities)
        p = numpy.sin(numpy.arange(n) * 0.9)
        constant_filter = _CreateFilter(self.model, "grid", _CONDITIONS, _Settings(f'{{"filter_radius_type": "constant", "filter_radius": {r_star}}}'))
        constant_forward = constant_filter.ForwardFilterField(_Field(entities, p)).data
        constant_backward = constant_filter.BackwardFilterField(_Field(entities, p)).data
        for measure in ["nodal_max_edge", "entity_max_edge"]:
            for iterations, rel_tol in [(0, 1e-15), (3, 1e-14)]:
                vm_filter = _CreateFilter(self.model, "grid", _CONDITIONS, _Settings(_Adaptive(2.0, iterations, measure)))
                radius = vm_filter.GetFilterRadius().data
                if iterations == 0:
                    self.assertTrue(numpy.all(radius == radius[0]))
                self.assertLess(numpy.max(numpy.abs(radius / r_star - 1.0)), rel_tol)
                self.assertVectorAlmostEqual(vm_filter.ForwardFilterField(_Field(entities, p)).data, constant_forward, 14)
                self.assertVectorAlmostEqual(vm_filter.BackwardFilterField(_Field(entities, p)).data, constant_backward, 14)

    def test_FilterFiniteDifference(self):
        """J(psi) = 1/2 sum_i a_i ((A psi)_i - t_i)^2, dJ/dpsi = A^T (a * (A psi - t)) with "consistent_gradients".

        J is quadratic, so the central difference has no truncation error. Step sweep (max rel. error over all
        entries): delta = 1e-2: 1.1e-12, 1e-3: 5.7e-12, 1e-4: 2.8e-11, 1e-5: 3.5e-10, 1e-6: 4.5e-09 (round-off only).
        """
        entities = self.graded.Conditions
        n = len(entities)
        # graded strip: on the uniform-height strip one smoothing pass with C = 1.5 makes the radius constant
        vm_filter = _CreateFilter(self.model, "graded", _CONDITIONS, _Settings(_Adaptive(1.5, 1), ', "consistent_gradients": true'))
        self.assertGreater(numpy.ptp(vm_filter.GetFilterRadius().data), 0.1)
        a = 1.0 + 0.5 * numpy.cos(numpy.arange(n))
        t = numpy.sin(numpy.arange(n) * 2.1)
        psi = numpy.linspace(-0.5, 0.7, n)

        def J(values):
            return 0.5 * numpy.sum(a * (vm_filter.ForwardFilterField(_Field(entities, values)).data - t) ** 2)

        residual = vm_filter.ForwardFilterField(_Field(entities, psi)).data - t
        gradient = vm_filter.BackwardFilterIntegratedField(_Field(entities, a * residual)).data
        delta = 1e-4
        for i in range(n):
            e = numpy.zeros(n)
            e[i] = delta
            fd = (J(psi + e) - J(psi - e)) / (2.0 * delta)
            self.assertTrue(kratos_unittest.isclose(gradient[i], fd, rel_tol=1e-8, abs_tol=1e-12), msg=f"entry {i}: adjoint {gradient[i]}, fd {fd}")

    def test_RadiusRecomputedOnUpdate(self):
        model = Kratos.Model()
        model_part = _CreateStrip(model, "strip", [0.0, 0.3, 1.0, 1.2, 2.0], 1.0)
        vm_filter = _CreateFilter(model, "strip", _CONDITIONS, _Settings(_Adaptive(3.0, 2)))
        constant_filter = _CreateFilter(model, "strip", _CONDITIONS, _Settings('{"filter_radius_type": "constant", "filter_radius": 1.0}'))
        radius = vm_filter.GetFilterRadius().data.copy()

        node = model_part.GetNode(3)
        node.X += 0.05
        vm_filter.Update()

        # a filter created on the moved mesh gets different radii, and the updated filter must match it
        fresh_radius = _CreateFilter(model, "strip", _CONDITIONS, _Settings(_Adaptive(3.0, 2))).GetFilterRadius().data
        self.assertGreater(numpy.max(numpy.abs(fresh_radius - radius)), 1e-3)
        self.assertVectorAlmostEqual(vm_filter.GetFilterRadius().data, fresh_radius, 14)
        self.assertVectorAlmostEqual(vm_filter.filter_utils.GetRadius().data, fresh_radius, 14)

        constant_filter.Update()
        self.assertVectorAlmostEqual(constant_filter.ForwardFilterField(_Field(model_part.Conditions, numpy.ones(len(model_part.Conditions)))).data, numpy.ones(len(model_part.Conditions)), 14)

    def test_RadiusFrozenWithoutRecompute(self):
        model = Kratos.Model()
        model_part = _CreateStrip(model, "strip", [0.0, 0.3, 1.0, 1.2, 2.0], 1.0)
        settings = _Adaptive(3.0, 2).replace('"adaptive"', '"adaptive", "recompute_on_update": false', 1)
        vm_filter = _CreateFilter(model, "strip", _CONDITIONS, _Settings(settings))
        radius = vm_filter.GetFilterRadius().data.copy()

        model_part.GetNode(3).X += 0.05
        vm_filter.Update()
        self.assertTrue(numpy.array_equal(vm_filter.GetFilterRadius().data, radius))
        self.assertTrue(numpy.array_equal(vm_filter.filter_utils.GetRadius().data, radius))

        # a re-Initialize() still resets the cache
        vm_filter.Initialize()
        self.assertGreater(numpy.max(numpy.abs(vm_filter.GetFilterRadius().data - radius)), 1e-3)

    def test_ReInitializeRecomputesRadius(self):
        model = Kratos.Model()
        model_part = model.CreateModelPart("growing")
        properties = model_part.CreateNewProperties(1)
        for i, position in enumerate([[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [1.0, 1.0, 0.0], [0.0, 1.0, 0.0], [2.0, 0.5, 0.0]]):
            model_part.CreateNewNode(i + 1, *position)
        model_part.CreateNewCondition("SurfaceCondition3D3N", 1, [1, 2, 3], properties)
        vm_filter = _CreateFilter(model, "growing", _CONDITIONS, _Settings(_Adaptive(3.0, 1)))
        self.assertEqual(len(vm_filter.GetFilterRadius().data), 1)

        # a radius cached from the first Initialize() has the old size but the same container, so SetRadius accepts it
        model_part.CreateNewCondition("SurfaceCondition3D3N", 2, [1, 3, 4], properties)
        model_part.CreateNewCondition("SurfaceCondition3D3N", 3, [2, 5, 3], properties)
        vm_filter.Initialize()
        fresh_filter = _CreateFilter(model, "growing", _CONDITIONS, _Settings(_Adaptive(3.0, 1)))
        radius = vm_filter.GetFilterRadius()
        self.assertEqual([c.Id for c in radius.GetContainer()], [1, 2, 3])
        self.assertEqual(len(radius.data), 3)
        self.assertVectorAlmostEqual(radius.data, fresh_filter.GetFilterRadius().data, 14)
        self.assertVectorAlmostEqual(vm_filter.filter_utils.GetRadius().data, radius.data, 14)

        p = numpy.array([0.3, -1.2, 2.0])
        self.assertVectorAlmostEqual(vm_filter.ForwardFilterField(_Field(model_part.Conditions, numpy.ones(3))).data, numpy.ones(3), 14)
        self.assertVectorAlmostEqual(vm_filter.ForwardFilterField(_Field(model_part.Conditions, p)).data, fresh_filter.ForwardFilterField(_Field(model_part.Conditions, p)).data, 14)
        self.assertVectorAlmostEqual(vm_filter.BackwardFilterField(_Field(model_part.Conditions, p)).data, fresh_filter.BackwardFilterField(_Field(model_part.Conditions, p)).data, 14)

    def test_MixedGeometriesClosedForm(self):
        """Quad4 (2 x 1, diagonal sqrt(5) is not an edge) + Tri3 (edges 1, 1, sqrt(2)) + Line2 (length 3) conditions.

        Nodes and conditions are created in reverse id order; results are in container (id) order. Nodal sizes:
        nodes 1-3: 2, node 4: 3 (line), node 5: sqrt(2), node 6: 3.
        """
        model = Kratos.Model()
        model_part = model.CreateModelPart("mixed")
        properties = model_part.CreateNewProperties(1)
        positions = [[0.0, 0.0], [2.0, 0.0], [2.0, 1.0], [0.0, 1.0], [3.0, 0.0], [0.0, 4.0]]
        for node_id in range(6, 0, -1):
            model_part.CreateNewNode(node_id, positions[node_id - 1][0], positions[node_id - 1][1], 0.0)
        model_part.CreateNewCondition("LineCondition3D2N", 3, [4, 6], properties)
        model_part.CreateNewCondition("SurfaceCondition3D3N", 2, [2, 5, 3], properties)
        model_part.CreateNewCondition("SurfaceCondition3D4N", 1, [1, 2, 3, 4], properties)

        s2 = math.sqrt(2.0)
        cases = [(_CONDITIONS, "nodal_max_edge", [3.0, 2.0, 3.0]),
                 (_CONDITIONS, "entity_max_edge", [2.0, s2, 3.0]),
                 (_NODES, "nodal_max_edge", [2.0, 2.0, 2.0, 3.0, s2, 3.0])]
        for data_location, measure, sizes in cases:
            for node_cloud_mesh in [False, True]:
                with self.subTest(data_location=data_location.name, measure=measure, node_cloud_mesh=node_cloud_mesh):
                    settings = _Settings(_Adaptive(3.0, 0, measure), f', "node_cloud_mesh": {str(node_cloud_mesh).lower()}')
                    radius = _CreateFilter(model, "mixed", data_location, settings).GetFilterRadius()
                    self.assertEqual([entity.Id for entity in radius.GetContainer()], list(range(1, len(sizes) + 1)))
                    self.assertVectorAlmostEqual(radius.data, 3.0 * numpy.array(sizes), 14)

        # node_cloud_mesh with smoothing: unit weights in the smoothing and in the filter
        entities = model_part.Conditions
        raw = 3.0 * numpy.array([2.0, s2, 3.0])
        centers = _Centers(entities)
        settings = _Settings(_Adaptive(3.0, 1, "entity_max_edge"), ', "node_cloud_mesh": true')
        vm_filter = _CreateFilter(model, "mixed", _CONDITIONS, settings)
        r = vm_filter.GetFilterRadius().data
        self.assertVectorAlmostEqual(r, _SmoothDense(centers, numpy.ones(3), raw, 3.0, 1), 12)
        self.assertVectorAlmostEqual(r, [numpy.mean(raw), numpy.mean(raw[:2]), numpy.mean(raw)], 12)
        # smoothing lowers the line's radius below C * h
        self.assertLess(r[2], raw[2] - 1.0)

        d = numpy.linalg.norm(centers[:, None, :] - centers[None, :, :], axis=2)
        W = numpy.maximum(0.0, (r[:, None] - d) / r[:, None])
        A = W / W.sum(axis=1)[:, None]
        self.assertFalse(numpy.allclose(A, A.T))
        p = numpy.array([0.4, -1.1, 2.3])
        y = numpy.array([-0.7, 0.2, 1.5])
        self.assertVectorAlmostEqual(vm_filter.ForwardFilterField(_Field(entities, p)).data, A @ p, 12)
        self.assertVectorAlmostEqual(vm_filter.BackwardFilterField(_Field(entities, y)).data, A.T @ y, 12)
        self.assertVectorAlmostEqual(vm_filter.BackwardFilterIntegratedField(_Field(entities, y)).data, A.T @ y, 12)

    def test_GetFilterRadius(self):
        model = Kratos.Model()
        model_part = _CreateStrip(model, "strip", [0.0, 0.3, 1.0, 1.2, 2.0], 1.0)
        vm_filter = _CreateFilter(model, "strip", _CONDITIONS, _Settings(_Adaptive(3.0, 2)), initialize=False)
        with self.assertRaisesRegex(RuntimeError, "before Initialize"):
            vm_filter.GetFilterRadius()
        vm_filter.Initialize()

        radius = vm_filter.GetFilterRadius()
        self.assertEqual([c.Id for c in radius.GetContainer()], [c.Id for c in model_part.Conditions])
        reference = radius.data.copy()
        self.assertTrue(numpy.array_equal(vm_filter.filter_utils.GetRadius().data, reference))
        self.assertTrue(numpy.array_equal(vm_filter.GetComponentDataView().GetUnBufferedData().GetValue("filter_radius").data, reference))
        radius.data[:] = 123.0
        self.assertTrue(numpy.array_equal(vm_filter.GetFilterRadius().data, reference))
        self.assertTrue(numpy.array_equal(vm_filter.filter_utils.GetRadius().data, reference))

    def test_Errors(self):
        cases = [
            ("points", _CONDITIONS, _Adaptive(3.0, 0), "edges"),
            ("strip", _CONDITIONS, _Adaptive(0.0, 0), "radius_multiplier"),
            ("strip", _CONDITIONS, _Adaptive(1.0, 2), "radius_multiplier"),
            ("strip", _CONDITIONS, _Adaptive(3.0, 0, "unknown"), "element_size_measure"),
            ("strip", _NODES, _Adaptive(3.0, 0, "entity_max_edge"), "element_size_measure"),
            ("strip", _CONDITIONS, _Adaptive(3.0, 0, minimum_radius=-1.0), "minimum_radius"),
            ("strip", _CONDITIONS, _Adaptive(3.0, 0, minimum_radius=2.0, maximum_radius=1.0), "maximum_radius"),
            ("strip", _CONDITIONS, '{"filter_radius_type": "adaptive", "smoothing_iterations": -1}', "smoothing_iterations"),
            ("strip", _CONDITIONS, '{"filter_radius_type": "adaptive", "unknown_key": 1}', "unknown_key"),
            ("strip", _CONDITIONS, '{"filter_radius_type": "unknown"}', "adaptive")
        ]
        for model_part_name, data_location, radius_settings, message in cases:
            with self.subTest(radius_settings=radius_settings):
                with self.assertRaisesRegex(RuntimeError, message):
                    _CreateFilter(self.model, model_part_name, data_location, _Settings(radius_settings))

    def test_DefaultSettings(self):
        self.assertEqual(AdaptiveFilterRadius.GetDefaultParameters()["radius_multiplier"].GetDouble(), 7.0)
        self.assertTrue(AdaptiveFilterRadius.GetDefaultParameters()["recompute_on_update"].GetBool())
        tet_edges = ((0, 1), (1, 2), (2, 0), (0, 3), (1, 3), (2, 3))
        tri_edges = ((0, 1), (1, 2), (2, 0))
        for data_location in [_NODES, _CONDITIONS, _ELEMENTS]:
            with self.subTest(data_location=data_location.name):
                vm_filter = _CreateFilter(self.model, "solid", data_location, _Settings('{"filter_radius_type": "adaptive"}'))
                radius = vm_filter.GetFilterRadius().data
                edge_entities, edges = (self.solid.Conditions, tri_edges) if data_location == _CONDITIONS else (self.solid.Elements, tet_edges)
                lengths = [math.sqrt((g[a].X - g[b].X) ** 2 + (g[a].Y - g[b].Y) ** 2 + (g[a].Z - g[b].Z) ** 2) for g in [e.GetGeometry() for e in edge_entities] for a, b in edges]
                self.assertTrue(numpy.all(numpy.isfinite(radius)))
                self.assertTrue(numpy.all(radius >= 7.0 * min(lengths) * (1.0 - 1e-14)))
                self.assertTrue(numpy.all(radius <= 7.0 * max(lengths) * (1.0 + 1e-14)))

                entities = _Container(self.solid, data_location)
                n = len(entities)
                self.assertVectorAlmostEqual(vm_filter.ForwardFilterField(_Field(entities, numpy.ones(n))).data, numpy.ones(n), 14)
                self.assertTrue(numpy.all(numpy.isfinite(vm_filter.BackwardFilterField(_Field(entities, numpy.ones(n))).data)))

if __name__ == "__main__":
    kratos_unittest.main()
