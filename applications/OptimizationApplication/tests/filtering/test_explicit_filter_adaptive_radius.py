import math
import numpy
import KratosMultiphysics as Kratos
from KratosMultiphysics.testing.utilities import ReadModelPart
from KratosMultiphysics.OptimizationApplication.filtering.filter import Factory as FilterFactory
from KratosMultiphysics.OptimizationApplication.filtering.filter_utils import AdaptiveFilterRadius
from KratosMultiphysics.OptimizationApplication.filtering.filter_utils import FilterRadiusFactory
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

def _CreateFilter(model: Kratos.Model, model_part_name: str, data_location, settings: Kratos.Parameters, variable = Kratos.DENSITY, initialize: bool = True, optimization_problem: 'OptimizationProblem | None' = None):
    vm_filter = FilterFactory(model, model_part_name, variable, data_location, settings)
    vm_filter.SetComponentDataView(ComponentDataView("test", optimization_problem if optimization_problem is not None else OptimizationProblem(0)))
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

    def test_SmoothingByHand(self):
        """Algorithm 1 worked by hand, independent of _SmoothDense.

        Line conditions [0, 1], [1, 3], [3, 7] on the x axis: lengths (= weights) 1, 2, 4, centers 0.5, 2, 5,
        distances d12 = 1.5, d23 = 3, d13 = 4.5. "entity_max_edge", C = 4: raw r = 4, 8, 16,
        support r / 3 = 4/3, 8/3, 16/3.
        Neighbours (d < support): 1: {1}; 2: {1, 2}; 3: {1, 2, 3}.
        Area weights: r = 4, (1*4 + 2*8) / 3 = 20/3, (1*4 + 2*8 + 4*16) / 7 = 12. Unit weights: 4, 6, 28/3.
        Iteration 2 uses r~ = max(r, raw) = raw again, so it must give the same field (without the max it would not).
        """
        model = Kratos.Model()
        model_part = model.CreateModelPart("lines")
        properties = model_part.CreateNewProperties(1)
        for node_id, x in enumerate([0.0, 1.0, 3.0, 7.0], start=1):
            model_part.CreateNewNode(node_id, x, 0.0, 0.0)
        for condition_id in range(1, 4):
            model_part.CreateNewCondition("LineCondition3D2N", condition_id, [condition_id, condition_id + 1], properties)

        for exact_gradient, expected in [(False, [4.0, 20.0 / 3.0, 12.0]), (True, [4.0, 6.0, 28.0 / 3.0])]:
            for iterations in [1, 2]:
                with self.subTest(exact_gradient=exact_gradient, iterations=iterations):
                    settings = _Settings(_Adaptive(4.0, iterations, "entity_max_edge"), f', "exact_gradient": {str(exact_gradient).lower()}')
                    self.assertVectorAlmostEqual(_CreateFilter(model, "lines", _CONDITIONS, settings).GetFilterRadius().data, expected, 12)

    def _CheckFilterClosedForm(self, data_location, damped: bool, store_filter_matrix: bool, variable) -> None:
        entities = _Container(self.strip, data_location)
        stride = 3 if variable == Kratos.VELOCITY else 1
        damped_settings = f'{{"strip.fixed": [{", ".join(["true"] * stride)}]}}' if damped else "{}"
        settings = _Settings(_Adaptive(1.0, 0), f""",
            "store_filter_matrix"          : {str(store_filter_matrix).lower()},
            "filtering_boundary_conditions": {{"damping_type": "nearest_entity", "damping_function_type": "cosine", "damped_model_part_settings": {damped_settings}}}""")
        exact_settings = settings.Clone()
        exact_settings.AddBool("exact_gradient", True)
        vm_filter = _CreateFilter(self.model, "strip", data_location, settings, variable)
        exact_filter = _CreateFilter(self.model, "strip", data_location, exact_settings, variable)

        r = vm_filter.GetFilterRadius().data
        self.assertGreater(numpy.ptp(r), 0.2)
        centers, areas = _Centers(entities), _Areas(entities)
        d = numpy.linalg.norm(centers[:, None, :] - centers[None, :, :], axis=2)
        W = numpy.maximum(0.0, (r[:, None] - d) / r[:, None]) * areas[None, :]
        A = W / W.sum(axis=1)[:, None]
        self.assertFalse(numpy.allclose(A, A.T))
        # "exact_gradient": unit entity weights (no smoothing here, so the radius is the same)
        self.assertVectorAlmostEqual(exact_filter.GetFilterRadius().data, r, 14)
        W_exact = numpy.maximum(0.0, (r[:, None] - d) / r[:, None])
        A_exact = W_exact / W_exact.sum(axis=1)[:, None]
        self.assertGreater(numpy.max(numpy.abs(A_exact - A)), 1e-2)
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
        forward_exact = exact_filter.ForwardFilterField(_Field(entities, p)).data.reshape(n, stride)
        backward_exact = exact_filter.BackwardFilterIntegratedField(_Field(entities, y)).data.reshape(n, stride)
        self.assertVectorAlmostEqual(forward.ravel(), (D[:, None] * (A @ P)).ravel(), 12)
        self.assertVectorAlmostEqual(backward.ravel(), (A.T @ (D[:, None] * Y)).ravel(), 12)
        self.assertVectorAlmostEqual(backward_integrated.ravel(), (A.T @ (D[:, None] * Y / areas[:, None])).ravel(), 12)
        self.assertVectorAlmostEqual(forward_exact.ravel(), (D[:, None] * (A_exact @ P)).ravel(), 12)
        self.assertVectorAlmostEqual(backward_exact.ravel(), (A_exact.T @ (D[:, None] * Y)).ravel(), 12)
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
                exact_filter = _CreateFilter(self.model, "strip", data_location, _Settings(_Adaptive(1.0, 0), extra + ', "exact_gradient": true'))

                psi, g = rng.standard_normal(n), rng.standard_normal(n)
                # <F psi, g> == <psi, B g>: B = BackwardFilterField for both, BackwardFilterIntegratedField with "exact_gradient"
                for current_filter, backward in [(vm_filter, vm_filter.BackwardFilterField),
                                                 (exact_filter, exact_filter.BackwardFilterField),
                                                 (exact_filter, exact_filter.BackwardFilterIntegratedField)]:
                    ones = current_filter.ForwardFilterField(_Field(entities, numpy.ones(n))).data
                    if damped:
                        self.assertLess(ones[0], 1e-12)
                        self.assertTrue(numpy.all(ones <= 1.0 + 1e-14))
                    else:
                        self.assertVectorAlmostEqual(ones, numpy.ones(n), 14)

                    lhs = numpy.dot(current_filter.ForwardFilterField(_Field(entities, psi)).data, g)
                    rhs = numpy.dot(psi, backward(_Field(entities, g)).data)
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
        """J(psi) = 1/2 sum_i a_i ((A psi)_i - t_i)^2, dJ/dpsi = A^T (a * (A psi - t)) with "exact_gradient".

        J is quadratic, so the central difference has no truncation error. Step sweep (max rel. error over all
        entries): delta = 1e-2: 7.5e-13, 1e-3: 5.2e-12, 1e-4: 4.6e-11, 1e-5: 7.2e-10, 1e-6: 1.0e-08 (round-off only).
        """
        entities = self.graded.Conditions
        n = len(entities)
        # graded strip: on the uniform-height strip one smoothing pass with C = 1.5 makes the radius constant
        vm_filter = _CreateFilter(self.model, "graded", _CONDITIONS, _Settings(_Adaptive(1.5, 1), ', "exact_gradient": true'))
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

    def test_RadiusRecomputedOncePerStep(self):
        model = Kratos.Model()
        model_part = _CreateStrip(model, "strip", [0.0, 0.3, 1.0, 1.2, 2.0], 1.0)
        optimization_problem = OptimizationProblem(0)
        vm_filter = _CreateFilter(model, "strip", _CONDITIONS, _Settings(_Adaptive(3.0, 2)), optimization_problem=optimization_problem)
        constant_filter = _CreateFilter(model, "strip", _CONDITIONS, _Settings('{"filter_radius_type": "constant", "filter_radius": 1.0}'), optimization_problem=optimization_problem)
        radius = vm_filter.GetFilterRadius().data.copy()
        matrix = Kratos.Matrix()
        vm_filter.filter_utils.CalculateMatrix(matrix)
        matrix = numpy.array(matrix)

        def FreshRadius():
            return AdaptiveFilterRadius(model_part, _CONDITIONS, Kratos.Parameters(_Adaptive(3.0, 2)), False, 10, 0).ComputeRadius().data

        # (a) same step: the radius is kept, the filter (KD tree, weights) follows the moved mesh
        model_part.GetNode(3).X += 0.05
        vm_filter.Update()
        self.assertGreater(numpy.max(numpy.abs(FreshRadius() - radius)), 1e-3)
        self.assertTrue(numpy.array_equal(vm_filter.GetFilterRadius().data, radius))
        self.assertTrue(numpy.array_equal(vm_filter.filter_utils.GetRadius().data, radius))
        moved_matrix = Kratos.Matrix()
        vm_filter.filter_utils.CalculateMatrix(moved_matrix)
        self.assertGreater(numpy.max(numpy.abs(numpy.array(moved_matrix) - matrix)), 1e-3)

        # (b) first Update() of a new step: the radius of the current mesh
        optimization_problem.AdvanceStep()
        vm_filter.Update()
        step_radius = FreshRadius().copy()
        self.assertVectorAlmostEqual(vm_filter.GetFilterRadius().data, step_radius, 14)
        self.assertVectorAlmostEqual(vm_filter.filter_utils.GetRadius().data, step_radius, 14)
        self.assertVectorAlmostEqual(vm_filter.GetComponentDataView().GetUnBufferedData().GetValue("filter_radius").data, step_radius, 14)

        # later Update() calls of that step keep it
        model_part.GetNode(3).X -= 0.05
        vm_filter.Update()
        self.assertTrue(numpy.array_equal(vm_filter.GetFilterRadius().data, step_radius))

        constant_filter.Update()
        self.assertVectorAlmostEqual(constant_filter.ForwardFilterField(_Field(model_part.Conditions, numpy.ones(len(model_part.Conditions)))).data, numpy.ones(len(model_part.Conditions)), 14)

    def test_RadiusFrozenWithoutRecompute(self):
        model = Kratos.Model()
        model_part = _CreateStrip(model, "strip", [0.0, 0.3, 1.0, 1.2, 2.0], 1.0)
        optimization_problem = OptimizationProblem(0)
        settings = _Adaptive(3.0, 2).replace('"adaptive"', '"adaptive", "recompute_on_update": false', 1)
        vm_filter = _CreateFilter(model, "strip", _CONDITIONS, _Settings(settings), optimization_problem=optimization_problem)
        radius = vm_filter.GetFilterRadius().data.copy()

        # not even a new step recomputes it
        model_part.GetNode(3).X += 0.05
        optimization_problem.AdvanceStep()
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
            for exact_gradient in [False, True]:
                with self.subTest(data_location=data_location.name, measure=measure, exact_gradient=exact_gradient):
                    settings = _Settings(_Adaptive(3.0, 0, measure), f', "exact_gradient": {str(exact_gradient).lower()}')
                    radius = _CreateFilter(model, "mixed", data_location, settings).GetFilterRadius()
                    self.assertEqual([entity.Id for entity in radius.GetContainer()], list(range(1, len(sizes) + 1)))
                    self.assertVectorAlmostEqual(radius.data, 3.0 * numpy.array(sizes), 14)

        # exact_gradient with smoothing: unit weights in the smoothing and in the filter
        entities = model_part.Conditions
        raw = 3.0 * numpy.array([2.0, s2, 3.0])
        centers = _Centers(entities)
        settings = _Settings(_Adaptive(3.0, 1, "entity_max_edge"), ', "exact_gradient": true')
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
            ("strip", _CONDITIONS, _Adaptive(3.0, 0, "unknown"), "Unsupported \"element_size_measure\" = \"unknown\""),
            ("strip", _NODES, _Adaptive(3.0, 0, "entity_max_edge"), "\"element_size_measure\" = \"entity_max_edge\" is not supported for nodal containers"),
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

    def test_FactoryFilterDefaults(self):
        """FilterRadiusFactory takes the missing ExplicitFilter settings from ExplicitFilter.GetDefaultParameters()."""
        filter_parameters = Kratos.Parameters(f"""{{"filter_radius_settings": {_Adaptive(3.0, 2)}}}""")
        radius = FilterRadiusFactory(self.strip, _CONDITIONS, filter_parameters).data
        reference = _CreateFilter(self.model, "strip", _CONDITIONS, _Settings(_Adaptive(3.0, 2))).GetFilterRadius().data
        self.assertVectorAlmostEqual(radius, reference, 14)
        self.assertTrue(filter_parameters.Has("exact_gradient"))

        with self.assertRaisesRegex(RuntimeError, "exact_gradiant"):
            FilterRadiusFactory(self.strip, _CONDITIONS, Kratos.Parameters(f"""{{"filter_radius_settings": {_Adaptive(3.0, 2)}, "exact_gradiant": true}}"""))

class TestAdaptiveRadiusPaperPlate(kratos_unittest.TestCase):
    """[AVM] Sect. 3.1-3.3, Fig. 2 and Fig. 3 on a graded plate: unit square, unstructured triangles, h ~ 0.02 at the
    top edge to ~0.08 at the bottom corners (avm_paper_plate.mdpa), nodal container, C = 7, through ExplicitFilter.
    """
    @classmethod
    def setUpClass(cls) -> None:
        cls.model = Kratos.Model()
        model_part = cls.model.CreateModelPart("avm_plate")
        with kratos_unittest.WorkFolderScope(".", __file__):
            ReadModelPart("avm_paper_plate", model_part)
        plate = model_part.GetSubModelPart("plate")

        # independent eq. 7 input: per node the max incident edge length, and the mesh edges
        cls.positions = numpy.array([[node.X, node.Y, node.Z] for node in plate.Nodes])
        index = {node.Id: k for k, node in enumerate(plate.Nodes)}
        edges = set()
        for condition in plate.Conditions:
            ids = [index[node.Id] for node in condition.GetGeometry()]
            edges.update(tuple(sorted((ids[a], ids[b]))) for a, b in ((0, 1), (1, 2), (2, 0)))
        cls.edges = numpy.array(sorted(edges))
        lengths = numpy.linalg.norm(cls.positions[cls.edges[:, 0]] - cls.positions[cls.edges[:, 1]], axis=1)
        cls.nodal_size = numpy.zeros(len(cls.positions))
        numpy.maximum.at(cls.nodal_size, cls.edges[:, 0], lengths)
        numpy.maximum.at(cls.nodal_size, cls.edges[:, 1], lengths)

    def _Radius(self, iterations: int, minimum_radius: float = 0.0) -> numpy.ndarray:
        settings = _Settings(_Adaptive(7.0, iterations, minimum_radius=minimum_radius))
        return _CreateFilter(self.model, "avm_plate.plate", _NODES, settings).GetFilterRadius().data.copy()

    def _Roughness(self, radius: numpy.ndarray) -> float:
        """Max relative jump of the radius over the mesh edges."""
        a, b = radius[self.edges[:, 0]], radius[self.edges[:, 1]]
        return float(numpy.max(numpy.abs(a - b) / numpy.maximum(a, b)))

    def test_RawRadius(self):
        raw = self._Radius(0)
        self.assertVectorAlmostEqual(raw, 7.0 * self.nodal_size, 14)
        x, y = self.positions[numpy.argmax(raw), :2]
        self.assertLess(y, 0.15)
        self.assertLess(min(x, 1.0 - x), 0.15)

    def test_Smoothing(self):
        """Fig. 2c-e: N_iter = 1, 2, 10 stay in the raw range and get smoother; the mean grows (r~ = max(r, r_bounded))."""
        raw = self._Radius(0)
        roughness, mean = [self._Roughness(raw)], [numpy.mean(raw)]
        for iterations in [1, 2, 10]:
            with self.subTest(iterations=iterations):
                radius = self._Radius(iterations)
                self.assertGreaterEqual(numpy.min(radius), numpy.min(raw) * (1.0 - 1e-12))
                self.assertLessEqual(numpy.max(radius), numpy.max(raw) * (1.0 + 1e-12))
                roughness.append(self._Roughness(radius))
                mean.append(numpy.mean(radius))
                self.assertLess(roughness[-1], roughness[-2])
                self.assertGreater(mean[-1], mean[-2])
        self.assertLess(roughness[-1], 0.5 * roughness[0])

    def test_MinimumRadius(self):
        """Fig. 3: minimum_radius = 0.3 with N_iter = 10; the fine top region stays flat at 0.3."""
        radius = self._Radius(10, 0.3)
        self.assertGreaterEqual(numpy.min(radius), 0.3 * (1.0 - 1e-12))
        top = radius[self.positions[:, 1] > 0.8]
        self.assertGreater(len(top), 100)
        self.assertVectorAlmostEqual(top, numpy.full(len(top), 0.3), 6)

    def test_Regression(self):
        radius = self._Radius(2)
        self.assertAlmostEqual(numpy.min(radius), 0.15840027244378, 8)
        self.assertAlmostEqual(numpy.median(radius), 0.24031358305059, 8)
        self.assertAlmostEqual(numpy.max(radius), 0.75181431415521, 8)

if __name__ == "__main__":
    kratos_unittest.main()
