"""Verification of the compiled six-DOF IGA beam, including a native Kratos solve."""
import math

import numpy as np
import KratosMultiphysics as KM
import KratosMultiphysics.IgaApplication as IGA
import KratosMultiphysics.KratosUnittest as KratosUnittest
from KratosMultiphysics.IgaApplication.timoshenko_beam_projection_modeler import create_regions
from KratosMultiphysics.IgaApplication.timoshenko_beam_step_controller import TimoshenkoBeamStepController


DOFS = (KM.DISPLACEMENT_X, KM.DISPLACEMENT_Y, KM.DISPLACEMENT_Z,
        KM.ROTATION_X, KM.ROTATION_Y, KM.ROTATION_Z)
REACTIONS = (KM.REACTION_X, KM.REACTION_Y, KM.REACTION_Z,
             KM.REACTION_MOMENT_X, KM.REACTION_MOMENT_Y, KM.REACTION_MOMENT_Z)
METRICS = {}  # Read by the standalone validation runner.


def create_beam(spans=1, degree=3, length=2.0, points=None, weights=None,
                full_integration=False, thickness=0.4, knot_multiplicity=1):
    """Keep curve and model alive: quadrature geometries refer to their parent curve."""
    full_knots = ([0.0] * (degree + 1)
                  + [i / spans for i in range(1, spans) for _ in range(knot_multiplicity)]
                  + [1.0] * (degree + 1))
    if points is None:
        greville = [sum(full_knots[i + 1:i + degree + 1]) / degree
                    for i in range(spans + degree)]
        points = [[length * s, 0.0, 0.0] for s in greville]
    model = KM.Model()
    part = model.CreateModelPart("TimoshenkoBeam")
    for variable in (KM.DISPLACEMENT, KM.ROTATION, KM.REACTION, KM.REACTION_MOMENT):
        part.AddNodalSolutionStepVariable(variable)
    nodes = KM.NodesVector()
    for i, point in enumerate(points, 1):
        nodes.append(part.CreateNewNode(i, *point))
    # Vary the insertion order to test lookup by DOF variable.
    for a in (5, 1, 3, 0, 4, 2):
        KM.VariableUtils().AddDof(DOFS[a], REACTIONS[a], part)
    for i, node in enumerate(nodes):
        for a, variable in enumerate(DOFS):
            node.GetDof(variable).EquationId = 6 * i + a
    properties = part.GetProperties()[1]
    width = 0.2
    area = width * thickness
    short_side, long_side = sorted((width, thickness))
    torsion_constant = long_side * short_side**3 * (
        1.0 / 3.0 - 0.21 * short_side / long_side * (1.0 - short_side**4 / (12.0 * long_side**4)))
    for variable, value in (
            (KM.YOUNG_MODULUS, 2.1e7), (KM.POISSON_RATIO, 0.3),
            (IGA.CROSS_AREA, area), (IGA.I_N, width * thickness**3 / 12.0),
            (IGA.I_V, thickness * width**3 / 12.0),
            (IGA.I_T, torsion_constant),
            (IGA.TIMOSHENKO_SHEAR_AREA_2, (5.0 / 6.0) * area),
            (IGA.TIMOSHENKO_SHEAR_AREA_3, 0.8 * area)):
        properties.SetValue(variable, value)
    properties.SetValue(IGA.N_0, KM.Vector([0.0, 1.0, 0.0]))
    knots = KM.Vector(full_knots[1:-1])  # Kratos omits the two redundant end knots.
    if weights is None:
        curve = KM.NurbsCurveGeometry3D(nodes, degree, knots)
    else:
        curve = KM.NurbsCurveGeometry3D(nodes, degree, knots, KM.Vector(weights))
    points_1d, weights_1d = np.polynomial.legendre.leggauss(degree + int(full_integration))
    quadrature = []
    for span in range(spans):
        for x, weight in zip(points_1d, weights_1d):
            parameter = (span + 0.5 * (x + 1.0)) / spans
            quadrature.append([parameter, 0.0, 0.0, float(weight / (2.0 * spans))])
    geometries = KM.GeometriesVector()
    # Kratos counts the basis values and first derivatives as two stored orders.
    curve.CreateQuadraturePointGeometries(geometries, 2, quadrature)
    for i in range(len(geometries)):
        part.CreateNewElement("IsogeometricTimoshenkoBeamElement", i + 1, geometries[i], properties)
    part.ProcessInfo[KM.DOMAIN_SIZE] = 3
    part.Check()
    return model, part, curve, nodes, properties


def assemble(part):
    """Assemble the unconstrained tangent matrix and residual from the element contributions."""
    size = 6 * part.NumberOfNodes()
    lhs = np.zeros((size, size))
    rhs = np.zeros(size)
    for element in part.Elements:
        local_lhs, local_rhs = KM.Matrix(), KM.Vector()
        element.CalculateLocalSystem(local_lhs, local_rhs, part.ProcessInfo)
        indices = np.array(element.EquationIdVector(part.ProcessInfo), dtype=int)
        lhs[np.ix_(indices, indices)] += np.array(local_lhs)
        rhs[indices] += np.array(local_rhs)
    return lhs, rhs


def set_values(nodes, values):
    for i, node in enumerate(nodes):
        node.SetSolutionStepValue(KM.DISPLACEMENT, values[6 * i:6 * i + 3])
        node.SetSolutionStepValue(KM.ROTATION, values[6 * i + 3:6 * i + 6])


def rotation_matrix(vector):
    """Evaluate the reference rotation matrix using Rodrigues' formula."""
    angle = np.linalg.norm(vector)
    if angle == 0.0:
        return np.eye(3)
    axis = np.array(vector) / angle
    skew = np.array([[0.0, -axis[2], axis[1]],
                     [axis[2], 0.0, -axis[0]],
                     [-axis[1], axis[0], 0.0]])
    return np.eye(3) + math.sin(angle) * skew + (1.0 - math.cos(angle)) * (skew @ skew)


def static_strategy(part, planar_rotation_axis=-1):
    settings = KM.Parameters('''{
        "relative_tolerance": 1e-10, "absolute_tolerance": 1e-8,
        "max_iteration": 50, "compute_reactions": true,
        "planar_rotation_axis": -1
    }''')
    settings["planar_rotation_axis"].SetInt(planar_rotation_axis)
    solver = IGA.TimoshenkoBeamNewtonRaphsonStrategy(
        part, KM.SkylineLUFactorizationSolver(), settings)
    solver.SetEchoLevel(0)
    solver.Check()
    solver.Initialize()
    return TimoshenkoBeamStepController(solver)


def solve_step(solver):
    return solver.solve_step()


class TestIsogeometricTimoshenkoBeam(KratosUnittest.TestCase):

    def test_six_dofs_and_rigid_modes(self):
        model, part, curve, nodes, properties = create_beam()
        lhs, rhs = assemble(part)
        self.assertEqual(lhs.shape, (24, 24))
        self.assertLess(np.linalg.norm(rhs), 1e-8)
        eigenvalues = np.linalg.eigvalsh(lhs)
        tolerance = max(eigenvalues) * 1e-10
        self.assertEqual(np.count_nonzero(np.abs(eigenvalues) < tolerance), 6)
        self.assertGreater(eigenvalues[6], tolerance)

    def test_axial_torsion_and_both_shear_directions(self):
        model, part, curve, nodes, properties = create_beam()
        lhs, _ = assemble(part)
        young = properties[KM.YOUNG_MODULUS]
        shear = young / (2.0 * (1.0 + properties[KM.POISSON_RATIO]))
        length = 2.0
        expected = {
            0: length / (young * properties[IGA.CROSS_AREA]),
            1: length**3 / (3 * young * properties[IGA.I_V])
               + length / (shear * properties[IGA.TIMOSHENKO_SHEAR_AREA_2]),
            2: length**3 / (3 * young * properties[IGA.I_N])
               + length / (shear * properties[IGA.TIMOSHENKO_SHEAR_AREA_3]),
            3: length / (shear * properties[IGA.I_T]),
        }
        for component, analytical in expected.items():
            load = np.zeros(len(lhs))
            load[-6 + component] = 1.0
            solution = np.linalg.solve(lhs[6:, 6:], load[6:])
            METRICS.setdefault("straight_unit_load_compliance", {})[component] = {
                "computed": float(solution[-6 + component]), "analytical": analytical}
            self.assertAlmostEqual(solution[-6 + component] / analytical, 1.0, delta=1e-9)

    def test_slender_limit_and_quadrature_rank(self):
        # A cubic cantilever exactly contains the linear Timoshenko tip-force solution.
        for thickness in (0.4, 0.04, 0.004):
            for full_integration in (False, True):
                model, part, curve, nodes, properties = create_beam(
                    thickness=thickness, full_integration=full_integration)
                lhs, _ = assemble(part)
                load = np.zeros(len(lhs))
                load[-4] = 1.0
                displacement = np.linalg.solve(lhs[6:, 6:], load[6:])[-4]
                young = properties[KM.YOUNG_MODULUS]
                shear = young / 2.6
                bernoulli = 8.0 / (3.0 * young * properties[IGA.I_N])
                timoshenko = bernoulli + 2.0 / (shear * properties[IGA.TIMOSHENKO_SHEAR_AREA_3])
                METRICS.setdefault("slender_relative_errors", []).append(float(abs(displacement / timoshenko - 1.0)))
                self.assertAlmostEqual(displacement / timoshenko, 1.0, delta=2e-7)

    def test_curved_rational_beam_finite_rigid_motion(self):
        points = [[0.0, 0.0, 0.0], [0.6, 0.2, 0.3], [1.3, -0.3, 0.8], [2.0, 0.5, 1.0]]
        model, part, curve, nodes, properties = create_beam(points=points, weights=[1.0, 0.7, 1.3, 1.0])
        theta = np.array([0.4, -0.35, 0.6])
        rotation = rotation_matrix(theta)
        translation = np.array([0.2, 0.1, -0.3])
        for node, position in zip(nodes, points):
            position = np.array(position)
            node.SetSolutionStepValue(KM.DISPLACEMENT, rotation @ position + translation - position)
            node.SetSolutionStepValue(KM.ROTATION, theta)
        _, rhs = assemble(part)
        METRICS["finite_rigid_motion_residual_norm"] = float(np.linalg.norm(rhs))
        self.assertLess(np.linalg.norm(rhs), 1e-7)
        for element in part.Elements:
            strains = element.CalculateOnIntegrationPoints(IGA.TIMOSHENKO_GENERALIZED_STRAIN, part.ProcessInfo)[0]
            self.assertLess(np.linalg.norm(strains), 2e-14)

    def test_quarter_circle_projected_strains(self):
        model, part, curve, nodes, properties = create_beam(
            degree=2, points=[[1, 0, 0], [1, 1, 0], [0, 1, 0]],
            weights=[1, 1 / math.sqrt(2), 1], full_integration=True)
        properties.SetValue(IGA.N_0, KM.Vector([0., 0., 1.]))
        regions, _ = create_regions(part, curve, [e.Id for e in part.Elements], first_id=4)
        beam, = regions
        beam.Initialize(part.ProcessInfo)
        nodes[1].SetSolutionStepValue(KM.DISPLACEMENT, [0.08, -0.02, 0.12])
        nodes[2].SetSolutionStepValue(KM.DISPLACEMENT, [0.04, 0.07, -0.08])
        nodes[1].SetSolutionStepValue(KM.ROTATION, [0.05, 0.08, -0.12])
        nodes[2].SetSolutionStepValue(KM.ROTATION, [0.11, -0.04, 0.16])
        raw = np.array(beam.CalculateOnIntegrationPoints(IGA.TIMOSHENKO_RAW_GENERALIZED_STRAIN, part.ProcessInfo))
        projected = np.array(beam.CalculateOnIntegrationPoints(IGA.TIMOSHENKO_GENERALIZED_STRAIN, part.ProcessInfo))

        # On this rational quadratic arc, the lower space is linear in t.
        # Weight the least-squares fit by physical arc length at the three Gauss points.
        xi, weights = np.polynomial.legendre.leggauss(3)
        t = (1 + xi) / 2
        ds_dt = math.sqrt(2) / ((1 - t)**2 + math.sqrt(2) * t * (1 - t) + t**2)
        sqrt_weights = np.sqrt(weights * ds_dt / 2)[:, None]
        basis = np.column_stack((np.ones_like(t), t))
        coefficients, *_ = np.linalg.lstsq(basis * sqrt_weights, raw[:, :3] * sqrt_weights, rcond=None)
        expected = basis @ coefficients
        for component in range(3):
            self.assertGreater(np.linalg.norm(expected[:, component] - raw[:, component]), 1e-4)
        np.testing.assert_allclose(projected[:, :3], expected, rtol=1e-12, atol=1e-13)
        np.testing.assert_array_equal(projected[:, 3:], raw[:, 3:])

    def test_quarter_circle_bending_torsion_shear_benchmark(self):
        errors = []
        for spans in (4, 8, 16):
            radius = 2.0
            delta = math.pi / (2.0 * spans)
            points, weights = [], []
            for i in range(2 * spans + 1):
                angle = 0.5 * i * delta
                weight = math.cos(0.5 * delta) if i % 2 else 1.0
                points.append([radius * math.cos(angle) / weight,
                               radius * math.sin(angle) / weight, 0.0])
                weights.append(weight)
            model, part, curve, nodes, properties = create_beam(
                spans=spans, degree=2, points=points, weights=weights, knot_multiplicity=2)
            properties.SetValue(IGA.N_0, KM.Vector([0.0, 0.0, 1.0]))
            lhs, _ = assemble(part)
            force = np.zeros(len(lhs))
            force[-4] = 1.0
            displacement = np.linalg.solve(lhs[6:, 6:], force[6:])[-4]
            young = properties[KM.YOUNG_MODULUS]
            shear = young / 2.6
            # Castigliano integral for a quarter-circle with out-of-plane end force.
            reference = radius**3 * ((3 * math.pi / 4 - 2) / (shear * properties[IGA.I_T])
                                     + math.pi / (4 * young * properties[IGA.I_V]))
            reference += math.pi * radius / (2 * shear * properties[IGA.TIMOSHENKO_SHEAR_AREA_2])
            errors.append(abs(displacement / reference - 1.0))
        METRICS["quarter_circle_relative_errors_4_8_16_spans"] = errors
        self.assertLess(errors[1], errors[0])
        self.assertLess(errors[2], errors[1])
        self.assertLess(errors[2], 0.002)

    def test_consistent_tangent_on_curved_rational_beam(self):
        points = [[0.0, 0.0, 0.0], [0.6, 0.2, 0.3], [1.3, -0.3, 0.8], [2.0, 0.5, 1.0]]
        model, part, curve, nodes, properties = create_beam(points=points, weights=[1.0, 0.7, 1.3, 1.0])
        rng = np.random.default_rng(7301)
        for amplitude in (0.0, 1e-5, 0.04, 0.4):
            values = rng.normal(size=24) * amplitude
            set_values(nodes, values)
            lhs, rhs = assemble(part)
            numerical = np.zeros_like(lhs)
            increment = 2e-6
            for j in range(24):
                positive, negative = values.copy(), values.copy()
                positive[j] += increment
                negative[j] -= increment
                set_values(nodes, positive)
                _, rhs_positive = assemble(part)
                set_values(nodes, negative)
                _, rhs_negative = assemble(part)
                numerical[:, j] = -(rhs_positive - rhs_negative) / (2.0 * increment)
            self.assertLess(np.linalg.norm(lhs - numerical) / np.linalg.norm(lhs), 2e-8)
            METRICS.setdefault("tangent_relative_errors", []).append(float(np.linalg.norm(lhs - numerical) / np.linalg.norm(lhs)))
            self.assertLess(np.linalg.norm(lhs - lhs.T) / np.linalg.norm(lhs), 1e-13)
            set_values(nodes, values)
            part.ProcessInfo[IGA.BUILD_LEVEL] = 1
            material, _ = assemble(part)
            part.ProcessInfo[IGA.BUILD_LEVEL] = 2
            geometric, _ = assemble(part)
            self.assertLess(np.linalg.norm(lhs - material - geometric) / np.linalg.norm(lhs), 1e-13)
            part.ProcessInfo[IGA.BUILD_LEVEL] = 0

    def test_physical_moment_work_and_tangent(self):
        model, part, curve, nodes, properties = create_beam()
        condition = part.CreateNewCondition("TimoshenkoBeamPointMomentCondition3D1N", 1,
                                           [nodes[len(nodes) - 1].Id], properties)
        theta = np.array([0.3, -0.4, 0.2])
        moment = np.array([1.2, 0.3, -0.7])
        condition.SetValue(KM.MOMENT, moment)
        part.Check()
        nodes[len(nodes) - 1].SetSolutionStepValue(KM.ROTATION, theta)
        lhs, rhs = KM.Matrix(), KM.Vector()
        condition.CalculateLocalSystem(lhs, rhs, part.ProcessInfo)
        reference = np.zeros(3)
        numerical_tangent = np.zeros((3, 3))
        increment = 1e-6
        rotation = rotation_matrix(theta)
        for j in range(3):
            step = np.eye(3)[j] * increment
            spin = ((rotation_matrix(theta + step) - rotation_matrix(theta - step))
                    / (2 * increment)) @ rotation.T
            reference[j] = moment @ np.array([spin[2, 1], spin[0, 2], spin[1, 0]])
            nodes[len(nodes) - 1].SetSolutionStepValue(KM.ROTATION, theta + step)
            positive = KM.Vector()
            condition.CalculateRightHandSide(positive, part.ProcessInfo)
            nodes[len(nodes) - 1].SetSolutionStepValue(KM.ROTATION, theta - step)
            negative = KM.Vector()
            condition.CalculateRightHandSide(negative, part.ProcessInfo)
            numerical_tangent[:, j] = -(np.array(positive) - np.array(negative)) / (2 * increment)
        self.assertLess(np.linalg.norm(np.array(rhs) - reference), 1e-9)
        self.assertLess(np.linalg.norm(np.array(lhs) - numerical_tangent), 1e-9)

    def test_move_mesh_does_not_double_count_displacement(self):
        model, part, curve, nodes, properties = create_beam()
        values = np.random.default_rng(19).normal(size=24) * 0.03
        set_values(nodes, values)
        reference_lhs, reference_rhs = assemble(part)
        for node in nodes:
            displacement = node.GetSolutionStepValue(KM.DISPLACEMENT)
            node.X = node.X0 + displacement[0]
            node.Y = node.Y0 + displacement[1]
            node.Z = node.Z0 + displacement[2]
        lhs, rhs = assemble(part)
        self.assertLess(np.linalg.norm(lhs - reference_lhs), 1e-9)
        self.assertLess(np.linalg.norm(rhs - reference_rhs), 1e-9)

    def test_existing_orientation_table_format(self):
        model, part, curve, nodes, properties = create_beam()
        reference, _ = assemble(part)
        table = KM.Matrix(2, 4)
        for i in range(2):
            for j, value in enumerate((float(i), 0.0, 1.0, 0.0)):
                table[i, j] = value
        properties.SetValue(IGA.LOCAL_AXIS_ORIENTATION, table)
        part.Check()
        lhs, _ = assemble(part)
        self.assertLess(np.linalg.norm(lhs - reference), 1e-9)

    def test_native_kratos_finite_bending(self):
        model, part, curve, nodes, properties = create_beam(spans=8)
        for variable in DOFS:
            nodes[0].Fix(variable)
        condition = part.CreateNewCondition("TimoshenkoBeamPointMomentCondition3D1N", 1,
                                           [nodes[len(nodes) - 1].Id], properties)
        condition.SetValue(KM.MOMENT, [0.0, 0.0, 0.0])
        solver = static_strategy(part)
        angle = 1.0
        moment = angle * properties[KM.YOUNG_MODULUS] * properties[IGA.I_V] / 2.0
        for step in range(1, 11):
            part.CloneTimeStep(float(step))
            condition.SetValue(KM.MOMENT, [0.0, 0.0, step * moment / 10.0])
            self.assertTrue(solve_step(solver))
        displacement = np.array(nodes[len(nodes) - 1].GetSolutionStepValue(KM.DISPLACEMENT))
        reference = np.array([2.0 * math.sin(angle) / angle - 2.0,
                              2.0 * (1.0 - math.cos(angle)) / angle, 0.0])
        self.assertLess(np.linalg.norm(displacement - reference), 2e-5)
        METRICS["finite_bending"] = {"computed_tip_displacement": displacement.tolist(),
                                     "analytical_tip_displacement": reference.tolist(),
                                     "accumulated_angle_from_curvature": 2.0 * np.mean([
                                         element.CalculateOnIntegrationPoints(
                                             IGA.TIMOSHENKO_GENERALIZED_STRAIN, part.ProcessInfo)[0][5]
                                         for element in part.Elements])}
        self.assertAlmostEqual(METRICS["finite_bending"]["accumulated_angle_from_curvature"], angle, delta=2e-5)

    def test_second_order_compression_amplifies_deflection(self):
        displacements = []
        for compression in (0.0, 1000.0):
            model, part, curve, nodes, properties = create_beam(spans=8)
            for variable in DOFS:
                nodes[0].Fix(variable)
            load_geometries = KM.GeometriesVector()
            curve.CreateQuadraturePointGeometries(load_geometries, 2, [[1.0, 0.0, 0.0, 1.0]])
            condition = part.CreateNewCondition("LoadCondition", 1, load_geometries[0], properties)
            condition.SetValue(IGA.POINT_LOAD, [0.0, 0.0, 0.0])
            solver = static_strategy(part)
            for step in range(1, 11):
                part.CloneTimeStep(float(step))
                condition.SetValue(IGA.POINT_LOAD, [-compression * step / 10.0, step / 10.0, 0.0])
                self.assertTrue(solve_step(solver))
            displacements.append(nodes[len(nodes) - 1].GetSolutionStepValue(KM.DISPLACEMENT_Y))
        METRICS["compression_amplification"] = {"tip_y_without_compression": displacements[0],
                                               "tip_y_with_compression": displacements[1],
                                               "ratio": displacements[1] / displacements[0]}
        self.assertGreater(displacements[1], 1.2 * displacements[0])
        self.assertLess(displacements[1], 2.0 * displacements[0])

    def test_input_checks_and_static_scope(self):
        model, part, curve, nodes, properties = create_beam()
        properties.SetValue(IGA.TIMOSHENKO_SHEAR_AREA_2, 0.0)
        with self.assertRaisesRegex(RuntimeError, "finite and positive"):
            part.Check()
        properties.SetValue(IGA.TIMOSHENKO_SHEAR_AREA_2, 0.05)
        properties.SetValue(IGA.N_0, KM.Vector([1.0, 0.0, 0.0]))
        with self.assertRaisesRegex(RuntimeError, "parallel"):
            part.Check()
        properties.SetValue(IGA.N_0, KM.Vector([0.0, 1.0, 0.0]))
        nodes[0].SetSolutionStepValue(KM.ROTATION, [math.pi, 0.0, 0.0])
        with self.assertRaisesRegex(RuntimeError, "below pi"):
            part.Check()


if __name__ == "__main__":
    KratosUnittest.main()
