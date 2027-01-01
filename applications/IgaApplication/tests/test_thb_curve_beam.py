import KratosMultiphysics as KM
import KratosMultiphysics.StructuralMechanicsApplication as SMA
import KratosMultiphysics.IgaApplication as IGA
import KratosMultiphysics.KratosUnittest as KratosUnittest
from KratosMultiphysics import python_linear_solver_factory

import numpy as np

# Cantilever of length L along x, clamped at x = 0 and loaded by a point load P at the tip,
# discretized with a cubic 4-span curve (control points at the Greville abscissae). Cubic splines
# contain the exact solutions, so the tip deflection is exact for every refinement:
#   thin beam (Bernoulli):   P L^3 / (3 E I)
#   thick beam (Timoshenko): P L^3 / (3 E I) + P L / (kappa G A)
LENGTH = 10.0
YOUNG_MODULUS = 200000.0
LOAD = 1.0
KNOTS = [0.0, 0.0, 0.0, 0.25, 0.5, 0.75, 1.0, 1.0, 1.0]  # Kratos format
DEGREE = 3
TIP_DEFLECTION = {"BeamThinElement2D": -0.02, "BeamThickElement2D": -0.02012}

# local THB refinement: one level near the clamp or near the tip
REFINEMENT_DOMAINS = [(0.0, 0.5), (0.5, 1.0)]


def _Refine(curve, model_part, method, domain):
    if method == "h":
        curve.AddLevelByHRefinement(1, model_part)
    elif method == "p":
        curve.AddLevelByDegreeElevation(model_part)
    else:
        curve.AddLevelByKRefinement(model_part)
    curve.AddRefinementDomain(1, *domain)
    curve.EliminateInactiveFunctions(model_part)


def _GrevilleAbscissae(knots, degree):
    full_knots = [knots[0]] + knots + [knots[-1]]
    return [sum(full_knots[i + 1:i + degree + 1]) / degree for i in range(len(full_knots) - degree - 1)]


def _SolveCantilever(element_name, method=None, domain=None):
    """Returns the tip deflection of the cantilever, with a NURBS curve (method None) or a THB curve."""
    model = KM.Model()
    model_part = model.CreateModelPart("Model")
    for variable in (KM.DISPLACEMENT, KM.REACTION, SMA.POINT_LOAD, IGA.CROSS_SECTIONAL_ROTATION):
        model_part.AddNodalSolutionStepVariable(variable)

    properties = model_part.GetProperties()[1]
    properties.SetValue(KM.THICKNESS, 1.0)
    properties.SetValue(SMA.CROSS_AREA, 1.0)
    properties.SetValue(KM.YOUNG_MODULUS, YOUNG_MODULUS)
    properties.SetValue(KM.POISSON_RATIO, 0.0)
    properties.SetValue(KM.CONSTITUTIVE_LAW, SMA.BeamConstitutiveLaw())

    nodes = KM.NodesVector()
    for i, abscissa in enumerate(_GrevilleAbscissae(KNOTS, DEGREE)):
        nodes.append(model_part.CreateNewNode(i + 1, LENGTH * abscissa, 0.0, 0.0))
    # the 2D beam elements need curves with a 2D working space
    if method is None:
        curve = KM.NurbsCurveGeometry2D(nodes, DEGREE, KM.Vector(KNOTS))
    else:
        curve = KM.THBCurveGeometry2D(nodes, DEGREE, KM.Vector(KNOTS))
        _Refine(curve, model_part, method, domain)

    quadrature_point_geometries = KM.GeometriesVector()
    curve.CreateQuadraturePointGeometries(quadrature_point_geometries, 3)
    assert all(quadrature_point_geometries[i].WorkingSpaceDimension() == 2 for i in range(len(quadrature_point_geometries)))
    for i in range(len(quadrature_point_geometries)):
        model_part.CreateNewElement(element_name, i + 1, quadrature_point_geometries[i], properties)

    KM.VariableUtils().AddDof(KM.DISPLACEMENT_X, KM.REACTION_X, model_part)
    KM.VariableUtils().AddDof(KM.DISPLACEMENT_Y, KM.REACTION_Y, model_part)
    if element_name == "BeamThickElement2D":
        KM.VariableUtils().AddDof(IGA.CROSS_SECTIONAL_ROTATION, model_part)

    # active control points ordered along the beam (the THB curve renumbers them)
    control_points = sorted([curve[i] for i in range(curve.PointsNumber())], key=lambda node: node.X0)
    clamped, tip = control_points[0], control_points[-1]
    clamped.Fix(KM.DISPLACEMENT_X)
    clamped.Fix(KM.DISPLACEMENT_Y)
    if element_name == "BeamThinElement2D":
        control_points[1].Fix(KM.DISPLACEMENT_Y)  # clamped slope
    else:
        clamped.Fix(IGA.CROSS_SECTIONAL_ROTATION)

    model_part.CreateNewCondition("PointLoadCondition2D1N", 1, [tip.Id], model_part.GetProperties()[2])
    tip.SetSolutionStepValue(SMA.POINT_LOAD_Y, -LOAD)

    model_part.SetBufferSize(1)
    linear_solver = python_linear_solver_factory.ConstructSolver(
        KM.Parameters(r'{"solver_type": "LinearSolversApplication.sparse_lu"}'))
    strategy = KM.ResidualBasedNewtonRaphsonStrategy(
        model_part,
        KM.ResidualBasedIncrementalUpdateStaticScheme(),
        linear_solver,
        KM.ResidualCriteria(1e-8, 1e-7),
        1,      # maximum iterations
        False,  # compute reactions
        False,  # reform dofs at each iteration
        False)  # move mesh
    strategy.SetEchoLevel(0)
    model_part.CloneTimeStep(1.0)
    strategy.Solve()

    return tip.GetSolutionStepValue(KM.DISPLACEMENT_Y)


@KratosUnittest.skipIfApplicationsNotAvailable("LinearSolversApplication")
class TestTHBCurveBeam(KratosUnittest.TestCase):

    def test_thb_curve_rational_arc(self):
        # exact quarter circle of radius 1 (rational quadratic): every refined level has to keep the weights
        for method in "hpk":
            with self.subTest(method):
                model = KM.Model()
                model_part = model.CreateModelPart("Arc")
                nodes = KM.NodesVector()
                for i, (x, y) in enumerate([(1.0, 0.0), (1.0, 1.0), (0.0, 1.0)]):
                    nodes.append(model_part.CreateNewNode(i + 1, x, y, 0.0))
                curve = KM.THBCurveGeometry3D(nodes, 2, KM.Vector([0.0, 0.0, 1.0, 1.0]), KM.Vector([1.0, np.sqrt(0.5), 1.0]))
                _Refine(curve, model_part, method, (0.0, 0.5))
                self.assertEqual(curve.NumberOfLevels(), 2)
                for t in np.linspace(0.0, 1.0, 21):
                    x = curve.GlobalCoordinates(KM.Array3([t, 0.0, 0.0]))
                    self.assertAlmostEqual(np.hypot(x[0], x[1]), 1.0, 12)

    def _CheckCantilever(self, element_name):
        reference = TIP_DEFLECTION[element_name]
        self.assertAlmostEqual(_SolveCantilever(element_name), reference, delta=1e-10 * abs(reference))
        for method in "hpk":
            for domain in REFINEMENT_DOMAINS:
                with self.subTest(method=method, domain=domain):
                    self.assertAlmostEqual(_SolveCantilever(element_name, method, domain), reference, delta=1e-10 * abs(reference))

    def test_thb_curve_thin_beam(self):
        self._CheckCantilever("BeamThinElement2D")

    def test_thb_curve_thick_beam(self):
        self._CheckCantilever("BeamThickElement2D")


if __name__ == '__main__':
    KratosUnittest.main()
