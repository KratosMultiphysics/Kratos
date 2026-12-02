"""Semilinear elliptic control problem with total variation (H. Antil, arXiv:2609.27348, Sections 6-7).

    min_z 1/2 ||u(z) - u_d||^2 + alpha/2 ||z||^2 + beta TV(z),   -Lap u + u^3 = z in (0,1)^2,  u = 0 on the boundary.

P0 analogue of the paper's benchmark: the control z is element-wise (MaterialPropertiesControl on HEAT_FLUX),
the state and adjoint are P1, and TV is the two-point face-jump total variation. The state equation is
solved by damped Newton with a positive 7-point rule exact up to degree 5 (as in Section 7).
"""
import math
import time
import numpy

import KratosMultiphysics as Kratos
import KratosMultiphysics.OptimizationApplication as KratosOA
import KratosMultiphysics.KratosUnittest as kratos_unittest
from KratosMultiphysics.OptimizationApplication.responses.response_function import ResponseFunction
from KratosMultiphysics.OptimizationApplication.utilities.optimization_problem import OptimizationProblem
from KratosMultiphysics.OptimizationApplication.utilities.component_data_view import ComponentDataView
from KratosMultiphysics.OptimizationApplication.controls.material.material_properties_control import MaterialPropertiesControl

try:
    import scipy.sparse
    import scipy.sparse.linalg
    from KratosMultiphysics.OptimizationApplication.algorithms.algorithm_proximal_trust_region import AlgorithmProximalTrustRegion
    scipy_available = True
except ImportError:
    scipy_available = False

# Dunavant 7-point rule (degree 5) in barycentric coordinates, weights normalized to sum one
_A1, _B1, _A2, _B2 = 0.059715871789770, 0.470142064105115, 0.797426985353087, 0.101286507323456
QUADRATURE_POINTS = numpy.array([[1.0 / 3.0, 1.0 / 3.0, 1.0 / 3.0],
                                 [_A1, _B1, _B1], [_B1, _A1, _B1], [_B1, _B1, _A1],
                                 [_A2, _B2, _B2], [_B2, _A2, _B2], [_B2, _B2, _A2]])
QUADRATURE_WEIGHTS = numpy.array([0.225] + [0.132394152788506] * 3 + [0.125939180544827] * 3)


class SemilinearPoissonState:
    """P1 discretization of -Lap u + u^3 = z with u = 0 on the boundary of (0,1)^2 on the elements of a model part."""
    def __init__(self, model_part: Kratos.ModelPart) -> None:
        connectivity_ta = Kratos.TensorAdaptors.ConnectivityIdsTensorAdaptor(model_part.Elements)
        connectivity_ta.CollectData()
        node_ids = numpy.array([node.Id for node in model_part.Nodes])
        coordinates = numpy.array([[node.X, node.Y] for node in model_part.Nodes])
        self.connectivity = numpy.searchsorted(node_ids, numpy.asarray(connectivity_ta.data, dtype=numpy.int64))
        self.number_of_nodes = node_ids.size

        x = coordinates[self.connectivity]                                   # (elements, 3, 2)
        jacobian = numpy.stack([x[:, 1] - x[:, 0], x[:, 2] - x[:, 0]], axis=2)  # columns: edge vectors
        determinant = numpy.linalg.det(jacobian)
        self.areas = 0.5 * numpy.abs(determinant)
        reference_gradients = numpy.array([[-1.0, -1.0], [1.0, 0.0], [0.0, 1.0]])
        self.gradients = numpy.einsum("ia,eab->eib", reference_gradients, numpy.linalg.inv(jacobian))   # dN_i/dx

        local_stiffness = numpy.einsum("e,eia,eja->eij", self.areas, self.gradients, self.gradients)
        self.stiffness = self.__Assemble(local_stiffness)
        boundary = numpy.any((numpy.abs(coordinates) < 1e-12) | (numpy.abs(coordinates - 1.0) < 1e-12), axis=1)
        self.interior = numpy.flatnonzero(~boundary)
        self.stiffness_lu = scipy.sparse.linalg.splu(self.stiffness[self.interior][:, self.interior].tocsc())

        quadrature_x = numpy.einsum("qi,eia->eqa", QUADRATURE_POINTS, x)
        self.target = numpy.sin(2.0 * math.pi * quadrature_x[:, :, 0]) * numpy.sin(2.0 * math.pi * quadrature_x[:, :, 1])
        self.quadrature_weights = self.areas[:, None] * QUADRATURE_WEIGHTS[None, :]   # (elements, points)

        self.u = numpy.zeros(self.number_of_nodes)
        self.jacobian_lu = None
        self.newton_corrections = 0

    def __Assemble(self, local: numpy.ndarray) -> scipy.sparse.csr_matrix:
        rows = numpy.repeat(self.connectivity, 3, axis=1).ravel()
        cols = numpy.tile(self.connectivity, (1, 3)).ravel()
        return scipy.sparse.csr_matrix((local.ravel(), (rows, cols)), shape=(self.number_of_nodes, self.number_of_nodes))

    def __AssembleVector(self, local: numpy.ndarray) -> numpy.ndarray:
        return numpy.bincount(self.connectivity.ravel(), weights=local.ravel(), minlength=self.number_of_nodes)

    def QuadratureValues(self, nodal: numpy.ndarray) -> numpy.ndarray:
        return nodal[self.connectivity] @ QUADRATURE_POINTS.T                # (elements, points)

    def __Residual(self, u: numpy.ndarray, load: numpy.ndarray) -> numpy.ndarray:
        cubic = self.__AssembleVector(numpy.einsum("eq,qi->ei", self.quadrature_weights * self.QuadratureValues(u) ** 3, QUADRATURE_POINTS))
        return (self.stiffness @ u + cubic - load)[self.interior]

    def __DualNorm(self, residual: numpy.ndarray) -> float:
        # residual in V_h^* with the norm ||grad .||_L2 on V_h
        return math.sqrt(max(float(numpy.dot(residual, self.stiffness_lu.solve(residual))), 0.0))

    def __FactorizeJacobian(self, u: numpy.ndarray) -> None:
        weights = 3.0 * self.quadrature_weights * self.QuadratureValues(u) ** 2
        local = numpy.einsum("eq,qi,qj->eij", weights, QUADRATURE_POINTS, QUADRATURE_POINTS)
        jacobian = self.stiffness + self.__Assemble(local)
        self.jacobian_lu = scipy.sparse.linalg.splu(jacobian[self.interior][:, self.interior].tocsc())

    def Solve(self, z: numpy.ndarray) -> numpy.ndarray:
        """Damped Newton from the previous state; the Jacobian at the solution is kept for the adjoint."""
        load = self.__AssembleVector(numpy.repeat((z * self.areas / 3.0)[:, None], 3, axis=1))
        tolerance = 1e-12 + 2e-13 * max(1.0, self.__DualNorm(load[self.interior]))
        u = self.u.copy()
        residual = self.__Residual(u, load)
        norm = self.__DualNorm(residual)
        for _ in range(100):
            if norm <= tolerance:
                break
            self.__FactorizeJacobian(u)
            correction = numpy.zeros_like(u)
            correction[self.interior] = self.jacobian_lu.solve(-residual)
            step = 1.0
            while True:
                trial = u + step * correction
                trial_residual = self.__Residual(trial, load)
                trial_norm = self.__DualNorm(trial_residual)
                if trial_norm < norm or step < 1e-10:
                    break
                step *= 0.5
            u, residual, norm = trial, trial_residual, trial_norm
            self.newton_corrections += 1
        else:
            raise RuntimeError(f"Newton did not converge [ residual = {norm}, tolerance = {tolerance} ].")
        self.u = u
        self.__FactorizeJacobian(u)
        return u

    def Adjoint(self) -> numpy.ndarray:
        """J(u) lambda = M_Q (u - u_d) with lambda = 0 on the boundary (J is symmetric)."""
        rhs = self.__AssembleVector(numpy.einsum("eq,qi->ei", self.quadrature_weights * (self.QuadratureValues(self.u) - self.target), QUADRATURE_POINTS))
        adjoint = numpy.zeros(self.number_of_nodes)
        adjoint[self.interior] = self.jacobian_lu.solve(rhs[self.interior])
        return adjoint

    def TrackingValue(self) -> float:
        return 0.5 * float(numpy.sum(self.quadrature_weights * (self.QuadratureValues(self.u) - self.target) ** 2))


class SemilinearPoissonTrackingResponse(ResponseFunction):
    """f(z) = 1/2 Q((u(z) - u_d)^2) + alpha/2 ||z||_L2^2 for the element-wise control z = Properties[variable]."""
    def __init__(self, name: str, model_part: Kratos.ModelPart, variable: Kratos.DoubleVariable, alpha: float) -> None:
        super().__init__(name)
        self.model_part = model_part
        self.variable = variable
        self.alpha = alpha
        self.state = SemilinearPoissonState(model_part)

    def GetImplementedPhysicalKratosVariables(self) -> 'list[Kratos.DoubleVariable]':
        return [self.variable]

    def GetInfluencingModelPart(self) -> Kratos.ModelPart:
        return self.model_part

    def Initialize(self) -> None:
        pass

    def Check(self) -> None:
        pass

    def Finalize(self) -> None:
        pass

    def __Control(self) -> numpy.ndarray:
        ta = KratosOA.TensorAdaptors.PropertiesVariableTensorAdaptor(self.model_part.Elements, self.variable)
        ta.CollectData()
        return numpy.array(ta.data, dtype=numpy.float64)

    def CalculateValue(self) -> float:
        z = self.__Control()
        self.state.Solve(z)
        return self.state.TrackingValue() + 0.5 * self.alpha * float(numpy.dot(self.state.areas, z * z))

    def CalculateGradient(self, physical_variable_gradient_map: 'dict[Kratos.DoubleVariable, Kratos.TensorAdaptors.DoubleCombinedTensorAdaptor]') -> None:
        z = self.__Control()
        adjoint = self.state.Adjoint()
        gradient = self.state.areas * (adjoint[self.state.connectivity].mean(axis=1) + self.alpha * z)
        for physical_variable, cta in physical_variable_gradient_map.items():
            if physical_variable != self.variable:
                raise RuntimeError(f"Unsupported sensitivity w.r.t. {physical_variable.Name()} requested.")
            for ta in cta.GetTensorAdaptors():
                ta.data[:] = gradient
            Kratos.TensorAdaptors.DoubleCombinedTensorAdaptor(cta, perform_collect_data_recursively=False, copy=False).CollectData()


class ProjectedCurvatureModel:
    """Projected curvature model B^proj of (7.4)-(7.5), a "custom" model of the proximal trust-region algorithm.

    (B d, e)_W = alpha (d, e)_L2 + Q(omega (Pi v_d)(Pi v_e)) with omega = (1 - 6 u lambda)_+ at the quadrature
    points, v_d the linearized state and Pi the Q(omega . .)-orthogonal projection onto the interpolants of
    sin(i pi x) sin(j pi y), 1 <= i, j <= p. With c_j(d) = Q(omega v_d theta_j) = psi_j . b(d), J psi_j = Q_omega theta_j,
    the coordinate matrix is H = alpha diag|K| + P P^T, P_Kj = |K| mean(psi_j on K): diagonal plus rank <= p^2.
    """
    def __init__(self, response: SemilinearPoissonTrackingResponse, number_of_modes: int = 5) -> None:
        self.response = response
        self.state = response.state
        nodes = response.model_part.Nodes
        coordinates = numpy.array([[node.X, node.Y] for node in nodes])
        frequencies = numpy.arange(1, number_of_modes + 1) * math.pi
        sin_x = numpy.sin(numpy.outer(coordinates[:, 0], frequencies))
        sin_y = numpy.sin(numpy.outer(coordinates[:, 1], frequencies))
        self.candidates = numpy.einsum("ni,nj->nij", sin_x, sin_y).reshape(coordinates.shape[0], -1)   # nodal interpolants
        self.P = numpy.zeros((self.state.areas.size, 0))
        self.bounds = (0.0, 0.0)

    def Initialize(self, metric, regularizer) -> None:
        self.metric = metric

    def HasCurvature(self) -> bool:
        return True

    def Update(self, s: numpy.ndarray, dy: numpy.ndarray) -> bool:
        return False

    def NewIterate(self, w: numpy.ndarray, gradient: numpy.ndarray) -> None:
        state = self.state
        omega = numpy.maximum(1.0 - 6.0 * state.QuadratureValues(state.u) * state.QuadratureValues(state.Adjoint()), 0.0)
        weights = state.quadrature_weights * omega                                        # (elements, points)
        values = numpy.einsum("qi,eia->eqa", QUADRATURE_POINTS, self.candidates[state.connectivity])
        gram = numpy.einsum("eq,eqa,eqb->ab", weights, values, values)
        eigenvalues, eigenvectors = numpy.linalg.eigh(0.5 * (gram + gram.T))
        keep = eigenvalues > 1e-12 * max(eigenvalues.max(), 0.0) if eigenvalues.max() > 0.0 else numpy.zeros(eigenvalues.size, dtype=bool)
        basis = eigenvectors[:, keep] / numpy.sqrt(eigenvalues[keep])                      # Q(omega theta_i theta_j) = delta_ij
        weighted_theta = numpy.einsum("eq,eqa,ab,qi->eib", weights, values, basis, QUADRATURE_POINTS)
        rhs = numpy.zeros((state.number_of_nodes, basis.shape[1]))
        for j in range(basis.shape[1]):
            rhs[:, j] = numpy.bincount(state.connectivity.ravel(), weights=weighted_theta[:, :, j].ravel(), minlength=state.number_of_nodes)
        psi = numpy.zeros_like(rhs)
        if basis.shape[1] > 0:
            psi[state.interior] = state.jacobian_lu.solve(numpy.ascontiguousarray(rhs[state.interior]))
        self.P = state.areas[:, None] * psi[state.connectivity].mean(axis=1)
        # ||B||_W <= alpha + lambda_max(P^T M^{-1} P) because diag|K| <= M for the lumped and h1 metrics
        alpha = self.response.alpha
        low_rank = numpy.linalg.eigvalsh(self.P.T @ self.metric.Solve(self.P)).max() if self.P.shape[1] > 0 else 0.0
        self.bounds = (alpha, alpha + float(low_rank))   # lambda_min is an estimate, used to start the ADMM penalty

    def NormBounds(self) -> 'tuple[float, float]':
        return self.bounds

    def ApplyH(self, v: numpy.ndarray) -> numpy.ndarray:
        scale = self.response.alpha * self.state.areas
        return (scale.reshape((-1,) + (1,) * (v.ndim - 1)) * v) + self.P @ (self.P.T @ v)

    def GetRepresentation(self):
        import KratosMultiphysics.OptimizationApplication.algorithms.proximal_trust_region_math as ptr
        return ptr.ModelRepresentation(scipy.sparse.diags(self.response.alpha * self.state.areas), self.P, numpy.eye(self.P.shape[1]))


def CreateUnitSquareModelPart(model: Kratos.Model, n: int) -> Kratos.ModelPart:
    """n x n squares, each split along its south-west/north-east diagonal."""
    model_part = model.CreateModelPart("plate")
    model_part.ProcessInfo[Kratos.DOMAIN_SIZE] = 2
    node_id = lambda i, j: j * (n + 1) + i + 1
    for j in range(n + 1):
        for i in range(n + 1):
            model_part.CreateNewNode(node_id(i, j), i / n, j / n, 0.0)
    properties = model_part.CreateNewProperties(1)
    properties[Kratos.HEAT_FLUX] = 0.0
    element_id = 1
    for j in range(n):
        for i in range(n):
            a, b, c, d = node_id(i, j), node_id(i + 1, j), node_id(i + 1, j + 1), node_id(i, j + 1)
            model_part.CreateNewElement("Element2D3N", element_id, [a, b, c], properties)
            model_part.CreateNewElement("Element2D3N", element_id + 1, [a, c, d], properties)
            element_id += 2
    return model_part


class AlgorithmDataRecorder(Kratos.OutputProcess):
    def __init__(self, optimization_problem: OptimizationProblem) -> None:
        super().__init__()
        self.optimization_problem = optimization_problem
        self.history: 'list[dict]' = []

    def IsOutputStep(self) -> bool:
        return True

    def PrintOutput(self) -> None:
        data = ComponentDataView("algorithm", self.optimization_problem).GetBufferedData()
        self.history.append({key: value for key, value in data.GetMap().items() if isinstance(value, (int, float))})


# Section 7.1, (7.1) and (7.3); h1 with length scale one is the full H1 metric (6.3)
DEFAULT_SETTINGS = {"alpha": 1e-6, "beta": 1e-4, "stationarity_tolerance": 1e-6, "model": "custom", "modes": 5, "metric": "h1", "length_scale": 1.0, "max_iter": 500}


def RunSemilinearBenchmark(n: int, **overrides) -> dict:
    settings = dict(DEFAULT_SETTINGS, **overrides)
    model = Kratos.Model()
    model_part = CreateUnitSquareModelPart(model, n)
    control = MaterialPropertiesControl("control", model, Kratos.Parameters("""{"model_part_names": ["plate"], "control_variable_name": "HEAT_FLUX"}"""))
    control.Initialize()
    response = SemilinearPoissonTrackingResponse("semilinear", model_part, Kratos.HEAT_FLUX, settings["alpha"])

    optimization_problem = OptimizationProblem()
    optimization_problem.AddComponent(control)
    optimization_problem.AddComponent(response)
    optimization_problem.AddProcessType("output_processes")
    recorder = AlgorithmDataRecorder(optimization_problem)
    optimization_problem.AddProcess("output_processes", recorder)

    parameters = Kratos.Parameters("""{
        "type"     : "algorithm_proximal_trust_region",
        "objective": { "response_expression": "semilinear", "type": "minimization", "scaling": 1.0 },
        "controls" : ["control"],
        "settings" : {
            "stationarity_tolerance": """ + repr(settings["stationarity_tolerance"]) + """,
            "tau"                   : 1.0,
            "sigma"                 : 0.5,
            "zeta"                  : 0.5,
            "control_settings": [{
                "control_name"    : "control",
                "model_part_names": ["plate"],
                "metric"          : { "type": \"""" + settings["metric"] + """\", "length_scale": """ + repr(settings["length_scale"]) + """ },
                "regularizer"     : { "type": "total_variation", "weight": """ + repr(settings["beta"]) + """ }
            }],
            "trust_region" : { "initial_radius": 1e3, "max_radius": 1e3, "eta_1": 0.1, "eta_2": 0.75, "gamma_c": 0.5, "gamma_e": 2.0 },
            "model"        : { "type": \"""" + settings["model"] + """\" },
            "conv_settings": { "max_iter": """ + str(settings["max_iter"]) + """ }
        }
    }""")
    algorithm = AlgorithmProximalTrustRegion(model, parameters, optimization_problem)
    if settings["model"] == "custom":
        algorithm.SetModel(ProjectedCurvatureModel(response, settings["modes"]))
    start = time.perf_counter()
    algorithm.Initialize()
    algorithm.Check()
    converged = algorithm.Solve()
    algorithm.Finalize()
    elapsed = time.perf_counter() - start

    history = recorder.history
    return {
        "n": n,
        "control_dofs": model_part.NumberOfElements(),
        "converged": converged,
        "accepted": len(history) - 1,
        "outer_trials": history[-1]["cumulative_trials"],
        "dual": sum(h["dual_iterations"] + h["stationarity_dual_iterations"] for h in history),
        "model_dual": sum(h["model_step_iterations"] for h in history),
        "model_steps": sum(h["model_step_used"] for h in history),
        "newton": response.state.newton_corrections,
        "time": elapsed,
        "stationarity_bound": history[-1]["stationarity_bound"],
        "total_values": [h["total_value"] for h in history],
        "stationarity_history": [h["stationarity_bound"] for h in history],
        "connectivity": response.state.connectivity,
        "coordinates": numpy.array([[node.X, node.Y] for node in model_part.Nodes]),
        "control": numpy.array(algorithm.GetCurrentControlField().data),
        "state": response.state.u.copy(),
        "model_part": model_part,
        "model": model
    }


@kratos_unittest.skipIf(not scipy_available, "scipy is not available")
class TestProximalTrustRegionSemilinearBenchmark(kratos_unittest.TestCase):
    def test_StateAndGradient(self):
        # finite-difference check of the reduced gradient and the Newton solver
        model = Kratos.Model()
        model_part = CreateUnitSquareModelPart(model, 6)
        control = MaterialPropertiesControl("control", model, Kratos.Parameters("""{"model_part_names": ["plate"], "control_variable_name": "HEAT_FLUX"}"""))
        control.Initialize()
        response = SemilinearPoissonTrackingResponse("semilinear", model_part, Kratos.HEAT_FLUX, 1e-2)
        z_ta = KratosOA.TensorAdaptors.PropertiesVariableTensorAdaptor(model_part.Elements, Kratos.HEAT_FLUX)
        z0 = 30.0 * numpy.sin(numpy.arange(model_part.NumberOfElements()))
        z_ta.data[:] = z0
        z_ta.StoreData()
        value = response.CalculateValue()
        gradient_cta = Kratos.TensorAdaptors.DoubleCombinedTensorAdaptor([control.GetEmptyField()])
        response.CalculateGradient({Kratos.HEAT_FLUX: gradient_cta})
        gradient = numpy.array(gradient_cta.data)
        for k in [0, 17, 40]:
            h = 1e-5
            z_ta.data[:] = z0
            z_ta.data[k] += h
            z_ta.StoreData()
            self.assertAlmostEqual((response.CalculateValue() - value) / h, gradient[k], delta=1e-6 * max(1.0, abs(gradient[k])) + 1e-9)

    def test_MeshIndependentOuterIterations(self):
        results = [RunSemilinearBenchmark(n) for n in [8, 16]]
        for result in results:
            self.assertTrue(result["converged"])
            self.assertLessEqual(result["stationarity_bound"], DEFAULT_SETTINGS["stationarity_tolerance"])
            total_values = result["total_values"]
            self.assertTrue(all(b <= a + 1e-14 for a, b in zip(total_values[:-1], total_values[1:])))
        self.assertLessEqual(abs(results[0]["outer_trials"] - results[1]["outer_trials"]), 0.5 * results[0]["outer_trials"])


if __name__ == "__main__":
    kratos_unittest.main()
