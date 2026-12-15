import math

import numpy as np

import KratosMultiphysics as KM
import KratosMultiphysics.FluidDynamicsApplication as KratosCFD
import KratosMultiphysics.KratosUnittest as KratosUnittest


class TestComputeNodalDotProductOfGradientsProcess(KratosUnittest.TestCase):

    def testTriangles(self):
        self._check_products(2)

    def testTetrahedra(self):
        self._check_products(3)

    def _check_products(self, dim):
        model = KM.Model()
        mp = model.CreateModelPart("domain")
        mp.ProcessInfo[KM.DOMAIN_SIZE] = dim
        for var in (KM.TEMPERATURE, KM.PRESSURE, KM.VELOCITY, KM.ACCELERATION):
            mp.AddNodalSolutionStepVariable(var)

        # Two simplices with different measures and a shared face.
        points = np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0], [-2, 0, 0], [0, 0, 1]], float)
        cells = [[0, 1, 2], [0, 2, 3]]
        if dim == 3:
            cells = [cell + [4] for cell in cells]
        else:
            points = points[:4]

        local = list(range(len(points)))
        if KM.IsDistributedRun():
            import KratosMultiphysics.mpi as MPI
            mp.AddNodalSolutionStepVariable(KM.PARTITION_INDEX)
            comm = KM.ParallelEnvironment.GetDefaultDataCommunicator()
            MPI.ModelPartCommunicatorUtilities.SetMPICommunicator(mp, comm)
            if comm.Size() != 2:
                self.skipTest("The distributed mesh requires two MPI ranks.")
            local = sorted(cells[comm.Rank()])

        data = np.random.default_rng(dim).normal(size=(len(points), 8))
        for i in local:
            node = mp.CreateNewNode(i + 1, *points[i])
            if KM.IsDistributedRun():
                node.SetSolutionStepValue(KM.PARTITION_INDEX, int(i in (2, 3)))
            node.SetSolutionStepValue(KM.TEMPERATURE, data[i, 0])
            node.SetValue(KM.FUNCTIONAL_DERIVATIVE_TRANSPORT_SCALAR, data[i, 0])
            node.SetSolutionStepValue(KM.PRESSURE, data[i, 1])
            node.SetSolutionStepValue(KM.VELOCITY, data[i, 2:5].tolist())
            node.SetSolutionStepValue(KM.ACCELERATION, data[i, 5:8].tolist())

        prop = mp.CreateNewProperties(0)
        expected = np.zeros((len(points), 7))
        expected_products = np.zeros((len(points), 6))
        # Barycentric coordinates of the equal-weight second-order simplex rule.
        # Kratos tabulates the tetrahedron abscissae to eight decimal places.
        off_diagonal = 1.0 / 6.0 if dim == 2 else 0.13819660
        N = np.full((dim + 1, dim + 1), off_diagonal)
        np.fill_diagonal(N, 1.0 - dim * off_diagonal)
        for j, cell in enumerate(cells):
            if not KM.IsDistributedRun() or comm.Rank() == j:
                mp.CreateNewElement(f"Element{dim}D{dim+1}N", j + 1, [i + 1 for i in cell], prop)

            # Recover affine gradients directly from nodal increments.
            jac = points[cell[1:], :dim] - points[cell[0], :dim]
            weight = np.linalg.det(jac) / math.factorial(dim + 1)
            grad = np.linalg.solve(jac, data[cell[1:]] - data[cell[0]]).T
            g, h = grad[2:2+dim], grad[5:5+dim]
            expected[cell] += weight * np.array([
                1., grad[0] @ grad[1], grad[0] @ grad[0],
                (g * h).sum(), (g * h.T).sum(),
                (((g + g.T) / 2)**2).sum(), (((g - g.T) / 2)**2).sum()])

            fields = N @ data[cell]
            velocity = fields[:, 2:2+dim]
            acceleration = fields[:, 5:5+dim]
            products = np.column_stack([
                fields[:, 0] * fields[:, 1], fields[:, 0]**2,
                (velocity * acceleration).sum(axis=1), (velocity**2).sum(axis=1),
                fields[:, 0] * (velocity @ grad[0]), fields[:, 0] * (velocity @ grad[1])])
            expected_products[cell] += weight * (N.T @ products)
        expected[:, 1:] /= expected[:, :1]
        expected_products /= expected[:, :1]
        if KM.IsDistributedRun():
            MPI.ParallelFillCommunicator(mp, comm).Execute()

        result = KratosCFD.DOT_PRODUCT_OF_GRADIENTS
        registered = KM.KratosGlobals.GetVariable("DOT_PRODUCT_OF_GRADIENTS")

        def read(variable):
            return np.asarray(KM.VariableUtils().GetValuesVector(mp.Nodes, variable)).copy()

        def product(left, right, **options):
            KratosCFD.ComputeNodalDotProductOfGradientsProcess(
                mp, left, right, result, KM.NODAL_AREA, **options).Execute()
            return read(registered)

        u = [KM.VELOCITY_X, KM.VELOCITY_Y, KM.VELOCITY_Z][:dim]
        v = [KM.ACCELERATION_X, KM.ACCELERATION_Y, KM.ACCELERATION_Z][:dim]
        direct = product(u, u)
        transposed = product(u, u, transpose_second_factor=True)
        actual = np.column_stack([
            read(KM.NODAL_AREA), product(KM.TEMPERATURE, KM.PRESSURE),
            product(KM.TEMPERATURE, KM.TEMPERATURE), product(u, v), product(u, v, transpose_second_factor=True),
            (direct + transposed) / 2, (direct - transposed) / 2])
        np.testing.assert_allclose(actual, expected[local], rtol=1e-12, atol=1e-12)
        mixed = product(KM.FUNCTIONAL_DERIVATIVE_TRANSPORT_SCALAR, KM.PRESSURE, first_factor_is_non_historical=True)
        np.testing.assert_allclose(mixed, expected[local, 1], rtol=1e-12, atol=1e-12)

        def field_product(left, right):
            KratosCFD.ComputeNodalDotProductProcess(
                mp, left, right, KratosCFD.DOT_PRODUCT, KM.NODAL_AREA).Execute()
            return read(KratosCFD.DOT_PRODUCT)

        def scalar_vector_gradient_product(gradient_scalar):
            KratosCFD.ComputeNodalScalarTimesVectorDotGradientProcess(
                mp, KM.TEMPERATURE, KM.VELOCITY, gradient_scalar, KratosCFD.DOT_PRODUCT, KM.NODAL_AREA).Execute()
            return read(KratosCFD.DOT_PRODUCT)

        actual_products = np.column_stack([
            field_product(KM.TEMPERATURE, KM.PRESSURE), field_product(KM.TEMPERATURE, KM.TEMPERATURE),
            field_product(KM.VELOCITY, KM.ACCELERATION), field_product(KM.VELOCITY, KM.VELOCITY),
            scalar_vector_gradient_product(KM.TEMPERATURE), scalar_vector_gradient_product(KM.PRESSURE)])
        np.testing.assert_allclose(actual_products, expected_products[local], rtol=1e-12, atol=1e-12)
        np.testing.assert_allclose(read(KM.NODAL_AREA), expected[local, 0], rtol=1e-12, atol=1e-12)


if __name__ == "__main__":
    KratosUnittest.main()
