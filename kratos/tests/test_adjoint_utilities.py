import KratosMultiphysics as KM
import KratosMultiphysics.KratosUnittest as KratosUnittest


class TestAdjointUtilities(KratosUnittest.TestCase):
    def setUp(self):
        self.model = KM.Model()
        self.model_part = self.model.CreateModelPart("Main")

    def test_AddAdjointVariables(self):
        for variable in (KM.PRESSURE, KM.DISPLACEMENT, KM.DENSITY):
            self.model_part.AddNodalSolutionStepVariable(variable)

        KM.AdjointUtils.AddAdjointVariables(self.model_part)
        KM.AdjointUtils.AddAdjointVariables(self.model_part)

        for variable in (KM.PRESSURE, KM.DISPLACEMENT, KM.DENSITY,
                         KM.ADJOINT_PRESSURE, KM.ADJOINT_DISPLACEMENT):
            self.assertTrue(self.model_part.HasNodalSolutionStepVariable(variable))
        self.assertFalse(self.model_part.HasNodalSolutionStepVariable(KM.ADJOINT_VELOCITY))

    def test_AddAdjointVariablesRejectsNodes(self):
        self.model_part.AddNodalSolutionStepVariable(KM.PRESSURE)
        self.model_part.CreateNewNode(1, 0.0, 0.0, 0.0)

        with self.assertRaisesRegex(RuntimeError, 'model part "Main" needs to be empty'):
            KM.AdjointUtils.AddAdjointVariables(self.model_part)
        self.assertFalse(self.model_part.HasNodalSolutionStepVariable(KM.ADJOINT_PRESSURE))

    def test_AddAdjointDofs(self):
        for variable in (KM.PRESSURE, KM.DISPLACEMENT):
            self.model_part.AddNodalSolutionStepVariable(variable)
        KM.AdjointUtils.AddAdjointVariables(self.model_part)

        first = self.model_part.CreateNewNode(1, 0.0, 0.0, 0.0)
        second = self.model_part.CreateNewNode(2, 1.0, 0.0, 0.0)
        first.AddDof(KM.PRESSURE)
        first.AddDof(KM.DISPLACEMENT_X)
        second.AddDof(KM.DISPLACEMENT_Y)

        KM.AdjointUtils.AddAdjointDofs(self.model_part)

        for node, present, absent in (
            (first, (KM.PRESSURE, KM.DISPLACEMENT_X, KM.ADJOINT_PRESSURE, KM.ADJOINT_DISPLACEMENT_X),
             (KM.ADJOINT_DISPLACEMENT_Y, KM.ADJOINT_DISPLACEMENT_Z)),
            (second, (KM.DISPLACEMENT_Y, KM.ADJOINT_DISPLACEMENT_Y),
             (KM.ADJOINT_PRESSURE, KM.ADJOINT_DISPLACEMENT_X, KM.ADJOINT_DISPLACEMENT_Z)),
        ):
            for variable in present:
                self.assertTrue(node.HasDofFor(variable))
            for variable in absent:
                self.assertFalse(node.HasDofFor(variable))

    def test_AddAdjointDofsRejectsUnmappedDof(self):
        self.model_part.AddNodalSolutionStepVariable(KM.DENSITY)
        node = self.model_part.CreateNewNode(1, 0.0, 0.0, 0.0)
        node.AddDof(KM.DENSITY)

        with self.assertRaisesRegex(RuntimeError, 'Adjoint variable for Variable "DENSITY" was not assigned'):
            KM.AdjointUtils.AddAdjointDofs(self.model_part)

    def test_ApplyAdjointFixities(self):
        for variable in (KM.PRESSURE, KM.DISPLACEMENT, KM.DENSITY):
            self.model_part.AddNodalSolutionStepVariable(variable)
        KM.AdjointUtils.AddAdjointVariables(self.model_part)
        first = self.model_part.CreateNewNode(1, 0.0, 0.0, 0.0)
        second = self.model_part.CreateNewNode(2, 1.0, 0.0, 0.0)
        for node in (first, second):
            node.AddDof(KM.PRESSURE)
            node.AddDof(KM.DISPLACEMENT_X)
            node.AddDof(KM.ADJOINT_PRESSURE)
            node.AddDof(KM.ADJOINT_DISPLACEMENT_X)
        first.AddDof(KM.DENSITY)
        first.Fix(KM.DENSITY)

        first.Fix(KM.PRESSURE)
        first.Fix(KM.ADJOINT_DISPLACEMENT_X)
        second.Fix(KM.DISPLACEMENT_X)
        second.Fix(KM.ADJOINT_PRESSURE)
        KM.AdjointUtils.ApplyAdjointFixities(self.model_part)

        for node in (first, second):
            for primal, adjoint in ((KM.PRESSURE, KM.ADJOINT_PRESSURE),
                                    (KM.DISPLACEMENT_X, KM.ADJOINT_DISPLACEMENT_X)):
                self.assertEqual(node.IsFixed(primal), node.IsFixed(adjoint))
        self.assertTrue(first.IsFixed(KM.DENSITY))

        first.Free(KM.PRESSURE)
        first.Fix(KM.DISPLACEMENT_X)
        second.Fix(KM.PRESSURE)
        second.Free(KM.DISPLACEMENT_X)
        KM.AdjointUtils.ApplyAdjointFixities(self.model_part)

        self.assertFalse(first.IsFixed(KM.ADJOINT_PRESSURE))
        self.assertTrue(first.IsFixed(KM.ADJOINT_DISPLACEMENT_X))
        self.assertTrue(second.IsFixed(KM.ADJOINT_PRESSURE))
        self.assertFalse(second.IsFixed(KM.ADJOINT_DISPLACEMENT_X))
        self.assertTrue(first.IsFixed(KM.DENSITY))


if __name__ == "__main__":
    KratosUnittest.main()
