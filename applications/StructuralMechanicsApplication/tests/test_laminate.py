"""Tests for the laminate section (material, ply, laminate). Ply reference values from Datoo, Mechanics of Fibrous Composites."""
import numpy as np
import KratosMultiphysics.KratosUnittest as KratosUnittest
from KratosMultiphysics.StructuralMechanicsApplication.sections.laminate import Laminate
from KratosMultiphysics.StructuralMechanicsApplication.sections.material import Material, PlyStrength
from KratosMultiphysics.StructuralMechanicsApplication.sections.ply import Ply


class TestPly(KratosUnittest.TestCase):
    def setUp(self):
        self.material = Material(E1=140.0, E2=10.0, G12=5.0, nu12=0.3)
        self.ply_45 = Ply(self.material, 2.0, 45.0)

    def test_InvalidMaterial(self):
        for field in ("E1", "E2", "G12"):
            with self.assertRaisesRegex(ValueError, field):
                Material(**{"E1": 140.0, "E2": 10.0, "G12": 5.0, "nu12": 0.3, field: 0.0})
        with self.assertRaisesRegex(ValueError, "nu12"):
            Material(E1=40.0, E2=10.0, G12=5.0, nu12=2.0)              # nu12**2 = E1/E2
        Material(E1=40.0, E2=10.0, G12=5.0, nu12=1.99)

    def test_Transformations(self):
        """Datoo: sigma_xy = (150, 50, 75), eps_xy = (3, 1, 0.1) e-3 at 45 deg."""
        np.testing.assert_allclose(self.ply_45.T_stress @ [150.0, 50.0, 75.0], [175.0, 25.0, -50.0])
        np.testing.assert_allclose(self.ply_45.T_strain @ [0.003, 0.001, 0.0001], [0.00205, 0.00195, -0.002])
        np.testing.assert_allclose(self.ply_45.T_stress @ self.ply_45.T_strain.T, np.eye(3), atol=1e-12)
        np.testing.assert_allclose(self.ply_45.T_strain @ self.ply_45.T_stress.T, np.eye(3), atol=1e-12)

    def test_Stiffness(self):
        np.testing.assert_allclose(self.material.S @ self.material.Q, np.eye(3), atol=1e-12)
        np.testing.assert_allclose(Ply(self.material, 2.0, 0.0).Q_bar, self.material.Q, atol=1e-12)
        Q11, Q12, Q22, Q66 = (self.material.Q[i, j] for i, j in ((0, 0), (0, 1), (1, 1), (2, 2)))
        a, b = (Q11 + 2.0 * Q12 + Q22 + 4.0 * Q66) / 4.0, (Q11 + 2.0 * Q12 + Q22 - 4.0 * Q66) / 4.0
        c, d = (Q11 - Q22) / 4.0, (Q11 - 2.0 * Q12 + Q22) / 4.0
        np.testing.assert_allclose(self.ply_45.Q_bar, [[a, b, c], [b, a, c], [c, c, d]])
        np.testing.assert_allclose(self.ply_45.S_bar @ self.ply_45.Q_bar, np.eye(3), atol=1e-12)


class TestLaminate(KratosUnittest.TestCase):
    def setUp(self):
        self.material = Material(E1=140.0e3, E2=10.0e3, G12=5.0e3, nu12=0.3)

    def test_Isotropic(self):
        """Plate stiffness: A = E h / (1 - nu^2) [..], D = E h^3 / (12 (1 - nu^2)) [..], B = 0."""
        E, nu, h = 70.0e3, 0.3, 2.0
        laminate = Laminate.FromIsotropic(E, nu, h)
        C = E / (1.0 - nu**2) * np.array([[1.0, nu, 0.0], [nu, 1.0, 0.0], [0.0, 0.0, (1.0 - nu) / 2.0]])
        np.testing.assert_allclose(laminate.A, C * h)
        np.testing.assert_allclose(laminate.D, C * h**3 / 12.0)
        np.testing.assert_allclose(laminate.B, 0.0, atol=1e-9)

    def test_Geometry(self):
        laminate = Laminate.FromAngles(self.material, [0.1, 0.2, 0.3], [0.0, 45.0, 90.0])
        np.testing.assert_allclose(laminate.z, [0.3, 0.0, -0.2, -0.3])                   # top to bottom
        self.assertEqual([ply.angle for ply in laminate.plies], [90.0, 45.0, 0.0])        # bottom-up notation
        symmetric = Laminate.FromAngles(self.material, 0.125, [0.0, 45.0, -45.0, 90.0], symmetric=True)
        self.assertEqual([ply.angle for ply in symmetric.plies], [0.0, 45.0, -45.0, 90.0, 90.0, -45.0, 45.0, 0.0])
        self.assertTrue(symmetric.IsSymmetric())

    def test_CrossPly(self):
        """[0/90] (0 deg ply at the bottom): B11 = -B22 = (Q22 - Q11) h^2 / 8, B12 = B66 = 0."""
        h = 1.0
        laminate = Laminate.FromAngles(self.material, h / 2.0, [0.0, 90.0])
        Q = self.material.Q
        B = laminate.B
        self.assertAlmostEqual(B[0, 0], (Q[1, 1] - Q[0, 0]) * h**2 / 8.0)
        self.assertAlmostEqual(B[1, 1], -B[0, 0])
        self.assertAlmostEqual(abs(B[0, 1]) + abs(B[2, 2]), 0.0)
        self.assertFalse(laminate.IsSymmetric())

    def test_PureBending(self):
        """Symmetric laminate under M_x: no mid-plane strain, top face (z > 0) in tension for M_x > 0, ply stresses
        consistent in both frames and in equilibrium with M_x."""
        laminate = Laminate.FromAngles(self.material, 0.25, [0.0, 45.0], symmetric=True)
        N, M = np.zeros((1, 3)), np.array([[10.0, 0.0, 0.0]])
        np.testing.assert_allclose(laminate.MidPlaneStrains(N, M)[0, :3], 0.0, atol=1e-15)
        self.assertGreater(laminate.PlyStrains(N, M, "xy")[0, 0, 0, 0], 0.0)

        stresses_xy = laminate.PlyStresses(N, M, "xy")[0]                                # (ply, face, 3)
        stresses_12 = laminate.PlyStresses(N, M, "12")[0]
        for k, ply in enumerate(laminate.plies):
            np.testing.assert_allclose(stresses_12[k], stresses_xy[k] @ ply.T_stress.T, atol=1e-10)

        # sigma_x is linear in z within a ply: Simpson's rule integrates sigma_x * z exactly
        sigma_top, sigma_bottom = stresses_xy[:, 0, 0], stresses_xy[:, 1, 0]
        z_top, z_bottom = laminate.z_top, laminate.z_bottom
        M_x = np.sum((z_top - z_bottom) / 6.0 * (sigma_top * z_top + sigma_bottom * z_bottom
                     + (sigma_top + sigma_bottom) * (z_top + z_bottom)))
        self.assertAlmostEqual(M_x, 10.0)

    def test_Vectorized(self):
        """n load points at once equal n single evaluations."""
        laminate = Laminate.FromAngles(self.material, 0.2, [0.0, 30.0, -60.0])           # unsymmetric
        rng = np.random.default_rng(0)
        N, M = rng.normal(size=(5, 3)), rng.normal(size=(5, 3))
        stresses = laminate.PlyStresses(N, M)
        for i in range(5):
            np.testing.assert_allclose(stresses[i], laminate.PlyStresses(N[i], M[i])[0])

    def test_FromOrthotropicLayers(self):
        layers = np.array([[0.2, 0.0, 1.5e-9, 140e3, 10e3, 0.3, 5e3, 5e3, 3.5e3, 2000, 1500, 50, 200, 80, 80, 60],
                           [0.3, 45.0, 1.5e-9, 140e3, 10e3, 0.3, 5e3, 5e3, 3.5e3, 2000, 1500, 50, 200, 80, 80, 60]])
        laminate = Laminate.FromOrthotropicLayers(layers, 10.0)
        top = laminate.plies[0]
        self.assertEqual((top.thickness, top.angle), (0.2, 10.0))
        self.assertEqual((top.material.G13, top.material.G23), (5e3, 3.5e3))
        self.assertEqual(top.material.strength, PlyStrength(2000, 1500, 50, 200, 80))
        np.testing.assert_allclose(laminate.z, [0.25, 0.05, -0.25])


if __name__ == "__main__":
    KratosUnittest.main()
