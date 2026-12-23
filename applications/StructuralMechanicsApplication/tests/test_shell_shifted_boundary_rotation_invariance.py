import json
import math
import os
import tempfile

import KratosMultiphysics
import KratosMultiphysics.KratosUnittest as KratosUnittest
import KratosMultiphysics.StructuralMechanicsApplication as SMA
from KratosMultiphysics.StructuralMechanicsApplication import structural_mechanics_analysis


class TestShellShiftedBoundaryRotationInvariance(KratosUnittest.TestCase):
    """Rigid-rotation invariance of the shifted-boundary shell formulations.

    A clamped circular plate (radius 1, uniform pressure) is solved on a background mesh that the rim cuts
    arbitrarily (MLS, Taylor and Gap SBM) or on a body-fitted disk mesh (strong imposition), once in the XY
    plane and once rotated rigidly in space. The normal deflection must not depend on the orientation; this
    exercises the local frames, the traction projection, the shift operators, the gap integral and the
    penalty weights of the shifted-boundary terms.
    """

    R = 1.0
    BOX = 1.1
    CELLS = 16
    RINGS = 8
    ANGLES = (30.0, 40.0, 20.0)

    @classmethod
    def _Rotation(cls, angles):
        ax, ay, az = (math.radians(a) for a in angles)
        rx = [[1, 0, 0], [0, math.cos(ax), -math.sin(ax)], [0, math.sin(ax), math.cos(ax)]]
        ry = [[math.cos(ay), 0, math.sin(ay)], [0, 1, 0], [-math.sin(ay), 0, math.cos(ay)]]
        rz = [[math.cos(az), -math.sin(az), 0], [math.sin(az), math.cos(az), 0], [0, 0, 1]]
        mul = lambda a, b: [[sum(a[i][k] * b[k][j] for k in range(3)) for j in range(3)] for i in range(3)]
        return mul(rz, mul(ry, rx))

    @staticmethod
    def _Apply(q, v):
        return [sum(q[i][k] * v[k] for k in range(3)) for i in range(3)]

    @staticmethod
    def _ApplyT(q, v):
        return [sum(q[k][i] * v[k] for k in range(3)) for i in range(3)]

    @classmethod
    def _WriteMdpa(cls, path, nodes, tris, element_name, rim=()):
        lines = ["Begin ModelPartData", "End ModelPartData", "Begin Properties 0", "End Properties", "Begin Nodes"]
        lines += [f"{i + 1} {x:.14f} {y:.14f} 0.0" for i, (x, y) in enumerate(nodes)]
        lines += ["End Nodes", f"Begin Elements {element_name}"]
        lines += [f"{e + 1} 0 {a + 1} {b + 1} {c + 1}" for e, (a, b, c) in enumerate(tris)]
        lines += ["End Elements", "Begin SubModelPart Parts_Solid_Structure", "Begin SubModelPartNodes"]
        lines += [str(i + 1) for i in range(len(nodes))]
        lines += ["End SubModelPartNodes", "Begin SubModelPartElements"]
        lines += [str(e + 1) for e in range(len(tris))]
        lines += ["End SubModelPartElements", "End SubModelPart"]
        if rim:
            lines += ["Begin SubModelPart Rim", "Begin SubModelPartNodes"] + [str(i + 1) for i in rim]
            lines += ["End SubModelPartNodes", "End SubModelPart"]
        with open(path, "w") as f:
            f.write("\n".join(lines) + "\n")

    @classmethod
    def _BackgroundMesh(cls, path):
        m = cls.CELLS
        xs = [-cls.BOX + 2.0 * cls.BOX * i / m for i in range(m + 1)]
        nodes = [(x, y) for y in xs for x in xs]
        nid = lambda i, j: j * (m + 1) + i
        tris = []
        for j in range(m):
            for i in range(m):
                a, b, c, d = nid(i, j), nid(i + 1, j), nid(i + 1, j + 1), nid(i, j + 1)
                tris += [(a, b, c), (a, c, d)]
        cls._WriteMdpa(path, nodes, tris, "ShellThickCorotationalShiftedBoundaryElement3D3N")

    @classmethod
    def _DiskMesh(cls, path):
        nodes, rings = [(0.0, 0.0)], [[0]]
        for k in range(1, cls.RINGS + 1):
            r = cls.R * k / cls.RINGS
            ids = []
            for i in range(6 * k):
                phi = 2.0 * math.pi * i / (6 * k)
                ids.append(len(nodes))
                nodes.append((r * math.cos(phi), r * math.sin(phi)))
            rings.append(ids)
        tris = []
        for k in range(1, cls.RINGS + 1):
            inner, outer = rings[k - 1], rings[k]
            if k == 1:
                tris += [(0, outer[i], outer[(i + 1) % 6]) for i in range(6)]
                continue
            ni, no, i, o = len(inner), len(outer), 0, 0
            while i < ni or o < no:
                if o < no and (i >= ni or (o + 1) / no <= (i + 1) / ni):
                    tris.append((inner[i % ni], outer[o % no], outer[(o + 1) % no])); o += 1
                else:
                    tris.append((inner[i % ni], outer[o % no], inner[(i + 1) % ni])); i += 1
        cls._WriteMdpa(path, nodes, tris, "ShellThickElementCorotational3D3N", rim=rings[-1])

    def _Solve(self, formulation, angles, work_dir):
        sbm = formulation is not None
        q = self._Rotation(angles)
        mesh = os.path.join(work_dir, "background" if sbm else "disk")
        materials = os.path.join(work_dir, "materials.json")
        with open(materials, "w") as f:
            json.dump({"properties": [{"model_part_name": "Structure.Parts_Solid_Structure", "properties_id": 1,
                       "Material": {"constitutive_law": {"name": "LinearElasticPlaneStress2DLaw"},
                                    "Variables": {"THICKNESS": 0.1, "YOUNG_MODULUS": 200000.0, "POISSON_RATIO": 0.3,
                                                  "DENSITY": 10.0, "PENALTY_COEFFICIENT": 10.0,
                                                  "SHELL_SHEAR_FORMULATION": 0}, "Tables": {}}}]}, f)
        solver = {"time_stepping": {"time_step": 1.0}, "solver_type": "static_shifted_boundary" if sbm else "static",
                  "model_part_name": "Structure", "domain_size": 3, "echo_level": 0, "analysis_type": "linear",
                  "model_import_settings": {"input_type": "mdpa", "input_filename": mesh},
                  "material_import_settings": {"materials_filename": materials},
                  "rotation_dofs": True, "volumetric_strain_dofs": False}
        if sbm:
            solver.update({"conforming_basis": True, "extension_operator_type": "MLS",
                           "mls_extension_operator_order": 1,
                           "sbm_interface_condition_name": "DisplacementShellShiftedBoundaryCondition"})
        parameters = KratosMultiphysics.Parameters(json.dumps({
            "problem_data": {"problem_name": "rotation_invariance", "parallel_type": "OpenMP", "echo_level": 0,
                             "start_time": 0.0, "end_time": 0.99},
            "solver_settings": solver,
            "processes": {"constraints_process_list": [], "loads_process_list": [{
                "python_module": "assign_vector_by_direction_process", "kratos_module": "KratosMultiphysics",
                "process_name": "AssignVectorByDirectionProcess",
                "Parameters": {"model_part_name": "Structure.Parts_Solid_Structure",
                               "variable_name": "VOLUME_ACCELERATION", "constrained": False, "modulus": 1.0,
                               "direction": self._Apply(q, [0.0, 0.0, -1.0]), "interval": [0.0, "End"]}}],
                "list_other_processes": []},
            "output_processes": {}}))
        radius = self.R

        class Analysis(structural_mechanics_analysis.StructuralMechanicsAnalysis):
            def ModifyInitialGeometry(self):
                super().ModifyInitialGeometry()
                mp = self._GetSolver().GetComputingModelPart()
                for node in mp.Nodes:
                    x = TestShellShiftedBoundaryRotationInvariance._Apply(q, [node.X0, node.Y0, node.Z0])
                    node.X0, node.Y0, node.Z0 = x
                    node.X, node.Y, node.Z = x
                    if sbm:
                        xl = TestShellShiftedBoundaryRotationInvariance._ApplyT(q, x)
                        node.SetSolutionStepValue(KratosMultiphysics.DISTANCE, 0, radius - math.hypot(xl[0], xl[1]))
                        # outward closest-point direction on the rim, required by the Gap formulation
                        r = math.hypot(xl[0], xl[1])
                        n = [xl[0] / r, xl[1] / r, 0.0] if r > 1e-12 else [1.0, 0.0, 0.0]
                        node.SetValue(KratosMultiphysics.NORMAL, TestShellShiftedBoundaryRotationInvariance._Apply(q, n))

            def ApplyBoundaryConditions(self):
                super().ApplyBoundaryConditions()
                mp = self._GetSolver().GetComputingModelPart()
                if sbm:
                    for condition in mp.GetSubModelPart("shifted_boundary").Conditions:
                        condition.SetValue(KratosMultiphysics.DISPLACEMENT, [0.0, 0.0, 0.0])
                    mp.GetProperties(1).SetValue(SMA.SBM_FORMULATION_TYPE, formulation)
                    mp.GetProperties(1).SetValue(SMA.SBM_CONSTRAINED_DOFS, KratosMultiphysics.Vector([1.0] * 6))
                else:
                    for node in mp.GetSubModelPart("Rim").Nodes:
                        for var in (KratosMultiphysics.DISPLACEMENT_X, KratosMultiphysics.DISPLACEMENT_Y,
                                    KratosMultiphysics.DISPLACEMENT_Z, KratosMultiphysics.ROTATION_X,
                                    KratosMultiphysics.ROTATION_Y, KratosMultiphysics.ROTATION_Z):
                            node.Fix(var)

        analysis = Analysis(KratosMultiphysics.Model(), parameters)
        analysis.Run()
        mp = analysis._GetSolver().GetComputingModelPart()
        return {node.Id: self._ApplyT(q, list(node.GetSolutionStepValue(KratosMultiphysics.DISPLACEMENT)))[2]
                for node in mp.Nodes}

    def _Check(self, formulation):
        with tempfile.TemporaryDirectory() as work_dir:
            self._BackgroundMesh(os.path.join(work_dir, "background.mdpa"))
            self._DiskMesh(os.path.join(work_dir, "disk.mdpa"))
            flat = self._Solve(formulation, (0.0, 0.0, 0.0), work_dir)
            rotated = self._Solve(formulation, self.ANGLES, work_dir)
        w_max = max(abs(w) for w in flat.values())
        self.assertGreater(w_max, 0.0)
        for node_id, w in flat.items():
            self.assertAlmostEqual(w, rotated[node_id], delta=1e-9 * w_max)

    def testRotationInvarianceStrong(self):
        self._Check(None)

    def testRotationInvarianceMLS(self):
        self._Check(0)

    def testRotationInvarianceTaylor(self):
        self._Check(1)

    def testRotationInvarianceGap(self):
        self._Check(2)


if __name__ == '__main__':
    KratosUnittest.main()
