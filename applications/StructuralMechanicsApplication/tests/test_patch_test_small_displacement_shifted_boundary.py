import json
import math
import os
import tempfile

import KratosMultiphysics

from KratosMultiphysics.StructuralMechanicsApplication import structural_mechanics_analysis
import KratosMultiphysics.StructuralMechanicsApplication as SMA
import KratosMultiphysics.KratosUnittest as KratosUnittest

class TestPatchTestSmallDisplacementShiftedBoundary(KratosUnittest.TestCase):

    def setUp(self):
        self.print_output = False

    def testPatchTestSmallDisplacementShiftedBoundary2D3N(self):
        self.work_folder = "patch_test/small_disp_shifted_boundary"
        self.file_name = "patch_test_2D_tension_tri_shifted_boundary"
        self.__RunTest()

    def testSmallDisplacementShiftedBoundaryLocalSystemConsistency2D3N(self):
        self.work_folder = "patch_test/small_disp_shifted_boundary"
        self.file_name = "patch_test_2D_tension_tri_shifted_boundary"

        class SmallDisplacementShiftedBoundaryPatchTestAnalysis(structural_mechanics_analysis.StructuralMechanicsAnalysis):

            def ModifyInitialGeometry(self):
                super().ModifyInitialGeometry()
                level_set_x_position = 0
                for node in self._GetSolver().GetComputingModelPart().Nodes:
                    node.SetSolutionStepValue(KratosMultiphysics.DISTANCE, 0, node.X - level_set_x_position)

            def ApplyBoundaryConditions(self):
                super().ApplyBoundaryConditions()

                penalty_factor = 1.0e3
                self._GetSolver().GetComputingModelPart().ProcessInfo[KratosMultiphysics.PENALTY_COEFFICIENT] = penalty_factor
                for condition in self._GetSolver().GetComputingModelPart().GetSubModelPart("shifted_boundary").Conditions:
                    condition.SetValue(KratosMultiphysics.DISPLACEMENT, [0.0,0.0,0.0])

        with open(f"{self.work_folder}/{self.file_name}_parameters.json",'r') as parameter_file:
            self.settings = KratosMultiphysics.Parameters(parameter_file.read())
            model = KratosMultiphysics.Model()
            simulation = SmallDisplacementShiftedBoundaryPatchTestAnalysis(model, self.settings)
            simulation.Run()

            computing_model_part = simulation._GetSolver().GetComputingModelPart()
            process_info = computing_model_part.ProcessInfo

            # Check every DisplacementShiftedBoundaryCondition on the immersed boundary
            n_checked_conditions = 0
            for condition in computing_model_part.GetSubModelPart("shifted_boundary").Conditions:
                self.__AssertLocalSystemConsistency(condition, process_info)
                n_checked_conditions += 1
            self.assertGreater(n_checked_conditions, 0)

            # Check every SmallDisplacementShiftedBoundaryElement touching the surrogate boundary
            n_checked_elements = 0
            for element in computing_model_part.Elements:
                if element.Is(KratosMultiphysics.INTERFACE):
                    self.__AssertLocalSystemConsistency(element, process_info)
                    n_checked_elements += 1
            self.assertGreater(n_checked_elements, 0)

    def __AssertLocalSystemConsistency(self, entity, process_info):
        lhs_combined = KratosMultiphysics.Matrix(0, 0)
        rhs_combined = KratosMultiphysics.Vector(0)
        entity.CalculateLocalSystem(lhs_combined, rhs_combined, process_info)

        lhs_split = KratosMultiphysics.Matrix(0, 0)
        entity.CalculateLeftHandSide(lhs_split, process_info)

        rhs_split = KratosMultiphysics.Vector(0)
        entity.CalculateRightHandSide(rhs_split, process_info)

        self.assertEqual(lhs_combined.Size1(), lhs_split.Size1())
        self.assertEqual(lhs_combined.Size2(), lhs_split.Size2())
        for i in range(lhs_combined.Size1()):
            for j in range(lhs_combined.Size2()):
                a = lhs_combined[i, j]
                b = lhs_split[i, j]
                self.assertAlmostEqual(a, b, delta=1e-9 * (abs(a) + abs(b) + 1.0))

        self.assertEqual(rhs_combined.Size(), rhs_split.Size())
        for i in range(rhs_combined.Size()):
            a = rhs_combined[i]
            b = rhs_split[i]
            self.assertAlmostEqual(a, b, delta=1e-9 * (abs(a) + abs(b) + 1.0))

    def __RunTest(self):
        class SmallDisplacementShiftedBoundaryPatchTestAnalysis(structural_mechanics_analysis.StructuralMechanicsAnalysis):

            def ModifyInitialGeometry(self):
                super().ModifyInitialGeometry()
                level_set_x_position = 0
                for node in self._GetSolver().GetComputingModelPart().Nodes:
                    node.SetSolutionStepValue(KratosMultiphysics.DISTANCE, 0, node.X - level_set_x_position)

            def ApplyBoundaryConditions(self):
                super().ApplyBoundaryConditions()

                penalty_factor = 1.0e3
                self._GetSolver().GetComputingModelPart().ProcessInfo[KratosMultiphysics.PENALTY_COEFFICIENT] = penalty_factor
                for condition in self._GetSolver().GetComputingModelPart().GetSubModelPart("shifted_boundary").Conditions:
                    condition.SetValue(KratosMultiphysics.DISPLACEMENT, [0.0,0.0,0.0])

        with open(f"{self.work_folder}/{self.file_name}_parameters.json",'r') as parameter_file:
            # Read and customize settings
            self.settings = KratosMultiphysics.Parameters(parameter_file.read())
            if self.print_output:
                self.__AddOutput()

            # Creating the test
            model = KratosMultiphysics.Model()
            simulation = SmallDisplacementShiftedBoundaryPatchTestAnalysis(model, self.settings)
            simulation.Run()

    def __AddOutput(self):
        gid_output_settings = KratosMultiphysics.Parameters("""{
            "python_module" : "gid_output_process",
            "kratos_module" : "KratosMultiphysics",
            "process_name"  : "GiDOutputProcess",
            "Parameters"    : {
                "model_part_name"        : "Structure",
                "output_name"            : "TO_BE_DEFINED",
                "postprocess_parameters" : {
                    "result_file_configuration" : {
                        "gidpost_flags"               : {
                            "GiDPostMode"           : "GiD_PostBinary",
                            "WriteDeformedMeshFlag" : "WriteDeformed",
                            "WriteConditionsFlag"   : "WriteConditions",
                            "MultiFileFlag"         : "SingleFile"
                        },
                        "file_label"                  : "step",
                        "output_control_type"         : "step",
                        "output_interval"             : 1.0,
                        "body_output"                 : true,
                        "node_output"                 : false,
                        "skin_output"                 : false,
                        "plane_output"                : [],
                        "nodal_results"               : ["DISPLACEMENT","DISTANCE"],
                        "nodal_flags_results"         : ["INTERFACE","BOUNDARY","ACTIVE"],
                        "gauss_point_results"         : [],
                        "nodal_nonhistorical_results" : []
                    },
                    "point_data_configuration"  : []
                }
            }
        }""")
        gid_output_settings["Parameters"]["output_name"].SetString(f"{self.work_folder}/{self.file_name}")
        self.settings["output_processes"]["gid_output"].Append(gid_output_settings)

class TestPatchTestShellShiftedBoundary(KratosUnittest.TestCase):
    E = 200000.0
    NU = 0.0
    L = 4.0
    Q_LOAD = 1.0
    THICKNESS = 1.0

    @classmethod
    def _ExactMidsurfaceDeflection(cls, x, t):
        # Guided (x=0) - simply-supported (x=L) beam strip under a uniformly distributed
        # transverse load q: w(x,t) = q/(2*kappa*G*t)*(L^2-x^2) + q/(2*E*t^3)*(5*L^4-6*L^2*x^2+x^4)
        G = cls.E / (2.0 * (1.0 + cls.NU))
        kappa = 5.0 / 6.0
        q = cls.Q_LOAD
        return (q / (2.0 * kappa * G * t)) * (cls.L**2 - x**2) \
            + (q / (2.0 * cls.E * t**3)) * (5.0 * cls.L**4 - 6.0 * cls.L**2 * x**2 + x**4)

    def __GetGuidedEndDisplacement(self, model_part):
        guided_end_node = min(
            (node for node in model_part.Nodes if node.X0 > 1e-9),
            key=lambda node: node.X0)
        uz = guided_end_node.GetSolutionStepValue(KratosMultiphysics.DISPLACEMENT)[2]
        exact_uz = self._ExactMidsurfaceDeflection(guided_end_node.X0, self.THICKNESS)
        return uz, exact_uz

    def __RunSBM(self, formulation_type):
        work_folder = "patch_test/shell_shifted_boundary"
        with open(f"{work_folder}/plate_guided_ss_sbm_parameters.json", 'r') as parameter_file:
            settings = KratosMultiphysics.Parameters(parameter_file.read())

        class ShellShiftedBoundaryAnalysis(structural_mechanics_analysis.StructuralMechanicsAnalysis):
            def ModifyInitialGeometry(self):
                super().ModifyInitialGeometry()
                for node in self._GetSolver().GetComputingModelPart().Nodes:
                    node.SetSolutionStepValue(KratosMultiphysics.DISTANCE, 0, node.X)
                    if formulation_type == 2:
                        # outward closest-point direction of the true boundary x = 0, required by Gap-SBM
                        node.SetValue(KratosMultiphysics.NORMAL, [-1.0, 0.0, 0.0])

            def ApplyBoundaryConditions(self):
                super().ApplyBoundaryConditions()
                model_part = self._GetSolver().GetComputingModelPart()
                for condition in model_part.GetSubModelPart("shifted_boundary").Conditions:
                    condition.SetValue(KratosMultiphysics.DISPLACEMENT, [0.0, 0.0, 0.0])
                    condition.SetValue(KratosMultiphysics.ROTATION, [0.0, 0.0, 0.0])
                model_part.GetProperties(1).SetValue(SMA.SBM_FORMULATION_TYPE, formulation_type)
                model_part.GetProperties(1).SetValue(
                    SMA.SBM_CONSTRAINED_DOFS, KratosMultiphysics.Vector([1.0, 1.0, 0.0, 1.0, 1.0, 1.0]))

            def Initialize(self):
                super().Initialize()
                model_part = self._GetSolver().GetComputingModelPart()
                density = model_part.GetProperties(1).GetValue(KratosMultiphysics.DENSITY)
                accel_z = TestPatchTestShellShiftedBoundary.Q_LOAD / (density * TestPatchTestShellShiftedBoundary.THICKNESS)
                for node in model_part.Nodes:
                    node.SetSolutionStepValue(KratosMultiphysics.VOLUME_ACCELERATION, [0.0, 0.0, accel_z])

        model = KratosMultiphysics.Model()
        simulation = ShellShiftedBoundaryAnalysis(model, settings)
        simulation.Run()
        return self.__GetGuidedEndDisplacement(simulation._GetSolver().GetComputingModelPart())

    def __RunBodyFitted(self):
        work_folder = "patch_test/shell_shifted_boundary"
        with open(f"{work_folder}/plate_guided_ss_bodyfitted_parameters.json", 'r') as parameter_file:
            settings = KratosMultiphysics.Parameters(parameter_file.read())

        class ShellBodyFittedAnalysis(structural_mechanics_analysis.StructuralMechanicsAnalysis):
            def Initialize(self):
                super().Initialize()
                model_part = self._GetSolver().GetComputingModelPart()
                density = model_part.GetProperties(1).GetValue(KratosMultiphysics.DENSITY)
                accel_z = TestPatchTestShellShiftedBoundary.Q_LOAD / (density * TestPatchTestShellShiftedBoundary.THICKNESS)
                for node in model_part.Nodes:
                    node.SetSolutionStepValue(KratosMultiphysics.VOLUME_ACCELERATION, [0.0, 0.0, accel_z])

        model = KratosMultiphysics.Model()
        simulation = ShellBodyFittedAnalysis(model, settings)
        simulation.Run()
        # No shifted-boundary/ghost machinery here -- x=0 is a genuine mesh node.
        model_part = simulation._GetSolver().GetComputingModelPart()
        guided_end_node = min(model_part.Nodes, key=lambda node: node.X0)
        uz = guided_end_node.GetSolutionStepValue(KratosMultiphysics.DISPLACEMENT)[2]
        exact_uz = self._ExactMidsurfaceDeflection(guided_end_node.X0, self.THICKNESS)
        return uz, exact_uz

    def __RunNitsche(self):
        work_folder = "patch_test/shell_shifted_boundary"
        with open(f"{work_folder}/plate_guided_ss_nitsche_parameters.json", 'r') as parameter_file:
            settings = KratosMultiphysics.Parameters(parameter_file.read())

        class ShellNitscheBoundaryAnalysis(structural_mechanics_analysis.StructuralMechanicsAnalysis):
            def ModifyInitialGeometry(self):
                super().ModifyInitialGeometry()
                for node in self._GetSolver().GetComputingModelPart().Nodes:
                    node.SetSolutionStepValue(KratosMultiphysics.DISTANCE, 0, node.X - 0.001)

            def ApplyBoundaryConditions(self):
                super().ApplyBoundaryConditions()
                model_part = self._GetSolver().GetComputingModelPart()
                model_part.GetProperties(1).SetValue(
                    SMA.SBM_CONSTRAINED_DOFS, KratosMultiphysics.Vector([1.0, 1.0, 0.0, 1.0, 1.0, 1.0]))

            def Initialize(self):
                super().Initialize()
                model_part = self._GetSolver().GetComputingModelPart()
                density = model_part.GetProperties(1).GetValue(KratosMultiphysics.DENSITY)
                accel_z = TestPatchTestShellShiftedBoundary.Q_LOAD / (density * TestPatchTestShellShiftedBoundary.THICKNESS)
                for node in model_part.Nodes:
                    node.SetSolutionStepValue(KratosMultiphysics.VOLUME_ACCELERATION, [0.0, 0.0, accel_z])

        model = KratosMultiphysics.Model()
        simulation = ShellNitscheBoundaryAnalysis(model, settings)
        simulation.Run()
        return self.__GetGuidedEndDisplacement(simulation._GetSolver().GetComputingModelPart())

    def __AssertRegression(self, uz, exact_uz, regression_value, sanity_rel_tol):
        self.assertAlmostEqual(uz, regression_value, delta=1e-7)
        self.assertLess(abs(uz - exact_uz), sanity_rel_tol * abs(exact_uz))

    def testShellShiftedBoundaryGuidedSimplySupportedBodyFitted(self):
        uz, exact_uz = self.__RunBodyFitted()
        self.__AssertRegression(uz, exact_uz, regression_value=0.0032283949, sanity_rel_tol=0.10)

    def testShellShiftedBoundaryGuidedSimplySupportedMLS(self):
        uz, exact_uz = self.__RunSBM(0)
        self.__AssertRegression(uz, exact_uz, regression_value=0.0026194362, sanity_rel_tol=0.30)

    def testShellShiftedBoundaryGuidedSimplySupportedTaylor(self):
        uz, exact_uz = self.__RunSBM(1)
        self.__AssertRegression(uz, exact_uz, regression_value=0.0026271520, sanity_rel_tol=0.30)

    def testShellShiftedBoundaryGuidedSimplySupportedGapSBM(self):
        uz, exact_uz = self.__RunSBM(2)
        self.__AssertRegression(uz, exact_uz, regression_value=0.0031864778, sanity_rel_tol=0.05)

    def testShellShiftedBoundaryGuidedSimplySupportedNitsche(self):
        uz, exact_uz = self.__RunNitsche()
        self.__AssertRegression(uz, exact_uz, regression_value=0.0029875002, sanity_rel_tol=0.10)

class TestShellShiftedBoundaryCurvedGap(KratosUnittest.TestCase):
    """Simply supported spherical cap (sphere radius 1, rim at polar angle 0.6) under a surface load, immersed in a
    background mesh projected onto the sphere. Gap-SBM with and without the jump terms; this exercises the curvature
    coupling of the shift (nodal normals), the load on the element extensions (SURFACE_LOAD) and the jump terms."""

    THETA_0 = 0.6
    BOX = 0.68
    CELLS = 10

    @classmethod
    def _WriteMesh(cls, path):
        m = cls.CELLS
        xs = [-cls.BOX + 2.0 * cls.BOX * i / m for i in range(m + 1)]
        nodes = [(x, y, math.sqrt(1.0 - x * x - y * y)) for y in xs for x in xs]
        nid = lambda i, j: j * (m + 1) + i
        tris = []
        for j in range(m):
            for i in range(m):
                a, b, c, d = nid(i, j), nid(i + 1, j), nid(i + 1, j + 1), nid(i, j + 1)
                tris += [(a, b, c), (a, c, d)]
        lines = ["Begin ModelPartData", "End ModelPartData", "Begin Properties 0", "End Properties", "Begin Nodes"]
        lines += [f"{i + 1} {x:.14f} {y:.14f} {z:.14f}" for i, (x, y, z) in enumerate(nodes)]
        lines += ["End Nodes", "Begin Elements ShellThickCorotationalShiftedBoundaryElement3D3N"]
        lines += [f"{e + 1} 0 {a + 1} {b + 1} {c + 1}" for e, (a, b, c) in enumerate(tris)]
        lines += ["End Elements", "Begin SubModelPart Parts_Solid_Structure", "Begin SubModelPartNodes"]
        lines += [str(i + 1) for i in range(len(nodes))]
        lines += ["End SubModelPartNodes", "Begin SubModelPartElements"]
        lines += [str(e + 1) for e in range(len(tris))]
        lines += ["End SubModelPartElements", "End SubModelPart"]
        with open(path + ".mdpa", "w") as f:
            f.write("\n".join(lines) + "\n")

    def _Solve(self, jump, work_dir):
        mesh = os.path.join(work_dir, "cap")
        self._WriteMesh(mesh)
        materials = os.path.join(work_dir, "materials.json")
        with open(materials, "w") as f:
            json.dump({"properties": [{"model_part_name": "Structure.Parts_Solid_Structure", "properties_id": 1,
                       "Material": {"constitutive_law": {"name": "LinearElasticPlaneStress2DLaw"},
                                    "Variables": {"THICKNESS": 0.05, "YOUNG_MODULUS": 200000.0, "POISSON_RATIO": 0.3,
                                                  "DENSITY": 1.0, "PENALTY_COEFFICIENT": 10.0,
                                                  "SHELL_SHEAR_FORMULATION": 0}, "Tables": {}}}]}, f)
        parameters = KratosMultiphysics.Parameters(json.dumps({
            "problem_data": {"problem_name": "curved_gap", "parallel_type": "OpenMP", "echo_level": 0,
                             "start_time": 0.0, "end_time": 0.99},
            "solver_settings": {"time_stepping": {"time_step": 1.0}, "solver_type": "static_shifted_boundary",
                                "model_part_name": "Structure", "domain_size": 3, "echo_level": 0,
                                "analysis_type": "linear",
                                "model_import_settings": {"input_type": "mdpa", "input_filename": mesh},
                                "material_import_settings": {"materials_filename": materials},
                                "rotation_dofs": True, "volumetric_strain_dofs": False,
                                "conforming_basis": True, "extension_operator_type": "MLS",
                                "mls_extension_operator_order": 1,
                                "sbm_interface_condition_name": "DisplacementShellShiftedBoundaryCondition"},
            "processes": {"constraints_process_list": [], "loads_process_list": [], "list_other_processes": []},
            "output_processes": {}}))
        theta_0 = self.THETA_0

        class Analysis(structural_mechanics_analysis.StructuralMechanicsAnalysis):
            def ModifyInitialGeometry(self):
                super().ModifyInitialGeometry()
                for node in self._GetSolver().GetComputingModelPart().Nodes:
                    rho = math.hypot(node.X, node.Y)
                    theta = math.asin(min(rho, 1.0))
                    phi = math.atan2(node.Y, node.X)
                    # geodesic distance to the rim (positive inside) and outward closest-point direction
                    node.SetSolutionStepValue(KratosMultiphysics.DISTANCE, 0, theta_0 - theta)
                    node.SetValue(KratosMultiphysics.NORMAL, [math.cos(theta_0) * math.cos(phi),
                                                              math.cos(theta_0) * math.sin(phi), -math.sin(theta_0)])

            def ApplyBoundaryConditions(self):
                super().ApplyBoundaryConditions()
                mp = self._GetSolver().GetComputingModelPart()
                for condition in mp.GetSubModelPart("shifted_boundary").Conditions:
                    condition.SetValue(KratosMultiphysics.DISPLACEMENT, [0.0, 0.0, 0.0])
                mp.GetProperties(1).SetValue(SMA.SBM_FORMULATION_TYPE, 2)
                mp.GetProperties(1).SetValue(SMA.SBM_CONSTRAINED_DOFS, KratosMultiphysics.Vector([1.0, 1.0, 1.0, 0.0, 0.0, 0.0]))
                if not mp.HasSubModelPart("Load"):
                    # surface load on the surrogate domain, copied by the solver to the elements for the extension load
                    load = mp.CreateSubModelPart("Load")
                    active = [elem for elem in mp.Elements if elem.Is(KratosMultiphysics.ACTIVE)]
                    load.AddNodes(sorted({node.Id for elem in active for node in elem.GetGeometry()}))
                    next_id = max((c.Id for c in mp.GetRootModelPart().Conditions), default=0) + 1
                    for elem in active:
                        condition = load.CreateNewCondition("SurfaceLoadCondition3D3N", next_id,
                                                            [node.Id for node in elem.GetGeometry()], mp.GetProperties(1))
                        condition.SetValue(SMA.SURFACE_LOAD, [0.0, 0.0, -1.0])
                        next_id += 1
                if jump and not mp.HasSubModelPart("GapJumps"):
                    SMA.CreateSbmGapJumpConditions(mp, mp.CreateSubModelPart("GapJumps"))

        analysis = Analysis(KratosMultiphysics.Model(), parameters)
        analysis.Run()
        mp = analysis._GetSolver().GetComputingModelPart()
        apex = min(mp.Nodes, key=lambda node: math.hypot(node.X0, node.Y0))
        return apex.GetSolutionStepValue(KratosMultiphysics.DISPLACEMENT)[2]

    def _Run(self, jump):
        with tempfile.TemporaryDirectory() as work_dir:
            return self._Solve(jump, work_dir)

    def testShellShiftedBoundaryCurvedIncompleteGapSBM(self):
        self.assertAlmostEqual(self._Run(False), -6.0629951616e-05, delta=1e-6 * 6.06e-05)

    def testShellShiftedBoundaryCurvedGapSBM(self):
        w_gap, w_igap = self._Run(True), self._Run(False)
        self.assertAlmostEqual(w_gap, -6.1445487734e-05, delta=1e-6 * 6.14e-05)
        # the jump terms must change the solution where the rotations are free on a curved boundary
        self.assertGreater(abs(w_gap - w_igap), 0.005 * abs(w_igap))

if __name__ == '__main__':
    # KratosMultiphysics.Logger.GetDefaultOutput().SetSeverity(KratosMultiphysics.Logger.Severity.WARNING)
    KratosUnittest.main()