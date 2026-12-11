import KratosMultiphysics
import KratosMultiphysics.KratosUnittest as KratosUnittest
import os

# from KratosMultiphysics.gid_output_process import GiDOutputProcess

def GetFilePath(fileName):
    return os.path.join(os.path.dirname(os.path.realpath(__file__)), fileName)

def BaseDistance(x, y, z):
    if (x <= 5.0):
        return -0.16*x**2 + 0.8*x
    else:
        return 0.0

def BaseJumpedDistance(x, y, z):
    if (x >= 5.0 and x <= 15.0):
        return 1.0
    else:
        return 0.0

def ConvectionVelocity(x, y, z):
    vel = KratosMultiphysics.Vector(3, 0.0)
    vel[0] = 1.0
    return vel

class TestLevelSetConvection(KratosUnittest.TestCase):

    def test_convection_process_info_serialization_with_optional_gradient(self):
        for bfecc, existing_gradient in ((False, False), (False, True), (True, False)):
            with self.subTest(bfecc=bfecc, existing_gradient=existing_gradient):
                model = KratosMultiphysics.Model()
                part = model.CreateModelPart("Main")
                for variable in (KratosMultiphysics.DISTANCE, KratosMultiphysics.VELOCITY,
                                 KratosMultiphysics.MESH_VELOCITY, KratosMultiphysics.DISTANCE_GRADIENT,
                                 KratosMultiphysics.NODAL_AREA):
                    part.AddNodalSolutionStepVariable(variable)
                KratosMultiphysics.ModelPartIO(GetFilePath(
                    "auxiliar_files_for_python_unittest/mdpa_files/levelset_convection_process_mesh")).ReadModelPart(part)
                part.SetBufferSize(2)
                part.ProcessInfo[KratosMultiphysics.DOMAIN_SIZE] = 2
                for node in part.Nodes:
                    node.SetSolutionStepValue(KratosMultiphysics.DISTANCE, node.Y - 0.5)
                    node.SetSolutionStepValue(KratosMultiphysics.VELOCITY, ConvectionVelocity(node.X, node.Y, node.Z))
                if existing_gradient:
                    settings = KratosMultiphysics.ConvectionDiffusionSettings()
                    settings.SetUnknownVariable(KratosMultiphysics.DISTANCE)
                    settings.SetConvectionVariable(KratosMultiphysics.VELOCITY)
                    settings.SetGradientVariable(KratosMultiphysics.DISTANCE_GRADIENT)
                    part.ProcessInfo[KratosMultiphysics.CONVECTION_DIFFUSION_SETTINGS] = settings
                part.CloneTimeStep(0.1)
                if bfecc:
                    KratosMultiphysics.FindGlobalNodalNeighboursProcess(part).Execute()
                solver = KratosMultiphysics.SkylineLUFactorizationSolver()
                parameters = KratosMultiphysics.Parameters('{"eulerian_error_compensation": false}')
                parameters["eulerian_error_compensation"].SetBool(bfecc)
                KratosMultiphysics.LevelSetConvectionProcess2D(part, solver, parameters).Execute()

                holder_model = KratosMultiphysics.Model()
                holder = holder_model.CreateModelPart("Info")
                holder.ProcessInfo = part.ProcessInfo
                serializer = KratosMultiphysics.StreamSerializer()
                serializer.Save("Info", holder)
                restored_model = KratosMultiphysics.Model()
                restored = restored_model.CreateModelPart("Info")
                serializer.Load("Info", restored)
                restored_settings = restored.ProcessInfo[KratosMultiphysics.CONVECTION_DIFFUSION_SETTINGS]
                self.assertEqual(restored_settings.IsDefinedGradientVariable(), bfecc or existing_gradient)
                self.assertEqual(restored_settings.GetUnknownVariable(), KratosMultiphysics.DISTANCE)
                self.assertAlmostEqual(restored.ProcessInfo[KratosMultiphysics.TIME], 0.1)
                self.assertAlmostEqual(restored.ProcessInfo[KratosMultiphysics.DELTA_TIME], 0.1)

    def tearDown(self):
        # Remove the .time file
        try:
            os.remove('levelset_convection_process_mesh.time')
        except :
            pass

    def test_wrong_element_name(self):
        current_model = KratosMultiphysics.Model()
        model_part = current_model.CreateModelPart("Main")
        levelset_convection_settings = KratosMultiphysics.Parameters("""{
            "max_CFL" : 1.0,
            "max_substeps" : 0,
            "eulerian_error_compensation" : false,
            "element_type" : "IDontExistOhGodWhy"
        }""")
        from KratosMultiphysics import python_linear_solver_factory as linear_solver_factory
        linear_solver = linear_solver_factory.ConstructSolver(
            KratosMultiphysics.Parameters("""{"solver_type" : "skyline_lu_factorization"}"""))
        
        expected_error_msg = "Error: Specified 'IDontExistOhGodWhy' is not in the available elements list: "
        expected_error_msg+= "\\[levelset_convection_supg, levelset_convection_algebraic_stabilization\\]"
        expected_error_msg+= " and it is nor registered as a kratos element either. Please check your settings"
        with self.assertRaisesRegex(RuntimeError, expected_error_msg):
            KratosMultiphysics.LevelSetConvectionProcess2D(
                model_part,
                linear_solver,
                levelset_convection_settings).Execute()

    def test_levelset_convection(self):
        current_model = KratosMultiphysics.Model()
        model_part = current_model.CreateModelPart("Main")
        model_part.AddNodalSolutionStepVariable(KratosMultiphysics.DISTANCE)
        model_part.AddNodalSolutionStepVariable(KratosMultiphysics.VELOCITY)
        model_part.AddNodalSolutionStepVariable(KratosMultiphysics.MESH_VELOCITY)
        KratosMultiphysics.ModelPartIO(GetFilePath("auxiliar_files_for_python_unittest/mdpa_files/levelset_convection_process_mesh")).ReadModelPart(model_part)
        model_part.SetBufferSize(2)

        for node in model_part.Nodes:
            node.SetSolutionStepValue(KratosMultiphysics.DISTANCE, 0, BaseDistance(node.X,node.Y,node.Z))
            node.SetSolutionStepValue(KratosMultiphysics.VELOCITY, 0, ConvectionVelocity(node.X,node.Y,node.Z))

        for node in model_part.Nodes:
            if node.X < 0.001:
                node.Fix(KratosMultiphysics.DISTANCE)

        from KratosMultiphysics import python_linear_solver_factory as linear_solver_factory
        linear_solver = linear_solver_factory.ConstructSolver(
            KratosMultiphysics.Parameters("""{"solver_type" : "skyline_lu_factorization"}"""))

        model_part.CloneTimeStep(40.0)

        levelset_convection_settings = KratosMultiphysics.Parameters("""{
            "max_CFL" : 1.0,
            "max_substeps" : 0,
            "eulerian_error_compensation" : false,
            "element_type" : "levelset_convection_supg"
        }""")
        KratosMultiphysics.LevelSetConvectionProcess2D(
            model_part,
            linear_solver,
            levelset_convection_settings).Execute()

        max_distance = -1.0
        min_distance = +1.0
        for node in model_part.Nodes:
            d =  node.GetSolutionStepValue(KratosMultiphysics.DISTANCE)
            max_distance = max(max_distance, d)
            min_distance = min(min_distance, d)

        self.assertAlmostEqual(max_distance, 0.733304104543163)
        self.assertAlmostEqual(min_distance,-0.06371359024393097)

    def test_levelset_convection_BFECC(self):
        current_model = KratosMultiphysics.Model()
        model_part = current_model.CreateModelPart("Main")
        model_part.AddNodalSolutionStepVariable(KratosMultiphysics.DISTANCE)
        model_part.AddNodalSolutionStepVariable(KratosMultiphysics.VELOCITY)
        model_part.AddNodalSolutionStepVariable(KratosMultiphysics.MESH_VELOCITY)
        KratosMultiphysics.ModelPartIO(GetFilePath("auxiliar_files_for_python_unittest/mdpa_files/levelset_convection_process_mesh")).ReadModelPart(model_part)
        model_part.SetBufferSize(2)

        model_part.ProcessInfo.SetValue(KratosMultiphysics.DOMAIN_SIZE, 2)

        for node in model_part.Nodes:
            node.SetSolutionStepValue(KratosMultiphysics.DISTANCE, BaseJumpedDistance(node.X,node.Y,node.Z))
            node.SetSolutionStepValue(KratosMultiphysics.VELOCITY, ConvectionVelocity(node.X,node.Y,node.Z))

        for node in model_part.Nodes:
            if node.X < 0.001:
                node.Fix(KratosMultiphysics.DISTANCE)

        from KratosMultiphysics import python_linear_solver_factory as linear_solver_factory
        linear_solver = linear_solver_factory.ConstructSolver(
            KratosMultiphysics.Parameters("""{"solver_type" : "skyline_lu_factorization"}"""))

        model_part.CloneTimeStep(30.0)

        KratosMultiphysics.FindGlobalNodalNeighboursProcess(model_part).Execute()

        levelset_convection_settings = KratosMultiphysics.Parameters("""{
            "max_CFL" : 1.0,
            "max_substeps" : 0,
            "eulerian_error_compensation" : true,
            "element_type" : "levelset_convection_supg"
        }""")
        KratosMultiphysics.LevelSetConvectionProcess2D(
            model_part,
            linear_solver,
            levelset_convection_settings).Execute()

        max_distance = -1.0
        min_distance = +1.0
        for node in model_part.Nodes:
            d =  node.GetSolutionStepValue(KratosMultiphysics.DISTANCE)
            max_distance = max(max_distance, d)
            min_distance = min(min_distance, d)

        # gid_output = GiDOutputProcess(model_part,
        #                            "levelset_test_2D_supg",
        #                            KratosMultiphysics.Parameters("""
        #                                {
        #                                    "result_file_configuration" : {
        #                                        "gidpost_flags": {
        #                                            "GiDPostMode": "GiD_PostBinary",
        #                                            "WriteDeformedMeshFlag": "WriteUndeformed",
        #                                            "WriteConditionsFlag": "WriteConditions",
        #                                            "MultiFileFlag": "SingleFile"
        #                                        },
        #                                        "nodal_results"       : ["DISTANCE","VELOCITY"]
        #                                    }
        #                                }
        #                                """)
        #                            )

        # gid_output.ExecuteInitialize()
        # gid_output.ExecuteBeforeSolutionLoop()
        # gid_output.ExecuteInitializeSolutionStep()
        # gid_output.PrintOutput()
        # gid_output.ExecuteFinalizeSolutionStep()
        # gid_output.ExecuteFinalize()

        self.assertAlmostEqual(max_distance, 1.0634680107706003)
        self.assertAlmostEqual(min_distance, -0.06361967738862996)

    def test_levelset_convection_BFECC_algebraic(self):
        current_model = KratosMultiphysics.Model()
        model_part = current_model.CreateModelPart("Main")
        model_part.AddNodalSolutionStepVariable(KratosMultiphysics.DISTANCE)
        model_part.AddNodalSolutionStepVariable(KratosMultiphysics.VELOCITY)
        model_part.AddNodalSolutionStepVariable(KratosMultiphysics.MESH_VELOCITY)
        KratosMultiphysics.ModelPartIO(GetFilePath("auxiliar_files_for_python_unittest/mdpa_files/levelset_convection_process_mesh")).ReadModelPart(model_part)
        model_part.SetBufferSize(2)

        model_part.ProcessInfo.SetValue(KratosMultiphysics.DOMAIN_SIZE, 2)

        for node in model_part.Nodes:
            node.SetSolutionStepValue(KratosMultiphysics.DISTANCE, BaseJumpedDistance(node.X,node.Y,node.Z))
            node.SetSolutionStepValue(KratosMultiphysics.VELOCITY, ConvectionVelocity(node.X,node.Y,node.Z))

        for node in model_part.Nodes:
            if node.X < 0.001:
                node.Fix(KratosMultiphysics.DISTANCE)

        from KratosMultiphysics import python_linear_solver_factory as linear_solver_factory
        linear_solver = linear_solver_factory.ConstructSolver(
            KratosMultiphysics.Parameters("""{"solver_type" : "skyline_lu_factorization"}"""))

        model_part.CloneTimeStep(10.0)

        KratosMultiphysics.FindGlobalNodalNeighboursProcess(model_part).Execute()

        levelset_convection_settings = KratosMultiphysics.Parameters("""{
            "max_CFL" : 0.2,
            "max_substeps" : 0,
            "eulerian_error_compensation" : true,
            "element_type" : "levelset_convection_algebraic_stabilization",
            "element_settings" : {
                "include_anti_diffusivity_terms" : true
            }
        }""")
        KratosMultiphysics.LevelSetConvectionProcess2D(
            model_part,
            linear_solver,
            levelset_convection_settings).Execute()

        max_distance = -1.0
        min_distance = +1.0
        for node in model_part.Nodes:
            d =  node.GetSolutionStepValue(KratosMultiphysics.DISTANCE)
            max_distance = max(max_distance, d)
            min_distance = min(min_distance, d)

        # gid_output = GiDOutputProcess(model_part,
        #                            "levelset_test_2D_algebraic_new",
        #                            KratosMultiphysics.Parameters("""
        #                                {
        #                                    "result_file_configuration" : {
        #                                        "gidpost_flags": {
        #                                            "GiDPostMode": "GiD_PostBinary",
        #                                            "WriteDeformedMeshFlag": "WriteUndeformed",
        #                                            "WriteConditionsFlag": "WriteConditions",
        #                                            "MultiFileFlag": "SingleFile"
        #                                        },
        #                                        "nodal_results"       : ["DISTANCE","VELOCITY"]
        #                                    }
        #                                }
        #                                """)
        #                            )

        # gid_output.ExecuteInitialize()
        # gid_output.ExecuteBeforeSolutionLoop()
        # gid_output.ExecuteInitializeSolutionStep()
        # gid_output.PrintOutput()
        # gid_output.ExecuteFinalizeSolutionStep()
        # gid_output.ExecuteFinalize()

        self.assertAlmostEqual(max_distance, 1.0001547969705757)
        self.assertAlmostEqual(min_distance, -0.00022682772863112904)

    def test_levelset_convection_tau_nodal(self):
        current_model = KratosMultiphysics.Model()
        model_part = current_model.CreateModelPart("Main")
        model_part.AddNodalSolutionStepVariable(KratosMultiphysics.DISTANCE)
        model_part.AddNodalSolutionStepVariable(KratosMultiphysics.VELOCITY)
        model_part.AddNodalSolutionStepVariable(KratosMultiphysics.MESH_VELOCITY)
        KratosMultiphysics.ModelPartIO(GetFilePath("auxiliar_files_for_python_unittest/mdpa_files/levelset_convection_process_mesh")).ReadModelPart(model_part)
        model_part.SetBufferSize(2)

        for node in model_part.Nodes:
            node.SetSolutionStepValue(KratosMultiphysics.DISTANCE, 0, BaseDistance(node.X,node.Y,node.Z))
            node.SetSolutionStepValue(KratosMultiphysics.VELOCITY, 0, ConvectionVelocity(node.X,node.Y,node.Z))

        for node in model_part.Nodes:
            if node.X < 0.001:
                node.Fix(KratosMultiphysics.DISTANCE)

        from KratosMultiphysics import python_linear_solver_factory as linear_solver_factory
        linear_solver = linear_solver_factory.ConstructSolver(
            KratosMultiphysics.Parameters("""{"solver_type" : "skyline_lu_factorization"}"""))

        model_part.CloneTimeStep(20.0)

        levelset_convection_settings = KratosMultiphysics.Parameters("""{
            "max_CFL" : 1.0,
            "max_substeps" : 0,
            "eulerian_error_compensation" : false,
            "element_type" : "levelset_convection_supg",
            "element_settings" :{
                "tau_nodal": true
            }
        }""")
        KratosMultiphysics.LevelSetConvectionProcess2D(
            model_part,
            linear_solver,
            levelset_convection_settings).Execute()

        max_distance = -1.0
        min_distance = +1.0
        for node in model_part.Nodes:
            d =  node.GetSolutionStepValue(KratosMultiphysics.DISTANCE)
            max_distance = max(max_distance, d)
            min_distance = min(min_distance, d)

        self.assertAlmostEqual(max_distance,0.7868643986367427)
        self.assertAlmostEqual(min_distance,-0.057482590870069024)



if __name__ == '__main__':
    KratosUnittest.main()
