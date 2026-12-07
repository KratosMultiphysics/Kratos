import KratosMultiphysics as Kratos

def GenerateAdjointModelPart():
    # defines how the primal elements should be replaced with their adjoint counterparts
    replacement_settings = Kratos.Parameters("""
        {
            "element_name_table" :
            {
                "ShellThinElement3D3N"           : "AdjointFiniteDifferencingShellThinElement3D3N",
                "CrLinearBeamElement3D2N"        : "AdjointFiniteDifferenceCrBeamElementLinear3D2N",
                "TrussLinearElement3D2N"         : "AdjointFiniteDifferenceTrussLinearElement3D2N",
                "TrussElement3D2N"               : "AdjointFiniteDifferenceTrussElement3D2N",
                "TotalLagrangianElement2D3N"     : "TotalLagrangianAdjointElement2D3N",
                "TotalLagrangianElement2D4N"     : "TotalLagrangianAdjointElement2D4N",
                "TotalLagrangianElement2D6N"     : "TotalLagrangianAdjointElement2D6N",
                "TotalLagrangianElement3D4N"     : "TotalLagrangianAdjointElement3D4N",
                "TotalLagrangianElement3D8N"     : "TotalLagrangianAdjointElement3D8N",
                "SmallDisplacementElement3D4N"   : "AdjointFiniteDifferencingSmallDisplacementElement3D4N",
                "SmallDisplacementElement3D6N"   : "AdjointFiniteDifferencingSmallDisplacementElement3D6N",
                "SmallDisplacementElement3D8N"   : "AdjointFiniteDifferencingSmallDisplacementElement3D8N",
                "SmallDisplacementElement3D10N"  : "AdjointFiniteDifferencingSmallDisplacementElement3D10N",
                "SpringDamperElement3D"          : "AdjointFiniteDifferenceSpringDamperElement3D2N",
                "SpringDamperElement3D2N"        : "AdjointFiniteDifferenceSpringDamperElement3D2N"
            },
            "condition_name_table" :
            {
                "PointLoadCondition2D1N"         : "AdjointSemiAnalyticPointLoadCondition2D1N",
                "PointLoadCondition3D1N"         : "AdjointSemiAnalyticPointLoadCondition3D1N",
                "SurfaceLoadCondition3D3N"       : "AdjointSemiAnalyticSurfaceLoadCondition3D3N",
                "SurfaceLoadCondition3D4N"       : "AdjointSemiAnalyticSurfaceLoadCondition3D4N",
                "SmallDisplacementSurfaceLoadCondition3D3N" : "AdjointSemiAnalyticSmallDisplacementSurfaceLoadCondition3D3N",
                "SmallDisplacementSurfaceLoadCondition3D4N" : "AdjointSemiAnalyticSmallDisplacementSurfaceLoadCondition3D4N",
                "LineLoadCondition3D2N"                     : "AdjointSemiAnalyticLineLoadCondition3D2N",
                "SmallDisplacementLineLoadCondition3D2N"    : "AdjointSemiAnalyticSmallDisplacementLineLoadCondition3D2N"
            },
            "ignore_conditions" : [
                "SurfaceCondition3D3N",
                "SurfaceCondition3D4N",
                "PointCondition3D1N"
            ]
        }
    """) # TODO remove "Condition3D" after issue#4439 is resolved; remove SpringDamperElement3D2N, it is deprecated

    StructuralMechanicsApplication.ReplaceMultipleElementsAndConditionsProcess(self.main_model_part, replacement_settings).Execute()