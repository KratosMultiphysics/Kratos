import KratosMultiphysics as KM
import KratosMultiphysics.StructuralMechanicsApplication as KSM


def Factory(settings, Model):
    """Sample a traction at each line load condition's integration points.

    Set "value" to three numbers or expressions, e.g. ["1+x^3", "t*Y", 0.0].
    Lowercase coordinates refer to the current mesh and uppercase ones to the
    initial mesh. Each step within "interval" replaces the previous samples.
    Outside the interval the last values remain in effect. The samples add to
    any existing condition and nodal LINE_LOAD values.
    """
    if not isinstance(settings, KM.Parameters):
        raise TypeError("Expected a Kratos Parameters object")
    parameters = settings["Parameters"]
    model_part = Model.GetModelPart(parameters["model_part_name"].GetString())
    return KSM.AssignLineLoadToConditionsProcess(model_part, parameters)
