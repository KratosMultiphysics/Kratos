import typing
import numpy as np
import KratosMultiphysics as Kratos
import KratosMultiphysics.OptimizationApplication as KratosOA

def FilterRadiusFactory(model_part: Kratos.ModelPart, container_type: Kratos.Globals.DataLocation, filter_radius_settings: Kratos.Parameters) -> Kratos.TensorAdaptors.DoubleTensorAdaptor:
    if not filter_radius_settings.Has("filter_radius_type"):
        raise RuntimeError(f"\"filter_radius_type\" not specified in the following settings:\n{filter_radius_settings}")

    filter_radius_type = filter_radius_settings["filter_radius_type"].GetString()
    if filter_radius_type == "constant":
        defaults = Kratos.Parameters("""{
            "filter_radius_type": "constant",
            "filter_radius"     : 0.2
        }""")
        filter_radius_settings.ValidateAndAssignDefaults(defaults)

        if container_type == Kratos.Globals.DataLocation.NodeHistorical or container_type == Kratos.Globals.DataLocation.NodeNonHistorical:
            return Kratos.TensorAdaptors.DoubleTensorAdaptor(model_part.Nodes, Kratos.DoubleNDData([model_part.NumberOfNodes()], filter_radius_settings["filter_radius"].GetDouble()), copy=False)
        elif container_type == Kratos.Globals.DataLocation.Condition:
            return Kratos.TensorAdaptors.DoubleTensorAdaptor(model_part.Conditions, Kratos.DoubleNDData([model_part.NumberOfConditions()], filter_radius_settings["filter_radius"].GetDouble()), copy=False)
        elif container_type == Kratos.Globals.DataLocation.Element:
            return Kratos.TensorAdaptors.DoubleTensorAdaptor(model_part.Elements, Kratos.DoubleNDData([model_part.NumberOfElements()], filter_radius_settings["filter_radius"].GetDouble()), copy=False)
        else:
            raise RuntimeError(f"Unsupported container_type.")
    elif filter_radius_type == "adaptive" and filter_radius_settings.Has("filter_radius_profile") and filter_radius_settings["filter_radius_profile"].GetString() == "linear":
        # radius grows linearly from filter_radius_min at y = 0 to filter_radius_max at the highest node
        defaults = Kratos.Parameters("""{
            "filter_radius_type": "adaptive",
            "filter_radius_profile": "linear",
            "adaptive_filter_settings":{
                "filter_radius_min": 1e-8,
                "filter_radius_max": 1e-6
            }
        }""")
        filter_radius_settings.ValidateAndAssignDefaults(defaults)
        adaptive_filter_settings = filter_radius_settings["adaptive_filter_settings"]
        adaptive_filter_settings.ValidateAndAssignDefaults(defaults["adaptive_filter_settings"])
        filter_radius_min = adaptive_filter_settings["filter_radius_min"].GetDouble()
        filter_radius_max = adaptive_filter_settings["filter_radius_max"].GetDouble()

        if container_type == Kratos.Globals.DataLocation.NodeHistorical or container_type == Kratos.Globals.DataLocation.NodeNonHistorical:
            y = np.array([node.Y for node in model_part.Nodes])
            radius_vector = filter_radius_min + (filter_radius_max - filter_radius_min) * y / y.max()
            return Kratos.TensorAdaptors.DoubleTensorAdaptor(model_part.Nodes, Kratos.DoubleNDData(radius_vector), copy=False)
        else:
            raise RuntimeError(f"Unsupported container_type = \"{container_type}\" for adaptive filter radius. Currently only supports NodeHistorical and NodeNonHistorical.")
    elif filter_radius_type == "adaptive":
        defaults = Kratos.Parameters("""{
            "filter_radius_type": "adaptive",
            "filter_radius_profile": "ABL",
            "adaptive_filter_settings":{
                "filter_radius_min": 1e-8,
                "filter_radius_modulus": 1.0,
                "filter_length_scale": 1.0,
                "filter_radius_exponent": 1.0
                                     }
        }""")
        filter_radius_settings.ValidateAndAssignDefaults(defaults)
        if filter_radius_settings["filter_radius_profile"].GetString() != "ABL":
            raise RuntimeError(f"Unsupported filter_radius_profile = \"{filter_radius_settings['filter_radius_profile'].GetString()}\". Supported profiles are \"ABL\" and \"linear\".")
        adaptive_filter_settings = filter_radius_settings["adaptive_filter_settings"]
        adaptive_filter_settings.ValidateAndAssignDefaults(defaults["adaptive_filter_settings"])
        filter_radius_exponent = adaptive_filter_settings["filter_radius_exponent"].GetDouble()
        filter_length_scale = adaptive_filter_settings["filter_length_scale"].GetDouble()
        filter_radius_min = adaptive_filter_settings["filter_radius_min"].GetDouble()
        filter_radius_modulus = adaptive_filter_settings["filter_radius_modulus"].GetDouble()

        if container_type == Kratos.Globals.DataLocation.NodeHistorical or container_type == Kratos.Globals.DataLocation.NodeNonHistorical:
            radius_vector = np.zeros(model_part.NumberOfNodes())
            for idx, node in enumerate(model_part.Nodes):
                y = node.Y
                radius_vector[idx] = filter_radius_min + filter_radius_modulus * (y / filter_length_scale) ** filter_radius_exponent

            return Kratos.TensorAdaptors.DoubleTensorAdaptor(model_part.Nodes, Kratos.DoubleNDData( radius_vector), copy=False)
        else:
            raise RuntimeError(f"Unsupported container_type = \"{container_type}\" for adaptive filter radius. Currently only supports NodeHistorical and NodeNonHistorical.")

    else:
        raise RuntimeError(f"Unsupported filter_radius_type = \"{filter_radius_type}\".")

def ExplicitFilterDampingFactory(model: Kratos.Model, data_location: Kratos.Globals.DataLocation, stride: int, parameters: Kratos.Parameters) -> 'typing.Union[KratosOA.NodeExplicitDamping, KratosOA.ConditionExplicitDamping, KratosOA.ElementExplicitDamping]':
        if not parameters.Has("damping_type"):
            raise RuntimeError(f"\"damping_type\" not specified in the following settings:\n{parameters}")

        damping_types_dict: 'dict[Kratos.Globals.DataLocation, dict[str, typing.Type[typing.Union[KratosOA.NodeExplicitDamping, KratosOA.ConditionExplicitDamping, KratosOA.ElementExplicitDamping]]]]' = {
            Kratos.Globals.DataLocation.NodeHistorical: {
                "nearest_entity": KratosOA.NearestNodeExplicitDamping,
                "integrated_nearest_entity": KratosOA.IntegratedNearestNodeExplicitDamping
            },
            Kratos.Globals.DataLocation.NodeNonHistorical: {
                "nearest_entity": KratosOA.NearestNodeExplicitDamping,
                "integrated_nearest_entity": KratosOA.IntegratedNearestNodeExplicitDamping
            },
            Kratos.Globals.DataLocation.Condition: {
                "nearest_entity": KratosOA.NearestConditionExplicitDamping,
                "integrated_nearest_entity": KratosOA.IntegratedNearestConditionExplicitDamping
            },
            Kratos.Globals.DataLocation.Element: {
                "nearest_entity": KratosOA.NearestElementExplicitDamping,
                "integrated_nearest_entity": KratosOA.IntegratedNearestElementExplicitDamping
            }
        }

        damping_type = parameters["damping_type"].GetString()
        if damping_type not in damping_types_dict[data_location].keys():
            raise RuntimeError(f"Unsupported damping_type = \"{damping_type}\". Followings are supported:\n\t" + "\n\t".join(damping_types_dict[data_location].keys()))
        return damping_types_dict[data_location][damping_type](model, parameters, stride)
