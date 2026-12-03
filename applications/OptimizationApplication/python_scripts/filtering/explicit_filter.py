import operator
from itertools import accumulate

import KratosMultiphysics as Kratos
import KratosMultiphysics.OptimizationApplication as KratosOA
from KratosMultiphysics.OptimizationApplication.filtering.filter import Filter
from KratosMultiphysics.OptimizationApplication.filtering.filter_utils import FilterRadiusFactory
from KratosMultiphysics.OptimizationApplication.filtering.filter_utils import AdaptiveFilterRadius
from KratosMultiphysics.OptimizationApplication.filtering.filter_utils import ExplicitFilterDampingFactory
from KratosMultiphysics.OptimizationApplication.utilities.union_utilities import SupportedSensitivityFieldVariableTypes

def Factory(model: Kratos.Model, filtering_model_part_name: str, filtering_variable: SupportedSensitivityFieldVariableTypes, data_location: Kratos.Globals.DataLocation, parameters: Kratos.Parameters) -> Filter:
    return ExplicitFilter(model, filtering_model_part_name, filtering_variable, data_location, parameters)

class ExplicitFilter(Filter):
    """Explicit (vertex morphing) filter for nodal, condition or element fields.

    "node_cloud_mesh": true treats the filtered entities as a point cloud with unit weight per entity instead of
    their (nodal) domain sizes. It works for all container types and is required for zero-measure entities
    (e.g. point conditions), whose domain size is 0 and would give NaN weights.

    "filter_radius_type": "adaptive" in "filter_radius_settings" uses a radius field computed from the mesh (Adaptive
    Vertex Morphing, see filter_utils.AdaptiveFilterRadius). It is recomputed from the current coordinates by every
    Update() (after every shape update) unless "recompute_on_update": false, which keeps the radius of Initialize().
    Each filter row i uses its own radius r_i (search, kernel, normalisation, damping); the backward filter is the exact
    transpose. GetFilterRadius() returns a copy of the radius field.
    Caveats of recomputing: algorithms with control-space history (L-BFGS, MMA/GCMMA, trust region) see a mapping that
    changes per iteration, and a rejected trial step is undone with the trial-mesh filter, so the shape does not return
    exactly to x_k (both already true through the position-dependent kernels). Each recompute costs a pass over the
    entity edges and a temporary KD tree; set "recompute_on_update": false for controls whose mesh does not move.
    """
    @classmethod
    def GetDefaultParameters(cls) -> Kratos.Parameters:
        return Kratos.Parameters("""{
            "filter_type"               : "explicit_filter",
            "node_cloud_mesh"           : false,
            "filter_function_type"      : "linear",
            "max_items_in_bucket"       : 10,
            "echo_level"                : 0,
            "store_filter_matrix"       : false,
            "consistent_gradients"      : false,
            "filter_radius_settings":{
                "filter_radius_type": "constant",
                "filter_radius"     : 0.2
            },
            "filtering_boundary_conditions": {
                "damping_type"              : "nearest_entity",
                "damping_function_type"     : "cosine",
                "damped_model_part_settings": {}
            }
        }""")

    def __init__(self, model: Kratos.Model, filtering_model_part_name: str, filtering_variable: SupportedSensitivityFieldVariableTypes, data_location: Kratos.Globals.DataLocation, parameters: Kratos.Parameters) -> None:
        super().__init__()

        self.model = model
        self.filtering_model_part_name = filtering_model_part_name
        self.filtering_variable = filtering_variable
        self.data_location = data_location
        self.__filter_radius: 'Kratos.TensorAdaptors.DoubleTensorAdaptor | None' = None

        self.parameters = parameters
        self.parameters.ValidateAndAssignDefaults(self.GetDefaultParameters())

        # the constant radius type always goes through the factory, so it is always "recomputed"
        radius_settings = self.parameters["filter_radius_settings"]
        self.__recompute_radius = True
        if radius_settings.Has("filter_radius_type") and radius_settings["filter_radius_type"].GetString() == "adaptive":
            radius_settings.ValidateAndAssignDefaults(AdaptiveFilterRadius.GetDefaultParameters())
            self.__recompute_radius = radius_settings["recompute_on_update"].GetBool()

        supported_data_locations = [
            Kratos.Globals.DataLocation.NodeHistorical,
            Kratos.Globals.DataLocation.NodeNonHistorical,
            Kratos.Globals.DataLocation.Condition,
            Kratos.Globals.DataLocation.Element
        ]
        if data_location not in supported_data_locations:
            raise RuntimeError(f"Unsupported data location = \"{data_location.name}\" requested. Followings are supported:\n\t" + "\n\t".join([v.name for v in supported_data_locations]))

        if isinstance(filtering_variable, Kratos.DoubleVariable):
            self.filter_variable_shape = []
        elif isinstance(filtering_variable, Kratos.Array1DVariable3):
            self.filter_variable_shape = [3]
        else:
            raise RuntimeError(f"Unsupported variable = \"{filtering_variable.Name()}\". Only supports DoubleVariable and Array1DVariable3.")

    def Initialize(self) -> None:
        # reset the cached radius: it may belong to an older container size
        self.__filter_radius = None

        # get the model part
        self.model_part = self.model.GetModelPart(self.filtering_model_part_name)

        # we create the filter in the initialize to support filter to work
        # on sub model parts.
        filter_function_type = self.parameters["filter_function_type"].GetString()
        max_items_in_bucket = self.parameters["max_items_in_bucket"].GetInt()
        echo_level = self.parameters["echo_level"].GetInt()
        node_cloud_mesh = self.parameters["node_cloud_mesh"].GetBool()
        store_filter_matrix = self.parameters["store_filter_matrix"].GetBool()
        if self.data_location in [Kratos.Globals.DataLocation.NodeHistorical, Kratos.Globals.DataLocation.NodeNonHistorical]:
            self.filter_utils = KratosOA.NodeExplicitFilterUtils(self.model_part, filter_function_type, max_items_in_bucket, echo_level, node_cloud_mesh, store_filter_matrix)
        elif self.data_location == Kratos.Globals.DataLocation.Condition:
            self.filter_utils = KratosOA.ConditionExplicitFilterUtils(self.model_part, filter_function_type, max_items_in_bucket, echo_level, node_cloud_mesh, store_filter_matrix)
        elif self.data_location == Kratos.Globals.DataLocation.Element:
            self.filter_utils = KratosOA.ElementExplicitFilterUtils(self.model_part, filter_function_type, max_items_in_bucket, echo_level, node_cloud_mesh, store_filter_matrix)

        self.Update()

    def Update(self) -> None:
        radius_settings = self.parameters["filter_radius_settings"]
        if self.__filter_radius is None or self.__recompute_radius:
            self.__filter_radius = FilterRadiusFactory(self.model_part, self.data_location, radius_settings, self.parameters["node_cloud_mesh"].GetBool(), self.parameters["max_items_in_bucket"].GetInt(), self.parameters["echo_level"].GetInt())
        filter_radius = self.__filter_radius
        self.filter_utils.SetRadius(filter_radius)
        self.GetComponentDataView().GetUnBufferedData().SetValue("filter_radius", filter_radius, overwrite=True)

        # now set the damping
        stride = max(enumerate(accumulate(self.filter_variable_shape, operator.mul, initial=1)))[1]
        self.damping = ExplicitFilterDampingFactory(self.model, self.data_location, stride, self.parameters["filtering_boundary_conditions"])
        self.damping.SetRadius(filter_radius)
        self.filter_utils.SetDamping(self.damping)

        # initialize the filter
        self.damping.Update()
        self.filter_utils.Update()

    def GetFilterRadius(self) -> Kratos.TensorAdaptors.DoubleTensorAdaptor:
        """Returns a copy of the filter radius field used by the filter.

        One value per entity of the filtered container (nodes, conditions or elements of the filter model part), in
        container order (the tensor adaptor's GetContainer()). Changing the copy does not change the filter.
        Raises if called before Initialize().
        """
        if self.__filter_radius is None:
            raise RuntimeError(f"The filter radius of the explicit filter on \"{self.filtering_model_part_name}\" is not available before Initialize().")
        return self.__filter_radius.Clone()

    def Check(self) -> None:
        pass

    def Finalize(self) -> None:
        pass

    def ForwardFilterField(self, control_field: Kratos.TensorAdaptors.DoubleTensorAdaptor) -> Kratos.TensorAdaptors.DoubleTensorAdaptor:
        return self.filter_utils.ForwardFilterField(control_field)

    def BackwardFilterField(self, physical_mesh_independent_gradient_field: Kratos.TensorAdaptors.DoubleTensorAdaptor) -> Kratos.TensorAdaptors.DoubleTensorAdaptor:
        return self.filter_utils.BackwardFilterField(physical_mesh_independent_gradient_field)

    def BackwardFilterIntegratedField(self, physical_mesh_dependent_gradient_field: Kratos.TensorAdaptors.DoubleTensorAdaptor) -> Kratos.TensorAdaptors.DoubleTensorAdaptor:
        # By default the integrated sensitivities are divided by the domain sizes before the transposed filter,
        # which gives mesh-independent descent directions but not dJ/dphi. With "consistent_gradients" the
        # transposed filter is applied directly, i.e. the exact gradient of the response w.r.t. the control field,
        # as needed by algorithms that use gradient magnitudes (trust region, quasi-Newton models).
        if self.parameters["consistent_gradients"].GetBool():
            return self.filter_utils.BackwardFilterField(physical_mesh_dependent_gradient_field)
        return self.filter_utils.BackwardFilterIntegratedField(physical_mesh_dependent_gradient_field)

    def UnfilterField(self, filtered_field: Kratos.TensorAdaptors.DoubleTensorAdaptor) -> Kratos.TensorAdaptors.DoubleTensorAdaptor:
        # WARNING: In general explicit VM doesn't need unfiltered field because it works with changes. Hence, it returns zeros and optimization runs correctly.
        result = Kratos.TensorAdaptors.DoubleTensorAdaptor(filtered_field)
        result.data[:] = 0.0
        return result

    def GetBoundaryConditions(self) -> 'list[list[Kratos.ModelPart]]':
        return self.damping.GetDampedModelParts()
