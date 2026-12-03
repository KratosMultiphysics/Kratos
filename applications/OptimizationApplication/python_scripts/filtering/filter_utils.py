import typing

import numpy

import KratosMultiphysics as Kratos
import KratosMultiphysics.OptimizationApplication as KratosOA

def FilterRadiusFactory(model_part: Kratos.ModelPart, container_type: Kratos.Globals.DataLocation, filter_parameters: Kratos.Parameters) -> Kratos.TensorAdaptors.DoubleTensorAdaptor:
    """Creates the scalar filter radius tensor adaptor (one value per entity) for the explicit filter.

    filter_parameters is the ExplicitFilter settings block (after ValidateAndAssignDefaults); its
    "filter_radius_settings" selects the type. "constant" gives the same radius to every entity. "adaptive"
    computes a radius field from the mesh (see AdaptiveFilterRadius) and also reads "exact_gradient" (False),
    "max_items_in_bucket" (10) and "echo_level" (0) from filter_parameters, using the defaults if absent.
    """
    if not filter_parameters.Has("filter_radius_settings"):
        raise RuntimeError(f"\"filter_radius_settings\" not specified in the following settings:\n{filter_parameters}")

    filter_radius_settings = filter_parameters["filter_radius_settings"]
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
    elif filter_radius_type == "adaptive":
        exact_gradient = filter_parameters["exact_gradient"].GetBool() if filter_parameters.Has("exact_gradient") else False
        max_items_in_bucket = filter_parameters["max_items_in_bucket"].GetInt() if filter_parameters.Has("max_items_in_bucket") else 10
        echo_level = filter_parameters["echo_level"].GetInt() if filter_parameters.Has("echo_level") else 0
        return AdaptiveFilterRadius(model_part, container_type, filter_radius_settings, exact_gradient, max_items_in_bucket, echo_level).ComputeRadius()
    else:
        raise RuntimeError(f"Unsupported filter_radius_type = \"{filter_radius_type}\". Followings are supported:\n\tconstant\n\tadaptive")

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

_GEOMETRY_TYPE = Kratos.GeometryData.KratosGeometryType
_LOCAL_EDGES: 'dict[Kratos.GeometryData.KratosGeometryType, tuple[tuple[int, int], ...]]' = {
    _GEOMETRY_TYPE.Kratos_Line2D2         : ((0, 1),),
    _GEOMETRY_TYPE.Kratos_Line3D2         : ((0, 1),),
    _GEOMETRY_TYPE.Kratos_Triangle2D3     : ((0, 1), (1, 2), (2, 0)),
    _GEOMETRY_TYPE.Kratos_Triangle3D3     : ((0, 1), (1, 2), (2, 0)),
    _GEOMETRY_TYPE.Kratos_Quadrilateral2D4: ((0, 1), (1, 2), (2, 3), (3, 0)),
    _GEOMETRY_TYPE.Kratos_Quadrilateral3D4: ((0, 1), (1, 2), (2, 3), (3, 0)),
    _GEOMETRY_TYPE.Kratos_Tetrahedra3D4   : ((0, 1), (1, 2), (2, 0), (0, 3), (1, 3), (2, 3)),
    _GEOMETRY_TYPE.Kratos_Prism3D6        : ((0, 1), (1, 2), (2, 0), (3, 4), (4, 5), (5, 3), (0, 3), (1, 4), (2, 5)),
    _GEOMETRY_TYPE.Kratos_Hexahedra3D8    : ((0, 1), (1, 2), (2, 3), (3, 0), (4, 5), (5, 6), (6, 7), (7, 4), (0, 4), (1, 5), (2, 6), (3, 7))
}

class AdaptiveFilterRadius:
    """Adaptive Vertex Morphing radius field for the explicit filter ("filter_radius_type": "adaptive").

    Implements the adaptive radius of [AVM] = I. Antonau, S. Warnakulasuriya, K.-U. Bletzinger, F. M. Bluhm,
    M. Hojjat, R. Wuechner, "Latest developments in node-based shape optimization using Vertex Morphing
    parameterization", Struct Multidisc Optim 65:198 (2022), doi 10.1007/s00158-022-03279-w:
        1. raw radius, [AVM] eq. 7: r_k = C * max_j d_j ("radius_multiplier" = C), d_j = lengths of the corner edges
           incident to node k. Edges come from the filtered conditions / elements (nodes: the elements of the model
           part if it has any, else its conditions; supported: linear lines, triangles, quads, tets, prisms, hexas).
           "nodal_max_edge": a condition / element takes the max of its nodal values; "entity_max_edge": C times
           its own longest edge (not for nodes; not in the paper).
        2. bounds, [AVM] eq. 8: r = max(r, "minimum_radius"), then min(r, "maximum_radius") if > 0 (the cap is not
           in the paper). Applied before the smoothing, as in [AVM] Fig. 3.
        3. smoothing, [AVM] Algorithm 1, "smoothing_iterations" Jacobi sweeps: r~ = max(r, r_bounded), then r = the
           average of r~_j over the entities within r~_k / (C - 1) of entity k, weighted with the filter's entity
           weights (domain sizes, or 1 with "exact_gradient"). Deviations from the printed algorithm: normalised
           update (the printed one is unit dependent) and box weights instead of (1 - d / r~_k) * A_j (reuses the
           existing ExplicitFilterUtils with the "constant" kernel).
    Positions are the current coordinates. ExplicitFilter recomputes the radius once per optimization iteration (in its
    first Update() of a new optimization step, i.e. on the mesh moved by the accepted update, as in the paper) unless
    "recompute_on_update": false, which keeps the radius of Initialize(). This class ignores "recompute_on_update";
    ExplicitFilter reads it.
    Serial only (the nodal maximum and the KD tree are rank-local).
    """
    @classmethod
    def GetDefaultParameters(cls) -> Kratos.Parameters:
        return Kratos.Parameters("""{
            "filter_radius_type"   : "adaptive",
            "radius_multiplier"    : 7.0,
            "element_size_measure" : "nodal_max_edge",
            "minimum_radius"       : 0.0,
            "maximum_radius"       : 0.0,
            "smoothing_iterations" : 2,
            "recompute_on_update"  : true
        }""")

    def __init__(self, model_part: Kratos.ModelPart, container_type: Kratos.Globals.DataLocation, parameters: Kratos.Parameters, exact_gradient: bool = False, max_items_in_bucket: int = 10, echo_level: int = 0) -> None:
        parameters.ValidateAndAssignDefaults(self.GetDefaultParameters())

        self.model_part = model_part
        self.exact_gradient = exact_gradient
        self.max_items_in_bucket = max_items_in_bucket
        self.echo_level = echo_level
        self.radius_multiplier = parameters["radius_multiplier"].GetDouble()
        self.element_size_measure = parameters["element_size_measure"].GetString()
        self.minimum_radius = parameters["minimum_radius"].GetDouble()
        self.maximum_radius = parameters["maximum_radius"].GetDouble()
        self.smoothing_iterations = parameters["smoothing_iterations"].GetInt()

        if container_type in [Kratos.Globals.DataLocation.NodeHistorical, Kratos.Globals.DataLocation.NodeNonHistorical]:
            self.is_nodal = True
            self.container = model_part.Nodes
            self.filter_utils_type = KratosOA.NodeExplicitFilterUtils
            self.damping_type = KratosOA.NearestNodeExplicitDamping
        elif container_type == Kratos.Globals.DataLocation.Condition:
            self.is_nodal = False
            self.container = model_part.Conditions
            self.filter_utils_type = KratosOA.ConditionExplicitFilterUtils
            self.damping_type = KratosOA.NearestConditionExplicitDamping
        elif container_type == Kratos.Globals.DataLocation.Element:
            self.is_nodal = False
            self.container = model_part.Elements
            self.filter_utils_type = KratosOA.ElementExplicitFilterUtils
            self.damping_type = KratosOA.NearestElementExplicitDamping
        else:
            raise RuntimeError(f"Unsupported container_type = \"{container_type.name}\" for the adaptive filter radius.")

        if self.radius_multiplier <= 0.0:
            raise RuntimeError(f"\"radius_multiplier\" must be > 0 for the adaptive filter radius:\n{parameters}")
        if self.smoothing_iterations < 0:
            raise RuntimeError(f"\"smoothing_iterations\" must be >= 0 for the adaptive filter radius:\n{parameters}")
        if self.smoothing_iterations > 0 and self.radius_multiplier <= 1.0:
            raise RuntimeError(f"\"radius_multiplier\" must be > 1 when \"smoothing_iterations\" > 0 (smoothing support r / (radius_multiplier - 1)):\n{parameters}")
        if self.element_size_measure not in ["nodal_max_edge", "entity_max_edge"]:
            raise RuntimeError(f"Unsupported \"element_size_measure\" = \"{self.element_size_measure}\". Followings are supported:\n\tnodal_max_edge\n\tentity_max_edge\nParameters:\n{parameters}")
        if self.element_size_measure == "entity_max_edge" and self.is_nodal:
            raise RuntimeError(f"\"element_size_measure\" = \"entity_max_edge\" is not supported for nodal containers, use \"nodal_max_edge\":\n{parameters}")
        if self.minimum_radius < 0.0:
            raise RuntimeError(f"\"minimum_radius\" must be >= 0 (0 = off):\n{parameters}")
        if self.maximum_radius < 0.0:
            raise RuntimeError(f"\"maximum_radius\" must be >= 0 (0 = off):\n{parameters}")
        if self.maximum_radius > 0.0 and self.maximum_radius < self.minimum_radius:
            raise RuntimeError(f"\"maximum_radius\" must be >= \"minimum_radius\":\n{parameters}")

    def ComputeRadius(self) -> Kratos.TensorAdaptors.DoubleTensorAdaptor:
        """Returns the radius field, one value per entity of the filtered container in container order."""
        if self.model_part.IsDistributed():
            raise RuntimeError(f"The adaptive filter radius is serial only [ model part = \"{self.model_part.FullName()}\" ].")

        raw_radius = self._ComputeRawRadius()
        bounded_radius = self._ApplyBounds(raw_radius)
        radius = self._Smooth(bounded_radius)

        if self.echo_level > 0:
            Kratos.Logger.PrintInfo("ExplicitFilter", f"Adaptive filter radius of \"{self.model_part.FullName()}\": {len(radius)} entities, "
                                    f"min / median / max = {numpy.min(radius):.6e} / {numpy.median(radius):.6e} / {numpy.max(radius):.6e}, "
                                    f"raised by minimum_radius = {int(numpy.count_nonzero(raw_radius < self.minimum_radius))}, "
                                    f"capped by maximum_radius = {int(numpy.count_nonzero(raw_radius > self.maximum_radius)) if self.maximum_radius > 0.0 else 0}, "
                                    f"smoothing_iterations = {self.smoothing_iterations}.")
        return self.__CreateTensorAdaptor(radius)

    def _ComputeRawRadius(self) -> numpy.ndarray:
        """[AVM] eq. 7 with the "element_size_measure" of the entities."""
        if self.is_nodal:
            entities = self.model_part.Elements if self.model_part.NumberOfElements() > 0 else self.model_part.Conditions
        else:
            entities = self.container
        if len(entities) == 0:
            raise RuntimeError(f"The adaptive filter radius needs conditions or elements with edges in \"{self.model_part.FullName()}\".")

        edge_node_ids: 'list[tuple[int, int]]' = []
        edge_vectors: 'list[list[float]]' = []
        edge_entity_indices: 'list[int]' = []
        for i_entity, entity in enumerate(entities):
            geometry = entity.GetGeometry()
            local_edges = _LOCAL_EDGES.get(geometry.GetGeometryType())
            if local_edges is None:
                raise RuntimeError(f"The adaptive filter radius needs entities with linear edges (lines, triangles, quadrilaterals, tetrahedra, prisms, hexahedra), found {geometry.GetGeometryType().name} in entity {entity.Id} of \"{self.model_part.FullName()}\".")
            nodes = [node for node in geometry]
            for a, b in local_edges:
                edge_node_ids.append((nodes[a].Id, nodes[b].Id))
                edge_vectors.append([nodes[a].X - nodes[b].X, nodes[a].Y - nodes[b].Y, nodes[a].Z - nodes[b].Z])
                edge_entity_indices.append(i_entity)

        edge_lengths = numpy.linalg.norm(numpy.array(edge_vectors), axis=1)
        unique_node_ids, edge_node_indices = numpy.unique(numpy.array(edge_node_ids, dtype=numpy.int64), return_inverse=True)
        edge_node_indices = edge_node_indices.reshape(-1, 2)
        nodal_size = numpy.zeros(len(unique_node_ids))
        numpy.maximum.at(nodal_size, edge_node_indices[:, 0], edge_lengths)
        numpy.maximum.at(nodal_size, edge_node_indices[:, 1], edge_lengths)

        if self.is_nodal:
            node_ids = numpy.array([node.Id for node in self.container], dtype=numpy.int64)
            positions = numpy.minimum(numpy.searchsorted(unique_node_ids, node_ids), len(unique_node_ids) - 1)
            missing = unique_node_ids[positions] != node_ids
            if numpy.any(missing):
                raise RuntimeError(f"Nodes without incident edges found in \"{self.model_part.FullName()}\" for the adaptive filter radius [ node ids = {node_ids[missing][:10].tolist()} ].")
            entity_size = nodal_size[positions]
        else:
            entity_size = numpy.zeros(len(entities))
            if self.element_size_measure == "nodal_max_edge":
                edge_sizes = numpy.maximum(nodal_size[edge_node_indices[:, 0]], nodal_size[edge_node_indices[:, 1]])
            else:
                edge_sizes = edge_lengths
            numpy.maximum.at(entity_size, numpy.array(edge_entity_indices), edge_sizes)

        raw_radius = self.radius_multiplier * entity_size
        if not numpy.all(numpy.isfinite(raw_radius)) or numpy.any(raw_radius <= 0.0):
            raise RuntimeError(f"Non-positive or non-finite adaptive filter radius found in \"{self.model_part.FullName()}\" (degenerate entities?).")
        return raw_radius

    def _ApplyBounds(self, radius: numpy.ndarray) -> numpy.ndarray:
        """[AVM] eq. 8 with a global minimum radius, plus the optional maximum radius."""
        bounded_radius = numpy.maximum(radius, self.minimum_radius)
        if self.maximum_radius > 0.0:
            bounded_radius = numpy.minimum(bounded_radius, self.maximum_radius)
        return bounded_radius

    def _Smooth(self, bounded_radius: numpy.ndarray) -> numpy.ndarray:
        """[AVM] Algorithm 1 as described in the class docstring (Jacobi sweeps with a box-kernel explicit filter)."""
        if self.smoothing_iterations == 0:
            return bounded_radius.copy()

        # undamped, unstored box-kernel filter; the KD tree does not depend on the radius, so SetRadius needs no Update
        smoothing_filter = self.filter_utils_type(self.model_part, "constant", self.max_items_in_bucket, 0, self.exact_gradient, False)
        damping = self.damping_type(self.model_part.GetModel(), Kratos.Parameters("""{"damped_model_part_settings": {}}"""), 1)
        support = self.__CreateTensorAdaptor(bounded_radius / (self.radius_multiplier - 1.0))
        damping.SetRadius(support)
        smoothing_filter.SetRadius(support)
        smoothing_filter.SetDamping(damping)
        damping.Update()
        smoothing_filter.Update()

        radius = bounded_radius.copy()
        for _ in range(self.smoothing_iterations):
            radius_tilde = numpy.maximum(radius, bounded_radius)
            smoothing_filter.SetRadius(self.__CreateTensorAdaptor(radius_tilde / (self.radius_multiplier - 1.0)))
            radius = numpy.array(smoothing_filter.ForwardFilterField(self.__CreateTensorAdaptor(radius_tilde)).data, dtype=numpy.float64).ravel()
        return radius

    def __CreateTensorAdaptor(self, values: numpy.ndarray) -> Kratos.TensorAdaptors.DoubleTensorAdaptor:
        return Kratos.TensorAdaptors.DoubleTensorAdaptor(self.container, Kratos.DoubleNDData(numpy.ascontiguousarray(values, dtype=numpy.float64)), copy=False)
