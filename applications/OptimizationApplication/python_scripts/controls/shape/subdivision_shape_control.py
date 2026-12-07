import math
import numpy as np
from typing import Optional, Literal

import KratosMultiphysics as Kratos
import KratosMultiphysics.OptimizationApplication as KratosOA
from KratosMultiphysics.OptimizationApplication.controls.control import Control
from KratosMultiphysics.OptimizationApplication.filtering.filter import Factory as FilterFactory
from KratosMultiphysics.OptimizationApplication.utilities.union_utilities import SupportedSensitivityFieldVariableTypes
from KratosMultiphysics.OptimizationApplication.utilities.model_part_utilities import ModelPartOperation
from KratosMultiphysics.OptimizationApplication.utilities.component_data_view import ComponentDataView
from KratosMultiphysics.OptimizationApplication.utilities.optimization_problem import OptimizationProblem
from KratosMultiphysics.OptimizationApplication.utilities.logger_utilities import time_decorator
from KratosMultiphysics.OptimizationApplication.utilities.subd_shape import CatmullClarkLimit, SubdivisionShapeMapper, WeightingConfig, write_inspector_html
from KratosMultiphysics.OptimizationApplication.utilities.subd_shape.mapping_diagnostics import diagnose_mapping, summary_text

def Factory(model: Kratos.Model, parameters: Kratos.Parameters, optimization_problem: OptimizationProblem) -> Control:
    if not parameters.Has("name"):
        raise RuntimeError(f"SubdivisionShapeControl instantiation requires a \"name\" in parameters [ parameters = {parameters}].")
    if not parameters.Has("settings"):
        raise RuntimeError(f"SubdivisionShapeControl instantiation requires a \"settings\" in parameters [ parameters = {parameters}].")

    return SubdivisionShapeControl(parameters["name"].GetString(), model, parameters["settings"], optimization_problem)

class SubdivisionShapeControl(Control):
    """Shape control with the control polygon of a Catmull-Clark subdivision surface as design space

    The design variables are the control points of a (coarse) control polygon. The FE surface nodes are anchored
    once on the limit surface (face, u, v), which makes the FE node positions a linear function of the control points
        X = P C + D.
    Hence a control point update dC moves the FE nodes by P dC, and a physical gradient g is mapped back with the
    transpose, P^T g, followed by switchable sensitivity weighting stages:
        1. "fe_area_weighting": g -> A g   (nodal areas; only for gradients given as density per unit area)
        2. "cp_weighting"     : P^T g -> W^-1 P^T g   (Kiendl-type weighting with the shape function integrals
                                 W_j = int N_j dGamma, removes the dependency on the control polygon discretization)
    Fixed FE nodes (supports) and fixed control points are handled by a constrained (projected) gradient.

    The control space is the control polygon (nodes of "control_polygon_model_part_name"), the physical space is the
    FE surface (nodes of "controlled_model_part_names"). This is why this control overrides GetEmptyPhysicalField.

    The control field is the accumulated displacement of the control points w.r.t. their initial position (zero
    at the start), in line with the explicit vertex morphing control.

    Optional cage filter ("use_cage_filter": true). The control polygon itself can fold or self-overlap, because
    nothing keeps its vertices apart. With a cage filter (any Filter of the OptimizationApplication, e.g. the explicit
    vertex morphing filter, acting on the control polygon nodes) the design variables become z, filtered cage
    displacements dC = F z (F: filter matrix), i.e. a nested parametrization
        z  --F-->  dC  --P-->  dX
    and the gradient is mapped back with the exact transposes, g_z = F^T g_C, g_C = W^-1 P^T g. The control field is then the
    accumulated z (not the cage displacement). Fixed FE nodes are enforced exactly on dC (projection after the filter).

    Requires the OptimizationApplication to be compiled with OpenSubdiv (OPTIMIZATION_APPLICATION_USE_OPENSUBDIV=ON, the
    default; see custom_external_libraries/README.md). The Catmull-Clark evaluator is KratosOA.ControlUtils.CatmullClarkLimitCore
    and the python side lives in KratosMultiphysics.OptimizationApplication.utilities.subd_shape.
    """
    def __init__(self, name: str, model: Kratos.Model, parameters: Kratos.Parameters, optimization_problem: OptimizationProblem):
        super().__init__(name)

        self.parameters = parameters
        self.model = model
        self.optimization_problem = optimization_problem

        default_settings = Kratos.Parameters("""{
            "controlled_model_part_names"        : [],
            "control_polygon_model_part_name"    : "",
            "subdivision_settings": {
                "boundary_interpolation": "edge_and_corner",
                "isolation_level"       : 3
            },
            "anchoring_settings": {
                "number_of_candidate_faces": 4,
                "samples_per_face"         : 4,
                "max_anchor_distance"      : -1.0
            },
            "sensitivity_weighting": {
                "fe_area_weighting": false,
                "cp_weighting"     : true,
                "cp_weighting_type": "lumped",
                "cp_weight_floor"  : 1e-8
            },
            "fixed_nodes_settings": {
                "model_part_names": [],
                "fixed_directions": [true, true, true]
            },
            "fixed_control_point_model_part_names": [],
            "use_cage_filter"                    : false,
            "cage_filter_settings"               : {
                "filter_type"               : "explicit_filter",
                "node_cloud_mesh"           : false,
                "filter_function_type"      : "linear",
                "max_items_in_bucket"       : 10,
                "echo_level"                : 0,
                "store_filter_matrix"       : false,
                "filter_radius_settings":{
                    "filter_radius_type": "constant",
                    "filter_radius"     : 0.2
                },
                "filtering_boundary_conditions": {
                    "damping_type"              : "nearest_entity",
                    "damping_function_type"     : "cosine",
                    "damped_model_part_settings": {}
                }
            },
            "cage_filter_backward_type"          : "auto",
            "inspector_output_file"              : "",
            "output_mapping_diagnostics"         : false,
            "output_all_fields"                  : false
        }""")
        self.parameters.RecursivelyValidateAndAssignDefaults(default_settings)

        controlled_model_part_names = self.parameters["controlled_model_part_names"].GetStringArray()
        if len(controlled_model_part_names) == 0:
            raise RuntimeError(f"No model parts are provided for SubdivisionShapeControl. [ control name = \"{self.GetName()}\"]")
        self.control_polygon_model_part_name = self.parameters["control_polygon_model_part_name"].GetString()
        if self.control_polygon_model_part_name == "":
            raise RuntimeError(f"\"control_polygon_model_part_name\" is required for SubdivisionShapeControl. [ control name = \"{self.GetName()}\"]")

        cp_weighting_type = self.parameters["sensitivity_weighting"]["cp_weighting_type"].GetString()
        if cp_weighting_type not in ["lumped", "consistent"]:
            raise RuntimeError(f"Unsupported \"cp_weighting_type\" = \"{cp_weighting_type}\". Supported types are: lumped, consistent")
        boundary = self.parameters["subdivision_settings"]["boundary_interpolation"].GetString()
        if boundary not in ["none", "edge_only", "edge_and_corner"]:
            raise RuntimeError(f"Unsupported \"boundary_interpolation\" = \"{boundary}\". Supported types are: none, edge_only, edge_and_corner")

        self.use_cage_filter = self.parameters["use_cage_filter"].GetBool()
        self.cage_filter_backward_type = self.parameters["cage_filter_backward_type"].GetString()
        if self.cage_filter_backward_type not in ["auto", "transpose", "integrated"]:
            raise RuntimeError(f"Unsupported \"cage_filter_backward_type\" = \"{self.cage_filter_backward_type}\". Supported types are: auto, transpose, integrated")
        if self.use_cage_filter:
            # the filter acts on the control polygon nodes (the design variables are filtered cage displacements)
            self.filter = FilterFactory(self.model, self.control_polygon_model_part_name, KratosOA.SHAPE,
                                        Kratos.Globals.DataLocation.NodeHistorical, self.parameters["cage_filter_settings"])
        else:
            self.filter = None
        # the weighted control point gradient is a density w.r.t. the cage, while the unweighted one is integrated
        cp_weighting = self.parameters["sensitivity_weighting"]["cp_weighting"].GetBool()
        if self.cage_filter_backward_type == "auto":
            self.__backward_integrated = not cp_weighting
        else:
            self.__backward_integrated = self.cage_filter_backward_type == "integrated"

        self.output_all_fields = self.parameters["output_all_fields"].GetBool()
        # adds the mapping diagnostics (prefix "diag_") to the control's output fields, so the optimization
        # problem's output processes write them into the same files as shape_update; logs a summary per update
        self.output_mapping_diagnostics = self.parameters["output_mapping_diagnostics"].GetBool()

        self.model_part_operation = ModelPartOperation(self.model, ModelPartOperation.OperationType.UNION, f"control_{self.GetName()}", controlled_model_part_names, False)
        self.model_part: 'Optional[Kratos.ModelPart]' = None                    # union of the controlled (FE) model parts
        self.control_polygon_model_part: 'Optional[Kratos.ModelPart]' = None
        self.fe_nodes: 'Optional[Kratos.NodesArray]' = None                     # physical space container (FE surface nodes)
        self.cp_nodes: 'Optional[Kratos.NodesArray]' = None                     # control space container (control polygon nodes)
        self.__mapper = None
        self.__fe_cells: 'list[list[int]]' = []                                  # FE surface cells (node rows), from the elements
        self.__cp_faces: 'list[list[int]]' = []                                  # control polygon faces (node rows), from the conditions

    @time_decorator(methodName="GetName")
    def Initialize(self) -> None:
        self.__CheckOpenSubdiv()

        self.model_part = self.model_part_operation.GetModelPart()
        self.control_polygon_model_part = self.model.GetModelPart(self.control_polygon_model_part_name)
        self.fe_nodes = self.model_part.Nodes
        self.cp_nodes = self.control_polygon_model_part.Nodes

        fe_id_to_row = {node.Id: row for row, node in enumerate(self.fe_nodes)}
        cp_id_to_row = {node.Id: row for row, node in enumerate(self.cp_nodes)}

        fe_cells = self.__GetCells(self.model_part, fe_id_to_row, entity="elements")
        cp_faces = self.__GetCells(self.control_polygon_model_part, cp_id_to_row, entity="conditions")
        self.__fe_cells, self.__cp_faces = fe_cells, cp_faces                    # kept for the mapping diagnostics
        unused = set(range(len(cp_id_to_row))) - {v for face in cp_faces for v in face}
        if unused:
            unused_ids = [node.Id for row, node in enumerate(self.cp_nodes) if row in unused][:5]
            raise RuntimeError(f"The control polygon \"{self.control_polygon_model_part_name}\" has {len(unused)} nodes which are not used by any face, e.g. node ids: {unused_ids}")

        subdivision_settings = self.parameters["subdivision_settings"]
        limit_surface = CatmullClarkLimit(cp_faces, len(cp_id_to_row),
                                          boundary=subdivision_settings["boundary_interpolation"].GetString(),
                                          isolation=subdivision_settings["isolation_level"].GetInt())

        weighting_settings = self.parameters["sensitivity_weighting"]
        weighting = WeightingConfig(fe_area_weighting=weighting_settings["fe_area_weighting"].GetBool(),
                                    cp_weighting=weighting_settings["cp_weighting"].GetBool(),
                                    cp_weighting_type=weighting_settings["cp_weighting_type"].GetString(),
                                    cp_weight_floor=weighting_settings["cp_weight_floor"].GetDouble())

        fixed_settings = self.parameters["fixed_nodes_settings"]
        fixed_nodes = self.__GetRowsOfModelParts(fixed_settings["model_part_names"].GetStringArray(), fe_id_to_row, "fixed FE nodes")
        fixed_directions = fixed_settings["fixed_directions"]
        fixed_dofs = tuple(i for i in range(fixed_directions.size()) if fixed_directions[i].GetBool())
        fixed_ctrl = self.__GetRowsOfModelParts(self.parameters["fixed_control_point_model_part_names"].GetStringArray(), cp_id_to_row, "fixed control points")

        anchoring_settings = self.parameters["anchoring_settings"]
        max_anchor_distance = anchoring_settings["max_anchor_distance"].GetDouble()
        self.__mapper = SubdivisionShapeMapper(
            limit_surface,
            self.__GetPositions(self.cp_nodes),
            self.__GetPositions(self.fe_nodes),
            fe_cells,
            weighting,
            fixed_nodes=fixed_nodes,
            fixed_dofs=fixed_dofs,
            fixed_ctrl=fixed_ctrl,
            anchor_kwargs={"k_cand": anchoring_settings["number_of_candidate_faces"].GetInt(),
                           "n_samples": anchoring_settings["samples_per_face"].GetInt()},
            max_anchor_distance=max_anchor_distance if max_anchor_distance > 0.0 else None)

        Kratos.Logger.PrintInfo(self.__class__.__name__, f"Using OpenSubdiv {KratosOA.ControlUtils.CatmullClarkLimitCore.GetOpenSubdivVersion()}.")
        report = self.__mapper.anchor_report
        Kratos.Logger.PrintInfo(self.__class__.__name__, f"Anchored {len(fe_id_to_row)} FE nodes on the limit surface of {len(cp_faces)} control faces "
                                                         f"({len(cp_id_to_row)} control points). Distance FE node to limit surface: max = {report['max']:.3e}, mean = {report['mean']:.3e}. "
                                                         f"Projected again (foot point was not the closest point): {report['n_stuck']}, improved: {report['n_retried_improved']}, still stuck: {report['n_still_stuck']}.")
        if report["n_still_stuck"] > 0:
            Kratos.Logger.PrintWarning(self.__class__.__name__, f"{report['n_still_stuck']} FE nodes are not anchored at their closest point on the limit surface "
                                                                "even after projecting them again. Increase \"number_of_candidate_faces\" / \"samples_per_face\" "
                                                                "or check whether these nodes lie beyond an open edge of the control polygon.")
        inspector_file = self.parameters["inspector_output_file"].GetString()
        if inspector_file != "":
            write_inspector_html(inspector_file, self.__mapper, cp_faces, fe_ids=[node.Id for node in self.fe_nodes],
                                 cp_ids=[node.Id for node in self.cp_nodes], title=f"Mapping inspector: {self.GetName()}",
                                 fixed_ctrl=fixed_ctrl)
            Kratos.Logger.PrintInfo(self.__class__.__name__, f"Wrote the mapping inspector to \"{inspector_file}\".")
        if len(fixed_nodes) > 0 or len(fixed_ctrl) > 0:
            Kratos.Logger.PrintInfo(self.__class__.__name__, f"Fixed FE nodes: {len(fixed_nodes)}, fixed control points: {len(fixed_ctrl)}.")

        if self.filter is not None:
            self.filter.SetComponentDataView(ComponentDataView(self, self.optimization_problem))
            self.filter.Initialize()

        self.control_field = self.GetEmptyField()
        self._UpdateAndOutputFields(self.GetEmptyField())

    def Check(self) -> None:
        if self.filter is not None:
            self.filter.Check()
        self.__CheckOpenSubdiv()

    @staticmethod
    def __CheckOpenSubdiv() -> None:
        if not KratosOA.ControlUtils.CatmullClarkLimitCore.IsAvailable():
            raise RuntimeError("SubdivisionShapeControl requires OpenSubdiv. The OptimizationApplication was compiled with "
                               "OPTIMIZATION_APPLICATION_USE_OPENSUBDIV=OFF. Re-configure with ON (see custom_external_libraries/README.md).")

    def Finalize(self) -> None:
        if self.filter is not None:
            self.filter.Finalize()

    def GetPhysicalKratosVariables(self) -> 'list[SupportedSensitivityFieldVariableTypes]':
        return [KratosOA.SHAPE]

    def GetEmptyField(self) -> Kratos.TensorAdaptors.DoubleTensorAdaptor:
        """Control space: control polygon nodes."""
        field = Kratos.TensorAdaptors.VariableTensorAdaptor(self.cp_nodes, KratosOA.SHAPE)
        field.data[:] = 0.0
        return field

    def GetEmptyPhysicalField(self) -> Kratos.TensorAdaptors.DoubleTensorAdaptor:
        """Physical space: FE surface nodes (where the responses compute their shape gradients)."""
        field = Kratos.TensorAdaptors.VariableTensorAdaptor(self.fe_nodes, KratosOA.SHAPE)
        field.data[:] = 0.0
        return field

    def GetControlField(self) -> Kratos.TensorAdaptors.DoubleTensorAdaptor:
        return Kratos.TensorAdaptors.DoubleTensorAdaptor(self.control_field)

    @time_decorator(methodName="GetName")
    def MapGradient(self, physical_variable_gradient_map: 'dict[SupportedSensitivityFieldVariableTypes, Kratos.TensorAdaptors.DoubleTensorAdaptor]') -> Kratos.TensorAdaptors.DoubleTensorAdaptor:
        keys = physical_variable_gradient_map.keys()
        if len(keys) != 1:
            raise RuntimeError(f"Provided more than required gradient fields for control \"{self.GetName()}\". Following are the variables:\n\t" + "\n\t".join([k.Name() for k in keys]))
        if KratosOA.SHAPE not in keys:
            raise RuntimeError(f"The required gradient for control \"{self.GetName()}\" w.r.t. {KratosOA.SHAPE.Name()} not found. Followings are the variables:\n\t" + "\n\t".join([k.Name() for k in keys]))

        physical_gradient = physical_variable_gradient_map[KratosOA.SHAPE]
        if physical_gradient.GetContainer() != self.fe_nodes:
            raise RuntimeError(f"Gradients for the required node container not found for control \"{self.GetName()}\". [ required model part name: {self.model_part.FullName()} ]")

        gradient_fe = np.array(physical_gradient.data, dtype=float).reshape(-1, 3)
        mapped_gradient = self.GetEmptyField()
        if self.filter is None:
            gradient_control, result = self.__mapper.map_gradient(gradient_fe)
            mapped_gradient.data[:] = gradient_control.reshape(mapped_gradient.data.shape)
        else:
            # g_C (weighted, without constraint handling) -> Pi g_C (fixed nodes) -> g_z = F^T Pi g_C
            gradient_control, result = self.__mapper.map_gradient(gradient_fe, constrained=False)
            gradient_control = self.__mapper.null_project(gradient_control)
            cage_gradient = self.GetEmptyField()
            cage_gradient.data[:] = gradient_control.reshape(cage_gradient.data.shape)
            if self.__backward_integrated:
                filtered = self.filter.BackwardFilterIntegratedField(cage_gradient)
            else:
                filtered = self.filter.BackwardFilterField(cage_gradient)
            mapped_gradient.data[:] = np.array(filtered.data, dtype=float).reshape(mapped_gradient.data.shape)

        if self.output_all_fields:
            un_buffered_data = ComponentDataView(self, self.optimization_problem).GetUnBufferedData()
            nodal_area = self.GetEmptyPhysicalField()
            nodal_area.data[:] = np.repeat(result.node_area, 3).reshape(nodal_area.data.shape)
            un_buffered_data.SetValue("nodal_area", nodal_area, overwrite=True)
            shape_function_integral = self.GetEmptyField()
            shape_function_integral.data[:] = np.repeat(result.cp_weight, 3).reshape(shape_function_integral.data.shape)
            un_buffered_data.SetValue("control_point_shape_function_integral", shape_function_integral, overwrite=True)
            unweighted = self.GetEmptyField()
            unweighted.data[:] = result.Gc_unweighted.reshape(unweighted.data.shape)
            un_buffered_data.SetValue("unweighted_control_point_gradient", unweighted, overwrite=True)

        return mapped_gradient

    @time_decorator(methodName="GetName")
    def Update(self, new_control_field: Kratos.TensorAdaptors.DoubleTensorAdaptor) -> bool:
        if new_control_field.GetContainer() != self.cp_nodes:
            raise RuntimeError(f"Updates for the required node container not found for control \"{self.GetName()}\". [ required model part name: {self.control_polygon_model_part.FullName()} ]")

        control_update = Kratos.TensorAdaptors.DoubleTensorAdaptor(new_control_field)
        control_update.data = new_control_field.data - self.control_field.data
        if not math.isclose(np.linalg.norm(control_update.data), 0.0, abs_tol=1e-16):
            # update the control field
            self.control_field.data[:] = new_control_field.data[:]
            # now update the control polygon and the FE nodes
            self._UpdateAndOutputFields(control_update)
            if self.filter is not None:
                self.filter.Update()        # the cage moved: rebuild search tree / radius / damping like explicit VM
            return True
        return False

    def _UpdateAndOutputFields(self, control_update: Kratos.TensorAdaptors.DoubleTensorAdaptor) -> None:
        if self.filter is None:
            control_point_update = np.array(control_update.data, dtype=float).reshape(-1, 3)
        else:
            # dC = Pi F dz : filtered cage displacement; Pi keeps the fixed FE nodes / control points exactly in place
            filtered_update = self.filter.ForwardFilterField(control_update)
            control_point_update = np.array(filtered_update.data, dtype=float).reshape(-1, 3)
            control_point_update = self.__mapper.null_project(control_point_update)

        # X_new - X_old = P dC (exact, the map is linear in the control points)
        shape_update_values = self.__mapper.control_to_physical(control_point_update)

        shape_update = self.GetEmptyPhysicalField()
        shape_update.data[:] = shape_update_values.reshape(shape_update.data.shape)

        # diagnostics of this step, evaluated on the geometry before it (like shape_update, the fields describe
        # the step that leads to the geometry written in this iteration)
        diagnostics = self.__ComputeMappingDiagnostics(control_point_update) if self.output_mapping_diagnostics else None

        self.__MoveNodes(self.fe_nodes, shape_update.data)
        cage_update = self.GetEmptyField()
        cage_update.data[:] = control_point_update.reshape(cage_update.data.shape)
        self.__MoveNodes(self.cp_nodes, cage_update.data)

        # new geometry -> new nodal areas and shape function integrals
        self.__mapper.apply_control_update(control_point_update)

        # now output the fields
        un_buffered_data = ComponentDataView(self, self.optimization_problem).GetUnBufferedData()
        un_buffered_data.SetValue("shape_update", shape_update, overwrite=True)
        if diagnostics is not None:
            self.__StoreMappingDiagnostics(un_buffered_data, diagnostics)
        if self.output_all_fields:
            un_buffered_data.SetValue("shape_control", self.control_field.Clone(), overwrite=True)
            un_buffered_data.SetValue("shape_control_update", control_update.Clone(), overwrite=True)
            if self.filter is not None:
                un_buffered_data.SetValue("control_polygon_update", cage_update.Clone(), overwrite=True)

    def __ComputeMappingDiagnostics(self, control_point_update: np.ndarray) -> dict:
        # geometry before this update; X = P C + D holds with the stored (constant) D
        mp = self.__mapper.mp
        report = diagnose_mapping(mp.ls, mp.C, mp.X, self.__fe_cells, mp.P, mp.anchors, mp.D, self.__cp_faces,
                                  dC=control_point_update, verbose=False)
        if np.abs(control_point_update).max() > 0.0:
            Kratos.Logger.PrintInfo(self.__class__.__name__, f"Mapping diagnostics of step {self.optimization_problem.GetStep()}:\n{summary_text(report, 10)}")
        point_data = dict(report["point"])
        # "Warp By Vector" with diag_foot_point_offset shows the FE cells placed at their anchor points on the limit surface
        point_data["foot_point_offset"] = point_data.pop("foot_point") - mp.X
        return {"point": point_data, "cell": report["cell"], "ctrl": report["ctrl"]}

    def __StoreMappingDiagnostics(self, un_buffered_data, diagnostics: dict) -> None:
        """
        Stores every diagnostics field as a tensor adaptor on the FE nodes, the FE elements (the cells used for the
        mapping) or the control polygon nodes. The optimization problem's output processes (e.g. vtu) write them
        with the other fields of this control. They are stored from Initialize on (with a zero update), because the
        output processes fix their list of fields at the first output step.
        """
        for container, values in ((self.model_part.Nodes, diagnostics["point"]),
                                  (self.__GetEntities(self.model_part, "elements"), diagnostics["cell"]),
                                  (self.control_polygon_model_part.Nodes, diagnostics["ctrl"])):
            for name, value in values.items():
                array = np.asarray(value, dtype=float)
                tensor_adaptor = Kratos.TensorAdaptors.DoubleTensorAdaptor(container, Kratos.DoubleNDData(list(array.shape), 0.0), copy=False)
                tensor_adaptor.data[:] = array
                un_buffered_data.SetValue(f"diag_{name}", tensor_adaptor, overwrite=True)

    @staticmethod
    def __MoveNodes(nodes: Kratos.NodesArray, displacement) -> None:
        position = Kratos.TensorAdaptors.NodePositionTensorAdaptor(nodes, Kratos.Configuration.Initial)
        position.CollectData()
        position.data += displacement
        Kratos.TensorAdaptors.NodePositionTensorAdaptor(position, Kratos.Configuration.Initial, copy=False).StoreData()
        Kratos.TensorAdaptors.NodePositionTensorAdaptor(position, Kratos.Configuration.Current, copy=False).StoreData()

    @staticmethod
    def __GetPositions(nodes: Kratos.NodesArray) -> np.ndarray:
        position = Kratos.TensorAdaptors.NodePositionTensorAdaptor(nodes, Kratos.Configuration.Initial)
        position.CollectData()
        return np.array(position.data, dtype=float).reshape(-1, 3)

    @staticmethod
    def __GetEntities(model_part: Kratos.ModelPart, entity: Literal["conditions", "elements"]):
        """The conditions or elements of the model part used as surface cells."""
        if entity == "conditions":
            if model_part.NumberOfConditions() == 0:
                raise RuntimeError(f"Model part \"{model_part.FullName()}\" has no conditions. Its surface cells are read from the conditions.")
            return model_part.Conditions
        if entity == "elements":
            if model_part.NumberOfElements() == 0:
                raise RuntimeError(f"Model part \"{model_part.FullName()}\" has no elements. Its surface cells are read from the elements.")
            return model_part.Elements
        raise RuntimeError(f"'entity' should be specified as either 'conditions' or 'elements'. [ entity = {entity} ]")

    @staticmethod
    def __GetCells(model_part: Kratos.ModelPart, id_to_row: 'dict[int, int]', entity: Literal["conditions", "elements"]) -> 'list[list[int]]':
        """Surface cells (the model part's conditions or elements, as given by entity) as lists of node rows."""
        cells = []
        for item in SubdivisionShapeControl.__GetEntities(model_part, entity):
            try:
                cells.append([id_to_row[node.Id] for node in item.GetGeometry()])
            except KeyError as e:
                raise RuntimeError(f"Entity {item.Id} of model part \"{model_part.FullName()}\" uses node {e} which is not in the model part's nodes.") from e
        return cells

    def __GetRowsOfModelParts(self, model_part_names: 'list[str]', id_to_row: 'dict[int, int]', description: str) -> 'list[int]':
        rows = set()
        for model_part_name in model_part_names:
            for node in self.model.GetModelPart(model_part_name).Nodes:
                if node.Id not in id_to_row:
                    raise RuntimeError(f"Node {node.Id} of model part \"{model_part_name}\" ({description}) is not part of the controlled design space.")
                rows.add(id_to_row[node.Id])
        return sorted(rows)

    def __str__(self) -> str:
        return f"Control [type = {self.__class__.__name__}, name = {self.GetName()}, FE model part name = {self.model_part.FullName()}, control polygon model part name = {self.control_polygon_model_part.FullName()}, control variable = SHAPE ]"
