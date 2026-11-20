from typing import Optional
import numpy as np
import math

import KratosMultiphysics as KM
import KratosMultiphysics.OptimizationApplication as KOA
import KratosMultiphysics.StructuralMechanicsApplication as SMA
from KratosMultiphysics.OptimizationApplication.controls.control import Control
from KratosMultiphysics.OptimizationApplication.utilities.optimization_problem import OptimizationProblem
from KratosMultiphysics.OptimizationApplication.utilities.model_part_utilities import ModelPartOperation
from KratosMultiphysics.OptimizationApplication.utilities.union_utilities import SupportedSensitivityFieldVariableTypes
from KratosMultiphysics.OptimizationApplication.utilities.component_data_view import ComponentDataView
from KratosMultiphysics.OptimizationApplication.utilities.logger_utilities import time_decorator
from KratosMultiphysics.OptimizationApplication.controls.shape.subdivision_limit_surface.cc_limit import CatmullClarkLimit
from KratosMultiphysics.OptimizationApplication.filtering.subd_mapper import SensitivityMapper, WeightingConfig


def Factory(model: KM.Model, parameters: KM.Parameters, optimization_problem: OptimizationProblem) -> Control:
    if not parameters.Has("name"):
        raise RuntimeError(f"SubdivisionSurfaceControl instantiation requires a \"name\" in parameters [ parameters = {parameters}].")
    if not parameters.Has("settings"):
        raise RuntimeError(f"SubdivisionSurfaceControl instantiation requires a \"settings\" in parameters [ parameters = {parameters}].")

    return SubdivisionSurfaceControl(parameters["name"].GetString(), model, parameters["settings"], optimization_problem)

class SubdivisionSurfaceControl(Control):
    """
    CAD-based explicit shape control using subdivision surfaces. 
    The kind of subdivision scheme defines the shape of the limit surface.

    This allows the optimization of open and closed shell geometries.

    Important: currently only Catmull-Clark scheme supported.
    """
    def __init__(self, name: str, model: KM.Model, parameters: KM.Parameters, optimization_problem: OptimizationProblem):
        super().__init__(name)

        self.parameters = parameters
        self.model = model
        self.optimization_problem = optimization_problem
        self.use_controlled_input_mesh = False      # name suggestion: self.use_discrete_limit = False

        default_settings = KM.Parameters("""
        {
            "control_polygon_model_part_name"   : "control_polygon",
            "controlled_model_part_names"       : [],
            "subdivision_type"                  : "catmull_clark",
            "fix_boundary"                      : true,
            "use_creases"                       : false,
            "max_subdiv_depth"                  : 3,
            "map_updates"                       : false
            "_map_updates__comment"             : "If true, the SDS mapper will only map updates. If false, the SDS mapper will map the updated positions of the control points. Mapping updates is considered more robust.
        }
        """)

        self.parameters.ValidateAndAssignDefaults(default_settings)

        self.subdivision_type = self.parameters["subdivision_type"].GetString()

        self.fix_boundary = self.parameters["fix_boundary"].GetBool()

        self.use_creases = self.parameters["use_creases"].GetBool()

        self.max_subdiv_depth = self.parameters["max_subdiv_depth"].GetInt()

        self.map_updates = self.parameters["map_updates"].GetBool()

        self.supported_subdivision_types = ["catmull_clark"]    # only catmull_clark for now, but possibility to add others such as Loop scheme
        if self.subdivision_type not in self.supported_subdivision_types:
            raise RuntimeError(f"The specified subdivision type \"{self.subdivision_type}\" is not supported. Supported variables are:\n\t" + "\n\t".join([k for k in self.supported_subdivision_types]))

        control_polygon_model_part_name = parameters["control_polygon_model_part_name"].GetString()
        controlled_model_names_parts = parameters["controlled_model_part_names"].GetStringArray()
        if len(controlled_model_names_parts) == 0:
            KM.Logger.PrintWarning(f"No controlled model parts are provided for SubdivisionSurfaceControl. Limit surface of the control polygon will be used. [ control name = \"{self.GetName()}\"]")
        else:
            self.use_controlled_input_mesh = True
            self.controlled_model_part_operation = ModelPartOperation(self.model, ModelPartOperation.OperationType.UNION, f"controlled_{self.GetName()}", controlled_model_names_parts, False)
            # self.model_part: 'Optional[KM.ModelPart]' = None    # needed?

        self.control_polygon_model_part_operation = ModelPartOperation(self.model, ModelPartOperation.OperationType.UNION, f"control_polygon_{self.GetName()}", [control_polygon_model_part_name], False)

        self.limit_surface_evaluator = None #CatmullClarkLimit(ctrl_faces, len(C0), isolation=4)
        self.sds_mapper = None # SensitivityMapper(ls, C0, X0, fe_cells, cfg)
        self.is_initialized = False

    @time_decorator(methodName="GetName")
    def Initialize(self) -> None:

        self.control_polygon_model_part = self.control_polygon_model_part_operation.GetModelPart()
        if self.use_controlled_input_mesh:
            self.controlled_model_part = self.controlled_model_part_operation.GetModelPart()
        # TODO else create controlled model part by subdivision

        self.control_field = KM.Expression.NodalExpression(self.control_polygon_model_part)

        num_ctrl_verts = self.control_polygon_model_part.NumberOfNodes()
        num_fe_nodes = self.controlled_model_part.NumberOfNodes()

        # control_polygon = np.zeros((num_ctrl_verts, 3))
        # for idx, node in enumerate(self.control_polygon_model_part.Nodes):
        #     control_polygon[idx,:] = np.array([node.X, node.Y, node.Z])
        
        # KM.Expression.CArrayExpressionIO.Read(
        #     self.control_field, control_polygon
        # )

        ctrl_faces = []
        C0 = np.zeros((num_ctrl_verts, 3))
        X0 = np.zeros((num_fe_nodes, 3))
        fe_elements = []

        for element in self.control_polygon_model_part.Elements:
            geom = element.GetGeometry()
            face = [vidx for vidx in geom]
            ctrl_faces.append(face)

        for i, node in enumerate(self.control_polygon_model_part.Nodes):
            C0[i,:] = [node.X, node.Y, node.Z]

        for i, node in enumerate(self.controlled_model_part.Nodes):
            X0[i:0] = [node.X, node.Y, node.Z]

        for element in self.controlled_model_part.Elements:
            geom = element.GetGeometry()
            face = [vidx for vidx in geom]
            fe_elements.append(face)

        self.limit_surface_evaluator = CatmullClarkLimit(ctrl_faces, num_ctrl_verts, creases=None, boundary="edge_and_corner", isolation=self.max_subdiv_depth)

        # discretization-independent workflow by sensitivitiy weighting
        cfg = WeightingConfig(fe_area_weighting=True, cp_weighting=True, cp_weighting_type="consistent")    # "lumped" | "consistent"
        self.sds_mapper = SensitivityMapper(self.limit_surface_evaluator, C0, X0, fe_elements, cfg)

        import pdb
        pdb.set_trace()


        self.is_initialized = True
    
    def Check(self) -> None:
        pass

    def Finalize(self) -> None:
        pass

    def GetPhysicalKratosVariables(self) -> 'list[SupportedSensitivityFieldVariableTypes]':
        return [KOA.SHAPE]

    def GetEmptyField(self) -> KM.TensorAdaptors.DoubleTensorAdaptor:
        field = KM.TensorAdaptors.VariableTensorAdaptor(self.__GetPhysicalModelPart().Nodes, KOA.SHAPE)
        field.data[:] = 0.0
        return field

    def GetEmptyControlField(self) -> KM.TensorAdaptors.DoubleTensorAdaptor:
        field = KM.TensorAdaptors.VariableTensorAdaptor(self.__GetControlModelPart().Nodes, KOA.SHAPE)
        field.data[:] = 0.0
        return field

    def GetControlField(self) -> KM.TensorAdaptors.DoubleTensorAdaptor:
        return KM.TensorAdaptors.DoubleTensorAdaptor(self.control_field)
    
    def GetPhysicalField(self) -> KM.TensorAdaptors.DoubleTensorAdaptor:
            physical_shape_field = KM.TensorAdaptors.NodePositionTensorAdaptor(self.__GetPhysicalModelPart().Nodes, KM.Configuration.Initial)
            physical_shape_field.CollectData()
            return physical_shape_field

    @time_decorator(methodName="GetName")
    # def MapGradient(self, physical_gradient_variable_container_expression_map: 'dict[SupportedSensitivityFieldVariableTypes, ContainerExpressionTypes]') -> ContainerExpressionTypes:
    def MapGradient(self, physical_variable_gradient_map: 'dict[SupportedSensitivityFieldVariableTypes, KM.TensorAdaptors.DoubleTensorAdaptor]') -> KM.TensorAdaptors.DoubleTensorAdaptor:
        keys = physical_variable_gradient_map.keys()
        if len(keys) != 1:
            raise RuntimeError(f"Provided more than required gradient fields for control \"{self.GetName()}\". Following are the variables:\n\t" + "\n\t".join([k.Name() for k in keys]))
        if KOA.SHAPE not in keys:
            raise RuntimeError(f"The required gradient for control \"{self.GetName()}\" w.r.t. {KOA.SHAPE.Name()} not found. Followings are the variables:\n\t" + "\n\t".join([k.Name() for k in keys]))

        physical_gradient = physical_variable_gradient_map[KOA.SHAPE]
        if physical_gradient.GetContainer() != self.__GetPhysicalModelPart().Nodes:
            raise RuntimeError(f"Gradients for the required element container not found for control \"{self.GetName()}\". [ required model part name: {self.controlled_model_part.FullName()}, given model part name: {physical_gradient.GetModelPart().FullName()} ]")
        
        cp_gradient = self.sds_mapper.MapBackward(physical_gradient) # physical_gradient should be a np.array

        return self.__ExtractDesignSurfaceData(cp_gradient, self.__GetPhysicalModelPart().Nodes)

    @time_decorator(methodName="GetName")
    def Update(self, new_control_field: KM.TensorAdaptors.DoubleTensorAdaptor) -> bool:
        
        if new_control_field.GetContainer() != self.__GetPhysicalModelPart().Nodes:
            raise RuntimeError(f"Updates for the required element container not found for control \"{self.GetName()}\". [ required model part name: {self.control_polygon_model_part.FullName()}, given model part name: {new_control_field.GetModelPart().FullName()} ]")

        control_update = KM.TensorAdaptors.DoubleTensorAdaptor(new_control_field)
        control_update.data = new_control_field.data - self.control_field.data
        if not math.isclose(np.linalg.norm(control_update.data), 0.0, abs_tol=1e-16):
            # update the control SHAPE field
            self.control_field.data[:] = new_control_field.data[:]
            # now update the physical field
            if self.map_updates:
                self._UpdateAndOutputFields(control_update)
            else:
                self._UpdateAndOutputFields(new_control_field)

            self.sds_mapper.Refresh(new_control_field)

            return True
        return False  

    def _UpdateAndOutputFields(self, control_update: KM.TensorAdaptors.DoubleTensorAdaptor) -> None:
        # compute the shape update
        if self.mesh_motion_solver_type == "filter_based":
            shape_update = self.sds_mapper.MapForward(control_update)
        else:
            current_shape = self.GetPhysicalField()
            new_shape = self.sds_mapper.MapForward(self.__ExtractDesignSurfaceData(control_update, self.control_polygon_model_part.Nodes))
            shape_update = new_shape - current_shape
        # now update the shape
        self._UpdateMesh(shape_update)

        # now output the fields
        un_buffered_data = ComponentDataView(self, self.optimization_problem).GetUnBufferedData()
        un_buffered_data.SetValue("shape_update", shape_update,overwrite=True)
        if self.output_all_fields:
            un_buffered_data.SetValue("shape_control", self.control_field.Clone(), overwrite=True)
            un_buffered_data.SetValue("shape_control_update", control_update.Clone(), overwrite=True)

    
    def _UpdateMesh(self, shape_update: KM.TensorAdaptors.DoubleTensorAdaptor) -> None:
        if self.mesh_motion_solver_type != "none":
            if not self.__mesh_moving_analysis is None:
                mm_computing_model_part: KM.ModelPart = self.__mesh_moving_analysis._GetSolver().GetComputingModelPart()
                time_before_update = mm_computing_model_part.ProcessInfo.GetValue(KM.TIME)
                step_before_update = mm_computing_model_part.ProcessInfo.GetValue(KM.STEP)
                delta_time_before_update = mm_computing_model_part.ProcessInfo.GetValue(KM.DELTA_TIME)

                # Reset step/time iterators such that they match the current iteration after calling RunSolutionLoop (which internally calls CloneTimeStep)
                mm_computing_model_part.ProcessInfo.SetValue(KM.STEP, step_before_update-1)
                mm_computing_model_part.ProcessInfo.SetValue(KM.TIME, time_before_update-1)
                mm_computing_model_part.ProcessInfo.SetValue(KM.DELTA_TIME, 0)

                # first reset the MESH_DISPLACEMENTS
                KM.VariableUtils().SetHistoricalVariableToZero(KM.MESH_DISPLACEMENT, mm_computing_model_part.Nodes)

                # assign the design surface MESH_DISPLACEMENTS
                KM.TensorAdaptors.HistoricalVariableTensorAdaptor(shape_update, KM.MESH_DISPLACEMENT, copy=False).StoreData()

                # since we know that the nodes in the shape_update model part needs to be fixed to correctly
                # compute the MESH_DISPLACEMENT. We Only do that in here by first freeing all the MESH_DISPLACEMENT
                # dofs, then followed by fixing the shape_update model part nodes' MESH_DISPLACEMENTs. If further
                # boundaries needs fixing, then they need to be specified in the mesh_motion_solver settings
                # using fix_vector_variable_process.
                mesh_displacement_comps = [KM.MESH_DISPLACEMENT_X, KM.MESH_DISPLACEMENT_Y, KM.MESH_DISPLACEMENT_Z]
                for i_comp, mesh_displacement_var in enumerate(mesh_displacement_comps):
                    # first free the mesh displacement component
                    KM.VariableUtils().ApplyFixity(mesh_displacement_var, False, mm_computing_model_part.Nodes)
                    # now fix the design surface component
                    KM.VariableUtils().ApplyFixity(mesh_displacement_var, True, shape_update.GetContainer())
                    # now fix boundary condition components
                    model_parts = self.filter.GetBoundaryConditions()
                    for model_part in model_parts[i_comp]:
                        KM.VariableUtils().ApplyFixity(mesh_displacement_var, True, model_part.Nodes)

                # solve for the volume mesh displacements
                if not self.__mesh_moving_analysis.time < self.__mesh_moving_analysis.end_time:
                    self.__mesh_moving_analysis.end_time += 1
                self.__mesh_moving_analysis.RunSolutionLoop()

                mesh_displacement_field = KM.TensorAdaptors.HistoricalVariableTensorAdaptor(self.model_part_operation.GetRootModelPart().Nodes, KM.MESH_DISPLACEMENT)
                mesh_displacement_field.CollectData()

                mm_computing_model_part.ProcessInfo.SetValue(KM.STEP, step_before_update)
                mm_computing_model_part.ProcessInfo.SetValue(KM.TIME, time_before_update)
                mm_computing_model_part.ProcessInfo.SetValue(KM.DELTA_TIME, delta_time_before_update)
            else:
                # filter based mesh motion is used. Hence read the value from the filter. then the shape update is the mesh displacement
                mesh_displacement_field = shape_update

            # a mesh motion is solved (either by mesh motion solver or the filter), and MESH_DISPLACEMENT variable is filled
            # Hence, update the coords
            physical_field = KM.TensorAdaptors.NodePositionTensorAdaptor(mesh_displacement_field.GetContainer(), KM.Configuration.Initial)
            physical_field.CollectData()
            physical_field.data += mesh_displacement_field.data

            KM.TensorAdaptors.NodePositionTensorAdaptor(physical_field, KM.Configuration.Initial, copy=False).StoreData()
            KM.TensorAdaptors.NodePositionTensorAdaptor(physical_field, KM.Configuration.Current, copy=False).StoreData()
            KM.Logger.PrintInfo(self.__class__.__name__, "Applied MESH_DISPLACEMENT to the mesh.")
        else:
            # no mesh motion is preferred, hence only updating the design field
            physical_field = self.GetPhysicalField()
            physical_field.data += shape_update.data
            KM.TensorAdaptors.NodePositionTensorAdaptor(physical_field, KM.Configuration.Initial, copy=False).StoreData()
            KM.TensorAdaptors.NodePositionTensorAdaptor(physical_field, KM.Configuration.Current, copy=False).StoreData()

    def __GetPhysicalModelPart(self) -> KM.ModelPart:
            if self.mesh_motion_solver_type == "none":
                # this control does not require mesh_motion, hence this does not
                # have any influence on the volume domain. So the physical model part
                # is the controlled model part
                return self.controlled_model_part
            else:
                # this is the case where mesh motion is required, that means this control will control the
                # whole domain by moving its internal nodes because, the controlled model part represents
                # a surface of the volume domain. hence the physical field should be the whole
                # model part
                return self.controlled_model_part.GetRootModelPart()

    def __GetControlModelPart(self) -> KM.ModelPart:
        if self.mesh_motion_solver_type == "none":
            # this control does not require mesh_motion, hence this does not
            # have any influence on the volume domain. So the physical model part
            # is the controlled model part
            return self.control_polygon_model_part
        else:
            # this is the case where mesh motion is required, that means this control will control the
            # whole domain by moving its internal nodes because, the controlled model part represents
            # a surface of the volume domain. hence the physical field should be the whole
            # model part
            return self.control_polygon_model_part.GetRootModelPart()
            

    def __ExtractDesignSurfaceData(self, tensor_adaptor: KM.TensorAdaptors.DoubleTensorAdaptor, nodes_container: KM.NodesArray) -> KM.TensorAdaptors.DoubleTensorAdaptor:
        """\
        @brief This method is used to extract data from model part to @ref TensorAdaptor.

        @details If the nodes container used in the @p tensor_adaptor is different from the @p nodes_container
                    then, this method extracts values from the nodes of the container into the @p tensor_adaptor
                    to a @ref TensorAdaptor having @p nodes_container as the nodes.

                    Eg:
                    This is required, if mesh motion based filters are used in the filtering, then
                    smoothened update from filtering will be computed on the whole domain including the design surface.
                    But, for computation of the shape_update and checking it if it actually changes the design surface, first
                    we need to get only the design surface update. Hence, this method is used.

        @param tensor_adaptor (Kratos.TensorAdaptors.DoubleTensorAdaptor): @ref TensorAdaptor with the data.
        @param nodes_container (Kratos.NodesArray): list of nodes on which you needs data transferred.
        @returns: @ref TensorAdaptor having the @p nodes_container as the container, having values extracted from corresponding nodes in the container of @p tensor_adaptor .
        """
        if nodes_container != tensor_adaptor.GetContainer():
            KM.VariableUtils().SetNonHistoricalVariableToZero(KOA.SHAPE, tensor_adaptor.GetContainer())
            KM.VariableUtils().SetNonHistoricalVariableToZero(KOA.SHAPE, nodes_container)

            KM.TensorAdaptors.VariableTensorAdaptor(tensor_adaptor, KOA.SHAPE, copy=False).StoreData()
            ta = KM.TensorAdaptors.VariableTensorAdaptor(nodes_container, KOA.SHAPE)
            ta.CollectData()
            return ta
        else:
            return tensor_adaptor

    def __str__(self) -> str:
        return f"Control [type = {self.__class__.__name__}, name = {self.GetName()}, model part name = {self.model_part.FullName()}, control variable = SHAPE ]"
