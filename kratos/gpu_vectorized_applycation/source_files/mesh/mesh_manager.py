"""
This class collect the physics mesh presented.

MeshManager: builds once the mesh data of every physics (PhysicsMesh) and of the interfaces between physics (InterfaceMesh).

- Static mesh (no ALE): everything is built in the constructor and afterwards only read.
- Every physics numbers its own nodes 0 .. n_nodes-1: the nodes of its volume elements, sorted by Kratos Id.
  PhysicsMesh.node_ids maps the local indices back to the Kratos node Ids.
- Build it after the base AnalysisStage Initialize: the modelers have read the mdpa.
- The boundary (faces of only one element) is computed once from the connectivity: the boundary conditions point to it.
- The arrays are computed on the host (NumPy, float64) and moved once with the ComputationalUtilities object
  (device and float precision of the JSON). node_ids stays on the host.
- Only linear simplices: triangles/tetrahedra (volume) and lines/triangles (boundary faces).
- The Kratos tensor adaptors need a geometry container: the volume is put in a sub model part of the root model part,
  named GPU_<PHYSICS>_VOLUME.
"""
import numpy as np
import KratosMultiphysics as KM

# Note: import path to be fixed once the location of the package is decided
from boundary_condition_definition import EDGE_CONDITION_TYPES, ConditionType
from mesh.physics_mesh import BoundaryFaces, PhysicsMesh


class MeshManager():

    def __init__(self, model, physics_model_part_names, interfaces, dim, utilities):
        #This emulates the design of c++(a priori we know which attributes the class has)
        self._DeclareAttributes()

        self.utilities  = utilities  # ComputationalUtilities: device (xp), float_dtype, index_dtype, transfers
        self.dim        = dim
        self.n_in_el    = dim + 1    # nodes of a volume element (linear triangle or tetrahedron)
        self.n_in_face  = dim        # nodes of a boundary face (linear line or triangle)
        self.meshes     = {physics: self._BuildPhysicsMesh(physics, model.GetModelPart(name))
                           for physics, name in physics_model_part_names.items()}

        self.interfaces = {interface: self._BuildInterfaceMesh(interface) for interface in interfaces}

    def GetMesh(self, physics):
        return self.meshes[physics]

    def GetInterface(self, interface):
        return self.interfaces[interface]

    #------------------------ Physics mesh (volume) ------------------------#
    def _BuildPhysicsMesh(self, physics, model_part):
        root = model_part.GetRootModelPart()

        # Volume geometries of this physics
        volume_ids = []
        for g in model_part.Geometries:
            if len(g) == self.n_in_el:
                volume_ids.append(g.Id)
            elif len(g) != self.n_in_face:
                raise Exception(f"Only linear simplices are supported! Geometry with Id {g.Id} has {len(g)} nodes, expected {self.n_in_face} (face) or {self.n_in_el} (volume).")
        if len(volume_ids) == 0:
            raise Exception(f"Model part '{model_part.FullName()}' of physics '{physics.name}' has no volume geometries.")
        volume_mp = self._CreateGeometrySubModelPart(root, f"GPU_{physics.name}_VOLUME", volume_ids)

        # Local numbering: the nodes of the volume elements, sorted by Kratos Id
        connectivity_ids    = self._CollectConnectivityIds(volume_mp)
        node_ids            = np.unique(connectivity_ids)
        connectivity        = self._ComputeLocalIndices(node_ids, connectivity_ids)
        n_nodes             = node_ids.size

        # Geometry of the linear simplices (one Gauss point is exact: constant gradients)
        DN                  = self._CollectShapeFunctionDerivatives(volume_mp)
        elemental_volumes   = self._CollectDomainSizes(volume_mp)
        N                   = np.full(self.n_in_el, 1.0 / self.n_in_el)
        h                   = np.mean(1.0 / np.linalg.norm(DN, axis=2), axis=1)

        # Lumped mass M_L_i = \int_\Omega N_i d\Omega = sum of vol_e / n_in_el over the elements containing node i
        lumped_mass         = np.bincount(connectivity.ravel(), weights=np.repeat(elemental_volumes / self.n_in_el, self.n_in_el), minlength=n_nodes)

        # Boundary \partial\Omega: from the connectivity, it does not need the faces of the mdpa
        boundary_faces      = self._BuildBoundaryFaces(root, node_ids, connectivity)

        # Host -> device: floats in the precision of the JSON, indices in index_dtype
        to_device = self.utilities.ToDevice
        index     = self.utilities.index_dtype
        return PhysicsMesh(
            n_nodes             = n_nodes,
            node_ids            = node_ids,
            connectivity        = to_device(connectivity, dtype=index),
            DN                  = to_device(DN),
            N                   = to_device(N),
            elemental_volumes   = to_device(elemental_volumes),
            h                   = to_device(h),
            lumped_mass         = to_device(lumped_mass),
            inverse_lumped_mass = to_device(1.0 / lumped_mass),
            boundary_faces      = boundary_faces)

    #------------------------ Boundary faces ------------------------#
    def _BuildBoundaryFaces(self, root, node_ids, connectivity):
        # \partial\Omega: faces of only one element; areas from the node coordinates
        faces       = self._FindBoundaryFaces(connectivity)
        areas       = self._ComputeFaceAreas(self._CollectNodeCoordinates(root, node_ids)[faces])

        # Host -> device: floats in the precision of the JSON, indices in index_dtype
        to_device   = self.utilities.ToDevice
        index       = self.utilities.index_dtype
        return BoundaryFaces(
            node_indices        = to_device(np.unique(faces), dtype=index),
            connectivity        = to_device(faces, dtype=index),
            areas               = to_device(areas))

    def _FindBoundaryFaces(self, connectivity):
        # Faces of the simplices (one node left out each time) that belong to only one element, local node indices
        faces          = np.concatenate([np.delete(connectivity, i, axis=1) for i in range(self.n_in_el)])
        faces          = np.sort(faces, axis=1)
        unique, counts = np.unique(faces, axis=0, return_counts=True)
        return unique[counts == 1]

    def _ComputeFaceAreas(self, coordinates):
        # Length of the lines (2D), area of the triangles (3D); coordinates (n_faces, n_in_face, dim)
        edges = coordinates[:, 1:] - coordinates[:, :1]
        if self.dim == 2:
            return np.linalg.norm(edges[:, 0], axis=1)
        return 0.5 * np.linalg.norm(np.cross(edges[:, 0], edges[:, 1]), axis=1)

    #------------------------ Boundary conditions ------------------------#
    def SetConditionSupport(self, physics, condition):
        # Nodes of its sub model part (sorted by Id, as the local numbering); edge conditions: the boundary and its faces; VOLUME_RHS: weights
        mesh         = self.meshes[physics]
        model_part   = condition.model_part
        kratos_ids   = np.array([node.Id for node in model_part.Nodes], dtype=np.int64)
        node_indices = self._ComputeLocalIndices(mesh.node_ids, kratos_ids)
        condition.SetNodes(self.utilities.ToDevice(node_indices, dtype=self.utilities.index_dtype))
        if condition.condition_type in EDGE_CONDITION_TYPES:
            condition.SetBoundary(mesh.boundary_faces, self._FindConditionFaces(mesh, node_indices))
        elif condition.condition_type == ConditionType.VOLUME_RHS:
            condition.SetElementWeights(self._ComputeConditionElementWeights(model_part, kratos_ids))

    def CheckBoundaryCoverage(self, physics, conditions, model_part):
        # Every face of the boundary must have a condition: marked by the face_indices of the edge conditions
        mesh    = self.meshes[physics]
        faces   = self.utilities.ToHost(mesh.boundary_faces.connectivity)
        covered = np.zeros(faces.shape[0], dtype=bool)
        for condition in conditions:
            if condition.condition_type in EDGE_CONDITION_TYPES:
                covered[self.utilities.ToHost(condition.face_indices)] = True
        if not covered.all():
            uncovered_ids = mesh.node_ids[faces[~covered]]
            parts         = self._FindSubModelPartsOfFaces(model_part, uncovered_ids)
            raise Exception(f"Physics '{physics.name}': {int((~covered).sum())} boundary edges have no boundary condition (sub model parts: {parts}). "
                            f"Every edge needs one, e.g. a zero flux (FACE_HEAT_FLUX = 0) for an adiabatic wall or an outflow.")

    def _FindConditionFaces(self, mesh, node_indices):
        # Faces of the boundary with all their nodes in the condition (a corner node alone does not take the neighbouring face)
        is_node               = np.zeros(mesh.n_nodes, dtype=bool)
        is_node[node_indices] = True
        face_indices          = np.flatnonzero(is_node[self.utilities.ToHost(mesh.boundary_faces.connectivity)].all(axis=1))
        return self.utilities.ToDevice(face_indices, dtype=self.utilities.index_dtype)

    def _ComputeConditionElementWeights(self, model_part, kratos_ids):
        # \int_\Omega N_i over the elements of its sub model part, ordered as its nodes
        element_ids = self._CollectConditionConnectivityIds(model_part, self.n_in_el, "elements")
        volumes     = self._CollectDomainSizes(model_part)
        positions   = np.searchsorted(kratos_ids, element_ids)
        weights     = np.bincount(positions.ravel(), weights=np.repeat(volumes / self.n_in_el, self.n_in_el), minlength=kratos_ids.size)
        return self.utilities.ToDevice(weights)

    def _CollectConditionConnectivityIds(self, model_part, n_nodes, kind):
        if len(model_part.Geometries) == 0 or any(len(g) != n_nodes for g in model_part.Geometries):
            raise Exception(f"Sub model part '{model_part.FullName()}' must only contain {kind} ({n_nodes} nodes per geometry).")
        return self._CollectConnectivityIds(model_part)

    def _FindSubModelPartsOfFaces(self, model_part, face_node_ids):
        # Sub model parts of the root that contain the uncovered faces (the physics volume and the GPU ones are left out)
        names = []
        for sub_model_part in model_part.GetRootModelPart().SubModelParts:
            if sub_model_part.Name.startswith("GPU_") or sub_model_part.FullName() == model_part.FullName():
                continue
            ids = np.array([node.Id for node in sub_model_part.Nodes], dtype=np.int64)
            if ids.size and np.isin(face_node_ids, ids).all(axis=1).any():
                names.append(sub_model_part.FullName())
        return names

    #------------------------ Interfaces ------------------------#
    def _BuildInterfaceMesh(self, interface):
        # Pairs the interface nodes of the two physics of INTERFACE_PHYSICS[interface]
        # Note that the pairing depends on how the mesh is created (one shared node or two nodes at the same position): pending
        raise NotImplementedError(f"Interface '{interface.name}' cannot be built yet: the pairing of the interface nodes is pending.")

    #------------------------ Kratos tensor adaptors (host arrays) ------------------------#
    def _CreateGeometrySubModelPart(self, root, name, geometry_ids):
        if root.HasSubModelPart(name):
            raise Exception(f"Sub model part '{name}' already exists in '{root.Name}': the MeshManager must be built once per model.")
        sub_model_part = root.CreateSubModelPart(name)
        sub_model_part.AddGeometries(geometry_ids)
        return sub_model_part

    def _CollectConnectivityIds(self, model_part):
        adaptor = KM.TensorAdaptors.ConnectivityIdsTensorAdaptor(model_part.Geometries)
        adaptor.CollectData()
        return np.asarray(adaptor.data, dtype=np.int64)

    def _CollectShapeFunctionDerivatives(self, model_part):
        # Physical shape function derivatives (the adaptor applies the Jacobian), shape (n_el, n_in_el, dim)
        adaptor = KM.TensorAdaptors.GeometriesTensorAdaptor(
            model_part.Geometries,
            KM.TensorAdaptors.GeometriesTensorAdaptor.DatumType.ShapeFunctionDerivatives,
            KM.GeometryData.IntegrationMethod.GI_GAUSS_1)
        adaptor.CollectData()
        return np.squeeze(np.asarray(adaptor.data), axis=1)

    def _CollectDomainSizes(self, model_part):
        # Area (2D) or volume (3D) of the elements, length (2D) or area (3D) of the faces
        adaptor = KM.TensorAdaptors.GeometryMetricsTensorAdaptor(
            model_part.Geometries,
            KM.TensorAdaptors.GeometryMetricsTensorAdaptor.Metric.DomainSize)
        adaptor.CollectData()
        return np.asarray(adaptor.data, dtype=np.float64)

    def _CollectNodeCoordinates(self, root, node_ids):
        # Coordinates of the physics nodes, shape (n_nodes, dim). The root nodes are sorted by Id
        adaptor  = KM.TensorAdaptors.NodePositionTensorAdaptor(root.Nodes, KM.Configuration.Current)
        adaptor.CollectData()
        root_ids = np.array([node.Id for node in root.Nodes], dtype=np.int64)
        return np.asarray(adaptor.data, dtype=np.float64)[np.searchsorted(root_ids, node_ids), :self.dim]

    def _ComputeLocalIndices(self, node_ids, kratos_ids):
        # Kratos node Ids -> local indices (node_ids is sorted)
        local_indices = np.searchsorted(node_ids, kratos_ids)
        if np.any(node_ids[np.minimum(local_indices, node_ids.size - 1)] != kratos_ids):
            raise Exception("A face or element node does not belong to the volume nodes of this physics.")
        self.utilities.CheckIndexRange(node_ids.size)
        return local_indices

    # Attributes (all of them, no exceptions)
    def _DeclareAttributes(self):
        self.utilities  = None    # ComputationalUtilities
        self.dim        = None    # int: 2 or 3
        self.n_in_el    = None    # int: nodes of a volume element (dim + 1)
        self.n_in_face  = None    # int: nodes of a boundary face (dim)
        self.meshes     = None    # dict: Physics   -> PhysicsMesh
        self.interfaces = None    # dict: Interface -> InterfaceMesh
