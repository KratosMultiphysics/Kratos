"""
Physics mesh: Allocates hte mesh information related to a singel physical problem
listed in problme_variables_py:

supported physical problems:
    Fluid
    Heat

Containers only: they are built once by the MeshManager (static mesh, no ALE) and afterwards only read.
The node indices are local to each physics: 0 .. n_nodes-1 (node_ids maps them back to the Kratos node Ids).
"""
from dataclasses import dataclass

#The most similar class in Kratos is indeed ModelSubPart and ModelPart respectively.
#Note that these are a pure Geometrical reference. Do not get confuse with BoudnaryCondition base which a

@dataclass(frozen=True)
class BoundaryFaces:
    node_indices        : object    # (n_bnd_nodes,)          local indices of the nodes on this boundary, int32
    connectivity        : object    # (n_faces, n_in_face)    local node indices, int32 (sorted in every face: no orientation)
    areas               : object    # (n_faces,)              length (2D) or area (3D) of each face


@dataclass(frozen=True)
class PhysicsMesh:
    n_nodes             : int
    node_ids            : object    # (n_nodes,)              host (NumPy): local index -> Kratos node Id
    connectivity        : object    # (n_el, n_in_el)         local node indices, int32
    DN                  : object    # (n_el, n_in_el, dim)    shape function derivatives (constant in linear simplices)
    N                   : object    # (n_in_el,)              shape functions at the single Gauss point
    elemental_volumes   : object    # (n_el,)                 area (2D) or volume (3D) of each element
    h                   : object    # (n_el,)                 element size
    lumped_mass         : object    # (n_nodes,)              M_L
    inverse_lumped_mass : object    # (n_nodes,)              M_L^-1
    boundary_faces      : BoundaryFaces    # \partial\Omega: faces of only one element (the boundary conditions point to it)

@dataclass(frozen=True)
class InterfaceMesh:
    sides               : dict      # Physics -> BoundaryFaces; node_indices are paired: entry k on both sides is the same point
