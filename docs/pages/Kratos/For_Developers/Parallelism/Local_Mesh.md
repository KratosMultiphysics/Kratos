---
title: LocalMesh() in MPI
keywords: LocalMesh, GhostMesh, InterfaceMesh, PARTITION_INDEX
tags: [Local_Mesh.md]
sidebar: kratos_for_developers
summary: How to identify owned nodes and refresh the communicator after a mesh edit.
---

For a distributed root model part, `model_part.GetCommunicator().LocalMesh()` includes **all nodes owned by this rank**, even those away from partition boundaries.

## Which entities belong to each mesh?

After [ParallelFillCommunicator](https://github.com/KratosMultiphysics/Kratos/blob/master/kratos/mpi/utilities/parallel_fill_communicator.cpp) runs, use `comm = model_part.GetCommunicator()` to inspect the node sets on each rank.

| Container | Nodes on this rank |
| --- | --- |
| `model_part.Nodes` | All nodes present on the rank, both owned and ghost |
| `comm.LocalMesh().Nodes` | Nodes whose historical `PARTITION_INDEX` equals this rank |
| `comm.GhostMesh().Nodes` | Copies of nodes owned by other ranks |
| `comm.InterfaceMesh().Nodes` | Shared nodes, including both owned nodes and ghost copies |

To get just the owned nodes sent to one neighbour, use `comm.LocalMesh(color).Nodes` with that neighbour's communication color.

`comm.LocalMesh().Elements` and `comm.LocalMesh().Conditions` include **all elements and conditions in the model part on this rank** at the time of the fill. An element can use a ghost node and still be local. This is why [ModelPartIO](https://github.com/KratosMultiphysics/Kratos/blob/master/kratos/sources/model_part_io.cpp) assigns both containers when reading `CommunicatorData`.

## When to rebuild

The root model part and its MPI local mesh have separate containers that refer to the same entities. `CreateNewNode` and `CreateNewElement` update only the model part. Rebuild after such additions, after removals that leave the communicator unchanged, or when node ownership changes.

1. Ensure each shared node exists on its owner and all copies have the same `PARTITION_INDEX`.
2. Run `ParallelFillCommunicator(model_part, data_comm).Execute()` on **every rank** in the data communicator, even if only one rank edited the mesh.
3. Call `model_part.GetCommunicator()` again before using the meshes. The fill replaces the communicator.

Changing a field value such as temperature leaves mesh membership unchanged. Synchronize the value if ghost copies need it.

## Two-rank example

Rank 0 owns nodes 1 and 2. Rank 1 uses a ghost copy of node 2 and owns node 3. Save the following as `local_mesh.py` and run `mpiexec -n 2 python3 local_mesh.py --using-mpi` with an MPI build of Kratos.

```python
import KratosMultiphysics as KM
import KratosMultiphysics.mpi as MPI

data_comm = KM.ParallelEnvironment.GetDefaultDataCommunicator()
if data_comm.Size() != 2:
    raise RuntimeError("Run this example with two MPI ranks.")

rank = data_comm.Rank()
model = KM.Model()
model_part = model.CreateModelPart("Line")
model_part.AddNodalSolutionStepVariable(KM.PARTITION_INDEX)
properties = model_part.CreateNewProperties(1)


def add_node(node_id, owner):
    node = model_part.CreateNewNode(node_id, float(node_id), 0.0, 0.0)
    node.SetSolutionStepValue(KM.PARTITION_INDEX, owner)


def ids(entities):
    return sorted(entity.Id for entity in entities)


def show_ids(stage):
    comm = model_part.GetCommunicator()
    local = comm.LocalMesh()
    print(f"{stage} {rank} {ids(model_part.Nodes)} {ids(local.Nodes)} "
          f"{ids(comm.GhostMesh().Nodes)} {ids(comm.InterfaceMesh().Nodes)} "
          f"{ids(model_part.Elements)} {ids(local.Elements)}", flush=True)


if rank == 0:
    add_node(1, 0)
    add_node(2, 0)
    model_part.CreateNewElement("Element2D2N", 10, [1, 2], properties)
else:
    add_node(2, 0)
    add_node(3, 1)
    model_part.CreateNewElement("Element2D2N", 20, [2, 3], properties)

MPI.ParallelFillCommunicator(model_part, data_comm).Execute()
show_ids("Initial")

if rank == 1:
    add_node(4, 1)
    model_part.CreateNewElement("Element2D2N", 30, [3, 4], properties)
show_ids("Edited")

MPI.ParallelFillCommunicator(model_part, data_comm).Execute()
show_ids("Refilled")
```
{: data-lang="Python"}

Each output line corresponds to one row. The ranks may print in either order.

| Stage | Rank | Model part nodes | Local nodes | Ghost nodes | Interface nodes | Model part elements | Local elements |
| --- | --- | --- | --- | --- | --- | --- | --- |
| Initial | 0 | [1, 2] | [1, 2] | [] | [2] | [10] | [10] |
| Initial | 1 | [2, 3] | [3] | [2] | [2] | [20] | [20] |
| Edited | 0 | [1, 2] | [1, 2] | [] | [2] | [10] | [10] |
| Edited | 1 | [2, 3, 4] | [3] | [2] | [2] | [20, 30] | [20] |
| Refilled | 0 | [1, 2] | [1, 2] | [] | [2] | [10] | [10] |
| Refilled | 1 | [2, 3, 4] | [3, 4] | [2] | [2] | [20, 30] | [20, 30] |

Node 2 belongs to the interface on both ranks, but only rank 0 owns it. On rank 1, node 4 and element 30 appear immediately in the model part. A loop over `LocalMesh().Elements` misses element 30 until both ranks refill the communicator.
