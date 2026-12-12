from collections import namedtuple
from KratosMultiphysics.KratosUnittest import isclose
from math import exp
from itertools import chain


import KratosMultiphysics as Kratos
import KratosMultiphysics.mpi as KratosMPI
import KratosMultiphysics.KratosUnittest as UnitTest


class TestMesh:
    """An embedded test mdpa."""

    def __init__(self):
        MeshNode = namedtuple('MeshNode', ['Id', 'X', 'Y', 'Z'])
        self.nodes = [
            MeshNode(1, 0.00000, 0.00000, 0.00000),
            MeshNode(2, 1.00000, 1.00000, 0.00000),
            MeshNode(3, 1.00000, 1.00000, 0.00000),
            MeshNode(4, 0.00000, 0.00000, 0.00000),
            MeshNode(5, 2.00000, 1.00000, 0.00000),
            MeshNode(6, 2.00000, 0.00000, 0.00000),
            MeshNode(7, 3.00000, 1.00000, 0.00000),
            MeshNode(8, 3.00000, 0.00000, 0.00000),
        ]
        MeshElement = namedtuple(
            'MeshElement', ['Name', 'Id', 'NodeIds', 'PropertyId'])
        self.elements = [
            MeshElement('Element2D3N', 1, [1, 3, 4], 0),
            MeshElement('Element2D3N', 2, [1, 2, 3], 0),
            MeshElement('Element2D3N', 3, [2, 6, 3], 0),
            MeshElement('Element2D3N', 4, [2, 5, 6], 0),
            MeshElement('Element2D3N', 5, [5, 8, 6], 0),
            MeshElement('Element2D3N', 6, [5, 7, 8], 0),
        ]

    def LocalElements(self):
        """Return a sequence of elements for creation on the current process.

        Currently there is at most one element per process for testing.
        """
        mpi_comm = Kratos.DataCommunicator.GetDefault()
        if mpi_comm.Rank() < len(self.elements):
            yield self.elements[mpi_comm.Rank()]
        else:
            return

    def LocalNodes(self):
        """Return a set of nodes for creation on the current process."""
        connectivities = (el.NodeIds for el in self.LocalElements())
        nodes = (self.nodes[i-1] for i in chain(*connectivities))
        return set(nodes)

    def PartitionIndex(self, node_id):
        """Return the partition index for the given node id."""
        def predicate(el): return node_id in el.NodeIds
        try:
            return next(filter(predicate, self.elements)).Id - 1
        except StopIteration:
            return 0


def CreateLocalModelPart(model):
    model_part = model.CreateModelPart("LocalPart", 1)
    model_part.AddNodalSolutionStepVariable(Kratos.PRESSURE)
    model_part.AddNodalSolutionStepVariable(Kratos.PARTITION_INDEX)
    KratosMPI.ModelPartCommunicatorUtilities.SetMPICommunicator(model_part)
    model_part.SetBufferSize(1)
    prop = model_part.CreateNewProperties(0)
    mesh = TestMesh()
    for node in mesh.LocalNodes():
        model_part.CreateNewNode(node.Id, node.X, node.Y, node.Z)
    for el in mesh.LocalElements():
        model_part.CreateNewElement(el.Name, el.Id, el.NodeIds, prop)
    for node in model_part.Nodes:
        partition_index = mesh.PartitionIndex(node.Id)
        node.SetSolutionStepValue(Kratos.PARTITION_INDEX, partition_index)
    return model_part


def SetPressureOnLocalNodes(model_part, unary_func):
    mpi_comm = Kratos.DataCommunicator.GetDefault()
    for node in model_part.Nodes:
        partition_index = node.GetSolutionStepValue(Kratos.PARTITION_INDEX)
        if partition_index == mpi_comm.Rank():
            node.SetSolutionStepValue(Kratos.PRESSURE, unary_func(node))


def SetPressureOnAllNodes(model_part, unary_func):
    for node in model_part.Nodes:
        node.SetSolutionStepValue(Kratos.PRESSURE, unary_func(node))


class TestGatherModelPartUtility(UnitTest.TestCase):

    def setUp(self):
        self.model = Kratos.Model()
        self.model_part = CreateLocalModelPart(self.model)
        self.gather_model_part = self.model.CreateModelPart("GatherPart", 1)
        self.master_rank = 0
        self.mesh_id = 0
        self.gather_model_part_util = KratosMPI.GatherModelPartUtility(
            self.master_rank, self.model_part, self.mesh_id, self.gather_model_part)

    def test_gather_geometry(self):
        comm = self.model_part.GetCommunicator().GetDataCommunicator()
        gather_rank = comm.Size() - 1
        for node in self.model_part.Nodes:
            node.Z = 0.25 * node.Id
            node.AddDof(Kratos.PRESSURE)
            node.SetValue(Kratos.TEMPERATURE, 100.0)

        self.model_part.GetProperties()[0].SetValue(Kratos.DENSITY, 1000.0)
        for element in self.model_part.Elements:
            element.SetValue(Kratos.TEMPERATURE, 200.0)
            edge = [element.GetGeometry()[i].Id for i in (1, 0)]
            condition = self.model_part.CreateNewCondition(
                "LineCondition2D2N", element.Id, edge, element.Properties)
            condition.SetValue(Kratos.TEMPERATURE, 300.0)

        full = self.model.CreateModelPart("Full")
        KratosMPI.GatherModelPartUtility(gather_rank, self.model_part, full)
        geometry = self.model.CreateModelPart("Geometry")
        KratosMPI.GatherModelPartUtility.GatherGeometry(gather_rank, self.model_part, geometry)

        if comm.Rank() != gather_rank:
            self.assertEqual(geometry.NumberOfNodes(), 0)
            self.assertEqual(geometry.NumberOfElements(), 0)
            self.assertEqual(geometry.NumberOfConditions(), 0)
            return

        self.assertEqual(geometry.NumberOfNodes(), full.NumberOfNodes())
        self.assertFalse(geometry.HasNodalSolutionStepVariable(Kratos.PRESSURE))
        self.assertFalse(geometry.HasNodalSolutionStepVariable(Kratos.PARTITION_INDEX))
        for node in full.Nodes:
            copy = geometry.GetNode(node.Id)
            self.assertEqual((copy.X, copy.Y, copy.Z), (node.X, node.Y, node.Z))
            self.assertFalse(copy.HasDofFor(Kratos.PRESSURE))
            self.assertFalse(copy.Has(Kratos.TEMPERATURE))

        for entities, reference in ((geometry.Elements, full.Elements),
                                    (geometry.Conditions, full.Conditions)):
            self.assertEqual(len(entities), len(reference))
            for entity in reference:
                copy = entities[entity.Id]
                self.assertFalse(copy.Has(Kratos.TEMPERATURE))
                self.assertFalse(copy.Properties.Has(Kratos.DENSITY))
                actual = copy.GetGeometry()
                expected = entity.GetGeometry()
                self.assertEqual(actual.GetGeometryType(), expected.GetGeometryType())
                self.assertEqual([n.Id for n in actual], [n.Id for n in expected])
                for node in actual:
                    self.assertIs(node, geometry.GetNode(node.Id))

    def test_gather_geometry_uses_owner_coordinates(self):
        comm = self.model_part.GetCommunicator().GetDataCommunicator()
        if comm.Rank() < 2:
            self.model_part.CreateNewCondition(
                "LineCondition2D2N", 17, [3, 1], self.model_part.GetProperties()[0])
        for node in self.model_part.Nodes:
            # Shared nodes 1 and 3 have different owners, so neither rank can win by order.
            if node.Id == 1 and comm.Size() > 1:
                node.SetSolutionStepValue(Kratos.PARTITION_INDEX, 1)
            if node.GetSolutionStepValue(Kratos.PARTITION_INDEX) != comm.Rank():
                node.Z = -1.0

        geometry = self.model.CreateModelPart("Geometry")
        KratosMPI.GatherModelPartUtility.GatherGeometry(comm.Size() - 1, self.model_part, geometry)
        if comm.Rank() == comm.Size() - 1:
            self.assertGreater(geometry.NumberOfNodes(), 0)
            self.assertEqual(geometry.NumberOfConditions(), 1)
            self.assertEqual([n.Id for n in geometry.GetCondition(17).GetGeometry()], [3, 1])
            for node in geometry.Nodes:
                self.assertEqual(node.Z, 0.0)

    def test_gather_geometry_selected_mesh_with_empty_ranks(self):
        comm = self.model_part.GetCommunicator().GetDataCommunicator()
        self.model_part.GetMesh(1)
        if comm.Rank() == 0:
            self.model_part.AddNode(self.model_part.GetNode(4), 1)

        geometry = self.model.CreateModelPart("Geometry")
        KratosMPI.GatherModelPartUtility.GatherGeometry(
            comm.Size() - 1, self.model_part, geometry, mesh_id=1)
        expected_ids = [4] if comm.Rank() == comm.Size() - 1 else []
        self.assertEqual([node.Id for node in geometry.Nodes], expected_ids)
        self.assertEqual(geometry.NumberOfElements(), 0)
        self.assertEqual(geometry.NumberOfConditions(), 0)

    def testGatherOnMaster(self):
        mpi_comm = Kratos.DataCommunicator.GetDefault()
        def test_func(node): return exp(-float(node.Id))
        SetPressureOnLocalNodes(
            self.model_part, unary_func=test_func)
        self.gather_model_part_util.GatherOnMaster(Kratos.PRESSURE)
        if mpi_comm.Rank() == self.master_rank:
            node_checks = (
                isclose(node.GetSolutionStepValue(Kratos.PRESSURE),
                        test_func(node)) for node in self.gather_model_part.Nodes
            )
            ok = min(node_checks, default=True)
            self.assertTrue(ok)
        mpi_comm.Barrier()

    def testScatterFromMaster(self):
        mpi_comm = Kratos.DataCommunicator.GetDefault()
        def test_func(node): return exp(float(node.Id))
        if mpi_comm.Rank() == self.master_rank:
            SetPressureOnAllNodes(
                self.gather_model_part, unary_func=test_func)
        self.gather_model_part_util.ScatterFromMaster(Kratos.PRESSURE)
        node_checks = (
            isclose(node.GetSolutionStepValue(Kratos.PRESSURE),
                    test_func(node)) for node in self.model_part.Nodes
        )
        ok = min(node_checks, default=True)
        self.assertTrue(ok)
        mpi_comm.Barrier()


def main():
    UnitTest.main()


if __name__ == '__main__':
    main()
