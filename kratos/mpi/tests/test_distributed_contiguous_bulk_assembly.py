#    |  /           |
#    ' /   __| _` | __|  _ \   __|
#    . \  |   (   | |   (   |\__ `
#   _|\_\_|  \__,_|\__|\___/ ____/
#                   Multi-Physics
#
#  License:         BSD License
#                   Kratos default license: kratos/license.txt
#
#  Main authors:    Riccardo Rossi

import KratosMultiphysics.KratosUnittest as KratosUnittest
import KratosMultiphysics
import KratosMultiphysics.mpi
import numpy as np


class TestDistributedContiguousBulkAssembly(KratosUnittest.TestCase):
    """Tests the contiguous master storage and the bulk index assembly
    (GetEquationIdCsrIndices / AssembleWithCsrIndices / GetEquationIdVectorIndices /
    AssembleWithVectorIndices) of DistributedCsrMatrix and DistributedSystemVector."""

    def BuildChainSetup(self, comm, local_size=4, interior_empty=False):
        """Overlapping 2-DOF chain elements producing local-local, local-nonlocal and
        nonlocal-nonlocal DOF couplings across all ranks.

        Returns (all_conn, owner_conn, total_dofs), where owner_conn is the subset of
        elements owned by this rank. With interior_empty=True the elements are blocked
        over the first and last rank only, so interior ranks own no entities at all.
        """
        nranks = comm.Size()
        rank = comm.Rank()
        total_dofs = local_size * nranks
        all_conn = [[i, i + 1] for i in range(total_dofs - 1)]
        if interior_empty:
            if rank == 0:
                owner_conn = all_conn[0::2]
            elif rank == nranks - 1:
                owner_conn = all_conn[1::2]
            else:
                owner_conn = []
        else:
            owner_conn = [c for idx, c in enumerate(all_conn) if (idx % nranks) == rank]
        return all_conn, owner_conn, total_dofs

    def BuildContributions(self, connectivities, xp=np):
        """Deterministic asymmetric elemental contributions and RHS values."""
        n = len(connectivities)
        lhs = xp.zeros((n, 2, 2), dtype=xp.float64)
        rhs = xp.zeros((n, 2), dtype=xp.float64)
        for e_idx, c in enumerate(connectivities):
            seed = float(c[0] + 1)
            lhs[e_idx] = xp.array([[4.0 * seed, -1.2 * seed], [-1.1 * seed, 3.5 * seed]])
            rhs[e_idx] = xp.array([2.0 * seed, -0.5 * seed])
        return lhs, rhs

    def BuildSerialReference(self, all_conn, total_dofs):
        """Assemble the serial CsrMatrix / SystemVector reference (call on rank 0 only)."""
        ser_graph = KratosMultiphysics.SparseContiguousRowGraph(total_dofs)
        for c in all_conn:
            ser_graph.AddEntries(c)
        ser_graph.Finalize()

        A_ser = KratosMultiphysics.CsrMatrix(ser_graph)
        b_ser = KratosMultiphysics.SystemVector(total_dofs)
        b_ser.SetValue(0.0)

        all_conn_np = np.asarray(all_conn, dtype=np.int32)
        all_lhs, all_rhs = self.BuildContributions(all_conn)
        ser_lhs_idx = A_ser.GetEquationIdCsrIndices(all_conn_np)
        ser_rhs_idx = b_ser.GetEquationIdVectorIndices(all_conn_np)
        A_ser.AssembleWithCsrIndices(all_lhs, ser_lhs_idx)
        b_ser.AssembleWithVectorIndices(all_rhs, ser_rhs_idx)
        return A_ser, b_ser

    def GatherVector(self, comm, dist_vector, total_dofs):
        """Return the full vector (all global entries) on every rank so that tests can
        compare it against the serial reference. Every rank requests all global IDs
        from their owner ranks, so all ranks take part in the point-to-point exchange."""
        all_ids = list(range(total_dofs))
        importer = KratosMultiphysics.mpi.DistributedVectorImporter(
            comm, all_ids, dist_vector.GetNumbering())
        return importer.ImportData(dist_vector)

    def test_contiguous_master_storage_and_python_views(self):
        comm = KratosMultiphysics.Testing.GetDefaultDataCommunicator()
        rank = comm.Rank()
        local_size = 4
        itemsize = 8  # sizeof(double)

        all_conn, owner_conn, total_dofs = self.BuildChainSetup(comm, local_size)

        dist_graph = KratosMultiphysics.mpi.DistributedSparseGraph(local_size, comm)
        for c in owner_conn:
            dist_graph.AddEntries(c)
        dist_graph.Finalize()

        A = KratosMultiphysics.mpi.DistributedCsrMatrix(dist_graph)
        b = KratosMultiphysics.mpi.DistributedSystemVector(dist_graph)
        # the constructor leaves the local slice uninitialized (DenseVector(N, false) semantics),
        # so zero it before the read-modify-write checks in sections 4 and 5 below
        b.SetValue(0.0)

        # 1. unified contiguous buffer sizes
        self.assertEqual(len(A.value_data()), A.diag_nnz() + A.off_diag_nnz() + A.non_local_nnz())
        self.assertEqual(A.total_cached_values_size(), A.diag_nnz() + A.off_diag_nnz() + A.non_local_nnz())
        self.assertEqual(len(A.GetDiagonalBlock().value_data()), A.diag_nnz())
        self.assertEqual(len(A.GetOffDiagonalBlock().value_data()), A.off_diag_nnz())
        self.assertEqual(len(A.non_local_value_data()), A.non_local_nnz())

        # the blocks must be non-owning views over the master buffers
        self.assertFalse(A.GetDiagonalBlock().IsOwnerOfData())
        self.assertFalse(A.GetOffDiagonalBlock().IsOwnerOfData())

        # 2. pointer-level contiguity: [diag | offdiag | nonlocal] share one allocation
        master_addr = A.value_data().__array_interface__["data"][0]
        diag_addr = A.GetDiagonalBlock().value_data().__array_interface__["data"][0]
        offdiag_addr = A.GetOffDiagonalBlock().value_data().__array_interface__["data"][0]
        nonlocal_addr = A.non_local_value_data().__array_interface__["data"][0]
        self.assertEqual(diag_addr, master_addr)
        self.assertEqual(offdiag_addr, master_addr + A.diag_nnz() * itemsize)
        self.assertEqual(nonlocal_addr, master_addr + (A.diag_nnz() + A.off_diag_nnz()) * itemsize)

        # the raw row-pointer master buffer must alias the diagonal block view as well
        self.assertEqual(
            A.raw_index1_data().__array_interface__["data"][0],
            A.GetDiagonalBlock().index1_data().__array_interface__["data"][0])
        self.assertEqual(
            len(A.raw_index2_data()),
            A.diag_nnz() + A.off_diag_nnz() + A.non_local_nnz())

        # 3. vector: [local | nonlocal] share one allocation
        self.assertEqual(len(b.value_data()), b.LocalSize() + b.NonLocalSize())
        self.assertEqual(len(b.local_value_data()), b.LocalSize())
        self.assertEqual(len(b.non_local_value_data()), b.NonLocalSize())
        b_master_addr = b.value_data().__array_interface__["data"][0]
        self.assertEqual(b.local_value_data().__array_interface__["data"][0], b_master_addr)
        self.assertEqual(
            b.non_local_value_data().__array_interface__["data"][0],
            b_master_addr + b.LocalSize() * itemsize)

        # 4. the buffer protocol exposes the local slice zero-copy
        buf = np.asarray(b)
        self.assertEqual(buf.size, b.LocalSize())
        saved = b[0]
        b[0] = saved + 1.0
        self.assertAlmostEqual(buf[0], saved + 1.0, places=14)
        b[0] = saved

        # 5. GetLocalData is a zero-copy NumPy view over the local slice:
        #    1-D, contiguous, writeable, sharing memory with the master values buffer
        local_view = b.GetLocalData()
        self.assertIsInstance(local_view, np.ndarray)
        self.assertEqual(local_view.shape, (b.LocalSize(),))
        self.assertEqual(local_view.dtype, np.float64)
        self.assertTrue(local_view.flags.writeable)
        self.assertIs(local_view.base, b)
        self.assertEqual(
            local_view.__array_interface__["data"][0], b_master_addr)
        self.assertEqual(
            local_view.__array_interface__["data"][0],
            b.local_value_data().__array_interface__["data"][0])
        saved = b[1]
        b[1] = saved + 2.0
        self.assertAlmostEqual(local_view[1], saved + 2.0, places=14)
        local_view[1] = saved
        self.assertAlmostEqual(b[1], saved, places=14)

        # 6. Has sanity on the assembled pattern: row 0 couples only to columns {0, 1}.
        # Row 0 is stored on rank 0 (its owner); interior ranks do not carry it, so the
        # check is restricted to rank 0.
        if rank == 0:
            self.assertTrue(A.Has(0, 1))
            self.assertFalse(A.Has(0, 2))

    def test_bulk_assembly_indices_and_serial_equivalence(self):
        self._run_bulk_assembly_indices_and_serial_equivalence(np)

    def test_bulk_assembly_indices_and_serial_equivalence_cupy(self):
        try:
            import cupy as xp
        except ImportError:
            self.skipTest("cupy is not available")
        self._run_bulk_assembly_indices_and_serial_equivalence(xp)

    def _run_bulk_assembly_indices_and_serial_equivalence(self, xp):
        comm = KratosMultiphysics.Testing.GetDefaultDataCommunicator()
        rank = comm.Rank()
        nranks = comm.Size()
        local_size = 4

        all_conn, owner_conn, total_dofs = self.BuildChainSetup(comm, local_size)

        dist_graph = KratosMultiphysics.mpi.DistributedSparseGraph(local_size, comm)
        for c in owner_conn:
            dist_graph.AddEntries(c)
        dist_graph.Finalize()

        A = KratosMultiphysics.mpi.DistributedCsrMatrix(dist_graph)
        b = KratosMultiphysics.mpi.DistributedSystemVector(dist_graph)

        # 1. bulk index lookup from the connectivities (empty on ranks without owned elements)
        # the Kratos bindings consume NumPy arrays, so convert the xp array to host NumPy
        if len(owner_conn) > 0:
            conn_np = np.asarray(xp.asarray(owner_conn, dtype=xp.int32))
        else:
            conn_np = np.zeros((0, 2), dtype=np.int32)

        lhs_indices = A.GetEquationIdCsrIndices(conn_np)
        rhs_indices = b.GetEquationIdVectorIndices(conn_np)

        n_local_elems = conn_np.shape[0]
        self.assertEqual(lhs_indices.shape, (n_local_elems, 2, 2))
        self.assertEqual(rhs_indices.shape, (n_local_elems, 2))

        # every returned index must agree with FindValueIndex and fall into the segment
        # matching its coupling type (local-local | local-nonlocal | nonlocal-nonlocal)
        diag_nnz = A.diag_nnz()
        off_diag_nnz = A.off_diag_nnz()
        non_local_nnz = A.non_local_nnz()
        total_nnz = diag_nnz + off_diag_nnz + non_local_nnz
        row_numbering = A.GetRowNumbering()
        col_numbering = A.GetColNumbering()
        n_local_local = 0
        n_local_nonlocal = 0
        n_nonlocal = 0
        for e_idx, c in enumerate(owner_conn):
            for il in range(2):
                row_global = c[il]
                row_is_local = row_numbering.IsLocal(row_global)
                for jl in range(2):
                    col_global = c[jl]
                    index = lhs_indices[e_idx, il, jl]
                    self.assertEqual(index, A.FindValueIndex(row_global, col_global))
                    if row_is_local and col_numbering.IsLocal(col_global):
                        self.assertLess(index, diag_nnz)
                        n_local_local += 1
                    elif row_is_local:
                        self.assertGreaterEqual(index, diag_nnz)
                        self.assertLess(index, diag_nnz + off_diag_nnz)
                        n_local_nonlocal += 1
                    else:
                        self.assertGreaterEqual(index, diag_nnz + off_diag_nnz)
                        self.assertLess(index, total_nnz)
                        n_nonlocal += 1

        # with >= 2 ranks the chain necessarily exercises all three coupling types
        if nranks >= 2:
            self.assertGreater(comm.SumAll(n_local_local), 0)
            self.assertGreater(comm.SumAll(n_local_nonlocal), 0)
            self.assertGreater(comm.SumAll(n_nonlocal), 0)

        # 2. assemble twice: SetValue/BeginAssemble must zero the non-local staging
        # buffers so stale contributions never accumulate across cycles
        lhs_contrib, rhs_contrib = self.BuildContributions(owner_conn, xp)
        lhs_contrib_np = np.asarray(lhs_contrib)
        rhs_contrib_np = np.asarray(rhs_contrib)

        def AssembleOnce():
            A.SetValue(0.0)
            b.SetValue(0.0)
            A.BeginAssemble()
            b.BeginAssemble()
            A.AssembleWithCsrIndices(lhs_contrib_np, lhs_indices)
            b.AssembleWithVectorIndices(rhs_contrib_np, rhs_indices)
            A.FinalizeAssemble()
            b.FinalizeAssemble()

        AssembleOnce()
        A_after_cycle_1 = xp.array(A.value_data())
        b_after_cycle_1 = xp.array(b.value_data())

        AssembleOnce()
        xp.testing.assert_allclose(
            xp.array(A.value_data()), A_after_cycle_1, rtol=1e-14, atol=1e-14)
        xp.testing.assert_allclose(
            xp.array(b.value_data()), b_after_cycle_1, rtol=1e-14, atol=1e-14)

        # 3. numerical equivalence against the serial reference assembled on rank 0
        # NOTE: all collective calls (ToSerialCSR, the importer, TransposeSpMV) must run
        # on every rank, so only the serial reference construction and the comparisons
        # are guarded by the rank check.
        diag_value = 7.0

        # SpMV equivalence: y = A b
        y_dist = A @ b
        y_gathered = self.GatherVector(comm, y_dist, total_dofs)

        # TransposeSpMV equivalence: y = A^T b (A is not symmetric here)
        y_t_dist = KratosMultiphysics.mpi.DistributedSystemVector(dist_graph)
        y_t_dist.SetValue(0.0)
        A.TransposeSpMV(b, y_t_dist)
        y_t_gathered = self.GatherVector(comm, y_t_dist, total_dofs)

        # gathered matrix/vector snapshots (collective) — captured BEFORE Dirichlet mutates A
        A_gathered = A.ToSerialCSR(0)
        b_gathered = self.GatherVector(comm, b, total_dofs)

        # ApplyHomogeneousDirichlet equivalence (fix every 3rd DOF)
        free_dist = KratosMultiphysics.mpi.DistributedSystemVector(dist_graph)
        free_dist.SetValue(0.0)
        for i in range(free_dist.LocalSize()):
            g = free_dist.GetNumbering().GlobalId(i)
            if g % 3 != 0:
                free_dist[i] = 1.0
        rhs_dist = b.copy()
        A.ApplyHomogeneousDirichlet(free_dist, diag_value, rhs_dist)
        rhs_gathered = self.GatherVector(comm, rhs_dist, total_dofs)

        A_dist_dirichlet = A.ToSerialCSR(0)

        if rank == 0:
            A_ser, b_ser = self.BuildSerialReference(all_conn, total_dofs)

            xp.testing.assert_allclose(
                xp.asarray(A_gathered.value_data()), xp.asarray(A_ser.value_data()), rtol=1e-13, atol=1e-13)
            self.assertVectorAlmostEqual(b_gathered, np.asarray(b_ser.value_data()), places=10)

            y_ser = KratosMultiphysics.SystemVector(total_dofs)
            y_ser.SetValue(0.0)
            A_ser.SpMV(b_ser, y_ser)
            self.assertVectorAlmostEqual(y_gathered, np.asarray(y_ser.value_data()), places=10)

            y_t_ser = KratosMultiphysics.SystemVector(total_dofs)
            y_t_ser.SetValue(0.0)
            A_ser.TransposeSpMV(b_ser, y_t_ser)
            self.assertVectorAlmostEqual(y_t_gathered, np.asarray(y_t_ser.value_data()), places=10)

            free_ser = KratosMultiphysics.SystemVector(total_dofs)
            free_ser.SetValue(0.0)
            for g in range(total_dofs):
                if g % 3 != 0:
                    free_ser[g] = 1.0
            rhs_ser = b_ser.copy()
            A_ser.ApplyHomogeneousDirichlet(free_ser, diag_value, rhs_ser)

            xp.testing.assert_allclose(
                xp.asarray(A_dist_dirichlet.value_data()), xp.asarray(A_ser.value_data()), rtol=1e-13, atol=1e-13)
            self.assertVectorAlmostEqual(rhs_gathered, np.asarray(rhs_ser.value_data()), places=10)

    def test_empty_container_safety_on_interior_ranks(self):
        comm = KratosMultiphysics.Testing.GetDefaultDataCommunicator()
        rank = comm.Rank()
        nranks = comm.Size()
        local_size = 4

        # interior ranks own no entities at all; only the first and last rank assemble
        all_conn, owner_conn, total_dofs = self.BuildChainSetup(comm, local_size, interior_empty=True)

        dist_graph = KratosMultiphysics.mpi.DistributedSparseGraph(local_size, comm)
        for c in owner_conn:
            dist_graph.AddEntries(c)
        dist_graph.Finalize()

        A = KratosMultiphysics.mpi.DistributedCsrMatrix(dist_graph)
        b = KratosMultiphysics.mpi.DistributedSystemVector(dist_graph)

        # 1. empty connectivity arrays must be handled without dereferencing them
        if len(owner_conn) > 0:
            conn_np = np.asarray(owner_conn, dtype=np.int32)
        else:
            conn_np = np.zeros((0, 2), dtype=np.int32)

        lhs_indices = A.GetEquationIdCsrIndices(conn_np)
        rhs_indices = b.GetEquationIdVectorIndices(conn_np)

        n_local_elems = conn_np.shape[0]
        self.assertEqual(lhs_indices.shape, (n_local_elems, 2, 2))
        self.assertEqual(rhs_indices.shape, (n_local_elems, 2))
        if 0 < rank < nranks - 1:
            # interior rank: empty container safety
            self.assertEqual(n_local_elems, 0)
            self.assertEqual(lhs_indices.shape, (0, 2, 2))
            self.assertEqual(rhs_indices.shape, (0, 2))

        # 1b. the container overloads must be empty-safe as well: an empty ModelPart
        # Conditions/Elements container must never be dereferenced on any rank
        model = KratosMultiphysics.Model()
        empty_mp = model.CreateModelPart("empty_for_container_overloads")
        process_info = KratosMultiphysics.ProcessInfo()
        csr_idx_container = A.GetEquationIdCsrIndices(empty_mp.Conditions, process_info)
        vec_idx_container = b.GetEquationIdVectorIndices(empty_mp.Elements, process_info)
        self.assertEqual(csr_idx_container.shape[0], 0)
        self.assertEqual(vec_idx_container.shape[0], 0)

        # 2. assembling with empty contributions must be a clean no-op
        lhs_contrib, rhs_contrib = self.BuildContributions(owner_conn)
        A.SetValue(0.0)
        b.SetValue(0.0)
        A.BeginAssemble()
        b.BeginAssemble()
        A.AssembleWithCsrIndices(lhs_contrib, lhs_indices)
        b.AssembleWithVectorIndices(rhs_contrib, rhs_indices)
        A.FinalizeAssemble()
        b.FinalizeAssemble()

        # 3. the communicated contributions must still match the serial reference
        A_gathered = A.ToSerialCSR(0)
        b_gathered = self.GatherVector(comm, b, total_dofs)
        if rank == 0:
            A_ser, b_ser = self.BuildSerialReference(all_conn, total_dofs)
            np.testing.assert_allclose(
                A_gathered.value_data(), A_ser.value_data(), rtol=1e-13, atol=1e-13)
            self.assertVectorAlmostEqual(b_gathered, np.asarray(b_ser.value_data()), places=10)

    def test_vector_dynamic_non_local_registration(self):
        comm = KratosMultiphysics.Testing.GetDefaultDataCommunicator()
        rank = comm.Rank()
        nranks = comm.Size()
        local_size = 2

        numbering = KratosMultiphysics.mpi.DistributedNumbering(comm, local_size * nranks, nranks)
        v = KratosMultiphysics.mpi.DistributedSystemVector(numbering)
        v.SetValue(0.0)

        # before any AddEntry the buffer holds only the local slice
        self.assertEqual(len(v.value_data()), v.LocalSize())
        self.assertEqual(v.NonLocalSize(), 0)
        self.assertTrue(v.IsStructureFinalized())

        if nranks > 1:
            bounds = numbering.GetCpuBounds()
            if rank + 1 < nranks:
                remote_id = bounds[rank + 1]  # first DOF of the next rank
            else:
                remote_id = bounds[rank] - 1  # last DOF of the previous rank

            v.AddEntry(remote_id)
            self.assertFalse(v.IsStructureFinalized())
            # pending entries are not part of the contiguous buffer until finalized
            self.assertEqual(v.NonLocalSize(), 0)
            self.assertEqual(len(v.value_data()), v.LocalSize())

            v.FinalizeNonLocalStructure()
            self.assertTrue(v.IsStructureFinalized())
            self.assertEqual(v.NonLocalSize(), 1)
            self.assertEqual(len(v.non_local_value_data()), 1)
            self.assertEqual(len(v.value_data()), v.LocalSize() + 1)
            self.assertEqual(v.TotalBufferSize(), v.LocalSize() + 1)
            self.assertEqual(v.FindValueIndex(remote_id), v.LocalSize())

        # registering an id that is local on this rank is ignored (no structure change)
        bounds = numbering.GetCpuBounds()
        v.AddEntries([bounds[rank]])
        self.assertTrue(v.IsStructureFinalized())
        self.assertEqual(len(v.value_data()), v.LocalSize() + v.NonLocalSize())

    def test_numpy_add_at_assembly_with_communication(self):
        """Verify the low-level NumPy workflow: BeginAssemble, np.add.at into the
        zero-copy value_data() views, then FinalizeAssemble where the non-local
        contributions are communicated."""
        comm = KratosMultiphysics.Testing.GetDefaultDataCommunicator()
        rank = comm.Rank()
        local_size = 4

        all_conn, owner_conn, total_dofs = self.BuildChainSetup(comm, local_size)

        dist_graph = KratosMultiphysics.mpi.DistributedSparseGraph(local_size, comm)
        for c in owner_conn:
            dist_graph.AddEntries(c)
        dist_graph.Finalize()

        A = KratosMultiphysics.mpi.DistributedCsrMatrix(dist_graph)
        b = KratosMultiphysics.mpi.DistributedSystemVector(dist_graph)

        if len(owner_conn) > 0:
            conn_np = np.asarray(owner_conn, dtype=np.int32)
        else:
            conn_np = np.zeros((0, 2), dtype=np.int32)

        lhs_indices = A.GetEquationIdCsrIndices(conn_np)
        rhs_indices = b.GetEquationIdVectorIndices(conn_np)
        lhs_contrib, rhs_contrib = self.BuildContributions(owner_conn)

        # 1 - BeginAssemble (resets the non-local staging slice and prepares the exporter)
        A.SetValue(0.0)
        b.SetValue(0.0)
        A.BeginAssemble()
        b.BeginAssemble()

        # 2 - add the local element contributions directly into the zero-copy numpy views
        if len(owner_conn) > 0:
            np.add.at(A.value_data(), lhs_indices, lhs_contrib)
            np.add.at(b.value_data(), rhs_indices, rhs_contrib)

        # 3 - FinalizeAssemble (communications: the non-local contributions are sent to
        #     their owner ranks and added to the local entries)
        A.FinalizeAssemble()
        b.FinalizeAssemble()

        A_gathered = A.ToSerialCSR(0)
        b_gathered = self.GatherVector(comm, b, total_dofs)
        if rank == 0:
            A_ser, b_ser = self.BuildSerialReference(all_conn, total_dofs)
            np.testing.assert_allclose(
                A_gathered.value_data(), A_ser.value_data(), rtol=1e-13, atol=1e-13)
            self.assertVectorAlmostEqual(b_gathered, np.asarray(b_ser.value_data()), places=10)

    def test_numpy_add_at_assembly_with_python_communication(self):
        """Same workflow as test_numpy_add_at_assembly_with_communication
        (BeginAssemble -> np.add.at into the zero-copy value_data() views ->
        FinalizeAssemble), but the whole communication phase is performed on the
        Python layer through the mpi4py interface, using the communication
        schemes exposed by the matrix and the vector. This is the workflow
        intended to be usable with cupy arrays in the future."""
        try:
            from mpi4py import MPI
        except ImportError:
            self.skipTest("mpi4py is not available")

        comm = KratosMultiphysics.Testing.GetDefaultDataCommunicator()
        rank = comm.Rank()
        local_size = 4
        mpi_comm = MPI.COMM_WORLD

        all_conn, owner_conn, total_dofs = self.BuildChainSetup(comm, local_size)

        dist_graph = KratosMultiphysics.mpi.DistributedSparseGraph(local_size, comm)
        for c in owner_conn:
            dist_graph.AddEntries(c)
        dist_graph.Finalize()

        A = KratosMultiphysics.mpi.DistributedCsrMatrix(dist_graph)
        b = KratosMultiphysics.mpi.DistributedSystemVector(dist_graph)

        if len(owner_conn) > 0:
            conn_np = np.asarray(owner_conn, dtype=np.int32)
        else:
            conn_np = np.zeros((0, 2), dtype=np.int32)

        lhs_indices = A.GetEquationIdCsrIndices(conn_np)
        rhs_indices = b.GetEquationIdVectorIndices(conn_np)
        lhs_contrib, rhs_contrib = self.BuildContributions(owner_conn)

        # 1 - BeginAssemble (resets the non-local staging slices; builds the vector exporter)
        A.SetValue(0.0)
        b.SetValue(0.0)
        A.BeginAssemble()
        b.BeginAssemble()

        # 2 - add the local element contributions directly into the zero-copy numpy views
        if len(owner_conn) > 0:
            np.add.at(A.value_data(), lhs_indices, lhs_contrib)
            np.add.at(b.value_data(), rhs_indices, rhs_contrib)

        # 3 - communication phase entirely on the Python layer (mpi4py)

        # 3a - matrix: exchange the non-local cached contributions using the exposed
        #      communication scheme and scatter-add the received values into the owners
        A_values = A.value_data()
        A_scheme = A.GetAssembleCommunicationScheme()
        # the scheme is a set of zero-copy read-only views over the container storage:
        # their base keeps the container alive; the contents are valid until the next
        # BeginAssemble()/Clear() on the container
        self.assertIs(A_scheme["colors"].base, A)
        self.assertIs(A_scheme["send_slices"].base, A)
        self.assertIs(A_scheme["recv_slices"].base, A)
        self.assertIs(A_scheme["recv_value_indices"].base, A)
        self.assertFalse(A_scheme["send_slices"].flags.writeable)
        A_send_slices = A_scheme["send_slices"]
        A_recv_slices = A_scheme["recv_slices"]
        A_recv_value_indices = A_scheme["recv_value_indices"]
        for partner in A_scheme["colors"].tolist():
            if partner < 0:
                continue
            send_offset, send_count = int(A_send_slices[partner, 0]), int(A_send_slices[partner, 1])
            recv_offset, recv_count = int(A_recv_slices[partner, 0]), int(A_recv_slices[partner, 1])
            recv_buffer = np.empty(recv_count, dtype=np.float64)
            mpi_comm.Sendrecv(
                sendbuf=[A_values[send_offset:send_offset + send_count], send_count, MPI.DOUBLE],
                dest=partner, sendtag=0,
                recvbuf=[recv_buffer, recv_count, MPI.DOUBLE],
                source=partner, recvtag=0)
            if recv_count > 0:
                np.add.at(A_values, A_recv_value_indices[recv_offset:recv_offset + recv_count], recv_buffer)

        # 3b - vector: exchange the staged non-local contributions using the exposed
        #      communication scheme and add the received values to the local entries
        b_values = b.value_data()
        b_scheme = b.GetAssembleCommunicationScheme()
        self.assertIs(b_scheme["colors"].base, b)
        self.assertIs(b_scheme["send_slices"].base, b)
        self.assertIs(b_scheme["recv_slices"].base, b)
        self.assertIs(b_scheme["recv_indices"].base, b)
        self.assertFalse(b_scheme["send_slices"].flags.writeable)

        b_send_slices = b_scheme["send_slices"]
        b_recv_slices = b_scheme["recv_slices"]
        b_recv_indices = b_scheme["recv_indices"]
        for partner in b_scheme["colors"].tolist():
            if partner < 0:
                continue
            send_offset, send_count = int(b_send_slices[partner, 0]), int(b_send_slices[partner, 1])
            recv_offset, recv_count = int(b_recv_slices[partner, 0]), int(b_recv_slices[partner, 1])
            if send_count > 0:
                # non-local values to be sent are grouped in contiguous blocks at the end of value_data()
                self.assertGreaterEqual(send_offset, local_size)
                self.assertLessEqual(send_offset + send_count, len(b_values))
            recv_buffer = np.empty(recv_count, dtype=np.float64)
            mpi_comm.Sendrecv(
                sendbuf=[b_values[send_offset:send_offset + send_count], send_count, MPI.DOUBLE],
                dest=partner, sendtag=0,
                recvbuf=[recv_buffer, recv_count, MPI.DOUBLE],
                source=partner, recvtag=0)
            if recv_count > 0:
                np.add.at(b_values, b_recv_indices[recv_offset:recv_offset + recv_count], recv_buffer)
        # local contributions (entries of the non-local cache owned by this rank; usually none)
        send_offset, send_count = int(b_send_slices[rank, 0]), int(b_send_slices[rank, 1])
        recv_offset, recv_count = int(b_recv_slices[rank, 0]), int(b_recv_slices[rank, 1])
        if recv_count > 0:
            np.add.at(
                b_values,
                b_recv_indices[recv_offset:recv_offset + recv_count],
                b_values[send_offset:send_offset + send_count])

        A_gathered = A.ToSerialCSR(0)
        b_gathered = self.GatherVector(comm, b, total_dofs)
        if rank == 0:
            A_ser, b_ser = self.BuildSerialReference(all_conn, total_dofs)
            np.testing.assert_allclose(
                A_gathered.value_data(), A_ser.value_data(), rtol=1e-13, atol=1e-13)
            self.assertVectorAlmostEqual(b_gathered, np.asarray(b_ser.value_data()), places=10)

    def test_numpy_add_at_assembly_with_async_python_communication(self):
        """Same workflow as test_numpy_add_at_assembly_with_python_communication,
        but the Python-layer communication is non-blocking (mpi4py Isend/Irecv):
        all partner requests are posted up front so that the matrix exchange
        overlaps with the local assembly of the vector, the received matrix
        values are scattered while the vector exchange is still in flight, and
        the local (self-rank) vector contributions are added while waiting."""
        try:
            from mpi4py import MPI
        except ImportError:
            self.skipTest("mpi4py is not available")

        comm = KratosMultiphysics.Testing.GetDefaultDataCommunicator()
        rank = comm.Rank()
        local_size = 4
        mpi_comm = MPI.COMM_WORLD

        all_conn, owner_conn, total_dofs = self.BuildChainSetup(comm, local_size)

        dist_graph = KratosMultiphysics.mpi.DistributedSparseGraph(local_size, comm)
        for c in owner_conn:
            dist_graph.AddEntries(c)
        dist_graph.Finalize()

        A = KratosMultiphysics.mpi.DistributedCsrMatrix(dist_graph)
        b = KratosMultiphysics.mpi.DistributedSystemVector(dist_graph)

        if len(owner_conn) > 0:
            conn_np = np.asarray(owner_conn, dtype=np.int32)
        else:
            conn_np = np.zeros((0, 2), dtype=np.int32)

        lhs_indices = A.GetEquationIdCsrIndices(conn_np)
        rhs_indices = b.GetEquationIdVectorIndices(conn_np)
        lhs_contrib, rhs_contrib = self.BuildContributions(owner_conn)

        # 1 - BeginAssemble (resets the non-local staging slices; builds the vector exporter)
        A.SetValue(0.0)
        b.SetValue(0.0)
        A.BeginAssemble()
        b.BeginAssemble()

        # 2 - assemble the matrix locally, then immediately post its non-blocking exchange
        A_values = A.value_data()
        if len(owner_conn) > 0:
            np.add.at(A_values, lhs_indices, lhs_contrib)

        A_scheme = A.GetAssembleCommunicationScheme()
        A_send_slices = A_scheme["send_slices"]
        A_recv_slices = A_scheme["recv_slices"]
        A_recv_value_indices = A_scheme["recv_value_indices"]
        A_partners = [int(p) for p in A_scheme["colors"].tolist() if int(p) >= 0]
        A_recv_buffers = {}
        A_send_buffers = []
        A_requests = []
        for partner in A_partners:
            recv_offset, recv_count = int(A_recv_slices[partner, 0]), int(A_recv_slices[partner, 1])
            recv_buffer = np.empty(recv_count, dtype=np.float64)
            A_recv_buffers[partner] = (recv_offset, recv_count, recv_buffer)
            A_requests.append(mpi_comm.Irecv(
                [recv_buffer, recv_count, MPI.DOUBLE], source=partner, tag=0))
        for partner in A_partners:
            send_offset, send_count = int(A_send_slices[partner, 0]), int(A_send_slices[partner, 1])
            send_buffer = A_values[send_offset:send_offset + send_count]
            A_send_buffers.append(send_buffer)
            A_requests.append(mpi_comm.Isend(
                [send_buffer, send_count, MPI.DOUBLE], dest=partner, tag=0))

        # 3 - overlap: assemble the vector locally while the matrix exchange is in flight
        b_values = b.value_data()
        if len(owner_conn) > 0:
            np.add.at(b_values, rhs_indices, rhs_contrib)

        # post the vector's non-blocking exchange
        b_scheme = b.GetAssembleCommunicationScheme()
        b_send_slices = b_scheme["send_slices"]
        b_recv_slices = b_scheme["recv_slices"]
        b_recv_indices = b_scheme["recv_indices"]
        b_partners = [int(p) for p in b_scheme["colors"].tolist() if int(p) >= 0]
        b_recv_buffers = {}
        b_send_buffers = []
        b_requests = []
        for partner in b_partners:
            recv_offset, recv_count = int(b_recv_slices[partner, 0]), int(b_recv_slices[partner, 1])
            recv_buffer = np.empty(recv_count, dtype=np.float64)
            b_recv_buffers[partner] = (recv_offset, recv_count, recv_buffer)
            b_requests.append(mpi_comm.Irecv(
                [recv_buffer, recv_count, MPI.DOUBLE], source=partner, tag=0))
        for partner in b_partners:
            send_offset, send_count = int(b_send_slices[partner, 0]), int(b_send_slices[partner, 1])
            send_buffer = b_values[send_offset:send_offset + send_count]
            b_send_buffers.append(send_buffer)
            b_requests.append(mpi_comm.Isend(
                [send_buffer, send_count, MPI.DOUBLE], dest=partner, tag=0))

        # local (self-rank) vector contributions while both exchanges are in flight
        send_offset, send_count = int(b_send_slices[rank, 0]), int(b_send_slices[rank, 1])
        recv_offset, recv_count = int(b_recv_slices[rank, 0]), int(b_recv_slices[rank, 1])
        if recv_count > 0:
            np.add.at(
                b_values,
                b_recv_indices[recv_offset:recv_offset + recv_count],
                b_values[send_offset:send_offset + send_count])

        # 4 - complete the matrix exchange and scatter-add while the vector exchange is still in flight
        MPI.Request.Waitall(A_requests)
        for partner in A_partners:
            recv_offset, recv_count, recv_buffer = A_recv_buffers[partner]
            if recv_count > 0:
                np.add.at(A_values, A_recv_value_indices[recv_offset:recv_offset + recv_count], recv_buffer)

        # complete the vector exchange and add the received values to the local entries
        MPI.Request.Waitall(b_requests)
        for partner in b_partners:
            recv_offset, recv_count, recv_buffer = b_recv_buffers[partner]
            if recv_count > 0:
                np.add.at(b_values, b_recv_indices[recv_offset:recv_offset + recv_count], recv_buffer)

        A_gathered = A.ToSerialCSR(0)
        b_gathered = self.GatherVector(comm, b, total_dofs)
        if rank == 0:
            A_ser, b_ser = self.BuildSerialReference(all_conn, total_dofs)
            np.testing.assert_allclose(
                A_gathered.value_data(), A_ser.value_data(), rtol=1e-13, atol=1e-13)
            self.assertVectorAlmostEqual(b_gathered, np.asarray(b_ser.value_data()), places=10)


if __name__ == '__main__':
    KratosUnittest.main()
