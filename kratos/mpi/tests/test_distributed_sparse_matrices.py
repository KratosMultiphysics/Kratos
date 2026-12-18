import KratosMultiphysics.KratosUnittest as KratosUnittest
import KratosMultiphysics
import KratosMultiphysics.mpi
import numpy as np 

class TestDistributedSparseMatrices(KratosUnittest.TestCase):

    all_connectivities = [
        [19,11,7,39],
        [33,27,22,9],
        [11,2,3,6],
        [8,26,3,22],
        [0,26,5,31],
        [1,18,35,12],
        [3,36,23,7],
        [16,8,18,15],
        [16,33,10,26],
        [25,2,18,31],
        [33,26,4,6],
        [19,21,22,7],
        [9,37,29,14],
        [18,19,14,39],
        [24,34,37,7],
        [16,9,29,14],
        [17,18,11,4],
        [16,33,28,37],
        [37,26,11,5],
        [8,26,35,14],
        [24,4,30,15],
        [16,17,12,6],
        [32,25,35,28],
        [24,25,14,1],
        [24,35,5,6],
        [28,12,38,15],
        [8,18,35,6],
        [28,31,22,39],
        [1,28,13,7],
        [17,10,36,7],
        [25,14,30,9]
    ]

    Aref_all = {
        (19,19):3.0,(19,11):1.0,(19,7):2.0,(19,39):2.0,(11,19):1.0,(11,11):4.0,(11,7):1.0,(11,39):1.0,(7,19):2.0,(7,11):1.0,(7,7):6.0,(7,39):1.0,(39,19):2.0,(39,11):1.0,(39,7):1.0,(39,39):3.0,(33,33):4.0,(33,27):1.0,(33,22):1.0,(33,9):1.0,(27,33):1.0,
        (27,27):1.0,(27,22):1.0,(27,9):1.0,(22,33):1.0,(22,27):1.0,(22,22):4.0,(22,9):1.0,(9,33):1.0,(9,27):1.0,(9,22):1.0,(9,9):4.0,(11,2):1.0,(11,3):1.0,(11,6):1.0,(2,11):1.0,(2,2):2.0,(2,3):1.0,(2,6):1.0,(3,11):1.0,(3,2):1.0,
        (3,3):3.0,(3,6):1.0,(6,11):1.0,(6,2):1.0,(6,3):1.0,(6,6):5.0,(8,8):4.0,(8,26):2.0,(8,3):1.0,(8,22):1.0,(26,8):2.0,(26,26):6.0,(26,3):1.0,(26,22):1.0,(3,8):1.0,(3,26):1.0,(3,22):1.0,(22,8):1.0,(22,26):1.0,(22,3):1.0,
        (0,0):1.0,(0,26):1.0,(0,5):1.0,(0,31):1.0,(26,0):1.0,(26,5):2.0,(26,31):1.0,(5,0):1.0,(5,26):2.0,(5,5):3.0,(5,31):1.0,(31,0):1.0,(31,26):1.0,(31,5):1.0,(31,31):3.0,(1,1):3.0,(1,18):1.0,(1,35):1.0,(1,12):1.0,(18,1):1.0,
        (18,18):6.0,(18,35):2.0,(18,12):1.0,(35,1):1.0,(35,18):2.0,(35,35):5.0,(35,12):1.0,(12,1):1.0,(12,18):1.0,(12,35):1.0,(12,12):3.0,(3,36):1.0,(3,23):1.0,(3,7):1.0,(36,3):1.0,(36,36):2.0,(36,23):1.0,(36,7):2.0,(23,3):1.0,(23,36):1.0,
        (23,23):1.0,(23,7):1.0,(7,3):1.0,(7,36):2.0,(7,23):1.0,(16,16):5.0,(16,8):1.0,(16,18):1.0,(16,15):1.0,(8,16):1.0,(8,18):2.0,(8,15):1.0,(18,16):1.0,(18,8):2.0,(18,15):1.0,(15,16):1.0,(15,8):1.0,(15,18):1.0,(15,15):3.0,(16,33):2.0,
        (16,10):1.0,(16,26):1.0,(33,16):2.0,(33,10):1.0,(33,26):2.0,(10,16):1.0,(10,33):1.0,(10,10):2.0,(10,26):1.0,(26,16):1.0,(26,33):2.0,(26,10):1.0,(25,25):4.0,(25,2):1.0,(25,18):1.0,(25,31):1.0,(2,25):1.0,(2,18):1.0,(2,31):1.0,(18,25):1.0,
        (18,2):1.0,(18,31):1.0,(31,25):1.0,(31,2):1.0,(31,18):1.0,(33,4):1.0,(33,6):1.0,(26,4):1.0,(26,6):1.0,(4,33):1.0,(4,26):1.0,(4,4):3.0,(4,6):1.0,(6,33):1.0,(6,26):1.0,(6,4):1.0,(19,21):1.0,(19,22):1.0,(21,19):1.0,(21,21):1.0,
        (21,22):1.0,(21,7):1.0,(22,19):1.0,(22,21):1.0,(22,7):1.0,(7,21):1.0,(7,22):1.0,(9,37):1.0,(9,29):2.0,(9,14):3.0,(37,9):1.0,(37,37):4.0,(37,29):1.0,(37,14):1.0,(29,9):2.0,(29,37):1.0,(29,29):2.0,(29,14):2.0,(14,9):3.0,(14,37):1.0,
        (14,29):2.0,(14,14):6.0,(18,19):1.0,(18,14):1.0,(18,39):1.0,(19,18):1.0,(19,14):1.0,(14,18):1.0,(14,19):1.0,(14,39):1.0,(39,18):1.0,(39,14):1.0,(24,24):4.0,(24,34):1.0,(24,37):1.0,(24,7):1.0,(34,24):1.0,(34,34):1.0,(34,37):1.0,(34,7):1.0,
        (37,24):1.0,(37,34):1.0,(37,7):1.0,(7,24):1.0,(7,34):1.0,(7,37):1.0,(16,9):1.0,(16,29):1.0,(16,14):1.0,(9,16):1.0,(29,16):1.0,(14,16):1.0,(17,17):3.0,(17,18):1.0,(17,11):1.0,(17,4):1.0,(18,17):1.0,(18,11):1.0,(18,4):1.0,(11,17):1.0,
        (11,18):1.0,(11,4):1.0,(4,17):1.0,(4,18):1.0,(4,11):1.0,(16,28):1.0,(16,37):1.0,(33,28):1.0,(33,37):1.0,(28,16):1.0,(28,33):1.0,(28,28):5.0,(28,37):1.0,(37,16):1.0,(37,33):1.0,(37,28):1.0,(37,26):1.0,(37,11):1.0,(37,5):1.0,(26,37):1.0,
        (26,11):1.0,(11,37):1.0,(11,26):1.0,(11,5):1.0,(5,37):1.0,(5,11):1.0,(8,35):2.0,(8,14):1.0,(26,35):1.0,(26,14):1.0,(35,8):2.0,(35,26):1.0,(35,14):1.0,(14,8):1.0,(14,26):1.0,(14,35):1.0,(24,4):1.0,(24,30):1.0,(24,15):1.0,(4,24):1.0,
        (4,30):1.0,(4,15):1.0,(30,24):1.0,(30,4):1.0,(30,30):2.0,(30,15):1.0,(15,24):1.0,(15,4):1.0,(15,30):1.0,(16,17):1.0,(16,12):1.0,(16,6):1.0,(17,16):1.0,(17,12):1.0,(17,6):1.0,(12,16):1.0,(12,17):1.0,(12,6):1.0,(6,16):1.0,(6,17):1.0,
        (6,12):1.0,(32,32):1.0,(32,25):1.0,(32,35):1.0,(32,28):1.0,(25,32):1.0,(25,35):1.0,(25,28):1.0,(35,32):1.0,(35,25):1.0,(35,28):1.0,(28,32):1.0,(28,25):1.0,(28,35):1.0,(24,25):1.0,(24,14):1.0,(24,1):1.0,(25,24):1.0,(25,14):2.0,(25,1):1.0,
        (14,24):1.0,(14,25):2.0,(14,1):1.0,(1,24):1.0,(1,25):1.0,(1,14):1.0,(24,35):1.0,(24,5):1.0,(24,6):1.0,(35,24):1.0,(35,5):1.0,(35,6):2.0,(5,24):1.0,(5,35):1.0,(5,6):1.0,(6,24):1.0,(6,35):2.0,(6,5):1.0,(28,12):1.0,(28,38):1.0,
        (28,15):1.0,(12,28):1.0,(12,38):1.0,(12,15):1.0,(38,28):1.0,(38,12):1.0,(38,38):1.0,(38,15):1.0,(15,28):1.0,(15,12):1.0,(15,38):1.0,(8,6):1.0,(18,6):1.0,(6,8):1.0,(6,18):1.0,(28,31):1.0,(28,22):1.0,(28,39):1.0,(31,28):1.0,(31,22):1.0,
        (31,39):1.0,(22,28):1.0,(22,31):1.0,(22,39):1.0,(39,28):1.0,(39,31):1.0,(39,22):1.0,(1,28):1.0,(1,13):1.0,(1,7):1.0,(28,1):1.0,(28,13):1.0,(28,7):1.0,(13,1):1.0,(13,28):1.0,(13,13):1.0,(13,7):1.0,(7,1):1.0,(7,28):1.0,(7,13):1.0,
        (17,10):1.0,(17,36):1.0,(17,7):1.0,(10,17):1.0,(10,36):1.0,(10,7):1.0,(36,17):1.0,(36,10):1.0,(7,17):1.0,(7,10):1.0,(25,30):1.0,(25,9):1.0,(14,30):1.0,(30,25):1.0,(30,14):1.0,(30,9):1.0,(9,25):1.0,(9,30):1.0
    }

    def DivideInPartitions(self,NumTerms,NumThreads):
        Partitions = np.zeros(NumThreads + 1)
        PartitionSize = int(NumTerms / NumThreads)
        Partitions[0] = 0
        Partitions[NumThreads] = NumTerms
        for i in range(1,NumThreads):
            Partitions[i] = Partitions[i-1] + PartitionSize 
        return Partitions

    def ComputeBounds(self,N,Ndivisions,current_rank ):                            
        partition = self.DivideInPartitions(N,Ndivisions)
        return np.array([partition[current_rank],partition[current_rank+1]], dtype=int)

    def GetLocalConnectivities(self,bounds):
        local_connectivities = []
        for i in range(bounds[0],bounds[1]):
            local_connectivities.append(self.all_connectivities[i])
        return local_connectivities

    def test_matrix_construction(self):
        kratos_comm  = KratosMultiphysics.DataCommunicator.GetDefault()

        world_size = kratos_comm.Size();
        my_rank = kratos_comm.Rank();

        dofs_bounds = self.ComputeBounds(40, world_size, my_rank)

        el_bounds = self.ComputeBounds(31, world_size, my_rank)

        local_connectivities = self.GetLocalConnectivities(el_bounds)

        #################construct the graph!
        local_size = dofs_bounds[1]-dofs_bounds[0]
        Agraph = KratosMultiphysics.mpi.DistributedSparseGraph(local_size, kratos_comm);

        for c in local_connectivities:
            Agraph.AddEntries(c)

        Agraph.Finalize();

        ################### assemble matrix
        A = KratosMultiphysics.mpi.DistributedCsrMatrix(Agraph);

        A.BeginAssemble();
        for c in local_connectivities:
            local_mat = np.zeros((len(c), len(c)))
            local_mat[:] = 1.0
            A.Assemble(local_mat, c)
        A.FinalizeAssemble()

        #construct two vectors
        y =  KratosMultiphysics.mpi.DistributedSystemVector(Agraph)
        y.SetValue(0.0)

        b =  KratosMultiphysics.mpi.DistributedSystemVector(Agraph)    
        b.SetValue(1.0)

        #y += A@b
        A.SpMV(b,y) 

        reference_spmv_res = np.array([4,12,8,12,12,12,20,24,16,16,8,16,12,4,24,12,20,12,24,12,0,4,16,4,16,16,24,4,20,8,8,12,4,16,4,20,8,16,4,12],dtype=float)

        for i in range(y.LocalSize()):
            global_i = y.GetNumbering().GlobalId(i);
            self.assertEqual(y[i],  reference_spmv_res[global_i], 1e-14 )

        y = A@b

        #TransposeSpMV through the binding (the binding owns and releases the on-the-fly exporter it creates).
        #A is the FEM assembly of a uniform element matrix and therefore symmetric, so A^T b must equal A b
        y_transposed = KratosMultiphysics.mpi.DistributedSystemVector(Agraph)
        y_transposed.SetValue(0.0)
        A.TransposeSpMV(b, y_transposed)
        for i in range(y.LocalSize()):
            self.assertEqual(y_transposed[i], y[i], 1e-14)

        #SpMM: B = A*A, checked against the square of the reference matrix Aref_all
        B = A.SpMM(A)

        A_rows = {}
        for (i, j), value in self.Aref_all.items():
            A_rows.setdefault(i, {})[j] = value
        Cref = {}
        for i, row_i in A_rows.items():
            acc = {}
            for j, aij in row_i.items():
                for k, ajk in A_rows.get(j, {}).items():
                    acc[k] = acc.get(k, 0.0) + aij * ajk
            for k, value in acc.items():
                if value != 0.0:
                    Cref[(i, k)] = value

        B_row_numbering = B.GetRowNumbering()
        for (i, k), value in Cref.items():
            if B_row_numbering.IsLocal(i):
                #note: the binding takes (i, j) as two args, so the dunder must be called explicitly
                self.assertEqual(B.__getitem__(i, k), value, 1e-14)

        #completeness: the product must not carry entries beyond the reference pattern (summed over all ranks)
        total_nnz = B.GetDiagonalBlock().nnz() + B.GetOffDiagonalBlock().nnz()
        self.assertEqual(kratos_comm.SumAll(total_nnz), len(Cref))

        for i in range(y.LocalSize()):
            global_i = y.GetNumbering().GlobalId(i);
            self.assertEqual(y[i],  reference_spmv_res[global_i], 1e-14 )

        #emulating y = A@b by low level interface
        local_mat = A.GetDiagonalBlock()
        local_output = KratosMultiphysics.Vector(local_mat.size1())
        local_output.fill(0.0)
        local_mat.SpMV(b.GetLocalData(), local_output)

        nonlocal_mat  = A.GetOffDiagonalBlock()
        importer = KratosMultiphysics.mpi.DistributedVectorImporter(kratos_comm,A.GetOffDiagonalGlobalIds(),A.GetColNumbering())
        nonlocal_data=importer.ImportData(b) #here is where communications happen
        nonlocal_output = KratosMultiphysics.Vector(nonlocal_mat.size1())
        nonlocal_output.fill(0.0)
        nonlocal_mat.SpMV(nonlocal_data, nonlocal_output)

        output = local_output + nonlocal_output

        for i in range(y.LocalSize()):
            self.assertEqual(y.GetLocalData()[i],  output[i], 1e-14 )

        dotprod = y.Dot(y,0)

        if(my_rank == 0):
            self.assertEqual(dotprod, np.dot(reference_spmv_res,reference_spmv_res), 1e-14)

        #test transpose and TransposeSpMV
        b.SetValue(1.0)
        y.SetValue(0.0)
        A.TransposeSpMV(b,y) 

        At = A.Transpose()
        y2 =  KratosMultiphysics.mpi.DistributedSystemVector(Agraph)
        y2.SetValue(0.0)  
        At.SpMV(b,y2)
        for i in range(y.LocalSize()):
            self.assertEqual(y[i], y2[i], 1e-14)

        #test moving material to serial
        target_rank = 0
        Aserial = A.ToSerialCSR(target_rank)
        if(my_rank == 0):
            y_serial = KratosMultiphysics.Vector(Aserial.Size1())
            y_serial.fill(1.0)
            b_serial = KratosMultiphysics.Vector(Aserial.Size1())
            b_serial.fill(0.0)
            Aserial.SpMV(y_serial, b_serial)

            self.assertVectorAlmostEqual(b_serial, reference_spmv_res)

        #test operations
        b.SetValue(1.0)
        y.SetValue(2.0)
        c = 2.0*b+y*2.0 - b
        for i in range(y.LocalSize()):
            self.assertEqual(c[i], 5.0)

    def test_clear_copy_and_importer(self):
        #Checks Clear(), the vector assembly interface, copy/Assign semantics and the
        #DistributedVectorImporter (repeated entries, empty plans, gather ranks).
        kratos_comm = KratosMultiphysics.DataCommunicator.GetDefault()
        world_size = kratos_comm.Size()
        my_rank = kratos_comm.Rank()

        dofs_bounds = self.ComputeBounds(40, world_size, my_rank)
        local_size = int(dofs_bounds[1] - dofs_bounds[0])

        Agraph = KratosMultiphysics.mpi.DistributedSparseGraph(local_size, kratos_comm)
        for i in range(dofs_bounds[0], dofs_bounds[1]):
            Agraph.AddEntry(i, i)
            if i + 1 < dofs_bounds[1]:
                Agraph.AddEntry(i, i + 1)
                Agraph.AddEntry(i + 1, i)
        Agraph.Finalize()

        A = KratosMultiphysics.mpi.DistributedCsrMatrix(Agraph)
        A.BeginAssemble()
        for i in range(dofs_bounds[0], dofs_bounds[1]):
            A.AssembleEntry(2.0, i, i)
            if i + 1 < dofs_bounds[1]:
                A.AssembleEntry(1.0, i, i + 1)
                A.AssembleEntry(1.0, i + 1, i)
        A.FinalizeAssemble()

        #Clear() must leave the matrix empty (NormFrobenius is reduced over all ranks) and zero the sizes
        self.assertTrue(A.NormFrobenius() > 0.0)
        A.Clear()
        self.assertEqual(A.NormFrobenius(), 0.0, 1e-14)
        self.assertEqual(A.local_size1(), 0)
        self.assertEqual(A.size2(), 0)

        #vector assembly through the python interface (every rank writes to its own ids)
        v = KratosMultiphysics.mpi.DistributedSystemVector(Agraph)
        v.SetValue(0.0)
        v.BeginAssemble()
        assembled_value = KratosMultiphysics.Vector(1)
        assembled_value[0] = 1.0
        for i in range(dofs_bounds[0], dofs_bounds[1]):
            v.Assemble(assembled_value, [i])
        v.FinalizeAssemble()
        for i in range(local_size):
            self.assertEqual(v[i], 1.0, 1e-14)

        #global-id dependent values so that imports can detect wrong positions
        for i in range(local_size):
            v[i] = float(dofs_bounds[0] + i + 1)

        #copy() must be independent from the original
        w = v.copy()
        for i in range(local_size):
            self.assertEqual(w[i], v[i], 1e-14)
        w.SetValue(-100.0)
        for i in range(local_size):
            self.assertEqual(v[i], float(dofs_bounds[0] + i + 1), 1e-14)

        #Assign() (copy assignment) must overwrite the receiver
        w.Assign(v)
        for i in range(local_size):
            self.assertEqual(w[i], v[i], 1e-14)

        #Dot gathers on rank 0 by default, non-gatherers receive -1
        expected_dot = sum(float(g + 1)**2 for g in range(40))
        dot_default = v.Dot(v)
        dot_explicit = v.Dot(v, 0)
        if my_rank == 0:
            self.assertEqual(dot_default, expected_dot, 1e-12)
        else:
            self.assertEqual(dot_default, -1.0, 1e-15)
        self.assertEqual(dot_explicit, dot_default, 1e-15)

        #importer with repeated ids must return one slot per requested global id
        to_import = [39, 0, 20, 20, 13]
        importer = KratosMultiphysics.mpi.DistributedVectorImporter(kratos_comm, to_import, v.GetNumbering())
        imported = importer.ImportData(v)
        self.assertEqual(imported.Size(), len(to_import))
        for k, global_id in enumerate(to_import):
            self.assertEqual(imported[k], float(global_id + 1), 1e-14)

        #an empty import plan must produce an empty result
        empty_importer = KratosMultiphysics.mpi.DistributedVectorImporter(kratos_comm, [], v.GetNumbering())
        empty_data = empty_importer.ImportData(v)
        self.assertEqual(empty_data.Size(), 0)

        #vector Clear() must zero all sizes consistently (exporter dropped, numbering emptied)
        v.BeginAssemble()
        v.Clear()
        self.assertEqual(v.Size(), 0)
        self.assertEqual(v.LocalSize(), 0)
        self.assertEqual(v.GetNumbering().LocalSize(), 0)
        self.assertEqual(len(v.GetLocalData()), 0)

    def test_index2data_bindings_return_owning_global_ids(self):
        #The Index2DataInGlobalNumbering bindings used to return a numpy view into a
        #by-value temporary that was destroyed when the binding returned (dangling pointer).
        #They must return the correct global ids in an array that owns its own buffer.
        kratos_comm = KratosMultiphysics.DataCommunicator.GetDefault()
        world_size = kratos_comm.Size()
        my_rank = kratos_comm.Rank()

        dofs_bounds = self.ComputeBounds(40, world_size, my_rank)
        local_size = int(dofs_bounds[1] - dofs_bounds[0])

        Agraph = KratosMultiphysics.mpi.DistributedSparseGraph(local_size, kratos_comm)
        for i in range(dofs_bounds[0], dofs_bounds[1]):
            Agraph.AddEntry(i, i)
            if i + 1 < dofs_bounds[1]:
                Agraph.AddEntry(i, i + 1)
                Agraph.AddEntry(i + 1, i)
        Agraph.Finalize()

        A = KratosMultiphysics.mpi.DistributedCsrMatrix(Agraph)

        #diagonal: the expected global ids follow from the column numbering
        col_numbering = A.GetColNumbering()
        expected_diag = [int(col_numbering.GlobalId(int(local_col)))
                         for local_col in A.GetDiagonalBlock().index2_data()]
        arr_diag = A.GetDiagonalIndex2DataInGlobalNumbering()
        self.assertIsInstance(arr_diag, np.ndarray)
        self.assertEqual([int(v) for v in arr_diag], expected_diag)
        #the array must own its buffer: a non-owning view would dangle into the
        #destroyed temporary the binding used to wrap
        self.assertTrue(arr_diag.flags.owndata)

        #off-diagonal: the expected global ids follow from GetOffDiagonalBlockGlobalId
        expected_off = [int(A.GetOffDiagonalBlockGlobalId(int(local_col)))
                        for local_col in A.GetOffDiagonalBlock().index2_data()]
        arr_off = A.GetOffDiagonalIndex2DataInGlobalNumbering()
        self.assertIsInstance(arr_off, np.ndarray)
        self.assertEqual([int(v) for v in arr_off], expected_off)
        self.assertTrue(arr_off.flags.owndata)

if __name__ == '__main__':
    KratosUnittest.main()
