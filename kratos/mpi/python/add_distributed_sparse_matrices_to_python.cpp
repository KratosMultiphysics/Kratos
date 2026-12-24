//    |  /           |
//    ' /   __| _` | __|  _ \   __|
//    . \  |   (   | |   (   |\__ `
//   _|\_\_|  \__,_|\__|\___/ ____/
//                   Multi-Physics
//
//  License:         BSD License
//                   Kratos default license: kratos/license.txt
//
//  Main author:     Riccardo Rossi
//

// System includes

// External includes
#include <pybind11/numpy.h>

// Project includes
#include "includes/model_part.h"
#include "containers/distributed_system_vector.h"
#include "containers/distributed_sparse_graph.h"
#include "containers/distributed_numbering.h"
#include "containers/distributed_vector_importer.h"
#include "containers/distributed_vector_exporter.h"
#include "containers/distributed_csr_matrix.h"
#include "add_distributed_sparse_matrices_to_python.h"
#include "python/sparse_matrix_python_assembly_utils.h"
#include "mpi/utilities/amgcl_distributed_csr_spmm_utilities.h"

namespace Kratos::Python {

namespace {

/// Creates a zero-copy 1-D numpy array view over rSpan. The Python object wrapping
/// rWrapper is passed as the array base so that it (and the memory it owns) stays
/// alive as long as the returned array does.
template <class TValueType, class TWrapperType>
pybind11::array_t<TValueType> CreateNumpyView(
    TWrapperType& rWrapper,
    const Kratos::span<TValueType>& rSpan)
{
    return pybind11::array_t<TValueType>(
        rSpan.size(),
        rSpan.begin(),
        pybind11::cast(rWrapper));
}

/// Creates a zero-copy 1-D numpy view over rData, keeping rWrapper alive as the array base.
/// The view is marked read-only so that the internal communication metadata cannot be altered.
template <class TDataType, class TWrapperType>
pybind11::array_t<TDataType> CreateNumpyViewFromVector(
    TWrapperType& rWrapper,
    const std::vector<TDataType>& rData)
{
    auto view = pybind11::array_t<TDataType>(
        static_cast<pybind11::ssize_t>(rData.size()),
        rData.data(),
        pybind11::cast(rWrapper));
    view.attr("setflags")(false);
    return view;
}

/// Creates a zero-copy 2-D (Rows x Cols) numpy view over a row-major flat vector.
template <class TDataType, class TWrapperType>
pybind11::array_t<TDataType> CreateNumpyView2DFromVector(
    TWrapperType& rWrapper,
    const std::vector<TDataType>& rData,
    const std::size_t Rows,
    const std::size_t Cols)
{
    auto view = pybind11::array_t<TDataType>(
        pybind11::array::ShapeContainer{
            static_cast<pybind11::ssize_t>(Rows),
            static_cast<pybind11::ssize_t>(Cols)},
        pybind11::array::ShapeContainer{
            static_cast<pybind11::ssize_t>(Cols * sizeof(TDataType)),
            static_cast<pybind11::ssize_t>(sizeof(TDataType))},
        rData.data(),
        pybind11::cast(rWrapper));
    view.attr("setflags")(false);
    return view;
}

/// Returns an owning numpy array holding a copy of rGlobalIds. The C++ index accessors
/// (e.g. DistributedCsrMatrix::GetDiagonalIndex2DataInGlobalNumbering) compute a fresh
/// container and return it by value on every call, so a zero-copy view over that data
/// would dangle as soon as the temporary is destroyed. Copying into an owning array
/// keeps the data alive for as long as the returned numpy array.
template <class TGlobalIdsType>
pybind11::array_t<typename TGlobalIdsType::value_type> CreateOwningNumpyCopy(const TGlobalIdsType& rGlobalIds)
{
    const auto n = rGlobalIds.size();
    pybind11::array_t<typename TGlobalIdsType::value_type> result(
        static_cast<pybind11::ssize_t>(n));
    auto* p_result = result.mutable_data();
    for (std::size_t i = 0; i < n; ++i) {
        p_result[i] = rGlobalIds[i];
    }
    return result;
}

} // unnamed namespace

void AddDistributedSparseMatricesToPython(pybind11::module& m)
{
    namespace py = pybind11;
    typedef std::size_t IndexType;
    typedef std::size_t MPIIndexType;

    using ElementsContainerType = typename ModelPart::ElementsContainerType;
    using ConditionsContainerType = typename ModelPart::ConditionsContainerType;

    py::class_<DistributedNumbering<IndexType>,DistributedNumbering<IndexType>::Pointer>(m,"DistributedNumbering")
        .def(py::init<const DataCommunicator&, IndexType>())
        .def(py::init<const DataCommunicator&, IndexType, MPIIndexType>())
        .def("GetComm", &DistributedNumbering<IndexType>::GetComm, py::return_value_policy::reference_internal)
        .def("LocalSize", &DistributedNumbering<IndexType>::LocalSize)
        .def("Size", &DistributedNumbering<IndexType>::Size)
        .def("IsLocal", &DistributedNumbering<IndexType>::IsLocal)
        .def("LocalId", &DistributedNumbering<IndexType>::LocalId)
        .def("GlobalId", &DistributedNumbering<IndexType>::GlobalId)
        .def("RemoteLocalId", &DistributedNumbering<IndexType>::RemoteLocalId)
        .def("OwnerRank", &DistributedNumbering<IndexType>::OwnerRank)
        .def("GetCpuBounds", &DistributedNumbering<IndexType>::GetCpuBounds, py::return_value_policy::reference_internal)
        ;

    py::class_<DistributedVectorExporter<IndexType>,DistributedVectorExporter<IndexType>::Pointer>(m,"DistributedVectorExporter")
        .def(py::init<const DataCommunicator&, const std::vector<IndexType>&, const DistributedNumbering<IndexType>&>())
        .def("GetComm", &DistributedVectorExporter<IndexType>::GetComm, py::return_value_policy::reference_internal)
        .def("ApplyAddition", 
            &DistributedVectorExporter<IndexType>::Apply<DistributedSystemVector<double,IndexType>, DenseVector<double>, std::plus<double>>)
        .def("ApplySubtraction", 
            &DistributedVectorExporter<IndexType>::Apply<DistributedSystemVector<double,IndexType>, DenseVector<double>, std::minus<double>>)
        ;

    py::class_<DistributedVectorImporter<double,IndexType>,DistributedVectorImporter<double,IndexType>::Pointer>(m,"DistributedVectorImporter")
        .def(py::init<const DataCommunicator&, const std::vector<IndexType>&, const DistributedNumbering<IndexType>&>())
        .def("GetComm", &DistributedVectorImporter<double,IndexType>::GetComm, py::return_value_policy::reference_internal)
        .def("ImportData", &DistributedVectorImporter<double,IndexType>::ImportData)
        ;

    py::class_<DistributedSparseGraph<IndexType>, DistributedSparseGraph<IndexType>::Pointer>(m,"DistributedSparseGraph")
        .def(py::init<const IndexType, DataCommunicator&>())
        .def("GetComm", &DistributedSparseGraph<IndexType>::GetComm, py::return_value_policy::reference_internal)
        .def("Size", &DistributedSparseGraph<IndexType>::Size)
        .def("LocalSize", &DistributedSparseGraph<IndexType>::LocalSize)
        .def("Has", &DistributedSparseGraph<IndexType>::Has)
        .def("GetRowNumbering", &DistributedSparseGraph<IndexType>::GetRowNumbering, py::return_value_policy::reference_internal)
        .def("ComputeLocalMinMaxColumnIndex", &DistributedSparseGraph<IndexType>::ComputeLocalMinMaxColumnIndex)
        .def("ComputeMaxGlobalColumnIndex", &DistributedSparseGraph<IndexType>::ComputeMaxGlobalColumnIndex)
        .def("AddEntry", &DistributedSparseGraph<IndexType>::AddEntry)
        .def("Finalize", &DistributedSparseGraph<IndexType>::Finalize)
        .def("GetLocalGraph", &DistributedSparseGraph<IndexType>::GetLocalGraph, py::return_value_policy::reference_internal)
        .def("AddEntries", [](DistributedSparseGraph<IndexType>& self, std::vector<IndexType>& indices){
            self.AddEntries(indices);
        })
        .def("AddEntries", [](DistributedSparseGraph<IndexType>& self, std::vector<IndexType>& row_indices, std::vector<IndexType>& col_indices){
            self.AddEntries(row_indices, col_indices);
        })
        .def("__str__", PrintObject<DistributedSparseGraph<IndexType>>)
        ;

    py::class_<DistributedSystemVector<double,IndexType>,  DistributedSystemVector<double,IndexType>::Pointer>(m,"DistributedSystemVector", py::buffer_protocol())
        .def(py::init<const DistributedSparseGraph<IndexType>&>())
        .def(py::init<DistributedSystemVector<double,IndexType>&>())
        .def(py::init<const DistributedNumbering<IndexType>&>())
        .def("copy", [](const DistributedSystemVector<double,IndexType>& self){
            return Kratos::make_shared<DistributedSystemVector<double,IndexType>>(self);
        })
        .def("GetComm", &DistributedSystemVector<double,IndexType>::GetComm, py::return_value_policy::reference_internal)
        .def("LocalSize", [](const DistributedSystemVector<double,IndexType>& self)
            {return self.LocalSize();})
        .def("NonLocalSize", &DistributedSystemVector<double,IndexType>::NonLocalSize)
        .def("TotalBufferSize", &DistributedSystemVector<double,IndexType>::TotalBufferSize)
        .def("IsStructureFinalized", &DistributedSystemVector<double,IndexType>::IsStructureFinalized)
        .def("AddEntry", &DistributedSystemVector<double,IndexType>::AddEntry)
        .def("AddEntries", [](DistributedSystemVector<double,IndexType>& self, const std::vector<IndexType>& rIndices) {
            self.AddEntries(rIndices.begin(), rIndices.end());
        })
        .def("FinalizeNonLocalStructure", &DistributedSystemVector<double,IndexType>::FinalizeNonLocalStructure)
        .def("FindValueIndex", &DistributedSystemVector<double,IndexType>::FindValueIndex)
        .def("Has", &DistributedSystemVector<double,IndexType>::Has)
        .def("AssembleEntry", &DistributedSystemVector<double,IndexType>::AssembleEntry)
        .def("GetLocalData", [](DistributedSystemVector<double,IndexType>& self) {
            // zero-copy view over the Local part [0, LocalSize()) of the values buffer
            return CreateNumpyView(self, self.GetLocalData());
        })
        .def("CopyLocalDataAsVector", [](const DistributedSystemVector<double,IndexType>& self) {
            const auto r_local_data = self.GetLocalData();
            DenseVector<double> local_data(r_local_data.size(), false);
            for (IndexType i = 0; i < r_local_data.size(); ++i) {
                local_data[i] = r_local_data[i];
            }
            return local_data;
        })
        .def_buffer([](DistributedSystemVector<double,IndexType>& self) -> py::buffer_info {
            const auto& r_local_data = self.GetLocalData();
            return py::buffer_info(
                r_local_data.data(),
                sizeof(double),
                py::format_descriptor<double>::format(),
                1,
                { r_local_data.size() },
                { sizeof(double) }
            );
        })
        .def("value_data", [](DistributedSystemVector<double,IndexType>& self) {
            return CreateNumpyView(self, self.value_data());
        })
        .def("local_value_data", [](DistributedSystemVector<double,IndexType>& self) {
            return CreateNumpyView(self, self.local_value_data());
        })
        .def("non_local_value_data", [](DistributedSystemVector<double,IndexType>& self) {
            return CreateNumpyView(self, self.non_local_value_data());
        })
        .def("GetAssembleCommunicationScheme", [](DistributedSystemVector<double,IndexType>& self) {
            // Communication graph of FinalizeAssemble() as zero-copy (read-only) numpy views,
            // so the exchange can be performed externally (e.g. Python with mpi4py, or cupy):
            //   colors:        partner rank for each communication epoch (-1 = idle)
            //   send_slices:   (num_ranks, 2) [offset, count] into value_data() of the contiguous
            //                  block of non-local values to send to each owner rank
            //   recv_slices:   (num_ranks, 2) [offset, count] into recv_indices
            //   recv_indices:  positions within value_data() to which the received values are added
            //                  (counterpart of the matrix's recv_value_indices: the vector scatters
            //                  by position into the flat value array)
            // The views keep the container alive, but their contents are only valid until the
            // next BeginAssemble()/Clear() rebuilds the vector's exporter.
            const auto& r_exporter = self.GetExporter();
            KRATOS_ERROR_IF(!r_exporter.IsSourceCanonical())
                << "GetAssembleCommunicationScheme: the source entries are not in the canonical "
                << "per-rank block order, so the send slices cannot view contiguous blocks of "
                << "value_data()" << std::endl;
            const std::size_t num_ranks = static_cast<std::size_t>(self.GetComm().Size());
            py::dict scheme;
            scheme["colors"] = CreateNumpyViewFromVector(self, r_exporter.GetCommunicationColors());
            scheme["send_slices"] = CreateNumpyView2DFromVector(self, r_exporter.GetSendSlices(), num_ranks, 2);
            scheme["recv_slices"] = CreateNumpyView2DFromVector(self, r_exporter.GetRecvSlices(), num_ranks, 2);
            scheme["recv_indices"] = CreateNumpyViewFromVector(self, r_exporter.GetRecvLocalIndices());
            return scheme;
        }, "Returns the assembly communication scheme of the vector as read-only numpy views")
        .def("GetEquationIdVectorIndices", [](DistributedSystemVector<double,IndexType>& rV, const py::array_t<int>& rConnectivities) {
            return SparseAssemblyPythonUtils::GetEquationIdVectorIndices<int>(rV, rConnectivities);
        }, py::return_value_policy::move)
        .def("GetEquationIdVectorIndices", [](DistributedSystemVector<double,IndexType>& rV, const py::array_t<int64_t>& rConnectivities) {
            return SparseAssemblyPythonUtils::GetEquationIdVectorIndices<int64_t>(rV, rConnectivities);
        }, py::return_value_policy::move)
        .def("GetEquationIdVectorIndices", [](DistributedSystemVector<double,IndexType>& rV, const ElementsContainerType& rElements, const ProcessInfo& rProcessInfo) {
            return SparseAssemblyPythonUtils::GetEquationIdVectorIndices<int, DistributedSystemVector<double,IndexType>, ElementsContainerType>(rV, rElements, rProcessInfo);
        }, py::return_value_policy::move)
        .def("GetEquationIdVectorIndices", [](DistributedSystemVector<double,IndexType>& rV, const ConditionsContainerType& rConditions, const ProcessInfo& rProcessInfo) {
            return SparseAssemblyPythonUtils::GetEquationIdVectorIndices<int, DistributedSystemVector<double,IndexType>, ConditionsContainerType>(rV, rConditions, rProcessInfo);
        }, py::return_value_policy::move)
        .def("AssembleWithVectorIndices", [](DistributedSystemVector<double,IndexType>& rV, const py::array_t<double>& rRightHandSideContributions, const py::array_t<int>& rEqIdsVecIndices) {
            SparseAssemblyPythonUtils::AssembleVectorWithIndicesTemplated<int>(rRightHandSideContributions, rEqIdsVecIndices, rV);
        })
        .def("AssembleWithVectorIndices", [](DistributedSystemVector<double,IndexType>& rV, const py::array_t<double>& rRightHandSideContributions, const py::array_t<int64_t>& rEqIdsVecIndices) {
            SparseAssemblyPythonUtils::AssembleVectorWithIndicesTemplated<int64_t>(rRightHandSideContributions, rEqIdsVecIndices, rV);
        })
        .def("AssembleWithEquationIds", [](DistributedSystemVector<double,IndexType>& rV, const py::array_t<double>& rRightHandSideContributions, const py::array_t<int>& rEqIds) {
            SparseAssemblyPythonUtils::AssembleVectorWithEquationIdsTemplated<int>(rRightHandSideContributions, rEqIds, rV);
        })
        .def("AssembleWithEquationIds", [](DistributedSystemVector<double,IndexType>& rV, const py::array_t<double>& rRightHandSideContributions, const py::array_t<int64_t>& rEqIds) {
            SparseAssemblyPythonUtils::AssembleVectorWithEquationIdsTemplated<int64_t>(rRightHandSideContributions, rEqIds, rV);
        })
        .def("GetNumbering", &DistributedSystemVector<double,IndexType>::GetNumbering, py::return_value_policy::reference_internal)
        .def("Size", &DistributedSystemVector<double,IndexType>::Size)
        .def("size", &DistributedSystemVector<double,IndexType>::Size)
        .def("Clear", &DistributedSystemVector<double,IndexType>::Clear)
        .def("SetValue", &DistributedSystemVector<double,IndexType>::SetValue)
        .def("__setitem__", [](DistributedSystemVector<double,IndexType>& self, const IndexType i, const double value){self[i] = value;} )
        .def("__getitem__", [](const DistributedSystemVector<double,IndexType>& self, const IndexType i){return self[i];} )
        .def("Add", &DistributedSystemVector<double,IndexType>::Add)
        .def("BeginAssemble", &DistributedSystemVector<double,IndexType>::BeginAssemble)
        .def("FinalizeAssemble", &DistributedSystemVector<double,IndexType>::FinalizeAssemble)
        .def("Assemble", [](DistributedSystemVector<double,IndexType>& self,
                            Vector& values,
                            std::vector<IndexType>& indices){
        self.Assemble(values,indices);
        })
        .def("Dot", &DistributedSystemVector<double,IndexType>::Dot, py::arg("other_vector"), py::arg("gather_on_rank") = 0)

        //inplace
        .def("__iadd__", [](DistributedSystemVector<double,IndexType>& self, const DistributedSystemVector<double,IndexType>& other_vec) -> DistributedSystemVector<double,IndexType>& {self += other_vec; return self;}, py::is_operator() )
        .def("__isub__", [](DistributedSystemVector<double,IndexType>& self, const DistributedSystemVector<double,IndexType>& other_vec) -> DistributedSystemVector<double,IndexType>& {self -= other_vec;  return self;}, py::is_operator() )
        .def("__imul__", [](DistributedSystemVector<double,IndexType>& self, const double& value) -> DistributedSystemVector<double,IndexType>& { self*=value; return self;}, py::is_operator() )
        .def("__itruediv__", [](DistributedSystemVector<double,IndexType>& self, const double& value) -> DistributedSystemVector<double,IndexType>& { self/=value; return self;} , py::is_operator())
        .def("SetLocalData", [](DistributedSystemVector<double,IndexType>& self, const DenseVector<double>& data) {
            auto& r_local_data = self.GetLocalData();
            KRATOS_ERROR_IF(r_local_data.size() != data.size())
                << "Size mismatch in SetLocalData: " << r_local_data.size() << " vs " << data.size() << std::endl;
            for (IndexType i = 0; i < r_local_data.size(); ++i) {
                r_local_data[i] = data[i];
            }
        })
        .def("Assign", [](DistributedSystemVector<double,IndexType>& self, const DistributedSystemVector<double,IndexType>& other_vec){self = other_vec; } )
        .def("Add", [](DistributedSystemVector<double,IndexType>& self, const DistributedSystemVector<double,IndexType>& other_vec){self += other_vec; } )
        .def("Sub", [](DistributedSystemVector<double,IndexType>& self, const DistributedSystemVector<double,IndexType>& other_vec){self -= other_vec;  } )
        .def("Mult", [](DistributedSystemVector<double,IndexType>& self, const double value){ self*=value; } )
        .def("Div", [](DistributedSystemVector<double,IndexType>& self, const double value){ self/=value; } )
        //out of place
        .def("__mul__", [](const DistributedSystemVector<double,IndexType>& self, const double factor) -> DistributedSystemVector<double,IndexType>::Pointer{
            auto paux = std::make_shared<DistributedSystemVector<double,IndexType>>(self);
            (*paux) *= factor;
            return paux;}, py::is_operator())
        .def("__rmul__", [](const DistributedSystemVector<double,IndexType>& self, const double factor) -> DistributedSystemVector<double,IndexType>::Pointer{
            auto paux = std::make_shared<DistributedSystemVector<double,IndexType>>(self);
            (*paux) *= factor;
            return paux;}, py::is_operator())
        .def("__add__", [](const DistributedSystemVector<double,IndexType>& vec1, const DistributedSystemVector<double,IndexType>& vec2){ //implies an internal copy
                auto paux = std::make_shared<DistributedSystemVector<double,IndexType>>(vec1);
                *paux += vec2;
                return paux;}
                , py::is_operator())
        .def("__sub__", [](const DistributedSystemVector<double,IndexType>& vec1, const DistributedSystemVector<double,IndexType>& vec2){ //implies an internal copy
                auto paux = std::make_shared<DistributedSystemVector<double,IndexType>>(vec1);
                *paux -= vec2;
                return paux;}
                , py::is_operator())
        //access operators
        .def("__setitem__", [](DistributedSystemVector<double,IndexType>& self, const unsigned int i, const double value){self[i] = value;} )
        .def("__getitem__", [](const DistributedSystemVector<double,IndexType>& self, const unsigned int i){return self[i];} )
        .def("__str__", PrintObject<DistributedSystemVector<double,IndexType>>)
        ;


    py::class_<DistributedCsrMatrix<double,IndexType>, DistributedCsrMatrix<double,IndexType>::Pointer>(m,"DistributedCsrMatrix")
        .def(py::init<const DistributedSparseGraph<IndexType>&>())
        .def(py::init<const DistributedCsrMatrix<double,IndexType>&>())
        .def("copy", [](const DistributedCsrMatrix<double,IndexType>& self){
            return Kratos::make_shared<DistributedCsrMatrix<double,IndexType>>(self);
        })
        .def("GetComm", &DistributedCsrMatrix<double,IndexType>::GetComm, py::return_value_policy::reference_internal)
        .def("GetRowNumbering", &DistributedCsrMatrix<double,IndexType>::GetRowNumbering, py::return_value_policy::reference_internal)
        .def("GetColNumbering", &DistributedCsrMatrix<double,IndexType>::GetColNumbering, py::return_value_policy::reference_internal)
        .def("SetValue", &DistributedCsrMatrix<double,IndexType>::SetValue)
        .def("local_size1", &DistributedCsrMatrix<double,IndexType>::local_size1)
        .def("size2", &DistributedCsrMatrix<double,IndexType>::size2)
        .def("Clear", &DistributedCsrMatrix<double,IndexType>::Clear)
        .def("GetDiagonalBlock", [](DistributedCsrMatrix<double,IndexType>& self) -> CsrMatrix<double,IndexType>&
             {return self.GetDiagonalBlock();}, py::return_value_policy::reference_internal)
        .def("GetOffDiagonalBlock", [](DistributedCsrMatrix<double,IndexType>& self) -> CsrMatrix<double,IndexType>&
             {return self.GetOffDiagonalBlock();}, py::return_value_policy::reference_internal)
        .def("GetOffDiagonalLocalIds", [](DistributedCsrMatrix<double,IndexType>& self)
             {return self.GetOffDiagonalLocalIds();})
        .def("GetOffDiagonalGlobalIds", [](DistributedCsrMatrix<double,IndexType>& self)
            {
                return std::vector<IndexType>(self.GetOffDiagonalGlobalIds().begin(), self.GetOffDiagonalGlobalIds().end());
            })
        .def("GetOffDiagonalBlockLocalId", &DistributedCsrMatrix<double,IndexType>::GetOffDiagonalBlockLocalId)
        .def("GetOffDiagonalBlockGlobalId", &DistributedCsrMatrix<double,IndexType>::GetOffDiaGlobalId)
        .def("__setitem__", [](DistributedCsrMatrix<double,IndexType>& self,
            const IndexType i,
            const IndexType j,
            const double value){
            self.GetLocalDataByGlobalId(i,j) = value;} )
        .def("__getitem__", [](DistributedCsrMatrix<double,IndexType>& self,
            const IndexType i,
            const IndexType j){
            return self.GetLocalDataByGlobalId(i,j);} )
        .def("GetDiagonalIndex2DataInGlobalNumbering", [](DistributedCsrMatrix<double,IndexType>& self) {
            return CreateOwningNumpyCopy(self.GetDiagonalIndex2DataInGlobalNumbering());
        } )
        .def("GetOffDiagonalIndex2DataInGlobalNumbering", [](DistributedCsrMatrix<double,IndexType>& self) {
            return CreateOwningNumpyCopy(self.GetOffDiagonalIndex2DataInGlobalNumbering());
        } )
        .def("SpMV", [](DistributedCsrMatrix<double,IndexType>& rA,
                        DistributedSystemVector<double,IndexType>& x,
                        DistributedSystemVector<double,IndexType>& y){
            rA.SpMV(x,y);
        })
        .def("__matmul__", [](const DistributedCsrMatrix<double,IndexType>& rA,const DistributedSystemVector<double,IndexType>& x){
            auto py  = std::make_shared<DistributedSystemVector<double,IndexType>>(rA.GetRowNumbering());
            py->SetValue(0.0); 
            rA.SpMV(x,*py);
            return py;
        }, py::is_operator())
        .def("TransposeSpMV", [](DistributedCsrMatrix<double,IndexType>& rA,
                        DistributedSystemVector<double,IndexType>& x,
                        DistributedSystemVector<double,IndexType>& y){
            //TransposeSpMV always returns the exporter it used (constructing one on the fly when none is passed);
            //the exporter is not exposed to python, so the binding owns and releases it here
            auto p_transpose_exporter = rA.TransposeSpMV(x,y);
        })
        .def("SpMM", [](const DistributedCsrMatrix<double,IndexType>& self,
                        const DistributedCsrMatrix<double,IndexType>& rB){
            return DistributedAmgclCSRSpMMUtilities::SparseMultiply(self,rB);
        })
        .def("__matmul__", [](const DistributedCsrMatrix<double,IndexType>& self,
                        const DistributedCsrMatrix<double,IndexType>& rB){
            return DistributedAmgclCSRSpMMUtilities::SparseMultiply(self,rB);
        })
        .def("Transpose", [](DistributedCsrMatrix<double,IndexType>& rA){
            return AmgclDistributedCSRConversionUtilities::Transpose<double,IndexType>(rA);
        })
        .def("NormFrobenius", &DistributedCsrMatrix<double,IndexType>::NormFrobenius)
        .def("BeginAssemble", &DistributedCsrMatrix<double,IndexType>::BeginAssemble)
        .def("FinalizeAssemble", &DistributedCsrMatrix<double,IndexType>::FinalizeAssemble)
        .def("Assemble", [](DistributedCsrMatrix<double,IndexType>& rA,
                            Matrix& values,
                            std::vector<IndexType>& indices){
            rA.Assemble(values,indices);
            })
        .def("Assemble", [](DistributedCsrMatrix<double,IndexType>& rA,
                            Matrix& values,
                            std::vector<IndexType>& row_indices,
                            std::vector<IndexType>& col_indices){
            rA.Assemble(values,row_indices, col_indices);
            })
        .def("AssembleEntry", [](DistributedCsrMatrix<double,IndexType>& rA, double value, IndexType I, IndexType J){
            rA.AssembleEntry(value,I,J);
            })
        .def("ApplyHomogeneousDirichlet", &DistributedCsrMatrix<double,IndexType>::ApplyHomogeneousDirichlet )
        .def("ToSerialCSR", &DistributedCsrMatrix<double,IndexType>::ToSerialCSR )
        .def("FindValueIndex", &DistributedCsrMatrix<double,IndexType>::FindValueIndex)
        .def("Has", &DistributedCsrMatrix<double,IndexType>::Has)
        .def("diag_nnz", &DistributedCsrMatrix<double,IndexType>::diag_nnz)
        .def("off_diag_nnz", &DistributedCsrMatrix<double,IndexType>::off_diag_nnz)
        .def("non_local_nnz", &DistributedCsrMatrix<double,IndexType>::non_local_nnz)
        .def("total_cached_values_size", &DistributedCsrMatrix<double,IndexType>::total_cached_values_size)
        .def("raw_index1_data", [](DistributedCsrMatrix<double,IndexType>& self) {
            return CreateNumpyView(self, self.raw_index1_data());
        })
        .def("raw_index2_data", [](DistributedCsrMatrix<double,IndexType>& self) {
            return CreateNumpyView(self, self.raw_index2_data());
        })
        .def("value_data", [](DistributedCsrMatrix<double,IndexType>& self) {
            return CreateNumpyView(self, self.value_data());
        })
        .def("non_local_value_data", [](DistributedCsrMatrix<double,IndexType>& self) {
            return CreateNumpyView(self, self.non_local_value_data());
        })
        .def("GetAssembleCommunicationScheme", [](DistributedCsrMatrix<double,IndexType>& self) {
            // Communication graph of FinalizeAssemble() as zero-copy (read-only) numpy views,
            // so the exchange can be performed externally (e.g. Python with mpi4py, or cupy):
            //   colors:              partner rank for each communication epoch (-1 = idle)
            //   send_slices:         (num_ranks, 2) [offset, count] into value_data()
            //   recv_slices:         (num_ranks, 2) [offset, count] into recv_value_indices
            //   recv_value_indices:  scatter-add target positions into value_data()
            // The views keep the container alive, but their contents are only valid until
            // Clear() releases the communication metadata.
            const std::size_t num_ranks = static_cast<std::size_t>(self.GetComm().Size());
            py::dict scheme;
            scheme["colors"] = CreateNumpyViewFromVector(self, self.GetAssembleCommunicationColors());
            scheme["send_slices"] = CreateNumpyView2DFromVector(self, self.GetAssembleSendSlices(), num_ranks, 2);
            scheme["recv_slices"] = CreateNumpyView2DFromVector(self, self.GetAssembleRecvSlices(), num_ranks, 2);
            scheme["recv_value_indices"] = CreateNumpyViewFromVector(self, self.GetAssembleRecvValueIndices());
            return scheme;
        }, "Returns the assembly communication scheme of the matrix as read-only numpy views")
        .def("GetEquationIdCsrIndices", [](const DistributedCsrMatrix<double,IndexType>& rA, const py::array_t<int>& rConnectivities) {
            return SparseAssemblyPythonUtils::GetEquationIdCsrIndices<int>(rA, rConnectivities);
        }, py::return_value_policy::move)
        .def("GetEquationIdCsrIndices", [](const DistributedCsrMatrix<double,IndexType>& rA, const py::array_t<int64_t>& rConnectivities) {
            return SparseAssemblyPythonUtils::GetEquationIdCsrIndices<int64_t>(rA, rConnectivities);
        }, py::return_value_policy::move)
        .def("GetEquationIdCsrIndices", [](const DistributedCsrMatrix<double,IndexType>& rA, const ElementsContainerType& rElements, const ProcessInfo& rProcessInfo) {
            return SparseAssemblyPythonUtils::GetEquationIdCsrIndices<int, DistributedCsrMatrix<double,IndexType>, ElementsContainerType>(rA, rElements, rProcessInfo);
        }, py::return_value_policy::move)
        .def("GetEquationIdCsrIndices", [](const DistributedCsrMatrix<double,IndexType>& rA, const ConditionsContainerType& rConditions, const ProcessInfo& rProcessInfo) {
            return SparseAssemblyPythonUtils::GetEquationIdCsrIndices<int, DistributedCsrMatrix<double,IndexType>, ConditionsContainerType>(rA, rConditions, rProcessInfo);
        }, py::return_value_policy::move)
        .def("AssembleWithCsrIndices", [](DistributedCsrMatrix<double,IndexType>& rA, const py::array_t<double>& rLeftHandSideContributions, const py::array_t<int>& rEqIdsCsrIndices) {
            SparseAssemblyPythonUtils::AssembleWithCsrIndicesTemplated<int>(rLeftHandSideContributions, rEqIdsCsrIndices, rA);
        })
        .def("AssembleWithCsrIndices", [](DistributedCsrMatrix<double,IndexType>& rA, const py::array_t<double>& rLeftHandSideContributions, const py::array_t<int64_t>& rEqIdsCsrIndices) {
            SparseAssemblyPythonUtils::AssembleWithCsrIndicesTemplated<int64_t>(rLeftHandSideContributions, rEqIdsCsrIndices, rA);
        })
        .def("AssembleWithEquationIds", [](DistributedCsrMatrix<double,IndexType>& rA, const py::array_t<double>& rLeftHandSideContributions, const py::array_t<int>& rEqIds) {
            SparseAssemblyPythonUtils::AssembleWithEquationIdsTemplated<int>(rLeftHandSideContributions, rEqIds, rA);
        })
        .def("AssembleWithEquationIds", [](DistributedCsrMatrix<double,IndexType>& rA, const py::array_t<double>& rLeftHandSideContributions, const py::array_t<int64_t>& rEqIds) {
            SparseAssemblyPythonUtils::AssembleWithEquationIdsTemplated<int64_t>(rLeftHandSideContributions, rEqIds, rA);
        })
        .def("__str__", PrintObject<DistributedCsrMatrix<double,IndexType>>);
}

} // namespace Kratos::Python

