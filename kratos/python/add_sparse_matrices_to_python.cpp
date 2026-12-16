//    |  /           |
//    ' /   __| _` | __|  _ \   __|
//    . \  |   (   | |   (   |\__ `
//   _|\_\_|  \__,_|\__|\___/ ____/
//                   Multi-Physics
//
//  License:         BSD License
//                   Kratos default license: kratos/license.txt
//
//  Main authors:    Pooyan Dadvand
//

// System includes

// External includes
#include <pybind11/numpy.h>

// Project includes
#include "includes/define_python.h"
#include "includes/default_interface.h"
#include "python/add_sparse_matrices_to_python.h"
#include "python/numpy_utils.h"
#include "python/sparse_matrix_python_assembly_utils.h"
#include "containers/nd_data.h"
#include "containers/sparse_graph.h"
#include "containers/sparse_contiguous_row_graph.h"
#include "containers/csr_matrix.h"
#include "containers/system_vector.h"
#include "utilities/amgcl_csr_spmm_utilities.h"

namespace Kratos::Python
{

namespace py = pybind11;

namespace {

/// @brief Non-owning 1-D view over a contiguous float64 numpy array.
/// @details Satisfies the interface required by the CsrMatrix SpMV / TransposeSpMV templates
///          (size(), operator(), operator[]) so that they can operate directly on numpy
///          buffers (e.g. the zero-copy DistributedSystemVector::GetLocalData() view)
///          without copying into a Kratos::Vector.
class ContiguousNumpyDoubleView
{
public:
    ContiguousNumpyDoubleView(const py::array& rArray, const bool RequireWritable, const char* pName)
    {
        py::buffer_info info = rArray.request();
        KRATOS_ERROR_IF(info.ndim != 1)
            << pName << " must be a 1-D array, got ndim = " << info.ndim << std::endl;
        KRATOS_ERROR_IF(info.itemsize != static_cast<py::ssize_t>(sizeof(double)) ||
                        info.format != py::format_descriptor<double>::format())
            << pName << " must have dtype float64" << std::endl;
        KRATOS_ERROR_IF(info.shape[0] > 1 && info.strides[0] != static_cast<py::ssize_t>(sizeof(double)))
            << pName << " must be contiguous" << std::endl;
        KRATOS_ERROR_IF(RequireWritable && !rArray.writeable())
            << pName << " must be writeable" << std::endl;

        mpData = static_cast<double*>(info.ptr);
        mSize = static_cast<std::size_t>(info.shape[0]);
    }

    std::size_t size() const noexcept { return mSize; }

    double& operator()(const std::size_t i) noexcept { return mpData[i]; }
    const double& operator()(const std::size_t i) const noexcept { return mpData[i]; }
    double& operator[](const std::size_t i) noexcept { return mpData[i]; }
    const double& operator[](const std::size_t i) const noexcept { return mpData[i]; }

private:
    double* mpData = nullptr;
    std::size_t mSize = 0;
};

} // unnamed namespace

void AddSparseMatricesToPython(pybind11::module& m)
{
    namespace py = pybind11;
    typedef std::size_t IndexType;
    using CsrMatrixType = CsrMatrix<double, IndexType>;
    using SystemVectorType = SystemVector<double, IndexType>;

    using ElementsContainerType = typename ModelPart::ElementsContainerType;
    using ConditionsContainerType = typename ModelPart::ConditionsContainerType;


    //************************************************************************************************************
    //************************************************************************************************************
    py::class_<SparseGraph<IndexType>, SparseGraph<IndexType>::Pointer >(m, "SparseGraph")
    .def(py::init<>())
    .def(py::init<IndexType>())
    .def("GetComm", &SparseGraph<IndexType>::GetComm, py::return_value_policy::reference_internal)
    .def("Size", &SparseGraph<IndexType>::Size)
    .def("IsEmpty", &SparseGraph<IndexType>::IsEmpty)
    .def("AddEntry", &SparseGraph<IndexType>::AddEntry)
    .def("Finalize", &SparseGraph<IndexType>::Finalize)
    .def("GetGraph", &SparseGraph<IndexType>::GetGraph, py::return_value_policy::reference_internal)
    .def("AddEntries", [](SparseGraph<IndexType>& self, std::vector<IndexType>& indices){
        self.AddEntries(indices);
    })
    .def("AddEntries", [](SparseGraph<IndexType>& self, std::vector<IndexType>& row_indices, std::vector<IndexType>& col_indices){
        self.AddEntries(row_indices, col_indices);
    })
    .def("ExportSingleVectorRepresentation", &SparseGraph<IndexType>::ExportSingleVectorRepresentation)
    .def("__str__", PrintObject<SparseGraph<IndexType>>);


    //************************************************************************************************************
    //************************************************************************************************************
    py::class_<SparseContiguousRowGraph<IndexType>, SparseContiguousRowGraph<IndexType>::Pointer >(m, "SparseContiguousRowGraph")
    .def(py::init<IndexType>())
    .def("GetComm", &SparseContiguousRowGraph<IndexType>::GetComm, py::return_value_policy::reference_internal)
    .def("Size", &SparseContiguousRowGraph<IndexType>::Size)
    .def("AddEntry", &SparseContiguousRowGraph<IndexType>::AddEntry)
    .def("AddEntries", [](SparseContiguousRowGraph<IndexType>& self, std::vector<IndexType>& indices){
        self.AddEntries(indices);
    })
    .def("AddEntries", [](SparseContiguousRowGraph<IndexType>& self, std::vector<IndexType>& row_indices, std::vector<IndexType>& col_indices){
        self.AddEntries(row_indices, col_indices);
    })
    .def("Finalize", &SparseContiguousRowGraph<IndexType>::Finalize)
    .def("GetGraph", &SparseContiguousRowGraph<IndexType>::GetGraph)
    .def("ExportSingleVectorRepresentation", &SparseContiguousRowGraph<IndexType>::ExportSingleVectorRepresentation)
    .def("__str__", PrintObject<SparseContiguousRowGraph<IndexType>>)
    ;


    //************************************************************************************************************
    //************************************************************************************************************
    py::class_<CsrMatrixType, CsrMatrixType::Pointer >(m, "CsrMatrix")
    .def(py::init<>())
    .def(py::init<const DataCommunicator&>())
    .def(py::init<const CsrMatrixType&>())
    .def(py::init<SparseGraph<IndexType>&>())
    .def(py::init<SparseContiguousRowGraph<IndexType>&>())
    .def("copy", [](const CsrMatrixType& self){
        return Kratos::make_shared<CsrMatrixType>(self);
    })
    .def("GetComm", &CsrMatrixType::GetComm, py::return_value_policy::reference_internal)
    .def("SetValue", &CsrMatrixType::SetValue)
    .def("Size1", &CsrMatrixType::size1)
    .def("Size2", &CsrMatrixType::size2)
    .def("size1", &CsrMatrixType::size1)
    .def("size2", &CsrMatrixType::size2)
    .def("nnz", &CsrMatrixType::nnz)
    .def("FindValueIndex", &CsrMatrixType::FindValueIndex)
    .def("Has", &CsrMatrixType::Has)
    .def("IsOwnerOfData", &CsrMatrixType::IsOwnerOfData)
    .def("index1_data", [](CsrMatrixType& self){
            return py::array_t<IndexType>(
                self.index1_data().size(),
                self.index1_data().begin(),
                py::cast(self) //this is fundamental to avoid copying
            );
    }, py::return_value_policy::reference_internal)
    .def("index2_data", [](CsrMatrixType& self){
            return py::array_t<IndexType>(
                self.index2_data().size(),
                self.index2_data().begin(),
                py::cast(self) //this is fundamental to avoid copying
            );
    }, py::return_value_policy::reference_internal)
    .def("value_data", [](CsrMatrixType& self){
            return py::array_t<double>(
                self.value_data().size(),
                self.value_data().begin(),
                py::cast(self) //this is fundamental to avoid copying
            );
    }, py::return_value_policy::reference_internal)
    .def_property_readonly("shape", [](const CsrMatrixType& self){
            return py::make_tuple(self.size1(), self.size2());
    })
    .def("diagonal", [](const CsrMatrixType& self){
            const IndexType n_rows = self.size1();
            py::array_t<double> diagonal(n_rows);
            auto diagonal_proxy = diagonal.mutable_unchecked<1>();
            const auto& r_index1 = self.index1_data();
            const auto& r_index2 = self.index2_data();
            const auto& r_values = self.value_data();
            IndexPartition<IndexType>(n_rows).for_each([&](IndexType i) {
                diagonal_proxy(i) = 0.0;
                const IndexType row_begin = r_index1[i];
                const IndexType row_end = r_index1[i+1];
                for (IndexType k = row_begin; k < row_end; ++k) {
                    if (r_index2[k] == i) {
                        diagonal_proxy(i) = r_values[k];
                        break;
                    }
                }
            });
            return diagonal;
    })
    .def("__setitem__", [](CsrMatrixType& self, const std::pair<int,int> index, const double value)
        {
            const int index_i = index.first;
            const int index_j = index.second;
            self(index_i,index_j) = value;
        })
    .def("__getitem__", [](const CsrMatrixType& self, const std::pair<int,int> index)
        {
            const int index_i = index.first;
            const int index_j = index.second;
            return self(index_i, index_j);
        })
    .def("SpMV", [](const CsrMatrixType& rA, const SystemVectorType& x, SystemVectorType& y){
        rA.SpMV(x,y);
    })
    .def("SpMV", [](const CsrMatrixType& rA, const Vector& x, Vector& y){
        rA.SpMV(x,y);
    })
    .def("SpMV", [](const CsrMatrixType& rA, const py::array& x, Vector& y){
        ContiguousNumpyDoubleView x_view(x, false, "SpMV input");
        rA.SpMV(x_view, y);
    })
    .def("SpMV", [](const CsrMatrixType& rA, const Vector& x, const py::array& y){
        ContiguousNumpyDoubleView y_view(y, true, "SpMV output");
        rA.SpMV(x, y_view);
    })
    .def("SpMV", [](const CsrMatrixType& rA, const py::array& x, const py::array& y){
        ContiguousNumpyDoubleView x_view(x, false, "SpMV input");
        ContiguousNumpyDoubleView y_view(y, true, "SpMV output");
        rA.SpMV(x_view, y_view);
    })
    .def("__matmul__", [](const CsrMatrixType& rA, const SystemVectorType& x){
        auto py_out = std::make_shared<SystemVectorType>(rA.size1());
        py_out->SetValue(0.0);
        rA.SpMV(x,*py_out);
        return py_out;
    }, py::is_operator())
    .def("__matmul__", [](const CsrMatrixType& rA, const Vector& x){
        auto py_out = std::make_shared<SystemVectorType>(rA.size1());
        py_out->SetValue(0.0);
        rA.SpMV(x,*py_out);
        return py_out;
    }, py::is_operator())
    .def("TransposeSpMV", [](CsrMatrixType& rA, SystemVectorType& x, SystemVectorType& y){
        rA.TransposeSpMV(x,y);
    })
    .def("SpMM", [](CsrMatrixType& rA, CsrMatrixType& rB){
        return AmgclCSRSpMMUtilities::SparseMultiply(rA,rB);
    })
    .def("__matmul__", [](CsrMatrixType& rA, CsrMatrixType& rB){
        return AmgclCSRSpMMUtilities::SparseMultiply(rA,rB);
    }, py::is_operator())
    .def("GetEquationIdCsrIndices", [](const CsrMatrixType& rA, const py::array_t<int>& rConnectivities) {
        return SparseAssemblyPythonUtils::GetEquationIdCsrIndices<int>(rA, rConnectivities);
    }, py::return_value_policy::move)
    .def("GetEquationIdCsrIndices", [](const CsrMatrixType& rA, const py::array_t<int64_t>& rConnectivities) {
        return SparseAssemblyPythonUtils::GetEquationIdCsrIndices<int64_t>(rA, rConnectivities);
    }, py::return_value_policy::move)
    .def("GetEquationIdCsrIndices", [](const CsrMatrixType& rA, const ElementsContainerType& rElements, const ProcessInfo& rProcessInfo) {
        return SparseAssemblyPythonUtils::GetEquationIdCsrIndices<int, CsrMatrixType, ElementsContainerType>(rA, rElements, rProcessInfo);
    }, py::return_value_policy::move)
    .def("GetEquationIdCsrIndices", [](const CsrMatrixType& rA, const ConditionsContainerType& rConditions, const ProcessInfo& rProcessInfo) {
        return SparseAssemblyPythonUtils::GetEquationIdCsrIndices<int, CsrMatrixType, ConditionsContainerType>(rA, rConditions, rProcessInfo);
    }, py::return_value_policy::move)
    .def("Transpose", [](CsrMatrixType& rA){
        return AmgclCSRConversionUtilities::Transpose<double,IndexType>(rA);
    })
    .def("BeginAssemble", &CsrMatrixType::BeginAssemble)
    .def("FinalizeAssemble", &CsrMatrixType::FinalizeAssemble)
    .def("Assemble", [](CsrMatrixType& rA,
                        Matrix& values,
                        std::vector<IndexType>& indices){
       rA.Assemble(values,indices);
    })
    .def("Assemble", [](CsrMatrixType& rA,
                        Matrix& values,
                        std::vector<IndexType>& row_indices,
                        std::vector<IndexType>& col_indices){
       rA.Assemble(values,row_indices, col_indices);
    })
    .def("AssembleEntry", [](CsrMatrixType& rA, double value, IndexType I, IndexType J){
        rA.AssembleEntry(value,I,J);
    })
    .def("AssembleWithCsrIndices", [](CsrMatrixType& rA, const py::array_t<double>& rLeftHandSideContributions, const py::array_t<int>& rEqIdsCsrIndices) {
        SparseAssemblyPythonUtils::AssembleWithCsrIndicesTemplated<int>(rLeftHandSideContributions, rEqIdsCsrIndices, rA);
    })
    .def("AssembleWithCsrIndices", [](CsrMatrixType& rA, const py::array_t<double>& rLeftHandSideContributions, const py::array_t<int64_t>& rEqIdsCsrIndices) {
        SparseAssemblyPythonUtils::AssembleWithCsrIndicesTemplated<int64_t>(rLeftHandSideContributions, rEqIdsCsrIndices, rA);
    })
    .def("AssembleWithEquationIds", [](CsrMatrixType& rA, const py::array_t<double>& rLeftHandSideContributions, const py::array_t<int>& rEqIds) {
        SparseAssemblyPythonUtils::AssembleWithEquationIdsTemplated<int>(rLeftHandSideContributions, rEqIds, rA);
    })
    .def("AssembleWithEquationIds", [](CsrMatrixType& rA, const py::array_t<double>& rLeftHandSideContributions, const py::array_t<int64_t>& rEqIds) {
        SparseAssemblyPythonUtils::AssembleWithEquationIdsTemplated<int64_t>(rLeftHandSideContributions, rEqIds, rA);
    })
    .def("ApplyHomogeneousDirichlet", &CsrMatrixType::ApplyHomogeneousDirichlet<Vector>)
    .def("ApplyHomogeneousDirichlet", &CsrMatrixType::ApplyHomogeneousDirichlet<SystemVectorType>)
    .def("__str__", PrintObject<CsrMatrixType>);



    //************************************************************************************************************
    //************************************************************************************************************
    py::class_<SystemVectorType, SystemVectorType::Pointer >(m, "SystemVector", py::buffer_protocol())
    .def(py::init<IndexType>())
    .def(py::init<IndexType, DataCommunicator&>())
    .def(py::init<SparseGraph<IndexType>&>())
    .def(py::init<SparseContiguousRowGraph<IndexType>&>())
    .def(py::init<Vector&>())
    .def("copy", [](const SystemVectorType& self){
        return Kratos::make_shared<SystemVectorType>(self);
    })
    .def("GetComm", &SystemVectorType::GetComm, py::return_value_policy::reference_internal)
    .def("Size", &SystemVectorType::size)
    .def("size", &SystemVectorType::size)
    .def("Clear", &SystemVectorType::Clear)
    .def("SetValue", &SystemVectorType::SetValue)
    .def("__setitem__", [](SystemVectorType& self, const IndexType i, const double value){self[i] = value;} )
    .def("__getitem__", [](const SystemVectorType& self, const IndexType i){return self[i];} )
    .def("Add", &SystemVectorType::Add)
    .def("BeginAssemble", &SystemVectorType::BeginAssemble)
    .def("FinalizeAssemble", &SystemVectorType::FinalizeAssemble)
    .def("Data", [](SystemVectorType& self) -> DenseVector<double>&{
       return self.data();
    }, py::return_value_policy::reference_internal)
    .def("value_data", [](SystemVectorType& self){
        double* ptr = (self.size() > 0) ? &(self.data())[0] : nullptr;
        return py::array_t<double>(
            self.size(),
            ptr,
            py::cast(self)
        );
    }, py::return_value_policy::reference_internal)
    .def("SetData", [](SystemVectorType& self, const DenseVector<double>& other_data) { noalias(self.data()) = other_data; })
    .def("Assign", [](SystemVectorType& self, const SystemVectorType& other_vec){self = other_vec; } )
    .def_buffer([](SystemVectorType& self) -> py::buffer_info {
        return py::buffer_info(
            (self.size() > 0) ? &(self.data())[0] : nullptr, /* Pointer to buffer */
            sizeof(double),                          /* Size of one scalar */
            py::format_descriptor<double>::format(), /* Python struct-style format descriptor */
            1,                                       /* Number of dimensions */
            { self.size() },                         /* Buffer dimensions */
            { sizeof(double) }                       /* Strides (in bytes) for each index */
        );
    })
    .def("Assemble", [](SystemVectorType& self,
                        Vector& values,
                        std::vector<IndexType>& indices){
       self.Assemble(values,indices);
    })
    .def("GetEquationIdVectorIndices", [](SystemVectorType& rV, const py::array_t<int>& rConnectivities) {
        return SparseAssemblyPythonUtils::GetEquationIdVectorIndices<int>(rV, rConnectivities);
    }, py::return_value_policy::move)
    .def("GetEquationIdVectorIndices", [](SystemVectorType& rV, const py::array_t<int64_t>& rConnectivities) {
        return SparseAssemblyPythonUtils::GetEquationIdVectorIndices<int64_t>(rV, rConnectivities);
    }, py::return_value_policy::move)
    .def("GetEquationIdVectorIndices", [](SystemVectorType& rV, const ElementsContainerType& rElements, const ProcessInfo& rProcessInfo) {
        return SparseAssemblyPythonUtils::GetEquationIdVectorIndices<int, SystemVectorType, ElementsContainerType>(rV, rElements, rProcessInfo);
    }, py::return_value_policy::move)
    .def("GetEquationIdVectorIndices", [](SystemVectorType& rV, const ConditionsContainerType& rConditions, const ProcessInfo& rProcessInfo) {
        return SparseAssemblyPythonUtils::GetEquationIdVectorIndices<int, SystemVectorType, ConditionsContainerType>(rV, rConditions, rProcessInfo);
    }, py::return_value_policy::move)
    .def("AssembleWithVectorIndices", [](SystemVectorType& rV, const py::array_t<double>& rRightHandSideContributions, const py::array_t<int>& rEqIdsVecIndices) {
        SparseAssemblyPythonUtils::AssembleVectorWithIndicesTemplated<int>(rRightHandSideContributions, rEqIdsVecIndices, rV);
    })
    .def("AssembleWithVectorIndices", [](SystemVectorType& rV, const py::array_t<double>& rRightHandSideContributions, const py::array_t<int64_t>& rEqIdsVecIndices) {
        SparseAssemblyPythonUtils::AssembleVectorWithIndicesTemplated<int64_t>(rRightHandSideContributions, rEqIdsVecIndices, rV);
    })
    .def("AssembleWithEquationIds", [](SystemVectorType& rV, const py::array_t<double>& rRightHandSideContributions, const py::array_t<int>& rEqIds) {
        SparseAssemblyPythonUtils::AssembleVectorWithEquationIdsTemplated<int>(rRightHandSideContributions, rEqIds, rV);
    })
    .def("AssembleWithEquationIds", [](SystemVectorType& rV, const py::array_t<double>& rRightHandSideContributions, const py::array_t<int64_t>& rEqIds) {
        SparseAssemblyPythonUtils::AssembleVectorWithEquationIdsTemplated<int64_t>(rRightHandSideContributions, rEqIds, rV);
    })
    //inplace
    .def("__mul__", [](const SystemVectorType& self, const double factor)
        {auto paux = std::make_shared<SystemVectorType>(self);
         (*paux) *= factor;
         return paux;}, py::is_operator())
    .def("__rmul__", [](const SystemVectorType& self, const double factor)
        {auto paux = std::make_shared<SystemVectorType>(self);
         (*paux) *= factor;
         return paux;}, py::is_operator())
    .def("__iadd__", [](SystemVectorType& self, const SystemVectorType& other_vec) -> SystemVectorType& {self += other_vec; return self;}, py::is_operator())
    .def("__isub__", [](SystemVectorType& self, const SystemVectorType& other_vec) -> SystemVectorType& {self -= other_vec;  return self;}, py::is_operator())
    .def("__imul__", [](SystemVectorType& self, const double& value) -> SystemVectorType& { self*=value; return self;}, py::is_operator())
    .def("__itruediv__", [](SystemVectorType& self, const double& value) -> SystemVectorType& { self/=value; return self;}, py::is_operator())
    //out of place
    .def("__add__", [](const SystemVectorType& vec1, const SystemVectorType& vec2){ //implies an internal copy
            auto paux = std::make_shared<SystemVectorType>(vec1);
            *paux += vec2;
            return paux;}
            , py::is_operator())
    .def("__sub__", [](const SystemVectorType& vec1, const SystemVectorType& vec2){ //implies an internal copy
            auto paux = std::make_shared<SystemVectorType>(vec1);
            *paux -= vec2;
            return paux;}
            , py::is_operator())
    //access operators
    .def("__setitem__", [](SystemVectorType& self, const unsigned int i, const double value){self[i] = value;} )
    .def("__getitem__", [](const SystemVectorType& self, const unsigned int i){return self[i];} )
    .def("__str__", PrintObject<SystemVectorType>)
    ;
}

} // namespace Kratos::Python.
