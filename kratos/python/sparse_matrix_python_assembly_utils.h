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
//                   Riccardo Rossi
//

#pragma once

// System includes
#include <vector>
#include <limits>
#include <cstdint>

// External includes
#include <pybind11/numpy.h>

// Project includes
#include "includes/define_python.h"
#include "includes/process_info.h"
#include "python/numpy_utils.h"
#include "containers/csr_matrix.h"
#include "containers/system_vector.h"
#include "containers/distributed_csr_matrix.h"
#include "containers/distributed_system_vector.h"
#include "utilities/parallel_utilities.h"
#include "utilities/atomic_utilities.h"

namespace Kratos::Python::SparseAssemblyPythonUtils
{

using EquationIdVectorType = std::vector<std::size_t>;

/**
 * @brief Traits adapter unifying contiguous buffer & index lookup across serial SystemVector and MPI DistributedSystemVector.
 */
template<class TVectorType>
struct VectorAssemblyTraits;

template<class TDataType, class TIndexType>
struct VectorAssemblyTraits<SystemVector<TDataType, TIndexType>>
{
    using IndexType = TIndexType;
    using DataType = TDataType;

    static void PrepareStructure(SystemVector<TDataType, TIndexType>&) {}

    static inline TIndexType FindIndex(const SystemVector<TDataType, TIndexType>& rVec, const TIndexType GlobalI)
    {
        return (GlobalI < rVec.size()) ? GlobalI : std::numeric_limits<TIndexType>::max();
    }

    static inline TDataType* DataPtr(SystemVector<TDataType, TIndexType>& rVec)
    {
        return (rVec.size() > 0) ? &(rVec.data())[0] : nullptr;
    }

    static inline TIndexType BufferSize(const SystemVector<TDataType, TIndexType>& rVec)
    {
        return rVec.size();
    }

    static inline void AssembleEntry(SystemVector<TDataType, TIndexType>& rVec, const TDataType Value, const TIndexType GlobalI)
    {
        KRATOS_DEBUG_ERROR_IF(GlobalI >= rVec.size())
            << "Equation ID " << GlobalI << " exceeds SystemVector size " << rVec.size() << std::endl;
        AtomicAdd(rVec[GlobalI], Value);
    }
};

template<class TDataType, class TIndexType>
struct VectorAssemblyTraits<DistributedSystemVector<TDataType, TIndexType>>
{
    using IndexType = TIndexType;
    using DataType = TDataType;

    static void PrepareStructure(DistributedSystemVector<TDataType, TIndexType>& rVec)
    {
        if (!rVec.IsStructureFinalized()) {
            rVec.FinalizeNonLocalStructure();
        }
    }

    static inline TIndexType FindIndex(const DistributedSystemVector<TDataType, TIndexType>& rVec, const TIndexType GlobalI)
    {
        return rVec.FindValueIndex(GlobalI);
    }

    static inline TDataType* DataPtr(DistributedSystemVector<TDataType, TIndexType>& rVec)
    {
        return rVec.value_data().data();
    }

    static inline TIndexType BufferSize(const DistributedSystemVector<TDataType, TIndexType>& rVec)
    {
        return rVec.value_data().size();
    }

    static inline void AssembleEntry(DistributedSystemVector<TDataType, TIndexType>& rVec, const TDataType Value, const TIndexType GlobalI)
    {
        rVec.AssembleEntry(Value, GlobalI);
    }
};

// ============================================================================
// Matrix Bulk Index Lookup & Assembly (works for CsrMatrix and DistributedCsrMatrix)
// ============================================================================

template<class TIndexType, class TMatrixType>
pybind11::array_t<TIndexType> GetEquationIdCsrIndices(
    const TMatrixType& rMatrix,
    const pybind11::array_t<TIndexType>& rConnectivities)
{
    KRATOS_ERROR_IF(rConnectivities.ndim() != 2)
        << "Input connectivities must have shape (n_entities, local_size)" << std::endl;
    const std::size_t n_entities = rConnectivities.shape(0);
    const std::size_t local_size = rConnectivities.shape(1);

    auto eq_ids_data = AllocateNumpyArray<TIndexType>(n_entities, {local_size, local_size});
    if (n_entities == 0 || local_size == 0) {
        return eq_ids_data;
    }

    using MatrixIndexType = typename TMatrixType::IndexType;
    auto eq_ids_data_proxy = eq_ids_data.template mutable_unchecked<3>();
    auto connectivities_proxy = rConnectivities.template unchecked<2>();

    IndexPartition<std::size_t>(n_entities).for_each([&](std::size_t i) {
        for (std::size_t i_local = 0; i_local < local_size; ++i_local) {
            const MatrixIndexType i_global = static_cast<MatrixIndexType>(connectivities_proxy(i, i_local));
            for (std::size_t j_local = 0; j_local < local_size; ++j_local) {
                const MatrixIndexType j_global = static_cast<MatrixIndexType>(connectivities_proxy(i, j_local));
                const MatrixIndexType csr_index = rMatrix.FindValueIndex(i_global, j_global);
                KRATOS_DEBUG_ERROR_IF(csr_index == std::numeric_limits<MatrixIndexType>::max())
                    << "Entry (" << i_global << ", " << j_global << ") not found in matrix sparsity pattern." << std::endl;
                eq_ids_data_proxy(i, i_local, j_local) = static_cast<TIndexType>(csr_index);
            }
        }
    });

    return eq_ids_data;
}

template<class TIndexType, class TMatrixType, class TContainerType>
pybind11::array_t<TIndexType> GetEquationIdCsrIndices(
    const TMatrixType& rMatrix,
    const TContainerType& rContainer,
    const ProcessInfo& rProcessInfo)
{
    const std::size_t n_entities = std::distance(rContainer.begin(), rContainer.end());
    if (n_entities == 0) {
        return AllocateNumpyArray<TIndexType>(0, {0, 0});
    }

    EquationIdVectorType equation_ids;
    rContainer.begin()->EquationIdVector(equation_ids, rProcessInfo);
    const std::size_t local_size = equation_ids.size();

    auto eq_ids_data = AllocateNumpyArray<TIndexType>(n_entities, {local_size, local_size});
    if (local_size == 0) {
        return eq_ids_data;
    }

    using MatrixIndexType = typename TMatrixType::IndexType;
    EquationIdVectorType aux_tls;
    auto eq_ids_data_proxy = eq_ids_data.template mutable_unchecked<3>();
    IndexPartition<std::size_t>(n_entities).for_each(aux_tls, [&](std::size_t i, EquationIdVectorType& rTLS) {
        auto it = rContainer.begin() + i;
        it->EquationIdVector(rTLS, rProcessInfo);

        for (std::size_t i_local = 0; i_local < local_size; ++i_local) {
            const MatrixIndexType i_global = static_cast<MatrixIndexType>(rTLS[i_local]);
            for (std::size_t j_local = 0; j_local < local_size; ++j_local) {
                const MatrixIndexType j_global = static_cast<MatrixIndexType>(rTLS[j_local]);
                const MatrixIndexType csr_index = rMatrix.FindValueIndex(i_global, j_global);
                KRATOS_DEBUG_ERROR_IF(csr_index == std::numeric_limits<MatrixIndexType>::max())
                    << "Entry (" << i_global << ", " << j_global << ") not found in matrix sparsity pattern." << std::endl;
                eq_ids_data_proxy(i, i_local, j_local) = static_cast<TIndexType>(csr_index);
            }
        }
    });

    return eq_ids_data;
}

template<class TIndexType, class TMatrixType>
void AssembleWithCsrIndicesTemplated(
    const pybind11::array_t<double>& rLeftHandSideElementContributions,
    const pybind11::array_t<TIndexType>& rElementEqIdsCsrIndices,
    TMatrixType& rLeftHandSide)
{
    KRATOS_ERROR_IF(rElementEqIdsCsrIndices.ndim() != 3)
        << "Input element equation IDs CSR indices must have shape (n_entities, local_size, local_size)" << std::endl;
    const std::size_t n_entities = rElementEqIdsCsrIndices.shape(0);
    const std::size_t local_size_1 = rElementEqIdsCsrIndices.shape(1);
    const std::size_t local_size_2 = rElementEqIdsCsrIndices.shape(2);

    KRATOS_ERROR_IF(rLeftHandSideElementContributions.ndim() != 3)
        << "Input left hand side contributions must have shape (n_entities, local_size, local_size)" << std::endl;
    KRATOS_ERROR_IF(static_cast<std::size_t>(rLeftHandSideElementContributions.shape(0)) != n_entities)
        << "Number of entities do not match." << std::endl;
    KRATOS_ERROR_IF(static_cast<std::size_t>(rLeftHandSideElementContributions.shape(1)) != local_size_1)
        << "Local size 1 do not match." << std::endl;
    KRATOS_ERROR_IF(static_cast<std::size_t>(rLeftHandSideElementContributions.shape(2)) != local_size_2)
        << "Local size 2 do not match." << std::endl;

    if (n_entities == 0 || local_size_1 == 0 || local_size_2 == 0) {
        return;
    }

    auto& r_lhs_data = rLeftHandSide.value_data();
    auto r_idx_proxy = rElementEqIdsCsrIndices.template unchecked<3>();
    auto r_lhs_contribution_proxy = rLeftHandSideElementContributions.template unchecked<3>();

    IndexPartition<std::size_t>(n_entities).for_each([&](std::size_t i) {
        for (std::size_t i_local = 0; i_local < local_size_1; ++i_local) {
            for (std::size_t j_local = 0; j_local < local_size_2; ++j_local) {
                const std::size_t csr_index = static_cast<std::size_t>(r_idx_proxy(i, i_local, j_local));
                KRATOS_DEBUG_ERROR_IF(csr_index >= r_lhs_data.size())
                    << "CSR value index " << csr_index << " out of bounds (" << r_lhs_data.size() << ")" << std::endl;
                const double lhs_contribution = r_lhs_contribution_proxy(i, i_local, j_local);
                AtomicAdd(r_lhs_data[csr_index], lhs_contribution);
            }
        }
    });
}

template<class TIndexType, class TMatrixType>
void AssembleWithEquationIdsTemplated(
    const pybind11::array_t<double>& rLeftHandSideElementContributions,
    const pybind11::array_t<TIndexType>& rElementEqIds,
    TMatrixType& rLeftHandSide)
{
    KRATOS_ERROR_IF(rElementEqIds.ndim() != 2)
        << "Input element equation IDs must have shape (n_entities, local_size)" << std::endl;
    const std::size_t n_entities = rElementEqIds.shape(0);
    const std::size_t local_size = rElementEqIds.shape(1);

    KRATOS_ERROR_IF(rLeftHandSideElementContributions.ndim() != 3)
        << "Input left hand side contributions must have shape (n_entities, local_size, local_size)" << std::endl;
    KRATOS_ERROR_IF(static_cast<std::size_t>(rLeftHandSideElementContributions.shape(0)) != n_entities)
        << "Number of entities do not match." << std::endl;
    KRATOS_ERROR_IF(static_cast<std::size_t>(rLeftHandSideElementContributions.shape(1)) != local_size)
        << "Local size 1 do not match." << std::endl;
    KRATOS_ERROR_IF(static_cast<std::size_t>(rLeftHandSideElementContributions.shape(2)) != local_size)
        << "Local size 2 do not match." << std::endl;

    if (n_entities == 0 || local_size == 0) {
        return;
    }

    using MatrixIndexType = typename TMatrixType::IndexType;
    auto r_eq_ids_proxy = rElementEqIds.template unchecked<2>();
    auto r_lhs_contribution_proxy = rLeftHandSideElementContributions.template unchecked<3>();

    IndexPartition<std::size_t>(n_entities).for_each([&](std::size_t i) {
        for (std::size_t i_local = 0; i_local < local_size; ++i_local) {
            const MatrixIndexType row_eq = static_cast<MatrixIndexType>(r_eq_ids_proxy(i, i_local));
            for (std::size_t j_local = 0; j_local < local_size; ++j_local) {
                const MatrixIndexType col_eq = static_cast<MatrixIndexType>(r_eq_ids_proxy(i, j_local));
                const double lhs_contribution = r_lhs_contribution_proxy(i, i_local, j_local);
                rLeftHandSide.AssembleEntry(lhs_contribution, row_eq, col_eq);
            }
        }
    });
}

// ============================================================================
// Vector Bulk Index Lookup & Assembly (works for SystemVector and DistributedSystemVector)
// ============================================================================

template<class TIndexType, class TVectorType>
pybind11::array_t<TIndexType> GetEquationIdVectorIndices(
    TVectorType& rVector,
    const pybind11::array_t<TIndexType>& rConnectivities)
{
    KRATOS_ERROR_IF(rConnectivities.ndim() != 2)
        << "Input connectivities must have shape (n_entities, local_size)" << std::endl;
    const std::size_t n_entities = rConnectivities.shape(0);
    const std::size_t local_size = rConnectivities.shape(1);

    using Traits = VectorAssemblyTraits<TVectorType>;
    using VecIndexType = typename Traits::IndexType;
    Traits::PrepareStructure(rVector);

    auto eq_ids_data = AllocateNumpyArray<TIndexType>(n_entities, {local_size});
    if (n_entities == 0 || local_size == 0) {
        return eq_ids_data;
    }

    auto eq_ids_data_proxy = eq_ids_data.template mutable_unchecked<2>();
    auto connectivities_proxy = rConnectivities.template unchecked<2>();

    IndexPartition<std::size_t>(n_entities).for_each([&](std::size_t i) {
        for (std::size_t i_local = 0; i_local < local_size; ++i_local) {
            const VecIndexType i_global = static_cast<VecIndexType>(connectivities_proxy(i, i_local));
            const VecIndexType vec_index = Traits::FindIndex(rVector, i_global);
            KRATOS_DEBUG_ERROR_IF(vec_index == std::numeric_limits<VecIndexType>::max())
                << "Equation ID " << i_global << " not registered in vector." << std::endl;
            eq_ids_data_proxy(i, i_local) = static_cast<TIndexType>(vec_index);
        }
    });

    return eq_ids_data;
}

template<class TIndexType, class TVectorType, class TContainerType>
pybind11::array_t<TIndexType> GetEquationIdVectorIndices(
    TVectorType& rVector,
    const TContainerType& rContainer,
    const ProcessInfo& rProcessInfo)
{
    using Traits = VectorAssemblyTraits<TVectorType>;
    using VecIndexType = typename Traits::IndexType;
    Traits::PrepareStructure(rVector);

    const std::size_t n_entities = std::distance(rContainer.begin(), rContainer.end());
    if (n_entities == 0) {
        return AllocateNumpyArray<TIndexType>(0, {0});
    }

    EquationIdVectorType equation_ids;
    rContainer.begin()->EquationIdVector(equation_ids, rProcessInfo);
    const std::size_t local_size = equation_ids.size();

    auto eq_ids_data = AllocateNumpyArray<TIndexType>(n_entities, {local_size});
    if (local_size == 0) {
        return eq_ids_data;
    }

    EquationIdVectorType aux_tls;
    auto eq_ids_data_proxy = eq_ids_data.template mutable_unchecked<2>();
    IndexPartition<std::size_t>(n_entities).for_each(aux_tls, [&](std::size_t i, EquationIdVectorType& rTLS) {
        auto it = rContainer.begin() + i;
        it->EquationIdVector(rTLS, rProcessInfo);

        for (std::size_t i_local = 0; i_local < local_size; ++i_local) {
            const VecIndexType i_global = static_cast<VecIndexType>(rTLS[i_local]);
            const VecIndexType vec_index = Traits::FindIndex(rVector, i_global);
            KRATOS_DEBUG_ERROR_IF(vec_index == std::numeric_limits<VecIndexType>::max())
                << "Equation ID " << i_global << " not registered in vector." << std::endl;
            eq_ids_data_proxy(i, i_local) = static_cast<TIndexType>(vec_index);
        }
    });

    return eq_ids_data;
}

template<class TIndexType, class TVectorType>
void AssembleVectorWithIndicesTemplated(
    const pybind11::array_t<double>& rRightHandSideElementContributions,
    const pybind11::array_t<TIndexType>& rElementEqIdsVectorIndices,
    TVectorType& rRightHandSide)
{
    KRATOS_ERROR_IF(rElementEqIdsVectorIndices.ndim() != 2)
        << "Input element equation IDs vector indices must have shape (n_entities, local_size)" << std::endl;
    const std::size_t n_entities = rElementEqIdsVectorIndices.shape(0);
    const std::size_t local_size = rElementEqIdsVectorIndices.shape(1);

    KRATOS_ERROR_IF(rRightHandSideElementContributions.ndim() != 2)
        << "Input right hand side contributions must have shape (n_entities, local_size)" << std::endl;
    KRATOS_ERROR_IF(static_cast<std::size_t>(rRightHandSideElementContributions.shape(0)) != n_entities)
        << "Number of entities do not match." << std::endl;
    KRATOS_ERROR_IF(static_cast<std::size_t>(rRightHandSideElementContributions.shape(1)) != local_size)
        << "Local size do not match." << std::endl;

    if (n_entities == 0 || local_size == 0) {
        return;
    }

    using Traits = VectorAssemblyTraits<TVectorType>;
    double* p_rhs_data = Traits::DataPtr(rRightHandSide);
    [[maybe_unused]] const std::size_t buf_size = Traits::BufferSize(rRightHandSide);
    auto r_idx_proxy = rElementEqIdsVectorIndices.template unchecked<2>();
    auto r_rhs_contribution_proxy = rRightHandSideElementContributions.template unchecked<2>();

    IndexPartition<std::size_t>(n_entities).for_each([&](std::size_t i) {
        for (std::size_t i_local = 0; i_local < local_size; ++i_local) {
            const std::size_t vec_index = static_cast<std::size_t>(r_idx_proxy(i, i_local));
            KRATOS_DEBUG_ERROR_IF(vec_index >= buf_size)
                << "Vector value index " << vec_index << " out of bounds (" << buf_size << ")" << std::endl;
            const double rhs_contribution = r_rhs_contribution_proxy(i, i_local);
            AtomicAdd(p_rhs_data[vec_index], rhs_contribution);
        }
    });
}

template<class TIndexType, class TVectorType>
void AssembleVectorWithEquationIdsTemplated(
    const pybind11::array_t<double>& rRightHandSideElementContributions,
    const pybind11::array_t<TIndexType>& rElementEqIds,
    TVectorType& rRightHandSide)
{
    KRATOS_ERROR_IF(rElementEqIds.ndim() != 2)
        << "Input element equation IDs must have shape (n_entities, local_size)" << std::endl;
    const std::size_t n_entities = rElementEqIds.shape(0);
    const std::size_t local_size = rElementEqIds.shape(1);

    KRATOS_ERROR_IF(rRightHandSideElementContributions.ndim() != 2)
        << "Input right hand side contributions must have shape (n_entities, local_size)" << std::endl;
    KRATOS_ERROR_IF(static_cast<std::size_t>(rRightHandSideElementContributions.shape(0)) != n_entities)
        << "Number of entities do not match." << std::endl;
    KRATOS_ERROR_IF(static_cast<std::size_t>(rRightHandSideElementContributions.shape(1)) != local_size)
        << "Local size do not match." << std::endl;

    if (n_entities == 0 || local_size == 0) {
        return;
    }

    using Traits = VectorAssemblyTraits<TVectorType>;
    using VecIndexType = typename Traits::IndexType;
    Traits::PrepareStructure(rRightHandSide);

    auto r_eq_ids_proxy = rElementEqIds.template unchecked<2>();
    auto r_rhs_contribution_proxy = rRightHandSideElementContributions.template unchecked<2>();

    IndexPartition<std::size_t>(n_entities).for_each([&](std::size_t i) {
        for (std::size_t i_local = 0; i_local < local_size; ++i_local) {
            const VecIndexType eq_id = static_cast<VecIndexType>(r_eq_ids_proxy(i, i_local));
            const double rhs_contribution = r_rhs_contribution_proxy(i, i_local);
            Traits::AssembleEntry(rRightHandSide, rhs_contribution, eq_id);
        }
    });
}

} // namespace Kratos::Python::SparseAssemblyPythonUtils
