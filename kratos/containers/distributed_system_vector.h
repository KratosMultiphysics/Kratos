//    |  /           |
//    ' /   __| _` | __|  _ \   __|
//    . \  |   (   | |   (   |\__ `
//   _|\_\_|  \__,_|\__|\___/ ____/
//                   Multi-Physics
//
//  License:		 BSD License
//					 Kratos default license: kratos/license.txt
//
//  Main authors:    Riccardo Rossi
//

#pragma once

// System includes
#include <string>
#include <iostream>
#include <functional>
#include <vector>
#include <unordered_set>
#include <algorithm>
#include <limits>
#include <cmath>

// External includes
#include <span/span.hpp>

// Project includes
#include "includes/define.h"
#include "containers/distributed_sparse_graph.h"
#include "containers/distributed_numbering.h"
#include "containers/distributed_vector_exporter.h"
#include "utilities/parallel_utilities.h"
#include "utilities/atomic_utilities.h"
#include "utilities/reduction_utilities.h"
#include "utilities/sorted_range_utilities.h"

namespace Kratos
{
///@addtogroup KratosCore
///@{

///@name Kratos Classes
///@{

/**
 * @class DistributedSystemVector
 * @ingroup KratosCore
 * @brief Provides a DistributedSystemVector which implements FEM assemble capabilities
 * @details Stores local entries [0, LocalSize()) and cached non-local assembly entries
 *          [LocalSize(), LocalSize() + NonLocalSize()) in a single contiguous memory buffer
 *          so that bulk index-based assembly (GetEquationIdVectorIndices / AssembleWithVectorIndices)
 *          can write to both local and non-local DOFs via flat array offsets without branching.
 *          Because the non-local global IDs are kept sorted and the DistributedNumbering partition
 *          is contiguous per rank, the values to be sent are stored at the end of the buffer as one
 *          contiguous block per owner rank, allowing zero-copy sends during FinalizeAssemble().
 */
template<class TDataType=double, class TIndexType=std::size_t>
class DistributedSystemVector final
{
public:
    ///@name Type Definitions
    ///@{
    typedef TDataType value_type;
    typedef TIndexType IndexType;
    typedef int MpiIndexType;

    /**
     * @brief Lightweight non-owning view over the local portion [0, LocalSize()) of the contiguous buffer.
     * @details Compatible across both uBLAS and AMatrix backends, and satisfies all vector concepts required
     *          by CsrMatrix::SpMV, CsrMatrix::TransposeSpMV, CsrMatrix::ApplyHomogeneousDirichlet,
     *          Python buffer protocol, and implicit conversion to DenseVector<TDataType>.
     */
    class LocalVectorView
    {
    public:
        using value_type = TDataType;
        using size_type = IndexType;
        using iterator = TDataType*;
        using const_iterator = const TDataType*;

        LocalVectorView() = default;

        LocalVectorView(TDataType* pData, const IndexType Size)
            : mSpan(Size != 0 ? Kratos::span<TDataType>(pData, Size) : Kratos::span<TDataType>())
        {}

        LocalVectorView(const LocalVectorView&) = default;

        void Bind(TDataType* pData, const IndexType Size) noexcept
        {
            if (Size != 0 && pData != nullptr) {
                mSpan = Kratos::span<TDataType>(pData, Size);
            } else {
                mSpan = Kratos::span<TDataType>();
            }
        }

        inline IndexType size() const noexcept { return mSpan.size(); }
        inline bool empty() const noexcept { return mSpan.empty(); }

        inline TDataType* data() noexcept { return mSpan.data(); }
        inline const TDataType* data() const noexcept { return mSpan.data(); }

        inline iterator begin() noexcept { return mSpan.begin(); }
        inline iterator end() noexcept { return mSpan.end(); }
        inline const_iterator begin() const noexcept { return mSpan.begin(); }
        inline const_iterator end() const noexcept { return mSpan.end(); }
        inline const_iterator cbegin() const noexcept { return mSpan.begin(); }
        inline const_iterator cend() const noexcept { return mSpan.end(); }

        inline TDataType& operator[](const IndexType i) { return mSpan[i]; }
        inline const TDataType& operator[](const IndexType i) const { return mSpan[i]; }

        inline TDataType& operator()(const IndexType i) { return mSpan[i]; }
        inline const TDataType& operator()(const IndexType i) const { return mSpan[i]; }

        inline Kratos::span<TDataType>& as_span() noexcept { return mSpan; }
        inline const Kratos::span<TDataType>& as_span() const noexcept { return mSpan; }

        LocalVectorView& operator=(const LocalVectorView& rOther)
        {
            KRATOS_ERROR_IF(size() != rOther.size())
                << "Size mismatch in LocalVectorView assignment: " << size() << " vs " << rOther.size() << std::endl;
            if (this != &rOther) {
                IndexPartition<IndexType>(size()).for_each([&](IndexType i) {
                    mSpan[i] = rOther[i];
                });
            }
            return *this;
        }

        LocalVectorView& operator=(const DenseVector<TDataType>& rOther)
        {
            KRATOS_ERROR_IF(size() != rOther.size())
                << "Size mismatch in LocalVectorView assignment from DenseVector: " << size() << " vs " << rOther.size() << std::endl;
            IndexPartition<IndexType>(size()).for_each([&](IndexType i) {
                mSpan[i] = rOther[i];
            });
            return *this;
        }

        LocalVectorView& operator*=(const TDataType& rFactor)
        {
            IndexPartition<IndexType>(size()).for_each([&](IndexType i) {
                mSpan[i] *= rFactor;
            });
            return *this;
        }

        LocalVectorView& operator/=(const TDataType& rFactor)
        {
            IndexPartition<IndexType>(size()).for_each([&](IndexType i) {
                mSpan[i] /= rFactor;
            });
            return *this;
        }

        template<class TVectorType>
        LocalVectorView& operator+=(const TVectorType& rOther)
        {
            KRATOS_ERROR_IF(size() != rOther.size())
                << "Size mismatch in LocalVectorView += : " << size() << " vs " << rOther.size() << std::endl;
            IndexPartition<IndexType>(size()).for_each([&](IndexType i) {
                mSpan[i] += rOther[i];
            });
            return *this;
        }

        template<class TVectorType>
        LocalVectorView& operator-=(const TVectorType& rOther)
        {
            KRATOS_ERROR_IF(size() != rOther.size())
                << "Size mismatch in LocalVectorView -= : " << size() << " vs " << rOther.size() << std::endl;
            IndexPartition<IndexType>(size()).for_each([&](IndexType i) {
                mSpan[i] -= rOther[i];
            });
            return *this;
        }

        DenseVector<TDataType> ToDenseVector() const
        {
            DenseVector<TDataType> out(size(), false);
            IndexPartition<IndexType>(size()).for_each([&](IndexType i) {
                out[i] = mSpan[i];
            });
            return out;
        }

        operator DenseVector<TDataType>() const
        {
            return ToDenseVector();
        }

        friend std::ostream& operator<<(std::ostream& rOStream, const LocalVectorView& rView)
        {
            rOStream << "[" << rView.size() << "](";
            for (IndexType i = 0; i < rView.size(); ++i) {
                if (i > 0) rOStream << ",";
                rOStream << rView[i];
            }
            rOStream << ")";
            return rOStream;
        }

    private:
        Kratos::span<TDataType> mSpan;
    };

    /// Pointer definition of DistributedSystemVector
    KRATOS_CLASS_POINTER_DEFINITION(DistributedSystemVector);

    ///@}
    ///@name Life Cycle
    ///@{

    DistributedSystemVector(const DistributedSparseGraph<IndexType>& rGraph)
        : mpComm(&rGraph.GetComm())
    {
        mpNumbering = Kratos::make_unique<DistributedNumbering<IndexType>>(rGraph.GetRowNumbering());
        mLocalSize = rGraph.LocalSize();

        // Collect all unique non-local global row IDs from the non-local graphs.
        // Because cpu_id increases from 0..Size-1 and SparseGraph stores remote local rows in an ordered std::map,
        // RemoteGlobalId(row_idx, cpu_id) is produced in strictly ascending order without needing a hash map.
        const auto& r_non_local_graphs = rGraph.GetNonLocalGraphs();
        IndexType total_non_local = 0;
        for (IndexType cpu_id = 0; cpu_id < r_non_local_graphs.size(); ++cpu_id) {
            total_non_local += r_non_local_graphs[cpu_id].GetGraph().size();
        }

        mNonLocalGlobalIds.reserve(total_non_local);
        for (IndexType cpu_id = 0; cpu_id < r_non_local_graphs.size(); ++cpu_id) {
            const auto& r_graph = r_non_local_graphs[cpu_id];
            for (auto item = r_graph.begin(); item != r_graph.end(); ++item) {
                const IndexType global_id = GetNumbering().RemoteGlobalId(item.GetRowIndex(), cpu_id);
                mNonLocalGlobalIds.push_back(global_id);
            }
        }

        // Ensure sorted uniqueness defensively
        if (!std::is_sorted(mNonLocalGlobalIds.begin(), mNonLocalGlobalIds.end())) {
            std::sort(mNonLocalGlobalIds.begin(), mNonLocalGlobalIds.end());
            mNonLocalGlobalIds.erase(
                std::unique(mNonLocalGlobalIds.begin(), mNonLocalGlobalIds.end()),
                mNonLocalGlobalIds.end());
        }

        AllocateAndBindBuffers(mLocalSize + mNonLocalGlobalIds.size());
    }

    /// Copy constructor.
    explicit DistributedSystemVector(DistributedSystemVector const& rOther)
        : mpComm(&rOther.GetComm()),
          mIsOwnerOfData(true),
          mLocalSize(rOther.mLocalSize),
          mNonLocalGlobalIds(rOther.mNonLocalGlobalIds),
          mPendingNonLocalIds(rOther.mPendingNonLocalIds),
          mExporterNeedsRebuild(rOther.mExporterNeedsRebuild)
    {
        mpNumbering = Kratos::make_unique<DistributedNumbering<IndexType>>(rOther.GetNumbering());
        KRATOS_ERROR_IF(LocalSize() != rOther.LocalSize()) << "LocalSize mismatch in DistributedSystemVector copy constructor" << std::endl;
        KRATOS_ERROR_IF(Size() != rOther.Size()) << "Size mismatch in DistributedSystemVector copy constructor" << std::endl;

        AllocateAndBindBuffers(rOther.mValuesVector.size());
        IndexPartition<IndexType>(mValuesVector.size()).for_each([&](IndexType i) {
            mValuesVector[i] = rOther.mValuesVector[i];
        });

        if (rOther.mpexporter != nullptr) {
            mpexporter = Kratos::make_unique<DistributedVectorExporter<IndexType>>(rOther.GetExporter());
        }
    }

    /// Move constructor.
    DistributedSystemVector(DistributedSystemVector&& rOther) noexcept
        : mpComm(rOther.mpComm),
          mpNumbering(std::move(rOther.mpNumbering)),
          mIsOwnerOfData(rOther.mIsOwnerOfData),
          mLocalSize(rOther.mLocalSize),
          mpValuesData(rOther.mpValuesData),
          mNonLocalGlobalIds(std::move(rOther.mNonLocalGlobalIds)),
          mPendingNonLocalIds(std::move(rOther.mPendingNonLocalIds)),
          mExporterNeedsRebuild(rOther.mExporterNeedsRebuild),
          mpexporter(std::move(rOther.mpexporter))
    {
        BindViews(mLocalSize + mNonLocalGlobalIds.size());

        rOther.mIsOwnerOfData = false;
        rOther.mLocalSize = 0;
        rOther.mpValuesData = nullptr;
        rOther.BindViews(0);
    }

    /// Move assignment operator.
    DistributedSystemVector& operator=(DistributedSystemVector&& rOther) noexcept
    {
        if (this != &rOther) {
            ReleaseBuffers();

            mpComm = rOther.mpComm;
            mpNumbering = std::move(rOther.mpNumbering);
            mIsOwnerOfData = rOther.mIsOwnerOfData;
            mLocalSize = rOther.mLocalSize;
            mpValuesData = rOther.mpValuesData;
            mNonLocalGlobalIds = std::move(rOther.mNonLocalGlobalIds);
            mPendingNonLocalIds = std::move(rOther.mPendingNonLocalIds);
            mExporterNeedsRebuild = rOther.mExporterNeedsRebuild;
            mpexporter = std::move(rOther.mpexporter);

            BindViews(mLocalSize + mNonLocalGlobalIds.size());

            rOther.mIsOwnerOfData = false;
            rOther.mLocalSize = 0;
            rOther.mpValuesData = nullptr;
            rOther.BindViews(0);
        }
        return *this;
    }

    // WARNING: if a DistributedSystemVector is constructed using this constructor, non-local entries
    // are initially empty unless registered via AddEntry/AddEntries prior to FinalizeNonLocalStructure/BeginAssemble.
    DistributedSystemVector(const DistributedNumbering<IndexType>& rNumbering)
        : mpComm(&rNumbering.GetComm())
    {
        mpNumbering = Kratos::make_unique<DistributedNumbering<IndexType>>(rNumbering);
        mLocalSize = rNumbering.LocalSize();
        AllocateAndBindBuffers(mLocalSize);
    }

    /// Destructor.
    ~DistributedSystemVector()
    {
        ReleaseBuffers();
    }

    ///@}
    ///@name Operators
    ///@{
    const DataCommunicator& GetComm() const
    {
        return *mpComm;
    }

    const DataCommunicator* pGetComm() const
    {
        return mpComm;
    }

    const DistributedNumbering<IndexType>& GetNumbering() const
    {
        return *mpNumbering;
    }

    void Clear()
    {
        ReleaseBuffers();
        mLocalSize = 0;
        mNonLocalGlobalIds.clear();
        mPendingNonLocalIds.clear();
        mpexporter = nullptr;
        mExporterNeedsRebuild = true;

        // Reset the numbering so that Size()/LocalSize() report zero, consistently with the empty data
        mpNumbering = Kratos::make_unique<DistributedNumbering<IndexType>>(*mpComm, static_cast<IndexType>(0), mpComm->Size());
    }

    void SetValue(const TDataType value)
    {
        IndexPartition<IndexType>(mLocalSize).for_each([&](IndexType i) {
            mValuesVector[i] = value;
        });
        // Non-local staging values are always zeroed so stale cached contributions never leak into FinalizeAssemble
        IndexPartition<IndexType>(mNonLocalValues.size()).for_each([&](IndexType i) {
            mNonLocalValues[i] = TDataType();
        });
    }

    TDataType& operator()(IndexType I)
    {
        return mLocalDataView[I];
    }

    const TDataType& operator()(IndexType I) const
    {
        return mLocalDataView[I];
    }

    TDataType& operator[](IndexType I)
    {
        return mLocalDataView[I];
    }

    const TDataType& operator[](IndexType I) const
    {
        return mLocalDataView[I];
    }

    inline IndexType Size() const
    {
        return mpNumbering->Size();
    }

    inline IndexType LocalSize() const
    {
        return mpNumbering->LocalSize();
    }

    ///@brief Number of finalized non-local entries currently stored in the contiguous buffer.
    ///@details Entries registered via AddEntry/AddEntries are not counted until
    ///         FinalizeNonLocalStructure() (or BeginAssemble()) merges them into the buffer.
    inline IndexType NonLocalSize() const
    {
        return mNonLocalGlobalIds.size();
    }

    inline IndexType TotalBufferSize() const
    {
        return mValuesVector.size();
    }

    /// Returns a non-owning span-like view over the Local entries [0, LocalSize())
    /// of the contiguous [local | nonlocal] value buffer. The view shares memory with
    /// value_data()/local_value_data(); it is invalidated if the buffer is reallocated
    /// (e.g. when FinalizeNonLocalStructure() merges newly registered non-local entries).
    LocalVectorView& GetLocalData()
    {
        return mLocalDataView;
    }

    /// Const overload of GetLocalData().
    const LocalVectorView& GetLocalData() const
    {
        return mLocalDataView;
    }

    /// Returns a contiguous span over the entire [local | nonlocal] value array for bulk index-based assembly.
    inline Kratos::span<TDataType>& value_data()
    {
        return mValuesVector;
    }

    inline const Kratos::span<TDataType>& value_data() const
    {
        return mValuesVector;
    }

    /// Contiguous span over the Local slice [0, LocalSize()) of the master values buffer
    /// (the same data as GetLocalData()).
    inline Kratos::span<TDataType>& local_value_data()
    {
        return mLocalDataView.as_span();
    }

    inline const Kratos::span<TDataType>& local_value_data() const
    {
        return mLocalDataView.as_span();
    }

    inline Kratos::span<TDataType>& non_local_value_data()
    {
        return mNonLocalValues;
    }

    inline const Kratos::span<TDataType>& non_local_value_data() const
    {
        return mNonLocalValues;
    }

    inline const std::vector<IndexType>& GetNonLocalGlobalIds() const
    {
        return mNonLocalGlobalIds;
    }

    /// The exporter built by BeginAssemble() (or copied from another vector).
    /// BeginAssemble() must have been called on this vector (or on the source of a copy) first.
    const DistributedVectorExporter<TIndexType>& GetExporter() const
    {
        KRATOS_ERROR_IF(mpexporter == nullptr) << "mpexporter was not initialized, GetExporter() cannot be used" << std::endl;
        return *mpexporter;
    }

    // Registers a non-local global index prior to FinalizeNonLocalStructure / BeginAssemble.
    // WARNING: NOT THREADSAFE!
    void AddEntry(TIndexType GlobalI)
    {
        if (!GetNumbering().IsLocal(GlobalI)) {
            if (!std::binary_search(mNonLocalGlobalIds.begin(), mNonLocalGlobalIds.end(), GlobalI)) {
                if (mPendingNonLocalIds.insert(GlobalI).second) {
                    mExporterNeedsRebuild = true;
                }
            }
        }
    }

    // Registers a range of global indices prior to FinalizeNonLocalStructure / BeginAssemble.
    // WARNING: NOT THREADSAFE!
    template<class TIteratorType>
    void AddEntries(TIteratorType it_begin, TIteratorType it_end)
    {
        for (TIteratorType it = it_begin; it != it_end; ++it) {
            AddEntry(*it);
        }
    }

    inline bool IsStructureFinalized() const noexcept
    {
        return mPendingNonLocalIds.empty();
    }

    /**
     * @brief Merges any dynamically added non-local IDs into the contiguous buffer [local | nonlocal].
     * @details No-op when constructed from DistributedSparseGraph (unless extra AddEntry calls were made).
     */
    void FinalizeNonLocalStructure()
    {
        if (mPendingNonLocalIds.empty()) {
            return;
        }

        mNonLocalGlobalIds.insert(
            mNonLocalGlobalIds.end(),
            mPendingNonLocalIds.begin(),
            mPendingNonLocalIds.end());
        mPendingNonLocalIds.clear();

        std::sort(mNonLocalGlobalIds.begin(), mNonLocalGlobalIds.end());
        mNonLocalGlobalIds.erase(
            std::unique(mNonLocalGlobalIds.begin(), mNonLocalGlobalIds.end()),
            mNonLocalGlobalIds.end());

        // Reallocate master buffer while preserving existing local values [0, mLocalSize)
        const IndexType new_total_size = mLocalSize + mNonLocalGlobalIds.size();
        TDataType* p_new_data = (new_total_size > 0) ? new TDataType[new_total_size] : nullptr;

        if (p_new_data != nullptr) {
            IndexPartition<IndexType>(mLocalSize).for_each([&](IndexType i) {
                p_new_data[i] = (mpValuesData != nullptr) ? mpValuesData[i] : TDataType();
            });
            IndexPartition<IndexType>(mNonLocalGlobalIds.size()).for_each([&](IndexType i) {
                p_new_data[mLocalSize + i] = TDataType();
            });
        }

        ReleaseBuffers();
        mIsOwnerOfData = true;
        mpValuesData = p_new_data;
        BindViews(new_total_size);
        mExporterNeedsRebuild = true;
    }

    /**
     * @brief Finds the flat index into value_data() for GlobalI (covers both local and non-local entries).
     * @return Offset in [0, LocalSize() + NonLocalSize()) if present, otherwise std::numeric_limits<IndexType>::max().
     */
    inline IndexType FindValueIndex(const IndexType GlobalI) const
    {
        KRATOS_DEBUG_ERROR_IF(!mPendingNonLocalIds.empty())
            << "FindValueIndex called with unfinalized non-local entries. Call FinalizeNonLocalStructure() or BeginAssemble() first." << std::endl;

        if (GetNumbering().IsLocal(GlobalI)) {
            return GetNumbering().LocalId(GlobalI);
        }

        const IndexType offset = FindInSortedRange(
            mNonLocalGlobalIds.data(),
            mNonLocalGlobalIds.data() + mNonLocalGlobalIds.size(),
            GlobalI);
        if (offset != std::numeric_limits<IndexType>::max()) {
            return mLocalSize + offset;
        }
        return std::numeric_limits<IndexType>::max();
    }

    inline bool Has(const IndexType GlobalI) const
    {
        return FindValueIndex(GlobalI) != std::numeric_limits<IndexType>::max();
    }

    TDataType Norm() const
    {
        // Note: DenseVector has no Norm() member on all backends, so we reduce manually (same idiom as Dot)
        TDataType norm_squared = IndexPartition<IndexType>(mLocalSize).template for_each<SumReduction<TDataType>>([&](IndexType i) {
            return mLocalDataView[i] * mLocalDataView[i];
        });
        norm_squared = GetComm().SumAll(norm_squared);
        return std::sqrt(norm_squared);
    }

    TDataType Dot(const DistributedSystemVector& rOtherVector, MpiIndexType gather_on_rank=0) const
    {
        KRATOS_ERROR_IF(LocalSize() != rOtherVector.LocalSize())
            << "Size mismatch in Dot: " << LocalSize() << " vs " << rOtherVector.LocalSize() << std::endl;
        const auto& other_data = rOtherVector.GetLocalData();
        TDataType dot_value = IndexPartition<IndexType>(mLocalSize).template for_each<SumReduction<TDataType>>([&](IndexType i) {
            return mLocalDataView[i] * other_data[i];
        });

        dot_value = GetComm().Sum(dot_value, gather_on_rank);
        if (GetComm().Rank() != gather_on_rank) dot_value = -1; // give an impossible result in case it is not on the reduction rank
        return dot_value;
    }

    void Add(const TDataType factor,
             const DistributedSystemVector& rOtherVector)
    {
        KRATOS_ERROR_IF(LocalSize() != rOtherVector.LocalSize())
            << "size mismatch in Add Function. LocalSize is " << LocalSize()
            << " rOtherVector.LocalSize() " << rOtherVector.LocalSize() << std::endl;

        IndexPartition<IndexType>(LocalSize()).for_each([&](IndexType i) {
            mLocalDataView[i] += factor * rOtherVector.mLocalDataView[i];
        });
    }

    /// Assignment operator (copies local vector values).
    DistributedSystemVector& operator=(DistributedSystemVector const& rOtherVector)
    {
        KRATOS_ERROR_IF(LocalSize() != rOtherVector.LocalSize())
            << "size mismatch in assignment operator. LocalSize is " << LocalSize()
            << " rOtherVector.LocalSize() " << rOtherVector.LocalSize() << std::endl;
        if (this != &rOtherVector) {
            IndexPartition<IndexType>(LocalSize()).for_each([&](IndexType i) {
                mLocalDataView[i] = rOtherVector.mLocalDataView[i];
            });
        }
        return *this;
    }

    DistributedSystemVector& operator+=(const DistributedSystemVector& rOtherVector)
    {
        KRATOS_ERROR_IF(LocalSize() != rOtherVector.LocalSize())
            << "size mismatch in += operator. LocalSize is " << LocalSize()
            << " rOtherVector.LocalSize() " << rOtherVector.LocalSize() << std::endl;
        IndexPartition<IndexType>(LocalSize()).for_each([&](IndexType i) {
            mLocalDataView[i] += rOtherVector.mLocalDataView[i];
        });
        return *this;
    }

    DistributedSystemVector& operator-=(const DistributedSystemVector& rOtherVector)
    {
        KRATOS_ERROR_IF(LocalSize() != rOtherVector.LocalSize())
            << "size mismatch in -= operator. LocalSize is " << LocalSize()
            << " rOtherVector.LocalSize() " << rOtherVector.LocalSize() << std::endl;
        IndexPartition<IndexType>(LocalSize()).for_each([&](IndexType i) {
            mLocalDataView[i] -= rOtherVector.mLocalDataView[i];
        });
        return *this;
    }

    DistributedSystemVector& operator*=(const TDataType& multiplier_factor)
    {
        IndexPartition<IndexType>(LocalSize()).for_each([&](IndexType i) {
            mLocalDataView[i] *= multiplier_factor;
        });
        return *this;
    }

    DistributedSystemVector& operator/=(const TDataType& divide_factor)
    {
        IndexPartition<IndexType>(LocalSize()).for_each([&](IndexType i) {
            mLocalDataView[i] /= divide_factor;
        });
        return *this;
    }

    ///@}
    ///@name Operations
    ///@{
    void BeginAssemble()
    {
        // Finalize any dynamically added entries so mValuesVector and mNonLocalGlobalIds are frozen & contiguous
        FinalizeNonLocalStructure();

        // Zero non-local staging slice prior to assembly
        IndexPartition<IndexType>(mNonLocalValues.size()).for_each([&](IndexType i) {
            mNonLocalValues[i] = TDataType();
        });

        // Build or reuse cached MPI exporter (avoids repeating collective setup when sparsity is unchanged).
        // The source offset is LocalSize() so that the rank-indexed send slices of the exporter point
        // directly into the contiguous blocks at the end of value_data() ([local | send blocks]).
        if (mpexporter == nullptr || mExporterNeedsRebuild) {
            auto ptmp = Kratos::make_unique<DistributedVectorExporter<TIndexType>>(
                GetComm(), mNonLocalGlobalIds, GetNumbering(), LocalSize());
            mpexporter.swap(ptmp);
            mExporterNeedsRebuild = false;
        }
    }

    // Communicate the cached values stored in the blocks at the end of value_data() directly
    // to their owner ranks (zero-copy send from those contiguous blocks) to finalize assembly
    void FinalizeAssemble()
    {
        KRATOS_ERROR_IF(mpexporter == nullptr)
            << "FinalizeAssemble() called before BeginAssemble() on DistributedSystemVector" << std::endl;
        mpexporter->Apply(*this, mValuesVector);
    }

    template<class TVectorType, class TIndexVectorType>
    void Assemble(
        const TVectorType& rVectorInput,
        const TIndexVectorType& EquationId)
    {
        KRATOS_DEBUG_ERROR_IF(rVectorInput.size() != EquationId.size())
            << "Sizes of vector input and equation id do not match in DistributedSystemVector::Assemble" << std::endl;

        for (unsigned int i = 0; i < EquationId.size(); ++i) {
            const IndexType flat_idx = FindValueIndex(EquationId[i]);
            KRATOS_DEBUG_ERROR_IF(flat_idx == std::numeric_limits<IndexType>::max())
                << "global_i = " << EquationId[i]
                << " not registered in DistributedSystemVector. Non-local structure is assumed fixed after BeginAssemble." << std::endl;
            AtomicAdd(mValuesVector[flat_idx], rVectorInput[i]);
        }
    }

    void AssembleEntry(const TDataType Value, const IndexType GlobalI)
    {
        const IndexType flat_idx = FindValueIndex(GlobalI);
        KRATOS_DEBUG_ERROR_IF(flat_idx == std::numeric_limits<IndexType>::max())
            << "global_i = " << GlobalI
            << " not registered in DistributedSystemVector::AssembleEntry." << std::endl;
        AtomicAdd(mValuesVector[flat_idx], Value);
    }

    ///@}
    ///@name Input and output
    ///@{

    /// Turn back information as a string.
    std::string Info() const
    {
        std::stringstream buffer;
        buffer << "DistributedSystemVector";
        return buffer.str();
    }

    /// Print information about this object.
    void PrintInfo(std::ostream& rOStream) const
    {
        rOStream << "DistributedSystemVector LOCAL DATA:" << std::endl;
    }

    /// Print object's data.
    void PrintData(std::ostream& rOStream) const
    {
        const auto k = GetComm().Rank();
        rOStream << "Local Size = " << LocalSize() << " Total Size = " << GetNumbering().Size() << std::endl;
        rOStream << "Numbering begins with " << GetNumbering().GetCpuBounds()[k]
                 << " ends at " << GetNumbering().GetCpuBounds()[k + 1] << std::endl;
        rOStream << mLocalDataView << std::endl;
    }

    ///@}

private:
    ///@name Member Variables
    ///@{
    const DataCommunicator* mpComm = nullptr;
    typename DistributedNumbering<IndexType>::UniquePointer mpNumbering;

    bool mIsOwnerOfData = true;
    IndexType mLocalSize = 0;
    TDataType* mpValuesData = nullptr;
    Kratos::span<TDataType> mValuesVector;   // Full contiguous buffer: [local (0..mLocalSize) | non-local send blocks grouped by owner rank]
    LocalVectorView mLocalDataView;          // Non-owning view over [0, mLocalSize)
    Kratos::span<TDataType> mNonLocalValues; // Non-owning view over [mLocalSize, mLocalSize + mNonLocalGlobalIds.size())

    std::vector<IndexType> mNonLocalGlobalIds;        // Sorted unique non-local global IDs
    std::unordered_set<IndexType> mPendingNonLocalIds; // Staging set for dynamic AddEntry calls
    bool mExporterNeedsRebuild = true;

    typename DistributedVectorExporter<TIndexType>::UniquePointer mpexporter = nullptr;

    ///@}
    ///@name Private Operations
    ///@{

    void AllocateAndBindBuffers(const IndexType TotalSize)
    {
        ReleaseBuffers();
        mIsOwnerOfData = true;
        if (TotalSize > 0) {
            mpValuesData = new TDataType[TotalSize];
            // Parallel first-touch zero initialization of the non-local tail (local data remains uninitialized like DenseVector(N, false))
            const IndexType non_local_count = (TotalSize > mLocalSize) ? (TotalSize - mLocalSize) : 0;
            if (non_local_count > 0) {
                IndexPartition<IndexType>(non_local_count).for_each([&](IndexType i) {
                    mpValuesData[mLocalSize + i] = TDataType();
                });
            }
        } else {
            mpValuesData = nullptr;
        }
        BindViews(TotalSize);
    }

    void BindViews(const IndexType TotalSize) noexcept
    {
        if (TotalSize > 0 && mpValuesData != nullptr) {
            mValuesVector = Kratos::span<TDataType>(mpValuesData, TotalSize);
        } else {
            mValuesVector = Kratos::span<TDataType>();
        }

        mLocalDataView.Bind(mpValuesData, mLocalSize);

        const IndexType non_local_count = (TotalSize > mLocalSize) ? (TotalSize - mLocalSize) : 0;
        if (non_local_count > 0 && mpValuesData != nullptr) {
            mNonLocalValues = Kratos::span<TDataType>(mpValuesData + mLocalSize, non_local_count);
        } else {
            mNonLocalValues = Kratos::span<TDataType>();
        }
    }

    void ReleaseBuffers() noexcept
    {
        if (mIsOwnerOfData && mpValuesData != nullptr) {
            delete[] mpValuesData;
        }
        mpValuesData = nullptr;
        BindViews(0);
    }

    ///@}

}; // Class DistributedSystemVector

///@}
///@name Input and output
///@{

/// input stream function
template<class TDataType, class TIndexType>
inline std::istream& operator >> (std::istream& rIStream,
                DistributedSystemVector<TDataType,TIndexType>& rThis)
{
    return rIStream;
}

/// output stream function
template<class TDataType, class TIndexType>
inline std::ostream& operator << (std::ostream& rOStream,
                const DistributedSystemVector<TDataType,TIndexType>& rThis)
{
    rThis.PrintInfo(rOStream);
    rOStream << std::endl;
    rThis.PrintData(rOStream);

    return rOStream;
}
///@}

///@} addtogroup block

}  // namespace Kratos.
