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
#if !defined(KRATOS_DISTRIBUTED_VECTOR_EXPORTER_H_INCLUDED )
#define  KRATOS_DISTRIBUTED_VECTOR_EXPORTER_H_INCLUDED

// System includes
#include <string>
#include <iostream>
#include <functional>
#include <vector>

// External includes

// Project includes
#include "includes/define.h"
#include "includes/data_communicator.h"
#include "containers/distributed_numbering.h"
#include "utilities/communication_coloring_utilities.h"

namespace Kratos
{
///@addtogroup KratosCore
///@{

///@name Kratos Globals
///@{

///@}
///@name Type Definitions
///@{

///@}
///@name  Enum's
///@{

///@}
///@name  Functions
///@{

///@}
///@name Kratos Classes
///@{

/// Provides a DistributedVectorExporter which implements FEM assemble capabilities
template<class TIndexType=std::size_t>
class DistributedVectorExporter final
{
public:
    ///@name Type Definitions
    ///@{
    typedef TIndexType IndexType;
    typedef int MpiIndexType;

    /// Pointer definition of DistributedVectorExporter
    KRATOS_CLASS_POINTER_DEFINITION(DistributedVectorExporter);

    ///@}
    ///@name Life Cycle
    ///@{

    /// Default constructor.
    /// Builds the export plan for the entries described by rGlobalIndices, whose values are
    /// located at SourceOffset + i in the source data array. The entries are grouped into
    /// per-rank blocks in canonical rank order (rank 0, rank 1, ...); SourceOffset is added
    /// to every source position, so use LocalSize() when the source array is laid out as
    /// [local entries | send blocks] (as for DistributedSystemVector::value_data()) and the
    /// send slices shall point directly at the blocks to send.
    /// If the source positions already follow this canonical layout, GetSendSlices() indexes
    /// the source data directly (zero-copy send, IsSourceCanonical() == true); otherwise the
    /// values are locally reordered into contiguous send blocks before communication.
    template< class TGlobalIndicesVectorType>
    DistributedVectorExporter(
        const DataCommunicator& rComm,
        const TGlobalIndicesVectorType& rGlobalIndices,
        const DistributedNumbering<IndexType>& rNumbering,
        const IndexType SourceOffset = 0)
        :
        mrComm(rComm)
    {
        mpNumbering = Kratos::make_unique< DistributedNumbering<IndexType> >(rNumbering);

        const std::size_t num_ranks = static_cast<std::size_t>(rComm.Size());
        const std::size_t own_rank = static_cast<std::size_t>(rComm.Rank());

        // Group the source entries by owner rank. Rank-indexed vectors are used both here
        // and in the stored metadata so that no hash maps are needed during assembly.
        std::vector<std::vector<IndexType>> send_positions(num_ranks); // positions in the source data
        std::vector<std::vector<IndexType>> to_send_remote_local_ids(num_ranks); // positions in the owner's local array
        for (std::size_t local_i = 0; local_i < static_cast<std::size_t>(rGlobalIndices.size()); ++local_i) {
            const IndexType global_i = rGlobalIndices[local_i];
            const MpiIndexType owner_rank = mpNumbering->OwnerRank(global_i);
            const IndexType remote_local_i = mpNumbering->RemoteLocalId(global_i, owner_rank);
            send_positions[owner_rank].push_back(SourceOffset + static_cast<IndexType>(local_i));
            to_send_remote_local_ids[owner_rank].push_back(remote_local_i);
        }

        // Compute the communication plan
        std::vector<MpiIndexType> send_list;
        for (std::size_t r = 0; r < num_ranks; ++r) {
            if (r != own_rank && !to_send_remote_local_ids[r].empty()) {
                send_list.push_back(static_cast<MpiIndexType>(r));
            }
        }
        mVectorCommColors = MPIColoringUtilities::ComputeCommunicationScheduling(send_list, rComm);

        // Canonical send order: blocks of source entries grouped by owner rank. If the
        // source positions already appear in this order (true whenever rGlobalIndices is
        // sorted by global id, as for the cached non-local entries of DistributedSystemVector),
        // the canonical blocks are contiguous slices of the source data and can be sent zero-copy.
        // Otherwise the source values are reordered locally before communication into a
        // contiguous send buffer, and the destination positions are communicated in the same
        // canonical order so the output is written where required.
        mSourceOffset = SourceOffset;
        mSendSlices.assign(2 * num_ranks, 0);
        mSendPositions.clear();
        mSourceIsCanonical = true;
        IndexType canonical_offset = SourceOffset;
        for (std::size_t r = 0; r < num_ranks; ++r) {
            mSendSlices[2 * r] = canonical_offset;
            mSendSlices[2 * r + 1] = static_cast<IndexType>(send_positions[r].size());
            for (std::size_t k = 0; k < send_positions[r].size(); ++k) {
                if (send_positions[r][k] != canonical_offset + static_cast<IndexType>(k)) {
                    mSourceIsCanonical = false;
                }
            }
            canonical_offset += static_cast<IndexType>(send_positions[r].size());
        }
        if (!mSourceIsCanonical) {
            mSendPositions.reserve(canonical_offset - SourceOffset);
            for (std::size_t r = 0; r < num_ranks; ++r) {
                mSendPositions.insert(
                    mSendPositions.end(),
                    send_positions[r].begin(),
                    send_positions[r].end());
            }
        }

        // Communicate the remote local ids so that every rank knows the positions within its
        // destination array that receive values from each partner (positions, not pointers).
        std::vector<std::vector<IndexType>> recv_local_ids(num_ranks);
        recv_local_ids[own_rank] = to_send_remote_local_ids[own_rank]; // local part: no communication needed
        for (auto color : mVectorCommColors) {
            if (color >= 0) { // -1 would imply no communication
                const std::size_t partner = static_cast<std::size_t>(color);
                recv_local_ids[partner] = rComm.SendRecv(
                    to_send_remote_local_ids[partner],
                    static_cast<int>(partner),
                    static_cast<int>(partner));
            }
        }

        mRecvSlices.assign(2 * num_ranks, 0);
        mRecvLocalIds.clear();
        for (std::size_t r = 0; r < num_ranks; ++r) {
            mRecvSlices[2 * r] = static_cast<IndexType>(mRecvLocalIds.size());
            mRecvSlices[2 * r + 1] = static_cast<IndexType>(recv_local_ids[r].size());
            mRecvLocalIds.insert(
                mRecvLocalIds.end(),
                recv_local_ids[r].begin(),
                recv_local_ids[r].end());
        }
    }

    /// Copy constructor.
    DistributedVectorExporter(DistributedVectorExporter const& rOther)
        : 
        mrComm(rOther.mrComm),
        mpNumbering(Kratos::make_unique<DistributedNumbering<TIndexType>>(*rOther.mpNumbering)),
        mVectorCommColors(rOther.mVectorCommColors),
        mSendSlices(rOther.mSendSlices),
        mRecvSlices(rOther.mRecvSlices),
        mRecvLocalIds(rOther.mRecvLocalIds),
        mSendPositions(rOther.mSendPositions),
        mSourceIsCanonical(rOther.mSourceIsCanonical),
        mSourceOffset(rOther.mSourceOffset)
    {
    }

    /// Accumulates into rDestinationVector the values of rLocalDataVector identified by the
    /// rGlobalIndices list passed in the constructor: the values owned by other ranks are sent
    /// to their owner ranks and added at the communicated destination positions. Entries owned
    /// by the calling rank are added directly to the destination without any communication.
    template< class TDistributedVectorType, class TLocalVectorType, class TApplyFunctorType=std::plus<typename TLocalVectorType::value_type>>
    void Apply(TDistributedVectorType& rDestinationVector, 
               const TLocalVectorType& rLocalDataVector
               ) const
    {
        using ValueType = typename TLocalVectorType::value_type;
        std::vector<ValueType> send_buffer;
        std::vector<ValueType> recv_buffer;
        ValueType dummy_send = ValueType();
        ValueType dummy_recv = ValueType();

        for (auto color : mVectorCommColors) {
            if (color < 0) { // -1 would imply no communication
                continue;
            }
            const std::size_t partner = static_cast<std::size_t>(color);
            const IndexType send_offset = mSendSlices[2 * partner];
            const IndexType send_count = mSendSlices[2 * partner + 1];
            const IndexType recv_offset = mRecvSlices[2 * partner];
            const IndexType recv_count = mRecvSlices[2 * partner + 1];

            const ValueType* p_send = &dummy_send;
            if (send_count > 0) {
                if (mSourceIsCanonical) {
                    // zero-copy send directly from the contiguous source block
                    p_send = &rLocalDataVector[send_offset];
                } else {
                    // local reorder before communication: gather this rank's values
                    // into a contiguous send block in the canonical order
                    const IndexType position_offset = send_offset - mSourceOffset;
                    send_buffer.resize(send_count);
                    for (IndexType i = 0; i < send_count; ++i) {
                        send_buffer[i] = rLocalDataVector[mSendPositions[position_offset + i]];
                    }
                    p_send = send_buffer.data();
                }
            }

            recv_buffer.resize(recv_count);
            ValueType* p_recv = (recv_count > 0) ? recv_buffer.data() : &dummy_recv;

            GetComm().SendRecv(
                p_send, static_cast<int>(send_count), static_cast<int>(partner), 0,
                p_recv, static_cast<int>(recv_count), static_cast<int>(partner), 0);

            // Apply the remotely received data to the positions within the destination array
            for (IndexType i = 0; i < recv_count; ++i) {
                const IndexType dest_idx = mRecvLocalIds[recv_offset + i];
                rDestinationVector[dest_idx] = TApplyFunctorType()(rDestinationVector[dest_idx], recv_buffer[i]);
            }
        }

        // Treat local data (no communication is needed)
        const std::size_t own_rank = static_cast<std::size_t>(GetComm().Rank());
        const IndexType self_send_offset = mSendSlices[2 * own_rank];
        const IndexType self_recv_offset = mRecvSlices[2 * own_rank];
        const IndexType self_recv_count = mRecvSlices[2 * own_rank + 1];
        for (IndexType i = 0; i < self_recv_count; ++i) {
            const IndexType dest_idx = mRecvLocalIds[self_recv_offset + i];
            const IndexType src_idx = mSourceIsCanonical
                ? (self_send_offset + i)
                : mSendPositions[self_send_offset - mSourceOffset + i];
            rDestinationVector[dest_idx] = TApplyFunctorType()(rDestinationVector[dest_idx], rLocalDataVector[src_idx]);
        }
    }

    /// Destructor.
    ~DistributedVectorExporter(){}

    ///@}
    ///@name Operators
    ///@{
    
    ///@}
    ///@name Operations
    ///@{

    ///@}
    ///@name Access
    ///@{

    const DataCommunicator& GetComm() const{
        return mrComm;
    }

    /// Partner rank for each communication color/epoch (-1 = idle epoch).
    const std::vector<int>& GetCommunicationColors() const noexcept
    {
        return mVectorCommColors;
    }

    /// Rank-indexed send slices (row r = [offset, count]) into the canonical per-rank
    /// block layout. When IsSourceCanonical() is true the offset indexes the source data
    /// array directly (zero-copy send); otherwise the source is locally reordered using
    /// the internal permutation before communication.
    const std::vector<IndexType>& GetSendSlices() const noexcept
    {
        return mSendSlices;
    }

    /// Rank-indexed receive slices (row r = [offset, count]) into GetRecvLocalIndices().
    const std::vector<IndexType>& GetRecvSlices() const noexcept
    {
        return mRecvSlices;
    }

    /// Flat list of positions within the destination local array that receive values from
    /// each partner (per-rank slices defined by GetRecvSlices()).
    /// Counterpart of DistributedCsrMatrix::GetAssembleRecvValueIndices(), which expresses
    /// the same scatter-add targets as indices into the matrix's flat value array.
    const std::vector<IndexType>& GetRecvLocalIndices() const noexcept
    {
        return mRecvLocalIds;
    }

    /// True if the source data is already in the canonical per-rank block order, in which
    /// case GetSendSlices() points directly into the source data (zero-copy send).
    bool IsSourceCanonical() const noexcept
    {
        return mSourceIsCanonical;
    }

    ///@}
    ///@name Inquiry
    ///@{


    ///@}
    ///@name Input and output
    ///@{

    /// Turn back information as a string.
    std::string Info() const
    {
        std::stringstream buffer;
        buffer << "DistributedVectorExporter" ;
        return buffer.str();
    }

    /// Print information about this object.
    void PrintInfo(std::ostream& rOStream) const {rOStream << "DistributedVectorExporter";}

    /// Print object's data.
    void PrintData(std::ostream& rOStream) const {}

    ///@}
    ///@name Friends
    ///@{


    ///@}

protected:
    ///@name Protected static Member Variables
    ///@{


    ///@}
    ///@name Protected member Variables
    ///@{


    ///@}
    ///@name Protected Operators
    ///@{


    ///@}
    ///@name Protected Operations
    ///@{


    ///@}
    ///@name Protected  Access
    ///@{


    ///@}
    ///@name Protected Inquiry
    ///@{


    ///@}
    ///@name Protected LifeCycle
    ///@{


    ///@}

private:
    ///@name Static Member Variables
    ///@{


    ///@}
    ///@name Member Variables
    ///@{
    const DataCommunicator& mrComm;
    typename DistributedNumbering<IndexType>::UniquePointer mpNumbering;
    std::vector<int> mVectorCommColors;
    std::vector<IndexType> mSendSlices;
    std::vector<IndexType> mRecvSlices;
    std::vector<IndexType> mRecvLocalIds;
    std::vector<IndexType> mSendPositions; // local reorder permutation (only populated if the source is not canonical)
    bool mSourceIsCanonical = true;
    IndexType mSourceOffset = 0;

    ///@}
    ///@name Private Operators
    ///@{


    ///@}
    ///@name Private Operations
    ///@{


    ///@}
    ///@name Private  Access
    ///@{


    ///@}
    ///@name Private Inquiry
    ///@{


    ///@}
    ///@name Un accessible methods
    ///@{

    /// Assignment operator.
    DistributedVectorExporter& operator=(DistributedVectorExporter const& rOther){}

    ///@}

}; // Class DistributedVectorExporter

///@}

///@name Type Definitions
///@{


///@}
///@name Input and output
///@{


/// input stream function
template<class TIndexType>
inline std::istream& operator >> (std::istream& rIStream,
                DistributedVectorExporter<TIndexType>& rThis)
                {
                    return rIStream;
                }

/// output stream function
template<class TIndexType>
inline std::ostream& operator << (std::ostream& rOStream,
                const DistributedVectorExporter<TIndexType>& rThis)
{
    rThis.PrintInfo(rOStream);
    rOStream << std::endl;
    rThis.PrintData(rOStream);

    return rOStream;
}
///@}

///@} addtogroup block

}  // namespace Kratos.

#endif // KRATOS_DISTRIBUTED_VECTOR_EXPORTER_H_INCLUDED  defined
