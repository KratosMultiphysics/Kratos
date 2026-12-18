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
#if !defined(KRATOS_DISTRIBUTED_VECTOR_IMPORTER_H_INCLUDED )
#define  KRATOS_DISTRIBUTED_VECTOR_IMPORTER_H_INCLUDED


// System includes
#include <string>
#include <iostream>
#include <vector>


// External includes


// Project includes
#include "includes/define.h"
#include "containers/distributed_system_vector.h"
#include "utilities/parallel_utilities.h"
#include "utilities/atomic_utilities.h"

namespace Kratos
{
///@addtogroup ApplicationNameApplication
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

/// Provides a DistributedVectorImporter which implements FEM assemble capabilities
template<class TDataType=double, class TIndexType=std::size_t>
class DistributedVectorImporter final
{
public:
    ///@name Type Definitions
    ///@{
    typedef TIndexType IndexType;
    typedef int MpiIndexType;

    /// Pointer definition of DistributedVectorImporter
    KRATOS_CLASS_POINTER_DEFINITION(DistributedVectorImporter);

    ///@}
    ///@name Life Cycle
    ///@{

    /// Default constructor.
    /// Builds the import plan for the entries described by rGlobalIndices: the value owned by
    /// each rank is fetched from that rank's local array (at the position given by the
    /// numbering) and written to the position of the corresponding request in the array
    /// returned by ImportData(). Entries owned by the calling rank are copied locally
    /// without any communication.
    template< class TGlobalIndicesVectorType>
    DistributedVectorImporter(
        const DataCommunicator& rComm,
        const TGlobalIndicesVectorType& rGlobalIndices,
        const DistributedNumbering<IndexType>& rNumbering)
        :
        mrComm(rComm)
    {
        mpNumbering = Kratos::make_unique< DistributedNumbering<IndexType> >(rNumbering);
        mImportedDataSize = rGlobalIndices.size();

        const std::size_t num_ranks = static_cast<std::size_t>(rComm.Size());
        const std::size_t own_rank = static_cast<std::size_t>(rComm.Rank());

        // Group the requested entries by owner rank. Rank-indexed vectors are used both here
        // and in the stored metadata so that no hash maps are needed during the import.
        std::vector<std::vector<IndexType>> output_positions_by_rank(num_ranks); // positions in the imported data array
        std::vector<std::vector<IndexType>> to_recv_by_rank(num_ranks); // positions in the owner's local array
        for (std::size_t local_i = 0; local_i < static_cast<std::size_t>(rGlobalIndices.size()); ++local_i) {
            const IndexType global_i = rGlobalIndices[local_i];
            const auto owner_rank = mpNumbering->OwnerRank(global_i);
            const IndexType remote_local_i = mpNumbering->RemoteLocalId(global_i, owner_rank);

            output_positions_by_rank[owner_rank].push_back(static_cast<IndexType>(local_i));
            to_recv_by_rank[owner_rank].push_back(remote_local_i);
        }

        // Entries owned by this rank need no communication
        mIdOfLocallyOwnedTerms = output_positions_by_rank[own_rank];
        mLocallyOwnedIds = to_recv_by_rank[own_rank];

        // Compute communication plan
        std::vector<MpiIndexType> send_list;
        for (std::size_t r = 0; r < num_ranks; ++r) {
            if (r != own_rank && !to_recv_by_rank[r].empty()) {
                send_list.push_back(static_cast<MpiIndexType>(r));
            }
        }
        mVectorCommColors = MPIColoringUtilities::ComputeCommunicationScheduling(send_list, rComm);

        // Rank-indexed receive metadata: the positions within the imported data array that
        // receive values from each partner, as slices into the flat mRecvLocalIds list.
        mRecvSlices.assign(2 * num_ranks, 0);
        mRecvLocalIds.clear();
        for (std::size_t r = 0; r < num_ranks; ++r) {
            mRecvSlices[2 * r] = static_cast<IndexType>(mRecvLocalIds.size());
            mRecvSlices[2 * r + 1] = static_cast<IndexType>(output_positions_by_rank[r].size());
            mRecvLocalIds.insert(
                mRecvLocalIds.end(),
                output_positions_by_rank[r].begin(),
                output_positions_by_rank[r].end());
        }

        // Exchange the remote local ids so that every rank knows which of its local values
        // must be sent to each partner. The requests received from each partner are stored
        // as rank-indexed slices into the flat mSendLocalIds list, in the order requested.
        mSendSlices.assign(2 * num_ranks, 0);
        mSendLocalIds.clear();
        for (auto color : mVectorCommColors) {
            if (color >= 0) { // -1 would imply no communication
                const std::size_t partner = static_cast<std::size_t>(color);
                auto received_ids = rComm.SendRecv(
                    to_recv_by_rank[partner],
                    static_cast<int>(partner),
                    static_cast<int>(partner));
                mSendSlices[2 * partner] = static_cast<IndexType>(mSendLocalIds.size());
                mSendSlices[2 * partner + 1] = static_cast<IndexType>(received_ids.size());
                mSendLocalIds.insert(
                    mSendLocalIds.end(),
                    received_ids.begin(),
                    received_ids.end());
            }
        }
    }

    /// Copy constructor.
    explicit DistributedVectorImporter(DistributedVectorImporter const& rOther)
    :
        mrComm(rOther.mrComm),
        mpNumbering(make_unique<DistributedNumbering<IndexType>>(*rOther.mpNumbering)),
        mImportedDataSize(rOther.mImportedDataSize),
        mVectorCommColors(rOther.mVectorCommColors),
        mSendSlices(rOther.mSendSlices),
        mRecvSlices(rOther.mRecvSlices),
        mSendLocalIds(rOther.mSendLocalIds),
        mRecvLocalIds(rOther.mRecvLocalIds),
        mLocallyOwnedIds(rOther.mLocallyOwnedIds),
        mIdOfLocallyOwnedTerms(rOther.mIdOfLocallyOwnedTerms)
    {}

    ///this function returns a local array containing the values identified by the rGlobalIndices list passed in the constructor
    DenseVector<TDataType> ImportData(const DistributedSystemVector<TDataType, TIndexType>& data_vector) const
    {
        DenseVector<TDataType> ImportedData(mImportedDataSize);

        std::vector<TDataType> send_buffer;
        std::vector<TDataType> recv_buffer;
        TDataType dummy_value = TDataType();

        for (auto color : mVectorCommColors) {
            if (color < 0) { // -1 would imply no communication
                continue;
            }
            const std::size_t partner = static_cast<std::size_t>(color);
            const IndexType send_offset = mSendSlices[2 * partner];
            const IndexType send_count = mSendSlices[2 * partner + 1];
            const IndexType recv_offset = mRecvSlices[2 * partner];
            const IndexType recv_count = mRecvSlices[2 * partner + 1];

            const TDataType* p_send = &dummy_value;
            if (send_count > 0) {
                // gather this rank's values requested by the partner into a contiguous send block
                send_buffer.resize(send_count);
                for (IndexType i = 0; i < send_count; ++i) {
                    send_buffer[i] = data_vector(mSendLocalIds[send_offset + i]);
                }
                p_send = send_buffer.data();
            }

            recv_buffer.resize(recv_count);
            TDataType* p_recv = (recv_count > 0) ? recv_buffer.data() : &dummy_value;

            GetComm().SendRecv(
                p_send, static_cast<int>(send_count), static_cast<int>(partner), 0,
                p_recv, static_cast<int>(recv_count), static_cast<int>(partner), 0);

            // write the received values onto the output at the communicated positions
            for (IndexType i = 0; i < recv_count; ++i) {
                ImportedData(mRecvLocalIds[recv_offset + i]) = recv_buffer[i];
            }
        }
        // treat local data (no communication needed)
        for (IndexType i = 0; i < mLocallyOwnedIds.size(); ++i) {
            ImportedData(mIdOfLocallyOwnedTerms[i]) = data_vector(mLocallyOwnedIds[i]);
        }

        return ImportedData;

    }

    /// Destructor.
    ~DistributedVectorImporter(){}

    ///@}
    ///@name Operators
    ///@{
    const DataCommunicator& GetComm() const{
        return mrComm;
    }

    
    ///@}
    ///@name Operations
    ///@{

    ///@}
    ///@name Access
    ///@{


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
        buffer << "DistributedVectorImporter" ;
        return buffer.str();
    }

    /// Print information about this object.
    void PrintInfo(std::ostream& rOStream) const {rOStream << "DistributedVectorImporter";}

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


    IndexType mImportedDataSize;
    std::vector<int> mVectorCommColors;
    /// Rank-indexed send slices (row r = [offset, count]) into mSendLocalIds
    std::vector<IndexType> mSendSlices;
    /// Rank-indexed receive slices (row r = [offset, count]) into mRecvLocalIds
    std::vector<IndexType> mRecvSlices;
    /// Local ids whose values are sent to each partner, in the order requested by that
    /// partner (slices defined by mSendSlices)
    std::vector<IndexType> mSendLocalIds;
    /// Positions within the imported data array that receive values from each partner
    /// (slices defined by mRecvSlices)
    std::vector<IndexType> mRecvLocalIds;
    std::vector<IndexType> mLocallyOwnedIds;
    std::vector<IndexType> mIdOfLocallyOwnedTerms;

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

    /// Assignment operator. Not possible since mrComm is a reference member (the previous empty-body definition was undefined behaviour if ever called)
    DistributedVectorImporter& operator=(DistributedVectorImporter const& rOther) = delete;



    ///@}

}; // Class DistributedVectorImporter

///@}

///@name Type Definitions
///@{


///@}
///@name Input and output
///@{


/// input stream function
template<class TDataType, class TIndexType>
inline std::istream& operator >> (std::istream& rIStream,
                DistributedVectorImporter<TDataType,TIndexType>& rThis)
                {
                    return rIStream;
                }

/// output stream function
template<class TDataType, class TIndexType>
inline std::ostream& operator << (std::ostream& rOStream,
                const DistributedVectorImporter<TDataType,TIndexType>& rThis)
{
    rThis.PrintInfo(rOStream);
    rOStream << std::endl;
    rThis.PrintData(rOStream);

    return rOStream;
}
///@}

///@} addtogroup block

}  // namespace Kratos.

#endif // KRATOS_DISTRIBUTED_VECTOR_IMPORTER_H_INCLUDED  defined


