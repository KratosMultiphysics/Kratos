//    |  /           |
//    ' /   __| _` | __|  _ \   __|
//    . \  |   (   | |   (   |\__ `
//   _|\_\_|  \__,_|\__|\___/ ____/
//                   Multi-Physics
//
//  License:         BSD License
//                   Kratos default license: kratos/license.txt
//
//  Main authors:    Vicente Mataix Ferrandiz
//

#pragma once

// System includes
#include <filesystem>
#include <sstream>

// External includes

// Project includes
#include "includes/define.h"

namespace Kratos
{
///@addtogroup KratosCore
///@{

///@name Kratos Classes
///@{

/**
 * @class ZlibFileStream
 * @ingroup KratosCore
 * @brief In-memory stream backed by a zlib (RFC 1950) compressed file.
 * @details The whole file is decompressed into memory on construction, so the stream
 * is fully seekable. If opened for writing or appending, the content is compressed
 * into the file when the stream is destroyed.
 * @author Vicente Mataix Ferrandiz
 */
class KRATOS_API(KRATOS_CORE) ZlibFileStream
    : public std::stringstream
{
public:
    ///@name Type Definitions
    ///@{

    /// Pointer definition of ZlibFileStream
    KRATOS_CLASS_POINTER_DEFINITION(ZlibFileStream);

    ///@}
    ///@name Life Cycle
    ///@{

    /**
     * @brief Constructor
     * @param rFileName The compressed file, including its extension
     * @param Mode std::ios::in reads the file, std::ios::out overwrites it and std::ios::app appends to it
     */
    ZlibFileStream(
        const std::filesystem::path& rFileName,
        const std::ios_base::openmode Mode
        );

    /// Destructor. Writes the compressed file if the stream was not opened only for reading.
    ~ZlibFileStream() override;

    /// Copy constructor.
    ZlibFileStream(ZlibFileStream const& rOther) = delete;

    /// Assignment operator.
    ZlibFileStream& operator=(ZlibFileStream const& rOther) = delete;

    ///@}

private:
    ///@name Member Variables
    ///@{

    std::filesystem::path mFileName; /// Absolute path of the compressed file
    bool mWriteOnClose = false;      /// If the file must be written on destruction

    ///@}
    ///@name Private Operations
    ///@{

    /// Decompresses the file into the stream buffer
    void Decompress();

    /// Compresses the stream buffer into the file
    void Compress();

    ///@}
}; // Class ZlibFileStream

///@}

///@} addtogroup block

}  // namespace Kratos.
