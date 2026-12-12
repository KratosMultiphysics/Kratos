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

// System includes
#include <fstream>
#include <memory>
#include <vector>

// External includes
#include "zlib.h"

// Project includes
#include "input_output/zlib_file_stream.h"
#include "input_output/logger.h"

namespace Kratos
{
namespace
{
constexpr std::size_t ZlibChunkSize = 256 * 1024;
} // namespace

ZlibFileStream::ZlibFileStream(
    const std::filesystem::path& rFileName,
    const std::ios_base::openmode Mode
    ) : std::stringstream(std::ios::in | std::ios::out),
        mFileName(std::filesystem::absolute(rFileName))
{
    KRATOS_TRY

    const bool append = Mode & std::ios::app;
    const bool write = append || (Mode & std::ios::out);

    if (!write || (append && std::filesystem::exists(mFileName) && !std::filesystem::is_empty(mFileName))) {
        Decompress();
    }

    if (write) {
        // Open the file already now, so an invalid path fails here and not in the destructor
        std::ofstream file(mFileName, std::ios::binary | (append ? std::ios::app : std::ios::trunc));
        KRATOS_ERROR_IF_NOT(file.is_open()) << "Error opening compressed file : " << mFileName << std::endl;
        mWriteOnClose = true;
    }

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

ZlibFileStream::~ZlibFileStream()
{
    if (mWriteOnClose) {
        try {
            Compress();
        } catch (const std::exception& rException) {
            KRATOS_WARNING("ZlibFileStream") << "Could not write " << mFileName << "\n" << rException.what() << std::endl;
        }
    }
}

/***********************************************************************************/
/***********************************************************************************/

void ZlibFileStream::Decompress()
{
    std::ifstream file(mFileName, std::ios::binary);
    KRATOS_ERROR_IF_NOT(file.is_open()) << "Error opening compressed file : " << mFileName << std::endl;

    z_stream zlib_stream{};
    KRATOS_ERROR_IF_NOT(inflateInit(&zlib_stream) == Z_OK) << "Zlib initialization failed" << std::endl;
    const std::unique_ptr<z_stream, decltype(&inflateEnd)> p_guard(&zlib_stream, &inflateEnd);

    std::vector<char> input(ZlibChunkSize);
    std::vector<char> output(ZlibChunkSize);

    int status = Z_OK;
    while (status != Z_STREAM_END) {
        file.read(input.data(), input.size());
        zlib_stream.next_in = reinterpret_cast<Bytef*>(input.data());
        zlib_stream.avail_in = static_cast<uInt>(file.gcount());
        KRATOS_ERROR_IF(zlib_stream.avail_in == 0) << "Truncated or empty compressed file : " << mFileName << std::endl;

        // Consume the whole input chunk
        do {
            zlib_stream.next_out = reinterpret_cast<Bytef*>(output.data());
            zlib_stream.avail_out = static_cast<uInt>(output.size());
            status = inflate(&zlib_stream, Z_NO_FLUSH);
            // Z_BUF_ERROR only means that more input is required
            KRATOS_ERROR_IF(status != Z_OK && status != Z_STREAM_END && status != Z_BUF_ERROR)
                << "Zlib decompression failed for file " << mFileName << " [ ZLib error code = " << status << " ]" << std::endl;
            this->write(output.data(), output.size() - zlib_stream.avail_out);
        } while (zlib_stream.avail_out == 0 && status != Z_STREAM_END);
    }
}

/***********************************************************************************/
/***********************************************************************************/

void ZlibFileStream::Compress()
{
    std::ofstream file(mFileName, std::ios::binary | std::ios::trunc);
    KRATOS_ERROR_IF_NOT(file.is_open()) << "Error opening compressed file : " << mFileName << std::endl;

    z_stream zlib_stream{};
    KRATOS_ERROR_IF_NOT(deflateInit(&zlib_stream, Z_DEFAULT_COMPRESSION) == Z_OK) << "Zlib initialization failed" << std::endl;
    const std::unique_ptr<z_stream, decltype(&deflateEnd)> p_guard(&zlib_stream, &deflateEnd);

    std::vector<char> input(ZlibChunkSize);
    std::vector<char> output(ZlibChunkSize);

    // Reading directly from the buffer, as the state flags of the stream are irrelevant here
    std::streambuf& r_buffer = *this->rdbuf();
    r_buffer.pubseekpos(0, std::ios::in);

    int flush = Z_NO_FLUSH;
    while (flush != Z_FINISH) {
        const std::streamsize size = r_buffer.sgetn(input.data(), input.size());
        zlib_stream.next_in = reinterpret_cast<Bytef*>(input.data());
        zlib_stream.avail_in = static_cast<uInt>(size);
        flush = size < static_cast<std::streamsize>(input.size()) ? Z_FINISH : Z_NO_FLUSH;

        do {
            zlib_stream.next_out = reinterpret_cast<Bytef*>(output.data());
            zlib_stream.avail_out = static_cast<uInt>(output.size());
            const int status = deflate(&zlib_stream, flush);
            KRATOS_ERROR_IF(status == Z_STREAM_ERROR) << "Zlib compression failed for file " << mFileName << std::endl;
            file.write(output.data(), output.size() - zlib_stream.avail_out);
        } while (zlib_stream.avail_out == 0);
    }

    file.close();
    KRATOS_ERROR_IF(file.fail()) << "Error writing compressed file : " << mFileName << std::endl;
}

}  // namespace Kratos.
