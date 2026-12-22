#ifndef RADISEQ_FASTQ_GZIP_H
#define RADISEQ_FASTQ_GZIP_H

#include "fastq_buffer.h"
#include <zlib.h>

namespace radiseq {
// One private compressor per worker. Hand the completed bytes to the slot
// before publishing it. No stream state is shared across blocks or mates.
class GzipMembers {
    z_stream stream{};
    std::string scratch;

public:
    explicit GzipMembers(int level) {
        if (deflateInit2(&stream, level, Z_DEFLATED, MAX_WBITS + 16, 8, Z_DEFAULT_STRATEGY) != Z_OK)
            throw std::runtime_error("Cannot initialize FASTQ gzip compressor");
    }

    GzipMembers(const GzipMembers&) = delete;
    GzipMembers& operator=(const GzipMembers&) = delete;

    ~GzipMembers() { deflateEnd(&stream); }

    void encode(FastqBuffer& block) {
        auto input = block.view();
        std::size_t used = 0;
        // Bound each zlib call well below its 32-bit input/output limits.
        // Ordinary jobs fit in a single member. Empty input also gets a
        // complete header, DEFLATE stream, CRC and length.
        do {
            const auto n = static_cast<uInt>(std::min<std::size_t>(input.size(), 1U << 28));
            if (deflateReset(&stream) != Z_OK)
                throw std::runtime_error("Cannot reset FASTQ gzip compressor");
            const auto bound = deflateBound(&stream, n);
            if (bound > scratch.max_size() - used || bound > std::numeric_limits<uInt>::max())
                throw std::length_error("Compressed FASTQ block too large");
            if (scratch.size() < used + bound)
                scratch.resize(used + bound);
            stream.next_in = reinterpret_cast<Bytef*>(const_cast<char*>(input.data()));
            stream.avail_in = n;
            stream.next_out = reinterpret_cast<Bytef*>(scratch.data() + used);
            stream.avail_out = static_cast<uInt>(bound);
            if (deflate(&stream, Z_FINISH) != Z_STREAM_END || stream.avail_in != 0)
                throw std::runtime_error("FASTQ gzip compression failed");
            used += bound - stream.avail_out;
            input.remove_prefix(n);
        } while (!input.empty());
        block.replace_storage(scratch, used);
    }
};
} // namespace radiseq
#endif
