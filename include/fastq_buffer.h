#ifndef RADISEQ_FASTQ_BUFFER_H
#define RADISEQ_FASTQ_BUFFER_H
#include <algorithm>
#include <cstring>
#include <limits>
#include <stdexcept>
#include <string>
#include <string_view>
#include <vector>

namespace radiseq {
// A slot stays owned by one block until both writers have consumed it.
// Storage grows only when needed. Never submit unused capacity to a writer.
class FastqBuffer {
    std::string storage;
    std::size_t used = 0;

public:
    void reset(std::size_t estimate) {
        used = 0;
        if (storage.size() < estimate)
            storage.resize(estimate);
    }

    std::string_view view() const { return {storage.data(), used}; }

    // Transfer the entire allocation so the worker can reuse the old one.
    void replace_storage(std::string& replacement, std::size_t count) {
        if (count > replacement.size())
            throw std::length_error("Invalid FASTQ buffer length");
        storage.swap(replacement);
        used = count;
    }

    void append(std::string_view id, int mate, bool paired, std::string_view sequence,
                const std::vector<short>& quality) {
        // @, header newline, sequence newline, +, newline, final newline.
        const std::size_t fixed = paired ? 8 : 6;
        auto end = used;
        for (auto n : {fixed, id.size(), sequence.size(), quality.size()}) {
            if (n > storage.max_size() - end)
                throw std::length_error("FASTQ record too large");
            end += n;
        }
        if (end > storage.size()) {
            const auto extra = std::min(storage.size() / 2, storage.max_size() - storage.size());
            storage.resize(std::max(end, storage.size() + extra));
        }
        char* dst = storage.data() + used;
        *dst++ = '@';
        if (!id.empty())
            std::memcpy(dst, id.data(), id.size());
        dst += id.size();
        if (paired) {
            *dst++ = '/';
            *dst++ = static_cast<char>('0' + mate);
        }
        *dst++ = '\n';
        if (!sequence.empty())
            std::memcpy(dst, sequence.data(), sequence.size());
        dst += sequence.size();
        *dst++ = '\n';
        *dst++ = '+';
        *dst++ = '\n';
        for (std::size_t j = 0; j < quality.size(); ++j)
            dst[j] = static_cast<char>(quality[j] + 33);
        dst[quality.size()] = '\n';
        used = end;
    }
};

struct FastqPair {
    FastqBuffer r1, r2;
};
} // namespace radiseq
#endif
