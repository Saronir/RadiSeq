#pragma once
#include <cstddef>
#include <cstring>

namespace radiseq {
// Independent comparisons let the compiler vectorize the reduction.
inline bool fasta_letters(const char* data, std::size_t length) {
    unsigned char invalid = 0;
    for (std::size_t j = 0; j < length; ++j) {
        const unsigned folded = static_cast<unsigned char>(data[j]) | 32u;
        invalid |= static_cast<unsigned char>(folded - 'a' > 25u);
    }
    return !invalid;
}

inline std::size_t fasta_letter_run(const char* data, std::size_t available) {
    const auto* newline = static_cast<const char*>(std::memchr(data, '\n', available));
    const std::size_t length = newline ? static_cast<std::size_t>(newline - data) : available;
    return fasta_letters(data, length) ? length : 0;
}
} // namespace radiseq
