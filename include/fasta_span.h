#pragma once
#include <cstddef>
#include <cstring>

namespace radiseq {
// Inspect at most one line fragment in the supplied buffer. A nonzero
// result means every byte is an ASCII letter, with no whitespace to strip.
// The independent comparisons let the compiler vectorize this reduction.
inline std::size_t fasta_letter_run(const char* data, std::size_t available) {
    const auto* newline = static_cast<const char*>(std::memchr(data, '\n', available));
    const std::size_t length = newline ? static_cast<std::size_t>(newline-data) : available;
    unsigned char invalid = 0;
    for(std::size_t j=0;j<length;++j) {
        const unsigned folded = static_cast<unsigned char>(data[j]) | 32u;
        invalid |= static_cast<unsigned char>(folded - 'a' > 25u);
    }
    return invalid ? 0 : length;
}
}
