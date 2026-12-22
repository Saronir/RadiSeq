#ifndef RADISEQ_FASTA_BYTES_H
#define RADISEQ_FASTA_BYTES_H
#include <array>
#include <cctype>

namespace radiseq {
// RadiSeq uses the C locale throughout a run. Index with unsigned bytes,
// including unusual whitespace in wrapped FASTA and non-ASCII input.
struct FastaByte {
    bool space, alpha;
    char upper;
};

inline const auto& fasta_bytes() {
    static const auto table = [] {
        std::array<FastaByte, 256> bytes{};
        for (int i = 0; i < 256; ++i)
            bytes[i] = {std::isspace(i) != 0, std::isalpha(i) != 0, static_cast<char>(std::toupper(i))};
        return bytes;
    }();
    return table;
}
} // namespace radiseq
#endif
