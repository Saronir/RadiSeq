#ifndef RADISEQ_FASTA_RECORD_VIEW_H
#define RADISEQ_FASTA_RECORD_VIEW_H
#include <cctype>
#include <cstddef>
#include <string>
#include <string_view>

namespace radiseq {
// FASTA syntax is ASCII; avoid a locale lookup for every base.
inline constexpr bool fasta_space(unsigned char c) {
    return c == 32 || (c >= 9 && c <= 13);
}

// Non-owning offsets into the mmap. Count bases before allocating an owned
// sequence. Match getNextChromSeq_MM(..., keep_empty=true), including embedded
// whitespace, empty records, and the first whitespace-delimited identifier.
struct FastaRecordView {
    std::string_view id;
    std::size_t begin = 0, end = 0, bases = 0;

    std::string materialize(const char* data) const {
        if (end - begin == bases)
            return std::string(data + begin, bases);
        std::string seq(bases, '\0');
        std::size_t j = 0;
        for (std::size_t i = begin; i < end; ++i)
            if (!fasta_space(static_cast<unsigned char>(data[i])))
                seq[j++] = data[i];
        return seq;
    }
};

inline bool next_fasta_record(const char* data, std::size_t size, std::size_t& pos,
                              FastaRecordView& out) {
    while (pos < size && data[pos] != '>' && data[pos] != '\0')
        ++pos;
    if (pos == size || data[pos] == '\0')
        return false;
    const auto header = ++pos;
    while (pos < size && data[pos] != '\n' && data[pos] != '\0')
        ++pos;
    auto stop = pos;
    while (stop > header && (data[stop - 1] == ' ' || data[stop - 1] == '\t' || data[stop - 1] == '\r'))
        --stop;
    auto token = header;
    while (token < stop && data[token] != ' ' && data[token] != '\t')
        ++token;
    out.id = {data + header, token - header};
    if (pos < size && data[pos] == '\n')
        ++pos;
    out.begin = pos;
    out.end = pos;
    out.bases = 0;
    // Fast path: a generated FASTA usually has one unwrapped sequence line.
    // The per-base pass counts non-whitespace, but materialization then needs
    // only a single contiguous copy (no geometric string growth).
    while (pos < size && data[pos] != '>' && data[pos] != '\0') {
        if (!fasta_space(static_cast<unsigned char>(data[pos]))) {
            if (!out.bases)
                out.begin = pos;
            ++out.bases;
            out.end = pos + 1;
        }
        ++pos;
    }
    return true;
}
} // namespace radiseq
#endif
