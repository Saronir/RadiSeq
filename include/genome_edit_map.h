#ifndef RADISEQ_GENOME_EDIT_MAP_H
#define RADISEQ_GENOME_EDIT_MAP_H

#include <algorithm>
#include <cstddef>
#include <cstring>
#include <limits>
#include <memory>
#include <ostream>
#include <stdexcept>
#include <string>
#include <string_view>
#include <unordered_map>
#include <vector>
#include <utility>

namespace radiseq {

// Ordered, oriented slices of immutable backing storage. Reference slices
// borrow the run's read-only template mapping; inserted literals own their
// storage. Splitting or exchanging pieces never copies reference bases.
class EditSequence {
    struct Piece {
        std::string_view bases;
        std::shared_ptr<const std::string> literal;
        bool reversed = false;
    };

    std::vector<Piece> pieces_;
    std::size_t length_ = 0;

    void append(Piece p) {
        if (p.bases.empty())
            return;
        if (p.bases.size() > std::numeric_limits<std::size_t>::max() - length_)
            throw std::overflow_error("Edit sequence length overflow");
        length_ += p.bases.size();
        pieces_.push_back(std::move(p));
    }

    void append(const EditSequence& seq) {
        for (const auto& piece : seq.pieces_)
            append(piece);
    }

public:
    EditSequence() = default;
    EditSequence(const EditSequence&) = default;
    EditSequence& operator=(const EditSequence&) = default;

    EditSequence(EditSequence&& other) noexcept
        : pieces_(std::move(other.pieces_)), length_(other.length_) {
        other.pieces_.clear();
        other.length_ = 0;
    }

    EditSequence& operator=(EditSequence&& other) noexcept {
        if (this != &other) {
            pieces_ = std::move(other.pieces_);
            length_ = other.length_;
            other.pieces_.clear();
            other.length_ = 0;
        }
        return *this;
    }

    explicit EditSequence(std::string value) {
        auto owner = std::make_shared<const std::string>(std::move(value));
        append(Piece{*owner, owner, false});
    }

    static EditSequence reference(std::string_view bases) {
        EditSequence seq;
        seq.append(Piece{bases, {}, false});
        return seq;
    }

    std::size_t size() const noexcept { return length_; }

    std::size_t piece_count() const noexcept { return pieces_.size(); }

    EditSequence slice(std::size_t pos, std::size_t n = std::string::npos) const {
        if (pos > length_)
            throw std::out_of_range("Edit sequence slice");
        n = std::min(n, length_ - pos);
        EditSequence result;
        for (const auto& piece : pieces_) {
            if (!n)
                break;
            const auto len = piece.bases.size();
            if (pos >= len) {
                pos -= len;
                continue;
            }
            const auto take = std::min(n, len - pos);
            const auto start = piece.reversed ? len - pos - take : pos;
            result.append(Piece{piece.bases.substr(start, take), piece.literal, piece.reversed});
            n -= take;
            pos = 0;
        }
        return result;
    }

    // Build a masked interval directly from an immutable sequence. SDD
    // calls this on a single reference piece, so it is linear in #masks.
    EditSequence masked_slice(std::size_t pos, std::size_t n,
                              const std::vector<std::size_t>& sorted_masks,
                              std::size_t& next_mask) const {
        if (pos > length_ || n > length_ - pos)
            throw std::out_of_range("Masked slice");
        const auto end = pos + n;
        EditSequence result;
        static const EditSequence unknown(std::string("N"));
        auto cursor = pos;
        while (next_mask < sorted_masks.size() && sorted_masks[next_mask] < end) {
            const auto mask = sorted_masks[next_mask++];
            if (mask < cursor)
                throw std::invalid_argument("Invalid/duplicate SDD mask coordinate");
            result.append(slice(cursor, mask - cursor));
            result.append(unknown);
            cursor = mask + 1;
        }
        result.append(slice(cursor, end - cursor));
        return result;
    }

    void reverse() {
        std::reverse(pieces_.begin(), pieces_.end());
        for (auto& p : pieces_)
            p.reversed = !p.reversed;
    }

    void replace(std::size_t pos, std::size_t n, const EditSequence& replacement) {
        if (pos > length_ || n > length_ - pos)
            throw std::out_of_range("Edit sequence replacement");
        auto result = slice(0, pos);
        result.append(replacement);
        result.append(slice(pos + n));
        *this = std::move(result);
    }

    void erase(std::size_t pos, std::size_t n) { replace(pos, n, EditSequence{}); }

    void insert(std::size_t pos, const std::string& literal) { replace(pos, 0, EditSequence(literal)); }

    std::string materialize() const {
        std::string result(length_, '\0');
        std::size_t offset = 0;
        for (const auto& piece : pieces_) {
            if (piece.reversed)
                std::reverse_copy(piece.bases.begin(), piece.bases.end(), result.begin() + offset);
            else
                std::memcpy(result.data() + offset, piece.bases.data(), piece.bases.size());
            offset += piece.bases.size();
        }
        return result;
    }

    double gc_fraction() const {
        std::size_t gc = 0, known = 0;
        // Orientation does not affect these counts.
        for (const auto& piece : pieces_)
            for (char base : piece.bases) {
                if (base == 'C' || base == 'G') {
                    ++gc;
                    ++known;
                } else if (base == 'A' || base == 'T')
                    ++known;
            }
        return known ? static_cast<double>(gc) / known : 0.0;
    }

    void write(std::ostream& out) const {
        // Bounded buffer even when writing a reversed chromosome.
        char buffer[65536];
        for (const auto& piece : pieces_) {
            if (!piece.reversed)
                out.write(piece.bases.data(), piece.bases.size());
            else
                for (std::size_t left = piece.bases.size(); left;) {
                    const auto n = std::min(left, sizeof(buffer));
                    std::reverse_copy(piece.bases.begin() + left - n, piece.bases.begin() + left,
                                      buffer);
                    out.write(buffer, n);
                    left -= n;
                }
        }
    }
};

struct GenomeRecord {
    std::string id;
    EditSequence sequence;
};

using GenomeRecords = std::vector<GenomeRecord>;
using GenomeRegistry = std::unordered_map<std::string, GenomeRecords>;

// RadiSeq's generated template uses one unwrapped line per record, with
// trailing padding. Index it once (no chromosome strings or padding scan).
inline GenomeRecords index_reference_template(const char* data, std::size_t size) {
    GenomeRecords records;
    std::size_t pos = 0;
    while (pos < size && data[pos] == '>') {
        const auto newline = [&](std::size_t start) {
            const auto* end = static_cast<const char*>(std::memchr(data + start, '\n', size - start));
            if (!end)
                throw std::runtime_error("Malformed reference template");
            return static_cast<std::size_t>(end - data);
        };
        const auto header_end = newline(pos);
        const auto begin = header_end + 1;
        const auto end = newline(begin);
        records.push_back({std::string(data + pos + 1, header_end - pos - 1),
                           EditSequence::reference({data + begin, end - begin})});
        pos = end + 1;
    }
    if (records.empty() || records.size() % 2)
        throw std::runtime_error("Invalid reference template strand count");
    if (pos < size && data[pos] != ' ' && data[pos] != '\0')
        throw std::runtime_error("Unexpected reference template data");
    return records;
}
} // namespace radiseq
#endif
