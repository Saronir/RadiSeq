#ifndef RADISEQ_QUALITY_SAMPLER_H
#define RADISEQ_QUALITY_SAMPLER_H

#include "quality_distribution.h"
#include <array>
#include <cstddef>
#include <vector>

#if (defined(__x86_64__) || defined(__i386__)) && (defined(__GNUC__) || defined(__clang__)) &&         \
    !defined(RADISEQ_DISABLE_AVX2)
#define RADISEQ_AVX2_TARGET __attribute__((target("avx2")))
#include <immintrin.h>
#endif

namespace rng {
class BulkMT;
}

namespace radiseq::quality {
// Binary search defines the draw-to-score mapping. Indexed and SIMD
// lookups preserve it. Alias preserves the score probabilities only.
enum class Method { binary, avx2, alias, indexed, simd256, simd512 };
bool available(Method);
Method selected_method();
const char* method_name(Method);
bool have_avx2();

// Index the same inclusive CDF by the high bits of the zero-based draw.
// Each 4-byte entry handles up to two intervals. Denser buckets fall back
// to the full CDF, preserving even one-ticket outcomes.
struct IndexedRow {
    static constexpr unsigned width = 1u << 16;
    static constexpr unsigned bucket_count = (outcomes + width - 1) / width;
    static constexpr unsigned char search = 255; // outside the supported Phred range [0, 79]

    struct Entry {
        unsigned short last;
        unsigned char first, second;
    };

    std::array<Entry, bucket_count> entries;
    explicit IndexedRow(const QualityCdf&);
    unsigned short lookup(const QualityCdf&, unsigned draw) const;

    unsigned short sample(const QualityCdf& row, unsigned draw) const {
        const unsigned ticket = draw - first_draw;
        const auto& bucket = entries[ticket / width];
        const auto score = ticket % width <= bucket.last ? bucket.first : bucket.second;
        return score == search ? lookup(row, draw) : score;
    }
};

struct AliasRow {
    struct Column {
        unsigned cutoff;
        unsigned short primary, alternate;
    };

    std::vector<Column> columns;
    unsigned shift = 0;

    explicit AliasRow(const QualityCdf&);

    unsigned short sample(unsigned draw) const {
        const unsigned x = draw - first_draw;
        const auto& c = columns[x & (columns.size() - 1)];
        return (x >> shift) < c.cutoff ? c.primary : c.alternate;
    }
};

#ifdef RADISEQ_AVX2_TARGET
struct alignas(32) ThresholdBlock {
    ThresholdBlock(const QualityCdf&, std::size_t start);
    int keys[8];
    unsigned short scores[8];

    // Scalar equivalent: return the score of the first key >= draw.
    // The constructor repeats the final key to fill the last block. That key
    // is last_draw, so a valid draw always finds a lane before leaving the row.
    RADISEQ_AVX2_TARGET static inline unsigned short sample(const ThresholdBlock* block,
                                                            unsigned draw) {
        const auto draws = _mm256_set1_epi32(static_cast<int>(draw));
        for (;; ++block) {
            const auto thresholds = _mm256_load_si256(reinterpret_cast<const __m256i*>(block->keys));
            // Both values fit in signed 32 bits. Equality belongs to this score.
            const auto too_small = _mm256_cmpgt_epi32(draws, thresholds);

            // Reinterpret the bits without converting to floats. Movemask puts
            // lane 0 in bit 0. Invert just the eight comparison bits.
            const auto skipped =
                static_cast<unsigned>(_mm256_movemask_ps(_mm256_castsi256_ps(too_small)));
            const unsigned matches = skipped ^ 0xffu;
            if (matches) {
                // Count trailing zeros only for a nonzero mask.
                const unsigned first_match = __builtin_ctz(matches);
                return block->scores[first_match];
            }
        }
    }
};
#endif

class Sampler {
    Method method_ = Method::binary;
    QualityProfile cdf;
    std::vector<AliasRow> aliases;
    std::vector<IndexedRow> index;
    // One flat array of actual int objects for cross-cycle gathers.
    std::vector<int> packed;
    void scalar_group(short* dst, int begin, int count, rng::BulkMT& gen) const;
#if defined(RADISEQ_AVX2_TARGET) && !defined(RADISEQ_DISABLE_SIMD)
    __attribute__((target("avx2,no-avx512f"))) void fill256(short* dst, int length,
                                                            rng::BulkMT& gen) const;
    __attribute__((target("avx512f,avx512bw"))) void fill512(short* dst, int length,
                                                             rng::BulkMT& gen) const;
#endif
#ifdef RADISEQ_AVX2_TARGET
    std::vector<ThresholdBlock> blocks;
    std::vector<std::size_t> offsets;
    RADISEQ_AVX2_TARGET void fill_avx2(std::vector<short>& quality, int length, int thread) const;
#endif
public:
    Sampler() = default;
    Sampler(QualityProfile, Method);
    void fill(std::vector<short>& quality, int length, int thread) const;
};
} // namespace radiseq::quality
#endif
