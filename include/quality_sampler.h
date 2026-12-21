#ifndef RADISEQ_QUALITY_SAMPLER_H
#define RADISEQ_QUALITY_SAMPLER_H

#include "quality_distribution.h"
#include <array>
#include <cstddef>
#include <vector>

#if (defined(__x86_64__) || defined(__i386__)) && (defined(__GNUC__) || defined(__clang__)) && !defined(RADISEQ_DISABLE_AVX2)
#define RADISEQ_AVX2_TARGET __attribute__((target("avx2")))
#include <immintrin.h>
#endif

namespace rng { class BulkMT; }
namespace radiseq::quality {
// The legacy uniform distribution is inclusive on [2,10000001].
inline constexpr unsigned outcomes = 10000000;
enum class Method { binary, avx2, alias, indexed, simd256, simd512 };
bool available(Method);
Method selected_method();
const char* method_name(Method);
bool have_avx2();

// Index the same inclusive CDF by the high bits of the zero-based draw.
// Each 4-byte entry handles up to two intervals. Denser buckets fall back
// to the full CDF, preserving even one-ticket outcomes.
struct IndexedRow {
    static constexpr unsigned width=1u<<16;
    static constexpr unsigned char search=255;
    struct Entry {
        unsigned short last;
        unsigned char first, second;
    };
    std::array<Entry,(outcomes+width-1)/width> entries;
    explicit IndexedRow(const QualityCdf&);
    unsigned short lookup(const QualityCdf&,unsigned draw) const;
    unsigned short sample(const QualityCdf& row,unsigned draw) const {
        const unsigned x=draw-2;
        const auto& e=entries[x/width];
        const auto score=(x%width <= e.last) ? e.first : e.second;
        return score==search ? lookup(row,draw) : score;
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
        const unsigned x = draw - 2;
        const auto& c = columns[x & (columns.size() - 1)];
        return (x >> shift) < c.cutoff ? c.primary : c.alternate;
    }
};

#ifdef RADISEQ_AVX2_TARGET
struct alignas(32) ThresholdBlock {
    ThresholdBlock(const QualityCdf&, std::size_t start);
    int keys[8];
    unsigned short scores[8];

    // Each row ends in the maximum draw. Chunks before it can have no hit.
    RADISEQ_AVX2_TARGET static inline unsigned short sample(const ThresholdBlock* b, unsigned draw) {
        const auto x = _mm256_set1_epi32(static_cast<int>(draw));
        for (;; ++b) {
            const auto keys = _mm256_load_si256(reinterpret_cast<const __m256i*>(b->keys));
            const auto below = _mm256_cmpgt_epi32(x, keys);
            const unsigned hits = 0xffu ^ static_cast<unsigned>(
                _mm256_movemask_ps(_mm256_castsi256_ps(below)));
            if (hits) return b->scores[__builtin_ctz(hits)];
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
    void scalar_group(short*,int,int,rng::BulkMT&) const;
#if defined(RADISEQ_AVX2_TARGET) && !defined(RADISEQ_DISABLE_SIMD)
    __attribute__((target("avx2,no-avx512f")))
    void fill256(short*,int,rng::BulkMT&) const;
    __attribute__((target("avx512f,avx512bw")))
    void fill512(short*,int,rng::BulkMT&) const;
#endif
#ifdef RADISEQ_AVX2_TARGET
    std::vector<ThresholdBlock> blocks;
    std::vector<std::size_t> offsets;
    RADISEQ_AVX2_TARGET void fill_avx2(std::vector<short>&, int, int) const;
#endif
public:
    Sampler() = default;
    Sampler(QualityProfile, Method);
    void fill(std::vector<short>&, int length, int thread) const;
};
} // namespace radiseq::quality
#endif
