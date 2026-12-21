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

namespace radiseq::quality {
// The legacy uniform distribution is inclusive on [2,10000001].
inline constexpr unsigned outcomes = 10000000;
enum class Method { binary, avx2, alias };
Method selected_method();
const char* method_name(Method);
bool have_avx2();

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
