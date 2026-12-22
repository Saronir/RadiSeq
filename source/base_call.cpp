// Keep the AVX2 implementation independent of AVX-512VL in native GCC builds.
#if defined(__AVX512F__) && !defined(__clang__)
#pragma GCC target("no-avx512f")
#endif
#include "base_call.h"
#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <stdexcept>
#if (defined(__x86_64__) || defined(__i386__)) && (defined(__GNUC__) || defined(__clang__)) &&         \
    !defined(RADISEQ_DISABLE_SIMD)
#define RADISEQ_CALL_X86
#include <immintrin.h>
#endif

namespace radiseq::basecall {
Probabilities::Probabilities() {
    constexpr double word_range = 0x1p32;
    constexpr double sign_bit = 0x1p31;
    for (unsigned q = 0; q < p.size(); ++q) {
        p[q] = std::pow(10.0, -static_cast<double>(q) / 10.0);
        // Bias uint32 values into signed order for AVX2 comparisons. Q0
        // must always reach the exact decision, including an all-ones word.
        const auto bound = std::min(word_range - 1, std::floor(p[q] * word_range));
        limit[q] = static_cast<int>(bound - sign_bit);
    }
}

namespace {
#ifdef RADISEQ_CALL_X86
// The C++ standard does not fix the mapping from engine words to doubles.
// Only enable lookahead for the two-word, low-then-high implementation.
// Reject unfamiliar libraries, draw counts and word order before simulation.
bool compatible() {
#if defined(__GLIBCXX__) || defined(_LIBCPP_VERSION)
    struct Probe {
        using result_type = rng::BulkMT::result_type;

        static constexpr result_type min() { return 0; }

        static constexpr result_type max() { return 0xffffffffu; }

        unsigned calls = 0;

        result_type operator()() { return calls++ ? 0x40000000u : 0x80000000u; }
    } gen;

    const double value = std::uniform_real_distribution<double>(0, 1)(gen);
    return gen.calls == 2 && value == 0.25 + 0x1p-33;
#else
    return false;
#endif
}

// A draw whose high word is strictly above floor(p*2^32) cannot be
// below p. The comparison is conservative. Replay the first possible
// substitution (including equality) or N with the original distributions.
// Subsequent lanes are speculative and never advance the stream.
#ifndef RADISEQ_DISABLE_AVX2
__attribute__((target("avx2,no-avx512f"))) void avx2(std::string& sequence, std::vector<short>& quality,
                                                     const Probabilities& probs, rng::BulkMT& gen) {
    std::size_t i = 0;
    const auto bias = _mm256_set1_epi32(INT32_MIN);
    while (sequence.size() - i >= 8) {
        const auto* words = gen.peek(16);
        if (words) {
            // One double uses two engine words. Gather the odd (high) words,
            // correcting the lane-local shuffle order before comparing them.
            const auto first_half = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(words));
            const auto second_half = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(words + 8));
            const auto odd_words =
                _mm256_shuffle_ps(_mm256_castsi256_ps(first_half), _mm256_castsi256_ps(second_half),
                                  _MM_SHUFFLE(3, 1, 3, 1));
            const auto high_words =
                _mm256_permute4x64_epi64(_mm256_castps_si256(odd_words), _MM_SHUFFLE(3, 1, 2, 0));
            const auto quality_indices = _mm256_cvtepu16_epi32(
                _mm_loadu_si128(reinterpret_cast<const __m128i*>(quality.data() + i)));
            const auto limits = _mm256_i32gather_epi32(probs.limit.data(), quality_indices, 4);
            const auto safe = _mm256_cmpgt_epi32(_mm256_xor_si256(high_words, bias), limits);
            const auto bases = _mm_loadl_epi64(reinterpret_cast<const __m128i*>(sequence.data() + i));
            const unsigned unknown_mask = _mm_movemask_epi8(_mm_cmpeq_epi8(bases, _mm_set1_epi8('N')));
            const unsigned stop_mask =
                unknown_mask | (0xffu ^ _mm256_movemask_ps(_mm256_castsi256_ps(safe)));
            // N consumes no draw and a substitution may consume extras.
            // Commit two words per known-safe base, then let one() decide.
            const unsigned safe_prefix = stop_mask ? __builtin_ctz(stop_mask) : 8;
            i += safe_prefix;
            gen.consume(2 * safe_prefix);
            if (!stop_mask)
                continue;
        }
        // Also handles an incomplete lookahead at an MT block boundary.
        one(sequence[i], quality[i], probs, gen);
        ++i;
    }
    for (; i < sequence.size(); ++i)
        one(sequence[i], quality[i], probs, gen);
}
#endif

#ifndef RADISEQ_DISABLE_AVX512
__attribute__((target("avx512f,avx512bw"))) void avx512(std::string& sequence,
                                                        std::vector<short>& quality,
                                                        const Probabilities& probs, rng::BulkMT& gen) {
    std::size_t i = 0;
    const auto odd_words = _mm512_setr_epi32(1, 3, 5, 7, 9, 11, 13, 15, 17, 19, 21, 23, 25, 27, 29, 31);
    const auto bias = _mm512_set1_epi32(INT32_MIN);
    while (sequence.size() - i >= 16) {
        const auto* words = gen.peek(32);
        if (words) {
            const auto high_words = _mm512_permutex2var_epi32(_mm512_loadu_si512(words), odd_words,
                                                              _mm512_loadu_si512(words + 16));
            const auto quality_indices = _mm512_cvtepu16_epi32(
                _mm256_loadu_si256(reinterpret_cast<const __m256i*>(quality.data() + i)));
            const auto limits = _mm512_i32gather_epi32(quality_indices, probs.limit.data(), 4);
            const auto bases = _mm_loadu_si128(reinterpret_cast<const __m128i*>(sequence.data() + i));
            const unsigned unknown_mask = _mm_movemask_epi8(_mm_cmpeq_epi8(bases, _mm_set1_epi8('N')));
            const unsigned stop_mask =
                unknown_mask | _mm512_cmple_epi32_mask(_mm512_xor_si512(high_words, bias), limits);
            // N consumes no draw and a substitution may consume extras.
            // Commit two words per known-safe base, then let one() decide.
            const unsigned safe_prefix = stop_mask ? __builtin_ctz(stop_mask) : 16;
            i += safe_prefix;
            gen.consume(2 * safe_prefix);
            if (!stop_mask)
                continue;
        }
        // Also handles an incomplete lookahead at an MT block boundary.
        one(sequence[i], quality[i], probs, gen);
        ++i;
    }
    for (; i < sequence.size(); ++i)
        one(sequence[i], quality[i], probs, gen);
}
#endif
#endif

const Method* lookup(std::string_view name) {
    static const Method legacy{"scalar", nullptr};
    static const Method bulk{"bulk", scalar<rng::BulkMT>};
    if (name == "scalar")
        return &legacy;
    if (name == "bulk")
        return &bulk;
#ifdef RADISEQ_CALL_X86
    if (!compatible())
        return nullptr;
#ifndef RADISEQ_DISABLE_AVX2
    static const Method m256{"avx2", avx2};
    if (name == "avx2" && __builtin_cpu_supports("avx2"))
        return &m256;
#endif
#ifndef RADISEQ_DISABLE_AVX512
    static const Method m512{"avx512", avx512};
    if (name == "avx512" && __builtin_cpu_supports("avx512f") && __builtin_cpu_supports("avx512bw"))
        return &m512;
#endif
#endif
    return nullptr;
}
} // namespace

bool available(std::string_view name) {
    return name == "auto" || lookup(name);
}

const Method& select(std::string_view name) {
    if (name == "auto") {
        if (auto* k = lookup("avx2"))
            return *k;
        return *lookup("bulk");
    }
    if (auto* k = lookup(name))
        return *k;
    throw std::runtime_error("Unknown or unavailable RADISEQ_BASE_CALL=" + std::string(name) +
                             " (choose auto, scalar, bulk, avx2 or avx512)");
}

const Method& active() {
    static const auto& method = []() -> const Method& {
        const auto* name = std::getenv("RADISEQ_BASE_CALL");
        return select(name ? name : "auto");
    }();
    return method;
}
} // namespace radiseq::basecall
