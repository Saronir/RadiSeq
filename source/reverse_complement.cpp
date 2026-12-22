// With -march=native GCC may use AVX-512VL masks in the 256-bit kernel.
// Lower the file target before including intrinsic definitions. The 512-bit
// function below explicitly enables its required instruction sets.
#if defined(__AVX512F__) && !defined(__clang__)
#pragma GCC target("no-avx512f")
#endif

#include "reverse_complement.h"

#include <algorithm>
#include <cstdlib>
#include <stdexcept>
#include <string>

#if (defined(__x86_64__) || defined(__i386__)) && (defined(__GNUC__) || defined(__clang__)) &&         \
    !defined(RADISEQ_DISABLE_SIMD)
#include <immintrin.h>
#define RADISEQ_RC_X86
#endif

namespace radiseq::rc {
namespace {
template <bool Count> Counts scalar(const char* src, char* dst, std::size_t n) {
    Counts result;
    for (std::size_t i = 0; i < n; ++i) {
        const auto j = n - 1 - i;
        switch (src[i]) {
            case 'A': dst[j] = 'T'; break;
            case 'T': dst[j] = 'A'; break;
            case 'C':
                dst[j] = 'G';
                if constexpr (Count)
                    ++result.gc;
                break;
            case 'G':
                dst[j] = 'C';
                if constexpr (Count)
                    ++result.gc;
                break;
            default: dst[j] = 'N'; continue;
        }
        if constexpr (Count)
            ++result.known;
    }
    return result;
}

#ifdef RADISEQ_RC_X86
// Byte shuffles index by low nibble within 16-byte lanes. Compare the full
// byte with the expected input to reject lowercase, N, and all other bytes.
// 'A' cannot match any unused slot because its own index is 1.
alignas(16) constexpr char expected[16] = {'A', 'A', 'A', 'C', 'T', 'A', 'A', 'G',
                                           'A', 'A', 'A', 'A', 'A', 'A', 'A', 'A'};
alignas(16) constexpr char complement[16] = {'N', 'T', 'N', 'G', 'A', 'N', 'N', 'C',
                                             'N', 'N', 'N', 'N', 'N', 'N', 'N', 'N'};
alignas(16) constexpr char reverse_lane[16] = {15, 14, 13, 12, 11, 10, 9, 8, 7, 6, 5, 4, 3, 2, 1, 0};

__attribute__((target("sse2"))) static inline __m128i lane(const char* bytes) {
    return _mm_load_si128(reinterpret_cast<const __m128i*>(bytes));
}

// For non-multiples of the vector width, the last vector overlaps the
// preceding vector. Stores write identical bytes and stay inside the output.
// Ignore duplicate input lanes when counting. Short strings use scalar.
#ifndef RADISEQ_DISABLE_AVX2
template <bool Count>
__attribute__((target("avx2,popcnt,no-avx512f"))) Counts avx2(const char* src, char* dst,
                                                              std::size_t n) {
    constexpr std::size_t width = 32;
    if (n < width)
        return scalar<Count>(src, dst, n);
    const auto keys = _mm256_broadcastsi128_si256(lane(expected));
    const auto values = _mm256_broadcastsi128_si256(lane(complement));
    const auto order = _mm256_broadcastsi128_si256(lane(reverse_lane));
    Counts result;
    std::size_t i = 0, consumed = 0;
    for (;;) {
        const auto input = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(src + i));
        const auto valid = _mm256_cmpeq_epi8(input, _mm256_shuffle_epi8(keys, input));
        const auto bases =
            _mm256_blendv_epi8(_mm256_set1_epi8('N'), _mm256_shuffle_epi8(values, input), valid);
        // Reverse bytes within each 16-byte lane, then reverse lane order
        // when storing into the corresponding block at the far end of dst.
        const auto reversed_lanes = _mm256_shuffle_epi8(bases, order);
        _mm256_storeu_si256(reinterpret_cast<__m256i*>(dst + (n - width - i)),
                            _mm256_permute2x128_si256(reversed_lanes, reversed_lanes, 1));
        if constexpr (Count) {
            const unsigned uncounted_mask = ~0u << (consumed - i);
            const auto gc = _mm256_or_si256(_mm256_cmpeq_epi8(input, _mm256_set1_epi8('G')),
                                            _mm256_cmpeq_epi8(input, _mm256_set1_epi8('C')));
            result.known += __builtin_popcount(_mm256_movemask_epi8(valid) & uncounted_mask);
            result.gc += __builtin_popcount(_mm256_movemask_epi8(gc) & uncounted_mask);
        }
        consumed = i + width;
        if (consumed == n)
            return result;
        i = std::min(consumed, n - width);
    }
}
#endif

#ifndef RADISEQ_DISABLE_AVX512
template <bool Count>
__attribute__((target("avx512f,avx512bw,popcnt"))) Counts avx512(const char* src, char* dst,
                                                                 std::size_t n) {
    constexpr std::size_t width = 64;
    if (n < width)
        return scalar<Count>(src, dst, n);
    const auto keys = _mm512_broadcast_i32x4(lane(expected));
    const auto values = _mm512_broadcast_i32x4(lane(complement));
    const auto order = _mm512_broadcast_i32x4(lane(reverse_lane));
    Counts result;
    std::size_t i = 0, consumed = 0;
    for (;;) {
        const auto input = _mm512_loadu_si512(src + i);
        const auto valid = _mm512_cmpeq_epi8_mask(input, _mm512_shuffle_epi8(keys, input));
        const auto bases = _mm512_mask_shuffle_epi8(_mm512_set1_epi8('N'), valid, values, input);
        // Reverse bytes within each 16-byte lane, then reverse lane order
        // when storing into the corresponding block at the far end of dst.
        const auto reversed_lanes = _mm512_shuffle_epi8(bases, order);
        _mm512_storeu_si512(dst + (n - width - i), _mm512_shuffle_i32x4(reversed_lanes, reversed_lanes,
                                                                        _MM_SHUFFLE(0, 1, 2, 3)));
        if constexpr (Count) {
            const auto uncounted_mask = ~0ULL << (consumed - i);
            const auto gc = _mm512_cmpeq_epi8_mask(input, _mm512_set1_epi8('G')) |
                            _mm512_cmpeq_epi8_mask(input, _mm512_set1_epi8('C'));
            result.known += __builtin_popcountll(valid & uncounted_mask);
            result.gc += __builtin_popcountll(gc & uncounted_mask);
        }
        consumed = i + width;
        if (consumed == n)
            return result;
        i = std::min(consumed, n - width);
    }
}
#endif
#endif

const Kernel* lookup(std::string_view name) {
    static const Kernel basic{"scalar", scalar<false>, scalar<true>};
    if (name == "scalar")
        return &basic;
#ifdef RADISEQ_RC_X86
    if (!__builtin_cpu_supports("popcnt"))
        return nullptr;
#ifndef RADISEQ_DISABLE_AVX2
    static const Kernel k256{"avx2", avx2<false>, avx2<true>};
    if (name == "avx2" && __builtin_cpu_supports("avx2"))
        return &k256;
#endif
#ifndef RADISEQ_DISABLE_AVX512
    static const Kernel k512{"avx512", avx512<false>, avx512<true>};
    if (name == "avx512" && __builtin_cpu_supports("avx512f") && __builtin_cpu_supports("avx512bw"))
        return &k512;
#endif
#endif
    return nullptr;
}
} // namespace

bool available(std::string_view name) {
    return name == "auto" || lookup(name);
}

const Kernel& select(std::string_view name) {
    if (name == "auto") {
        // Prefer the higher end-to-end PE150 median. AVX-512 remains
        // selectable for host-specific measurements and longer sequences.
        if (const auto* k = lookup("avx2"))
            return *k;
        if (const auto* k = lookup("avx512"))
            return *k;
        return *lookup("scalar");
    }
    if (const auto* k = lookup(name))
        return *k;
    throw std::runtime_error("Unknown or unavailable RADISEQ_REVERSE_COMPLEMENT=" + std::string(name) +
                             " (choose auto, scalar, avx2 or avx512)");
}

const Kernel& active() {
    static const Kernel& chosen = []() -> const Kernel& {
        const auto* name = std::getenv("RADISEQ_REVERSE_COMPLEMENT");
        return select(name ? name : "auto");
    }();
    return chosen;
}
} // namespace radiseq::rc
