#ifndef RADISEQ_READ_RNG_H
#define RADISEQ_READ_RNG_H
#include <algorithm>
#include <array>
#include <cstdint>
#include <random>
#include <variant>

namespace rng {
// MT19937-32 for read jobs, with one contiguous block of tempered words.
// Keep the standard engine's result type for standard-library distributions.
class alignas(64) BulkMT {
    using Word = std::uint32_t;
    static constexpr std::size_t n = std::mt19937::state_size;
    static constexpr std::size_t m = std::mt19937::shift_size;
    std::array<Word,n> state{}, words{};
    std::size_t cursor = n;

    void refill() {
        // Split at the wrap so each region has a constant displacement.
        auto twist = [](Word a, Word b, Word other) {
            const Word v = (a & 0x80000000u) | (b & 0x7fffffffu);
            return other ^ (v >> 1) ^ ((0u - (v & 1u)) & 0x9908b0dfu);
        };
        for (std::size_t i=0; i<n-m; ++i)
            state[i]=twist(state[i],state[i+1],state[i+m]);
        for (std::size_t i=n-m; i<n-1; ++i)
            state[i]=twist(state[i],state[i+1],state[i-(n-m)]);
        state[n-1]=twist(state[n-1],state[0],state[m-1]);
        // Independent iterations let the compiler vectorize all 624 words.
        for (std::size_t i=0; i<n; ++i) {
            Word x=state[i];
            x ^= x >> 11;
            x ^= (x << 7) & 0x9d2c5680u;
            x ^= (x << 15) & 0xefc60000u;
            words[i]=x ^ (x >> 18);
        }
        cursor=0;
    }
public:
    using result_type = std::mt19937::result_type;
    static constexpr result_type min() { return 0; }
    static constexpr result_type max() { return std::mt19937::max(); }
    explicit BulkMT(std::seed_seq& seed) {
        seed.generate(state.begin(),state.end());
        if (!(state[0] & 0x80000000u) &&
            std::all_of(state.begin()+1,state.end(),[](Word x){return x==0;}))
            state[0]=0x80000000u;
    }
    result_type operator()() {
        if (cursor==n) refill();
        return words[cursor++];
    }
    // Peeking never advances the logical stream. A view lasts until refill.
    const Word* peek(std::size_t count) {
        if (cursor==n) refill();
        return count <= n-cursor ? words.data()+cursor : nullptr;
    }
    void consume(std::size_t count) { cursor+=count; }
    bool operator==(const BulkMT& b) const {
        return cursor==b.cursor && state==b.state && words==b.words;
    }
};

// Initial worker seeds, allocation and coordinating draws stay on std::mt19937.
// The block/cell seed is the only transition to the bulk path.
class WorkerEngine {
    std::variant<std::mt19937,BulkMT> stream;
public:
    using result_type = std::mt19937::result_type;
    static constexpr result_type min() { return std::mt19937::min(); }
    static constexpr result_type max() { return std::mt19937::max(); }
    WorkerEngine() = default;
    WorkerEngine(const std::mt19937& engine) : stream(engine) {}
    void seed_read(std::seed_seq& seed, bool bulk) {
        if (bulk) stream.emplace<BulkMT>(seed);
        else stream.emplace<std::mt19937>(seed);
    }
    BulkMT* batch() { return std::get_if<BulkMT>(&stream); }
    result_type operator()() {
        if (auto* b=batch()) return (*b)();
        return std::get<std::mt19937>(stream)();
    }
    bool operator==(const WorkerEngine& b) const { return stream==b.stream; }
};
} // namespace rng
#endif
