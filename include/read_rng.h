#ifndef RADISEQ_READ_RNG_H
#define RADISEQ_READ_RNG_H

#include <algorithm>
#include <array>
#include <cstdint>
#include <random>
#include <variant>

namespace rng {

// A read job needs the same word stream as std::mt19937, with the option
// to inspect several upcoming draws before deciding how many to consume.
class alignas(64) BulkMT {
    using Engine = std::mt19937;
    using Word = std::uint32_t;
    static constexpr std::size_t block_size = Engine::state_size;
    static constexpr std::size_t offset = Engine::shift_size;
    static constexpr Word upper_bit = 0x80000000u;

    std::array<Word, block_size> state{}; // input to the next twist
    std::array<Word, block_size> words{}; // tempered output for this block
    std::size_t cursor = block_size;      // start with a refill, as in std::mt19937

    static Word twist(Word current, Word next, Word other) {
        // Join the high bit of one word to the low 31 bits of its neighbor.
        // Unsigned subtraction turns an odd low bit into an all-ones mask.
        const Word joined = (current & upper_bit) | (next & ~upper_bit);
        const Word odd_mask = 0u - (joined & 1u);
        return other ^ (joined >> 1) ^ (odd_mask & Engine::xor_mask);
    }

    // MT19937 tempering. Each shift mixes bits from the previous step.
    // Use the standard engine's constants so the shifts and masks stay paired.
    static Word temper(Word x) {
        x ^= (x >> Engine::tempering_u) & Engine::tempering_d;
        x ^= (x << Engine::tempering_s) & Engine::tempering_b;
        x ^= (x << Engine::tempering_t) & Engine::tempering_c;
        return x ^ (x >> Engine::tempering_l);
    }

    void refill() {
        // Twist in place. After wrap, the recurrence uses words already
        // updated in this pass. The last pair also wraps the neighbor to 0.
        constexpr auto wrap = block_size - offset;
        for (std::size_t i = 0; i < wrap; ++i)
            state[i] = twist(state[i], state[i + 1], state[i + offset]);
        for (std::size_t i = wrap; i < block_size - 1; ++i)
            state[i] = twist(state[i], state[i + 1], state[i - wrap]);
        state.back() = twist(state.back(), state.front(), state[offset - 1]);

        // Keep this independent loop separate so the compiler can vectorize it.
        for (std::size_t i = 0; i < block_size; ++i)
            words[i] = temper(state[i]);
        cursor = 0;
    }

public:
    using result_type = Engine::result_type;
    static constexpr result_type min() { return Engine::min(); }
    static constexpr result_type max() { return Engine::max(); }

    explicit BulkMT(std::seed_seq& seed) {
        seed.generate(state.begin(), state.end());
        // Match the standard seed-sequence rule for an all-zero effective state.
        if (!(state.front() & upper_bit) &&
            std::all_of(state.begin() + 1, state.end(), [](Word x) { return x == 0; }))
            state.front() = upper_bit;
    }

    result_type operator()() {
        if (cursor == block_size)
            refill();
        return words[cursor++];
    }

    // A peek never skips the tail of a block. A null result asks the caller
    // to draw sequentially across the boundary. Views expire on refill.
    const Word* peek(std::size_t count) {
        if (cursor == block_size)
            refill();
        return count <= block_size - cursor ? words.data() + cursor : nullptr;
    }

    // Commit only the prefix known to agree with the scalar algorithm.
    void consume(std::size_t count) {
        cursor += count;
    }

    bool operator==(const BulkMT& other) const {
        return cursor == other.cursor && state == other.state && words == other.words;
    }
};

// Allocation and coordination always start with the standard engine.
// Switch to batched draws only when a read job receives its own seed.
class WorkerEngine {
    std::variant<std::mt19937, BulkMT> stream;

public:
    using result_type = std::mt19937::result_type;
    static constexpr result_type min() { return std::mt19937::min(); }
    static constexpr result_type max() { return std::mt19937::max(); }
    WorkerEngine() = default;
    WorkerEngine(const std::mt19937& engine) : stream(engine) {}

    void seed_read(std::seed_seq& seed, bool bulk) {
        if (bulk)
            stream.emplace<BulkMT>(seed);
        else
            stream.emplace<std::mt19937>(seed);
    }

    BulkMT* batch() { return std::get_if<BulkMT>(&stream); }
    result_type operator()() {
        if (auto* bulk = batch())
            return (*bulk)();
        return std::get<std::mt19937>(stream)();
    }

    bool operator==(const WorkerEngine& other) const { return stream == other.stream; }
};
} // namespace rng
#endif
