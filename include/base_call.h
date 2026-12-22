#ifndef RADISEQ_BASE_CALL_H
#define RADISEQ_BASE_CALL_H
#include "read_rng.h"
#include <array>
#include <string>
#include <string_view>
#include <vector>

namespace radiseq::basecall {
struct Probabilities {
    std::array<double, 80> p{};
    std::array<int, 80> limit{};
    Probabilities();
};

using Apply = void (*)(std::string&, std::vector<short>&, const Probabilities&, rng::BulkMT&);

struct Method {
    const char* name;
    Apply apply; // null uses std::mt19937 and the legacy scalar loop
};

bool available(std::string_view);
const Method& select(std::string_view);
const Method& active();

template <class Generator>
inline void one(char& base, short& q, const Probabilities& probs, Generator& gen) {
    if (base == 'N') {
        q = 1;
        return;
    }
    if (std::uniform_real_distribution<double>(0, 1)(gen) < probs.p[q]) {
        char alt;
        do {
            alt = "ACGT"[std::uniform_int_distribution<int>(0, 3)(gen)];
        } while (alt == base);
        base = alt;
    }
}

template <class Generator>
inline void scalar(std::string& sequence, std::vector<short>& q, const Probabilities& probs,
                   Generator& gen) {
    for (std::size_t i = 0; i < sequence.size(); ++i)
        one(sequence[i], q[i], probs, gen);
}
} // namespace radiseq::basecall
#endif
