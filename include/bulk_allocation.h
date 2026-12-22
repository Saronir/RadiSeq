#ifndef RADISEQ_BULK_ALLOCATION_H
#define RADISEQ_BULK_ALLOCATION_H
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <random>
#include <stdexcept>
#include <unordered_map>
#include <vector>

namespace radiseq {
using FragmentCount = std::int64_t;
using BulkAllocation = std::unordered_map<std::size_t, FragmentCount>;

// Given N independent categorical draws with weights w, conditional binomial
// draws yield the same multinomial law: X_i ~ Binomial(remaining, w_i/suffix_i).
// Suffix sums avoid cancellation from subtracting many large earlier weights.
// FASTA weights use alternating header/sequence entries; keys are 1-based.
template <class Generator>
inline std::vector<BulkAllocation>
allocate_bulk_fragments(const std::vector<std::vector<double>>& weights, FragmentCount total,
                        int nominal_cells, Generator& gen) {
    if (weights.empty() || nominal_cells <= 0 || total < 0)
        throw std::runtime_error("Invalid bulk allocation inputs");
    std::vector<BulkAllocation> allocations(weights.size());
    std::vector<std::size_t> eligible;
    for (std::size_t c = 0; c < weights.size(); ++c) {
        if (weights[c].size() % 2)
            throw std::runtime_error("Invalid bulk FASTA weight layout");
        bool positive = false;
        for (std::size_t j = 1; j < weights[c].size(); j += 2) {
            const double w = weights[c][j];
            if (!std::isfinite(w) || w < 0)
                throw std::runtime_error("Invalid bulk segment weight");
            positive |= w > 0;
        }
        if (positive)
            eligible.push_back(c);
    }
    if (total && eligible.empty())
        throw std::runtime_error("No eligible bulk segments");

    // Preserve the historical random cell/chunk sampling law. Accumulate
    // per-cell fragment totals first; sums of independent multinomials with
    // the same weights are multinomial. Exact old seeded streams differ.
    std::vector<FragmentCount> cell_totals(weights.size(), 0);
    const auto max_chunk = std::max<FragmentCount>(1, total / nominal_cells);
    auto remaining = total;
    while (remaining > 0) {
        const auto c =
            eligible[std::uniform_int_distribution<std::size_t>(0, eligible.size() - 1)(gen)];
        const auto chunk =
            std::uniform_int_distribution<FragmentCount>(1, std::min(remaining, max_chunk))(gen);
        cell_totals[c] += chunk;
        remaining -= chunk;
    }
    for (const auto c : eligible) {
        auto n = cell_totals[c];
        if (!n)
            continue;
        const auto records = weights[c].size() / 2;
        // Normalize by the maximum first to avoid overflow even when the
        // input weights are unnormalized and close to DBL_MAX.
        double scale = 0;
        for (std::size_t i = 0; i < records; ++i)
            scale = std::max(scale, weights[c][2 * i + 1]);
        std::vector<long double> suffix(records + 1, 0);
        for (std::size_t i = records; i > 0; --i)
            suffix[i - 1] = suffix[i] + static_cast<long double>(weights[c][2 * i - 1]) / scale;
        for (std::size_t i = 0; i < records && n > 0; ++i) {
            const auto w = static_cast<long double>(weights[c][2 * i + 1]) / scale;
            if (w <= 0)
                continue;
            const auto probability = static_cast<double>(std::min(1.0L, w / suffix[i]));
            // Last positive cell record receives the exact residual.
            const auto k = suffix[i + 1] == 0 || probability >= 1
                               ? n
                               : std::binomial_distribution<FragmentCount>(n, probability)(gen);
            if (k < 0 || k > n)
                throw std::runtime_error("Invalid multinomial draw");
            if (k)
                allocations[c].emplace(i + 1, k);
            n -= k;
        }
        if (n)
            throw std::runtime_error("Bulk multinomial allocation lost fragments");
    }
    return allocations;
}
} // namespace radiseq
#endif
