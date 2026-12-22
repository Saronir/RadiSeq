#include "segment_context.h"
#include "support_functions.h"
#include <algorithm>
#include <numeric>
#include <random>
#include <stdexcept>
#include <limits>

namespace radiseq {
namespace {
std::size_t checked_add(std::size_t a, std::size_t b) {
    if (b > std::numeric_limits<std::size_t>::max() - a)
        throw std::runtime_error("Segment memory estimate overflow");
    return a + b;
}

std::size_t checked_mul(std::size_t a, std::size_t b) {
    if (a && b > std::numeric_limits<std::size_t>::max() / a)
        throw std::runtime_error("Segment memory estimate overflow");
    return a * b;
}

std::size_t gc_bins(std::size_t size, const SegmentBuildOptions& o) {
    if (o.gc_bin_size < 1)
        throw std::runtime_error("Invalid GC bin size");
    const auto bin = static_cast<std::size_t>(o.gc_bin_size);
    return GCBias::get_GCbias_slope() != 0 ? size / bin + (size % bin != 0) : 0;
}

std::size_t primer_count(const SegmentBuildOptions& o) {
    if (!o.use_mda || !o.requested_fragments || o.coverage_per_cell <= 0)
        return 0;
    if (!std::isfinite(o.coverage_per_cell))
        throw std::runtime_error("Invalid MDA coverage");
    const auto count = std::max<std::uint64_t>(
        1, o.coverage_per_cell > 1
               ? static_cast<std::uint64_t>(o.requested_fragments / o.coverage_per_cell)
               : o.requested_fragments);
    if (count > static_cast<std::uint64_t>(std::numeric_limits<long>::max()) ||
        count > std::numeric_limits<std::size_t>::max())
        throw std::runtime_error("Too many MDA primer sites");
    return static_cast<std::size_t>(count);
}

constexpr std::size_t bookkeeping = sizeof(SegmentContext) + 512;

std::size_t payload(std::size_t seq, std::size_t id, std::size_t g1, std::size_t g2, std::size_t m1,
                    std::size_t m2) {
    // Strings include the terminator; short strings are conservatively
    // charged at least 32 bytes. Accounting is not an allocator/RSS limit.
    auto n = checked_add(bookkeeping, std::max<std::size_t>(32, checked_add(seq, 1)));
    n = checked_add(n, std::max<std::size_t>(32, checked_add(id, 1)));
    n = checked_add(n, checked_mul(checked_add(g1, g2), sizeof(double)));
    n = checked_add(n, checked_mul(m1, sizeof(long)));
    return checked_add(n, checked_mul(m2, sizeof(double)));
}

double start_mass(const SegmentContext& s, long last) {
    if (s.gc_bins_bias.empty())
        return static_cast<double>(last) + 1;
    const auto b = static_cast<std::size_t>(last / s.gc_bin_size);
    return (b ? s.cumulative_gc_bins_bias[b - 1] : 0) + s.gc_bins_bias[b] * (last % s.gc_bin_size + 1);
}

long sample_gc(const SegmentContext& s, std::mt19937& gen) {
    const long last = s.valid_region;
    if (s.gc_bins_bias.empty())
        return std::uniform_int_distribution<long>(0, last)(gen);
    const double mass = start_mass(s, last);
    if (mass <= 0)
        return -1;
    const double u = std::uniform_real_distribution<double>(0, mass)(gen);
    const auto end = s.cumulative_gc_bins_bias.begin() + last / s.gc_bin_size + 1;
    const auto it = std::upper_bound(s.cumulative_gc_bins_bias.begin(), end, u);
    if (it == end)
        return -1;
    const long begin = std::distance(s.cumulative_gc_bins_bias.begin(), it) * s.gc_bin_size;
    return std::uniform_int_distribution<long>(begin, std::min(last, begin + s.gc_bin_size - 1))(gen);
}
} // namespace

std::size_t planned_segment_bytes(std::size_t size, std::size_t id, const SegmentBuildOptions& o) {
    const auto bins = gc_bins(size, o), primers = primer_count(o);
    return payload(size, id, bins, bins, primers, primers);
}

std::size_t owned_segment_bytes(const SegmentContext& c) {
    return payload(c.sequence.capacity(), c.chromosome_id.capacity(), c.gc_bins_bias.capacity(),
                   c.cumulative_gc_bins_bias.capacity(), c.initial_mda_sites.capacity(),
                   c.cumulative_mda_bias.capacity());
}

SegmentContextPtr build_segment_context(std::string id, std::string sequence,
                                        const SegmentBuildOptions& o) {
    if (o.read_length < 1 || o.gc_bin_size < 1 || o.minimum_fragment_length < 1)
        throw std::runtime_error("Invalid segment configuration");
    if (sequence.size() < static_cast<std::size_t>(o.read_length))
        return {};
    if (sequence.size() > static_cast<std::size_t>(std::numeric_limits<long>::max()))
        throw std::runtime_error("Segment exceeds supported length");
    auto s = std::make_shared<SegmentContext>();
    s->chromosome_id = std::move(id);
    s->sequence = std::move(sequence);
    s->read_length = o.read_length;
    s->gc_bin_size = o.gc_bin_size;
    const long size = static_cast<long>(s->sequence.size());
    s->valid_region = size - o.read_length;
    if (GCBias::get_GCbias_slope() != 0) {
        const auto bins = gc_bins(s->sequence.size(), o);
        s->gc_bins_bias.reserve(bins);
        s->cumulative_gc_bins_bias.reserve(bins);
        double cumulative = 0;
        for (long start = 0; start < size;) {
            const long end = start + std::min<long>(o.gc_bin_size, size - start);
            long gc = 0, known = 0;
            for (long i = start; i < end; ++i) {
                const char b = s->sequence[i];
                if (b == 'G' || b == 'C')
                    ++gc;
                if (b == 'A' || b == 'C' || b == 'G' || b == 'T')
                    ++known;
            }
            const double bias = known ? GCBias::get_GCbias(static_cast<double>(gc) / known) : 0;
            s->gc_bins_bias.push_back(bias);
            cumulative += bias * (end - start);
            s->cumulative_gc_bins_bias.push_back(cumulative);
            start = end;
        }
        const long last =
            size - std::min<long>(size, std::max(o.minimum_fragment_length, o.read_length));
        if (start_mass(*s, last) <= 0)
            return {};
    }
    if (o.use_mda) {
        if (!o.requested_fragments || o.coverage_per_cell <= 0)
            return {};
        const auto count = primer_count(o);
        std::seed_seq seed{
            static_cast<unsigned>(o.random_seed), static_cast<unsigned>(o.random_seed >> 32),
            static_cast<unsigned>(o.segment_index), static_cast<unsigned>(o.segment_index >> 32)};
        std::mt19937 gen(seed);
        s->initial_mda_sites.reserve(count);
        for (std::uint64_t i = 0; i < count; ++i) {
            const long site = sample_gc(*s, gen);
            if (site < 0)
                return {};
            s->initial_mda_sites.push_back(site);
        }
        std::sort(s->initial_mda_sites.begin(), s->initial_mda_sites.end());
        s->cumulative_mda_bias.assign(count, 0);
        const auto biased = std::uniform_int_distribution<std::uint64_t>(1, count)(gen);
        double remaining = 0.4;
        for (std::uint64_t i = 0; i < biased && remaining > 0; ++i) {
            const double bias = std::uniform_real_distribution<double>(0, remaining)(gen);
            s->cumulative_mda_bias[std::uniform_int_distribution<std::uint64_t>(0, count - 1)(gen)] +=
                bias;
            remaining -= bias;
        }
        for (auto& w : s->cumulative_mda_bias)
            w += (0.6 + remaining) / count;
        std::partial_sum(s->cumulative_mda_bias.begin(), s->cumulative_mda_bias.end(),
                         s->cumulative_mda_bias.begin());
    }
    return s;
}
} // namespace radiseq
