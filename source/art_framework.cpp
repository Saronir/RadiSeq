#include "base_call.h"
#include "art_framework.h"
#include "random_generator.h"
#include "fileio.h"
#include "support_functions.h"
#include "fastafile_handler.h"

#include <algorithm>
#include <cmath>
#include <fstream>
#include <numeric>
#include <stdexcept>

std::vector<double> ART::read_pair_orientation_dist, ART::read_artifacts_rate_dist;
radiseq::quality::Sampler ART::quality_r1, ART::quality_r2;
int ART::read_length = 0, ART::GC_binSize = 10000;

namespace {
// Draw a 0-based weighted category; unlike the legacy helper, zero-mass
// categories cannot be selected at a CDF boundary.
std::size_t weighted_index(const std::vector<double>& weights, int thread) {
    const double sum = std::accumulate(weights.begin(), weights.end(), 0.0);
    double u = rng::rand_double(0.0, sum, thread);
    for (std::size_t i = 0; i < weights.size(); ++i) {
        if (u < weights[i])
            return i;
        u -= weights[i];
    }
    for (std::size_t i = weights.size(); i > 0; --i)
        if (weights[i - 1] > 0)
            return i - 1;
    return weights.size();
}

void validate_rate(double rate) {
    if (!std::isfinite(rate) || rate < 0 || rate > 1)
        throw std::runtime_error("Read error/artifact rate must be in [0,1]");
}
} // namespace

void ART::initiate_read_generation(int length, int bin, double non_fr, double artifacts) {
    if (length < 1 || bin < 1)
        throw std::runtime_error("Invalid read length or GC bin size");
    validate_rate(non_fr);
    validate_rate(artifacts);
    read_length = length;
    GC_binSize = bin;
    read_pair_orientation_dist = {1 - non_fr, non_fr * 2 / 3, non_fr / 3};
    read_artifacts_rate_dist = {artifacts, 1 - artifacts};
}

void ART::set_read_quality_distribution(const std::string& r1, const std::string& r2) {
    const auto method = radiseq::quality::selected_method();
    auto load = [method](const std::string& path) {
        QualityProfile profile;
        std::ifstream in(path);
        if (!in)
            throw std::runtime_error("Cannot open quality profile: " + path);
        make_quality_distribution(in, profile);
        if (profile.size() < static_cast<std::size_t>(read_length))
            throw std::runtime_error("Quality profile is shorter than requested read length: " + path);
        return radiseq::quality::Sampler(std::move(profile), method);
    };
    quality_r1 = load(r1);
    quality_r2 = r2.empty() ? radiseq::quality::Sampler{} : load(r2);
}

void ART::set_read_error_rates(double ins, double del) {
    validate_rate(ins);
    validate_rate(del);
    insertion_rate = ins;
    deletion_rate = del;
}

void ART::initialize_worker_storage(int threads) {
    if (threads < 1)
        throw std::runtime_error("Invalid ART worker count");
    indel_map_vec.assign(threads, {});
    read_seq_vec.assign(threads, {});
    templates.resize(threads);
    positions_vec.assign(threads, std::vector<int>(read_length));
}

long ART::sample_gc_start(const radiseq::SegmentContext& s, long last, int thread) {
    if (last < 0)
        return -1;
    if (s.gc_bins_bias.empty())
        return rng::rand_int(0L, last, thread);
    const auto last_bin = static_cast<std::size_t>(last / s.gc_bin_size);
    const double previous = last_bin ? s.cumulative_gc_bins_bias[last_bin - 1] : 0;
    const double total = previous + s.gc_bins_bias[last_bin] * (last % s.gc_bin_size + 1);
    if (total <= 0)
        return -1;
    const double u = rng::rand_double(0, total, thread);
    const auto end = s.cumulative_gc_bins_bias.begin() + last_bin + 1;
    const auto it = std::upper_bound(s.cumulative_gc_bins_bias.begin(), end, u);
    if (it == end)
        return -1;
    const long start = std::distance(s.cumulative_gc_bins_bias.begin(), it) * s.gc_bin_size;
    return rng::rand_int(start, std::min(last, start + s.gc_bin_size - 1), thread);
}

bool ART::allowed_start(const radiseq::SegmentContext& s, long position) {
    return position >= 0 && position <= s.valid_region &&
           (s.gc_bins_bias.empty() || s.gc_bins_bias[position / s.gc_bin_size] > 0);
}

long ART::sample_start(const radiseq::SegmentContext& s, long last, int thread) {
    if (s.cumulative_mda_bias.empty())
        return sample_gc_start(s, last, thread);
    const auto it = std::upper_bound(s.cumulative_mda_bias.begin(), s.cumulative_mda_bias.end(),
                                     rng::rand_double(0, s.cumulative_mda_bias.back(), thread));
    const auto site = static_cast<std::size_t>(std::distance(s.cumulative_mda_bias.begin(), it));
    if (site >= s.initial_mda_sites.size())
        return -1;
    const long begin = s.initial_mda_sites[site];
    if (begin > last)
        return sample_gc_start(s, last, thread);
    return rng::rand_int(begin, std::min(last, begin + std::min(12000L, last - begin)), thread);
}

int ART::make_indel_map(int thread, bool balanced) {
    auto& events = indel_map_vec[thread];
    events.clear();
    int ins = 0, del = 0;
    if (balanced) {
        ins = static_cast<int>(rng::binomial_distribution(insertion_rate, read_length, thread));
        del = static_cast<int>(
            rng::binomial_distribution(deletion_rate, std::min(ins, read_length - ins), thread));
    } else {
        del = static_cast<int>(rng::binomial_distribution(deletion_rate, read_length, thread));
        // Preserve the upgraded direct binomial sampling. The legacy rejection
        // loop cannot terminate when insertion=1 and deletions occur; bound it.
        if (insertion_rate > 0) {
            for (int i = 0; i < 100; ++i) {
                ins = static_cast<int>(rng::binomial_distribution(insertion_rate, read_length, thread));
                if (ins <= read_length - del)
                    break;
            }
            ins = std::min(ins, read_length - del);
        }
    }
    if (!ins && !del)
        return 0;
    // Select distinct positions without collision/retry loops.
    auto& positions = positions_vec[thread];
    std::iota(positions.begin(), positions.end(), 0);
    for (int i = 0; i < ins + del; ++i) {
        std::swap(positions[i], positions[rng::rand_int(i, read_length - 1, thread)]);
        events[positions[i]] = i < del ? '-' : "ACGT"[rng::rand_int(0, 3, thread)];
    }
    return ins - del;
}

void ART::TemplateBuffers::reverse_complement() {
    getReverseComplementarySeq(bases, reverse);
    bases.swap(reverse);
}

void ART::generate_chimeric_read(std::string& read, int thread) {
    const int size = static_cast<int>(read.size());
    const int length = rng::rand_int(size / 4, size * 3 / 4, thread);
    const int start = rng::rand_int(0, size - length, thread);
    std::string inverted;
    getReverseComplementarySeq(read.substr(start, length), inverted);
    read.replace(start, length, inverted);
}

void ART::read_maker(const std::string& templ, int thread) {
    auto& output = read_seq_vec[thread];
    const auto& events = indel_map_vec[thread];
    if (events.empty()) {
        output.assign(templ, 0, read_length);
        return;
    }
    output.clear();
    output.reserve(read_length);
    std::size_t source = 0;
    // Positions refer to pre-error alignment columns; deletions consume a
    // template base and insertions emit a base without consuming the template.
    for (int column = 0; column < read_length; ++column) {
        const auto event = events.find(column);
        if (event == events.end())
            output.push_back(templ[source++]);
        else if (event->second == '-')
            ++source;
        else
            output.push_back(event->second);
    }
    while (output.size() < static_cast<std::size_t>(read_length))
        output.push_back(templ[source++]);
}

// INDUCE-seq anchors reads at a DSB end rather than sampling a random start.
// Read through the P7 adapter when necessary; a short template produces a
// shorter read, never an out-of-bounds access. The WGS path is unchanged.
void ART::generate_induce_read(std::string fragment, const std::string& adapter, int thread) {
    int change = make_indel_map(thread, false);
    if (fragment.size() < static_cast<std::size_t>(read_length - change)) {
        for (char c : adapter)
            fragment.push_back(c == 'I' ? "ACGT"[rng::rand_int(0, 3, thread)] : c);
        if (fragment.size() < static_cast<std::size_t>(read_length - change))
            change = make_indel_map(thread, true);
    }
    if (fragment.size() >= static_cast<std::size_t>(read_length - change)) {
        read_maker(fragment, thread);
        return;
    }
    auto& out = read_seq_vec[thread];
    out.clear();
    out.reserve(read_length);
    const auto& events = indel_map_vec[thread];
    std::size_t src = 0;
    for (int col = 0; col < read_length; ++col) {
        auto e = events.find(col);
        if (e != events.end() && e->second != '-')
            out.push_back(e->second);
        else if (src < fragment.size()) {
            if (e == events.end())
                out.push_back(fragment[src]);
            ++src;
        } else
            break;
    }
    while (out.size() < static_cast<std::size_t>(read_length) && src < fragment.size())
        out.push_back(fragment[src++]);
}

bool ART::generate_read_with_indel(const radiseq::SegmentContext& s, int thread) {
    const long start = sample_start(s, s.valid_region, thread);
    if (!allowed_start(s, start))
        return false;
    int change = make_indel_map(thread, false);
    if (start + read_length - change > static_cast<long>(s.sequence.size()))
        change = make_indel_map(thread, true);
    auto& templ = templates[thread].bases;
    templ.assign(s.sequence, start, read_length - change);
    if (rng::rand_double(0, 1, thread) < read_artifacts_rate_dist[0])
        generate_chimeric_read(templ, thread);
    read_maker(templ, thread);
    return true;
}

bool ART::generate_paired_reads_with_indel(const radiseq::SegmentContext& s, ART& r1, ART& r2,
                                           int minFragSize, const std::vector<double>& fragment_cdf,
                                           int thread) {
    const long size = static_cast<long>(s.sequence.size());
    if (size < read_length || size < minFragSize || fragment_cdf.empty())
        return false;
    const auto last = std::min<std::size_t>(fragment_cdf.size() - 1, size - minFragSize);
    const double mass = fragment_cdf[last];
    if (!(mass > 0))
        return false;
    const auto end = fragment_cdf.begin() + last + 1;
    const auto it = std::upper_bound(fragment_cdf.begin(), end, rng::rand_double(0, mass, thread));
    if (it == end)
        return false;
    const long fragment =
        std::max<long>(read_length, minFragSize + std::distance(fragment_cdf.begin(), it));
    int change1 = r1.make_indel_map(thread, false), change2 = r2.make_indel_map(thread, false);
    if (read_length - change1 > fragment)
        change1 = r1.make_indel_map(thread, true);
    if (read_length - change2 > fragment)
        change2 = r2.make_indel_map(thread, true);
    const long start1 = sample_start(s, size - fragment, thread);
    if (!allowed_start(s, start1))
        return false;
    const long start2 = start1 + fragment - std::max(read_length, read_length - change2);
    if (!allowed_start(s, start2))
        return false;
    // Use the full nominal read span for the reverse mate, so the outer end
    // remains anchored even when an insertion shortens the consumed template.
    auto& t1 = r1.templates[thread].bases;
    auto& t2 = r2.templates[thread].bases;
    t1.assign(s.sequence, start1, std::max(read_length, read_length - change1));
    t2.assign(s.sequence, start2, std::max(read_length, read_length - change2));
    const auto orientation = weighted_index(read_pair_orientation_dist, thread);
    if (orientation == 0) {
        r2.templates[thread].reverse_complement();
        if (rng::rand_double(0, 1, thread) < read_artifacts_rate_dist[0])
            r1.generate_chimeric_read(t1, thread);
        if (rng::rand_double(0, 1, thread) < read_artifacts_rate_dist[0])
            r2.generate_chimeric_read(t2, thread);
    } else if (orientation == 1) {
        r1.templates[thread].reverse_complement();
    }
    // Other orientation remains FF, as in the supplied engine.
    r1.read_maker(t1, thread);
    r2.read_maker(t2, thread);
    return true;
}

void ART::get_read_quality(std::vector<short>& quality, int mate, int thread) {
    (mate == 1 ? quality_r1 : quality_r2).fill(quality, read_length, thread);
}

void ART::add_baseCall_error(std::vector<short>& quality, int thread) {
    static const radiseq::basecall::Probabilities probabilities;
    auto& gen = rng::local_mt[thread];
    auto& seq = read_seq_vec[thread];
    if (auto* bulk = gen.batch()) {
        radiseq::basecall::active().apply(seq, quality, probabilities, *bulk);
    } else {
        radiseq::basecall::scalar(seq, quality, probabilities, gen);
    }
}

const std::string* ART::get_final_read_sequence(int thread) {
    return &read_seq_vec[thread];
}
