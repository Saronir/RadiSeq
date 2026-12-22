#include "base_call.h"
// INDUCE-seq scientific model ported from KildeaLab/RadiSeq
// a1a7cfcce632ef1973bc143bc118b1be573a246e (upstream revision).
// DSB ends, blunting, fragmentation, retention, and SSB filtering follow the
// upstream model; shared SDD coordinate, RNG, reference and ART plumbing is new.
#include "induce_seq.h"
#include "run_integrity.h"
#include "summary_report.h"
#include "art_framework.h"
#include "fileio.h"
#include "fasta_record_view.h"
#include "genome_edit_map.h"
#include "random_generator.h"
#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <limits>
#include <map>
#include <numeric>
#include <sstream>
#include <stdexcept>
#include <sys/mman.h>
#include <unistd.h>
#include <zlib.h>

namespace radiseq {
namespace {
namespace fs = std::filesystem;

constexpr std::array<char, 256> normalized_bases() {
    std::array<char, 256> result{};
    for (std::size_t i = 0; i < result.size(); ++i)
        result[i] = fasta_space(static_cast<unsigned char>(i)) ? 0 : 'N';
    for (char c : std::array<char, 4>{'A', 'C', 'G', 'T'}) {
        result[c] = c;
        result[c + 32] = c;
    }
    return result;
}

constexpr auto normalized_base = normalized_bases();

struct Mapping {
    char* data = nullptr;
    std::size_t size = 0;

    explicit Mapping(const std::string& p) {
        data = generateInputFileMemoryMap(p, size);
        if (!data || data == MAP_FAILED || !size)
            throw std::runtime_error("Cannot map INDUCE-seq reference: " + p);
    }

    ~Mapping() {
        if (data && data != MAP_FAILED && size)
            munmap(data, size);
    }

    Mapping(const Mapping&) = delete;
};

struct Ref {
    std::unique_ptr<Mapping> mapping;
    GenomeRecords records;
    std::vector<long> ends{0};
    std::string path;

    void add_length(long len) {
        if (len < 1 || len > std::numeric_limits<long>::max() - ends.back())
            throw std::runtime_error("Invalid INDUCE-seq chromosome length");
        ends.push_back(ends.back() + len);
    }

    // Cache layout deliberately compatible with upstream: >ID length\nBASES\n.
    // Build one forward-only shared mapping, no batch of full chromosome copies.
    void build(const std::string& src, const std::string& dest, int count, int order) {
        Mapping raw(src);
        std::vector<FastaRecordView> haploid;
        std::size_t pos = 0;
        FastaRecordView view;
        const auto needed = static_cast<std::size_t>(order ? (count - 2) / 2 + 2 : count);
        while (haploid.size() < needed && next_fasta_record(raw.data, raw.size, pos, view)) {
            if (!view.bases)
                throw std::runtime_error("Empty reference chromosome");
            haploid.push_back(view);
        }
        if (haploid.size() != needed)
            throw std::runtime_error("Not enough reference chromosomes for INDUCE-seq SDD mapping");
        std::vector<std::pair<std::size_t, std::string>> layout;
        auto autos = order ? (count - 2) / 2 : std::max(0, count - 2);
        if (order == 1)
            for (int i = 0; i < autos; ++i)
                for (int copy = 1; copy <= 2; ++copy)
                    layout.emplace_back(i,
                                        "chr" + std::to_string(i + 1) + "_copy" + std::to_string(copy));
        else if (order == 2)
            for (int copy = 1; copy <= 2; ++copy)
                for (int i = 0; i < autos; ++i)
                    layout.emplace_back(i,
                                        "chr" + std::to_string(i + 1) + "_copy" + std::to_string(copy));
        else
            for (int i = 0; i < autos; ++i)
                layout.emplace_back(i, "chr" + std::to_string(i + 1));
        for (std::size_t i = autos; i < needed; ++i)
            layout.emplace_back(i, "chrXY_" + std::to_string(needed - i));
        if (layout.size() != static_cast<std::size_t>(count))
            throw std::runtime_error("Invalid INDUCE-seq chromosome layout");
        // Write in the destination directory; publish only after closing, and
        // never overwrite another process's previously-created cache.
        std::string part = dest + ".part.XXXXXX";
        std::vector<char> tmp(part.begin(), part.end());
        tmp.push_back(0);
        const int fd = mkstemp(tmp.data());
        if (fd < 0)
            throw std::runtime_error("Cannot create INDUCE-seq reference cache: " + dest);
        close(fd);
        part = tmp.data();

        struct Cleanup {
            std::string p;

            ~Cleanup() {
                std::error_code ec;
                fs::remove(p, ec);
            }
        } cleanup{part};

        std::ofstream out(part, std::ios::binary | std::ios::trunc);
        if (!out)
            throw std::runtime_error("Cannot open reference cache");
        // Stream the immutable input, strip wrapping and normalize unknown bases.
        char buf[65536];
        for (const auto& [idx, id] : layout) {
            check_interrupted();
            const auto& r = haploid[idx];
            out << '>' << id << ' ' << r.bases << '\n';
            std::size_t used = 0, emitted = 0;
            for (std::size_t j = r.begin; j < r.end; ++j) {
                const char c = normalized_base[static_cast<unsigned char>(raw.data[j])];
                if (!c)
                    continue;
                buf[used++] = c;
                ++emitted;
                if (used == sizeof(buf)) {
                    out.write(buf, used);
                    used = 0;
                }
            }
            if (emitted != r.bases)
                throw std::runtime_error("Reference changed while building cache");
            out.write(buf, used);
            out << '\n';
            if (!out)
                throw std::runtime_error("INDUCE-seq cache write failed");
        }
        out.close();
        if (!out)
            throw std::runtime_error("INDUCE-seq cache close failed");
        if (::link(part.c_str(), dest.c_str()) != 0)
            throw std::runtime_error("Cannot publish INDUCE-seq cache: " + dest);
    }

    Ref(NGSParameters& p, NGSsdd& s, const std::string& temp) {
        const auto& c = p.get_induce_config();
        if (!c.generate_reads) {
            ends = *s.get_chrom_end_loc();
            path = "SDD coordinates (read generation disabled)";
            return;
        }
        path = c.cache_path.empty() ? temp + "/genome_spaceless.fa" : c.cache_path;
        if (c.cache_path.empty() && fs::exists(path))
            throw std::runtime_error("Stale temporary INDUCE-seq cache; use a fresh output directory");
        const auto sidecar = path + ".radiseq.json";
        Json identity;
        const bool have_source = fs::is_regular_file(*p.get_reference_genome());
        if (have_source)
            identity = reference_identity(*p.get_reference_genome(), s.get_num_chrom(),
                                          s.get_chrom_mapping(), 2, !p.exact_reference_lengths());
        if (!fs::exists(path)) {
            if (!have_source)
                throw std::runtime_error("Cannot build INDUCE-seq cache without reference FASTA");
            if (fs::exists(sidecar))
                throw std::runtime_error("Orphaned INDUCE-seq cache manifest; use a fresh cache path");
            // Cache and sidecar are independently published without replacement.
            // A crash between them leaves an unbound cache which is rejected.
            build(*p.get_reference_genome(), path, s.get_num_chrom(), s.get_chrom_mapping());
            try {
                if (!c.cache_path.empty()) {
                    sync_regular_file(path);
                    publish_json_exclusive(sidecar, {{"schema_version", 1},
                                                     {"reference_identity", identity},
                                                     {"cache_sha256", sha256_file(path)}});
                }
            } catch (...) {
                std::error_code ec;
                fs::remove(path, ec);
                throw;
            }
        } else {
            std::ifstream meta(sidecar);
            if (!meta)
                throw std::runtime_error("Unbound INDUCE-seq cache: missing reference manifest; "
                                         "rebuild with a new cache path");
            Json j;
            meta >> j;
            if (j.at("schema_version") != 1 || j.at("cache_sha256") != sha256_file(path))
                throw std::runtime_error("INDUCE-seq cache checksum mismatch");
            const auto recorded = j.at("reference_identity");
            if (have_source && recorded != identity)
                throw std::runtime_error("INDUCE-seq cache reference identity mismatch");
            if (!have_source)
                std::cerr << "WARNING: INDUCE-seq source FASTA unavailable; using checksum-verified "
                             "bound cache only\n";
            identity = recorded;
        }
        if (identity.at("mapping") != s.get_chrom_mapping() ||
            identity.at("unpaired_chromosomes") != (s.get_chrom_mapping() ? 2 : 0))
            throw std::runtime_error("INDUCE-seq cache layout mismatch");
        const auto expected = reference_lengths(identity);
        validate_reference_lengths(*s.get_chrom_size_bp(), expected,
                                   p.get_max_acceptable_seq_length_difference(),
                                   p.exact_reference_lengths());
        p.set_reference_identity(identity.dump());
        mapping = std::make_unique<Mapping>(path);
        std::size_t pos = 0;
        while (pos < mapping->size && mapping->data[pos] == '>') {
            const char* begin = mapping->data + pos;
            auto* lf = static_cast<const char*>(std::memchr(begin, '\n', mapping->size - pos));
            if (!lf)
                throw std::runtime_error("Malformed INDUCE-seq reference cache header");
            std::istringstream h(std::string(begin + 1, lf));
            std::string id, extra;
            long len = 0;
            if (!(h >> id >> len) || h >> extra || len < 1)
                throw std::runtime_error("Malformed INDUCE-seq reference cache length");
            auto offset = static_cast<std::size_t>(lf - mapping->data) + 1;
            if (static_cast<std::size_t>(len) >= mapping->size - offset ||
                mapping->data[offset + len] != '\n')
                throw std::runtime_error("Truncated or malformed INDUCE-seq reference cache");
            const std::string_view bases(mapping->data + offset, static_cast<std::size_t>(len));
            // Validate each cached record's layout/alphabet; a cache is immutable and intentionally
            // authoritative.
            if (!std::all_of(bases.begin(), bases.end(), [](unsigned char c) {
                    return normalized_base[c] == c &&
                           (c == 'N' || c == 'A' || c == 'C' || c == 'G' || c == 'T');
                }))
                throw std::runtime_error("Invalid bases in INDUCE-seq reference cache");
            records.push_back({id, EditSequence::reference(bases)});
            add_length(len);
            pos = offset + len + 1;
        }
        if (records.size() != static_cast<std::size_t>(s.get_num_chrom()))
            throw std::runtime_error("INDUCE-seq reference/SDD chromosome count mismatch");
        while (pos < mapping->size) {
            if (mapping->data[pos] != ' ' && mapping->data[pos] != '\0' && mapping->data[pos] != '\n')
                throw std::runtime_error("Unexpected data in INDUCE-seq reference cache");
            ++pos;
        }
        if (expected.size() != records.size())
            throw std::runtime_error("INDUCE-seq cache identity chromosome count mismatch");
        for (std::size_t i = 0; i < records.size(); ++i)
            if (records[i].sequence.size() != static_cast<std::size_t>(expected[i]))
                throw std::runtime_error("INDUCE-seq cache identity chromosome length mismatch");
        std::cout << "INDUCE-seq shared forward reference: " << records.size() << " chromosome copies, "
                  << ends.back() << " bp\n";
    }
};

std::map<long, double> read_retention(const std::string& path) {
    std::ifstream in(path);
    if (!in)
        throw std::runtime_error("Cannot read INDUCE-seq retention: " + path);
    std::map<long, double> result;
    std::string line;
    bool first = true;
    while (std::getline(in, line)) {
        if (!line.empty() && line.back() == '\r')
            line.pop_back();
        if (line.empty() || line.front() == '#')
            continue;
        if (first && line == "bp,probability") {
            first = false;
            continue;
        }
        first = false;
        std::replace(line.begin(), line.end(), ',', ' ');
        std::istringstream s(line);
        long len;
        double prob;
        std::string extra;
        if (!(s >> len >> prob) || s >> extra || len < 1 || !std::isfinite(prob) || prob < 0 ||
            prob > 1 || !result.emplace(len, prob).second)
            throw std::runtime_error("Invalid INDUCE-seq retention row: " + line);
    }
    if (result.empty())
        throw std::runtime_error("Empty INDUCE-seq retention distribution");
    return result;
}

struct Model {
    NGSParameters& parameter;
    const InduceSeqConfig& config;
    const Ref& ref;
    int min_length;
    std::vector<double> cdf;
    std::map<long, double> retention;
    ART read1;

    Model(NGSParameters& p, const Ref& r, std::size_t slots)
        : parameter(p), config(p.get_induce_config()), ref(r) {
        auto dist = readFragmentSizeDist(&config.fragment_path);
        min_length = dist.first;
        cdf = std::move(dist.second);
        if (min_length < 1 || cdf.empty() ||
            cdf.size() > static_cast<std::size_t>(std::numeric_limits<int>::max() - min_length))
            throw std::runtime_error("Invalid INDUCE-seq fragment distribution");
        std::partial_sum(cdf.begin(), cdf.end(), cdf.begin());
        if (!(cdf.back() > 0) || !std::isfinite(cdf.back()))
            throw std::runtime_error("Invalid INDUCE-seq fragment mass");
        retention = read_retention(config.probability_path);
        if (config.generate_reads) {
            ART::initiate_read_generation(p.get_read_length(), std::max(1, p.get_GC_binSize()), 0, 0);
            ART::set_read_quality_distribution(*p.get_r1_quality_profile(), "");
            read1.set_read_error_rates(p.get_insertion_error_rate_read1(),
                                       p.get_deletion_error_rate_read1());
            read1.initialize_worker_storage(static_cast<int>(slots));
        }
    }

    int fragment(int slot) const {
        const auto u = rng::rand_double(0.0, cdf.back(), slot);
        const auto i = std::upper_bound(cdf.begin(), cdf.end(), u);
        if (i == cdf.end())
            throw std::runtime_error("INDUCE-seq fragment CDF exhausted");
        return min_length + static_cast<int>(i - cdf.begin());
    }
};

// Locations are one-based along the concatenated genome. Chromosome
// indices are zero-based. A left fragment runs from start down to end.
struct Break {
    long strand1, strand2, chromosome;
    bool same_cluster;
};

struct Blunt {
    long left, right, chromosome;
    long left_strand1, left_strand2;
    long right_strand1, right_strand2;
};

struct Fragment {
    long start, end, chromosome;
    long strand1, strand2;
};

struct CellResult {
    std::size_t dsbs = 0, captured = 0, reads = 0, short_reads = 0, ignored = 0;
};

struct Cell {
    Model& model;
    const InduceSeqConfig& config;
    const std::vector<long>& chrom_end_loc;
    int slot;
    // SDD group order: strand-1 breaks, strand-1 bases, strand-2 bases, strand-2 breaks.
    std::array<std::vector<long>, 4> sites;
    std::vector<Break> dsb_locations;
    std::vector<Blunt> dsb_blunted_ends;
    std::vector<Fragment> dsb_fragments_left, dsb_fragments_right;
    CellResult result;

    Cell(Model& m, int worker, const SddDamageSet& damage)
        : model(m), config(m.config), chrom_end_loc(m.ref.ends), slot(worker) {
        for (std::size_t group = 0; group < damage.size(); ++group)
            for (const auto& [chr, pos] : damage[group]) {
                if (chr + 1 >= chrom_end_loc.size() || pos < 1 ||
                    pos > static_cast<std::size_t>(chrom_end_loc[chr + 1] - chrom_end_loc[chr]))
                    throw std::runtime_error(
                        "SDD damage coordinate outside INDUCE-seq reference chromosome");
                if ((group == 0 || group == 3) &&
                    pos == static_cast<std::size_t>(chrom_end_loc[chr + 1] - chrom_end_loc[chr])) {
                    ++result.ignored;
                    continue;
                }
                sites[group].push_back(chrom_end_loc[chr] + static_cast<long>(pos));
            }
    }

    void find_DSBs() {
        // Same monotonic opposite-strand pairing as upstream, with clusters
        // reset at chromosome boundaries and no terminal/between-chromosome bond.
        const auto& a = sites[0];
        const auto& b = sites[3];
        std::size_t i = 0, j = 0;
        bool previous = false;
        long prev_chr = -1;
        const auto chr = [&](long pos) {
            return static_cast<long>(
                std::lower_bound(chrom_end_loc.begin() + 1, chrom_end_loc.end(), pos) -
                chrom_end_loc.begin() - 1);
        };
        while (i < a.size() && j < b.size()) {
            const auto ca = chr(a[i]), cb = chr(b[j]);
            const long diff = a[i] - b[j];
            if (ca == cb && std::abs(diff) <= config.dsb_threshold) {
                dsb_locations.push_back({a[i], b[j], ca, previous && prev_chr == ca});
                previous = true;
                prev_chr = ca;
                if (i + 1 < a.size() && j + 1 < b.size()) {
                    if (a[i + 1] - b[j] < b[j + 1] - a[i])
                        ++i;
                    else
                        ++j;
                } else if (i + 1 < a.size())
                    ++i;
                else
                    ++j;
            } else {
                previous = false;
                if (diff > 0)
                    ++j;
                else
                    ++i;
            }
        }
    }

    void load_blunted_ends() {
        Blunt ends{};
        for (std::size_t i = 0; i < dsb_locations.size(); ++i) {
            const auto& hit = dsb_locations[i];
            // The first pair supplies the left edge, the last the right.
            // The right fragment begins one base after the strand-1 cut.
            if (!hit.same_cluster) {
                ends.left = hit.strand2;
                ends.left_strand1 = hit.strand1;
                ends.left_strand2 = hit.strand2;
            }
            if (i + 1 == dsb_locations.size() || !dsb_locations[i + 1].same_cluster) {
                ends.right = hit.strand1 + 1;
                ends.chromosome = hit.chromosome;
                ends.right_strand1 = hit.strand1;
                ends.right_strand2 = hit.strand2;
                dsb_blunted_ends.push_back(ends);
            }
        }
        result.dsbs = dsb_blunted_ends.size();
    }

    void load_dsb_fragments();

    void filter_fragments() {
        // Keep upstream flat-then-size draw order on left then right.
        auto flat = [&](const Fragment&) {
            return rng::rand_double(0., 1., slot) >= config.keep_probability;
        };
        for (auto* v : {&dsb_fragments_left, &dsb_fragments_right})
            v->erase(std::remove_if(v->begin(), v->end(), flat), v->end());
        auto remove = [&](const Fragment& f) {
            const auto len = std::abs(f.start - f.end) + 1;
            auto it = model.retention.lower_bound(len);
            if (it == model.retention.end())
                it = std::prev(it);
            return rng::rand_double(0., 1., slot) >= it->second;
        };
        for (auto* v : {&dsb_fragments_left, &dsb_fragments_right})
            v->erase(std::remove_if(v->begin(), v->end(), remove), v->end());
        if (config.remove_strands_with_ssbs) {
            auto left = [&](const Fragment& f) {
                auto it = std::lower_bound(sites[0].begin(), sites[0].end(), f.end);
                return it != sites[0].end() && *it < f.strand1;
            };
            auto right = [&](const Fragment& f) {
                auto it = std::lower_bound(sites[3].begin(), sites[3].end(), f.start);
                if (it != sites[3].end() && *it <= f.strand2)
                    it = std::upper_bound(it, sites[3].end(), f.strand2);
                return it != sites[3].end() && *it < f.end;
            };
            auto& a = dsb_fragments_left;
            auto& b = dsb_fragments_right;
            a.erase(std::remove_if(a.begin(), a.end(), left), a.end());
            b.erase(std::remove_if(b.begin(), b.end(), right), b.end());
        }
        result.captured = dsb_fragments_left.size() + dsb_fragments_right.size();
    }

    std::string read_prefix(const Fragment& f, bool left) const {
        // Materialize only the portion ART can consume (at most 2*read length).
        const long max_bases = 2L * model.parameter.get_read_length();
        const long lo = left ? std::max(f.end, f.start - max_bases + 1) : f.start,
                   hi = left ? f.start : std::min(f.end, f.start + max_bases - 1);
        auto seq = model.ref.records.at(f.chromosome)
                       .sequence
                       .slice(static_cast<std::size_t>(lo - chrom_end_loc.at(f.chromosome) - 1),
                              static_cast<std::size_t>(hi - lo + 1))
                       .materialize();
        const auto& bp = sites[left ? 1 : 2];
        for (auto i = std::lower_bound(bp.begin(), bp.end(), lo); i != bp.end() && *i <= hi; ++i)
            seq.at(*i - lo) = 'N';
        if (left) {
            std::reverse(seq.begin(), seq.end());
            for (char& c : seq) {
                switch (c) {
                    case 'A': c = 'T'; break;
                    case 'T': c = 'A'; break;
                    case 'C': c = 'G'; break;
                    case 'G': c = 'C'; break;
                    default: c = 'N';
                }
            }
        }
        return seq;
    }

    CellResult run(std::size_t cell);
};

void Cell::load_dsb_fragments() {
    dsb_fragments_left.clear();
    dsb_fragments_right.clear();

    // State carried over from the previous dsb's right fragment, so the current dsb's left fragment
    // can be checked against it for overlap. previous_chrom_idx starts at -1 (never a valid chrom
    // index) so the very first dsb is never mistakenly treated as overlapping with a "previous"
    // fragment.
    long previous_right_start = 0;
    long previous_right_end = 0;
    int previous_chrom_idx = -1;
    long previous_right_dsb_strand1 =
        0; // The right-causing dsb's strand1/strand2 locations for the previous blunted end,
    long previous_right_dsb_strand2 = 0;
    bool previous_right_appended = false;

    // Set by the right-fragment check below when dsb i's right fragment runs into dsb i+1's left
    // blunted end, so that dsb i+1's left fragment is skipped entirely on the next loop iteration.
    bool skip_left_fragment = false;

    size_t i = 0;
    while (i < dsb_blunted_ends.size()) {
        const Blunt& dsb_blunted_end = dsb_blunted_ends[i];
        int chrom_idx = dsb_blunted_end.chromosome;
        long left_dsb_strand1 = dsb_blunted_end.left_strand1;
        long left_dsb_strand2 = dsb_blunted_end.left_strand2;
        long right_dsb_strand1 = dsb_blunted_end.right_strand1;
        long right_dsb_strand2 = dsb_blunted_end.right_strand2;

        bool skip_this_left_fragment = skip_left_fragment;
        skip_left_fragment = false;

        int fragment_length = model.fragment(slot) - config.p5_length;
        if (fragment_length > 1 && !skip_this_left_fragment) {
            long left_start = dsb_blunted_end.left;
            long left_end = left_start - fragment_length + 1;
            long chrom_start = chrom_end_loc[chrom_idx] + 1;
            bool drop_current_left = false;
            if (left_end < chrom_start) {
                left_end = chrom_start;
            } else if (previous_right_appended && chrom_idx == previous_chrom_idx &&
                       left_end < previous_right_end) {
                // The current left fragment overlaps with the previous dsb's right fragment.
                long overlap = previous_right_end - left_end;
                long blunted_end_gap = left_start - previous_right_start;
                if (overlap > config.max_overlap * (blunted_end_gap + 2 * config.p5_length)) {
                    // Overlap is large; the section in between these two DSBs is taken to not have been
                    // fragmented. No reads produced from this fragment, since it contains 2 P5
                    // adapters. right fragment that was already pushed, and skip pushing the current
                    // left fragment.
                    dsb_fragments_right.pop_back();
                    drop_current_left = true;
                } else {
                    // Overlap is small enough to salvage: both fragments are shortened to meet at the
                    // midpoint of their two ends.
                    long merged_end = left_end + (previous_right_end - left_end) / 2;
                    left_end = merged_end;

                    // Re-push the previous right fragment with its new (shortened) end
                    dsb_fragments_right.pop_back();
                    if (merged_end >= previous_right_start)
                        dsb_fragments_right.push_back({previous_right_start, merged_end,
                                                       previous_chrom_idx, previous_right_dsb_strand1,
                                                       previous_right_dsb_strand2});
                }
            }

            if (!drop_current_left && left_start >= left_end && left_end >= chrom_start) {
                dsb_fragments_left.push_back(
                    {left_start, left_end, chrom_idx, left_dsb_strand1, left_dsb_strand2});
            }
        }

        fragment_length = model.fragment(slot) - config.p5_length;
        long right_start = dsb_blunted_end.right;
        long right_end = right_start + std::min<long>(std::max(0, fragment_length - 1),
                                                      chrom_end_loc[chrom_idx + 1] - right_start);
        bool right_appended = false;
        if (fragment_length > 1) {
            long chrom_end = chrom_end_loc[chrom_idx + 1];
            if (right_end > chrom_end)
                right_end = chrom_end;

            // Check whether this right fragment runs into the next dsb's left blunted end (plus the
            // adapter length). If so, drop this right fragment and remember to also skip the next dsb's
            // left fragment.
            bool overlaps_next_dsb = false;
            if (i + 1 < dsb_blunted_ends.size()) {
                const Blunt& next_dsb_blunted_end = dsb_blunted_ends[i + 1];
                if (chrom_idx == next_dsb_blunted_end.chromosome &&
                    right_end > next_dsb_blunted_end.left + config.p5_length) {
                    overlaps_next_dsb = true;
                    skip_left_fragment = true;
                }
            }

            if (!overlaps_next_dsb && right_end >= right_start &&
                right_start >= chrom_end_loc[chrom_idx] + 1) {
                dsb_fragments_right.push_back(
                    {right_start, right_end, chrom_idx, right_dsb_strand1, right_dsb_strand2});
                right_appended = true;
            }
        }

        previous_right_start = right_start;
        previous_right_end = right_end;
        previous_chrom_idx = chrom_idx;
        previous_right_dsb_strand1 = right_dsb_strand1;
        previous_right_dsb_strand2 = right_dsb_strand2;
        previous_right_appended = right_appended;

        i++;
    }
}

// Each cell streams its own CSV/FASTQ files. A pending file is only published
// after a checked close; no shared writer lock or whole-run read buffer.
class Output {
    std::string path, part;
    std::ofstream plain;
    gzFile gz = nullptr;
    bool finished = false;

public:
    Output(const std::string& p, bool gzip, int level) : path(p), part(p + ".part") {
        if (fs::exists(path) || fs::exists(part))
            throw std::runtime_error("INDUCE-seq output already exists: " + path +
                                     " (use a fresh output directory)");
        if (gzip) {
            gz = gzopen(part.c_str(), ("wb" + std::to_string(level)).c_str());
            if (!gz)
                throw std::runtime_error("Cannot open output " + part);
            gzbuffer(gz, 65536);
        } else {
            plain.open(part, std::ios::binary);
            if (!plain)
                throw std::runtime_error("Cannot open output " + part);
        }
    }

    ~Output() {
        if (gz)
            gzclose(gz);
        if (plain.is_open())
            plain.close();
        if (!finished) {
            std::error_code ec;
            fs::remove(part, ec);
        }
    }

    void write(const std::string& line) {
        check_interrupted();
        if (gz) {
            if (gzwrite(gz, line.data(), static_cast<unsigned>(line.size())) !=
                static_cast<int>(line.size()))
                throw std::runtime_error("INDUCE-seq gzip write failed");
        } else {
            plain << line;
            if (!plain)
                throw std::runtime_error("INDUCE-seq output write failed");
        }
    }

    void close() {
        if (gz) {
            auto h = gz;
            gz = nullptr;
            if (gzclose(h) != Z_OK)
                throw std::runtime_error("INDUCE-seq gzip close failed");
        } else {
            plain.close();
            if (!plain)
                throw std::runtime_error("INDUCE-seq output close failed");
        }
        fs::rename(part, path);
        finished = true;
    }
};

CellResult Cell::run(std::size_t cell) {
    find_DSBs();
    load_blunted_ends();
    load_dsb_fragments();
    filter_fragments();
    auto& p = model.parameter;
    const auto base = *p.get_output_directory() + "/" + *p.get_output_fastq_filename_prefix() + "_" +
                      std::to_string(cell);
    std::unique_ptr<Output> ends, truth, fastq;
    const auto level = p.get_pipeline_config().gzip_compression_level;
    if (config.output_dsbs) {
        ends = std::make_unique<Output>(base + "_dsb_blunted_ends.csv", false, level);
        ends->write("left edge location,right edge location,left edge location relative to chromosome "
                    "start,right edge location relative to chromosome start,chromosome index (starting "
                    "at 0 in the order listed in SDD file)\n");
        for (const auto& d : dsb_blunted_ends) {
            auto off = chrom_end_loc[d.chromosome];
            ends->write(std::to_string(d.left) + "," + std::to_string(d.right) + "," +
                        std::to_string(d.left - off) + "," + std::to_string(d.right - off) + "," +
                        std::to_string(d.chromosome) + "\n");
        }
    }
    if (config.output_sequenced_dsbs) {
        truth = std::make_unique<Output>(base + "_sequenced_dsbs.csv", false, level);
        truth->write("fragment start location,fragment end location,fragment start location relative "
                     "to chromosome start,fragment end location relative to chromosome "
                     "start,chromosome index (starting at 0 in order of chromosome sizes listed in sdd "
                     "file),is forward read,read number\n");
    }
    if (config.generate_reads)
        fastq = std::make_unique<Output>(base + (config.compress_output ? "_R1.fastq.gz" : "_R1.fastq"),
                                         config.compress_output, level);
    std::size_t id = 0;
    std::vector<short> q;
    std::string record;
    for (int side = 0; side < 2; ++side)
        for (const auto& f : side ? dsb_fragments_right : dsb_fragments_left) {
            const bool left = side == 0;
            const auto off = chrom_end_loc[f.chromosome];
            if (fastq) {
                model.read1.generate_induce_read(read_prefix(f, left), config.p7_adapter, slot);
                auto& seq = *model.read1.get_final_read_sequence(slot);
                if (seq.empty())
                    throw std::runtime_error("INDUCE-seq error model produced empty read");
                model.read1.get_read_quality(q, 1, slot);
                model.read1.add_baseCall_error(q, slot);
                record = "@" + model.ref.records.at(f.chromosome).id + "_read" + std::to_string(id) +
                         "\n" + seq + "\n+\n";
                for (std::size_t i = 0; i < seq.size(); ++i)
                    record.push_back(static_cast<char>(q[i] + 33));
                record += '\n';
                fastq->write(record);
                ++result.reads;
                if (seq.size() < static_cast<std::size_t>(p.get_read_length()))
                    ++result.short_reads;
            }
            if (truth)
                truth->write(std::to_string(f.start) + "," + std::to_string(f.end) + "," +
                             std::to_string(f.start - off) + "," + std::to_string(f.end - off) + "," +
                             std::to_string(f.chromosome) + "," + std::to_string(!left) + "," +
                             std::to_string(id) + "\n");
            ++id;
        }
    if (fastq)
        fastq->close();
    if (truth)
        truth->close();
    if (ends)
        ends->close();
    return result;
}
} // anonymous namespace

void run_induce_seq(NGSParameters& p, NGSsdd& s, ThreadPool& pool, const std::string& temp,
                    const std::string& param_file) {
    const auto start = std::chrono::steady_clock::now();
    const auto n = static_cast<std::size_t>(s.get_num_of_damagedCells_toBuild());
    const auto slots =
        std::max<std::size_t>(1, std::min<std::size_t>(pool.size(), p.get_phase_thread_budget()));
    Ref ref(p, s, temp);
    Model model(p, ref, slots);
    const auto& paths = p.get_sddfile_path();
    const bool adjust = p.get_adjust_damages_with_actual_dose();
    const auto seed = p.get_random_seed() ? p.get_random_seed() : std::random_device{}();
    std::vector<CellResult> rows;
    rows.reserve(n);
    for (std::size_t first = 0; first < n; first += slots) {
        check_interrupted();
        TaskBatch<CellResult> batch;
        const auto count = std::min(slots, n - first);
        batch.jobs.reserve(count);
        for (std::size_t slot = 0; slot < count; ++slot)
            batch.jobs.emplace_back(pool.submit([&, cell = first + slot, slot] {
                // One independent stream per exposure, independent of slot or scheduling.
                std::seed_seq stream{seed, 0x494e4455U, static_cast<unsigned>(cell)};
                rng::local_mt.at(slot).seed_read(stream, radiseq::basecall::active().apply != nullptr);
                const auto damage = s.read_exposure(paths, cell, adjust, seed);
                Cell work(model, static_cast<int>(slot), damage);
                return work.run(cell + 1);
            }));
        for (auto& job : batch.jobs) {
            auto r = job.get();
            rows.push_back(r);
            std::cout << "INDUCE-seq cell " << rows.size() << ": DSB_clusters=" << r.dsbs
                      << " captured=" << r.captured << " reads=" << r.reads
                      << " short_reads=" << r.short_reads << " ignored_sites=" << r.ignored << '\n';
        }
    }
    for (std::size_t i = 0; i < rows.size(); ++i) {
        report_selected_cell_ids.push_back(static_cast<int>(i + 1));
        report_readsGenerated_perCell.push_back(rows[i].reads);
        report_selected_cell_reads.push_back(rows[i].reads);
    }
    if (p.get_summary_report()) {
        Output out(*p.get_output_directory() + "/Run_summary_report.txt", false, 0);
        std::ostringstream ss;
        ss << p.resolved_mode_summary() << "Parameter file: " << param_file << "\nReference: "
           << (model.config.cache_path.empty()
                   ? (model.config.generate_reads ? *p.get_reference_genome()
                                                  : std::string("SDD coordinates"))
                   : model.config.cache_path)
           << "\nGenome length: " << ref.ends.back() << " bp\nRandom seed: " << seed
           << "\nWorkers: " << slots << "\nWall seconds (INDUCE-seq phase): "
           << std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count()
           << "\nDSB threshold bp: " << model.config.dsb_threshold
           << "\nFragment distribution: " << model.config.fragment_path
           << "\nRetention distribution: " << model.config.probability_path
           << "\nRetention multiplier: " << model.config.keep_probability
           << "\nGenerate reads: " << model.config.generate_reads
           << "\nCell\tDSB_clusters\tCaptured_ends\tReads\tShort_reads\tIgnored_sites\n";
        for (std::size_t i = 0; i < rows.size(); ++i) {
            const auto& x = rows[i];
            ss << i + 1 << '\t' << x.dsbs << '\t' << x.captured << '\t' << x.reads << '\t'
               << x.short_reads << '\t' << x.ignored << '\n';
        }
        out.write(ss.str());
        out.close();
    }
    std::cout << "INDUCE-seq simulation complete: " << n << " damaged exposures\n";
}
} // namespace radiseq
