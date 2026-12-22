#include "fasta_bytes.h"
#include "fasta_span.h"
#include "reverse_complement.h"
#include "mutationfile_handler.h"
#include "fastafile_handler.h"
#include "fileio.h"
#include "support_functions.h"
#include "random_generator.h"

#include <fstream>
#include <iostream>
#include <string>
#include <sys/mman.h>

#include <stdexcept>
#include <cmath>
#include <algorithm>

#include <cstdint>
#include <limits>
#include <map>
#include <numeric>
#include <utility>
#include <vector>

#include <filesystem>

namespace {
// Write directly into the reserved mapping. Never touch unused pages.
class TemplateWriter {
    char* cursor;
    std::size_t left;

public:
    TemplateWriter(char* base, std::size_t capacity) : cursor(base), left(capacity) {}

    char* take(std::size_t count) {
        if (count > left)
            throw std::runtime_error("Insufficient space in memory-mapped reference template");
        char* start = cursor;
        cursor += count;
        left -= count;
        return start;
    }

    const char* position() const { return cursor; }

    void header(const std::string& text) { std::memcpy(take(text.size()), text.data(), text.size()); }

    void newline() { *take(1) = '\n'; }

    void finish() {
        if (left)
            *cursor = '\0';
    }

    // Input was checked by scan_reference. Recheck the alphabet and capacity
    // here, including mixed whitespace and an unterminated final line.
    std::size_t forward(const char* data, std::size_t size, std::size_t& pos) {
        while (pos < size && radiseq::fasta_bytes()[static_cast<unsigned char>(data[pos])].space)
            ++pos;
        if (pos == size || data[pos] != '>')
            throw std::runtime_error("Missing reference FASTA header");
        const auto* eol = static_cast<const char*>(std::memchr(data + pos, '\n', size - pos));
        if (!eol)
            throw std::runtime_error("Empty FASTA record");
        if (std::memchr(data + pos, 0, static_cast<std::size_t>(eol - (data + pos))))
            throw std::runtime_error("NUL in reference FASTA header");
        pos = static_cast<std::size_t>(eol - data) + 1;
        const auto initial = left;
        while (pos < size && data[pos] != '>') {
            const char* line = data + pos;
            const auto* end = static_cast<const char*>(std::memchr(line, '\n', size - pos));
            const std::size_t n = end ? static_cast<std::size_t>(end - line) : size - pos;
            if (radiseq::fasta_letters(line, n)) {
                char* dest = take(n);
                for (std::size_t j = 0; j < n; ++j)
                    dest[j] = static_cast<char>(line[j] & ~32);
            } else {
                const auto& bytes = radiseq::fasta_bytes();
                for (std::size_t j = 0; j < n; ++j) {
                    const auto entry = bytes[static_cast<unsigned char>(line[j])];
                    if (entry.space)
                        continue;
                    if (!entry.alpha)
                        throw std::runtime_error("Malformed reference FASTA sequence");
                    *take(1) = entry.upper;
                }
            }
            pos += n + (end != nullptr);
        }
        if (initial == left)
            throw std::runtime_error("Empty FASTA record");
        return initial - left;
    }
};
} // namespace

// Each logical chromosome produces two FASTA records. A multiple of the
// input file size can miss the generated copy labels on short contigs and
// over-reserve disk for haploid inputs. Lengths already include all copies.
std::size_t radiseq::reference_template_bytes(const std::vector<long>& chromosome_lengths) {
    // Allow the longest label components together, plus both newlines.
    constexpr std::size_t digits = std::numeric_limits<int>::digits10 + 1;
    constexpr std::size_t overhead = sizeof(">chrXY_a_copy2\n\n") - 1 + digits;
    constexpr auto limit = std::min<std::uintmax_t>(std::numeric_limits<std::size_t>::max(),
                                                    std::numeric_limits<off_t>::max());
    std::size_t bytes = 1; // trailing NUL for the mapped FASTA reader
    for (const auto length : chromosome_lengths) {
        if (length <= 0 || static_cast<std::uintmax_t>(length) + overhead > (limit - bytes) / 2)
            throw std::overflow_error("Invalid reference template size");
        bytes += 2 * (static_cast<std::size_t>(length) + overhead);
    }
    return bytes;
}

long buildUndamagedGenomeTemplate_MM(char* templateFileMapping, std::size_t templateFileSize,
                                     int nChrms, int chrmMapping, const std::string* ref_seqPath,
                                     std::vector<double>& ref_chrm_weights, double* average_GC_content,
                                     int GC_binSize, int unpaired_chromosomes) {
    if (!templateFileMapping)
        return 0;
    if (nChrms < 1 || chrmMapping < 0 || chrmMapping > 2 || unpaired_chromosomes < 0 ||
        (chrmMapping && (nChrms <= unpaired_chromosomes || (nChrms - unpaired_chromosomes) % 2)))
        throw std::runtime_error("Invalid reference template layout");
    std::size_t size = 0;
    void* mapping = generateInputFileMemoryMap(*ref_seqPath, size);

    struct InputOwner {
        void* data;
        std::size_t size;

        ~InputOwner() { munmap(data, size); }
    } owner{mapping, size};

    const char* input = static_cast<const char*>(mapping);
    TemplateWriter out(templateFileMapping, templateFileSize);
    const auto count = radiseq::rc::active().count;
    long seqLength = 0;
    long double genome_gc = 0, genome_known = 0;
    std::vector<long> chrm_length_weight;
    std::vector<double> chrm_GC_fraction;
    const int paired = chrmMapping ? (nChrms - unpaired_chromosomes) / 2 : 0;
    std::size_t pos = 0;

    // Both diploid orders emit copy 1 before copy 2. Retain views of
    // the first pair of strands so each input record is normalized once.
    struct Strands {
        const char *forward, *reverse;
        std::size_t length;
        radiseq::rc::Counts counts;
    };

    std::vector<Strands> originals;
    originals.reserve(paired);
    for (int i = 0; i < nChrms; ++i) {
        const bool duplicate = i < 2 * paired;
        const int source = !duplicate ? i - paired : (chrmMapping == 1 ? i / 2 : i % paired);
        const int copy = !duplicate ? 0 : (chrmMapping == 1 ? i % 2 + 1 : i / paired + 1);
        const auto name = nChrms - i <= unpaired_chromosomes ? ">chrXY_" + std::to_string(nChrms - i)
                                                             : ">chr" + std::to_string(source + 1);
        const auto suffix = copy ? "_copy" + std::to_string(copy) + "\n" : std::string("\n");
        out.header(name + "a" + suffix);
        const char* forward = out.position();
        const Strands* original = copy == 2 ? &originals.at(source) : nullptr;
        const auto length = original ? original->length : out.forward(input, size, pos);
        if (length > static_cast<std::size_t>(std::numeric_limits<long>::max() / 2 - seqLength))
            throw std::overflow_error("Reference template length overflow");
        if (original)
            std::memcpy(out.take(length), original->forward, length);
        out.newline();
        out.header(name + "b" + suffix);
        char* reverse = out.take(length);
        if (original)
            std::memcpy(reverse, original->reverse, length);
        const auto counts = original ? original->counts : count(forward, reverse, length);
        if (copy == 1)
            originals.push_back({forward, reverse, length, counts});
        out.newline();
        const double gc =
            GC_binSize > 0 && counts.known ? static_cast<double>(counts.gc) / counts.known : 0.0;
        genome_gc += static_cast<long double>(gc) * counts.known;
        genome_known += counts.known;
        seqLength += static_cast<long>(length);
        for (int strand = 0; strand < 2; ++strand) {
            chrm_length_weight.push_back(0);
            chrm_length_weight.push_back(static_cast<long>(length));
            chrm_GC_fraction.push_back(0.0);
            chrm_GC_fraction.push_back(gc);
        }
    }
    out.finish();
    *average_GC_content = genome_known ? static_cast<double>(genome_gc / genome_known) : 0.0;
    GCBias::set_GCbias_peak(*average_GC_content);
    ref_chrm_weights.resize(chrm_length_weight.size());
    std::fill(ref_chrm_weights.begin(), ref_chrm_weights.end(),
              0.0); // Fill all the positions of the vector with zeros
    double total_chrm_weight{
        0.0}; // A temporary variable to hold the total weight from each chrm weight for normalization
    // At most two strand weights per chromosome: a reproducible serial
    // reduction avoids launching a thread team for a few dozen values.
    for (std::size_t i = 1; i < chrm_length_weight.size(); i += 2) {
        const double length_weight = chrm_length_weight[i] / static_cast<double>(seqLength * 2);
        ref_chrm_weights[i] = length_weight * GCBias::get_GCbias(chrm_GC_fraction[i]);
        total_chrm_weight += ref_chrm_weights[i];
    }
    if (total_chrm_weight > 0)
        for (std::size_t i = 1; i < ref_chrm_weights.size(); i += 2)
            ref_chrm_weights[i] /= total_chrm_weight;
    return seqLength;
}

double getReverseComplementarySeq(const std::string& chromSeq, std::string& revComp_chromSeq,
                                  int GC_binSize, std::size_t* known_bases) {
    const auto& kernel = radiseq::rc::active();
    const auto transform = (known_bases || GC_binSize > 0) ? kernel.count : kernel.transform;
    revComp_chromSeq.resize(chromSeq.size());
    const auto counts = transform(chromSeq.data(), revComp_chromSeq.data(), chromSeq.size());
    if (known_bases)
        *known_bases = counts.known;
    return GC_binSize > 0 && counts.known ? static_cast<double>(counts.gc) / counts.known : 0.0;
}

// SDD edit maps share the immutable template. Cut positions split a
// strand into records and base lesions mask bases inside each record.
namespace radiseq {
SddGenome build_sdd_edit_map(const GenomeRecords& reference, const SddDamageSet& damage) {
    if (reference.empty() || reference.size() % 2)
        throw std::invalid_argument("Invalid SDD reference strands");
    SddGenome result;
    const auto nchrom = reference.size() / 2;
    std::size_t total_bases = 0;
    for (const auto& r : reference) {
        if (r.sequence.size() > std::numeric_limits<std::size_t>::max() - total_bases)
            throw std::overflow_error("Reference size overflow");
        total_bases += r.sequence.size();
    }
    if (!total_bases)
        throw std::runtime_error("Empty SDD reference");
    const bool bias = GCBias::get_GCbias_slope() != 0;
    // Input sites are unique and ordered by chromosome and coordinate.
    for (const auto& type : damage)
        if (!std::is_sorted(type.begin(), type.end()) ||
            std::adjacent_find(type.begin(), type.end()) != type.end() ||
            (!type.empty() && type.back().first >= nchrom))
            throw std::runtime_error("Invalid SDD damage ordering or chromosome");
    std::array<std::size_t, 4> cursors{};
    double weight_sum = 0;
    for (std::size_t chr = 0; chr < nchrom; ++chr) {
        const auto length = reference[2 * chr].sequence.size();
        if (reference[2 * chr + 1].sequence.size() != length)
            throw std::runtime_error("SDD reference strands differ in length");
        for (std::size_t strand = 0; strand < 2; ++strand) {
            const auto& ref = reference[2 * chr + strand];
            std::vector<std::size_t> masks, cuts;
            auto extract = [&](std::size_t type, bool is_cut, std::vector<std::size_t>& positions) {
                auto& cursor = cursors[type];
                const auto& sites = damage[type];
                while (cursor < sites.size() && sites[cursor].first == chr) {
                    auto coordinate = sites[cursor++].second;
                    if (!coordinate)
                        throw std::runtime_error("SDD coordinates must be one-based");
                    if (coordinate > length) {
                        ++result.ignored_sites;
                        continue;
                    }
                    // Bond after genomic base k; on the reverse FASTA strand
                    // it is L-k. Base damage instead maps to k-1 or L-k.
                    const auto offset =
                        strand ? length - coordinate : (is_cut ? coordinate : coordinate - 1);
                    if (!is_cut || (offset > 0 && offset < length))
                        positions.push_back(offset);
                }
                if (strand)
                    std::reverse(positions.begin(), positions.end());
            };
            extract(strand ? 2 : 1, false, masks);
            extract(strand ? 3 : 0, true, cuts);
            const bool segmented = !cuts.empty();
            cuts.push_back(length);
            std::size_t start = 0, mask_index = 0, index = 1;
            for (auto end : cuts) {
                if (end == start)
                    continue;
                auto seq = ref.sequence.masked_slice(start, end - start, masks, mask_index);
                const double weight = static_cast<double>(seq.size()) / total_bases *
                                      (bias ? GCBias::get_GCbias(seq.gc_fraction()) : 1.0);
                result.weights.push_back(0.0);
                result.weights.push_back(weight);
                weight_sum += weight;
                result.records.push_back(
                    {segmented ? ref.id + "_segment_" + std::to_string(index) : ref.id,
                     std::move(seq)});
                ++index;
                start = end;
            }
        }
    }
    // Match prior length weights; a zero GC total stays zero (bulk allocation
    // handles zero-mass cells, while single-cell sequencing uses segment GC).
    if (bias && weight_sum > 0)
        for (auto& w : result.weights)
            w /= weight_sum;
    return result;
}

void write_genome_fasta(const std::string& path, const GenomeRecords& records) {
    std::ofstream output(path, std::ios::binary | std::ios::trunc);
    if (!output)
        throw std::runtime_error("Cannot write damaged FASTA: " + path);
    for (const auto& r : records) {
        output << '>' << r.id << '\n';
        r.sequence.write(output);
        output << '\n';
    }
    output.close();
    if (!output)
        throw std::runtime_error("Failed writing damaged FASTA: " + path);
}
} // namespace radiseq

// Mutation positions are resolved in forward-strand coordinates. Helpers
// below carry paired edits through the reverse strand and truth report.
namespace {

struct ReservedInterval {
    std::size_t begin = 0;
    std::size_t end = 0; // half-open interval [begin, end)
};

bool intervals_overlap(
    const ReservedInterval& first,
    const ReservedInterval& second)
{
    return first.begin < second.end && second.begin < first.end;
}

double validate_normalized_position(double value) {
    if (!std::isfinite(value)) {
        throw std::invalid_argument("Mutation position must be finite.");
    }

    return std::clamp(
        value,
        0.0,
        std::nextafter(1.0, 0.0)
    );
}

int checked_position_to_int(std::size_t position) {
    if (position > static_cast<std::size_t>(std::numeric_limits<int>::max())) {
        throw std::overflow_error("Mutation coordinate exceeds INT_MAX.");
    }
    return static_cast<int>(position);
}

std::size_t resolve_interval_start(
    double normalized_position,
    int requested_length,
    std::size_t sequence_length)
{
    if (requested_length <= 0) {
        throw std::invalid_argument("Mutation length must be positive.");
    }

    const std::size_t length = static_cast<std::size_t>(requested_length);
    if (length > sequence_length) {
        throw std::invalid_argument(
            "Mutation length exceeds the assigned chromosome length."
        );
    }

    const double normalized =
        validate_normalized_position(normalized_position);
    const std::size_t maximum_start = sequence_length - length;

    std::size_t start = static_cast<std::size_t>(
        std::floor(
            normalized * static_cast<double>(maximum_start + 1)
        )
    );

    return std::min(start, maximum_start);
}

std::size_t resolve_insertion_position(
    double normalized_position,
    std::size_t sequence_length)
{
    const double normalized =
        validate_normalized_position(normalized_position);

    std::size_t position = static_cast<std::size_t>(
        std::floor(
            normalized * static_cast<double>(sequence_length + 1)
        )
    );

    return std::min(position, sequence_length);
}

bool is_local_mutation(const Mutation_Metadata& mutation) {
    return mutation.mutation_type == "longdel" ||
           mutation.mutation_type == "balinv" ||
           mutation.mutation_type == "delins" ||
           mutation.mutation_type == "indel";
}

ReservedInterval proposed_interval(
    const Mutation_Metadata& mutation,
    std::size_t original_sequence_length,
    std::size_t& resolved_position)
{
    if ((mutation.mutation_type == "indel" ||
         mutation.mutation_type == "delins") &&
        mutation.inordel == "in")
    {
        resolved_position = resolve_insertion_position(
            mutation.normalized_position,
            original_sequence_length
        );

        // Reserve one anchor coordinate so an insertion is not placed inside
        // another mutation interval. The conceptual end position L is allowed.
        return {resolved_position, resolved_position + 1};
    }

    resolved_position = resolve_interval_start(
        mutation.normalized_position,
        mutation.length,
        original_sequence_length
    );

    return {
        resolved_position,
        resolved_position + static_cast<std::size_t>(mutation.length)
    };
}

void resolve_local_mutation_positions(
    Chromosome_Metadata& chromosome,
    bool allow_resampling)
{
    const std::size_t original_length = chromosome.chromA_seq.size();
    std::vector<ReservedInterval> occupied_intervals;

    for (auto& mutation : chromosome.mdata_matrix) {
        if (!is_local_mutation(mutation)) {
            continue;
        }

        constexpr int maximum_attempts = 1000;
        bool position_found = false;

        for (int attempt = 0; attempt < maximum_attempts; ++attempt) {
            std::size_t resolved_position = 0;
            const ReservedInterval candidate = proposed_interval(
                mutation,
                original_length,
                resolved_position
            );

            const bool conflict = std::any_of(
                occupied_intervals.begin(),
                occupied_intervals.end(),
                [&](const ReservedInterval& existing) {
                    return intervals_overlap(candidate, existing);
                }
            );

            if (!conflict) {
                mutation.position = checked_position_to_int(resolved_position);
                occupied_intervals.push_back(candidate);
                position_found = true;
                break;
            }

            if (!allow_resampling) {
                throw std::runtime_error(
                    "Overlapping mutations were found in the input mutation file "
                    "for chromosome " +
                    std::to_string(chromosome.chromosome_number) + "."
                );
            }

            mutation.normalized_position = rng::double_sample_0to1();
        }

        if (!position_found) {
            throw std::runtime_error(
                "Could not place a non-overlapping mutation on chromosome " +
                std::to_string(chromosome.chromosome_number) +
                " after 1000 attempts."
            );
        }
    }
}

void verify_strand_lengths(const Chromosome_Metadata& chromosome) {
    if (chromosome.chromA_seq.size() != chromosome.chromB_seq.size()) {
        throw std::runtime_error(
            "The two strands of chromosome " +
            std::to_string(chromosome.chromosome_number) +
            " have different lengths."
        );
    }
}

void apply_deletion(
    Chromosome_Metadata& chromosome,
    Mutation_Metadata& mutation)
{
    const std::size_t position = static_cast<std::size_t>(mutation.position);
    const std::size_t length = static_cast<std::size_t>(mutation.length);

    if (position > chromosome.chromA_seq.size() ||
        length > chromosome.chromA_seq.size() - position)
    {
        throw std::out_of_range("Deletion interval is outside the chromosome.");
    }

    chromosome.chromA_seq.erase(position, length);
    chromosome.chromB_seq.erase(position, length);
    verify_strand_lengths(chromosome);
}

void apply_insertion(
    Chromosome_Metadata& chromosome,
    Mutation_Metadata& mutation)
{
    const std::size_t position = static_cast<std::size_t>(mutation.position);

    if (position > chromosome.chromA_seq.size()) {
        throw std::out_of_range("Insertion position is outside the chromosome.");
    }

    std::string inserted_sequence = mutation.base_pairs;
    if (inserted_sequence.empty()) {
        inserted_sequence = generateDNA(mutation.length);
        mutation.base_pairs = inserted_sequence;
    }

    if (inserted_sequence.size() !=
        static_cast<std::size_t>(mutation.length))
    {
        throw std::runtime_error(
            "Stored insertion sequence length does not match mutation.length."
        );
    }

    const std::string complementary_sequence =
        forwardComplement(inserted_sequence);

    chromosome.chromA_seq.insert(position, inserted_sequence);
    chromosome.chromB_seq.insert(position, complementary_sequence);
    verify_strand_lengths(chromosome);
}

void apply_balanced_inversion(
    Chromosome_Metadata& chromosome,
    Mutation_Metadata& mutation)
{
    const std::size_t position = static_cast<std::size_t>(mutation.position);
    const std::size_t length = static_cast<std::size_t>(mutation.length);

    if (position > chromosome.chromA_seq.size() ||
        length > chromosome.chromA_seq.size() - position)
    {
        throw std::out_of_range("Inversion interval is outside the chromosome.");
    }

    auto segment_a = chromosome.chromA_seq.slice(position, length);
    auto segment_b = chromosome.chromB_seq.slice(position, length);

    segment_a.reverse();
    segment_b.reverse();

    chromosome.chromA_seq.replace(position, length, segment_b);
    chromosome.chromB_seq.replace(position, length, segment_a);
    verify_strand_lengths(chromosome);
}

struct DelInsRecord {
    std::size_t chromosome_index = 0;
    Mutation_Metadata* mutation = nullptr;
};

void prepare_deletion_insertions(
    std::vector<Chromosome_Metadata>& chromosomes)
{
    std::map<std::uint64_t, std::vector<DelInsRecord>> events;

    for (std::size_t chromosome_index = 0;
         chromosome_index < chromosomes.size();
         ++chromosome_index)
    {
        for (auto& mutation :
             chromosomes[chromosome_index].mdata_matrix)
        {
            if (mutation.mutation_type != "delins") {
                continue;
            }

            if (mutation.event_id == 0) {
                throw std::runtime_error(
                    "A Del-Ins record has event_id 0."
                );
            }
            if (mutation.inordel != "del" &&
                mutation.inordel != "in")
            {
                throw std::runtime_error(
                    "A Del-Ins record must have subtype 'del' or 'in'."
                );
            }

            events[mutation.event_id].push_back(
                {chromosome_index, &mutation}
            );
        }
    }

    for (auto& [event_id, records] : events) {
        if (records.size() != 2) {
            throw std::runtime_error(
                "Del-Ins event " + std::to_string(event_id) +
                " does not have exactly two records."
            );
        }

        DelInsRecord* donor = nullptr;
        DelInsRecord* recipient = nullptr;

        for (auto& record : records) {
            if (record.mutation->inordel == "del") {
                if (donor != nullptr) {
                    throw std::runtime_error(
                        "Del-Ins event " + std::to_string(event_id) +
                        " has more than one donor record."
                    );
                }
                donor = &record;
            }
            else {
                if (recipient != nullptr) {
                    throw std::runtime_error(
                        "Del-Ins event " + std::to_string(event_id) +
                        " has more than one recipient record."
                    );
                }
                recipient = &record;
            }
        }

        if (donor == nullptr || recipient == nullptr) {
            throw std::runtime_error(
                "Del-Ins event " + std::to_string(event_id) +
                " requires one donor deletion and one recipient insertion."
            );
        }

        auto& donor_chromosome =
            chromosomes.at(donor->chromosome_index);
        auto& recipient_chromosome =
            chromosomes.at(recipient->chromosome_index);
        auto& donor_mutation = *donor->mutation;
        auto& recipient_mutation = *recipient->mutation;

        if (donor_mutation.pair != recipient_chromosome.chromosome_number ||
            recipient_mutation.pair != donor_chromosome.chromosome_number)
        {
            throw std::runtime_error(
                "Del-Ins event " + std::to_string(event_id) +
                " contains non-reciprocal partner metadata."
            );
        }
        if (donor_mutation.length <= 0 ||
            donor_mutation.length != recipient_mutation.length)
        {
            throw std::runtime_error(
                "Del-Ins event " + std::to_string(event_id) +
                " has invalid or unequal donor and recipient lengths."
            );
        }

        const std::size_t donor_position =
            static_cast<std::size_t>(donor_mutation.position);
        const std::size_t length =
            static_cast<std::size_t>(donor_mutation.length);

        if (donor_position > donor_chromosome.chromA_seq.size() ||
            length > donor_chromosome.chromA_seq.size() - donor_position)
        {
            throw std::out_of_range(
                "Del-Ins donor interval is outside the chromosome."
            );
        }

        // Capture the donor segment before any chromosome is edited. This keeps
        // same-chromosome and cross-chromosome Del-Ins events in the original
        // reference-coordinate system.
        recipient_mutation.base_pairs =
            donor_chromosome.chromA_seq.slice(donor_position, length).materialize();
    }
}

void apply_local_mutations(
    std::vector<Chromosome_Metadata>& chromosomes,
    bool allow_resampling)
{
    // Resolve every local coordinate before editing any chromosome. Del-Ins
    // needs both paired records to refer to the original loaded genome.
    for (auto& chromosome : chromosomes) {
        verify_strand_lengths(chromosome);
        resolve_local_mutation_positions(chromosome, allow_resampling);
    }

    prepare_deletion_insertions(chromosomes);

    for (auto& chromosome : chromosomes) {
        std::vector<Mutation_Metadata*> local_mutations;
        for (auto& mutation : chromosome.mdata_matrix) {
            if (is_local_mutation(mutation)) {
                local_mutations.push_back(&mutation);
            }
        }

        // Coordinates were calculated against the original chromosome.
        // Applying mutations from right to left prevents coordinate shifts.
        std::sort(
            local_mutations.begin(),
            local_mutations.end(),
            [](const Mutation_Metadata* first,
               const Mutation_Metadata* second)
            {
                return first->position > second->position;
            }
        );

        for (Mutation_Metadata* mutation : local_mutations) {
            if (mutation->mutation_type == "longdel") {
                apply_deletion(chromosome, *mutation);
            }
            else if (mutation->mutation_type == "balinv") {
                apply_balanced_inversion(chromosome, *mutation);
            }
            else if ((mutation->mutation_type == "indel" ||
                      mutation->mutation_type == "delins") &&
                     mutation->inordel == "del")
            {
                apply_deletion(chromosome, *mutation);
            }
            else if ((mutation->mutation_type == "indel" ||
                      mutation->mutation_type == "delins") &&
                     mutation->inordel == "in")
            {
                apply_insertion(chromosome, *mutation);
            }
            else {
                throw std::invalid_argument(
                    "Unknown local mutation type or insertion/deletion subtype."
                );
            }
        }
    }
}

struct TranslocationRecord {
    std::size_t chromosome_index = 0;
    Mutation_Metadata* mutation = nullptr;
};

void exchange_terminal_segments(
    Chromosome_Metadata& chromosome_a,
    Mutation_Metadata& mutation_a,
    Chromosome_Metadata& chromosome_b,
    Mutation_Metadata& mutation_b)
{
    verify_strand_lengths(chromosome_a);
    verify_strand_lengths(chromosome_b);

    if (mutation_a.length <= 0 || mutation_b.length <= 0) {
        throw std::invalid_argument(
            "Translocation segment lengths must be positive."
        );
    }

    const std::size_t length_a =
        static_cast<std::size_t>(mutation_a.length);
    const std::size_t length_b =
        static_cast<std::size_t>(mutation_b.length);

    if (length_a > chromosome_a.chromA_seq.size() ||
        length_b > chromosome_b.chromA_seq.size())
    {
        throw std::invalid_argument(
            "A translocation segment is longer than its chromosome."
        );
    }

    const std::size_t total_length_before =
        chromosome_a.chromA_seq.size() + chromosome_b.chromA_seq.size();

    const std::size_t cut_a = chromosome_a.chromA_seq.size() - length_a;
    const std::size_t cut_b = chromosome_b.chromA_seq.size() - length_b;

    const auto tail_a_forward =
        chromosome_a.chromA_seq.slice(cut_a);
    const auto tail_a_complement =
        chromosome_a.chromB_seq.slice(cut_a);
    const auto tail_b_forward =
        chromosome_b.chromA_seq.slice(cut_b);
    const auto tail_b_complement =
        chromosome_b.chromB_seq.slice(cut_b);

    chromosome_a.chromA_seq.replace(cut_a, length_a, tail_b_forward);
    chromosome_a.chromB_seq.replace(cut_a, length_a, tail_b_complement);
    chromosome_b.chromA_seq.replace(cut_b, length_b, tail_a_forward);
    chromosome_b.chromB_seq.replace(cut_b, length_b, tail_a_complement);

    mutation_a.position = checked_position_to_int(cut_a);
    mutation_b.position = checked_position_to_int(cut_b);

    verify_strand_lengths(chromosome_a);
    verify_strand_lengths(chromosome_b);

    const std::size_t total_length_after =
        chromosome_a.chromA_seq.size() + chromosome_b.chromA_seq.size();

    if (total_length_before != total_length_after) {
        throw std::logic_error(
            "Balanced translocation did not conserve total sequence length."
        );
    }
}

void apply_balanced_translocations(
    std::vector<Chromosome_Metadata>& chromosomes)
{
    std::map<std::uint64_t, std::vector<TranslocationRecord>> events;

    for (std::size_t chromosome_index = 0;
         chromosome_index < chromosomes.size();
         ++chromosome_index)
    {
        for (auto& mutation :
             chromosomes[chromosome_index].mdata_matrix)
        {
            if (mutation.mutation_type != "baltrans") {
                continue;
            }

            if (mutation.event_id == 0) {
                throw std::runtime_error(
                    "A translocation record has event_id 0. Regenerate older "
                    "mutation JSON files with the revised generator."
                );
            }

            events[mutation.event_id].push_back(
                {chromosome_index, &mutation}
            );
        }
    }

    for (auto& [event_id, records] : events) {
        if (records.size() != 2) {
            throw std::runtime_error(
                "Translocation event " + std::to_string(event_id) +
                " does not have exactly two records."
            );
        }

        TranslocationRecord& first = records[0];
        TranslocationRecord& second = records[1];

        if (first.chromosome_index == second.chromosome_index) {
            throw std::runtime_error(
                "A balanced translocation cannot pair a chromosome with itself."
            );
        }

        auto& chromosome_a = chromosomes.at(first.chromosome_index);
        auto& chromosome_b = chromosomes.at(second.chromosome_index);
        auto& mutation_a = *first.mutation;
        auto& mutation_b = *second.mutation;

        if (mutation_a.pair != chromosome_b.chromosome_number ||
            mutation_b.pair != chromosome_a.chromosome_number)
        {
            throw std::runtime_error(
                "Translocation event " + std::to_string(event_id) +
                " contains non-reciprocal partner metadata."
            );
        }

        exchange_terminal_segments(
            chromosome_a,
            mutation_a,
            chromosome_b,
            mutation_b
        );
    }
}

void load_all_chromosomes(
    const radiseq::GenomeRecords& reference,
    std::vector<Chromosome_Metadata>& chromosomes)
{
    if(reference.size()!=2*chromosomes.size())
        throw std::runtime_error("Reference template chromosome count does not match number_chromo.");
    for(std::size_t i=0;i<chromosomes.size();++i) {
        auto& ch=chromosomes[i];
        ch.chromA_id=">"+reference[2*i].id;
        ch.chromB_id=">"+reference[2*i+1].id;
        ch.chromA_seq=reference[2*i].sequence;
        ch.chromB_seq=reference[2*i+1].sequence;
        ch.chromB_seq.reverse(); // aligned complement coordinates
        verify_strand_lengths(ch);
    }
}

std::string clean_fasta_id(const std::string& fasta_header) {
    std::string id = fasta_header;

    if (!id.empty() && id.front() == '>') {
        id.erase(id.begin());
    }

    const std::size_t whitespace = id.find_first_of(" \t\r\n");
    if (whitespace != std::string::npos) {
        id.resize(whitespace);
    }

    return id;
}

std::string mutation_display_name(const Mutation_Metadata& mutation) {
    if (mutation.mutation_type == "longdel") {
        return "long_deletion";
    }
    if (mutation.mutation_type == "balinv") {
        return "balanced_inversion";
    }
    if (mutation.mutation_type == "baltrans") {
        return "balanced_translocation";
    }
    if (mutation.mutation_type == "delins") {
        return "deletion_insertion";
    }
    if (mutation.mutation_type == "indel" && mutation.inordel == "in") {
        return "short_insertion";
    }
    if (mutation.mutation_type == "indel" && mutation.inordel == "del") {
        return "short_deletion";
    }

    return mutation.mutation_type;
}

std::string location_1based(const Mutation_Metadata& mutation) {
    const long long position = mutation.position;

    if ((mutation.mutation_type == "indel" ||
         mutation.mutation_type == "delins") &&
        mutation.inordel == "in")
    {
        if (position == 0) {
            return "before base 1";
        }
        return "between bases " + std::to_string(position) + " and " +
               std::to_string(position + 1);
    }

    if (mutation.mutation_type == "baltrans") {
        if (position == 0) {
            return "breakpoint before base 1";
        }
        return "breakpoint between bases " + std::to_string(position) +
               " and " + std::to_string(position + 1);
    }

    return std::to_string(position + 1) + "-" +
           std::to_string(position + mutation.length);
}

struct PartnerTruthRecord {
    int chromosome_number = 0;
    std::string contig;
    int position = -1;
};

PartnerTruthRecord find_paired_event_partner_for_report(
    const Cell_Metadata& cell,
    const Mutation_Metadata& mutation)
{
    PartnerTruthRecord result;

    const bool is_paired_event =
        mutation.mutation_type == "baltrans" ||
        mutation.mutation_type == "delins";

    if (!is_paired_event || mutation.event_id == 0) {
        return result;
    }

    for (const auto& chromosome : cell.cdata_matrix) {
        for (const auto& candidate : chromosome.mdata_matrix) {
            if (&candidate == &mutation) {
                continue;
            }
            if (candidate.mutation_type == mutation.mutation_type &&
                candidate.event_id == mutation.event_id)
            {
                result.chromosome_number = chromosome.chromosome_number;
                result.contig = clean_fasta_id(chromosome.chromA_id);
                result.position = candidate.position;
                return result;
            }
        }
    }

    return result;
}

void append_mutation_truth_report(
    const Cell_Metadata& cell,
    const std::string& mutated_fasta_name,
    const std::string& report_path)
{
    std::ofstream report(report_path, std::ios::app);
    if (!report) {
        throw std::runtime_error(
            "Could not open mutation truth report: " + report_path
        );
    }

    report << "\n# MUTATION TRUTH REPORT\n"
           << "# cell_id=" << cell.cell_id << '\n'
           << "# mutated_fasta=" << mutated_fasta_name << '\n'
           << "# Local-mutation coordinates are relative to the original "
              "forward-reference contig.\n"
           << "# Translocation coordinates are cut sites after local "
              "mutations have been applied.\n"
           << "# Del-Ins donor and recipient coordinates are relative to the "
              "original forward-reference contigs.\n"
           << "# start_0based/end_0based_exclusive use half-open intervals. "
              "Insertions have start=end.\n";

    report
        << "cell_id\tmutated_fasta\tevent_id\tchromosome_number\tcontig\t"
        << "mutation_type\tsubtype\tstart_0based\tend_0based_exclusive\t"
        << "location_1based\tlength_bp\tpartner_chromosome\tpartner_contig\t"
        << "partner_breakpoint_0based\tinserted_bases\tcoordinate_basis\n";

    std::size_t mutation_count = 0;

    std::cout << "\nExpected mutations for " << mutated_fasta_name << ":\n";

    for (const auto& chromosome : cell.cdata_matrix) {
        const std::string contig = clean_fasta_id(chromosome.chromA_id);

        for (const auto& mutation : chromosome.mdata_matrix) {
            const bool is_insertion =
                (mutation.mutation_type == "indel" ||
                 mutation.mutation_type == "delins") &&
                mutation.inordel == "in";

            const long long start_0based = mutation.position;
            const long long end_0based = is_insertion
                ? start_0based
                : start_0based + mutation.length;

            const PartnerTruthRecord partner =
                find_paired_event_partner_for_report(
                    cell,
                    mutation
                );

            const std::string event_id = mutation.event_id == 0
                ? "."
                : std::to_string(mutation.event_id);
            const std::string partner_chromosome =
                partner.chromosome_number == 0
                ? "."
                : std::to_string(partner.chromosome_number);
            const std::string partner_contig = partner.contig.empty()
                ? "."
                : partner.contig;
            const std::string partner_position = partner.position < 0
                ? "."
                : std::to_string(partner.position);
            const std::string inserted_bases = mutation.base_pairs.empty()
                ? "."
                : mutation.base_pairs;
            const std::string coordinate_basis =
                mutation.mutation_type == "baltrans"
                ? "post_local_mutation"
                : "original_reference";

            report
                << cell.cell_id << '\t'
                << mutated_fasta_name << '\t'
                << event_id << '\t'
                << chromosome.chromosome_number << '\t'
                << contig << '\t'
                << mutation_display_name(mutation) << '\t'
                << mutation.inordel << '\t'
                << start_0based << '\t'
                << end_0based << '\t'
                << location_1based(mutation) << '\t'
                << mutation.length << '\t'
                << partner_chromosome << '\t'
                << partner_contig << '\t'
                << partner_position << '\t'
                << inserted_bases << '\t'
                << coordinate_basis << '\n';

            std::cout
                << "  " << mutation_display_name(mutation)
                << " | chromosome " << chromosome.chromosome_number
                << " | " << contig
                << " | " << location_1based(mutation)
                << " | length=" << mutation.length << " bp";

            if (mutation.mutation_type == "baltrans" ||
                mutation.mutation_type == "delins")
            {
                std::cout
                    << " | partner=" << partner_contig
                    << " at 0-based breakpoint " << partner_position;
            }

            std::cout << '\n';
            ++mutation_count;
        }
    }

    report << "# mutation_records=" << mutation_count << "\n";
    report.close();
    if (!report) throw std::runtime_error("Failed writing mutation truth report: "+report_path);

    std::cout << "Mutation truth appended to: " << report_path << "\n";
}

void write_metadata_without_genome_sequences(
    const Cell_Metadata& cell,
    const std::string& output_path)
{
    // Copy only metadata, never the multi-gigabyte genome strings.
    Cell_Metadata metadata_only;
    metadata_only.cell_id = cell.cell_id;
    metadata_only.reference_identity = cell.reference_identity;
    metadata_only.cdata_matrix.reserve(cell.cdata_matrix.size());
    for (const auto& original : cell.cdata_matrix) {
        Chromosome_Metadata chromosome;
        chromosome.chromosome_number = original.chromosome_number;
        chromosome.chromA_id = original.chromA_id;
        chromosome.chromB_id = original.chromB_id;
        chromosome.mdata_matrix = original.mdata_matrix;
        chromosome.num_mutations = static_cast<int>(chromosome.mdata_matrix.size());
        metadata_only.cdata_matrix.push_back(std::move(chromosome));
    }

    // The existing API takes a non-const reference.
    output_mutation_file(metadata_only, output_path);
}

std::vector<double> finalize_mutated_genome(
    const std::string& output_file_path,
    std::vector<Chromosome_Metadata>& chromosomes,
    radiseq::GenomeRecords* mapped_records)
{
    std::ofstream output_file;
    if (!mapped_records) {
        output_file.open(output_file_path,std::ios::binary|std::ios::trunc);
        if (!output_file) throw std::runtime_error("Could not open mutated FASTA: "+output_file_path);
    } else mapped_records->reserve(chromosomes.size()*2);

    std::vector<double> weights;
    weights.reserve(chromosomes.size()*4);
    const bool use_gc_bias=GCBias::get_GCbias_slope()!=0.0;
    for(auto& chromosome:chromosomes) {
        verify_strand_lengths(chromosome);
        chromosome.chromB_seq.reverse(); // restore FASTA strand orientation
        auto emit=[&](const std::string& id,radiseq::EditSequence& seq) {
            weights.push_back(0.0);
            const double bias=use_gc_bias ? GCBias::get_GCbias(seq.gc_fraction()) : 1.0;
            weights.push_back(static_cast<double>(seq.size())*bias);
            if(mapped_records) mapped_records->push_back({id.substr(1),std::move(seq)});
            else {output_file<<id<<'\n'; seq.write(output_file); output_file<<'\n';}
        };
        emit(chromosome.chromA_id,chromosome.chromA_seq);
        emit(chromosome.chromB_id,chromosome.chromB_seq);
    }
    if(!mapped_records) {
        output_file.close();
        if(!output_file) throw std::runtime_error("Failed writing mutated FASTA: "+output_file_path);
    }

    const double total_weight =
        std::accumulate(weights.begin(), weights.end(), 0.0);

    if (!(total_weight > 0.0)) {
        throw std::runtime_error("Mutated genome has zero total sequence length.");
    }

    for (double& weight : weights) {
        weight /= total_weight;
    }

    return weights;
}

} // namespace

std::vector<double> buildMutatedCellGenome_from_MM(
    const std::string& outputPath,
    const std::string& fileName,
    const std::string& mutationFile,
    const radiseq::GenomeRecords& reference,
    long ref_seq_length,
    NGSParameters& parameters,
    radiseq::GenomeRecords* mapped_records)
{
    // mutationFile is the human-readable truth-report path. Mutation JSON
    // input still comes from input_mutations_path in the parameter file.
    (void)ref_seq_length;

    const int number_of_chromosomes = parameters.get_number_chromo();
    if (number_of_chromosomes <= 0) {
        throw std::invalid_argument("number_chromo must be positive.");
    }

    const std::string input_mutations_path =
        *parameters.get_input_mutations_path();
    const std::string cell_name =
        std::filesystem::path(fileName).stem().string();
    const std::string output_mutations_path =
        *parameters.get_output_directory() + "/" +
        cell_name + "_mutations.json";
    const std::string output_fasta_path = outputPath + fileName;

    const bool loaded_existing_metadata = !input_mutations_path.empty();
    if (loaded_existing_metadata && !check_mutation_file(input_mutations_path))
        throw std::runtime_error("Invalid input_mutations_path: "+input_mutations_path);

    Cell_Metadata cell;

    if (loaded_existing_metadata) {
        cell = input_mutation_file(input_mutations_path);
        if(cell.reference_identity.is_null()){
            if(parameters.require_reference_identity())throw std::runtime_error("Legacy mutation JSON lacks reference identity");
            std::cerr<<"WARNING: legacy mutation JSON lacks reference identity; original reference cannot be verified\n";
        }else if(cell.reference_identity!=json::parse(parameters.get_reference_identity()))
            throw std::runtime_error("Mutation replay reference identity mismatch");
    }
    else {
        cell.cell_id = rng::random_id();
        cell.cdata_matrix = mutation_generator(parameters);
    }

    cell.reference_identity=json::parse(parameters.get_reference_identity());

    if (cell.cdata_matrix.size() !=
        static_cast<std::size_t>(number_of_chromosomes))
    {
        throw std::runtime_error(
            "Mutation metadata chromosome count does not match number_chromo."
        );
    }

    load_all_chromosomes(
        reference,
        cell.cdata_matrix
    );

    // Generated mutations may be resampled to avoid overlap. Positions from an
    // explicitly supplied JSON file are treated as fixed and overlap is an error.
    apply_local_mutations(
        cell.cdata_matrix,
        !loaded_existing_metadata
    );

    // Balanced translocations are applied after local mutations, including
    // Del-Ins donor deletions and recipient insertions.
    apply_balanced_translocations(cell.cdata_matrix);

    // At this point every mutation has a final absolute position, and
    // insertion sequences and translocation partner breakpoints are known.
    append_mutation_truth_report(
        cell,
        fileName,
        mutationFile
    );

    std::vector<double> weights =
        finalize_mutated_genome(
            output_fasta_path,
            cell.cdata_matrix,
            mapped_records
        );

    // Save final absolute positions and generated insertion bases, but omit the
    // full chromosome sequences from the JSON file.
    write_metadata_without_genome_sequences(
        cell,
        output_mutations_path
    );

    return weights;
}

std::string generateDNA(int n) { //generate random string for insertions
    const char bases[] = {'A', 'T', 'C', 'G'};
    std::string dna;

    if (n<0) throw std::invalid_argument("Negative insertion length");
    dna.reserve(n);
    for (int i = 0; i < n; ++i) dna += bases[rng::int_sample(0,3)];

    return dna;
}

std::string reverseComplement(const std::string& dna) { //generate rev-comp of a string
    std::string result;
    getReverseComplementarySeq(dna, result);
    return result;
}

std::string forwardComplement(const std::string& dna) { //generate rev-comp of a string
    std::string result;
    result.reserve(dna.size()); // avoid reallocations

    for (char c : dna) {
        switch (c) {
            case 'A': result += 'T'; break;
            case 'T': result += 'A'; break;
            case 'C': result += 'G'; break;
            case 'G': result += 'C'; break;
            default:  result += 'N';
        }
    }

    return result;
}