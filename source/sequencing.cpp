#include "sequencing.h"
#include "art_framework.h"
#include "bounded_queue.h"
#include "segment_context.h"
#include "fileio.h"
#include "random_generator.h"
#include "summary_report.h"
#include "support_functions.h"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <iostream>
#include <limits>
#include <memory>
#include <numeric>
#include <stdexcept>
#include <unordered_map>
#include <sys/mman.h>
#include <atomic>
#include <exception>
#include <map>
#include <mutex>
#include <thread>
#include <random>
#include <zlib.h>

namespace {
using Count = std::int64_t;
using Allocation = std::unordered_map<std::size_t, Count>;
constexpr Count batch_size = 4096;
constexpr int max_attempts = 100;

// Own the mapping and output handles, including on errors.
class GenomeMapping {
public:
    std::size_t size = 0;
    const char* data;
    explicit GenomeMapping(const std::string& path)
        : data(generateInputFileMemoryMap(path, size)) {}
    ~GenomeMapping() { if (size && data && data != MAP_FAILED) munmap(const_cast<char*>(data), size); }
    GenomeMapping(const GenomeMapping&) = delete;
};

class FastqWriter {
    gzFile file;
public:
    explicit FastqWriter(const std::string& path) : file(gzopen(path.c_str(), "wb3")) {
        if (!file) throw std::runtime_error("Cannot open FASTQ: " + path);
        gzbuffer(file, 1024 * 1024);
    }
    ~FastqWriter() { if (file) gzclose(file); }
    FastqWriter(const FastqWriter&) = delete;
    void write(const std::string& record) {
        if (record.empty()) return;
        std::size_t offset=0;
        while (offset < record.size()) {
            const auto n=static_cast<unsigned>(std::min<std::size_t>(record.size()-offset, 1U<<30));
            const int written=gzwrite(file, record.data()+offset,n);
            if (written<=0) throw std::runtime_error("FASTQ compression/write failed");
            offset+=static_cast<std::size_t>(written);
        }
    }
    void close() {
        auto handle = file;
        file = nullptr;
        if (gzclose(handle) != Z_OK) throw std::runtime_error("FASTQ close failed");
    }
};

Count read_count(long double value, bool round_to_nearest = false) {
    if (!std::isfinite(value) || value < 0 || value >= static_cast<long double>(std::numeric_limits<Count>::max()))
        throw std::runtime_error("Read count is outside the supported range");
    return static_cast<Count>(round_to_nearest ? std::round(value) : std::floor(value));
}

std::string cell_label(const std::string& name) {
    const auto dot = name.find_last_of('.');
    return name.substr(0, dot);
}

std::string fastq_record(ART& read, const std::string& id, int mate, int thread) {
    std::vector<short> quality;
    read.get_read_quality(quality, mate, thread);
    read.add_baseCall_error(quality, thread);
    const auto& sequence = *read.get_final_read_sequence(thread);
    std::string record = "@" + id + '\n' + sequence + "\n+\n";
    for (short q : quality) record += static_cast<char>(q + 33);
    record += '\n';
    return record;
}

struct SegmentTask { radiseq::SegmentContextPtr context; Count count=0; };
struct ReadJob { radiseq::SegmentContextPtr context; Count block=0, first=0, count=0; };
struct FastqBlock { Count block=0, generated=0; std::string r1,r2; };

// All four sequencing modes use this same engine. Each fragment gets one
// unique index; retries never create additional identifiers or orphan mates.
class SequencingEngine {
    NGSParameters& p;
    const bool paired;
    const int threads;
    ART r1, r2;
    std::mt19937 seed_source;
    int min_fragment = 1;
    std::vector<double> fragment_cdf;
public:
    explicit SequencingEngine(NGSParameters& parameters)
        : p(parameters), paired(p.get_paired_end_sequencing()), threads(p.get_number_of_threads()) {
        if (threads < 1 || p.get_read_length() < 1 || p.get_num_of_cells_to_sequence() < 1)
            throw std::runtime_error("Invalid sequencing configuration");
        if (rng::local_mt.size() < static_cast<std::size_t>(threads))
            throw std::runtime_error("RNG worker state not initialized");
        seed_source = rng::local_mt.front();
        r1.initialize_worker_storage(threads);
        if (paired) r2.initialize_worker_storage(threads);
        ART::initiate_read_generation(p.get_read_length(), std::max(1, p.get_GC_binSize()),
            p.get_fraction_nonFR_read_pairs(), p.get_read_artifacts_rate());
        ART::set_read_quality_distribution(*p.get_r1_quality_profile(), paired ? *p.get_r2_quality_profile() : "");
        r1.set_read_error_rates(p.get_insertion_error_rate_read1(), p.get_deletion_error_rate_read1());
        if (!paired) return;
        r2.set_read_error_rates(p.get_insertion_error_rate_read2(), p.get_deletion_error_rate_read2());
        if (p.get_is_fragment_distribution_from_file()) {
            auto dist = readFragmentSizeDist(p.get_fragment_size_distribution_path());
            min_fragment = dist.first;
            fragment_cdf = std::move(dist.second);
        } else {
            min_fragment = p.get_min_DNA_fragment_length();
            fragment_cdf = beta_distribution_proabalities(p.get_beta_of_beta_distribution(), min_fragment,
                p.get_max_DNA_fragment_length(), p.get_mode_DNA_fragment_length());
        }
        if (min_fragment < 1 || fragment_cdf.empty() ||
            std::any_of(fragment_cdf.begin(), fragment_cdf.end(), [](double w){return !std::isfinite(w) || w < 0;}) ||
            std::accumulate(fragment_cdf.begin(), fragment_cdf.end(), 0.0) <= 0)
            throw std::runtime_error("Invalid fragment distribution");
        std::partial_sum(fragment_cdf.begin(), fragment_cdf.end(), fragment_cdf.begin());
    }
    int reads_per_fragment() const { return paired ? 2 : 1; }

    // A loader, dispatcher, ART workers, and one ordered gzip writer share
    // bounded queues. Credits are returned only when blocks are written: this
    // bounds the reorder buffer even if an early block is slow.
    Count sequence_cell(const std::string& name, const std::string& prefix, double coverage,
                        const Allocation* allocation, FastqWriter& out1, FastqWriter* out2) {
        const std::string path = *p.get_output_directory() + "/temp/" + name;
        GenomeMapping genome(path);
        const auto capacity = std::max<std::size_t>(2,2*static_cast<std::size_t>(threads));
        BoundedQueue<SegmentTask> segments(2);
        BoundedQueue<ReadJob> work(capacity);
        BoundedQueue<FastqBlock> output(capacity);
        BoundedQueue<int> credits(capacity);
        for (std::size_t i=0;i<capacity;++i) credits.push(0);
        std::atomic<bool> failed{false};
        std::atomic<int> workers_left{threads};
        std::exception_ptr first_error;
        std::mutex error_mutex;
        Count requested=0, generated=0, submitted=0, written=0;
        const bool mda = !allocation && *p.get_coverage_distribution()=="mda";
        const auto seed_low=static_cast<std::uint64_t>(seed_source());
        const std::uint64_t seed = seed_low | (static_cast<std::uint64_t>(seed_source())<<32);
        auto close_all=[&]{ segments.close(); work.close(); output.close(); credits.close(); };
        auto fail=[&](std::exception_ptr e) {
            { std::lock_guard<std::mutex> lock(error_mutex); if (!first_error) first_error=e; }
            failed.store(true); close_all();
        };
        std::vector<std::thread> tasks;
        tasks.reserve(static_cast<std::size_t>(threads)+3);
        auto launch=[&](auto fn) {
            tasks.emplace_back([&,fn=std::move(fn)]() mutable {
                try { fn(); } catch (...) { fail(std::current_exception()); }
            });
        };
        try {
            launch([&]{
                std::map<Count,FastqBlock> pending;
                FastqBlock block;
                while (!failed.load() && output.pop(block)) {
                    pending.emplace(block.block,std::move(block));
                    auto it=pending.find(written);
                    while (it!=pending.end()) {
                        out1.write(it->second.r1);
                        if (paired) out2->write(it->second.r2);
                        generated+=it->second.generated;
                        pending.erase(it); ++written;
                        if (!credits.push(0)) return;
                        it=pending.find(written);
                    }
                }
                if (!failed.load() && !pending.empty()) throw std::runtime_error("Missing FASTQ block");
            });
            for (int worker=0;worker<threads;++worker) launch([&,worker]{
                ReadJob job;
                while (!failed.load() && work.pop(job)) {
                    // A block owns its random stream, independent of which
                    // worker dequeues it; output ordering is deterministic.
                    std::seed_seq job_seed{static_cast<unsigned>(seed),static_cast<unsigned>(seed>>32),
                        static_cast<unsigned>(job.block),static_cast<unsigned>(static_cast<std::uint64_t>(job.block)>>32),0x415254U};
                    rng::local_mt[worker].seed(job_seed);
                    FastqBlock block; block.block=job.block;
                    const auto estimate=static_cast<std::size_t>(job.count)*(2ULL*p.get_read_length()+96ULL);
                    block.r1.reserve(estimate); if (paired) block.r2.reserve(estimate);
                    for (Count i=0;i<job.count && !failed.load();++i) {
                        bool success=false;
                        for (int attempt=0;attempt<max_attempts && !success;++attempt) {
                            success=paired ? ART::generate_paired_reads_with_indel(*job.context,r1,r2,min_fragment,fragment_cdf,worker)
                                : r1.generate_read_with_indel(*job.context,worker);
                        }
                        if (!success) continue;
                        const std::string id=job.context->chromosome_id+"_read"+std::to_string(job.first+i);
                        block.r1+=fastq_record(r1,id+(paired ? "/1" : ""),1,worker);
                        if (paired) block.r2+=fastq_record(r2,id+"/2",2,worker);
                        ++block.generated;
                    }
                    if (!output.push(std::move(block))) break;
                }
                if (workers_left.fetch_sub(1)==1) output.close();
            });
            launch([&]{
                SegmentTask task;
                while (!failed.load() && segments.pop(task)) {
                    for (Count first=0;first<task.count;) {
                        int credit;
                        if (!credits.pop(credit)) return;
                        const Count n=std::min(batch_size,task.count-first);
                        if (!work.push(ReadJob{task.context,submitted,first,n})) return;
                        ++submitted; first+=n;
                    }
                }
                work.close();
            });
            launch([&]{
                std::size_t position=0, record=0, found=0;
                std::string seq,id;
                while (!failed.load() && getNextChromSeq_MM(genome.data,genome.size,position,seq,id,true)) {
                    ++record;
                    Count target=0;
                    if (allocation) {
                        const auto it=allocation->find(record);
                        if (it==allocation->end()) continue;
                        target=it->second; ++found;
                    } else {
                        const Count reads=read_count(static_cast<long double>(coverage)*seq.size()/p.get_read_length());
                        target=paired ? reads/2+reads%2 : reads;
                    }
                    if (!target) continue;
                    if (target>std::numeric_limits<Count>::max()-requested) throw std::runtime_error("Cell read target overflow");
                    requested+=target;
                    const auto space=id.find_first_of(" \t",1);
                    id=id.substr(1,space==std::string::npos ? std::string::npos : space-1);
                    radiseq::SegmentBuildOptions options;
                    options.read_length=p.get_read_length(); options.gc_bin_size=std::max(1,p.get_GC_binSize());
                    options.minimum_fragment_length=paired ? min_fragment : options.read_length;
                    options.use_mda=mda; options.requested_fragments=target; options.coverage_per_cell=coverage;
                    options.random_seed=seed; options.segment_index=record;
                    auto context=radiseq::build_segment_context(prefix+id+"_seg"+std::to_string(record),std::move(seq),options);
                    if (!context) { std::cerr<<"WARNING: skipping unsequenceable segment "<<id<<'\n'; continue; }
                    if (!segments.push(SegmentTask{std::move(context),target})) return;
                }
                if (!failed.load() && allocation && found!=allocation->size())
                    throw std::runtime_error("Bulk FASTA weights do not match records in "+name);
                segments.close();
            });
        } catch (...) { fail(std::current_exception()); }
        for (auto& task:tasks) task.join();
        if (first_error) std::rethrow_exception(first_error);
        if (submitted!=written) throw std::runtime_error("FASTQ block accounting mismatch");
        if (generated!=requested) std::cerr<<"WARNING: "<<name<<": generated "<<generated<<'/'<<requested<<" fragments after bounded retries\n";
        if (generated>std::numeric_limits<Count>::max()/reads_per_fragment()) throw std::runtime_error("Read count overflow");
        return generated*reads_per_fragment();
    }
};

// Retain bulk's random cell/chunk allocation and per-record length/GC weights,
// but use wide counters and only sample cells with nonzero usable weights.
std::vector<Allocation> allocate_bulk(NGSParameters& p, const std::vector<std::string>& cells,
    const std::vector<std::vector<double>>& weights, long reference_length, int reads_per_fragment) {
    if (weights.size() != cells.size() || cells.empty()) throw std::runtime_error("Invalid bulk cell weights");
    std::vector<Allocation> allocations(cells.size());
    std::vector<std::size_t> eligible;
    std::vector<std::vector<double>> normalized(weights.size());
    for (std::size_t c = 0; c < weights.size(); ++c) {
        // FASTA weights are stored as alternating header/sequence entries.
        for (std::size_t j = 1; j < weights[c].size(); j += 2) {
            const double w = weights[c][j];
            if (!std::isfinite(w) || w < 0) throw std::runtime_error("Invalid bulk segment weight");
            normalized[c].push_back(w);
        }
        const double sum = std::accumulate(normalized[c].begin(), normalized[c].end(), 0.0);
        if (sum > 0) {
            std::partial_sum(normalized[c].begin(), normalized[c].end(), normalized[c].begin());
            eligible.push_back(c);
        }
    }
    Count remaining = read_count(static_cast<long double>(p.get_total_read_coverage()) * reference_length / p.get_read_length(), true) / reads_per_fragment;
    if (remaining && eligible.empty()) throw std::runtime_error("No eligible bulk segments");
    const Count max_chunk = std::max<Count>(1, remaining / p.get_num_of_cells_to_sequence());
    while (remaining > 0) {
        const auto cell = eligible[rng::rand_int<std::size_t>(0, eligible.size()-1)];
        const Count chunk = rng::rand_int<Count>(1, std::min(remaining, max_chunk));
        const auto& cdf = normalized[cell];
        for (Count i = 0; i < chunk; ++i) {
            const auto draw = rng::rand_double(0.0, cdf.back());
            const auto entry = std::upper_bound(cdf.begin(), cdf.end(), draw);
            const auto record = std::min<std::size_t>(std::distance(cdf.begin(), entry), cdf.size()-1);
            ++allocations[cell][record + 1];
        }
        remaining -= chunk;
    }
    return allocations;
}
} // namespace

void single_cell_sequencing(NGSParameters& p, const std::vector<std::string>& cells) {
    SequencingEngine engine(p);
    const double coverage = p.get_total_read_coverage() * 0.5 / p.get_num_of_cells_to_sequence();
    for (std::size_t i = 0; i < cells.size(); ++i) {
        const std::string name = *p.get_output_fastq_filename_prefix() + "_" + std::to_string(i);
        const std::string base = *p.get_output_directory() + "/" + name;
        FastqWriter r1(base + "_R1.fastq.gz");
        std::unique_ptr<FastqWriter> r2;
        if (p.get_paired_end_sequencing()) r2 = std::make_unique<FastqWriter>(base + "_R2.fastq.gz");
        std::cout << "\n Sequencing of cell " << i+1 << " is in progress\n";
        const Count count = engine.sequence_cell(cells[i], "", coverage, nullptr, r1, r2.get());
        r1.close(); if (r2) r2->close();
        report_cells_sequenced.push_back(cells[i]);
        report_fastq_output.push_back(name);
        report_readsGenerated_perCell.push_back(count);
    }
}

void bulk_cell_sequencing(NGSParameters& p, const std::vector<std::string>& cells,
                          const std::vector<std::vector<double>>& weights, long reference_length) {
    SequencingEngine engine(p);
    const auto allocations = allocate_bulk(p, cells, weights, reference_length, engine.reads_per_fragment());
    const std::string base = *p.get_output_directory() + "/" + *p.get_output_fastq_filename_prefix();
    FastqWriter r1(base + "_R1.fastq.gz");
    std::unique_ptr<FastqWriter> r2;
    if (p.get_paired_end_sequencing()) r2 = std::make_unique<FastqWriter>(base + "_R2.fastq.gz");
    for (std::size_t i = 0; i < cells.size(); ++i) {
        if (allocations[i].empty()) continue;
        const Count count = engine.sequence_cell(cells[i], cell_label(cells[i]) + "_cell" + std::to_string(i) + "_", 0, &allocations[i], r1, r2.get());
        report_cells_sequenced.push_back(cells[i]);
        report_readsGenerated_perCell.push_back(count);
    }
    r1.close(); if (r2) r2->close();
    report_fastq_output.push_back(*p.get_output_fastq_filename_prefix());
}
