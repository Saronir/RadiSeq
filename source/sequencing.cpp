#include "sequencing.h"
#include "art_framework.h"
#include "base_call.h"
#include "bounded_queue.h"
#include "bulk_allocation.h"
#include "fasta_record_view.h"
#include "fastq_writer.h"
#include "fileio.h"
#include "random_generator.h"
#include "run_integrity.h"
#include "segment_byte_budget.h"
#include "segment_context.h"
#include "summary_report.h"
#include "support_functions.h"

#include <algorithm>
#include <array>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <exception>
#include <future>
#include <iostream>
#include <limits>
#include <map>
#include <memory>
#include <mutex>
#include <numeric>
#include <optional>
#include <random>
#include <stdexcept>
#include <string_view>
#include <sys/mman.h>

namespace {
int read_workers(NGSParameters& p) {
    const auto budget = p.get_pipeline_config().total_thread_budget;
    // A budget of one runs inline. With two to four threads the coordinator
    // loads, dispatches and writes. Larger budgets give each role a helper.
    if (budget == 0)
        return p.get_number_of_threads();
    if (budget == 1)
        return 1;
    if (budget < 5)
        return budget - 1;
    return budget - 4;
}
} // namespace

const char* radiseq::fastq_mode(NGSParameters& p) {
    const auto* value = std::getenv("RADISEQ_FASTQ_MODE");
    const auto budget = p.get_pipeline_config().total_thread_budget;
    if (value && std::string_view(value) == "parallel-gzip") {
        if (!p.get_induce_config().compress_output)
            throw std::invalid_argument("parallel-gzip requires compress_output = True");
        // Avoid the extra member boundaries when only one worker is available.
        return read_workers(p) > 1 ? "parallel-gzip" : "buffer";
    }
    // For paired plain output, write in order and overlap the two closes.
    // Fused, gzip and legacy worker configurations retain serial scheduling.
    const bool parallel_plain = budget >= 5 && !p.get_induce_config().compress_output;
    const std::string_view mode = value ? value : (parallel_plain ? "finish" : "buffer");
    const bool vectors = mode == "fd" || mode == "batch";
    if (mode != "buffer" && mode != "finish" && mode != "split" && !vectors)
        throw std::invalid_argument(
            "RADISEQ_FASTQ_MODE must be buffer, finish, split, fd, batch or parallel-gzip");
    if (!p.get_paired_end_sequencing() || budget == 1 || mode == "buffer")
        return "buffer";
    if (vectors)
        return parallel_plain ? (mode == "fd" ? "fd" : "batch") : "finish";
    // In fused mode the coordinator already owns dispatch and output.
    if (mode == "finish" || (budget > 1 && budget < 5))
        return "finish";
    return "split";
}

namespace {
using radiseq::FastqWriter;
using Count = radiseq::FragmentCount;
using Allocation = radiseq::BulkAllocation;

// The fallback for materialized FASTAs owns the mapping until loading finishes.
class GenomeMapping {
public:
    std::size_t size = 0;
    const char* data;

    explicit GenomeMapping(const std::string& path) : data(generateInputFileMemoryMap(path, size)) {}

    ~GenomeMapping() {
        if (size && data && data != MAP_FAILED)
            munmap(const_cast<char*>(data), size);
    }

    GenomeMapping(const GenomeMapping&) = delete;
};

Count read_count(long double value, bool round_to_nearest = false) {
    if (!std::isfinite(value) || value < 0 ||
        value >= static_cast<long double>(std::numeric_limits<Count>::max()))
        throw std::runtime_error("Read count is outside the supported range");
    const auto rounded = round_to_nearest ? std::round(value) : std::floor(value);
    if (rounded >= static_cast<long double>(std::numeric_limits<Count>::max()))
        throw std::runtime_error("Rounded read count is outside the supported range");
    return static_cast<Count>(rounded);
}

std::string cell_label(const std::string& name) {
    const auto dot = name.find_last_of('.');
    return name.substr(0, dot);
}

void append_fastq_record(radiseq::FastqBuffer& record, ART& read, const std::string& id, int mate,
                         bool paired, int thread, std::vector<short>& quality) {
    read.get_read_quality(quality, mate, thread);
    read.add_baseCall_error(quality, thread);
    const auto& sequence = *read.get_final_read_sequence(thread);
    record.append(id, mate, paired, sequence, quality);
}

// Keep the lease alive until the last alias to the immutable context dies.
// Field destruction order frees the context BEFORE releasing its byte credit.
struct AdmittedSegment {
    radiseq::SegmentByteBudget::Lease lease;
    radiseq::SegmentContextPtr context;
};

struct SegmentTask {
    radiseq::SegmentContextPtr context;
    Count count = 0;
};

struct ReadJob {
    radiseq::SegmentContextPtr context;
    Count block = 0, first = 0, count = 0;
    std::size_t slot = 0;
};

struct FastqBlock {
    Count block = 0, generated = 0;
    std::uint64_t attempts = 0;
    std::size_t slot = 0;
};

// Both single-cell and bulk WGS must use the same filenames and writer mode.
// A bulk output lives across cells, while single-cell outputs close after each cell.
struct FastqOutput {
    FastqWriter first;
    std::optional<FastqWriter> second;

    FastqOutput(const std::string& base, NGSParameters& params, std::string_view mode)
        : first(base + (params.get_induce_config().compress_output ? "_R1.fastq.gz" : "_R1.fastq"),
                params.get_pipeline_config().gzip_compression_level,
                params.get_induce_config().compress_output, mode) {
        if (params.get_paired_end_sequencing()) {
            const bool gzip = params.get_induce_config().compress_output;
            second.emplace(base + (gzip ? "_R2.fastq.gz" : "_R2.fastq"),
                           params.get_pipeline_config().gzip_compression_level, gzip, mode);
        }
    }

    void write(const radiseq::FastqPair& data) {
        first.write(data.r1.view());
        if (second)
            second->write(data.r2.view());
    }
};

std::size_t segment_bytes(std::size_t mib) {
    constexpr std::size_t unit = 1024 * 1024;
    if (mib > std::numeric_limits<std::size_t>::max() / unit)
        throw std::runtime_error("Segment memory budget exceeds addressable size");
    return mib * unit;
}

// Everything shared by the stages of one cell lives until all tasks join.
// Two independent limits apply. A segment lease covers its immutable input,
// and a slot credit covers one FASTQ block until both mates have been written.
struct CellPipeline {
    const std::uint64_t seed;
    const std::size_t capacity, wave;
    radiseq::SegmentByteBudget budget; // declared before all holders of leases
    BoundedQueue<SegmentTask> segments;
    BoundedQueue<ReadJob> work;
    BoundedQueue<FastqBlock> output;
    std::vector<radiseq::FastqPair> buffers;
    BoundedQueue<std::size_t> credits, mates;
    std::atomic<bool> failed{false};
    std::atomic<int> workers_left;

    // Each counter has a single writer. Read totals only after join().
    Count requested = 0, submitted = 0, written = 0, generated = 0, mates_written = 0;
    std::uint64_t attempts = 0;

    CellPipeline(const SequencingPipelineConfig& config, int threads, std::uint64_t seed)
        : seed(seed), capacity(config.max_inflight_blocks ? config.max_inflight_blocks : automatic_capacity(threads)),
          wave(std::min(capacity, output_capacity(config, threads))),
          budget(segment_bytes(config.segment_memory_budget_mib)),
          segments(config.segment_queue_capacity),
          work(config.work_queue_capacity ? config.work_queue_capacity : automatic_capacity(threads)),
          output(output_capacity(config, threads)), buffers(capacity), credits(capacity), mates(wave),
          workers_left(threads) {
        for (std::size_t slot = 0; slot < capacity; ++slot)
            credits.push(slot);
        tasks.reserve(static_cast<std::size_t>(threads) + 3);
    }

    void record(const FastqBlock& block) {
        generated += block.generated;
        attempts += block.attempts;
        ++written; // next expected ID, including entries held in a writev batch
    }

    // A blocked producer can otherwise wait forever after a writer failure.
    void fail(std::exception_ptr error) {
        {
            std::lock_guard<std::mutex> lock(error_mutex);
            if (!first_error)
                first_error = error;
        }
        failed.store(true);
        budget.close();
        segments.close();
        work.close();
        output.close();
        credits.close();
        mates.close();
    }

    template <class Function> void launch(radiseq::ThreadPool& pool, Function run) {
        tasks.emplace_back(pool.submit([this, run = std::move(run)] {
            try {
                run();
            } catch (...) {
                fail(std::current_exception());
            }
        }));
    }

    void join() {
        for (auto& task : tasks)
            task.get();
        if (first_error)
            std::rethrow_exception(first_error);
    }

private:
    static std::size_t automatic_capacity(int threads) {
        return 2 * static_cast<std::size_t>(threads);
    }

    static std::size_t output_capacity(const SequencingPipelineConfig& config, int threads) {
        return config.output_queue_capacity ? config.output_queue_capacity : automatic_capacity(threads);
    }

    std::vector<std::future<void>> tasks;
    std::exception_ptr first_error;
    std::mutex error_mutex;
};

// All four sequencing modes use this same engine. Each fragment gets one
// unique index; retries never create additional identifiers or orphan mates.
class SequencingEngine {
    NGSParameters& p;
    const bool paired;
    const int threads;
    const bool inline_mode, fused_mode;
    const std::string_view output_mode;
    const radiseq::GenomeRegistry* genomes;
    const SequencingPipelineConfig config;
    std::unique_ptr<radiseq::ThreadPool> own_pool;
    radiseq::ThreadPool* pool;
    ART r1, r2;
    rng::WorkerEngine seed_source;
    int min_fragment = 1;
    std::vector<double> fragment_cdf;

public:
    explicit SequencingEngine(NGSParameters& parameters, const radiseq::GenomeRegistry* registry,
                              radiseq::ThreadPool* shared_pool)
        : p(parameters), paired(p.get_paired_end_sequencing()), threads(read_workers(p)),
          inline_mode(p.get_pipeline_config().total_thread_budget == 1),
          fused_mode(p.get_pipeline_config().total_thread_budget > 1 &&
                     p.get_pipeline_config().total_thread_budget < 5),
          output_mode(radiseq::fastq_mode(p)), genomes(registry), config(p.get_pipeline_config()),
          pool(shared_pool) {
        const auto required =
            radiseq::pool_workers(p.get_number_of_threads(), config.total_thread_budget);
        if (!pool) {
            own_pool = std::make_unique<radiseq::ThreadPool>(required);
            pool = own_pool.get();
        }
        if (pool->size() != required)
            throw std::runtime_error("Sequencing pool size does not match thread budget");
        std::cout << "Sequencing threads: workers=" << threads
                  << " helpers=" << ((inline_mode || fused_mode) ? 0 : 3)
                  << " coordinator=" << (inline_mode ? 0 : 1)
                  << " total_thread_budget=" << config.total_thread_budget << '\n';
        if (threads < 1 || p.get_read_length() < 1 || p.get_num_of_cells_to_sequence() < 1)
            throw std::runtime_error("Invalid sequencing configuration");
        if (rng::local_mt.size() < static_cast<std::size_t>(threads))
            throw std::runtime_error("RNG worker state not initialized");
        seed_source = rng::local_mt.front();
        ART::initiate_read_generation(p.get_read_length(), std::max(1, p.get_GC_binSize()),
                                      p.get_fraction_nonFR_read_pairs(), p.get_read_artifacts_rate());
        r1.initialize_worker_storage(threads);
        if (paired)
            r2.initialize_worker_storage(threads);
        ART::set_read_quality_distribution(*p.get_r1_quality_profile(),
                                           paired ? *p.get_r2_quality_profile() : "");
        r1.set_read_error_rates(p.get_insertion_error_rate_read1(), p.get_deletion_error_rate_read1());
        if (!paired)
            return;
        r2.set_read_error_rates(p.get_insertion_error_rate_read2(), p.get_deletion_error_rate_read2());
        if (p.get_is_fragment_distribution_from_file()) {
            auto dist = readFragmentSizeDist(p.get_fragment_size_distribution_path());
            min_fragment = dist.first;
            fragment_cdf = std::move(dist.second);
        } else {
            min_fragment = p.get_min_DNA_fragment_length();
            fragment_cdf = beta_distribution_proabalities(p.get_beta_of_beta_distribution(),
                                                          min_fragment, p.get_max_DNA_fragment_length(),
                                                          p.get_mode_DNA_fragment_length());
        }
        if (min_fragment < 1 || fragment_cdf.empty() ||
            std::any_of(
                fragment_cdf.begin(), fragment_cdf.end(),
                [](double w) { return !std::isfinite(w) || w < 0; }) ||
            std::accumulate(fragment_cdf.begin(), fragment_cdf.end(), 0.0) <= 0)
            throw std::runtime_error("Invalid fragment distribution");
        std::partial_sum(fragment_cdf.begin(), fragment_cdf.end(), fragment_cdf.begin());
    }

    FastqOutput open_output(const std::string& base) const { return FastqOutput(base, p, output_mode); }

    // All tasks have joined. Await both closes, even if one fails, before
    // publishing either mate or allowing its handle to go out of scope.
    void finish(FastqOutput& files) {
        auto& first = files.first;
        auto& second = files.second;
        if (second && output_mode != "buffer") {
            auto future = pool->submit([&second] { second->seal(); });
            try {
                first.seal();
            } catch (...) {
                future.wait();
                throw;
            }
            future.get();
        } else {
            first.seal();
            if (second)
                second->seal();
        }
        first.publish();
        if (second)
            second->publish();
    }

    int reads_per_fragment() const { return paired ? 2 : 1; }

    // The coordinator owns all submissions. A worker never waits on a task
    // it submitted to the same pool. Join even on a partial launch failure.
    Count sequence_cell(const std::string& name, const std::string& prefix, double coverage,
                        const Allocation* allocation, FastqOutput& files) {
        // Two separate statements fix the draw order on every compiler.
        const auto low = static_cast<std::uint64_t>(seed_source());
        const auto high = static_cast<std::uint64_t>(seed_source());
        CellPipeline cell(config, threads, low | (high << 32));
        if (inline_mode) {
            run_inline(cell, files, name, prefix, coverage, allocation);
        } else {
            try {
                if (!fused_mode)
                    cell.launch(*pool, [&] { write_blocks(cell, files); });
                for (int worker = 0; worker < threads; ++worker)
                    cell.launch(*pool, [&, worker] { read_worker(cell, worker); });

                if (fused_mode) {
                    run_fused(cell, files, name, prefix, coverage, allocation);
                } else {
                    cell.launch(*pool, [&] { dispatch(cell); });
                    cell.launch(*pool, [&] {
                        load_segments(cell, name, prefix, coverage, allocation, [&](SegmentTask task) {
                            return cell.segments.push(std::move(task));
                        });
                        cell.segments.close();
                    });
                    if (output_mode == "split")
                        write_mates(cell, *files.second);
                }
            } catch (...) {
                cell.fail(std::current_exception());
            }
            cell.join();
        }
        return check_totals(cell, name);
    }

private:
    FastqBlock generate_block(CellPipeline& cell, const ReadJob& job, int worker,
                              std::vector<short>& quality) {
        // A block owns its random stream, independent of which
        // worker dequeues it; output ordering is deterministic.
        std::seed_seq job_seed{static_cast<unsigned>(cell.seed), static_cast<unsigned>(cell.seed >> 32),
                               static_cast<unsigned>(job.block),
                               static_cast<unsigned>(static_cast<std::uint64_t>(job.block) >> 32),
                               0x415254U};
        rng::local_mt[worker].seed_read(job_seed, radiseq::basecall::active().apply != nullptr);
        FastqBlock block;
        block.block = job.block;
        block.slot = job.slot;
        auto& buffer = cell.buffers[job.slot];
        const auto bytes = 2ULL * p.get_read_length() + 96ULL;
        if (job.count > std::numeric_limits<std::size_t>::max() / bytes)
            throw std::length_error("FASTQ block estimate overflow");
        const auto estimate = static_cast<std::size_t>(job.count * bytes);
        buffer.r1.reset(estimate);
        if (paired)
            buffer.r2.reset(estimate);
        for (Count i = 0; i < job.count && !cell.failed.load(); ++i) {
            if ((i & 255) == 0)
                radiseq::check_interrupted();
            bool success = false;
            for (int attempt = 0;
                 attempt < config.max_attempts_per_fragment && !success && !cell.failed.load();
                 ++attempt) {
                ++block.attempts;
                success = paired ? ART::generate_paired_reads_with_indel(
                                       *job.context, r1, r2, min_fragment, fragment_cdf, worker)
                                 : r1.generate_read_with_indel(*job.context, worker);
            }
            if (!success) {
                if (config.maximum_fraction_failed_fragments == 0 && !cell.failed.load())
                    throw std::runtime_error("Fragment retry limit exhausted: " +
                                             job.context->chromosome_id);
                continue;
            }
            const std::string id = job.context->chromosome_id + "_read" + std::to_string(job.first + i);
            append_fastq_record(buffer.r1, r1, id, 1, paired, worker, quality);
            if (paired)
                append_fastq_record(buffer.r2, r2, id, 2, true, worker, quality);
            ++block.generated;
        }
        return block;
    }

    // A materialized FASTA and an edit map share the same admission path.
    // Reserve bytes before materializing bases, then tie the lease to all jobs.
    template <class Consume>
    void load_segments(CellPipeline& cell, const std::string& name, const std::string& prefix,
                       double coverage, const Allocation* allocation, Consume consume) {
        const std::string path = *p.get_output_directory() + "/temp/" + name;
        const radiseq::GenomeRecords* records = nullptr;
        if (genomes) {
            const auto it = genomes->find(name);
            if (it != genomes->end())
                records = &it->second;
        }
        std::unique_ptr<GenomeMapping> genome;
        if (!records)
            genome = std::make_unique<GenomeMapping>(path);
        const bool mda = !allocation && *p.get_coverage_distribution() == "mda";
        std::size_t position = 0, record = 0, found = 0;
        radiseq::FastaRecordView view;
        while (!cell.failed.load()) {
            radiseq::check_interrupted();
            const radiseq::GenomeRecord* mapped = nullptr;
            if (records) {
                if (record == records->size())
                    break;
                mapped = &(*records)[record];
                view.id = mapped->id;
                view.bases = mapped->sequence.size();
            } else if (!radiseq::next_fasta_record(genome->data, genome->size, position, view))
                break;
            ++record;
            Count target = 0;
            if (allocation) {
                const auto it = allocation->find(record);
                if (it == allocation->end())
                    continue;
                target = it->second;
                ++found;
            } else {
                const Count reads =
                    read_count(static_cast<long double>(coverage) * view.bases / p.get_read_length());
                target = paired ? reads / 2 + reads % 2 : reads;
            }
            if (!target)
                continue;
            if (target > std::numeric_limits<Count>::max() - cell.requested)
                throw std::runtime_error("Cell read target overflow");
            cell.requested += target;

            radiseq::SegmentBuildOptions options;
            options.read_length = p.get_read_length();
            options.gc_bin_size = std::max(1, p.get_GC_binSize());
            options.minimum_fragment_length = paired ? min_fragment : options.read_length;
            options.use_mda = mda;
            options.requested_fragments = target;
            options.coverage_per_cell = coverage;
            options.random_seed = cell.seed;
            options.segment_index = record;
            const auto suffix = "_seg" + std::to_string(record);
            const auto label_size = prefix.size() + view.id.size() + suffix.size();
            auto lease =
                cell.budget.acquire(radiseq::planned_segment_bytes(view.bases, label_size, options));
            if (!lease)
                return;
            std::string label(label_size, '\0');
            std::copy(prefix.begin(), prefix.end(), label.begin());
            std::copy(view.id.begin(), view.id.end(), label.begin() + prefix.size());
            std::copy(suffix.begin(), suffix.end(), label.begin() + prefix.size() + view.id.size());
            auto context = radiseq::build_segment_context(
                std::move(label),
                mapped ? mapped->sequence.materialize() : view.materialize(genome->data), options);
            if (!context ||
                (paired && context->sequence.size() < static_cast<std::size_t>(min_fragment)) ||
                (paired && fragment_cdf[std::min(fragment_cdf.size() - 1,
                                                 context->sequence.size() - min_fragment)] <= 0)) {
                if (config.maximum_fraction_failed_fragments == 0)
                    throw std::runtime_error("Unsequenceable segment: " + std::string(view.id));
                std::cerr << "WARNING: skipping unsequenceable segment " << view.id << '\n';
                continue;
            }
            if (radiseq::owned_segment_bytes(*context) > lease->bytes())
                throw std::runtime_error("Segment allocation exceeded its planned reservation");
            auto owner = std::make_shared<AdmittedSegment>(
                AdmittedSegment{std::move(*lease), std::move(context)});
            radiseq::SegmentContextPtr admitted(owner, owner->context.get());
            owner.reset();
            if (!consume(SegmentTask{std::move(admitted), target}))
                return;
        }
        if (!cell.failed.load() && allocation && found != allocation->size())
            throw std::runtime_error("Bulk FASTA weights do not match records in " + name);
    }

    void read_worker(CellPipeline& cell, int worker) {
        ReadJob job;
        std::optional<radiseq::GzipMembers> encoder;
        if (output_mode == "parallel-gzip")
            encoder.emplace(config.gzip_compression_level);
        std::vector<short> quality;
        quality.reserve(p.get_read_length());
        while (!cell.failed.load() && cell.work.pop(job)) {
            auto block = generate_block(cell, job, worker, quality);
            // No output block needs the genome. Drop the reference before
            // blocking on the writer or waiting for the next job.
            job.context.reset();
            if (encoder) {
                if (cell.failed.load())
                    break;
                auto& data = cell.buffers[block.slot];
                radiseq::check_interrupted();
                encoder->encode(data.r1);
                if (paired)
                    encoder->encode(data.r2);
            }
            if (!cell.output.push(std::move(block)))
                break;
        }
        if (cell.workers_left.fetch_sub(1) == 1)
            cell.output.close();
    }

    void run_inline(CellPipeline& cell, FastqOutput& files, const std::string& name,
                    const std::string& prefix, double coverage, const Allocation* allocation) {
        std::vector<short> quality;
        quality.reserve(p.get_read_length());
        load_segments(cell, name, prefix, coverage, allocation, [&](SegmentTask task) {
            for (Count first = 0; first < task.count;) {
                const Count n =
                    std::min(static_cast<Count>(config.fragments_per_job), task.count - first);
                auto block =
                    generate_block(cell, ReadJob{task.context, cell.submitted, first, n}, 0, quality);
                files.write(cell.buffers[block.slot]);
                cell.record(block);
                ++cell.submitted;
                first += n;
            }
            return true;
        });
    }

    // The coordinator submits one wave and drains it before reusing slots.
    // Limiting the wave to the output queue capacity prevents a circular wait.
    void run_fused(CellPipeline& cell, FastqOutput& files, const std::string& name,
                   const std::string& prefix, double coverage, const Allocation* allocation) {
        load_segments(cell, name, prefix, coverage, allocation, [&](SegmentTask task) {
            for (Count first = 0; first < task.count && !cell.failed.load();) {
                std::size_t count = 0;
                while (count < cell.wave && first < task.count) {
                    const Count n =
                        std::min(static_cast<Count>(config.fragments_per_job), task.count - first);
                    if (!cell.work.push(ReadJob{task.context, cell.submitted, first, n, count}))
                        return false;
                    ++cell.submitted;
                    ++count;
                    first += n;
                }
                std::vector<FastqBlock> pending;
                pending.reserve(count);
                for (std::size_t i = 0; i < count; ++i) {
                    FastqBlock block;
                    if (!cell.output.pop(block))
                        return false;
                    pending.push_back(std::move(block));
                }
                if (config.preserve_block_order)
                    std::sort(pending.begin(), pending.end(),
                              [](const auto& a, const auto& b) { return a.block < b.block; });
                for (auto& block : pending) {
                    files.write(cell.buffers[block.slot]);
                    cell.record(block);
                }
            }
            return !cell.failed.load();
        });
        cell.work.close();
    }

    void dispatch(CellPipeline& cell) {
        SegmentTask task;
        while (!cell.failed.load() && cell.segments.pop(task)) {
            for (Count first = 0; first < task.count;) {
                std::size_t credit;
                if (!cell.credits.pop(credit))
                    return;
                const Count n =
                    std::min(static_cast<Count>(config.fragments_per_job), task.count - first);
                if (!cell.work.push(ReadJob{task.context, cell.submitted, first, n, credit}))
                    return;
                ++cell.submitted;
                first += n;
            }
            task.context.reset(); // release before blocking on segments.pop
        }
        cell.work.close();
    }

    // Only this task orders completed blocks. Each slot remains occupied
    // until the final writer returns its ID to the credit queue.
    void write_blocks(CellPipeline& cell, FastqOutput& files) {
        const bool split = output_mode == "split";
        std::map<Count, FastqBlock> pending;
        // Keep generation jobs and seed boundaries fixed. Only the
        // ordered writer retains these slots. Never wait for more
        // blocks than can be in flight, even with a single credit.
        constexpr std::size_t max_group = 12;
        const bool vectors = output_mode == "fd" || output_mode == "batch";
        const auto limit =
            output_mode == "batch" ? std::clamp<std::size_t>(cell.capacity / 2, 1, max_group) : 1;
        std::array<iovec, max_group> left, right;
        std::array<std::size_t, max_group> slots;
        std::size_t used = 0;
        auto flush = [&] {
            if (!used)
                return true;
            files.first.write_vectors(left.data(), static_cast<int>(used));
            files.second->write_vectors(right.data(), static_cast<int>(used));
            for (std::size_t i = 0; i < used; ++i)
                if (!cell.credits.push(slots[i]))
                    return false;
            used = 0;
            return true;
        };
        auto emit = [&](const FastqBlock& ready) {
            const auto& data = cell.buffers[ready.slot];
            cell.record(ready);
            if (vectors) {
                const auto a = data.r1.view(), b = data.r2.view();
                left[used] = {const_cast<char*>(a.data()), a.size()};
                right[used] = {const_cast<char*>(b.data()), b.size()};
                slots[used++] = ready.slot;
                return used < limit || flush();
            }
            files.first.write(data.r1.view());
            if (paired && !split)
                files.second->write(data.r2.view());
            // Once queued, this slot belongs to the coordinator.
            return split ? cell.mates.push(ready.slot) : cell.credits.push(ready.slot);
        };
        FastqBlock block;
        while (!cell.failed.load() && cell.output.pop(block)) {
            if (!config.preserve_block_order || block.block == cell.written) {
                if (!emit(block))
                    return;
            } else {
                pending.emplace(block.block, block);
            }
            while (!pending.empty() && pending.begin()->first == cell.written) {
                if (!emit(pending.begin()->second))
                    return;
                pending.erase(pending.begin());
            }
        }
        if (!cell.failed.load() && !pending.empty())
            throw std::runtime_error("Missing FASTQ block");
        if (!cell.failed.load() && !flush())
            return;
        cell.mates.close();
    }

    // The coordinator consumes the exact order chosen for R1, even if
    // completion-order output is enabled.
    void write_mates(CellPipeline& cell, FastqWriter& mate) {
        std::size_t slot;
        while (!cell.failed.load() && cell.mates.pop(slot)) {
            mate.write(cell.buffers[slot].r2.view());
            ++cell.mates_written;
            if (!cell.credits.push(slot))
                break;
        }
    }

    Count check_totals(const CellPipeline& cell, const std::string& name) const {
        const auto memory = cell.budget.stats();
        if (memory.live || memory.contexts)
            throw std::runtime_error("Segment budget accounting mismatch");
        report_peak_segment_bytes = std::max(report_peak_segment_bytes, memory.peak);
        report_peak_segment_contexts = std::max(report_peak_segment_contexts, memory.peak_contexts);
        report_segment_budget_waits += memory.waits;
        std::cout << "Segment memory accounting: " << name
                  << " budget_bytes=" << segment_bytes(config.segment_memory_budget_mib)
                  << " peak_charged_bytes=" << memory.peak << " peak_contexts=" << memory.peak_contexts
                  << " waits=" << memory.waits << " live_bytes=" << memory.live << '\n';
        if (output_mode == "split" && cell.mates_written != cell.written)
            throw std::runtime_error("FASTQ mate accounting mismatch");
        if (cell.submitted != cell.written)
            throw std::runtime_error("FASTQ block accounting mismatch");
        std::cout << "Sequencing accounting: " << name << " requested=" << cell.requested
                  << " generated=" << cell.generated << " failed=" << cell.requested - cell.generated
                  << " attempts=" << cell.attempts << '\n';
        if (cell.generated != cell.requested) {
            const long double fraction =
                static_cast<long double>(cell.requested - cell.generated) / cell.requested;
            if (fraction > config.maximum_fraction_failed_fragments || cell.generated == 0)
                throw std::runtime_error("Sequencing coverage failure: " + name + " generated " +
                                         std::to_string(cell.generated) + "/" +
                                         std::to_string(cell.requested) + " fragments");
            std::cerr << "WARNING: accepted fragment deficit for " << name << '\n';
        }
        if (cell.generated > std::numeric_limits<Count>::max() / reads_per_fragment())
            throw std::runtime_error("Read count overflow");
        return cell.generated * reads_per_fragment();
    }
};

// Preserve the existing coverage convention and complete paired fragments.
std::vector<Allocation> allocate_bulk(NGSParameters& p, const std::vector<std::string>& cells,
                                      const std::vector<std::vector<double>>& weights,
                                      long reference_length, int reads_per_fragment) {
    if (weights.size() != cells.size() || cells.empty())
        throw std::runtime_error("Invalid bulk cell weights");
    const auto total = read_count(static_cast<long double>(p.get_total_read_coverage()) *
                                      reference_length / p.get_read_length(),
                                  true) /
                       reads_per_fragment;
    const auto start = std::chrono::steady_clock::now();
    auto allocations = radiseq::allocate_bulk_fragments(
        weights, total, p.get_num_of_cells_to_sequence(), rng::local_mt.front());
    const auto seconds =
        std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
    std::cout << "Bulk multinomial allocation: fragments=" << total << " seconds=" << seconds << '\n';
    return allocations;
}
} // namespace

void single_cell_sequencing(NGSParameters& p, const std::vector<std::string>& cells,
                            const radiseq::GenomeRegistry* genomes, radiseq::ThreadPool* pool) {
    SequencingEngine engine(p, genomes, pool);
    const double coverage = p.get_total_read_coverage() * 0.5 / p.get_num_of_cells_to_sequence();
    for (std::size_t i = 0; i < cells.size(); ++i) {
        const std::string name = *p.get_output_fastq_filename_prefix() + "_" + std::to_string(i);
        const std::string base = *p.get_output_directory() + "/" + name;
        auto files = engine.open_output(base);
        std::cout << "\n Sequencing of cell " << i + 1 << " is in progress\n";
        const Count count = engine.sequence_cell(cells[i], "", coverage, nullptr, files);
        engine.finish(files);
        report_cells_sequenced.push_back(cells[i]);
        report_fastq_output.push_back(name);
        report_readsGenerated_perCell.push_back(count);
        report_selected_cell_reads.push_back(count);
    }
}

void bulk_cell_sequencing(NGSParameters& p, const std::vector<std::string>& cells,
                          const std::vector<std::vector<double>>& weights, long reference_length,
                          const radiseq::GenomeRegistry* genomes, radiseq::ThreadPool* pool) {
    SequencingEngine engine(p, genomes, pool);
    const auto allocations =
        allocate_bulk(p, cells, weights, reference_length, engine.reads_per_fragment());
    const std::string base = *p.get_output_directory() + "/" + *p.get_output_fastq_filename_prefix();
    auto files = engine.open_output(base);
    for (std::size_t i = 0; i < cells.size(); ++i) {
        if (allocations[i].empty()) {
            report_selected_cell_reads.push_back(0);
            continue;
        }
        const Count count =
            engine.sequence_cell(cells[i], cell_label(cells[i]) + "_cell" + std::to_string(i) + "_", 0,
                                 &allocations[i], files);
        report_cells_sequenced.push_back(cells[i]);
        report_readsGenerated_perCell.push_back(count);
        report_selected_cell_reads.push_back(count);
    }
    engine.finish(files);
    report_fastq_output.push_back(*p.get_output_fastq_filename_prefix());
}
