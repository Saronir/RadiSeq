#include "fastq_buffer.h"
#include "fastq_gzip.h"
#include "fastq_writev.h"
#include <array>
#include "base_call.h"
#include "sequencing.h"
#include "run_integrity.h"
#include <fstream>
#include <unistd.h>
#include <cerrno>
#include <cstring>
#include "art_framework.h"
#include "bounded_queue.h"
#include "segment_byte_budget.h"
#include "fasta_record_view.h"
#include "bulk_allocation.h"
#include <chrono>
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
#include <optional>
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
#include <cstdio>
#include <cstdlib>

namespace {
int read_workers(NGSParameters& p) {
    const auto budget=p.get_pipeline_config().total_thread_budget;
    return budget ? std::max(1,budget-(budget<5 ? 1 : 4)) : p.get_number_of_threads();
}
}

const char* radiseq::fastq_mode(NGSParameters& p) {
    const auto* value=std::getenv("RADISEQ_FASTQ_MODE");
    const auto budget=p.get_pipeline_config().total_thread_budget;
    if(value && std::string_view(value)=="parallel-gzip") {
        if(!p.get_induce_config().compress_output)
            throw std::invalid_argument("parallel-gzip requires compress_output = True");
        // Avoid the extra member boundaries when only one worker is available.
        return read_workers(p) > 1 ? "parallel-gzip" : "buffer";
    }
    // The 7700X sweep favored serial writes followed by parallel closing.
    // Fused, gzip and legacy worker configurations retain serial scheduling.
    const bool parallel_plain=budget>=5 && !p.get_induce_config().compress_output;
    const std::string_view mode=value ? value : (parallel_plain ? "finish" : "buffer");
    const bool vectors=mode=="fd" || mode=="batch";
    if(mode!="buffer" && mode!="finish" && mode!="split" && !vectors)
        throw std::invalid_argument("RADISEQ_FASTQ_MODE must be buffer, finish, split, fd, batch or parallel-gzip");
    if(!p.get_paired_end_sequencing() || budget==1 || mode=="buffer") return "buffer";
    if(vectors) return parallel_plain ? (mode=="fd" ? "fd" : "batch") : "finish";
    // In fused mode the coordinator already owns dispatch and output.
    if(mode=="finish" || (budget>1 && budget<5)) return "finish";
    return "split";
}

namespace {
using Count = radiseq::FragmentCount;
using Allocation = radiseq::BulkAllocation;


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

// Each writer owns a private partial file. This also protects callers of the
// sequencing API that do not use the main program's run transaction.
class FastqWriter {
    gzFile file=nullptr;
    std::ofstream plain;
    int raw=-1;
    int empty_gzip_level=-1;
    std::string path,part;
public:
    explicit FastqWriter(const std::string& filename,int level,bool compress,std::string_view mode)
        : path(filename) {
        std::string pattern=path+".part.XXXXXX";
        std::vector<char> name(pattern.begin(),pattern.end());name.push_back(0);
        int fd=mkstemp(name.data());
        if(fd<0)throw std::runtime_error("Cannot create partial FASTQ: "+path);
        part=name.data();
        if(mode=="parallel-gzip"){
            raw=fd;
            empty_gzip_level=level;
            return;
        }
        if(compress){
            file=gzdopen(fd,("wb"+std::to_string(level)).c_str());
            if(!file){::close(fd);std::remove(part.c_str());throw std::runtime_error("Cannot open FASTQ: "+path);}
            gzbuffer(file,1024*1024);
        }else{
            if(mode=="fd" || mode=="batch") { raw=fd; return; }
            ::close(fd);plain.open(part,std::ios::binary);
            if(!plain){std::remove(part.c_str());throw std::runtime_error("Cannot open FASTQ: "+path);}
        }
    }
    ~FastqWriter(){if(raw>=0)::close(raw);if(file)gzclose(file);if(plain.is_open())plain.close();if(!part.empty())std::remove(part.c_str());}
    FastqWriter(const FastqWriter&)=delete;
    void write(std::string_view record){
        radiseq::check_interrupted();
        if(raw>=0){
            iovec member{const_cast<char*>(record.data()),record.size()};
            write_vectors(&member,1);
            empty_gzip_level=-1;
            return;
        }
        if(plain.is_open()){plain.write(record.data(),static_cast<std::streamsize>(record.size()));if(!plain)throw std::runtime_error("FASTQ write failed");return;}
        std::size_t offset=0;while(offset<record.size()){
            const auto n=static_cast<unsigned>(std::min<std::size_t>(record.size()-offset,1U<<30));
            const int written=gzwrite(file,record.data()+offset,n);if(written<=0)throw std::runtime_error("FASTQ compression/write failed");offset+=static_cast<std::size_t>(written);
        }
    }
    void write_vectors(iovec* buffers,int count) {
        radiseq::write_all_vectors(buffers,count,
            [this](iovec* vec,int n){ return ::writev(raw,vec,n); },
            []{radiseq::check_interrupted();});
    }
    void seal(){
        if(empty_gzip_level>=0) {
            radiseq::FastqBuffer empty;
            radiseq::GzipMembers(empty_gzip_level).encode(empty);
            write(empty.view());
        }
        if(raw>=0) {
            const int fd=raw;
            raw=-1; // Never retry a failed close on a possibly recycled descriptor.
            if(::close(fd)!=0) throw std::runtime_error("FASTQ close failed");
            return;
        }
        if(file){auto handle=file;file=nullptr;if(gzclose(handle)!=Z_OK)throw std::runtime_error("FASTQ close failed");}
        else{plain.close();if(!plain)throw std::runtime_error("FASTQ close failed");}
    }
    void publish(){
        if(::link(part.c_str(),path.c_str())!=0)throw std::runtime_error("Cannot publish FASTQ without overwriting: "+path+": "+std::strerror(errno));
        if(std::remove(part.c_str())!=0)throw std::runtime_error("Cannot remove partial FASTQ link: "+part);
        part.clear();
    }
};

Count read_count(long double value, bool round_to_nearest = false) {
    if (!std::isfinite(value) || value < 0 || value >= static_cast<long double>(std::numeric_limits<Count>::max()))
        throw std::runtime_error("Read count is outside the supported range");
    const auto rounded=round_to_nearest ? std::round(value) : std::floor(value);
    if(rounded>=static_cast<long double>(std::numeric_limits<Count>::max()))
        throw std::runtime_error("Rounded read count is outside the supported range");
    return static_cast<Count>(rounded);
}

std::string cell_label(const std::string& name) {
    const auto dot = name.find_last_of('.');
    return name.substr(0, dot);
}

void append_fastq_record(radiseq::FastqBuffer& record, ART& read, const std::string& id, int mate, bool paired, int thread, std::vector<short>& quality) {
    read.get_read_quality(quality, mate, thread);
    read.add_baseCall_error(quality, thread);
    const auto& sequence = *read.get_final_read_sequence(thread);
    record.append(id,mate,paired,sequence,quality);
}

// Keep the lease alive until the last alias to the immutable context dies.
// Field destruction order frees the context BEFORE releasing its byte credit.
struct AdmittedSegment {
    radiseq::SegmentByteBudget::Lease lease;
    radiseq::SegmentContextPtr context;
};
struct SegmentTask { radiseq::SegmentContextPtr context; Count count=0; };
struct ReadJob { radiseq::SegmentContextPtr context; Count block=0, first=0, count=0; std::size_t slot=0; };
struct FastqBlock { Count block=0, generated=0; std::uint64_t attempts=0; std::size_t slot=0; };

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
    explicit SequencingEngine(NGSParameters& parameters,const radiseq::GenomeRegistry* registry,radiseq::ThreadPool* shared_pool)
        : p(parameters), paired(p.get_paired_end_sequencing()),
          threads(read_workers(p)),
          inline_mode(p.get_pipeline_config().total_thread_budget==1),
          fused_mode(p.get_pipeline_config().total_thread_budget>1 && p.get_pipeline_config().total_thread_budget<5),
          output_mode(radiseq::fastq_mode(p)), genomes(registry), config(p.get_pipeline_config()), pool(shared_pool) {
        const auto required=radiseq::pool_workers(p.get_number_of_threads(),config.total_thread_budget);
        if(!pool) {own_pool=std::make_unique<radiseq::ThreadPool>(required);pool=own_pool.get();}
        if(pool->size()!=required) throw std::runtime_error("Sequencing pool size does not match thread budget");
        std::cout<<"Sequencing threads: workers="<<threads<<" helpers="<<((inline_mode||fused_mode)?0:3)
                 <<" coordinator="<<(inline_mode?0:1)<<" total_thread_budget="<<config.total_thread_budget<<'\n';
        if (threads < 1 || p.get_read_length() < 1 || p.get_num_of_cells_to_sequence() < 1)
            throw std::runtime_error("Invalid sequencing configuration");
        if (rng::local_mt.size() < static_cast<std::size_t>(threads))
            throw std::runtime_error("RNG worker state not initialized");
        seed_source = rng::local_mt.front();
        ART::initiate_read_generation(p.get_read_length(), std::max(1, p.get_GC_binSize()),
            p.get_fraction_nonFR_read_pairs(), p.get_read_artifacts_rate());
        r1.initialize_worker_storage(threads);
        if (paired) r2.initialize_worker_storage(threads);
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
    // No nested pool submission. All sequencing work has joined before
    // either stream is sealed. Always join the second close on failure.
    void finish(FastqWriter& first,FastqWriter* second) {
        if(second && output_mode!="buffer"){
            auto future=pool->submit([second]{second->seal();});
            try { first.seal(); }
            catch(...) { future.wait(); throw; }
            future.get();
        } else {
            first.seal();
            if(second) second->seal();
        }
        first.publish();
        if(second) second->publish();
    }
    int reads_per_fragment() const { return paired ? 2 : 1; }

    // A loader, dispatcher, ART workers, and one ordered gzip writer share
    // bounded queues. Credits are returned only when blocks are written: this
    // bounds the reorder buffer even if an early block is slow.
    Count sequence_cell(const std::string& name, const std::string& prefix, double coverage,
                        const Allocation* allocation, FastqWriter& out1, FastqWriter* out2) {
        const std::string path = *p.get_output_directory() + "/temp/" + name;
        const radiseq::GenomeRecords* records=nullptr;
        if(genomes) {
            const auto it=genomes->find(name);
            if(it!=genomes->end()) records=&it->second;
        }
        std::unique_ptr<GenomeMapping> genome;
        if(!records) genome=std::make_unique<GenomeMapping>(path);
        const auto automatic = std::max<std::size_t>(2,2*static_cast<std::size_t>(threads));
        const auto capacity = config.max_inflight_blocks ? config.max_inflight_blocks : automatic;
        constexpr std::size_t mib=1024*1024;
        if(config.segment_memory_budget_mib>std::numeric_limits<std::size_t>::max()/mib)
            throw std::runtime_error("Segment memory budget exceeds addressable size");
        radiseq::SegmentByteBudget budget(config.segment_memory_budget_mib*mib);
        BoundedQueue<SegmentTask> segments(config.segment_queue_capacity);
        BoundedQueue<ReadJob> work(config.work_queue_capacity ? config.work_queue_capacity : automatic);
        BoundedQueue<FastqBlock> output(config.output_queue_capacity ? config.output_queue_capacity : automatic);
        // Slot IDs move through work, output and the reorder map. Returning
        // an ID through the credit queue transfers exclusive access back.
        std::vector<radiseq::FastqPair> buffers(capacity);
        BoundedQueue<std::size_t> credits(capacity);
        BoundedQueue<std::size_t> mates(std::min(capacity,config.output_queue_capacity ?
                                                  config.output_queue_capacity : automatic));
        const bool split=output_mode=="split";
        Count mates_written=0;
        for (std::size_t i=0;i<capacity;++i) credits.push(i);
        std::atomic<bool> failed{false};
        std::atomic<int> workers_left{threads};
        std::exception_ptr first_error;
        std::mutex error_mutex;
        Count requested=0, generated=0, submitted=0, written=0;
        std::uint64_t attempts=0;
        const bool mda = !allocation && *p.get_coverage_distribution()=="mda";
        const auto seed_low=static_cast<std::uint64_t>(seed_source());
        const std::uint64_t seed = seed_low | (static_cast<std::uint64_t>(seed_source())<<32);
        auto close_all=[&]{ budget.close(); segments.close(); work.close(); output.close(); credits.close(); mates.close(); };
        auto fail=[&](std::exception_ptr e) {
            { std::lock_guard<std::mutex> lock(error_mutex); if (!first_error) first_error=e; }
            failed.store(true); close_all();
        };
        std::vector<std::future<void>> tasks;
        tasks.reserve(static_cast<std::size_t>(threads)+3);
        auto launch=[&](auto fn) {
            tasks.emplace_back(pool->submit([&,fn=std::move(fn)]() mutable {
                try { fn(); } catch (...) { fail(std::current_exception()); }
            }));
        };
        auto generate_block=[&](const ReadJob& job,int worker,std::vector<short>& quality) {
            // A block owns its random stream, independent of which
            // worker dequeues it; output ordering is deterministic.
            std::seed_seq job_seed{static_cast<unsigned>(seed),static_cast<unsigned>(seed>>32),
                static_cast<unsigned>(job.block),static_cast<unsigned>(static_cast<std::uint64_t>(job.block)>>32),0x415254U};
            rng::local_mt[worker].seed_read(job_seed,radiseq::basecall::active().apply != nullptr);
            FastqBlock block; block.block=job.block;
            block.slot=job.slot;
            auto& buffer=buffers[job.slot];
            const auto bytes=2ULL*p.get_read_length()+96ULL;
            if(job.count>std::numeric_limits<std::size_t>::max()/bytes)
                throw std::length_error("FASTQ block estimate overflow");
            const auto estimate=static_cast<std::size_t>(job.count*bytes);
            buffer.r1.reset(estimate);
            if(paired) buffer.r2.reset(estimate);
            for (Count i=0;i<job.count && !failed.load();++i) {
                if((i&255)==0)radiseq::check_interrupted();
                bool success=false;
                for (int attempt=0;attempt<config.max_attempts_per_fragment && !success && !failed.load();++attempt) {
                    ++block.attempts;
                    success=paired ? ART::generate_paired_reads_with_indel(*job.context,r1,r2,min_fragment,fragment_cdf,worker)
                        : r1.generate_read_with_indel(*job.context,worker);
                }
                if (!success) {
                    if (config.maximum_fraction_failed_fragments==0 && !failed.load())
                        throw std::runtime_error("Fragment retry limit exhausted: "+job.context->chromosome_id);
                    continue;
                }
                const std::string id=job.context->chromosome_id+"_read"+std::to_string(job.first+i);
                append_fastq_record(buffer.r1,r1,id,1,paired,worker,quality);
                if (paired) append_fastq_record(buffer.r2,r2,id,2,true,worker,quality);
                ++block.generated;
            }
            return block;
        };
        auto load_segments=[&](auto consume) {
            std::size_t position=0, record=0, found=0;
            radiseq::FastaRecordView view;
            while (!failed.load()) {
                radiseq::check_interrupted();
                const radiseq::GenomeRecord* mapped=nullptr;
                if(records) {
                    if(record==records->size()) break;
                    mapped=&(*records)[record];
                    view.id=mapped->id; view.bases=mapped->sequence.size();
                } else if(!radiseq::next_fasta_record(genome->data,genome->size,position,view)) break;
                ++record;
                Count target=0;
                if (allocation) {
                    const auto it=allocation->find(record);
                    if (it==allocation->end()) continue;
                    target=it->second; ++found;
                } else {
                    const Count reads=read_count(static_cast<long double>(coverage)*view.bases/p.get_read_length());
                    target=paired ? reads/2+reads%2 : reads;
                }
                if (!target) continue;
                if (target>std::numeric_limits<Count>::max()-requested) throw std::runtime_error("Cell read target overflow");
                requested+=target;

                radiseq::SegmentBuildOptions options;
                options.read_length=p.get_read_length(); options.gc_bin_size=std::max(1,p.get_GC_binSize());
                options.minimum_fragment_length=paired ? min_fragment : options.read_length;
                options.use_mda=mda; options.requested_fragments=target; options.coverage_per_cell=coverage;
                options.random_seed=seed; options.segment_index=record;
                const auto suffix="_seg"+std::to_string(record);
                const auto label_size=prefix.size()+view.id.size()+suffix.size();
                auto lease=budget.acquire(radiseq::planned_segment_bytes(view.bases,label_size,options));
                if(!lease) return;
                std::string label(label_size,'\0');
                std::copy(prefix.begin(),prefix.end(),label.begin());
                std::copy(view.id.begin(),view.id.end(),label.begin()+prefix.size());
                std::copy(suffix.begin(),suffix.end(),label.begin()+prefix.size()+view.id.size());
                auto context=radiseq::build_segment_context(std::move(label),mapped ? mapped->sequence.materialize() : view.materialize(genome->data),options);
                if (!context || (paired && context->sequence.size()<static_cast<std::size_t>(min_fragment)) ||
                    (paired && fragment_cdf[std::min(fragment_cdf.size()-1,context->sequence.size()-min_fragment)]<=0)) {
                    if (config.maximum_fraction_failed_fragments==0) throw std::runtime_error("Unsequenceable segment: "+std::string(view.id));
                    std::cerr<<"WARNING: skipping unsequenceable segment "<<view.id<<'\n'; continue;
                }
                if(radiseq::owned_segment_bytes(*context)>lease->bytes())
                    throw std::runtime_error("Segment allocation exceeded its planned reservation");
                auto owner=std::make_shared<AdmittedSegment>(AdmittedSegment{std::move(*lease),std::move(context)});
                radiseq::SegmentContextPtr admitted(owner,owner->context.get());
                owner.reset();
                if (!consume(SegmentTask{std::move(admitted),target})) return;
            }
            if (!failed.load() && allocation && found!=allocation->size())
                throw std::runtime_error("Bulk FASTA weights do not match records in "+name);
        };

        auto launch_workers=[&] {
            for (int worker=0;worker<threads;++worker) launch([&,worker]{
                ReadJob job;
                std::optional<radiseq::GzipMembers> encoder;
                if(output_mode=="parallel-gzip") encoder.emplace(config.gzip_compression_level);
                std::vector<short> quality; quality.reserve(p.get_read_length());
                while (!failed.load() && work.pop(job)) {
                    auto block=generate_block(job,worker,quality);
                    // No output block needs the genome. Drop the reference before
                    // blocking on the writer or waiting for the next job.
                    job.context.reset();
                    if (encoder) {
                        if (failed.load()) break;
                        auto& data=buffers[block.slot];
                        radiseq::check_interrupted();
                        encoder->encode(data.r1);
                        if (paired) encoder->encode(data.r2);
                    }
                    if (!output.push(std::move(block))) break;
                }
                if (workers_left.fetch_sub(1)==1) output.close();
            });
        };
        if(inline_mode) {
            std::vector<short> quality; quality.reserve(p.get_read_length());
            load_segments([&](SegmentTask task) {
                for(Count first=0;first<task.count;) {
                    const Count n=std::min(static_cast<Count>(config.fragments_per_job),task.count-first);
                    auto block=generate_block(ReadJob{task.context,submitted,first,n},0,quality);
                    out1.write(buffers[block.slot].r1.view()); if(paired) out2->write(buffers[block.slot].r2.view());
                    generated+=block.generated; attempts+=block.attempts;
                    ++submitted; ++written; first+=n;
                }
                return true;
            });
        } else if(fused_mode) {
            // Main combines loader, dispatcher and writer. Dispatch bounded
            // waves of jobs: at most one output queue's worth of blocks, so
            // workers can always publish while the coordinator is submitting.
            try {
                launch_workers();
                const auto wave=std::min(capacity,config.output_queue_capacity?config.output_queue_capacity:automatic);
                load_segments([&](SegmentTask task) {
                    for(Count first=0;first<task.count && !failed.load();) {
                        std::size_t count=0;
                        while(count<wave && first<task.count) {
                            const Count n=std::min(static_cast<Count>(config.fragments_per_job),task.count-first);
                            if(!work.push(ReadJob{task.context,submitted,first,n,count})) return false;
                            ++submitted; ++count; first+=n;
                        }
                        std::vector<FastqBlock> pending; pending.reserve(count);
                        for(std::size_t i=0;i<count;++i) {
                            FastqBlock block;
                            if(!output.pop(block)) return false;
                            pending.push_back(std::move(block));
                        }
                        if(config.preserve_block_order)
                            std::sort(pending.begin(),pending.end(),[](const auto& a,const auto& b){return a.block<b.block;});
                        for(auto& block:pending) {
                            out1.write(buffers[block.slot].r1.view()); if(paired) out2->write(buffers[block.slot].r2.view());
                            generated+=block.generated; attempts+=block.attempts; ++written;
                        }
                    }
                    return !failed.load();
                });
                work.close();
            } catch(...) {fail(std::current_exception());}
            for(auto& task:tasks) task.get();
            if(first_error) std::rethrow_exception(first_error);
        } else {
            try {
                launch([&]{
                    std::map<Count,FastqBlock> pending;
                    // Keep generation jobs and seed boundaries fixed. Only the
                    // ordered writer retains these slots. Never wait for more
                    // blocks than can be in flight, even with a single credit.
                    constexpr std::size_t max_group=12;
                    const bool vectors=output_mode=="fd" || output_mode=="batch";
                    const auto limit=output_mode=="batch"
                        ? std::clamp<std::size_t>(capacity/2,1,max_group) : 1;
                    std::array<iovec,max_group> left,right;
                    std::array<std::size_t,max_group> slots;
                    std::size_t used=0;
                    auto flush=[&] {
                        if(!used) return true;
                        out1.write_vectors(left.data(),static_cast<int>(used));
                        out2->write_vectors(right.data(),static_cast<int>(used));
                        for(std::size_t i=0;i<used;++i)
                            if(!credits.push(slots[i])) return false;
                        used=0;
                        return true;
                    };
                    auto emit=[&](const FastqBlock& ready) {
                        const auto& data=buffers[ready.slot];
                        generated+=ready.generated;
                        attempts+=ready.attempts;
                        ++written; // next expected block, including buffered entries
                        if(vectors) {
                            const auto a=data.r1.view(), b=data.r2.view();
                            left[used]={const_cast<char*>(a.data()),a.size()};
                            right[used]={const_cast<char*>(b.data()),b.size()};
                            slots[used++]=ready.slot;
                            return used<limit || flush();
                        }
                        out1.write(data.r1.view());
                        if(paired && !split) out2->write(data.r2.view());
                        // Once queued, this slot belongs to the coordinator.
                        return split ? mates.push(ready.slot) : credits.push(ready.slot);
                    };
                    FastqBlock block;
                    while (!failed.load() && output.pop(block)) {
                        if (!config.preserve_block_order || block.block==written) {
                            if(!emit(block)) return;
                        } else {
                            pending.emplace(block.block,block);
                        }
                        while(!pending.empty() && pending.begin()->first==written) {
                            if(!emit(pending.begin()->second)) return;
                            pending.erase(pending.begin());
                        }
                    }
                    if (!failed.load() && !pending.empty()) throw std::runtime_error("Missing FASTQ block");
                    if(!failed.load() && !flush()) return;
                    mates.close();
                });
                launch_workers();
                launch([&]{
                    SegmentTask task;
                    while (!failed.load() && segments.pop(task)) {
                        for (Count first=0;first<task.count;) {
                            std::size_t credit;
                            if (!credits.pop(credit)) return;
                            const Count n=std::min(static_cast<Count>(config.fragments_per_job),task.count-first);
                            if (!work.push(ReadJob{task.context,submitted,first,n,credit})) return;
                            ++submitted; first+=n;
                        }
                        task.context.reset(); // release before blocking on segments.pop
                    }
                    work.close();
                });
                launch([&]{
                    load_segments([&](SegmentTask task){return segments.push(std::move(task));});
                    segments.close();
                });
                // R2 runs on the existing coordinator while the pool's
                // writer emits R1. FIFO transfer keeps the same mate order
                // even when the user permits unordered block completion.
                if(split){
                    std::size_t slot;
                    while(!failed.load() && mates.pop(slot)){
                        out2->write(buffers[slot].r2.view());
                        ++mates_written;
                        if(!credits.push(slot)) break;
                    }
                }
            } catch (...) { fail(std::current_exception()); }
            for (auto& task:tasks) task.get();
            if (first_error) std::rethrow_exception(first_error);
        }
        const auto memory=budget.stats();
        if(memory.live || memory.contexts) throw std::runtime_error("Segment budget accounting mismatch");
        report_peak_segment_bytes=std::max(report_peak_segment_bytes,memory.peak);
        report_peak_segment_contexts=std::max(report_peak_segment_contexts,memory.peak_contexts);
        report_segment_budget_waits+=memory.waits;
        std::cout<<"Segment memory accounting: "<<name<<" budget_bytes="<<config.segment_memory_budget_mib*mib
                 <<" peak_charged_bytes="<<memory.peak<<" peak_contexts="<<memory.peak_contexts
                 <<" waits="<<memory.waits<<" live_bytes="<<memory.live<<'\n';
        if(split && mates_written!=written) throw std::runtime_error("FASTQ mate accounting mismatch");
        if (submitted!=written) throw std::runtime_error("FASTQ block accounting mismatch");
        std::cout<<"Sequencing accounting: "<<name<<" requested="<<requested<<" generated="<<generated
                 <<" failed="<<requested-generated<<" attempts="<<attempts<<'\n';
        if (generated!=requested) {
            const long double fraction=static_cast<long double>(requested-generated)/requested;
            if (fraction>config.maximum_fraction_failed_fragments || generated==0)
                throw std::runtime_error("Sequencing coverage failure: "+name+" generated "+std::to_string(generated)+"/"+std::to_string(requested)+" fragments");
            std::cerr<<"WARNING: accepted fragment deficit for "<<name<<'\n';
        }
        if (generated>std::numeric_limits<Count>::max()/reads_per_fragment()) throw std::runtime_error("Read count overflow");
        return generated*reads_per_fragment();
    }
};

// Preserve the existing coverage convention and complete paired fragments.
std::vector<Allocation> allocate_bulk(NGSParameters& p,const std::vector<std::string>& cells,
    const std::vector<std::vector<double>>& weights,long reference_length,int reads_per_fragment) {
    if(weights.size()!=cells.size() || cells.empty()) throw std::runtime_error("Invalid bulk cell weights");
    const auto total=read_count(static_cast<long double>(p.get_total_read_coverage())*
        reference_length/p.get_read_length(),true)/reads_per_fragment;
    const auto start=std::chrono::steady_clock::now();
    auto allocations=radiseq::allocate_bulk_fragments(weights,total,p.get_num_of_cells_to_sequence(),rng::local_mt.front());
    const auto seconds=std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();
    std::cout<<"Bulk multinomial allocation: fragments="<<total<<" seconds="<<seconds<<'\n';
    return allocations;
}
} // namespace

void single_cell_sequencing(NGSParameters& p, const std::vector<std::string>& cells,const radiseq::GenomeRegistry* genomes,radiseq::ThreadPool* pool) {
    SequencingEngine engine(p,genomes,pool);
    const double coverage = p.get_total_read_coverage() * 0.5 / p.get_num_of_cells_to_sequence();
    for (std::size_t i = 0; i < cells.size(); ++i) {
        const std::string name = *p.get_output_fastq_filename_prefix() + "_" + std::to_string(i);
        const std::string base = *p.get_output_directory() + "/" + name;
        FastqWriter r1(base + (p.get_induce_config().compress_output?"_R1.fastq.gz":"_R1.fastq"),p.get_pipeline_config().gzip_compression_level,p.get_induce_config().compress_output,radiseq::fastq_mode(p));
        std::unique_ptr<FastqWriter> r2;
        if (p.get_paired_end_sequencing()) r2 = std::make_unique<FastqWriter>(base + (p.get_induce_config().compress_output?"_R2.fastq.gz":"_R2.fastq"),p.get_pipeline_config().gzip_compression_level,p.get_induce_config().compress_output,radiseq::fastq_mode(p));
        std::cout << "\n Sequencing of cell " << i+1 << " is in progress\n";
        const Count count = engine.sequence_cell(cells[i], "", coverage, nullptr, r1, r2.get());
        engine.finish(r1,r2.get());
        report_cells_sequenced.push_back(cells[i]);
        report_fastq_output.push_back(name);
        report_readsGenerated_perCell.push_back(count);
        report_selected_cell_reads.push_back(count);
    }
}

void bulk_cell_sequencing(NGSParameters& p, const std::vector<std::string>& cells,
                          const std::vector<std::vector<double>>& weights, long reference_length,const radiseq::GenomeRegistry* genomes,radiseq::ThreadPool* pool) {
    SequencingEngine engine(p,genomes,pool);
    const auto allocations = allocate_bulk(p, cells, weights, reference_length, engine.reads_per_fragment());
    const std::string base = *p.get_output_directory() + "/" + *p.get_output_fastq_filename_prefix();
    FastqWriter r1(base + (p.get_induce_config().compress_output?"_R1.fastq.gz":"_R1.fastq"),p.get_pipeline_config().gzip_compression_level,p.get_induce_config().compress_output,radiseq::fastq_mode(p));
    std::unique_ptr<FastqWriter> r2;
    if (p.get_paired_end_sequencing()) r2 = std::make_unique<FastqWriter>(base + (p.get_induce_config().compress_output?"_R2.fastq.gz":"_R2.fastq"),p.get_pipeline_config().gzip_compression_level,p.get_induce_config().compress_output,radiseq::fastq_mode(p));
    for (std::size_t i = 0; i < cells.size(); ++i) {
        if (allocations[i].empty()){report_selected_cell_reads.push_back(0);continue;}
        const Count count = engine.sequence_cell(cells[i], cell_label(cells[i]) + "_cell" + std::to_string(i) + "_", 0, &allocations[i], r1, r2.get());
        report_cells_sequenced.push_back(cells[i]);
        report_readsGenerated_perCell.push_back(count);
        report_selected_cell_reads.push_back(count);
    }
    engine.finish(r1,r2.get());
    report_fastq_output.push_back(*p.get_output_fastq_filename_prefix());
}
