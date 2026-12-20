#include "sequencing.h"
#include "art_framework.h"
#include "fastafile_handler.h"
#include <cmath>
#include "random_generator.h"
#include "summary_report.h"
#include "support_functions.h"
#include <filesystem>
#include <fstream>
#include <iostream>
#include <stdexcept>

#include "statistical_models.h"
#include "queue_allocation_models.h"

namespace fs = std::filesystem;
void set(NGSParameters& p, std::string key, std::string val) { p.set_parameters(&key, &val); }
int main(int argc, char** argv) try {
    if (argc==3 && std::string(argv[1])=="--statistical-models") {

        model_test::run_models(argv[2]);
        model_test::run_quality(argv[2]);
        model_test::run_budget_models();
        model_test::run_bulk_models();
        model_test::run_storage(std::filesystem::path(argv[2])/"spaces ' and \"quotes\"");
        return 0;
    }
    if (argc==2 && std::string(argv[1])=="--gc-fraction") {
        const std::string seq="ACGTNNAC";
        std::string rc;
        const double a=GCBias::get_GCfraction(seq), b=getReverseComplementarySeq(seq,rc,4);
        if (std::abs(a-0.5)>1e-12 || a!=b || GCBias::get_GCfraction("NNNN")!=0 || rc!="GTNNACGT")
            throw std::runtime_error("GC fraction or reverse complement mismatch");
        std::cout<<"PASS GC fractions on known bases and reverse complement\n";
        return 0;
    }
    if (argc != 9) throw std::runtime_error("usage: test OUTPUT MODE PAIRED THREADS GC MDA INDEL PROFILE");
    std::string output = argv[1], mode=argv[2], paired=argv[3], threads=argv[4], gc=argv[5], mda=argv[6], indel=argv[7], profile=argv[8];
    fs::create_directories(fs::path(output)/"temp");
    // Two cells, two strands/records each; duplicate FASTA labels intentionally.
    // N-only segment is tested separately when GC is enabled.
    const std::size_t size=std::getenv("RADISEQ_TEST_SEGMENT_BP")?std::stoull(std::getenv("RADISEQ_TEST_SEGMENT_BP")):512;
    std::string seq(size,'A');
    for(std::size_t i=0;i<size;++i) seq[i]="ACGT"[i%4];
    if(std::getenv("RADISEQ_TEST_CANCEL"))
        std::fill(seq.begin()+64,seq.end(),'N');
    for (const auto& name : {"a.fa", "b.fa"}) {
        std::ofstream f(fs::path(output)/"temp"/name);
        if (std::getenv("RADISEQ_TEST_EMPTY")) f << ">empty\n";
        f << ">duplicate\n" << seq << "\n>duplicate\n" << seq << '\n';
        if (std::getenv("RADISEQ_TEST_SHORT")) f << ">short\nACGTACGT\n";
    }
    NGSParameters p;
    set(p,"output_directory_path",output);
    set(p,"number_of_threads",threads);
    set(p,"number_of_cells_to_sequence","2");
    set(p,"total_read_coverage",std::getenv("RADISEQ_TEST_COVERAGE") ? std::getenv("RADISEQ_TEST_COVERAGE") : "100");
    set(p,"single_or_bulk_sequencing",mode);
    set(p,"do_paired_end_sequencing",paired);
    set(p,"coverage_distribution",mda);
    set(p,"bin_size_for_GC_bias_estimation","64");
    p.set_read_length(std::getenv("RADISEQ_TEST_LENGTH") ? std::stoi(std::getenv("RADISEQ_TEST_LENGTH")) : 5);
    set(p,"min_DNA_fragment_length","10");
    set(p,"max_DNA_fragment_length","25");
    set(p,"mode_DNA_fragment_length","15");
    set(p,"beta_of_beta_distribution","4.5");
    if (const char* dist = std::getenv("RADISEQ_TEST_FRAGMENT_FILE")) {
        set(p,"fragment_size_distribution_path",dist);
        p.set_is_fragment_distribution_from_file();
    }
    set(p,"fraction_of_other_oriented_read_pairs","0.3");
    set(p,"read_artifacts_rate","0.1");
    set(p,"read1_insertion_error_rate",indel);
    set(p,"read1_deletion_error_rate",indel);
    set(p,"read2_insertion_error_rate",indel);
    set(p,"read2_deletion_error_rate",indel);
    set(p,"output_FASTQ_filename_prefix","reads");
    set(p,"custom_read1_quality_profile_path",profile+"_R1.txt");
    if (paired == "true") set(p,"custom_read2_quality_profile_path",profile+"_R2.txt");
    p.set_custom_read_quality_profiles();
    for (const auto* key : {"total_thread_budget","fragments_per_job","segment_queue_capacity","segment_memory_budget_mib","work_queue_capacity","output_queue_capacity","max_inflight_blocks","gzip_compression_level","preserve_block_order","max_attempts_per_fragment","maximum_fraction_failed_fragments"}) {
        const std::string env="RADISEQ_TEST_"+std::string(key);
        if (const char* val=std::getenv(env.c_str())) set(p,key,val);
    }
    rng::initThreadLocalFixedSeed(1234,std::stoi(threads));

    GCBias::set_GCbias_slope(std::stod(gc)); GCBias::set_GCbias_peak(0.5);
    if(mode=="single") single_cell_sequencing(p,{"a.fa","b.fa"});
    else {
        const std::vector<double> w = std::getenv("RADISEQ_TEST_EMPTY") ? std::vector<double>{0,0,0,.5,0,.5} : std::vector<double>{0,.5,0,.5};
        bulk_cell_sequencing(p,{"a.fa","b.fa"},{w,w},static_cast<long>(size));
    }
    auto count=std::accumulate(report_readsGenerated_perCell.begin(),report_readsGenerated_perCell.end(),std::int64_t{0});
    std::cout << "READ_COUNT=" << count << '\n';
    return 0;
} catch(const std::exception& e) { std::cerr << e.what() << '\n'; return 1; }
