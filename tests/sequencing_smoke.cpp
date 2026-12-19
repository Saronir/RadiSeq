#include "sequencing.h"
#include "art_framework.h"
#include "random_generator.h"
#include "summary_report.h"
#include "support_functions.h"
#include <filesystem>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <omp.h>

namespace fs = std::filesystem;
void set(NGSParameters& p, std::string key, std::string val) { p.set_parameters(&key, &val); }
int main(int argc, char** argv) try {
    if (argc != 9) throw std::runtime_error("usage: test OUTPUT MODE PAIRED THREADS GC MDA INDEL PROFILE");
    std::string output = argv[1], mode=argv[2], paired=argv[3], threads=argv[4], gc=argv[5], mda=argv[6], indel=argv[7], profile=argv[8];
    fs::create_directories(fs::path(output)/"temp");
    // Two cells, two strands/records each; duplicate FASTA labels intentionally.
    // N-only segment is tested separately when GC is enabled.
    const std::string seq = []{std::string s; for(int i=0;i<128;++i)s += "ACGT"; return s;}();
    for (const auto& name : {"a.fa", "b.fa"}) {
        std::ofstream f(fs::path(output)/"temp"/name);
        if (std::getenv("RADISEQ_TEST_EMPTY")) f << ">empty\n";
        f << ">duplicate\n" << seq << "\n>duplicate\n" << seq << '\n';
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
    rng::initThreadLocalFixedSeed(1234,std::stoi(threads));
    omp_set_dynamic(0);
    GCBias::set_GCbias_slope(std::stod(gc)); GCBias::set_GCbias_peak(0.5);
    if(mode=="single") single_cell_sequencing(p,{"a.fa","b.fa"});
    else {
        const std::vector<double> w = std::getenv("RADISEQ_TEST_EMPTY") ? std::vector<double>{0,0,0,.5,0,.5} : std::vector<double>{0,.5,0,.5};
        bulk_cell_sequencing(p,{"a.fa","b.fa"},{w,w},512);
    }
    auto count=std::accumulate(report_readsGenerated_perCell.begin(),report_readsGenerated_perCell.end(),std::int64_t{0});
    std::cout << "READ_COUNT=" << count << '\n';
    return 0;
} catch(const std::exception& e) { std::cerr << e.what() << '\n'; return 1; }
