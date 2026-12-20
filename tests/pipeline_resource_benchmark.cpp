// The same source builds against both the baseline and upgraded headers.
// Set RADISEQ_BENCH_BASELINE at compile time for the old config API.
#include "sequencing.h"
#include "summary_report.h"
#include "random_generator.h"
#include "support_functions.h"
#include <chrono>
#include <iostream>
#include <numeric>
#include <string>
#include <vector>
void set(NGSParameters& p,std::string k,std::string v){p.set_parameters(&k,&v);}
int main(int argc,char** argv) try {
    if(argc!=9) throw std::runtime_error("usage: pipeline_resource_benchmark OUT MODE THREADS BUDGET_MIB COVERAGE PROFILE_PREFIX RECORD_LENGTHS_CSV CELLS");
    const std::string out=argv[1],mode=argv[2],profile=argv[6];
    const int threads=std::stoi(argv[3]),cells=std::stoi(argv[8]);
    std::vector<double> w;
    std::string lens=argv[7];
    long bases=0;
    for(std::size_t start=0;start<lens.size();) {
        auto end=lens.find(',',start);
        const long n=std::stol(lens.substr(start,end-start));
        bases+=n;w.push_back(0);w.push_back(n);
        if(end==std::string::npos) break;
        start=end+1;
    }
    for(auto& entry:w)entry/=bases;
    NGSParameters p;
    set(p,"output_directory_path",out);
    set(p,"number_of_threads",std::to_string(threads));
    set(p,"number_of_cells_to_sequence",std::to_string(cells));
    set(p,"total_read_coverage",argv[5]);
    set(p,"single_or_bulk_sequencing",mode);
    set(p,"do_paired_end_sequencing","true");
    set(p,"coverage_distribution",mode=="single"?"mda":"uniform");
    set(p,"bin_size_for_GC_bias_estimation","10000");
    p.set_read_length(150);
    set(p,"min_DNA_fragment_length","200");
    set(p,"max_DNA_fragment_length","400");
    set(p,"mode_DNA_fragment_length","300");
    set(p,"beta_of_beta_distribution","4.5");
    set(p,"fraction_of_other_oriented_read_pairs","0");
    set(p,"read_artifacts_rate","0");
    set(p,"read1_insertion_error_rate","0"); set(p,"read1_deletion_error_rate","0");
    set(p,"read2_insertion_error_rate","0"); set(p,"read2_deletion_error_rate","0");
    set(p,"output_FASTQ_filename_prefix","reads");
    set(p,"custom_read1_quality_profile_path",profile+"_R1.txt");
    set(p,"custom_read2_quality_profile_path",profile+"_R2.txt");
    p.set_custom_read_quality_profiles();
    set(p,"segment_queue_capacity","8"); set(p,"max_inflight_blocks","2");
    set(p,"gzip_compression_level","1"); set(p,"fragments_per_job","2048");
#ifndef RADISEQ_BENCH_BASELINE
    set(p,"segment_memory_budget_mib",argv[4]);
#endif
    GCBias::set_GCbias_slope(.001); GCBias::set_GCbias_peak(.5);
    rng::initThreadLocalFixedSeed(12345,threads);
    const auto start=std::chrono::steady_clock::now();
    std::vector<std::string> names(cells,"fixture.fa");
    if(mode=="single") single_cell_sequencing(p,names);
    else bulk_cell_sequencing(p,names,std::vector<std::vector<double>>(cells,w),bases);
    std::cout<<"BENCH_READS="<<std::accumulate(report_readsGenerated_perCell.begin(),report_readsGenerated_perCell.end(),std::int64_t{0})
             <<" sequence_seconds="<<std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count()<<'\n';
} catch(const std::exception& e) { std::cerr<<e.what()<<'\n'; return 1; }
