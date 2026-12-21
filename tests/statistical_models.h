#ifndef RADISEQ_TEST_STATISTICAL_MODELS_H
#define RADISEQ_TEST_STATISTICAL_MODELS_H
#include "art_framework.h"
#include "fastafile_handler.h"
#include "support_functions.h"
#include "random_generator.h"
#include <algorithm>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <sys/mman.h>
#include "fileio.h"
#include <iostream>
#include <numeric>
#include <random>
#include <unordered_map>
#include <vector>

namespace model_test {
inline void require(bool ok, const std::string& message) {
    if (!ok) throw std::runtime_error(message);
}
inline std::string dna(int n, int gc_percent, std::mt19937& gen) {
    std::string s;
    for (int i=0;i<n;++i) s+=i<n*gc_percent/100 ? "GC"[gen()%2] : "AT"[gen()%2];
    std::shuffle(s.begin(),s.end(),gen);
    return s;
}
inline std::vector<double> gc_probabilities(const std::vector<double>& weights, int n, int bin) {
    std::vector<double> p(n);
    for (int i=0;i<n;++i) p[i]=weights.at(i/bin);
    const auto sum=std::accumulate(p.begin(),p.end(),0.0);
    require(sum>0,"No expected start mass");
    for (auto& x:p) x/=sum;
    return p;
}
inline double compare_samples(const std::string& label, const radiseq::SegmentContext& c,
        std::vector<double> p, int group, int fragment, int seed, int trials=100000) {
    const bool paired=fragment>0;
    constexpr int readlen=32;
    const long last=static_cast<long>(c.sequence.size())-(paired?fragment:readlen);
    require(p.size()==static_cast<std::size_t>(last+1),"Bad expected support");
    const double sum=std::accumulate(p.begin(),p.end(),0.0);
    for(auto& x:p) x/=sum;
    std::unordered_map<std::string,long> index;
    for(long i=0;i<=last;++i) {
        auto [it,inserted]=index.emplace(c.sequence.substr(i,readlen),i);
        if(!inserted) it->second=-1;
    }
    // Compare observed start locations, not read GC composition. Disable
    // sequencing errors/artifacts and use uniquely identifiable synthetic reads.
    rng::initThreadLocalFixedSeed(seed,1);
    ART::initiate_read_generation(readlen,c.gc_bin_size,0,0);
    ART a,b; a.initialize_worker_storage(1); b.initialize_worker_storage(1);
    a.set_read_error_rates(0,0); b.set_read_error_rates(0,0);
    std::vector<long> observed(last/group+1,0);
    std::vector<double> expected(observed.size(),0);
    for(long i=0;i<=last;++i) expected[i/group]+=p[i]*trials;
    int accepted=0;
    for(int attempt=0;accepted<trials && attempt<10*trials;++attempt) {
        const bool ok=paired?ART::generate_paired_reads_with_indel(c,a,b,fragment,{1.0},0):
            a.generate_read_with_indel(c,0);
        if(!ok) continue;
        const auto it=index.find(*a.get_final_read_sequence(0));
        require(it!=index.end() && it->second>=0,label+": read start not uniquely mapped");
        require(p[it->second]>0,label+": sampled zero-probability start");
        if(paired) {
            std::string rc;
            getReverseComplementarySeq(c.sequence.substr(it->second+fragment-readlen,readlen),rc);
            require(rc==*b.get_final_read_sequence(0),label+": mate geometry mismatch");
        }
        ++observed[it->second/group]; ++accepted;
    }
    require(accepted==trials,label+": excessive failures");
    double max_z=0, cv=0, total_variation=0;
    for(std::size_t i=0;i<expected.size();++i) {
        const double e=expected[i], variance=e*(1-e/trials);
        const double difference=std::abs(observed[i]-e);
        require(difference<=6*std::sqrt(std::max(0.0,variance))+4,label+": start bin out of tolerance");
        if(variance>0) max_z=std::max(max_z,difference/std::sqrt(variance));
        total_variation+=difference/(2*trials);
        const double uniform=static_cast<double>(trials)*std::min<long>(group,last+1-static_cast<long>(i)*group)/(last+1);
        cv+=std::pow(observed[i]/uniform-1,2);
    }
    cv=std::sqrt(cv/observed.size());
    std::cout<<std::setprecision(6)<<"PASS "<<label<<" fragments="<<trials
             <<" max_bin_z="<<max_z<<" total_variation="<<total_variation<<" relative_bin_rms="<<cv<<'\n';
    return cv;
}
inline void check_template_layout(const std::filesystem::path& temp) {
    const auto path=(temp/"layout.fa").string();
    { std::ofstream f(path); f<<">a desc\r\naC\tGTn\r\n>b\ntgg\n>c\nA a\vC"; }
    const std::string a="ACGTN", ar="NACGT", b="TGG", br="CCA";
    auto pair=[](const std::string& prefix,const std::string& suffix,
                 const std::string& forward,const std::string& reverse){
        return ">chr"+prefix+"a"+suffix+"\n"+forward+"\n>chr"+prefix+"b"+suffix+"\n"+reverse+"\n";
    };
    const auto a1=pair("1","_copy1",a,ar), a2=pair("1","_copy2",a,ar);
    const auto b1=pair("2","_copy1",b,br), b2=pair("2","_copy2",b,br);
    const auto tail=pair("XY_1","","AAC","GTT");
    for(int mode=0;mode<3;++mode){
        const auto expected=(mode==0 ? pair("1","",a,ar)+pair("2","",b,br) :
                             mode==1 ? a1+a2+b1+b2 : a1+b1+a2+b2)+tail;
        std::vector<char> buf(expected.size()+2,'#');
        std::vector<double> weights;
        double peak=0;
        auto build=[&](std::size_t capacity){
            return buildUndamagedGenomeTemplate_MM(buf.data()+1,capacity,mode ? 5 : 3,mode,
                                                   &path,weights,&peak,100,1);
        };
        require(build(expected.size())==(mode ? 19 : 11),"Logical copy lengths");
        require(std::equal(expected.begin(),expected.end(),buf.begin()+1),"Exact template bytes");
        require(buf.front()=='#' && buf.back()=='#',"Template guards");
        std::fill(buf.begin(),buf.end(),'#');
        bool rejected=false;
        try { build(expected.size()-1); }
        catch(const std::runtime_error&) { rejected=true; }
        require(rejected && buf.front()=='#' && buf[expected.size()]=='#' && buf.back()=='#',
                "Short template mapping must fail within bounds");
    }
    std::cout<<"PASS exact mapped strands, order, suffixes, capacity and guard bytes\n";
}
inline void run_models(const std::filesystem::path& temp) {
    std::mt19937 gen(871);
    std::filesystem::create_directories(temp);
    check_template_layout(temp);
    // Length-weighted genome peak: 100 GC bases, 300 AT, 100 unknown.
    const auto ref=(temp/"unequal.fa").string();
    { std::ofstream f(ref); f<<">one\n"<<std::string(100,'G')<<"\n>two\n"<<std::string(300,'A')<<std::string(100,'N')<<'\n'; }
    std::vector<char> buffer(4096);
    std::vector<double> weights;
    double peak=-1;
    GCBias::set_GCbias_slope(0.01);
    require(buildUndamagedGenomeTemplate_MM(buffer.data(),buffer.size(),2,0,&ref,weights,&peak,100)==500,"Reference length");
    require(std::abs(peak-.25)<1e-12,"Genome GC peak must be weighted by known bases");
    const double total=2*(100*.25+400*.75);
    require(weights.size()==8 && std::abs(weights[1]-100*.25/total)<1e-12 &&
            std::abs(weights[3]-weights[1])<1e-12 &&
            std::abs(weights[5]-400*.75/total)<1e-12 &&
            std::abs(weights[7]-weights[5])<1e-12,"Reference coarse GC weights");
    std::cout<<"PASS genome known-base GC peak="<<peak<<" reference GC/length weights\n";

    GCBias::set_GCbias_peak(.5);
    radiseq::SegmentBuildOptions o;
    o.read_length=32; o.gc_bin_size=1000; o.minimum_fragment_length=32;
    const std::string gcseq=dna(1000,0,gen)+dna(1000,50,gen)+std::string(1000,'N')+
                           dna(1000,100,gen)+dna(417,25,gen);
    // Independent expected probabilities = per-start bin weights, including
    // tail truncation and unknown-only bin exclusion.
    for(double slope:{.01,.02}) {
        GCBias::set_GCbias_slope(slope);
        const std::vector<double> w={1-50*slope,1,0,1-50*slope,1-100*slope*std::abs(104.0/417-.5)};
        for(int fragment:{0,137}) {
            o.minimum_fragment_length=fragment?fragment:o.read_length;
            auto c=radiseq::build_segment_context("gc",gcseq,o);
            require(bool(c),"GC segment missing");
            const auto n=static_cast<int>(gcseq.size())-(fragment?fragment:o.read_length)+1;
            auto p=gc_probabilities(w,n,o.gc_bin_size);
            if(fragment) for(int i=0;i<n;++i) if(w[(i+fragment-o.read_length)/o.gc_bin_size]==0) p[i]=0;
            compare_samples("GC slope="+std::to_string(slope)+(fragment?" PE":" SE"),*c,p,1000,fragment,713);
        }
    }
    // MDA: verify primer count, reproducibility and empirical mixture over
    // forward 12 kb amplicons (inclusive), conditional on the sampled context.
    const auto seq=dna(150000,50,gen);
    GCBias::set_GCbias_slope(0);
    o.gc_bin_size=5000; o.minimum_fragment_length=32; o.requested_fragments=100000;
    o.coverage_per_cell=4000; o.random_seed=2026; o.segment_index=9;
    auto uniform=radiseq::build_segment_context("u",seq,o);
    const auto uniform_cv=compare_samples("uniform control SE",*uniform,
        std::vector<double>(seq.size()-o.read_length+1,1),5000,0,173);
    o.use_mda=true;
    auto m=radiseq::build_segment_context("m",seq,o);
    auto same=radiseq::build_segment_context("m",seq,o);
    require(m && same && m->initial_mda_sites.size()==25,"MDA primer count");
    require(m->initial_mda_sites==same->initial_mda_sites && m->cumulative_mda_bias==same->cumulative_mda_bias,"MDA replay");
    require(std::is_sorted(m->initial_mda_sites.begin(),m->initial_mda_sites.end()) &&
        std::is_sorted(m->cumulative_mda_bias.begin(),m->cumulative_mda_bias.end()) &&
        std::abs(m->cumulative_mda_bias.back()-1)<1e-10,"MDA CDF");
    for(int fragment:{0,1000}) {
        const long last=static_cast<long>(seq.size())-(fragment?fragment:o.read_length);
        std::vector<double> p(last+1,0);
        for(std::size_t j=0;j<m->initial_mda_sites.size();++j) {
            const long start=m->initial_mda_sites[j];
            const double mass=m->cumulative_mda_bias[j]-(j?m->cumulative_mda_bias[j-1]:0);
            require(mass>=.6/m->initial_mda_sites.size()-1e-12,"MDA minimum primer mass");
            if(start>last) for(auto& x:p) x+=mass/p.size(); // documented fallback to uniform
            else {
                const long end=std::min(last,start+12000);
                for(long i=start;i<=end;++i) p[i]+=mass/(end-start+1);
            }
        }
        const double cv=compare_samples(fragment?"MDA PE":"MDA SE",*m,p,5000,fragment,405);
        require(cv>uniform_cv*3,"Sparse MDA must increase coverage heterogeneity");
    }
    ++o.random_seed;
    auto different=radiseq::build_segment_context("m",seq,o);
    require(different->initial_mda_sites!=m->initial_mda_sites,"MDA seed sensitivity");
    o.requested_fragments=37; o.coverage_per_cell=.5;
    auto sparse=radiseq::build_segment_context("m",seq,o);
    require(sparse->initial_mda_sites.size()==37,"Low coverage MDA primer count");
    // Independent primer-location check with GC bias across many contexts.
    GCBias::set_GCbias_slope(.01);
    o.gc_bin_size=1000; o.requested_fragments=1000; o.coverage_per_cell=1;
    const std::vector<double> gcw={.5,1,0,.5,1-std::abs(104.0/417-.5)};
    const auto primer_p=gc_probabilities(gcw,static_cast<int>(gcseq.size())-o.read_length+1,o.gc_bin_size);
    std::vector<int> primer_observed(gcw.size());
    for(int i=0;i<40;++i) {
        o.random_seed=815+i;
        const auto cm=radiseq::build_segment_context("m",gcseq,o);
        require(cm && cm->initial_mda_sites.size()==1000,"GC/MDA primer count");
        for(const auto start:cm->initial_mda_sites) ++primer_observed[start/o.gc_bin_size];
    }
    for(std::size_t j=0;j<gcw.size();++j) {
        double e=0;
        for(std::size_t i=j*o.gc_bin_size;i<std::min(primer_p.size(),(j+1)*o.gc_bin_size);++i)
            e+=primer_p[i]*40000;
        require(std::abs(primer_observed[j]-e)<6*std::sqrt(e*(1-e/40000))+2,"GC-biased MDA primer distribution");
    }
    require(primer_observed[2]==0,"MDA primers in all-N bin");
    // Explicit PE boundary fallback: a primer too close to the end cannot
    // host a fragment, so the active fallback samples GC-weighted starts.
    o.use_mda=false; o.minimum_fragment_length=137;
    auto base=radiseq::build_segment_context("fallback",gcseq,o);
    auto fallback=*base;
    fallback.initial_mda_sites.push_back(static_cast<long>(gcseq.size())-o.read_length);
    fallback.cumulative_mda_bias.push_back(1);
    auto fp=gc_probabilities(gcw,static_cast<int>(gcseq.size())-137+1,o.gc_bin_size);
    for(std::size_t i=0;i<fp.size();++i) if(gcw[(i+137-o.read_length)/o.gc_bin_size]==0) fp[i]=0;
    compare_samples("MDA + GC PE boundary fallback",fallback,fp,1000,137,918);
    std::cout<<"PASS GC-biased MDA primer location distribution (40000 sites)\n";
    std::cout<<"PASS MDA context invariants / seed / low-coverage primer count\n";
}
inline void run_quality(const std::filesystem::path& temp) {
    const auto path=(temp/"quality-distribution.txt").string();
    { std::ofstream f(path); f<<". 0 10 20 30 40\n. 0 0 20 20 100\n"
                              <<". 1 11 21 31 41\n. 1 30 30 80 100\n"; }
    ART::initiate_read_generation(2,1000,0,0);
    ART::set_read_quality_distribution(path,"");
    ART a; std::vector<short> q;
    rng::initThreadLocalFixedSeed(814,1);
    long observed[2][80]{};
    for(int i=0;i<100000;++i) {
        a.get_read_quality(q,1,0);
        ++observed[0][q[0]]; ++observed[1][q[1]];
    }
    require(observed[0][10]==0 && observed[0][30]==0 && observed[1][21]==0,"Zero-mass quality sampled");
    for(const auto& t: {std::vector<int>{0,20,20000}, {0,40,80000}, {1,11,30000}, {1,31,50000}, {1,41,20000}}) {
        const double e=t[2], sd=std::sqrt(e*(1-e/100000));
        require(std::abs(observed[t[0]][t[1]]-e)<6*sd,"Quality CDF statistical mismatch");
    }
    std::cout<<"PASS per-cycle quality CDF frequencies / zero-mass entries\n";
}
inline void run_storage(const std::filesystem::path& temp) {
    std::filesystem::create_directories(temp);
    const auto reads=estimateReadCount(10,6000,150,true,true);
    require(reads==400 && estimateReadCount(1,450,150,true,true)==2,"Bulk PE read rounding");
    require(estimateReadCount(1,450,150,false,true)==3,"Bulk SE read rounding");
    require(estimateReadCount(1,900,150,true,false,3)==9,"Single PE allowance");
    auto e=estimateStorage(100000,2,3,reads,150);
    require(e.required_scratch==220000 && e.estimated_mutated_fasta==300000 &&
            e.estimated_fastq==400*396,"Estimate includes mutation/damage/FASTQ");
    checkStorageSize(temp.string(),e,"test quoted path");
    bool rejected=false;
    try { estimateStorage(9223372036854775800LL,2,0,0,150); }
    catch(const std::runtime_error&) {rejected=true;}
    require(rejected,"Storage overflow not rejected");
    rejected=false;
    try { StorageEstimate huge; huge.required_scratch=1000000000000000000LL;
          checkStorageSize(temp.string(),huge,"test insufficient space"); }
    catch(const std::runtime_error&) {rejected=true;}
    require(rejected,"Expected reservation failure");
    const auto file=(temp/"grow.fa").string();
    std::size_t capacity=16;
    char* mapping=createMemoryMappedFile(file,capacity);
    char* cursor=mapping;
    std::vector<std::string> batch={">one\nACGT\n",">two\nACGTACGTACGT\n"};
    const std::string expected=batch[0]+batch[1];
    writeBatchToMMFile(batch,cursor,mapping,capacity,file);
    require(capacity>expected.size() && std::string(mapping,expected.size())==expected &&
        cursor==mapping+expected.size() && mapping[expected.size()]==' ',"mmap growth lost data or padding");
    munmap(mapping,capacity);
    if (std::filesystem::exists("/dev/full")) {
        rejected=false;
        try { report_mutations("/dev/full","storage failure test"); }
        catch(const std::runtime_error&) {rejected=true;}
        require(rejected,"Buffered write failure not detected");
        std::cout<<"PASS buffered report write failure (/dev/full)\n";
    }
    std::cout<<"PASS storage estimates, overflow, quoted path, insufficient space, mmap growth\n";
}
}
#endif
