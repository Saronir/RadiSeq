#ifndef RADISEQ_TEST_QUEUE_ALLOCATION_MODELS_H
#define RADISEQ_TEST_QUEUE_ALLOCATION_MODELS_H
#include "segment_byte_budget.h"
#include "fasta_record_view.h"
#include "bulk_allocation.h"
#include "bulk_legacy_reference.h"
#include "fileio.h"
#include "statistical_models.h"
#include <chrono>
#include <future>
#include <thread>

namespace model_test {
inline void run_budget_models() {
    using namespace std::chrono_literals;
    using radiseq::SegmentByteBudget;
    // One reservation survives multiple references; reservations cannot pass
    // the byte limit until the last one releases. Exercise cancellation too.
    SegmentByteBudget budget(100);
    auto first=budget.acquire(70);
    auto holder=std::make_shared<SegmentByteBudget::Lease>(std::move(*first));
    auto second_ref=holder;
    holder.reset();
    auto waiter=std::async(std::launch::async,[&]{
        const auto lease=budget.acquire(40);
        return bool(lease);
    });
    const auto deadline=std::chrono::steady_clock::now()+2s;
    while(!budget.stats().waits && std::chrono::steady_clock::now()<deadline) std::this_thread::yield();
    const bool blocked=budget.stats().waits==1 && waiter.wait_for(0ms)==std::future_status::timeout;
    second_ref.reset();
    if(waiter.wait_for(2s)!=std::future_status::ready) budget.close();
    require(waiter.get() && blocked && budget.stats().peak==70 && budget.stats().live==0,"Lifetime budget release");
    bool rejected=false;
    try { budget.acquire(101); } catch(const std::runtime_error&) { rejected=true; }
    require(rejected,"Oversize context accepted");
    auto full=budget.acquire(100);
    auto cancelled=std::async(std::launch::async,[&]{ return bool(budget.acquire(1)); });
    const auto deadline2=std::chrono::steady_clock::now()+2s;
    while(budget.stats().waits<2 && std::chrono::steady_clock::now()<deadline2) std::this_thread::yield();
    budget.close();
    require(!cancelled.get(),"Budget close did not cancel acquire");
    full.reset();
    require(budget.stats().live==0 && budget.stats().contexts==0,"Budget leaked credits");
    std::cout<<"PASS lifetime budget, back-pressure, oversize rejection, cancellation\n";

    // Compare mmap views to the previous parser, including empty records,
    // wrapped/whitespace sequence, CRLF, padded tail and embedded NUL.
    const std::string fasta=std::string(" junk\n>a description\r\n AC\tGT\r\nNN\n>empty\n>b\tfoo\nTT\n>c\r\nAA   \n    ")+'\0'+">ignored\nGG";
    std::size_t old_pos=0,new_pos=0;
    std::string seq,id;
    radiseq::FastaRecordView view;
    while(getNextChromSeq_MM(fasta.data(),fasta.size(),old_pos,seq,id,true)) {
        require(radiseq::next_fasta_record(fasta.data(),fasta.size(),new_pos,view),"View lost record");
        const auto space=id.find_first_of(" \t",1);
        const auto expected=id.substr(1,space==std::string::npos?space:space-1);
        require(view.id==expected && view.materialize(fasta.data())==seq && new_pos==old_pos,"FASTA view mismatch");
    }
    require(!radiseq::next_fasta_record(fasta.data(),fasta.size(),new_pos,view),"Extra FASTA record");
    std::cout<<"PASS zero-copy FASTA scan matches legacy parser\n";

    radiseq::SegmentBuildOptions o;
    o.read_length=150; o.gc_bin_size=10; o.minimum_fragment_length=150;
    o.use_mda=true; o.requested_fragments=1000; o.coverage_per_cell=2; o.random_seed=123;
    GCBias::set_GCbias_peak(.5); GCBias::set_GCbias_slope(.001);
    auto c=radiseq::build_segment_context(std::string(50,'x'),std::string(100000,'A'),o);
    const auto plan=radiseq::planned_segment_bytes(100000,50,o);
    require(c && plan>100000+2*10000*sizeof(double)+500*(sizeof(long)+sizeof(double))
        && radiseq::owned_segment_bytes(*c)<=plan,"Missing GC/MDA payload reservation");
    rejected=false;
    try { radiseq::planned_segment_bytes(std::numeric_limits<std::size_t>::max(),50,o); }
    catch(const std::runtime_error&) { rejected=true; }
    require(rejected,"Payload estimate overflow accepted");
    std::cout<<"PASS sequence/GC/MDA capacity accounting and overflow\n";
}

inline radiseq::FragmentCount allocation_count(const radiseq::BulkAllocation& a,std::size_t key) {
    auto it=a.find(key); return it==a.end()?0:it->second;
}
inline radiseq::FragmentCount total_count(const radiseq::BulkAllocation& a) {
    radiseq::FragmentCount n=0; for(auto [key,k]:a)n+=k; return n;
}
inline void run_bulk_models() {
    using namespace radiseq;
    std::mt19937 gen(144);
    const std::vector<std::vector<double>> weights={{0,.2,0,.3,0,0,0,.5}};
    constexpr int trials=12000,N=200;
    double sx=0,sy=0,sxx=0,syy=0,sxy=0;
    for(int i=0;i<trials;++i) {
        auto a=allocate_bulk_fragments(weights,N,1,gen);
        require(total_count(a[0])==N && allocation_count(a[0],3)==0,"Multinomial count/zero mass");
        const double x=allocation_count(a[0],1),y=allocation_count(a[0],2);
        sx+=x; sy+=y; sxx+=x*x; syy+=y*y; sxy+=x*y;
    }
    const auto mx=sx/trials,my=sy/trials,vx=sxx/trials-mx*mx,vy=syy/trials-my*my,cov=sxy/trials-mx*my;
    require(std::abs(mx-40)<.4 && std::abs(my-60)<.5 &&
            std::abs(vx-32)<2 && std::abs(vy-42)<2.6 && std::abs(cov+12)<2.0,
            "Multinomial moments outside tolerance");
    std::cout<<"PASS multinomial moments mean=("<<mx<<","<<my<<") variance=("<<vx<<","<<vy<<") covariance="<<cov<<'\n';
    // Compare the cell-chunk marginal distribution to the frozen loop.
    const std::vector<std::vector<double>> cells={{0,.1,0,.9},{0,0},{0,.6,0,.4}};
    std::mt19937 old_rng(48),new_rng(49);
    double so=0,sn=0,sqo=0,sqn=0;
    for(int i=0;i<trials;++i) {
        auto a=legacy_bulk_allocate(cells,80,3,old_rng), b=allocate_bulk_fragments(cells,80,3,new_rng);
        const double x=total_count(a[0]),y=total_count(b[0]);
        require(b[1].empty() && total_count(b[0])+total_count(b[2])==80,"Ineligible cell or lost chunks");
        so+=x; sn+=y; sqo+=x*x; sqn+=y*y;
    }
    const auto mo=so/trials,mn=sn/trials,vo=sqo/trials-mo*mo,vn=sqn/trials-mn*mn;
    require(std::abs(mo-40)<1 && std::abs(mn-40)<1 && std::abs(vo-vn)<.08*vo,"Cell chunk marginal changed");
    std::cout<<"PASS legacy cell-chunk distribution old/new means="<<mo<<"/"<<mn<<" variances="<<vo<<"/"<<vn<<'\n';
    auto large=allocate_bulk_fragments({{0,1,0,2,0,0}},5000000000LL,1,gen);
    require(total_count(large[0])==5000000000LL && !allocation_count(large[0],3),"64-bit allocation");
    auto extreme=allocate_bulk_fragments({{0,1e308,0,1e308}},1000,1,gen);
    require(total_count(extreme[0])==1000,"Large finite weight normalization");
    require(allocate_bulk_fragments({{0,0}},0,1,gen)[0].empty(),"Empty target");
    auto only=allocate_bulk_fragments({{0,0,0,7,0,0}},123,1,gen);
    require(only[0].size()==1 && allocation_count(only[0],2)==123,"Single positive weight");
    for(auto invalid: {std::vector<double>{0,-1}, {0,std::numeric_limits<double>::quiet_NaN()}, {0,0}, {0,1,0}}) {
        bool rejected=false;
        try { allocate_bulk_fragments({invalid},5,1,gen); } catch(const std::runtime_error&) { rejected=true; }
        require(rejected,"Invalid allocation accepted");
    }
    std::mt19937 r1(44),r2(44);
    require(allocate_bulk_fragments(cells,100000,3,r1)==allocate_bulk_fragments(cells,100000,3,r2),"Bulk seed reproducibility");
    std::cout<<"PASS 64-bit/exact totals, weight edge cases, fixed seed\n";
}
}
#endif
