#include "fastafile_handler.h"
#include "thread_pool.h"
#include "support_functions.h"
#include <cassert>
#include <random>
#include <set>
#include <thread>
#include <iostream>
#include <numeric>
#include <sstream>
using namespace radiseq;
int main() {
    ThreadPool inline_pool(0);
    assert(inline_pool.submit([]{return std::this_thread::get_id();}).get()==std::this_thread::get_id());
    ThreadPool pool(3);
    auto round=[&] {
        std::vector<std::future<std::thread::id>> jobs;
        std::mutex m;std::condition_variable cv;int arrived=0;
        for(int i=0;i<3;++i)jobs.push_back(pool.submit([&]{
            std::unique_lock<std::mutex> lock(m);
            ++arrived;cv.notify_all();cv.wait(lock,[&]{return arrived==3;});
            return std::this_thread::get_id();
        }));
        std::set<std::thread::id> ids;
        for(auto& job:jobs) ids.insert(job.get());
        return ids;
    };
    auto workers=round();assert(workers.size()==3&&workers==round());
    bool failed=false;
    try{pool.submit([]{throw std::runtime_error("task error");}).get();}catch(const std::runtime_error&){failed=true;}
    assert(failed&&pool.submit([]{return 42;}).get()==42);
    std::cout<<"PASS native pool inline, persistent workers, exception delivery and reuse\n";

    const std::vector<std::string> a={"ACGTAACGTG","TGGATCAC"};
    const std::vector<std::string> b={"CACGTTACGT","GTGATCCA"};
    GenomeRecords ref;
    for(std::size_t i=0;i<a.size();++i) {
        ref.push_back({"a"+std::to_string(i),EditSequence::reference(a[i])});
        ref.push_back({"b"+std::to_string(i),EditSequence::reference(b[i])});
    }
    auto oracle=[&](SddDamageSet damage,double slope) {
        for(auto& sites:damage) {std::sort(sites.begin(),sites.end());sites.erase(std::unique(sites.begin(),sites.end()),sites.end());}
        GCBias::set_GCbias_slope(slope);GCBias::set_GCbias_peak(.5);
        auto actual=build_sdd_edit_map(ref,damage);
        std::vector<std::pair<std::string,std::string>> expected;
        std::vector<double> w;std::size_t ignored=0,bases=0;
        for(std::size_t i=0;i<a.size();++i) for(int strand=0;strand<2;++strand) {
            auto seq=strand?b[i]:a[i];auto id=(strand?"b":"a")+std::to_string(i);
            const auto L=seq.size();std::set<std::size_t> boundaries{0,L};
            for(const auto& [chr,k]:damage[strand?2:1]) if(chr==i) {
                if(k>L) {++ignored;continue;}
                seq.at(strand?L-k:k-1)='N';
            }
            for(const auto& [chr,k]:damage[strand?3:0]) if(chr==i) {
                if(k>L) {++ignored;continue;}
                boundaries.insert(strand?L-k:k);
            }
            std::size_t index=1;auto it=boundaries.begin(),next=std::next(it);
            for(;next!=boundaries.end();++it,++next) {
                auto part=seq.substr(*it,*next-*it);
                expected.emplace_back(boundaries.size()>2?id+"_segment_"+std::to_string(index++):id,part);
                bases+=part.size();
                w.push_back(0);w.push_back(double(part.size())/36*(slope?GCBias::get_GCbias(GCBias::get_GCfraction(part)):1));
            }
        }
        if(slope) {double total=std::accumulate(w.begin(),w.end(),0.0);for(auto& x:w)x/=total;}
        assert(actual.records.size()==expected.size() && actual.weights.size()==w.size() && actual.ignored_sites==ignored && bases==36);
        for(std::size_t i=0;i<expected.size();++i) {
            assert(actual.records[i].id==expected[i].first);
            assert(actual.records[i].sequence.materialize()==expected[i].second);
            assert(std::abs(actual.weights[2*i+1]-w[2*i+1])<1e-14);
        }
        assert(std::abs(std::accumulate(actual.weights.begin(),actual.weights.end(),0.0)-1)<1e-14);
        return actual;
    };
    SddDamageSet explicit_damage;
    explicit_damage[0]={{0,3},{0,10}};explicit_damage[3]={{0,3}};
    explicit_damage[1]={{0,1},{0,10},{1,9}};explicit_damage[2]={{0,1},{0,10}};
    auto actual=oracle(explicit_damage,0);
    assert(actual.records[0].sequence.size()==3&&actual.records[1].sequence.size()==7);
    assert(actual.records[2].sequence.size()==7&&actual.records[3].sequence.size()==3);
    std::mt19937 gen(1234);
    for(int trial=0;trial<2000;++trial) {
        SddDamageSet d;
        for(auto& type:d) for(int n=gen()%15;n;--n) {
            auto chr=gen()%2;type.emplace_back(chr,1+gen()%(a[chr].size()+2));
        }
        oracle(d,trial%2?.01:0);
    }
    assert(ref[0].sequence.materialize()==a[0]&&ref[1].sequence.materialize()==b[0]);
    std::cout<<"PASS 2000 randomized SDD edit maps vs independent materialized oracle: reference conservation, reverse coordinates, terminal segments, masks, GC, ignored sites\n";
    SddDamageSet parsed;
    parse_sdd_damage_line("2,0;\t1,0;\t1,2,1,0;\t1;\tx;\tz;\t1,1,1/2,2,1/3,3,1/4,8,1;",{10,8},parsed);
    for(unsigned k=0;k<4;++k)assert(parsed[k].size()==1&&parsed[k][0].first==1);
    assert(parsed[3][0].second==8);
    for(auto line:{"bad","2,0;1,0;1,3,1,0;1;x;z;2,1,1;","2,0;1,0;1,1,1,0;0;x;z;2,1,1;",
                   "2,0;1,0;1,1,1,0;10;x;z;2,2,1;"}) {
        bool rejected=false;try{parse_sdd_damage_line(line,{10,8},parsed);}catch(const std::exception&){rejected=true;}assert(rejected);
    }
    SddDamageSet many;
    for(int k=0;k<4;++k)for(int j=1;j<=100;++j)many[k].emplace_back(0,j);
    auto copy=many;
    thin_sdd_damages(many,1,2,42,5,1);thin_sdd_damages(copy,1,2,42,5,1);
    assert(many==copy);
    std::size_t left=0;for(auto& group:many)left+=group.size();assert(left==200);
    thin_sdd_damages(many,0,1,42,5,1);for(auto& group:many)assert(group.empty());
    thin_sdd_damages(many,0,0,42,5,1);
    std::cout<<"PASS SDD parser coordinate checks, deterministic dose thinning, all-removal and zero-dose termination\n";
}
