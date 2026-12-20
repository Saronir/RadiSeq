// Standalone benchmark, compatible with the pre-array queue-hardening API.
// Build against existing simulator object files (exclude CLI/profiler mains).
#include "art_framework.h"
#include "random_generator.h"
#include <chrono>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <vector>
void quality_benchmark(const std::string& profile) {
    ART::initiate_read_generation(150,1000,0,0);
    ART::set_read_quality_distribution(profile,"");
    rng::initThreadLocalFixedSeed(123456,1);
    ART a;
    std::vector<short> q; q.reserve(150);
    std::uint64_t hash=14695981039346656037ULL;
    const auto start=std::chrono::steady_clock::now();
    for(int i=0;i<200000;++i) {
        a.get_read_quality(q,1,0);
        for(auto x:q) { hash^=static_cast<unsigned>(x); hash*=1099511628211ULL; }
    }
    const auto elapsed=std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();
    std::cout<<"QUALITY_BENCH draws=30000000 hash="<<hash<<" seconds="<<elapsed<<'\n';
}
int main(int argc,char** argv) try {
    if (argc!=2) throw std::runtime_error("usage: quality_benchmark PROFILE_R1.txt");
    quality_benchmark(argv[1]);
    return 0;
} catch (const std::exception& e) { std::cerr<<e.what()<<'\n'; return 1; }
