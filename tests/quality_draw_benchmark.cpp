// Measure quality generation on a seeded bulk worker, including a checksum.
#include "fileio.h"
#include "quality_sampler.h"
#include "random_generator.h"
#include <chrono>
#include <fstream>
#include <iostream>
#include <stdexcept>

int main(int argc,char** argv) {
    if (argc!=2) return 1;
    std::ifstream in(argv[1]);
    QualityProfile profile;
    make_quality_distribution(in,profile);
    if (profile.size()<150) throw std::runtime_error("PE150 profile required");
    radiseq::quality::Sampler sampler(std::move(profile),radiseq::quality::selected_method());
    rng::local_mt.resize(1);
    std::seed_seq seed{123456,0,0,0,0x415254};
    rng::local_mt[0].seed_read(seed,true);
    std::vector<short> quality;
    quality.reserve(150);
    std::uint64_t hash=14695981039346656037ULL;
    const auto start=std::chrono::steady_clock::now();
    for (int i=0;i<200000;++i) {
        sampler.fill(quality,150,0);
        for (auto q:quality) { hash^=static_cast<unsigned>(q); hash*=1099511628211ULL; }
    }
    const auto elapsed=std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();
    std::cout<<30000000<<" "<<elapsed<<" "<<hash<<" "<<rng::local_mt[0]()<<"\n";
}
