// Use the same inputs and driver when comparing reverse-complement implementations.
#include "fastafile_handler.h"
#include <chrono>
#include <cstdint>
#include <iostream>
#include <random>
#include <string>
#include <vector>

int main(int argc, char** argv) {
    if (argc!=2) return 1;
    const bool counts = std::string(argv[1])=="reference";
    const std::size_t n = counts ? 1048579 : 150;
    const unsigned samples = counts ? 4 : 1024;
    const unsigned runs = counts ? 32 : 500000;
    std::mt19937 rng(90210);
    std::vector<std::string> corpus(samples,std::string(n,'N'));
    for (auto& seq : corpus)
        for (char& c : seq) c="ACGT"[rng()%4];
    if (counts)
        for (auto& seq : corpus)
            for (std::size_t i=0; i<n; i+=97) seq[i]='N';
    std::string out;
    getReverseComplementarySeq(corpus.front(),out);
    std::uint64_t digest=0;
    std::size_t known=0;
    using Clock = std::chrono::steady_clock;
    const auto start=Clock::now();
    for (unsigned i=0; i<runs; ++i) {
        const auto& s=corpus[i%samples];
        if (counts) {
            const double fraction=getReverseComplementarySeq(s,out,1,&known);
            digest += known + static_cast<std::uint64_t>(fraction*1e9);
        } else {
            getReverseComplementarySeq(s,out);
        }
        // Keep every output observable to LTO without hashing a whole read in the timer.
        asm volatile("" : : "r"(out.data()) : "memory");
        digest = 31*digest + static_cast<unsigned char>(out[i%n]);
    }
    const double seconds=std::chrono::duration<double>(Clock::now()-start).count();
    std::cout << n*runs << ' ' << seconds << ' ' << digest << '\n';
}
