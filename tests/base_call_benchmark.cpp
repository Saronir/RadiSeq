// Time raw word generation and the base-call loop independently of file output.
#include "base_call.h"
#include <chrono>
#include <iostream>
#include <stdexcept>

using Clock=std::chrono::steady_clock;
using namespace radiseq::basecall;

template<class Engine>
void words(Engine& gen) {
    constexpr unsigned n=32*1024*1024;
    std::uint64_t sum=0;
    const auto start=Clock::now();
    for (unsigned i=0;i<n;++i) sum+=gen();
    const double elapsed=std::chrono::duration<double>(Clock::now()-start).count();
    std::cout<<n<<' '<<elapsed<<' '<<sum<<'\n';
}

template<class Engine>
void errors(Engine& gen,const Method& method) {
    constexpr unsigned length=150, reads=200000;
    const Probabilities probs;
    std::string original(length,'A');
    std::vector<short> q(length);
    for (unsigned i=0;i<length;++i) {
        original[i]="ACGT"[i%4];
        q[i]=(i%31==0?16:(i%5==0?28:37));
    }
    std::string seq=original;
    std::uint64_t sum=0;
    const auto start=Clock::now();
    for (unsigned i=0;i<reads;++i) {
        seq=original;
        if constexpr (std::is_same_v<Engine,rng::BulkMT>) method.apply(seq,q,probs,gen);
        else scalar(seq,q,probs,gen);
        asm volatile("" : : "r"(seq.data()) : "memory");
        sum=31*sum+static_cast<unsigned char>(seq[i%length]);
    }
    const double elapsed=std::chrono::duration<double>(Clock::now()-start).count();
    std::cout<<length*reads<<' '<<elapsed<<' '<<(sum^gen())<<'\n';
}

int main(int argc,char** argv) {
    if (argc!=3) return 1;
    const auto& method=select(argv[1]);
    const bool raw=std::string_view(argv[2])=="words";
    std::seed_seq seed{42,9012,1234,3617};
    if (method.apply) {
        rng::BulkMT gen(seed);
        if (raw) words(gen); else errors(gen,method);
    } else {
        std::mt19937 gen(seed);
        if (raw) words(gen); else errors(gen,method);
    }
}
