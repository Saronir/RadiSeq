// Standalone benchmark for previous and current bulk allocation kernels.
#include "bulk_legacy_reference.h"
#include <chrono>
#include <iostream>
#include <iomanip>
#include <string>
int main(int argc,char** argv) try {
    if(argc!=5) throw std::runtime_error("usage: bulk_allocation_benchmark legacy|multinomial FRAGMENTS CELLS RECORDS");
    const std::string mode=argv[1];
    const auto fragments=std::stoll(argv[2]);
    const auto cells=std::stoi(argv[3]),records=std::stoi(argv[4]);
    if(fragments<0 || cells<1 || records<1 || (mode!="legacy" && mode!="multinomial"))
        throw std::runtime_error("Invalid benchmark arguments");
    std::vector<std::vector<double>> weights(cells,std::vector<double>(2*records,0));
    for(int c=0;c<cells;++c) for(int r=0;r<records;++r)
        if(r%13 || records==1) weights[c][2*r+1]=(r%23+1)*(1+(c%7)*.1);
    std::mt19937 gen(12345);
    const auto start=std::chrono::steady_clock::now();
    const auto result=mode=="legacy"?legacy_bulk_allocate(weights,fragments,cells,gen):
        radiseq::allocate_bulk_fragments(weights,fragments,cells,gen);
    const auto t=std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();
    radiseq::FragmentCount count=0;
    std::size_t assigned=0;
    for(std::size_t c=0;c<result.size();++c)
        for(auto [r,k]:result[c]) {
            if(!r || r>static_cast<std::size_t>(records) || !weights[c][2*r-1] || k<=0)
                throw std::runtime_error("Invalid allocation");
            count+=k; ++assigned;
        }
    if(count!=fragments) throw std::runtime_error("Allocation lost fragments");
    std::cout<<std::setprecision(12)<<"allocation_seconds="<<t<<" fragments="<<count<<" nonzero_records="<<assigned<<'\n';
} catch(const std::exception& e) { std::cerr<<e.what()<<'\n'; return 1; }
