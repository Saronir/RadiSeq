#ifndef RADISEQ_TEST_BULK_LEGACY_REFERENCE_H
#define RADISEQ_TEST_BULK_LEGACY_REFERENCE_H
#include "bulk_allocation.h"
#include <numeric>

// Frozen pre-multinomial allocation loop, used only for benchmarks and
// distribution comparisons. The input is the same alternating FASTA layout.
inline std::vector<radiseq::BulkAllocation> legacy_bulk_allocate(
    const std::vector<std::vector<double>>& weights,radiseq::FragmentCount remaining,
    int nominal_cells,std::mt19937& gen) {
    using Count=radiseq::FragmentCount;
    std::vector<radiseq::BulkAllocation> out(weights.size());
    std::vector<std::size_t> eligible;
    std::vector<std::vector<double>> cdf(weights.size());
    for(std::size_t c=0;c<weights.size();++c) {
        for(std::size_t j=1;j<weights[c].size();j+=2) cdf[c].push_back(weights[c][j]);
        const double sum=std::accumulate(cdf[c].begin(),cdf[c].end(),0.0);
        if(sum>0) {
            std::partial_sum(cdf[c].begin(),cdf[c].end(),cdf[c].begin());
            eligible.push_back(c);
        }
    }
    const Count max_chunk=std::max<Count>(1,remaining/nominal_cells);
    while(remaining>0) {
        const auto c=eligible[std::uniform_int_distribution<std::size_t>(0,eligible.size()-1)(gen)];
        const auto chunk=std::uniform_int_distribution<Count>(1,std::min(remaining,max_chunk))(gen);
        const auto& w=cdf[c];
        for(Count k=0;k<chunk;++k) {
            const double u=std::uniform_real_distribution<double>(0,w.back())(gen);
            const auto record=std::min<std::size_t>(std::distance(w.begin(),std::upper_bound(w.begin(),w.end(),u)),w.size()-1);
            ++out[c][record+1];
        }
        remaining-=chunk;
    }
    return out;
}
#endif
