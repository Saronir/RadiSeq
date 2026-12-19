#ifndef RADISEQ_SEGMENT_CONTEXT_H
#define RADISEQ_SEGMENT_CONTEXT_H
#include <cstdint>
#include <memory>
#include <string>
#include <vector>

namespace radiseq {
// Published only as shared_ptr<const SegmentContext>. All read jobs own their
// context, so the loader can prepare the next record without touching workers.
struct SegmentContext {
    std::string chromosome_id, sequence;
    int read_length = 0, gc_bin_size = 0;
    long valid_region = 0;
    std::vector<double> gc_bins_bias, cumulative_gc_bins_bias;
    std::vector<long> initial_mda_sites;
    std::vector<double> cumulative_mda_bias;
};
using SegmentContextPtr = std::shared_ptr<const SegmentContext>;
struct SegmentBuildOptions {
    int read_length = 0, gc_bin_size = 0, minimum_fragment_length = 1;
    bool use_mda = false;
    std::uint64_t requested_fragments = 0;
    double coverage_per_cell = 0;
    std::uint64_t random_seed = 0, segment_index = 0;
};
SegmentContextPtr build_segment_context(std::string id, std::string sequence,
    const SegmentBuildOptions& options);
} // namespace radiseq
#endif
