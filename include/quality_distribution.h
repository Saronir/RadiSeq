#ifndef RADISEQ_QUALITY_DISTRIBUTION_H
#define RADISEQ_QUALITY_DISTRIBUTION_H
#include <utility>
#include <vector>

namespace radiseq::quality {
// Legacy ART profiles use inclusive upper bounds. A key of 1 has no mass.
inline constexpr unsigned outcomes = 10'000'000;
inline constexpr int first_draw = 2;
inline constexpr int last_draw = first_draw + static_cast<int>(outcomes) - 1;
} // namespace radiseq::quality

// One contiguous array per cycle. Keys use the original integer CDF scale,
// preserving the legacy uniform-integer sampling and rounding.
using QualityCdf = std::vector<std::pair<unsigned int, unsigned short>>;
using QualityProfile = std::vector<QualityCdf>;
#endif
