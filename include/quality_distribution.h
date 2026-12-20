#ifndef RADISEQ_QUALITY_DISTRIBUTION_H
#define RADISEQ_QUALITY_DISTRIBUTION_H
#include <utility>
#include <vector>
// One contiguous array per cycle. Keys use the original integer CDF scale,
// preserving the legacy uniform-integer sampling and rounding.
using QualityCdf = std::vector<std::pair<unsigned int,unsigned short>>;
using QualityProfile = std::vector<QualityCdf>;
#endif
