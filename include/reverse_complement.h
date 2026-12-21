#ifndef RADISEQ_REVERSE_COMPLEMENT_H
#define RADISEQ_REVERSE_COMPLEMENT_H

#include <cstddef>
#include <string_view>

namespace radiseq::rc {
struct Counts {
    std::size_t known = 0, gc = 0;
};

// Buffers must be disjoint. Uppercase A/C/G/T are known, all other bytes map to N.
using Transform = Counts (*)(const char*, char*, std::size_t);
struct Kernel {
    const char* name;
    Transform transform;  // skips counting for reads
    Transform count;      // also returns reference statistics
};

bool available(std::string_view name);
const Kernel& select(std::string_view name);
const Kernel& active();
} // namespace radiseq::rc
#endif
