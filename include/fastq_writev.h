#ifndef RADISEQ_FASTQ_WRITEV_H
#define RADISEQ_FASTQ_WRITEV_H

#include <sys/uio.h>
#include <cerrno>
#include <cstddef>
#include <stdexcept>

namespace radiseq {
// Consume a private array of descriptors. Payloads remain owned by the writer
// until both mates have been accepted. Limit callers to 12 vectors per call.
template <class Write, class Check>
inline void write_all_vectors(iovec* v, int n, Write send, Check check) {
    while (n > 0) {
        while (n && !v->iov_len) {
            ++v;
            --n;
        }
        if (!n)
            return;
        check();
        const ssize_t result = send(v, n);
        if (result < 0 && errno == EINTR)
            continue;
        if (result <= 0)
            throw std::runtime_error("FASTQ write failed");
        auto bytes = static_cast<std::size_t>(result);
        while (n && bytes >= v->iov_len) {
            bytes -= v->iov_len;
            ++v;
            --n;
        }
        if (bytes) {
            if (!n)
                throw std::runtime_error("Invalid FASTQ write count");
            v->iov_base = static_cast<char*>(v->iov_base) + bytes;
            v->iov_len -= bytes;
        }
    }
}
} // namespace radiseq
#endif
