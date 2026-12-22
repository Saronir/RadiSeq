#ifndef RADISEQ_FASTQ_WRITER_H
#define RADISEQ_FASTQ_WRITER_H

#include "fastq_gzip.h"
#include "fastq_writev.h"
#include "run_integrity.h"
#include <cerrno>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <string>
#include <string_view>
#include <unistd.h>
#include <vector>

namespace radiseq {
// Each writer owns a private partial file. This also protects callers of the
// sequencing API that do not use the main program's run transaction.
class FastqWriter {
    gzFile file = nullptr;
    std::ofstream plain;
    int raw = -1;
    // A parallel encoder only runs when it receives work. If a stream has
    // no jobs, seal() still has to produce a complete empty gzip member.
    int empty_gzip_level = -1;
    std::string path, part;

public:
    explicit FastqWriter(const std::string& filename, int level, bool compress, std::string_view mode)
        : path(filename) {
        std::string pattern = path + ".part.XXXXXX";
        std::vector<char> name(pattern.begin(), pattern.end());
        name.push_back(0);
        int fd = mkstemp(name.data());
        if (fd < 0)
            throw std::runtime_error("Cannot create partial FASTQ: " + path);
        part = name.data();
        // In parallel mode workers supply complete gzip members. Passing
        // them to gzwrite here would compress the same payload twice.
        if (mode == "parallel-gzip") {
            raw = fd;
            empty_gzip_level = level;
            return;
        }
        if (compress) {
            file = gzdopen(fd, ("wb" + std::to_string(level)).c_str());
            if (!file) {
                ::close(fd);
                std::remove(part.c_str());
                throw std::runtime_error("Cannot open FASTQ: " + path);
            }
            gzbuffer(file, 1024 * 1024);
        } else {
            if (mode == "fd" || mode == "batch") {
                raw = fd;
                return;
            }
            ::close(fd);
            plain.open(part, std::ios::binary);
            if (!plain) {
                std::remove(part.c_str());
                throw std::runtime_error("Cannot open FASTQ: " + path);
            }
        }
    }

    ~FastqWriter() {
        if (raw >= 0)
            ::close(raw);
        if (file)
            gzclose(file);
        if (plain.is_open())
            plain.close();
        if (!part.empty())
            std::remove(part.c_str());
    }

    FastqWriter(const FastqWriter&) = delete;

    void write(std::string_view record) {
        radiseq::check_interrupted();
        if (raw >= 0) {
            iovec member{const_cast<char*>(record.data()), record.size()};
            write_vectors(&member, 1);
            empty_gzip_level = -1;
            return;
        }
        if (plain.is_open()) {
            plain.write(record.data(), static_cast<std::streamsize>(record.size()));
            if (!plain)
                throw std::runtime_error("FASTQ write failed");
            return;
        }
        std::size_t offset = 0;
        while (offset < record.size()) {
            const auto n =
                static_cast<unsigned>(std::min<std::size_t>(record.size() - offset, 1U << 30));
            const int written = gzwrite(file, record.data() + offset, n);
            if (written <= 0)
                throw std::runtime_error("FASTQ compression/write failed");
            offset += static_cast<std::size_t>(written);
        }
    }

    void write_vectors(iovec* buffers, int count) {
        radiseq::write_all_vectors(
            buffers, count, [this](iovec* vec, int n) { return ::writev(raw, vec, n); },
            [] { radiseq::check_interrupted(); });
    }

    void seal() {
        if (empty_gzip_level >= 0) {
            radiseq::FastqBuffer empty;
            radiseq::GzipMembers(empty_gzip_level).encode(empty);
            write(empty.view());
        }
        if (raw >= 0) {
            const int fd = raw;
            raw = -1; // Never retry a failed close on a possibly recycled descriptor.
            if (::close(fd) != 0)
                throw std::runtime_error("FASTQ close failed");
            return;
        }
        if (file) {
            auto handle = file;
            file = nullptr;
            if (gzclose(handle) != Z_OK)
                throw std::runtime_error("FASTQ close failed");
        } else {
            plain.close();
            if (!plain)
                throw std::runtime_error("FASTQ close failed");
        }
    }

    // Commit within the staging directory only after both mates are sealed.
    // A hard link fails atomically if the destination already exists.
    void publish() {
        if (::link(part.c_str(), path.c_str()) != 0)
            throw std::runtime_error("Cannot publish FASTQ without overwriting: " + path + ": " +
                                     std::strerror(errno));
        if (std::remove(part.c_str()) != 0)
            throw std::runtime_error("Cannot remove partial FASTQ link: " + part);
        part.clear();
    }
};

} // namespace radiseq
#endif
