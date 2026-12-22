#include "fasta_span.h"
#include "run_integrity.h"
#include <openssl/evp.h>
#include <algorithm>
#include <array>
#include <atomic>
#include <cerrno>
#include <cmath>
#include <csignal>
#include <cstring>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <memory>
#include <set>
#include <sstream>
#include <stdexcept>
#include <sys/stat.h>
#include <unistd.h>
#include <fcntl.h>

namespace radiseq {
namespace fs = std::filesystem;

namespace {
static_assert(std::atomic<int>::is_always_lock_free, "Signal flag must be lock-free");
std::atomic<int> interrupted{0};

void interrupt_handler(int signal) {
    interrupted.store(signal, std::memory_order_relaxed);
}

struct Digest {
    std::unique_ptr<EVP_MD_CTX, decltype(&EVP_MD_CTX_free)> ctx{EVP_MD_CTX_new(), EVP_MD_CTX_free};

    Digest() {
        if (!ctx || EVP_DigestInit_ex(ctx.get(), EVP_sha256(), nullptr) != 1)
            throw std::runtime_error("Cannot initialize SHA-256");
    }

    void update(const char* data, std::size_t n) {
        if (EVP_DigestUpdate(ctx.get(), data, n) != 1)
            throw std::runtime_error("SHA-256 update failed");
    }

    std::string finish() {
        unsigned char bytes[EVP_MAX_MD_SIZE];
        unsigned n = 0;
        if (EVP_DigestFinal_ex(ctx.get(), bytes, &n) != 1 || n != 32)
            throw std::runtime_error("SHA-256 finalization failed");
        std::ostringstream out;
        out << std::hex << std::setfill('0');
        for (unsigned i = 0; i < n; ++i)
            out << std::setw(2) << static_cast<unsigned>(bytes[i]);
        return out.str();
    }
};

bool present(const fs::path& p) {
    return fs::symlink_status(p).type() != fs::file_type::not_found;
}

std::runtime_error sys_error(const std::string& message) {
    return std::runtime_error(message + ": " + std::strerror(errno));
}

void sync_path(const fs::path& p, int flags) {
    const int fd = ::open(p.c_str(), O_RDONLY | O_CLOEXEC | flags);
    if (fd < 0)
        throw sys_error("Cannot open for fsync " + p.string());
    int result;
    do {
        result = ::fsync(fd);
    } while (result < 0 && errno == EINTR);
    const int saved = errno;
    ::close(fd);
    if (result < 0) {
        errno = saved;
        throw sys_error("Cannot synchronize " + p.string());
    }
}

void sync_directory(const fs::path& p) {
    sync_path(p.empty() ? fs::path(".") : p, O_DIRECTORY);
}

} // namespace

void install_interrupt_handlers() {
    std::signal(SIGINT, interrupt_handler);
    std::signal(SIGTERM, interrupt_handler);
}

void check_interrupted() {
    if (interrupted.load(std::memory_order_relaxed))
        throw std::runtime_error("Simulation interrupted; outputs not committed");
}

std::string sha256_file(const std::string& path) {
    std::ifstream in(path, std::ios::binary);
    if (!in)
        throw std::runtime_error("Cannot hash input: " + path);
    Digest digest;
    std::vector<char> buf(1 << 20);
    while (in) {
        check_interrupted();
        in.read(buf.data(), buf.size());
        if (in.gcount())
            digest.update(buf.data(), static_cast<std::size_t>(in.gcount()));
    }
    if (!in.eof() || in.bad())
        throw std::runtime_error("Input hash read failed: " + path);
    return digest.finish();
}

ReferenceScan scan_reference(const std::string& path, bool standalone) {
    // Hash and parse the same stream. Bound memory even for unwrapped FASTA.
    std::ifstream in(path, std::ios::binary);
    if (!in)
        throw std::runtime_error("Cannot read reference FASTA: " + path);
    Digest digest;
    std::vector<char> buf(1 << 20);
    std::vector<std::pair<std::string, long>> records;
    std::set<std::string> ids;
    bool line_start = true, header = false, token_done = false;
    std::string id;
    // The standalone layout also checks uniqueness using space, tab and CR
    // as delimiters. Identity accepts vertical tab and form feed as well.
    std::set<std::string> layout_ids;
    std::string layout_id;
    bool layout_done = false;
    auto end_header = [&] {
        if (standalone && !layout_ids.insert(layout_id).second)
            throw std::runtime_error("Duplicate FASTA identifier: " + layout_id);
        layout_id.clear();
        layout_done = false;
        if (id.empty() || !ids.insert(id).second)
            throw std::runtime_error("Empty or duplicate FASTA identifier: " + id);
        records.emplace_back(id, 0);
        header = false;
    };
    while (in) {
        check_interrupted();
        in.read(buf.data(), buf.size());
        const auto n = static_cast<std::size_t>(in.gcount());
        if (n)
            digest.update(buf.data(), n);
        for (std::size_t i = 0; i < n; ++i) {
            const unsigned char c = buf[i];
            if (c == '\n') {
                if (header)
                    end_header();
                line_start = true;
                continue;
            }
            if (line_start && c == '>') {
                if (!records.empty() && !records.back().second)
                    throw std::runtime_error("Empty FASTA record");
                header = true;
                token_done = false;
                id.clear();
                line_start = false;
                continue;
            }
            // Try once per line or buffer boundary. Mixed whitespace, CRLF
            // and malformed fragments fall through to the scalar parser.
            if ((line_start || i == 0) && !header && !records.empty()) {
                const auto run = fasta_letter_run(buf.data() + i, n - i);
                if (run) {
                    auto& length = records.back().second;
                    if (length > std::numeric_limits<long>::max() - static_cast<long>(run))
                        throw std::overflow_error("FASTA chromosome length overflow");
                    length += static_cast<long>(run);
                    line_start = false;
                    i += run - 1;
                    continue;
                }
            }
            line_start = false;
            const bool space = c == ' ' || c == '\t' || c == '\r' || c == '\v' || c == '\f';
            if (header && standalone && !layout_done) {
                if (c == ' ' || c == '\t' || c == '\r')
                    layout_done = !layout_id.empty();
                else
                    layout_id += static_cast<char>(c);
            }
            if (header) {
                if (space) {
                    if (!id.empty())
                        token_done = true;
                } else if (!token_done) {
                    if (id.size() >= 65536)
                        throw std::runtime_error("FASTA identifier too long");
                    id += static_cast<char>(c);
                }
                continue;
            }
            if (space)
                continue;
            if (records.empty() || !((c >= 'A' && c <= 'Z') || (c >= 'a' && c <= 'z')))
                throw std::runtime_error("Malformed reference FASTA sequence");
            if (records.back().second == std::numeric_limits<long>::max())
                throw std::overflow_error("FASTA chromosome length overflow");
            ++records.back().second;
        }
    }
    if (in.bad() || !in.eof())
        throw std::runtime_error("Reference read failed: " + path);
    if (header)
        end_header();
    if (records.empty() || !records.back().second)
        throw std::runtime_error("Reference FASTA chromosome count mismatch or empty record");
    return {std::move(records), digest.finish()};
}

Json reference_identity(const std::string& path, int count, int mapping, int unpaired,
                        bool allow_extra) {
    return reference_identity(scan_reference(path), count, mapping, unpaired, allow_extra);
}

Json reference_identity(const ReferenceScan& scan, int count, int mapping, int unpaired,
                        bool allow_extra) {
    if (count < 1 || mapping < 0 || mapping > 2 || unpaired < 0 ||
        (mapping && ((count - unpaired) < 2 || (count - unpaired) % 2)))
        throw std::runtime_error("Invalid reference layout");
    if (!mapping)
        unpaired = 0;
    const auto paired = mapping ? (count - unpaired) / 2 : count;
    const auto needed = static_cast<std::size_t>(paired + unpaired);
    const auto& records = scan.records;
    if (records.empty() || !records.back().second || records.size() < needed ||
        (!allow_extra && records.size() != needed))
        throw std::runtime_error("Reference FASTA chromosome count mismatch or empty record");
    if (records.size() > needed)
        std::cerr << "WARNING: SDD layout uses first " << needed << " of " << records.size()
                  << " FASTA records; remaining contigs excluded\n";
    Json copies = Json::array();
    auto add = [&](std::size_t i) {
        copies.push_back({{"source_id", records.at(i).first},
                          {"source_index", i},
                          {"length", records.at(i).second}});
    };
    if (mapping == 1)
        for (int i = 0; i < paired; ++i) {
            add(i);
            add(i);
        }
    else if (mapping == 2)
        for (int c = 0; c < 2; ++c)
            for (int i = 0; i < paired; ++i)
                add(i);
    else
        for (int i = 0; i < paired; ++i)
            add(i);
    for (int i = 0; i < unpaired; ++i)
        add(paired + i);
    return {{"schema_version", 1},
            {"reference_sha256", scan.sha256},
            {"mapping", mapping},
            {"unpaired_chromosomes", unpaired},
            {"source_record_count", records.size()},
            {"chromosome_copies", copies}};
}

std::vector<long> reference_lengths(const Json& identity) {
    std::vector<long> sizes;
    for (const auto& r : identity.at("chromosome_copies")) {
        const auto len = r.at("length").get<long>();
        if (len < 1)
            throw std::runtime_error("Invalid reference identity length");
        sizes.push_back(len);
    }
    return sizes;
}

void validate_reference_lengths(const std::vector<long>& model, const std::vector<long>& actual,
                                double tolerance, bool exact) {
    if (model.size() != actual.size())
        throw std::runtime_error("SDD/reference chromosome count mismatch");
    if (!std::isfinite(tolerance) || tolerance < 0)
        throw std::runtime_error("Invalid chromosome length tolerance");
    std::size_t mismatches = 0;
    for (std::size_t i = 0; i < model.size(); ++i) {
        if (actual[i] < 1 || model[i] < 1)
            throw std::runtime_error("Invalid chromosome length");
        if (model[i] == actual[i])
            continue;
        const auto pct = 100.0L * std::abs(static_cast<long double>(model[i]) - actual[i]) / actual[i];
        if (exact || pct > tolerance)
            throw std::runtime_error(
                "SDD/reference chromosome " + std::to_string(i + 1) +
                " lengths significantly different (model=" + std::to_string(model[i]) +
                ", reference=" + std::to_string(actual[i]) + ")");
        ++mismatches;
    }
    if (mismatches)
        std::cerr << "WARNING: " << mismatches
                  << " SDD/reference chromosome lengths differ within tolerance; chromosome-local "
                     "coordinates retained, no rescaling; out-of-reference damage is rejected\n";
}

void validate_damage_bounds(const std::vector<long>& lengths, std::size_t chromosome,
                            std::size_t coordinate) {
    if (chromosome >= lengths.size() || coordinate < 1 ||
        coordinate > static_cast<std::size_t>(lengths[chromosome]))
        throw std::runtime_error("SDD damage coordinate outside reference chromosome " +
                                 std::to_string(chromosome + 1));
}

void sync_regular_file(const fs::path& p) {
    sync_path(p, 0);
}

void publish_json_exclusive(const fs::path& dest, const Json& j) {
    std::string pattern = dest.string() + ".part.XXXXXX";
    std::vector<char> b(pattern.begin(), pattern.end());
    b.push_back(0);
    const int fd = mkstemp(b.data());
    if (fd < 0)
        throw sys_error("Cannot create manifest");
    close(fd);
    const fs::path tmp = b.data();

    struct Guard {
        fs::path p;

        ~Guard() {
            std::error_code ec;
            fs::remove(p, ec);
        }
    } guard{tmp};

    std::ofstream out(tmp, std::ios::binary | std::ios::trunc);
    out << j.dump(2) << '\n';
    out.close();
    if (!out)
        throw std::runtime_error("Cannot write manifest: " + dest.string());
    sync_regular_file(tmp);
    if (::link(tmp.c_str(), dest.c_str()) != 0)
        throw sys_error("Cannot publish manifest without overwriting " + dest.string());
    try {
        sync_directory(dest.parent_path());
    } catch (...) {
        std::error_code ec;
        if (fs::equivalent(dest, tmp, ec) && !ec)
            fs::remove(dest, ec);
        throw;
    }
}

RunTransaction::RunTransaction(const std::string& output) {
    if (output.empty())
        throw std::runtime_error("Empty output directory");
    fs::create_directories(output);
    root_ = fs::canonical(output);
    lock_ = root_ / ".radiseq.lock";
    if (present(root_ / "temp"))
        throw std::runtime_error(
            "Cannot create run-owned temporary directory: existing output/temp is protected");
    if (present(root_ / "simulation_manifest.json"))
        throw std::runtime_error(
            "Output already contains simulation_manifest.json; use a fresh directory");
    if (::mkdir(lock_.c_str(), 0700) != 0)
        throw sys_error("Cannot acquire output lock (another run or stale lock): " + lock_.string());
    locked_ = true;
    try {
        std::ofstream owner(lock_ / "owner.txt");
        owner << "pid=" << getpid() << '\n';
        owner.close();
        if (!owner)
            throw std::runtime_error("Cannot write output lock owner");
        std::string pattern = (root_ / ".radiseq-stage-XXXXXX").string();
        std::vector<char> b(pattern.begin(), pattern.end());
        b.push_back(0);
        if (!mkdtemp(b.data()))
            throw sys_error("Cannot create staging directory");
        stage_ = b.data();
        if (!fs::create_directory(stage_ / "temp"))
            throw std::runtime_error("Cannot create run scratch directory");
    } catch (...) {
        cleanup();
        throw;
    }
}

// On rollback remove only names still linked to this run's staged files.
// An unrelated file replacing one of the published names belongs to its owner.
void RunTransaction::cleanup() noexcept {
    std::error_code ec;
    // Roll back only links to our own staged files. Never remove an unrelated replacement.
    for (const auto& p : published_) {
        ec.clear();
        if (fs::equivalent(p, stage_ / p.filename(), ec) && !ec)
            fs::remove(p, ec);
    }
    if (!stage_.empty()) {
        fs::remove_all(stage_, ec);
        if (ec)
            std::cerr << "WARNING: Cannot remove run staging directory: " << stage_ << " ("
                      << ec.message() << ")\n";
    }

    if (locked_) {
        fs::remove(lock_ / "owner.txt", ec);
        fs::remove(lock_, ec);
        locked_ = false;
    }
}

// Readers treat the manifest as the completion marker. Check the full set
// before the first link and keep the marker last even after sorting the files.
void RunTransaction::commit(Json manifest) {
    check_interrupted();
    std::vector<fs::path> files;
    Json outputs = Json::array();
    for (const auto& entry : fs::directory_iterator(stage_)) {
        if (entry.path().filename() == "temp")
            continue;
        if (!fs::is_regular_file(entry.symlink_status()) ||
            (entry.path().extension() == ".part" ||
             entry.path().filename().string().find(".part.") != std::string::npos))
            throw std::runtime_error("Unexpected unfinished staged output: " + entry.path().string());
        files.push_back(entry.path());
    }
    std::sort(files.begin(), files.end());
    for (const auto& p : files) {
        if (present(root_ / p.filename()))
            throw std::runtime_error("Output already exists; refusing overwrite: " +
                                     (root_ / p.filename()).string());
        outputs.push_back({{"name", p.filename().string()}, {"bytes", fs::file_size(p)}});
    }
    manifest["schema_version"] = 1;
    manifest["status"] = "complete";
    manifest["outputs"] = outputs;
    auto marker = stage_ / "simulation_manifest.json";
    publish_json_exclusive(marker, manifest);
    files.push_back(marker);
    published_.reserve(files.size());
    // Persist data before publishing any final name. Sync the output directory
    // before the final completion marker and again after publishing it.
    for (const auto& p : files) {
        check_interrupted();
        sync_regular_file(p);
    }
    for (const auto& p : files) {
        if (p == marker)
            sync_directory(root_);
        check_interrupted();
        const auto dest = root_ / p.filename();
        published_.push_back(dest);
        if (::link(p.c_str(), dest.c_str()) != 0) {
            published_.pop_back();
            throw sys_error("Cannot publish without overwriting " + dest.string());
        }
    }
    sync_directory(root_);
    // The completion manifest is the final link. All data files have closed.
    published_.clear();
}
} // namespace radiseq
