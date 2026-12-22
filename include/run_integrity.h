#ifndef RADISEQ_RUN_INTEGRITY_H
#define RADISEQ_RUN_INTEGRITY_H
#include <filesystem>
#include <string>
#include <vector>
#include <utility>
#include "json.hpp"

namespace radiseq {
using Json = nlohmann::json;
void install_interrupt_handlers();
void check_interrupted();
std::string sha256_file(const std::string& path);

// Raw-file SHA-256 plus ordered source identifiers and lengths; no full genome copies.
struct ReferenceScan {
    std::vector<std::pair<std::string, long>> records;
    std::string sha256;
};

ReferenceScan scan_reference(const std::string& path, bool standalone = false);
Json reference_identity(const ReferenceScan& scan, int count, int mapping, int unpaired,
                        bool allow_extra);
Json reference_identity(const std::string& path, int count, int mapping, int unpaired,
                        bool allow_extra);
std::vector<long> reference_lengths(const Json& identity);
void validate_reference_lengths(const std::vector<long>& model, const std::vector<long>& actual,
                                double tolerance, bool exact);
void validate_damage_bounds(const std::vector<long>& lengths, std::size_t chromosome,
                            std::size_t coordinate);
void sync_regular_file(const std::filesystem::path& path);
void publish_json_exclusive(const std::filesystem::path& dest, const Json& j);

class RunTransaction {
    std::filesystem::path root_, lock_, stage_;
    bool locked_ = false;
    std::vector<std::filesystem::path> published_;
    void cleanup() noexcept;

public:
    explicit RunTransaction(const std::string& output);

    ~RunTransaction() { cleanup(); }

    RunTransaction(const RunTransaction&) = delete;

    const std::filesystem::path& stage() const { return stage_; }

    const std::filesystem::path& root() const { return root_; }

    void commit(Json manifest);
};
} // namespace radiseq
#endif
