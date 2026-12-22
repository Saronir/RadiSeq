#ifndef RADISEQ_SEGMENT_BYTE_BUDGET_H
#define RADISEQ_SEGMENT_BYTE_BUDGET_H
#include <algorithm>
#include <condition_variable>
#include <cstddef>
#include <limits>
#include <mutex>
#include <optional>
#include <stdexcept>
#include <string>
#include <utility>

namespace radiseq {
// The budget MUST outlive every lease. In the sequencing engine it is created
// before the queues and all threads are joined before the budget is destroyed.
class SegmentByteBudget {
public:
    struct Stats {
        std::size_t live = 0, peak = 0, waits = 0, contexts = 0, peak_contexts = 0;
    };

    class Lease {
        friend class SegmentByteBudget;
        SegmentByteBudget* owner = nullptr;
        std::size_t amount = 0;

        Lease(SegmentByteBudget* b, std::size_t n) : owner(b), amount(n) {}

    public:
        Lease(const Lease&) = delete;
        Lease& operator=(const Lease&) = delete;

        Lease(Lease&& other) noexcept
            : owner(std::exchange(other.owner, nullptr)), amount(other.amount) {}

        Lease& operator=(Lease&&) = delete;

        ~Lease() {
            if (owner)
                owner->release(amount);
        }

        std::size_t bytes() const { return amount; }
    };

    explicit SegmentByteBudget(std::size_t limit) : limit_(limit) {}

    std::optional<Lease> acquire(std::size_t bytes) {
        if (!bytes)
            throw std::invalid_argument("Zero segment reservation");
        if (limit_ && bytes > limit_)
            throw std::runtime_error(
                "Segment requires " + std::to_string(bytes) +
                " bytes, exceeds segment_memory_budget_mib; increase the budget (or set 0 to disable)");
        std::unique_lock<std::mutex> lock(mutex_);
        auto fits = [&] {
            return closed_ || (!limit_ ? bytes <= std::numeric_limits<std::size_t>::max() - stats_.live
                                       : bytes <= limit_ - stats_.live);
        };
        if (!fits()) {
            ++stats_.waits;
            cv_.wait(lock, fits);
        }
        if (closed_)
            return std::nullopt;
        stats_.live += bytes;
        stats_.peak = std::max(stats_.peak, stats_.live);
        ++stats_.contexts;
        stats_.peak_contexts = std::max(stats_.peak_contexts, stats_.contexts);
        return Lease(this, bytes);
    }

    void close() {
        {
            std::lock_guard<std::mutex> lock(mutex_);
            closed_ = true;
        }
        cv_.notify_all();
    }

    Stats stats() const {
        std::lock_guard<std::mutex> lock(mutex_);
        return stats_;
    }

private:
    void release(std::size_t bytes) {
        {
            std::lock_guard<std::mutex> lock(mutex_);
            stats_.live -= bytes;
            --stats_.contexts;
        }
        cv_.notify_all();
    }

    const std::size_t limit_;
    mutable std::mutex mutex_;
    std::condition_variable cv_;
    Stats stats_;
    bool closed_ = false;
};
} // namespace radiseq
#endif
