#ifndef RADISEQ_THREAD_POOL_H
#define RADISEQ_THREAD_POOL_H
#include <condition_variable>
#include <cstddef>
#include <deque>
#include <functional>
#include <future>
#include <memory>
#include <mutex>
#include <stdexcept>
#include <thread>
#include <type_traits>
#include <vector>
#include <utility>

namespace radiseq {
// One pool for the lifetime of a run. Only the coordinator submits tasks;
// no task submits and waits for another task (no nested-pool deadlock).
// The coordinator explicitly bounds each phase's submitted work.
class ThreadPool {
    std::mutex mutex_;
    std::condition_variable ready_;
    std::deque<std::function<void()>> jobs_;
    std::vector<std::thread> workers_;
    bool stopping_ = false;

    void stop() noexcept {
        {
            std::lock_guard<std::mutex> lock(mutex_);
            stopping_ = true;
        }
        ready_.notify_all();
        for (auto& thread : workers_)
            if (thread.joinable())
                thread.join();
    }

public:
    explicit ThreadPool(std::size_t size) {
        workers_.reserve(size);
        try {
            for (std::size_t i = 0; i < size; ++i)
                workers_.emplace_back([this] {
                    while (true) {
                        std::function<void()> job;
                        {
                            std::unique_lock<std::mutex> lock(mutex_);
                            ready_.wait(lock, [this] { return stopping_ || !jobs_.empty(); });
                            if (jobs_.empty())
                                return;
                            job = std::move(jobs_.front());
                            jobs_.pop_front();
                        }
                        job(); // packaged_task contains the exception
                    }
                });
        } catch (...) {
            stop();
            throw;
        }
    }

    ~ThreadPool() { stop(); }

    ThreadPool(const ThreadPool&) = delete;
    ThreadPool& operator=(const ThreadPool&) = delete;

    std::size_t size() const noexcept { return workers_.size(); }

    template <class F> auto submit(F&& f) {
        using R = std::invoke_result_t<F>;
        auto task = std::make_shared<std::packaged_task<R()>>(std::forward<F>(f));
        auto result = task->get_future();
        if (workers_.empty()) {
            (*task)();
            return result;
        }
        {
            std::lock_guard<std::mutex> lock(mutex_);
            if (stopping_)
                throw std::runtime_error("Thread pool stopped");
            jobs_.emplace_back([task] { (*task)(); });
        }
        ready_.notify_one();
        return result;
    }
};

// Keep the inputs captured by a batch alive through partial submission or
// a failed get(). Already retrieved futures are invalid and need no wait.
template <class Result> struct TaskBatch {
    std::vector<std::future<Result>> jobs;

    ~TaskBatch() {
        for (auto& job : jobs)
            if (job.valid())
                job.wait();
    }
};

// 0 retains legacy ART worker count; otherwise main is part of budget.
inline std::size_t pool_workers(int legacy_art_workers, int total_budget) {
    if (legacy_art_workers < 1 || total_budget < 0)
        throw std::invalid_argument("Invalid thread budget");
    return total_budget ? static_cast<std::size_t>(total_budget - 1)
                        : static_cast<std::size_t>(legacy_art_workers) + 3;
}
} // namespace radiseq
#endif
