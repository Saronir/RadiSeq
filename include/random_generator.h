#ifndef RANDOM_GENERATOR_H
#define RANDOM_GENERATOR_H

// Workers index local_mt by their assigned job slot. Mutation helpers use
// a separate serial stream, so read scheduling cannot change mutation truth.
#include "read_rng.h"
#include <chrono>
#include <random>
#include <vector>
#include <type_traits>
#include <algorithm>
#include <stdexcept>

namespace rng {

inline std::mt19937 mutation_mt;

inline void initMutationSeed(unsigned seed) {
    std::seed_seq s{seed, 0x4d555441U};
    mutation_mt.seed(s);
}

inline std::mt19937 mt;
inline std::vector<WorkerEngine> local_mt;

// Function to initialize mt19937 rng with random seeds
inline std::mt19937 init() {
    std::random_device rd;
    std::seed_seq ss{
        static_cast<unsigned int>(std::chrono::steady_clock::now().time_since_epoch().count()),
        rd(),
        rd(),
        rd(),
        rd(),
        rd(),
        rd(),
        rd()};
    return std::mt19937{ss};
}

// Initialize the worker engines with a fixed seed
inline void initThreadLocalFixedSeed(unsigned int seed, int nThreads) {
    local_mt.resize(nThreads);
    for (int i = 0; i < nThreads; i++) {
        local_mt[i] = std::mt19937(seed + i);
    }
}

// Initialize the worker engines with random seeds
inline void initThreadLocalRandomSeed(int nThreads) {
    local_mt.resize(nThreads);
    for (int i = 0; i < nThreads; i++) {
        local_mt[i] = init();
    }
}

// Function to generate a random integer number in given range, inclusive of the bounds
// Third optional argument can be used to switch to a particular worker engine if needed
// Template is used to switch between int, long, short etc. types
template <typename T, typename = std::enable_if_t<std::is_integral_v<T>>>
inline T rand_int(T lowerBound, T upperBound, int threadID = 0) {
    auto& generator = local_mt[threadID];
    std::uniform_int_distribution<T> dist(lowerBound, upperBound);
    return dist(generator);
}

// std::uniform_real_distribution samples a half-open interval [lowerBound, upperBound).
// Third optional argument can be used to switch to a particular worker engine if needed
inline double rand_double(double lowerBound, double upperBound, int threadID = 0) {
    auto& generator = local_mt[threadID];
    std::uniform_real_distribution<double> dist(lowerBound, upperBound);
    return dist(generator);
}

// Legacy Monte Carlo estimate with a one-sample correction. The read
// generator uses binomial_distribution below to sample counts directly.
// Fourth optional argument can be used to switch to a particular worker engine if needed
inline double binomial_cdf(size_t k, double p, size_t n, int threadID = 0) {
    auto& generator = local_mt[threadID];
    std::binomial_distribution<size_t> dist(n, p);
    size_t successes = 0;

    for (size_t i = 0; i < n; ++i) {
        if (dist(generator) >= k)
            successes++;
    }

    double probability = 1.0 - static_cast<double>(successes + 1) / static_cast<double>(n);
    return probability;
}

inline size_t binomial_distribution(double p, size_t n, int threadID = 0) {
    auto& generator = local_mt[threadID];
    std::binomial_distribution<size_t> dist(n, p);
    return dist(generator);
}

// Function for weighted random integer selection. The sum of all weights needs to be 1 and
// the returned value will be in the range [1, weights.size()]
// Third optional argument can be used to switch to a particular worker engine if needed
inline int weighted_rand_int(const std::vector<double>& weights, int threadID = 0) {
    auto& generator = local_mt[threadID];
    std::uniform_real_distribution<double> dist(0.0, 1.0);
    double randomNumber = dist(generator);

    double cumulativeProbability = 0.0;
    for (size_t i = 0; i < weights.size(); ++i) {
        cumulativeProbability += weights[i];
        if (randomNumber <= cumulativeProbability) {
            return (static_cast<int>(i) + 1);
        }
    }
    return (0);
}

inline int poisson_sample(double mean) {
    auto& generator = mutation_mt;
    std::poisson_distribution<int> dist(mean);
    return dist(generator);
}

inline int int_sample(int lowerBound, int upperBound) {
    auto& generator = mutation_mt;
    std::uniform_int_distribution<int> dist(lowerBound, upperBound);
    return dist(generator);
}

inline double double_sample_0to1() {
    auto& generator = mutation_mt;
    static thread_local std::uniform_int_distribution<int> dist(0, 999999999);
    return dist(generator) / 1e9;
}

inline std::vector<int> unique_random(int min, int max, std::size_t count) {
    if (min > max) {
        throw std::invalid_argument("min must be <= max");
    }

    std::size_t range = static_cast<std::size_t>(max - min + 1);

    if (count > range) {
        throw std::invalid_argument("count cannot be larger than range");
    }

    std::vector<int> values;
    values.reserve(range);

    for (int i = min; i <= max; ++i) {
        values.push_back(i);
    }

    // Static generator so it's not re-seeded every call
    static thread_local std::mt19937 gen(std::random_device{}());

    std::shuffle(values.begin(), values.end(), gen);

    values.resize(count);
    return values;
}

inline std::vector<int> non_unique_random(int min, int max, std::size_t count) {
    std::vector<int> result;

    std::random_device rd;
    std::mt19937 gen(rd());
    std::uniform_int_distribution<> dist(min, max);

    for (int i = 0; i < count; ++i) {
        result.push_back(dist(gen));
    }

    return result;
}

template <typename T> inline void shuffleVector(std::vector<T>& v) {
    static std::mt19937 gen(std::random_device{}());
    std::shuffle(v.begin(), v.end(), gen);
}

inline std::string random_id(std::size_t length = 6) {
    static constexpr char charset[] = "0123456789"
                                      "ABCDEFGHIJKLMNOPQRSTUVWXYZ"
                                      "abcdefghijklmnopqrstuvwxyz";

    auto& rng = mutation_mt;
    static std::uniform_int_distribution<std::size_t> dist(0, sizeof(charset) - 2);

    std::string result;
    result.reserve(length);

    for (std::size_t i = 0; i < length; ++i) {
        result += charset[dist(rng)];
    }

    return result;
}

} // namespace rng

#endif