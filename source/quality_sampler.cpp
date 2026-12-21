#include "quality_sampler.h"
#include "random_generator.h"
#include <algorithm>
#include <cstdint>
#include <cstdlib>
#include <stdexcept>
#include <string_view>

namespace radiseq::quality {
bool have_avx2() {
#ifdef RADISEQ_AVX2_TARGET
    return __builtin_cpu_supports("avx2");
#else
    return false;
#endif
}

Method selected_method() {
    const char* value = std::getenv("RADISEQ_QUALITY_SAMPLER");
    const std::string_view name = value ? value : "auto";
    if (name == "auto") return Method::indexed;
    if (name == "indexed") return Method::indexed;
    if (name == "binary") return Method::binary;
    if (name == "alias") return Method::alias;
    if (name == "avx2" && have_avx2()) return Method::avx2;
    if (name == "avx2") throw std::runtime_error("AVX2 quality sampling unavailable on this CPU or build");
    throw std::runtime_error("RADISEQ_QUALITY_SAMPLER must be auto, binary, avx2, indexed or alias");
}

const char* method_name(Method m) {
    switch (m) {
        case Method::avx2: return "avx2";
        case Method::indexed: return "indexed";
        case Method::alias: return "alias";
        default: return "binary";
    }
}

IndexedRow::IndexedRow(const QualityCdf& row) {
    if (row.empty() || row.back().first!=outcomes+1)
        throw std::runtime_error("Incomplete indexed quality CDF");
    unsigned previous=1;
    for (const auto& [key,score] : row) {
        if (key<previous || score>=80) throw std::runtime_error("Invalid quality CDF");
        previous=key;
    }
    auto it=row.begin();
    unsigned lo=2;
    for (auto& e:entries) {
        const unsigned hi=std::min(lo+width-1,outcomes+1);
        while (it->first<lo) ++it;
        e.last=static_cast<unsigned short>(std::min(it->first,hi)-lo);
        e.first=static_cast<unsigned char>(it->second);
        e.second=e.first;
        if (it->first<hi) {
            const auto next=it+1;
            e.second=next->first>=hi ? static_cast<unsigned char>(next->second) : search;
        }
        lo+=width;
    }
}

unsigned short IndexedRow::lookup(const QualityCdf& row,unsigned draw) const {
    return std::lower_bound(row.begin(),row.end(),draw,
        [](const auto& entry,unsigned key){return entry.first<key;})->second;
}

AliasRow::AliasRow(const QualityCdf& row) {
    // Collapse repeated scores before padding. At most 80 distinct scores
    // need at most 128 columns. Every power of two up to 128 divides 10^7.
    static_assert(outcomes % 128 == 0);
    std::array<unsigned,80> mass{};
    unsigned previous = 1;
    for (const auto& [key, score] : row) {
        if (key < previous || key > outcomes + 1)
            throw std::runtime_error("Invalid cumulative quality threshold");
        mass.at(score) += key - previous;
        previous = key;
    }
    if (previous != outcomes + 1) throw std::runtime_error("Incomplete alias distribution");
    const auto count = std::count_if(mass.begin(), mass.end(), [](unsigned n){return n != 0;});
    while ((1 << shift) < count) ++shift;
    const unsigned size = 1u << shift;
    const unsigned capacity = outcomes / size;
    columns.resize(size);
    unsigned j = 0;
    for (unsigned short q = 0; q < mass.size(); ++q)
        if (mass[q]) columns[j++] = {mass[q], q, q};
    std::vector<unsigned> small, large;
    for (unsigned i = 0; i < size; ++i)
        (columns[i].cutoff < capacity ? small : large).push_back(i);
    while (!small.empty()) {
        const unsigned a = small.back();
        small.pop_back();
        const unsigned b = large.back();
        large.pop_back();
        columns[a].alternate = columns[b].primary;
        columns[b].cutoff -= capacity - columns[a].cutoff;
        (columns[b].cutoff < capacity ? small : large).push_back(b);
    }
    // The remaining columns have exactly capacity tickets by mass conservation.
}

#ifdef RADISEQ_AVX2_TARGET
ThresholdBlock::ThresholdBlock(const QualityCdf& row, std::size_t start) {
    for (unsigned lane = 0; lane < 8; ++lane) {
        const auto& entry = row[std::min(start+lane,row.size()-1)];
        keys[lane] = static_cast<int>(entry.first);
        scores[lane] = entry.second;
    }
}
#endif

Sampler::Sampler(QualityProfile profile, Method method) : method_(method) {
    if (method == Method::avx2 && !have_avx2()) throw std::runtime_error("AVX2 unavailable");
    for (const auto& row : profile) {
        if (row.empty() || row.back().first != outcomes + 1)
            throw std::runtime_error("Incomplete quality CDF");
        if (method == Method::alias) aliases.emplace_back(row);
        if (method == Method::indexed) index.emplace_back(row);
#ifdef RADISEQ_AVX2_TARGET
        if (method == Method::avx2) {
            offsets.push_back(blocks.size());
            for (std::size_t i = 0; i < row.size(); i += 8) {
                blocks.emplace_back(row, i);
            }
        }
#endif
    }
    if (method == Method::binary || method == Method::indexed) cdf = std::move(profile);
}

#ifdef RADISEQ_AVX2_TARGET
// Dispatch once per read, including in portable builds without global -mavx2.
RADISEQ_AVX2_TARGET void Sampler::fill_avx2(std::vector<short>& quality, int length, int thread) const {
    // Resolve the engine once per read. Retain the standard distribution
    // so the exact rejection draws and the next engine word stay unchanged.
    if (auto* gen=rng::local_mt[thread].batch()) {
        std::uniform_int_distribution<int> distribution(2, outcomes+1);
        quality.resize(length);
        for (int i=0; i<length; ++i) {
            const unsigned draw=distribution(*gen);
            quality[i]=ThresholdBlock::sample(blocks.data()+offsets[i], draw);
        }
        return;
    }
    for (int i = 0; i < length; ++i) {
        const auto draw = static_cast<unsigned>(rng::rand_int(2,10000001,thread));
        quality.push_back(ThresholdBlock::sample(blocks.data()+offsets[i], draw));
    }
}
#endif

namespace {
// libstdc++ uses Lemire downscaling for a 32-bit engine. Specializing this
// one constant range removes per-base distribution dispatch. On other
// libraries keep their own mapping, including rejection and draw count.
bool compatible_ticket_mapping() {
#if defined(_GLIBCXX_RELEASE) && _GLIBCXX_RELEASE >= 11 && _GLIBCXX_RELEASE <= 16 && !defined(RADISEQ_STD_QUALITY_DRAWS)
    struct Probe {
        using result_type=rng::BulkMT::result_type;
        static constexpr result_type min() { return 0; }
        static constexpr result_type max() { return 0xffffffffu; }
        unsigned count=0;
        result_type operator()() {
            constexpr unsigned words[]={0,1,0x80000000u,0xffffffffu,0x456789abu};
            return count<5 ? words[count++] : max();
        }
    } probe;
    std::uniform_int_distribution<int> dist(2,outcomes+1);
    // Check rejections at zero and the midpoint, plus both endpoints.
    return dist(probe)==2 && probe.count==2 && dist(probe)==outcomes+1 &&
           probe.count==4 && dist(probe)==2+int((0x456789abULL*outcomes)>>32) && probe.count==5;
#else
    return false;
#endif
}

struct TicketDraw {
    unsigned operator()(rng::BulkMT& gen) const {
        constexpr auto reject=(std::uint64_t{1}<<32)%outcomes;
        for (;;) {
            const std::uint64_t product=std::uint64_t{gen()}*outcomes;
            if (static_cast<std::uint32_t>(product)>=reject)
                return 2+static_cast<unsigned>(product>>32);
        }
    }
};
} // namespace

void Sampler::fill(std::vector<short>& quality, int length, int thread) const {
    quality.clear();
    quality.reserve(length);
#ifdef RADISEQ_AVX2_TARGET
    if (method_ == Method::avx2) return fill_avx2(quality, length, thread);
#endif
    if (method_ == Method::indexed) {
        quality.resize(length);
        auto fill_indexed=[&](auto& gen,auto draw) {
            for (int i=0; i<length; ++i)
                quality[i]=index[i].sample(cdf[i],draw(gen));
        };
        static const bool compatible=compatible_ticket_mapping();
        auto& engine=rng::local_mt[thread];
        if (auto* gen=engine.batch(); gen && compatible) fill_indexed(*gen,TicketDraw{});
        else fill_indexed(engine,std::uniform_int_distribution<int>(2,outcomes+1));
        return;
    }
    if (method_ == Method::alias) {
        for (int i = 0; i < length; ++i) {
            const auto draw = static_cast<unsigned>(rng::rand_int(2,10000001,thread));
            quality.push_back(aliases[i].sample(draw));
        }
        return;
    }
    for (int i = 0; i < length; ++i) {
        const auto draw = static_cast<unsigned>(rng::rand_int(2,10000001,thread));
        const auto& cycle = cdf[i];
        const auto it = std::lower_bound(cycle.begin(),cycle.end(),draw,
            [](const auto& entry,unsigned key){ return entry.first < key; });
        quality.push_back(it->second);
    }
}
} // namespace radiseq::quality
