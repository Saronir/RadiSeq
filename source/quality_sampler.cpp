#if defined(__AVX512F__) && !defined(__clang__)
#pragma GCC target("no-avx512f")
#endif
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

namespace { bool compatible_ticket_mapping(); }

bool available(Method method) {
    if(method==Method::avx2) return have_avx2();
    if(method!=Method::simd256 && method!=Method::simd512) return true;
#if defined(RADISEQ_AVX2_TARGET) && !defined(RADISEQ_DISABLE_SIMD)
    if(!compatible_ticket_mapping()) return false;
    if(method==Method::simd256) return have_avx2();
#ifndef RADISEQ_DISABLE_AVX512
    return __builtin_cpu_supports("avx512f") && __builtin_cpu_supports("avx512bw");
#endif
#endif
    return false;
}

Method selected_method() {
    const char* value = std::getenv("RADISEQ_QUALITY_SAMPLER");
    const std::string_view name = value ? value : "auto";
    if (name == "auto") return Method::indexed;
    if (name=="simd256" || name=="simd512") {
        const auto method=name=="simd256" ? Method::simd256 : Method::simd512;
        if(!available(method)) throw std::runtime_error("Requested SIMD quality sampler unavailable on this CPU, library or build");
        return method;
    }
    if (name == "indexed") return Method::indexed;
    if (name == "binary") return Method::binary;
    if (name == "alias") return Method::alias;
    if (name == "avx2" && have_avx2()) return Method::avx2;
    if (name == "avx2") throw std::runtime_error("AVX2 quality sampling unavailable on this CPU or build");
    throw std::runtime_error("RADISEQ_QUALITY_SAMPLER must be auto, binary, avx2, indexed, simd256, simd512 or alias");
}

const char* method_name(Method m) {
    switch (m) {
        case Method::avx2: return "avx2";
        case Method::simd256: return "simd256";
        case Method::simd512: return "simd512";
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
    if(!available(method)) throw std::runtime_error("Requested quality method unavailable");
    const bool simd=method==Method::simd256 || method==Method::simd512;
    if(simd || method==Method::indexed) index.reserve(profile.size());
    for (const auto& row : profile) {
        if (row.empty() || row.back().first != outcomes + 1)
            throw std::runtime_error("Incomplete quality CDF");
        if (method == Method::alias) aliases.emplace_back(row);
        if (method == Method::indexed || simd) index.emplace_back(row);
        if(simd){
            // Encoded explicitly, independent of struct padding and aliasing.
            for(const auto& e:index.back().entries)
                packed.push_back(static_cast<int>(unsigned(e.last) | unsigned(e.first)<<16 | unsigned(e.second)<<24));
        }
#ifdef RADISEQ_AVX2_TARGET
        if (method == Method::avx2) {
            offsets.push_back(blocks.size());
            for (std::size_t i = 0; i < row.size(); i += 8) {
                blocks.emplace_back(row, i);
            }
        }
#endif
    }
    if (method == Method::binary || method == Method::indexed || simd) cdf = std::move(profile);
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

void Sampler::scalar_group(short* dst,int begin,int count,rng::BulkMT& gen) const {
    for(int i=begin;i<begin+count;++i)
        dst[i]=index[i].sample(cdf[i],TicketDraw{}(gen));
}

#if defined(RADISEQ_AVX2_TARGET) && !defined(RADISEQ_DISABLE_SIMD)
namespace {
constexpr unsigned stride=(outcomes+IndexedRow::width-1)/IndexedRow::width;
constexpr unsigned reject_limit=(std::uint64_t{1}<<32)%outcomes;

// The rare dense bucket requires the original CDF. Only revisit flagged
// cycles, using their original tickets without touching the generator.
inline void repair(short* dst, const QualityCdf* cdf, const IndexedRow* index,
                   unsigned mask, const unsigned* tickets) {
    while(mask){
        const unsigned j=__builtin_ctz(mask);
        dst[j]=index[j].lookup(cdf[j],tickets[j]+2);
        mask&=mask-1;
    }
}
} // namespace

// Consume a group only after every product passes the same rejection
// test as TicketDraw. On a rejection or a partial MT block, regenerate
// the entire group in order. No speculative word advances the cursor.
__attribute__((target("avx2,no-avx512f")))
void Sampler::fill256(short* dst, int length, rng::BulkMT& gen) const {
    constexpr int lanes=8;
    const auto scale=_mm256_set1_epi32(outcomes);
    const auto offsets=_mm256_setr_epi32(0,stride,2*stride,3*stride,4*stride,5*stride,6*stride,7*stride);
    const auto low16=_mm256_set1_epi32(65535);
    const auto bias=_mm256_set1_epi32(INT32_MIN);
    const auto limit=_mm256_set1_epi32(INT32_MIN+static_cast<int>(reject_limit));
    int i=0;
    for(;length-i>=lanes;i+=lanes){
        const auto* words=gen.peek(lanes);
        if(!words){ scalar_group(dst,i,lanes,gen); continue; }
        const auto w=_mm256_loadu_si256(reinterpret_cast<const __m256i*>(words));
        const auto even=_mm256_mul_epu32(w,scale);
        const auto odd=_mm256_mul_epu32(_mm256_srli_epi64(w,32),scale);
        const auto lo=_mm256_blend_epi32(even,_mm256_slli_epi64(odd,32),0xaa);
        const auto rejected=_mm256_cmpgt_epi32(limit,_mm256_xor_si256(lo,bias));
        if(_mm256_movemask_epi8(rejected)){ scalar_group(dst,i,lanes,gen); continue; }
        gen.consume(lanes);
        const auto x=_mm256_blend_epi32(_mm256_srli_epi64(even,32),odd,0xaa);
        const auto keys=_mm256_add_epi32(offsets,_mm256_srli_epi32(x,16));
        const auto e=_mm256_i32gather_epi32(packed.data()+i*std::size_t{stride},keys,4);
        const auto second=_mm256_cmpgt_epi32(_mm256_and_si256(x,low16),_mm256_and_si256(e,low16));
        const auto q=_mm256_and_si256(_mm256_set1_epi32(255),
            _mm256_blendv_epi8(_mm256_srli_epi32(e,16),_mm256_srli_epi32(e,24),second));
        const auto scores=_mm_packus_epi32(_mm256_castsi256_si128(q),_mm256_extracti128_si256(q,1));
        _mm_storeu_si128(reinterpret_cast<__m128i*>(dst+i),scores);
        const unsigned mask=_mm256_movemask_ps(_mm256_castsi256_ps(
            _mm256_cmpeq_epi32(q,_mm256_set1_epi32(IndexedRow::search))));
        if(mask){
            alignas(32) unsigned tickets[lanes];
            _mm256_store_si256(reinterpret_cast<__m256i*>(tickets),x);
            repair(dst+i,cdf.data()+i,index.data()+i,mask,tickets);
        }
    }
    scalar_group(dst,i,length-i,gen);
}

#ifndef RADISEQ_DISABLE_AVX512
__attribute__((target("avx512f,avx512bw")))
void Sampler::fill512(short* dst, int length, rng::BulkMT& gen) const {
    constexpr int lanes=16;
    const auto scale=_mm512_set1_epi32(outcomes);
    const auto offsets=_mm512_setr_epi32(0,stride,2*stride,3*stride,4*stride,5*stride,6*stride,7*stride,
        8*stride,9*stride,10*stride,11*stride,12*stride,13*stride,14*stride,15*stride);
    const auto low16=_mm512_set1_epi32(65535);
    const auto limit=_mm512_set1_epi32(reject_limit);
    int i=0;
    for(;length-i>=lanes;i+=lanes){
        const auto* words=gen.peek(lanes);
        if(!words){ scalar_group(dst,i,lanes,gen); continue; }
        const auto w=_mm512_loadu_si512(words);
        const auto even=_mm512_mul_epu32(w,scale);
        const auto odd=_mm512_mul_epu32(_mm512_srli_epi64(w,32),scale);
        const auto lo=_mm512_mask_blend_epi32(0xaaaa,even,_mm512_slli_epi64(odd,32));
        if(_mm512_cmplt_epu32_mask(lo,limit)){ scalar_group(dst,i,lanes,gen); continue; }
        gen.consume(lanes);
        const auto x=_mm512_mask_blend_epi32(0xaaaa,_mm512_srli_epi64(even,32),odd);
        const auto keys=_mm512_add_epi32(offsets,_mm512_srli_epi32(x,16));
        const auto e=_mm512_i32gather_epi32(keys,packed.data()+i*std::size_t{stride},4);
        const auto second=_mm512_cmpgt_epi32_mask(_mm512_and_si512(x,low16),_mm512_and_si512(e,low16));
        const auto q=_mm512_and_si512(_mm512_set1_epi32(255),
            _mm512_mask_blend_epi32(second,_mm512_srli_epi32(e,16),_mm512_srli_epi32(e,24)));
        _mm512_mask_cvtepi32_storeu_epi16(dst+i,0xffff,q);
        const unsigned mask=_mm512_cmpeq_epi32_mask(q,_mm512_set1_epi32(IndexedRow::search));
        if(mask){
            alignas(64) unsigned tickets[lanes];
            _mm512_store_si512(tickets,x);
            repair(dst+i,cdf.data()+i,index.data()+i,mask,tickets);
        }
    }
    scalar_group(dst,i,length-i,gen);
}
#endif
#endif

void Sampler::fill(std::vector<short>& quality, int length, int thread) const {
    quality.clear();
    quality.reserve(length);
#ifdef RADISEQ_AVX2_TARGET
    if (method_ == Method::avx2) return fill_avx2(quality, length, thread);
#endif
    if (method_ == Method::indexed || method_==Method::simd256 || method_==Method::simd512) {
        quality.resize(length);
        auto fill_indexed=[&](auto& gen,auto draw) {
            for (int i=0; i<length; ++i)
                quality[i]=index[i].sample(cdf[i],draw(gen));
        };
        static const bool compatible=compatible_ticket_mapping();
        auto& engine=rng::local_mt[thread];
        if (auto* gen=engine.batch(); gen && compatible) {
#if defined(RADISEQ_AVX2_TARGET) && !defined(RADISEQ_DISABLE_SIMD)
            if(method_==Method::simd256) return fill256(quality.data(),length,*gen);
#ifndef RADISEQ_DISABLE_AVX512
            if(method_==Method::simd512) return fill512(quality.data(),length,*gen);
#endif
#endif
            fill_indexed(*gen,TicketDraw{});
        }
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
