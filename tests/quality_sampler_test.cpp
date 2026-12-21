// Check the entire probability law without Monte Carlo tolerances. The only
// possible change points are the CDF keys or the per-column alias cutoffs.
#include "fileio.h"
#include "fasta_bytes.h"
#include "quality_sampler.h"
#include "random_generator.h"
#include <algorithm>
#include <array>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <stdexcept>

using namespace radiseq::quality;

static void require(bool ok, const char* message) {
    if (!ok) throw std::runtime_error(message);
}

static void check_row(const QualityCdf& row) {
    const IndexedRow index(row);
    auto check = [&](unsigned draw) {
        auto expected=std::lower_bound(row.begin(),row.end(),draw,
            [](const auto& e,unsigned x){return e.first<x;});
        require(expected!=row.end() && index.sample(row,draw)==expected->second,
                "indexed quality differs at interval endpoint");
    };
    // The only possible transitions are CDF or bucket boundaries.
    for (unsigned lo=2; lo<=outcomes+1; lo+=IndexedRow::width) {
        check(lo);
        check(std::min(lo+IndexedRow::width-1,outcomes+1));
    }
    for (const auto& entry:row) {
        if (entry.first>=2) check(entry.first);
        if (entry.first<=outcomes) check(entry.first+1);
    }
    const AliasRow table(row);
    std::array<unsigned,80> observed{}, expected{};
    const unsigned n = table.columns.size();
    require(n && n <= 128 && n == (1u << table.shift) && outcomes%n == 0, "bad alias width");
    const unsigned capacity = outcomes/n;
    for (unsigned i = 0; i < n; ++i) {
        const auto& c = table.columns[i];
        require(c.cutoff <= capacity, "bad alias cutoff");
        observed.at(c.primary) += c.cutoff;
        observed.at(c.alternate) += capacity-c.cutoff;
        auto lookup = [&](unsigned ticket){ return table.sample(2+i+ticket*n); };
        if (c.cutoff) require(lookup(0)==c.primary && lookup(c.cutoff-1)==c.primary, "primary boundary");
        if (c.cutoff < capacity)
            require(lookup(c.cutoff)==c.alternate && lookup(capacity-1)==c.alternate, "alias boundary");
    }
#ifdef RADISEQ_AVX2_TARGET
    std::vector<ThresholdBlock> blocks;
    for (std::size_t i = 0; i < row.size(); i += 8) blocks.emplace_back(row,i);
#endif
    unsigned prev = 1;
    for (auto [key,score] : row) {
        expected.at(score) += key-prev;
#ifdef RADISEQ_AVX2_TARGET
        if (have_avx2() && key > prev) {
            require(ThresholdBlock::sample(blocks.data(),prev+1)==score, "AVX2 lower endpoint");
            require(ThresholdBlock::sample(blocks.data(),key)==score, "AVX2 upper endpoint");
        }
#endif
        prev=key;
    }
    require(expected==observed, "alias mass mismatch");
}

// Compare complete score vectors and the following word to an independent
// standard engine. Include every short tail and calls crossing MT refills.
static void check_simd(const QualityProfile& profile) {
    for(auto method : {Method::simd256,Method::simd512}){
        if(!available(method)) continue;
        const Sampler sampler(profile,method);
        for(bool bulk : {false,true}){
            std::seed_seq seed{25,91,88,31};
            std::mt19937 oracle(seed);
            rng::local_mt[0].seed_read(seed,bulk);
            std::uniform_int_distribution<int> draw(2,outcomes+1);
            std::vector<short> q;
            for(std::size_t rep=0;rep<400;++rep){
                const auto length=rep<=profile.size() ? rep : profile.size();
                sampler.fill(q,static_cast<int>(length),0);
                require(q.size()==length,"wrong SIMD quality length");
                for(std::size_t i=0;i<length;++i){
                    const auto x=static_cast<unsigned>(draw(oracle));
                    const auto hit=std::lower_bound(profile[i].begin(),profile[i].end(),x,
                        [](const auto& e,unsigned t){return e.first<t;});
                    require(q[i]==hit->second,"SIMD quality differs from standard CDF");
                }
                require(rng::local_mt[0]()==oracle(),"SIMD quality stream drifted");
            }
        }
    }
}

// Construct CDFs around the very tickets that the bulk stream will draw.
// This exercises equality at the inclusive cutoff and its one-ticket neighbor
// on every lane, including scores at both ends of the permitted range.
static void check_simd_endpoints() {
    std::seed_seq seed{448,314,25};
    std::mt19937 oracle(seed);
    std::uniform_int_distribution<int> draw(2,outcomes+1);
    QualityProfile profile;
    std::vector<short> expected;
    for(unsigned i=0;i<64;++i){
        const auto x=static_cast<unsigned>(draw(oracle));
        const bool first=(i/16)%2==0;
        const auto threshold=first ? x : x-1;
        const unsigned short a=i<32 ? 0 : 79, b=i<32 ? 79 : 0;
        profile.push_back({{threshold,a},{outcomes+1,b}});
        expected.push_back(first ? a : b);
    }
    const auto next=oracle();
    for(auto method : {Method::simd256,Method::simd512}){
        if(!available(method)) continue;
        const Sampler sampler(profile,method);
        rng::local_mt[0].seed_read(seed,true);
        std::vector<short> actual;
        sampler.fill(actual,64,0);
        require(actual==expected,"wrong score at inclusive SIMD threshold");
        require(rng::local_mt[0]()==next,"wrong word after SIMD threshold test");
    }
}

static void stress_simd() {
    // Force a full CDF lookup on nearly every lane of every bucket.
    QualityCdf row;
    for(unsigned i=2;i<=outcomes+1;i+=8192) row.emplace_back(i,row.size()%80);
    row.emplace_back(outcomes+1,79);
    QualityProfile dense(33,row);
    check_simd(dense);
    for(auto method : {Method::simd256,Method::simd512}){
        if(!available(method)){
            bool rejected=false;
            try { Sampler sampler(dense,method); } catch(const std::runtime_error&) { rejected=true; }
            require(rejected,"unavailable quality method accepted");
            continue;
        }
        const unsigned lanes=method==Method::simd256 ? 8 : 16;
        const Sampler sampler(dense,method);
        std::seed_seq seed{92,17,3};
        std::mt19937 oracle(seed);
        rng::local_mt[0].seed_read(seed,true);
        std::uniform_int_distribution<int> dist(2,outcomes+1);
        std::vector<short> q;
        unsigned covered=0;
        for(unsigned rep=0;rep<20000 && covered!=(1u<<lanes)-1;++rep){
            auto* gen=rng::local_mt[0].batch();
            if(const auto* w=gen->peek(lanes)){
                for(unsigned i=0;i<lanes;++i){
                    if(std::uint32_t(w[i]*outcomes)<(std::uint64_t{1}<<32)%outcomes){
                        covered|=1u<<i;
                        break;
                    }
                }
            }
            sampler.fill(q,lanes,0);
            for(unsigned i=0;i<lanes;++i){
                const auto ticket=static_cast<unsigned>(dist(oracle));
                const auto hit=std::lower_bound(row.begin(),row.end(),ticket,
                    [](const auto& e,unsigned x){return e.first<x;});
                require(q[i]==hit->second,"SIMD rejection changed score");
            }
            require(rng::local_mt[0]()==oracle(),"SIMD rejection changed consumption");
        }
        require(covered==(1u<<lanes)-1,"missing SIMD rejection lane");
        std::cout<<"PASS "<<method_name(method)<<" dense buckets and rejection in all "<<lanes<<" lanes\n";
    }
}

static void check_profile(const QualityProfile& profile) {
    require(!profile.empty(), "empty test profile");
    for (const auto& row : profile) check_row(row);
    const Sampler binary(profile,Method::binary), alias(profile,Method::alias);
    const Sampler vectorized(profile,have_avx2()?Method::avx2:Method::binary);
    const Sampler indexed(profile,Method::indexed);
    std::vector<short> a,b,c,d;
    std::vector<AliasRow> tables;
    for (const auto& row : profile) tables.emplace_back(row);
    rng::local_mt.resize(1);
    check_simd(profile);
    rng::local_mt.assign(5,std::mt19937(87126));
    for (int rep=0; rep<256; ++rep) {
        binary.fill(a,profile.size(),0);
        vectorized.fill(b,profile.size(),1);
        alias.fill(c,profile.size(),2);
        indexed.fill(d,profile.size(),4);
        require(a==d,"indexed changed seeded quality scores");
        require(a==b,"AVX2 changed seeded quality scores");
        for (std::size_t i=0; i<profile.size(); ++i)
            require(c.at(i)==tables[i].sample(rng::rand_int(2,10000001,3)),"wrong alias cycle");
    }
    for (int i=1; i<5; ++i) require(rng::local_mt[0]==rng::local_mt[i],"RNG consumption changed");

    std::seed_seq seed{3,1,4,1,5,9};
    std::mt19937 oracle(seed);
    for (auto& worker:rng::local_mt) worker.seed_read(seed,true);
    std::uniform_int_distribution<int> dist(2,outcomes+1);
    for (unsigned rep=0; rep<300; ++rep) {
        const auto n=rep%3 ? profile.size() : rep%profile.size();
        indexed.fill(a,n,0);
        vectorized.fill(b,n,1);
        require(a.size()==n && a==b,"bulk quality vectors differ");
        for (std::size_t i=0;i<n;++i) {
            const auto draw=static_cast<unsigned>(dist(oracle));
            auto hit=std::lower_bound(profile[i].begin(),profile[i].end(),draw,
                [](const auto& e,unsigned x){return e.first<x;});
            require(hit->second==a[i],"bulk quality differs from standard engine");
        }
        const auto word=oracle();
        require(rng::local_mt[0]()==word && rng::local_mt[1]()==word,"bulk stream drifted");
    }
}

static void check_fasta() {
    const auto& table=radiseq::fasta_bytes();
    std::string input=">mixed description\r\n", original, upper;
    for (int c=0;c<256;++c) {
        require(table[c].space==bool(std::isspace(c)) && table[c].alpha==bool(std::isalpha(c))
                && table[c].upper==static_cast<char>(std::toupper(c)),"byte table mismatch");
        if (!c || c=='>') continue;
        input+=char(c);
        if (!std::isspace(c)) {
            original+=char(c);
            upper+=static_cast<char>(std::toupper(c));
        }
    }
    const auto end=input.size();
    input+=">empty\n>last\nacgtN";
    for (bool normalize:{false,true}) {
        std::size_t pos=0;
        std::string id,seq;
        require(getNextChromSeq_MM(input.data(),input.size(),pos,seq,id,true,normalize) &&
                seq==(normalize?upper:original) && id==">mixed description" && pos==end,"mapped byte scan");
        require(getNextChromSeq_MM(input.data(),input.size(),pos,seq,id,true,normalize) &&
                seq.empty() && id==">empty","mapped empty record");
        require(getNextChromSeq_MM(input.data(),input.size(),pos,seq,id,false,normalize) &&
                seq==(normalize?"ACGTN":"acgtN") && pos==input.size(),"mapped final record");
    }
}

int main() try {
    check_fasta();
    std::size_t profiles=0, cycles=0;
    for (const auto& item : std::filesystem::directory_iterator("radiSeqData")) {
        const auto name = item.path().filename().string();
        if (name.size()<7 || (name.substr(name.size()-7)!="_R1.txt" &&
                             name.substr(name.size()-7)!="_R2.txt")) continue;
        std::ifstream in(item.path());
        QualityProfile profile;
        make_quality_distribution(in,profile);
        check_profile(profile);
        ++profiles;
        cycles+=profile.size();
    }
    require(profiles>=14,"missing profiles");
    QualityProfile edges{{{1,0},{2,7},{3,7},{10000000,30},{10000001,79}},{{10000001,41}}};
    for (unsigned n=1; n<=80; ++n) {
        QualityCdf row;
        for (unsigned j=0; j<n; ++j)
            row.emplace_back(1+(j+1)*outcomes/n,j);
        edges.push_back(std::move(row));
    }
    edges.push_back({{1,0},{65537,1},{65538,2},{65539,3},{65540,4},{10000001,79}});
    check_profile(edges);
    stress_simd();
    check_simd_endpoints();
    std::cout << "PASS " << profiles << " profiles, " << cycles << " cycles, "
              << edges.size() << " custom cycles, AVX2=" << have_avx2() << '\n';
} catch (const std::exception& e) {
    std::cerr << e.what() << '\n';
    return 1;
}
