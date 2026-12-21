// Check the entire probability law without Monte Carlo tolerances. The only
// possible change points are the CDF keys or the per-column alias cutoffs.
#include "fileio.h"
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

static void check_profile(const QualityProfile& profile) {
    require(!profile.empty(), "empty test profile");
    for (const auto& row : profile) check_row(row);
    const Sampler binary(profile,Method::binary), alias(profile,Method::alias);
    const Sampler vectorized(profile,have_avx2()?Method::avx2:Method::binary);
    std::vector<short> a,b,c;
    std::vector<AliasRow> tables;
    for (const auto& row : profile) tables.emplace_back(row);
    rng::local_mt.assign(4,std::mt19937(87126));
    for (int rep=0; rep<256; ++rep) {
        binary.fill(a,profile.size(),0);
        vectorized.fill(b,profile.size(),1);
        alias.fill(c,profile.size(),2);
        require(a==b,"AVX2 changed seeded quality scores");
        for (std::size_t i=0; i<profile.size(); ++i)
            require(c.at(i)==tables[i].sample(rng::rand_int(2,10000001,3)),"wrong alias cycle");
    }
    for (int i=1; i<4; ++i) require(rng::local_mt[0]==rng::local_mt[i],"RNG consumption changed");
}

int main() try {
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
    check_profile(edges);
    std::cout << "PASS " << profiles << " profiles, " << cycles << " cycles, "
              << edges.size() << " custom cycles, AVX2=" << have_avx2() << '\n';
} catch (const std::exception& e) {
    std::cerr << e.what() << '\n';
    return 1;
}
