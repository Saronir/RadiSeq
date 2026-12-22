#include "base_call.h"
#include <algorithm>
#include <cmath>
#include <iostream>
#include <stdexcept>

using namespace radiseq::basecall;

static void require(bool ok, const char* reason) {
    if (!ok) throw std::runtime_error(reason);
}

// Compute the scalar reference decisions independently with std::mt19937.
static void reference(std::string& seq, std::vector<short>& q, std::mt19937& gen) {
    for (std::size_t i=0; i<seq.size(); ++i) {
        if (seq[i]=='N') { q[i]=1; continue; }
        if (std::uniform_real_distribution<double>(0,1)(gen) < std::pow(10.,-q[i]/10.)) {
            char c;
            do { c="ACGT"[std::uniform_int_distribution<int>(0,3)(gen)]; } while (c==seq[i]);
            seq[i]=c;
        }
    }
}

static void test_words() {
    std::mt19937 material(713);
    std::size_t words=0;
    for (unsigned trial=0; trial<128; ++trial) {
        std::vector<unsigned> data(trial);
        for (auto& word:data) word=material();
        std::seed_seq seed(data.begin(),data.end());
        std::mt19937 expected(seed);
        rng::BulkMT bulk(seed);
        rng::WorkerEngine worker;
        worker.seed_read(seed,true);
        for (unsigned j=0; j<32768; ++j) {
            const auto value=expected();
            require(value==bulk() && value==worker(),"bulk word differs from std::mt19937");
            ++words;
        }
        worker.seed_read(seed,false);
        expected.seed(seed);
        require(!worker.batch() && expected()==worker(),"failed to return to standard engine");
        worker.seed_read(seed,true);
        expected.seed(seed);
        require(worker.batch() && expected()==worker(),"stale data after reseed");
    }
    std::cout<<"PASS "<<words<<" exact MT19937 words, 128 seed sequences and worker reseeding\n";
}

// Force equality between a high word and the threshold. Whether the low
// word passes the strict test must be decided by the original distribution.
static void test_boundary(const Method& method) {
    for (int lane=0;lane<16;++lane) {
        for (bool above : {false,true}) {
            std::seed_seq seed{73,971};
            std::mt19937 probe(seed), expected(seed);
            rng::BulkMT actual(seed);
            probe.discard(2*lane);
            const double value=std::uniform_real_distribution<double>(0,1)(probe);
            Probabilities probs;
            probs.p[1]=above ? std::nextafter(value,1.) : value;
            probs.limit[1]=static_cast<int>(std::floor(probs.p[1]*4294967296.)-2147483648.);
            probs.p[2]=0;
            probs.limit[2]=INT32_MIN;
            std::string seq(32,'A'), oracle=seq;
            std::vector<short> qualities(32,2);
            qualities[lane]=1;
            auto q=qualities;
            scalar(oracle,q,probs,expected);
            method.apply(seq,qualities,probs,actual);
            require((seq[lane]!='A')==above && seq==oracle && actual()==expected(),
                    "strict probability boundary or cursor mismatch");
        }
    }
}

static void test_method(const Method& method) {
    Probabilities probs;
    std::seed_seq seed{1u,3u,7u,0xffffffffu};
    std::mt19937 expected(seed), data(23749);
    rng::BulkMT actual(seed);
    std::size_t cases=0;
    auto compare=[&](std::string s, std::vector<short> q) {
        auto oracle=s;
        auto oq=q;
        reference(oracle,oq,expected);
        method.apply(s,q,probs,actual);
        require(s==oracle && q==oq,"sequence or quality mismatch");
        // Validate cursor placement even for reads that contain no substitutions.
        for(int j=0;j<3;++j) require(actual()==expected(),"RNG cursor mismatch after read");
        ++cases;
    };
    for (std::size_t n=0; n<=321; ++n) {
        std::string s(n,'N');
        std::vector<short> q(n+3,79); // short INDUCE reads can have surplus qualities
        compare(s,q);
        for (char& c:s) c="ACGT"[data()%4];
        compare(s,q);
        std::fill_n(q.begin(),n,0);
        compare(s,q);
        for (std::size_t i=0;i<n;++i) {
            q[i]=static_cast<short>(data()%80);
            if (data()%9==0) s[i]='N';
        }
        compare(s,q);
    }
    // Every possible cursor offset within the block, including a single
    // remaining word. Exercise the first exceptional lane at every position.
    for (unsigned offset=0;offset<624;++offset) {
        expected.seed(seed);
        actual=rng::BulkMT(seed);
        for (unsigned i=0;i<offset;++i) require(actual()==expected(),"prefill");
        std::string s(150,'A');
        std::vector<short> q(150,40);
        s[offset%16]='N';
        q[(offset/16)%16]=0;
        compare(s,q);
    }
    for (int k=0;k<5000;++k) {
        std::string s(150,'A');
        std::vector<short> q(150);
        for (unsigned i=0;i<150;++i) {
            s[i]="ACGT"[data()%4];
            q[i]=static_cast<short>((i+k)%80);
        }
        compare(s,q);
    }
    std::cout<<"PASS "<<method.name<<" "<<cases<<" exact sequences, qualities and next words\n";
}

int main() try {
    test_words();
    for (const char* name : {"bulk","avx2","avx512","invalid"}) {
        if (available(name)) {
            test_boundary(select(name));
            test_method(select(name));
        } else {
            bool rejected=false;
            try { select(name); } catch (const std::runtime_error&) { rejected=true; }
            require(rejected,"invalid path selected");
        }
    }
    std::cout<<"auto="<<select("auto").name<<'\n';
} catch (const std::exception& e) {
    std::cerr<<e.what()<<'\n';
    return 1;
}
