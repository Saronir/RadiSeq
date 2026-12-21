#include "reverse_complement.h"
#include <algorithm>
#include <array>
#include <iostream>
#include <random>
#include <stdexcept>
#include <string>
#include <vector>
#ifdef __linux__
#include <sys/mman.h>
#include <unistd.h>
#endif

using namespace radiseq::rc;

static void require(bool ok, const char* message) {
    if (!ok) throw std::runtime_error(message);
}

static void check(const Kernel& kernel, const std::string& s, std::size_t offset) {
    const std::size_t n = s.size();
    std::vector<char> input(n+128,'?'), out(n+128,'#'), expected=out;
    std::copy(s.begin(),s.end(),input.begin()+offset);
    const auto before = input;
    const auto start = 64-offset;
    std::size_t known=0, gc=0;
    for (std::size_t i=0; i<n; ++i) {
        const char c=s[n-1-i];
        const auto index = std::string_view("ACGT").find(c);
        expected[start+i] = index==std::string_view::npos ? 'N' : "TGCA"[index];
        known += index!=std::string_view::npos;
        gc += c=='C' || c=='G';
    }
    for (auto fn : {kernel.transform,kernel.count}) {
        std::fill(out.begin(),out.end(),'#');
        const auto result=fn(input.data()+offset,out.data()+start,n);
        require(input==before, "modified input");
        require(out==expected, "wrong bases or damaged canary");
        if (fn==kernel.count)
            require(result.known==known && result.gc==gc, "known or GC count mismatch");
    }
}

#ifdef __linux__
// Detect reads or writes crossing either boundary, including the short case.
static void guards(const Kernel& kernel) {
    const auto page = static_cast<std::size_t>(sysconf(_SC_PAGESIZE));
    auto* p = static_cast<char*>(mmap(nullptr,5*page,PROT_NONE,MAP_PRIVATE|MAP_ANONYMOUS,-1,0));
    require(p!=MAP_FAILED,"mmap failed");
    require(mprotect(p+page,page,PROT_READ|PROT_WRITE)==0 &&
            mprotect(p+3*page,page,PROT_READ|PROT_WRITE)==0,"mprotect failed");
    std::fill_n(p+page,page,'C');
    require(mprotect(p+page,page,PROT_READ)==0,"read protection failed");
    for (std::size_t len=0; len<=256; ++len) {
        for (std::size_t offset : {std::size_t(0),page-len}) {
            for (auto fn : {kernel.transform,kernel.count}) {
                auto* dst=p+3*page+offset;
                fn(p+page+offset,dst,len);
                require(std::all_of(dst,dst+len,[](char c){return c=='G';}),"guarded output");
            }
        }
    }
    munmap(p,5*page);
}
#endif

int main() try {
    require(!available("typo"),"accepted unknown method");
    for (const char* name : {"scalar","avx2","avx512","typo"}) {
        if (!available(name)) {
            bool rejected=false;
            try { select(name); } catch (const std::runtime_error&) { rejected=true; }
            require(rejected, "accepted unavailable method");
            continue;
        }
        const auto& k=select(name);
        std::mt19937 rng(9231);
        std::string bytes;
        for (unsigned c=0;c<256;++c) bytes+=static_cast<char>(c);
        for (std::size_t offset=0;offset<64;++offset) {
            check(k,bytes,offset);
            std::rotate(bytes.begin(),bytes.begin()+1,bytes.end());
        }
        for (std::size_t n=0;n<=513;++n) {
            std::string s(n,'N');
            check(k,s,n%64);
            for (auto& c:s) c="ACGT"[rng()%4];
            check(k,s,rng()%64);
            for (auto& c:s) c="ACGTNacgtRY-?"[rng()%13];
            check(k,s,rng()%64);
            for (auto& c:s) c=static_cast<char>(rng());
            check(k,s,rng()%64);
        }
        std::string large(1048597,'A');
        for (auto& c:large) c="ACGTN"[rng()%5];
        check(k,large,17);
#ifdef __linux__
        guards(k);
#endif
        std::cout<<"PASS "<<name<<" reverse, counts, arbitrary bytes, alignment and boundaries\n";
    }
    std::cout<<"auto="<<select("auto").name<<"\n";
} catch (const std::exception& e) {
    std::cerr<<e.what()<<'\n';
    return 1;
}
