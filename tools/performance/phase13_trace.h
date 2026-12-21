// Linux only. Included in the temporary Phase 13 archive, never in production.
#pragma once
#include "phase11_trace.h"
#include <array>
#include <cerrno>
#include <cstring>
#include <cstdlib>
#include <fcntl.h>
#include <sstream>
#include <sys/stat.h>
#include <sys/sysmacros.h>

namespace p13 {
using p11::now;
using p11::cpu;

inline long long expected() {
    const auto* s=std::getenv("P13_MATE_BYTES");
    if (!s) throw std::runtime_error("Missing Phase 13 size");
    return std::stoll(s);
}
inline bool reserve() {
    const auto* s=std::getenv("P13_RESERVE");
    return s && std::strcmp(s,"1")==0;
}

// Kernel counters belong to the filesystem's device, not this process.
// Do not sum partitions with their parent. Use -1 for an unavailable counter.
inline long long sectors() {
    struct stat st{};
    if (::stat(".",&st)!=0) return -1;
    std::ifstream f("/proc/diskstats");
    std::string line,device;
    while(std::getline(f,line)) {
        std::istringstream in(line);
        unsigned ma,mi;
        if(!(in>>ma>>mi>>device) || ma!=major(st.st_dev) || mi!=minor(st.st_dev)) continue;
        long long value;
        for(int i=0;i<7;i++) if(!(in>>value)) return -1;
        return value;
    }
    return -1;
}
struct Sample {
    double t=0,write=0,writer_cpu=0;
    long long bytes=0,sectors=-1;
};
struct Trace {
    long long bytes=0,quarter=0;
    double start=0,write=0,writer_cpu=0,allocation=0;
    double r1=0,r2=0,delay=0,close=0,commit=0,sync1=0,sync2=0;
    int reservations=0,syncs=0,index=0;
    std::array<Sample,7> samples{};
    void allocate(int fd) {
        if(!reserve()) return;
        const auto amount=expected();
        const double t=now();
        int result;
        do { result=::fallocate(fd,FALLOC_FL_KEEP_SIZE,0,amount); }
        while(result<0 && errno==EINTR);
        if(result!=0) throw std::runtime_error(std::string("FASTQ reservation failed: ")+std::strerror(errno));
        struct stat st{};
        if(::fstat(fd,&st)!=0 || st.st_size!=0)
            throw std::runtime_error("Unexpected file size after FASTQ reservation");
        allocation+=now()-t;
        ++reservations;
    }
    void mark() {
        const auto count=sectors();
        samples.at(index++)={now()-start,write,writer_cpu,bytes,count};
    }
    void begin() {
        quarter=expected()/2;
        start=now();
        mark();
    }
    // The one ordered writer calls this after accepting a pair of blocks.
    void record(double t,double c,std::size_t n) {
        write+=now()-t;
        writer_cpu+=cpu()-c;
        bytes+=n;
        if(index<4 && bytes>=quarter*index) mark();
    }
    void report() const {
        for(int i=0;i<index;i++) {
            const auto& s=samples[i];
            std::fprintf(stderr,"\nP13W %d %.9f %lld %.9f %.9f %lld\n",
                         i,s.t,s.bytes,s.write,s.writer_cpu,s.sectors);
        }
        std::fprintf(stderr,"\nP13 %d %.9f %.9f %.9f %.9f %.9f %.9f %d %.9f %.9f\n",
            reservations,allocation,r1,r2,delay,close,commit,syncs,sync1,sync2);
    }
};
inline Trace trace;
}
