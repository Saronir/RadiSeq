// Only compiled into the disposable Linux diagnostic build.
#pragma once
#include <algorithm>
#include <chrono>
#include <cstdio>
#include <ctime>
#include <fstream>
#include <stdexcept>
#include <string>
#include <vector>
#include <unistd.h>

namespace p11 {
inline double now() {
    return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count();
}
inline double cpu() {
    timespec t{};
    if(clock_gettime(CLOCK_THREAD_CPUTIME_ID,&t)) throw std::runtime_error("Writer clock failed");
    return t.tv_sec + 1e-9*t.tv_nsec;
}
inline void metric(const char* key, double seconds) {
    std::fprintf(stderr,"\nP11 %s %.9f\n",key,seconds);
}
struct alignas(64) Worker { double generate=0, pop=0, push=0; };

// Read host counters once per window. They include other processes.
// Keep samples in memory until the pipeline has joined.
struct Window {
    double start=0,end=0,write=0,cpu_time=0,pop=0,longest=0;
    unsigned long long bytes=0,blocks=0;
    long dirty=-1,writeback=-1,threshold=-1;
    void sample() {
        std::ifstream vm("/proc/vmstat");
        std::string key;
        long value;
        while(vm>>key>>value) {
            if(key=="nr_dirty") dirty=value;
            if(key=="nr_writeback") writeback=value;
            if(key=="nr_dirty_threshold") threshold=value;
        }
    }
};
struct Trace {
    std::vector<Worker> workers;
    std::vector<Window> windows;
    Window current;
    double credit=0,writer_pop=0,start=now();
    explicit Trace(int n):workers(n) { current.start=start; }
    void flush() {
        if(!current.blocks) return;
        current.end=now();
        current.sample();
        windows.push_back(current);
        current=Window{};
        current.start=windows.back().end;
    }
    void record(double t, double c, std::size_t bytes) {
        const auto elapsed=now()-t;
        current.cpu_time+=cpu()-c;
        current.write+=elapsed;
        current.longest=std::max(elapsed,current.longest);
        current.bytes+=bytes;
        if(++current.blocks==128) flush();
    }
    void report() {
        metric("pipeline",now()-start);
        metric("credit_wait",credit);
        metric("writer_pop",writer_pop);
        Worker mean;
        for(const auto& w:workers){
            mean.generate+=w.generate/workers.size();
            mean.pop+=w.pop/workers.size();
            mean.push+=w.push/workers.size();
        }
        metric("worker_generate",mean.generate);
        metric("worker_pop",mean.pop);
        metric("worker_push",mean.push);
        for(const auto& w:windows)
            std::fprintf(stderr,"\nP11_WINDOW %.9f %.9f %llu %llu %.9f %.9f %.9f %.9f %ld %ld %ld\n",
                w.start-start,w.end-start,w.blocks,w.bytes,w.write,w.cpu_time,w.pop,w.longest,
                w.dirty,w.writeback,w.threshold);
    }
};
}
