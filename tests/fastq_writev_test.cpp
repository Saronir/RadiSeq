#include "fastq_writev.h"
#include <algorithm>
#include <cassert>
#include <string>
#include <iostream>

int main() {
    char a[]="abc", b[]="defg", c[]="hi";
    iovec vec[]={{nullptr,0},{a,3},{b,4},{nullptr,0},{c,2}};
    int checks=0,calls=0;
    std::string received;
    radiseq::write_all_vectors(vec,5,[&](iovec* p,int n)->ssize_t {
        ++calls;
        if(calls==1) {errno=EINTR;return -1;}
        const auto limit=calls==2 ? 5u : 2u;
        unsigned used=0;
        for(int i=0;i<n && used<limit;++i) {
            const auto len=std::min<std::size_t>(p[i].iov_len,limit-used);
            if(len) received.append(static_cast<char*>(p[i].iov_base),len);
            used+=len;
        }
        return used;
    },[&]{++checks;});
    assert(received=="abcdefghi" && calls==4 && checks==4);
    for(int response:{0,-1,7}) {
        iovec v{a,3};
        bool rejected=false;
        try {
            radiseq::write_all_vectors(&v,1,[&](iovec*,int){errno=ENOSPC;return response;},[]{});
        } catch(const std::runtime_error&) {rejected=true;}
        assert(rejected);
    }
    std::cout<<"PASS writev short writes, interrupted calls, empty entries and errors\n";
}
