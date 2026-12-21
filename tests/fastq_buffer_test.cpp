// Independent append-based FASTQ oracle for reuse, growth and partial blocks.
#include "fastq_buffer.h"
#include <iostream>
#include <random>

int main() try {
    std::mt19937 rng(9571);
    radiseq::FastqBuffer output;
    for(unsigned block=0;block<256;++block) {
        output.reset(block%3==0 ? 65536 : block%3==1 ? 1 : 0);
        if(!output.view().empty()) throw std::runtime_error("stale bytes after reset");
        std::string expected;
        for(unsigned record=0;record<block%65;++record){
            const bool paired=rng()%2;
            const int mate=1+rng()%2;
            const auto id=std::string(rng()%1024,'X')+"_read"+std::to_string(record);
            const auto length=rng()%301;
            std::string sequence(length,'A');
            std::vector<short> quality(length);
            for(auto& base:sequence) base="ACGTN"[rng()%5];
            for(auto& q:quality) q=static_cast<short>(rng()%80);
            output.append(id,mate,paired,sequence,quality);
            expected+="@"+id;
            if(paired) expected+="/"+std::to_string(mate);
            expected+="\n"+sequence+"\n+\n";
            for(auto q:quality) expected+=static_cast<char>(q+33);
            expected+='\n';
            if(output.view()!=expected) throw std::runtime_error("FASTQ byte mismatch");
        }
    }
    std::cout<<"PASS 256 FASTQ blocks with growth, reuse, long identifiers, short tails and empty blocks\n";
} catch(const std::exception& error) {
    std::cerr<<error.what()<<'\n';
    return 1;
}
