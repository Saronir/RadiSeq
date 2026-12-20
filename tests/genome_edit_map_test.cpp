#include "genome_edit_map.h"
#include <cassert>
#include <iostream>
#include <random>
#include <sstream>
using radiseq::EditSequence;
int main() {
    // Explicit boundary, inversion, cross-reference exchange and inserted
    // literal lifetime checks plus a randomized string-oracle test.
    const std::string a="ACGTTNNNNGCAT",b="TGCACATATAT";
    auto x=EditSequence::reference(a),y=EditSequence::reference(b);
    auto tail=x.slice(5),tail2=y.slice(4);
    x.replace(5,x.size()-5,tail2);y.replace(4,y.size()-4,tail);
    assert(x.materialize()==a.substr(0,5)+b.substr(4));
    assert(y.materialize()==b.substr(0,4)+a.substr(5));
    x.reverse();auto want=a.substr(0,5)+b.substr(4);
    std::reverse(want.begin(),want.end());assert(x.materialize()==want);
    x.insert(0,std::string("GATC"));x.insert(x.size(),"A");
    want="GATC"+want+"A";
    assert(x.materialize()==want);
    std::mt19937 gen(93457);
    for(int trial=0;trial<300;++trial) {
        std::string expected=a;
        auto seq=EditSequence::reference(a);
        for(int step=0;step<150;++step) {
            auto pos=gen()%(expected.size()+1);
            auto len=gen()%(expected.size()-pos+1);
            switch(gen()%5) {
                case 0: seq.erase(pos,len);expected.erase(pos,len);break;
                case 1: seq.insert(pos,"GNT");expected.insert(pos,"GNT");break;
                case 2: {auto s=seq.slice(pos,len);s.reverse();seq.replace(pos,len,s);
                    std::reverse(expected.begin()+pos,expected.begin()+pos+len);break;}
                case 3: seq.reverse();std::reverse(expected.begin(),expected.end());break;
                case 4: {const auto original=expected.substr(pos,len);
                    auto part=seq.slice(pos,len);seq.replace(0,0,part);expected.insert(0,original);break;}
            }
            if(expected.size()>500) {seq.erase(0,400);expected.erase(0,400);}
            assert(seq.size()==expected.size() && seq.materialize()==expected);
            std::ostringstream out;seq.write(out);assert(out.str()==expected);
            std::size_t gc=0,known=0;
            for(char c:expected){if(c=='G'||c=='C'){++gc;++known;}else if(c=='A'||c=='T')++known;}
            assert(seq.gc_fraction()==(known?double(gc)/known:0.0));
        }
    }
    bool rejected=false;try{x.slice(x.size()+1);}catch(const std::out_of_range&){rejected=true;}
    assert(rejected);
    const std::string templ=">chr1a\nACGT\n>chr1b\nACGT\n       ";
    auto index=radiseq::index_reference_template(templ.data(),templ.size());
    assert(index.size()==2 && index[0].id=="chr1a" && index[1].sequence.materialize()=="ACGT");
    assert(a=="ACGTTNNNNGCAT" && b=="TGCACATATAT");
    std::cout<<"PASS 45,000 randomized piece edits vs string oracle, orientations, exchange, GC, streaming, immutable backing and bounds\n";
}
