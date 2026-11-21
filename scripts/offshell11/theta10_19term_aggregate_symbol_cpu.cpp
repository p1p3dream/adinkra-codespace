// Exact theta-ten sparse symbol reduction with source-key aggregation first.
#include <algorithm>
#include <bit>
#include <cstdint>
#include <cstring>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

struct Action { uint8_t a, alpha; int8_t re, im; };
struct Physical { uint32_t form, mask; int32_t re, im; };
struct Pair { int64_t re=0, im=0; };
static_assert(sizeof(Action)==4 && sizeof(Physical)==16 && sizeof(Pair)==16);

template<class T> void read_exact(std::ifstream& f,T& x) {
    if(!f.read(reinterpret_cast<char*>(&x),sizeof(T))) throw std::runtime_error("short read");
}
template<class T> void write_exact(std::ofstream& f,T const& x) {
    if(!f.write(reinterpret_cast<char const*>(&x),sizeof(T))) throw std::runtime_error("write failed");
}

int main(int argc,char** argv) try {
    if(argc<5 || argc>9) throw std::runtime_error("usage: actions output grade source... [mutate-first]");
    int grade=std::stoi(argv[3]);
    if(grade<0 || grade>2) throw std::runtime_error("grade 0..2");
    bool mutate=std::string(argv[argc-1])=="mutate-first";
    int source_end=argc-(mutate?1:0);
    if(source_end<=4 || source_end>8) throw std::runtime_error("source count");
    std::ifstream af(argv[1],std::ios::binary);
    if(!af) throw std::runtime_error("open actions");
    char amag[8];af.read(amag,8);
    if(std::memcmp(amag,"TH8ACT01",8)) throw std::runtime_error("actions magic");
    uint32_t forms,betas,width;
    read_exact(af,forms);read_exact(af,betas);read_exact(af,width);
    if(forms!=330 || betas!=32 || width!=11) throw std::runtime_error("actions shape");
    std::vector<Action> actions(size_t(forms)*betas*width);
    if(!af.read(reinterpret_cast<char*>(actions.data()),actions.size()*sizeof(Action)))
        throw std::runtime_error("actions short read");
    if(af.peek()!=EOF) throw std::runtime_error("actions trailing bytes");

    std::unordered_map<uint64_t,Pair> source;
    source.reserve(1<<20);
    uint64_t raw_records=0;
    for(int file_index=4;file_index<source_end;++file_index) {
        std::ifstream sf(argv[file_index],std::ios::binary);
        if(!sf) throw std::runtime_error("open source");
        char smag[8];sf.read(smag,8);
        if(std::memcmp(smag,"TH10PHY1",8)) throw std::runtime_error("source magic");
        uint64_t count;read_exact(sf,count);
        if(count>100000000) throw std::runtime_error("source count bound");
        for(uint64_t i=0;i<count;++i) {
            Physical x;read_exact(sf,x);
            int k=std::popcount(x.mask&65535u);
            if(x.form>=330 || std::popcount(x.mask)!=10 || (k!=grade && k!=grade+1))
                throw std::runtime_error("source ABI");
            if(mutate && file_index==4 && i==0) ++x.re;
            uint64_t key=(uint64_t(x.form)<<32)|x.mask;
            Pair& value=source[key];
            value.re+=x.re;value.im+=x.im;
        }
        if(sf.peek()!=EOF) throw std::runtime_error("source trailing bytes");
        raw_records+=count;
        std::cerr<<"aggregated="<<argv[file_index]<<" raw="<<count
                 <<" unique="<<source.size()<<"\n";
    }
    uint64_t nonzero_source=0;
    for(auto const& [key,value]:source) if(value.re || value.im) ++nonzero_source;
    std::unordered_map<uint64_t,Pair> output;
    output.reserve(1<<20);
    uint64_t emissions=0;
    for(auto const& [skey,value]:source) {
        if(!value.re && !value.im) continue;
        uint32_t form=uint32_t(skey>>32),mask=uint32_t(skey);
        int k=std::popcount(mask&65535u);
        uint32_t selected=(k==grade)?(mask&0xffff0000u):(mask&65535u);
        while(selected) {
            uint32_t bit=selected&-selected;selected^=bit;
            unsigned beta=std::countr_zero(bit);
            uint32_t target=mask^bit;
            if(std::popcount(target&65535u)!=grade) throw std::runtime_error("target radical grade");
            int orientation=(std::popcount(mask&(bit-1))&1)?-1:1;
            Action const* act=actions.data()+(size_t(form)*32+beta)*11;
            for(unsigned j=0;j<11;++j) {
                Action a=act[j];
                uint64_t key=(uint64_t(a.a)<<37)|(uint64_t(a.alpha)<<32)|target;
                Pair& sum=output[key];
                sum.re+=orientation*(value.re*a.re-value.im*a.im);
                sum.im+=orientation*(value.re*a.im+value.im*a.re);
                ++emissions;
            }
        }
    }
    std::vector<std::pair<uint64_t,Pair>> sorted(output.begin(),output.end());
    std::sort(sorted.begin(),sorted.end(),[](auto const& x,auto const& y){return x.first<y.first;});
    uint64_t nonzero=0,first_key=0;Pair first{};
    for(auto const& [key,value]:sorted)
        if(value.re || value.im){if(!nonzero){first_key=key;first=value;}++nonzero;}
    std::ofstream out(argv[2],std::ios::binary|std::ios::trunc);
    if(!out) throw std::runtime_error("open output");
    out.write("TH10OUT1",8);
    uint64_t size=sorted.size();write_exact(out,size);
    for(auto const& [key,value]:sorted){write_exact(out,key);write_exact(out,value.re);write_exact(out,value.im);}
    std::cout<<"grade="<<grade<<" raw_records="<<raw_records
             <<" unique_source="<<source.size()<<" nonzero_source="<<nonzero_source
             <<" emissions="<<emissions<<" target_keys="<<sorted.size()
             <<" nonzero="<<nonzero<<" first_key="<<first_key
             <<" first_re="<<first.re<<" first_im="<<first.im
             <<" mutated="<<mutate<<"\n";
    return 0;
} catch(std::exception const& e) {
    std::cerr<<"TH10_AGG_SYMBOL_FAIL "<<e.what()<<"\n";
    return 1;
}
