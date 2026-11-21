// Exact bounded full-target reduction for one radical grade of the theta-ten symbol.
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
static_assert(sizeof(Action)==4);
static_assert(sizeof(Physical)==16);
static_assert(sizeof(Pair)==16);

template<class T> void read_exact(std::ifstream& f,T& value) {
    if(!f.read(reinterpret_cast<char*>(&value),sizeof(T))) throw std::runtime_error("short read");
}
template<class T> void write_exact(std::ofstream& f,T const& value) {
    if(!f.write(reinterpret_cast<char const*>(&value),sizeof(T))) throw std::runtime_error("write failed");
}

int main(int argc,char** argv) try {
    if(argc<5 || argc>9) throw std::runtime_error("usage: actions.bin output.bin grade source1.bin [source2.bin source3.bin] [mutate-first]");
    int grade=std::stoi(argv[3]);
    if(grade<0 || grade>2) throw std::runtime_error("target radical grade");
    bool mutate=std::string(argv[argc-1])=="mutate-first";
    int source_end=argc-(mutate?1:0);
    if(source_end<=4 || source_end>8) throw std::runtime_error("source count");
    std::ifstream af(argv[1],std::ios::binary);
    if(!af) throw std::runtime_error("open actions");
    char amag[8];af.read(amag,8);
    if(std::memcmp(amag,"TH8ACT01",8)) throw std::runtime_error("action magic");
    uint32_t forms,betas,width;read_exact(af,forms);read_exact(af,betas);read_exact(af,width);
    if(forms!=330 || betas!=32 || width!=11) throw std::runtime_error("action shape");
    std::vector<Action> actions(size_t(forms)*betas*width);
    if(!af.read(reinterpret_cast<char*>(actions.data()),actions.size()*sizeof(Action)))
        throw std::runtime_error("short actions");
    if(af.peek()!=EOF) throw std::runtime_error("action trailing bytes");
    for(Action const& x:actions)
        if(x.a>=11 || x.alpha>=32 || (x.re && x.im))
            throw std::runtime_error("invalid action entry");

    std::unordered_map<uint64_t,Pair> output;
    output.reserve(1<<22);
    uint64_t emissions=0;
    uint64_t total_records=0;
    for(int file_index=4;file_index<source_end;++file_index) {
        std::ifstream sf(argv[file_index],std::ios::binary);
        if(!sf) throw std::runtime_error("open source");
        char smag[8];sf.read(smag,8);
        if(std::memcmp(smag,"TH10PHY1",8)) throw std::runtime_error("source magic");
        uint64_t count;read_exact(sf,count);
        if(count>100000000) throw std::runtime_error("source count bound");
        std::vector<Physical> source(count);
        if(!sf.read(reinterpret_cast<char*>(source.data()),count*sizeof(Physical)))
            throw std::runtime_error("short source");
        if(sf.peek()!=EOF) throw std::runtime_error("source trailing bytes");
        for(uint64_t i=0;i<count;++i) {
            Physical x=source[i];
            int k=std::popcount(x.mask&65535u);
            if(x.form>=330 || std::popcount(x.mask)!=10 || (k!=grade && k!=grade+1))
                throw std::runtime_error("physical source ABI");
            if(mutate && file_index==4 && i==0) ++x.re;
            uint32_t selected=(k==grade)?(x.mask&0xffff0000u):(x.mask&65535u);
            while(selected) {
                uint32_t bit=selected&-selected;
                selected^=bit;
                unsigned beta=std::countr_zero(bit);
                uint32_t target=x.mask^bit;
                if(std::popcount(target&65535u)!=grade)
                    throw std::runtime_error("wrong target radical grade");
                int sign=(std::popcount(x.mask&(bit-1))&1)?-1:1;
                Action const* act=actions.data()+(size_t(x.form)*32+beta)*11;
                for(unsigned j=0;j<11;++j) {
                    Action a=act[j];
                    uint64_t key=(uint64_t(a.a)<<37)|(uint64_t(a.alpha)<<32)|target;
                    Pair& sum=output[key];
                    sum.re+=sign*(int64_t(x.re)*a.re-int64_t(x.im)*a.im);
                    sum.im+=sign*(int64_t(x.re)*a.im+int64_t(x.im)*a.re);
                    ++emissions;
                }
            }
            if((i+1)%1000000==0)
                std::cerr<<"file="<<(file_index-3)<<" progress="<<(i+1)<<"/"<<count
                         <<" keys="<<output.size()<<"\n";
        }
        total_records+=count;
        std::cerr<<"source_complete="<<argv[file_index]<<" keys="<<output.size()<<"\n";
    }
    std::vector<std::pair<uint64_t,Pair>> sorted(output.begin(),output.end());
    std::sort(sorted.begin(),sorted.end(),[](auto const& x,auto const& y){return x.first<y.first;});
    uint64_t nonzero=0;uint64_t first_key=0;Pair first_value{};
    for(auto const& [key,value]:sorted)
        if(value.re || value.im) {
            if(!nonzero){first_key=key;first_value=value;}
            ++nonzero;
        }
    std::ofstream out(argv[2],std::ios::binary|std::ios::trunc);
    if(!out) throw std::runtime_error("open output");
    out.write("TH10OUT1",8);
    uint64_t size=sorted.size();write_exact(out,size);
    for(auto const& [key,value]:sorted) {
        write_exact(out,key);write_exact(out,value.re);write_exact(out,value.im);
    }
    std::cout<<"grade="<<grade<<" records="<<total_records<<" emissions="<<emissions
             <<" target_keys="<<sorted.size()<<" nonzero="<<nonzero
             <<" first_key="<<first_key<<" first_re="<<first_value.re
             <<" first_im="<<first_value.im<<" mutated="<<mutate<<"\n";
    return 0;
} catch(std::exception const& e) {
    std::cerr<<"TH10_FULL_SYMBOL_FAIL "<<e.what()<<"\n";
    return 1;
}
