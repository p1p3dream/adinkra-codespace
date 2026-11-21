// Independent exact CPU replay of selected theta-ten output keys.
#include <bit>
#include <cstdint>
#include <cstring>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <vector>

struct Action { uint8_t a, alpha; int8_t re, im; };
struct Physical { uint32_t form, mask; int32_t re, im; };
struct Query { int index,beta,a,alpha; uint32_t target,source; };
struct Pair { int64_t re=0,im=0; };
static_assert(sizeof(Action)==4 && sizeof(Physical)==16);
template<class T> void read_exact(std::ifstream& f,T& x) {
    if(!f.read(reinterpret_cast<char*>(&x),sizeof(T)))throw std::runtime_error("short read");
}

int main(int argc,char** argv) try {
    if(argc<7)throw std::runtime_error("usage: actions grade key1 key2 key3 source...");
    std::ifstream af(argv[1],std::ios::binary);
    if(!af)throw std::runtime_error("open actions");
    char magic[8];af.read(magic,8);
    if(std::memcmp(magic,"TH8ACT01",8))throw std::runtime_error("action magic");
    uint32_t forms,betas,width;
    read_exact(af,forms);read_exact(af,betas);read_exact(af,width);
    if(forms!=330 || betas!=32 || width!=11)throw std::runtime_error("action shape");
    std::vector<Action> action(size_t(forms)*betas*width);
    if(!af.read(reinterpret_cast<char*>(action.data()),action.size()*sizeof(Action)))
        throw std::runtime_error("action short read");
    int grade=std::stoi(argv[2]);
    if(grade<0 || grade>2)throw std::runtime_error("grade");
    std::vector<uint64_t> keys;
    std::vector<Pair> normal(3),delta(3);
    std::unordered_map<uint32_t,std::vector<Query>> lookup;
    for(int q=0;q<3;++q) {
        uint64_t key=std::stoull(argv[3+q]);keys.push_back(key);
        int a=key>>37,alpha=(key>>32)&31;
        uint32_t target=uint32_t(key);
        if(a>=11 || alpha>=32 || std::popcount(target)!=9 ||
           std::popcount(target&65535u)!=grade)throw std::runtime_error("target key");
        for(int beta=0;beta<32;++beta)if(!(target&(1u<<beta))) {
            uint32_t source=target|(1u<<beta);
            lookup[source].push_back({q,beta,a,alpha,target,source});
        }
    }
    uint64_t records=0,hits=0;
    for(int file=6;file<argc;++file) {
        std::ifstream sf(argv[file],std::ios::binary);
        if(!sf)throw std::runtime_error("source open");
        sf.read(magic,8);
        if(std::memcmp(magic,"TH10PHY1",8))throw std::runtime_error("source magic");
        uint64_t count;read_exact(sf,count);
        for(uint64_t i=0;i<count;++i) {
            Physical x;read_exact(sf,x);++records;
            auto iter=lookup.find(x.mask);
            if(iter==lookup.end())continue;
            for(Query const& q:iter->second) {
                int sign=(std::popcount(x.mask&((1u<<q.beta)-1))&1)?-1:1;
                Action const* act=action.data()+(size_t(x.form)*32+q.beta)*11;
                for(int j=0;j<11;++j)if(act[j].a==q.a && act[j].alpha==q.alpha) {
                    int64_t vr=sign*(int64_t(x.re)*act[j].re-int64_t(x.im)*act[j].im);
                    int64_t vi=sign*(int64_t(x.re)*act[j].im+int64_t(x.im)*act[j].re);
                    normal[q.index].re+=vr;normal[q.index].im+=vi;
                    if(file==6 && i==0) {
                        delta[q.index].re+=sign*act[j].re;
                        delta[q.index].im+=sign*act[j].im;
                    }
                    ++hits;
                }
            }
        }
        if(sf.peek()!=EOF)throw std::runtime_error("source trailing bytes");
    }
    std::cout<<"{\"grade\":"<<grade<<",\"records\":"<<records
             <<",\"action_hits\":"<<hits<<",\"keys\":[";
    for(int q=0;q<3;++q) {
        if(q)std::cout<<',';
        std::cout<<"{\"key\":"<<keys[q]<<",\"normal\":["<<normal[q].re
                 <<','<<normal[q].im<<"],\"mutation_delta\":["<<delta[q].re
                 <<','<<delta[q].im<<"]}";
    }
    std::cout<<"]}\n";
    return 0;
} catch(std::exception const& e) {
    std::cerr<<"TH10_SELECTED_CPU_FAIL "<<e.what()<<"\n";return 1;
}
